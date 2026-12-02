#!/usr/bin/env python3

import argparse
import os
import shutil
import subprocess
import math
from collections import namedtuple
from multiprocessing import Pool
from pathlib import Path
import re
import shlex
import sys
import tempfile
import time
from copy import deepcopy
import platform

q = shlex.quote
MIN_SEQ_BP = 80
SCRIPT_DIR = Path(__file__).parent.resolve()


# ---------------- WFA binary selection with fallback ---------------- #
# Tries wfa_linux1 first, then wfa_linux2. If both fail, instruct compile.

def _test_wfa(bin_path: Path) -> bool:
    """Return True if bin_path exists and can execute a trivial --help command."""
    if not bin_path.exists():
        return False
    try:
        # Use --help or -h depending on the binary's behavior; stderr ignored.
        subprocess.run(
            [str(bin_path), "-h"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True
        )
        return True
    except Exception:
        return False

if platform.system() == "Darwin":
    WFA_BIN = SCRIPT_DIR / "wfa_mac"
    if not _test_wfa(WFA_BIN):
        print("[ERROR] wfa_mac does not execute correctly. "
              "Please compile wfa.cpp for macOS.", file=sys.stderr)
        sys.exit(1)

else:
    # Linux: try two possible binaries
    WFA1 = SCRIPT_DIR / "wfa_linux1"
    WFA2 = SCRIPT_DIR / "wfa_linux2"

    if _test_wfa(WFA1):
        WFA_BIN = WFA1
        print(f"[INFO] Using WFA binary: {WFA1}")
    elif _test_wfa(WFA2):
        # Same wfa.cpp; wfa_linux1 needs glibc >= 2.34, wfa_linux2 only 2.17.
        WFA_BIN = WFA2
        print(f"[INFO] Using WFA binary: {WFA2} (the build for older Linux "
              f"systems; same aligner as wfa_linux1)")
    else:
        print(
            "[FATAL] Neither wfa_linux1 nor wfa_linux2 executed successfully.\n"
            "You may need to compile Kmer2LTR/wfa.cpp locally for your system.\n"
            "To compile manually:\n"
            "    g++ -O3 -o wfa_linux1 wfa.cpp\n",
            file=sys.stderr
        )
        sys.exit(1)
# -------------------------------------------------------------------- #



# Global args/domains placeholders
ARGS = None
DOMAINS = None  # dict[str,int] or None
LOGFILE = None
LOG_PATH = None  # <- add this


# ---------------- Debug-mode helpers ---------------- #
# These are all no-ops when ARGS.debug is False, so they're safe to sprinkle
# liberally through the pipeline without affecting normal-mode performance.

def _debug_enabled() -> bool:
    """True if --debug was set. Safe to call before ARGS exists (e.g. before _pool_init)."""
    return bool(getattr(ARGS, "debug", False)) if ARGS is not None else False


def _ensure_debug_dir(dir_path) -> "Path | None":
    """Return <dir_path>/debug, creating it. Returns None when debug is off."""
    if not _debug_enabled():
        return None
    debug_dir = Path(dir_path) / "debug"
    debug_dir.mkdir(parents=True, exist_ok=True)
    return debug_dir


def _debug_write(debug_dir, filename: str, content: str):
    """Write `content` to debug_dir/filename. No-op if debug_dir is None."""
    if debug_dir is None:
        return
    path = Path(debug_dir) / filename
    if not content.endswith("\n"):
        content += "\n"
    path.write_text(content)


def _debug_log(debug_dir, line: str):
    """Append a line to debug_dir/README.txt. No-op if debug_dir is None."""
    if debug_dir is None:
        return
    with open(Path(debug_dir) / "README.txt", "a") as fh:
        fh.write(line.rstrip() + "\n")


def _debug_print(msg: str):
    """Print a [DEBUG] message to stderr if debug is on. No-op otherwise."""
    if _debug_enabled():
        print(f"[DEBUG] {msg}", file=sys.stderr, flush=True)


_DEBUG_BANNER = """\
================================================================
DEBUG MODE ENABLED  (Kmer2LTR --debug)
================================================================
What --debug does:
  * Forces --verbose (commands echoed before running).
  * Forces -k / --keep_temp (no temp cleanup).
  * Adds the wfa.cpp '-d' flag to the WFA divergence call so the
    alignment view and -k/-K boundary kmers are written to a file.
  * Writes per-sequence intermediates to <temp_dir>/<seq>/debug/
    so you can diff alignments, inspect kmer pair sets, and trace
    where divergence calls came from.
  * --debug is incompatible with --purge-subdirs (which deletes
    sub-temp dirs as we go).

Pipeline at a glance (per LTR-RT in the input FASTA):
  1. Boundary discovery
       Fast path  (only if --domains TSV provides this header's LTR_len):
         extract first/last (LTR_len + --extension) bp directly.
       Otherwise  (kmer pipeline):
         a) Enumerate kmers length --kmer-range MIN..MAX that appear in BOTH
            halves of the sequence, --dist or more bp apart.
         b) Sort by 5' position; keep the longest-increasing-subsequence
            of the 3' positions => collinear pair set.
         c) 98th-percentile of 5'-end => end of 5' LTR;
            2nd-percentile of 3'-start => start of 3' LTR;
            symmetrize lengths; extend by --extension bp on each side.
  2. Pairwise alignment of 5' vs 3' LTR (MAFFT --auto, or WFA if --wfa-align).
  3. trimal -automated1 -keepheader on the alignment.
  4. Re-run WFA on the trimmed alignment for divergence stats.
       WFA uses -k 5 -K: requires 5 consecutive matches on each side
       to enter/exit the reliable region, and EXCLUDES those k columns
       from the metrics. This is how unreliable LTR-RT termini are
       chopped before counting substitutions.
  5. (Optional) Build IUPAC consensus per LTR-RT for --ltr-consensus/--ltr-cluster.

Per-sequence debug files (under <temp_dir>/<sanitized_name>/debug/):
  Fast path:
    01_fastpath_extracted.fa     5'/3' LTR FASTA cut using domains LTR_len.
  Full pipeline:
    01_kmer_pairs.tsv            All candidate kmer pairs (s1,e1,s2,e2).
    01b_diagonal_pairs.tsv       Pairs surviving the LTR-RT diagonal filter
                                 (chosen offset annotated in the header).
    02_lis_pairs.tsv             Pairs that survive the LIS collinearity filter.
    03_ltr_boundaries.txt        Final 5'/3' coordinates + intermediate maths.
    03b_dotplot.png              Self-vs-self dot plot of the kmer pairs at
                                 each filtering stage (gray=all, blue=diagonal
                                 survivors, orange=LIS survivors), with the
                                 chosen diagonal and final boundaries marked.
                                 Also written when the LTR-RT is REJECTED at
                                 the diagonal or LIS step (status_note in plot).
    04_extracted_ltrs.fa         5'/3' LTR FASTA from kmer discovery.
  Both paths:
    05_alignment.fa              Pairwise alignment (MAFFT or WFA).
    06_trimal.fa                 trimal -automated1 output.
    07_wfa_cmd.txt               Exact WFA divergence command (with -d).
    08_wfa_stdout.txt            WFA divergence raw stats line.
    09_wfa_stderr.txt            WFA -d alignment view + boundary kmers.
    10_consensus_realign.fa      Realigned ungapped LTRs (--ltr-consensus/--ltr-cluster).
    11_consensus.fa              IUPAC consensus (--ltr-consensus/--ltr-cluster).
    README.txt                   Step-by-step narrative for this LTR-RT.

Things --debug is designed to help you diagnose:
  * "Why does providing -D/--domains give a very different result?"
      Same LTR-RT processed without -D writes 02_lis_pairs.tsv +
      03_ltr_boundaries.txt and 04_extracted_ltrs.fa. With -D you get
      01_fastpath_extracted.fa instead. Diff the extracted FASTAs —
      different coordinates feed into completely different alignments.
  * "Why does --wfa-align disagree with MAFFT?"
      Diff 05_alignment.fa across the two runs. trimal + divergence
      maths are deterministic given the alignment.
  * "Is wfa.cpp -k actually doing what I think?"
      09_wfa_stderr.txt shows the boundary kmers and a fallback note
      ('-k N could not find N consecutive matches ... using full
      alignment') when applicable.
  * "Why was this LTR-RT skipped?"
      Skip markers (SKIPPED.too_short / SKIPPED.no_filtered_pairs)
      land in the sequence dir; reasons are appended to README.txt.
================================================================
"""


def print_debug_banner():
    print(_DEBUG_BANNER, file=sys.stderr, flush=True)


def _plot_dotplot(debug_dir, seq_len, all_pairs, diagonal_pairs, lis_pairs,
                  chosen_offset=None, final_end1=None, final_start2=None,
                  status_note=None):
    """
    Self-vs-self dot plot of kmer pairs at each filtering stage.
    Written to <debug_dir>/03b_dotplot.png. Silent no-op on missing matplotlib.

    Each pair (s1, s2) is one dot at (x=s1, y=s2) -- the standard self dot-plot
    convention. The true 5'LTR<->3'LTR diagonal is the line y = x + (seq_len - L).
    Layering: lightgray (all candidates) under blue (diagonal-filter survivors)
    under orange (LIS survivors) so each filter stage is visible.
    """
    if debug_dir is None:
        return
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return

    fig, ax = plt.subplots(figsize=(6, 6))

    half = seq_len // 2
    ax.axvline(half, color="0.85", linestyle=":", linewidth=0.5, zorder=0)
    ax.axhline(half, color="0.85", linestyle=":", linewidth=0.5, zorder=0)
    ax.plot([0, seq_len], [0, seq_len], color="0.9", linewidth=0.5, zorder=0)

    # Layered markers chosen so all three sets stay visible even when LIS keeps
    # nearly all diagonal pairs: gray = small filled background dot; blue = open
    # ring (no fill) so an underlying orange dot still shows through; orange =
    # small filled dot that sits inside the blue ring.
    if all_pairs:
        ax.scatter([p[0] for p in all_pairs], [p[2] for p in all_pairs],
                   c="lightgray", s=4, alpha=0.7, linewidths=0,
                   label=f"all pairs (n={len(all_pairs)})")
    if diagonal_pairs:
        ax.scatter([p[0] for p in diagonal_pairs], [p[2] for p in diagonal_pairs],
                   facecolors="none", edgecolors="#0173B2", s=20, alpha=0.85,
                   linewidths=0.6,
                   label=f"diagonal survivors (n={len(diagonal_pairs)})")
    if lis_pairs:
        ax.scatter([p[0] for p in lis_pairs], [p[2] for p in lis_pairs],
                   c="#D55E00", s=6, alpha=0.95, linewidths=0,
                   label=f"LIS survivors (n={len(lis_pairs)})")

    if chosen_offset is not None:
        x_end = seq_len - chosen_offset
        ax.plot([0, x_end], [chosen_offset, seq_len],
                color="#009E73", linewidth=0.8, alpha=0.7,
                label=f"chosen diagonal (offset={chosen_offset})")

    if final_end1 is not None:
        ax.axvline(final_end1, color="black", linestyle="--", linewidth=0.8,
                   label=f"5' LTR end = {final_end1}")
    if final_start2 is not None:
        ax.axhline(final_start2, color="black", linestyle="-.", linewidth=0.8,
                   label=f"3' LTR start = {final_start2}")

    ax.set_xlabel("position in LTR-RT (bp)")
    ax.set_ylabel("position in LTR-RT (bp)")
    ax.set_xlim(0, seq_len)
    ax.set_ylim(0, seq_len)
    ax.set_aspect("equal")
    # Lower-right is the data-free triangle: pairs only exist where
    # s1 < half_len < s2 (upper-left), so the legend never overlaps dots,
    # the LTR-LTR diagonal, or the boundary lines.
    ax.legend(loc="lower right", fontsize=7, framealpha=0.9)
    ax.tick_params(labelsize=8)

    if status_note:
        ax.text(0.98, 0.02, status_note, transform=ax.transAxes,
                ha="right", va="bottom", fontsize=8, color="0.3",
                family="monospace")

    fig.tight_layout()
    fig.savefig(Path(debug_dir) / "03b_dotplot.png", dpi=200)
    plt.close(fig)


# -------------- end debug helpers -------------- #


def sanitize_name(name: str) -> str:
    """
    Make a filesystem- and shell-safe folder name from a FASTA header token.
    - Replace path separators with Unicode division slash '∕' (U+2215).
    - Replace shell metacharacters with visually similar fullwidth variants or underscores.
    - Strip trailing dots/spaces which can be problematic on some FS.
    """
    # Friendly translations for the worst offenders
    trans = str.maketrans({
        "/": "∕",
        "\\": "∕",
        ":": "꞉",   # U+A789 modifier letter colon (or use "：" U+FF1A)
        ";": "；",   # fullwidth semicolon
        "&": "＆",
        "|": "︱",
        " ": "_",
    })
    safe = name.translate(trans)

    # Replace any remaining unsafe characters with underscore
    safe = re.sub(r"[<>?*'\"`$(){}\[\]#\t\n\r]", "_", safe)

    # Trim and guard reserved names
    safe = safe.strip().rstrip(".")
    if safe in {".", "..", ""}:
        safe = f"header_{abs(hash(name))}"
    return safe

def sum_ungapped_bp(fasta_path: Path) -> int:
    """
    Count total basepairs across all sequences in a FASTA, excluding gaps ('-').
    Headers ('>') and whitespace are ignored.
    """
    total = 0
    with open(fasta_path) as fh:
        for line in fh:
            if not line or line.startswith(">"):
                continue
            s = line.strip()
            # count all non-gap characters
            total += len(s) - s.count("-")
    return total


def _sum_ungapped_bp_str(data: str) -> int:
    """Count total ungapped basepairs from a FASTA string."""
    total = 0
    for line in data.splitlines():
        if not line or line.startswith(">"):
            continue
        s = line.strip()
        total += len(s) - s.count("-")
    return total


def _read_aln_stats(aln_fa: Path):
    """Read proposed LTR length from header and count ungapped bp in one pass."""
    proposed_len = None
    total_bp = 0
    with open(aln_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                if proposed_len is None:
                    m = re.search(r"5p:1-(\d+)", line)
                    if m:
                        proposed_len = int(m.group(1))
            else:
                s = line.strip()
                if s:
                    total_bp += len(s) - s.count("-")
    return proposed_len, total_bp


def _read_aln_stats_str(data: str):
    """Extract proposed LTR length and count ungapped bp from a FASTA string."""
    proposed_len = None
    total_bp = 0
    for line in data.splitlines():
        if line.startswith(">"):
            if proposed_len is None:
                m = re.search(r"5p:1-(\d+)", line)
                if m:
                    proposed_len = int(m.group(1))
        else:
            s = line.strip()
            if s:
                total_bp += len(s) - s.count("-")
    return proposed_len, total_bp


# ---- In-memory alignment/trimal helpers ---- #

def _run_mafft_mem(fasta_str: str, verbose: bool) -> str:
    """Align two sequences via mafft. Uses /dev/shm if available (Linux), otherwise system temp, captures aligned output in memory."""
    # Use shared memory if available (Linux performance), fallback to system temp (macOS compatibility)
    temp_dir = '/dev/shm' if os.path.exists('/dev/shm') else None
    fd, tmp_path = tempfile.mkstemp(suffix='.fa', dir=temp_dir)
    try:
        with os.fdopen(fd, 'w') as f:
            f.write(fasta_str)
        cmd = ["mafft", "--auto", "--thread", "1", tmp_path]
        if verbose:
            print("Running:", " ".join(cmd))
        result = subprocess.run(cmd, stdout=subprocess.PIPE,
                                stderr=subprocess.DEVNULL, text=True)
        if result.returncode != 0:
            raise subprocess.CalledProcessError(result.returncode, cmd)
        return result.stdout
    finally:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass


def _run_wfa_align_mem(fasta_str: str, verbose: bool) -> str:
    """Align two sequences via WFA in FASTA-output mode. Reads from stdin, returns aligned FASTA string."""
    cmd = [str(WFA_BIN), "-F", "-"]
    if verbose:
        print("Running:", " ".join(cmd), "(stdin)")
    result = subprocess.run(cmd, input=fasta_str, capture_output=True, text=True)
    if result.returncode != 0:
        raise subprocess.CalledProcessError(result.returncode, cmd)
    return result.stdout


def _run_align_mem(fasta_str: str, verbose: bool) -> str:
    """Dispatch to WFA or mafft based on ARGS.wfa_align."""
    if ARGS.wfa_align:
        return _run_wfa_align_mem(fasta_str, verbose)
    return _run_mafft_mem(fasta_str, verbose)


def _run_trimal_mem(aln_str: str, verbose: bool) -> str:
    """Run trimal on an alignment string. Uses /dev/shm if available (Linux), otherwise system temp (trimal needs seekable input)."""
    # Use shared memory if available (Linux performance), fallback to system temp (macOS compatibility)
    temp_dir = '/dev/shm' if os.path.exists('/dev/shm') else None
    fd, tmp_path = tempfile.mkstemp(suffix='.fa', dir=temp_dir)
    try:
        with os.fdopen(fd, 'w') as f:
            f.write(aln_str)
        cmd = ["trimal", "-automated1", "-keepheader", "-in", tmp_path]
        if verbose:
            print("Running:", " ".join(cmd))
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        return result.stdout
    finally:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass


# ---- IUPAC consensus helpers (for --ltr-consensus/--ltr-cluster output) ---- #

# Two-base IUPAC ambiguity codes.
_IUPAC_PAIR = {
    frozenset(['A', 'G']): 'R',  # purine
    frozenset(['C', 'T']): 'Y',  # pyrimidine
    frozenset(['G', 'C']): 'S',  # strong (3 H-bonds)
    frozenset(['A', 'T']): 'W',  # weak (2 H-bonds)
    frozenset(['G', 'T']): 'K',  # keto
    frozenset(['A', 'C']): 'M',  # amino
}


def _strip_gaps_fasta(aln_str: str) -> str:
    """Remove '-' gaps from sequence lines of a FASTA string; preserve headers."""
    out_lines = []
    for line in aln_str.splitlines():
        if line.startswith('>'):
            out_lines.append(line)
        else:
            out_lines.append(line.replace('-', ''))
    return '\n'.join(out_lines) + '\n'


def _parse_fasta_records(fasta_str: str):
    """Yield (header, sequence) pairs from a FASTA string."""
    header = None
    seq_parts = []
    for line in fasta_str.splitlines():
        if not line:
            continue
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(seq_parts)
            header = line[1:].strip()
            seq_parts = []
        else:
            seq_parts.append(line.strip())
    if header is not None:
        yield header, ''.join(seq_parts)


def _build_iupac_consensus_pairwise(aligned_fasta_str: str):
    """
    Build an IUPAC consensus from a 2-sequence pairwise alignment string.

    Per-column rules (uppercased):
      - both ACGT and equal -> that base
      - both ACGT and different -> 2-way IUPAC ambiguity (R/Y/S/W/K/M)
      - exactly one '-' -> the non-gap base (or 'N' if non-ACGT)
      - both '-' -> column skipped
      - any non-ACGT, non-gap base -> 'N'

    Returns the consensus string, or None if the input cannot be parsed as
    exactly two equal-length non-empty sequences.
    """
    records = list(_parse_fasta_records(aligned_fasta_str))
    if len(records) != 2:
        return None
    s1 = records[0][1].upper()
    s2 = records[1][1].upper()
    if not s1 or len(s1) != len(s2):
        return None

    bases = {'A', 'C', 'G', 'T'}
    out = []
    for a, b in zip(s1, s2):
        if a == '-' and b == '-':
            continue
        if a == '-':
            out.append(b if b in bases else 'N')
            continue
        if b == '-':
            out.append(a if a in bases else 'N')
            continue
        if a == b:
            out.append(a if a in bases else 'N')
            continue
        if a in bases and b in bases:
            out.append(_IUPAC_PAIR.get(frozenset([a, b]), 'N'))
        else:
            out.append('N')
    return ''.join(out)


def _consensus_seq_from_trimmed(clean_data: str, verbose: bool, full_header: str = "", debug_dir=None):
    """
    Compute the IUPAC consensus *sequence* from a trimal-cleaned 2-sequence
    alignment. Pipeline: strip gaps, re-align with WFA, compute IUPAC consensus.
    Returns the consensus string, or None on failure.

    full_header is used only for log messages. debug_dir: optional Path; when
    set, retain 10_consensus_realign.fa (WFA realignment of the ungapped LTRs).
    """
    ungapped = _strip_gaps_fasta(clean_data)
    try:
        wfa_aln = _run_wfa_align_mem(ungapped, verbose)
    except subprocess.CalledProcessError as exc:
        log_msg(f"[CONSENSUS-SKIP] WFA realignment failed for "
                f"{full_header.split()[0] if full_header else '?'}: exit {exc.returncode}")
        if debug_dir is not None:
            _debug_log(debug_dir,
                       f"[CONSENSUS] WFA realignment failed (exit {exc.returncode}); no consensus written.")
        return None
    if debug_dir is not None:
        _debug_write(debug_dir, "10_consensus_realign.fa", wfa_aln)
    cons = _build_iupac_consensus_pairwise(wfa_aln)
    if not cons:
        log_msg(f"[CONSENSUS-SKIP] Empty/invalid consensus for "
                f"{full_header.split()[0] if full_header else '?'}")
        if debug_dir is not None:
            _debug_log(debug_dir,
                       "[CONSENSUS] _build_iupac_consensus_pairwise returned None (parsing/length mismatch).")
        return None
    return cons


def _build_consensus_from_trimmed(clean_data: str, full_header: str, verbose: bool, debug_dir=None):
    """
    Build an IUPAC consensus FASTA record from a trimal-cleaned 2-sequence
    alignment. Returns the FASTA record (with trailing newline), or None on
    failure. Thin wrapper over _consensus_seq_from_trimmed that adds the header.
    """
    cons = _consensus_seq_from_trimmed(clean_data, verbose, full_header, debug_dir=debug_dir)
    if not cons:
        return None
    return f">{full_header}\n{cons}\n"


def _make_perfect_ltr_rt_records(header_token, internal_seq, five_p_ltr, three_p_ltr,
                                 consensus_seq, modes):
    """
    Build 'perfect' (unmutated) LTR-RT FASTA records: a single LTR copy flanking
    the internal sequence on both ends, so the element's two LTRs are identical
    (as at the time of insertion).

      5p        -> 5' LTR on both ends
      3p        -> 3' LTR on both ends
      consensus -> IUPAC consensus LTR on both ends

    Header is '{header_token}~LTRlen:{flank_len}'. Returns {mode: record_str} for
    the requested modes that could be built; a mode is skipped when its flank is
    empty/unavailable (e.g. consensus failed) or the internal sequence is empty.
    """
    if not internal_seq:
        return {}
    flanks = {"5p": five_p_ltr, "3p": three_p_ltr, "consensus": consensus_seq}
    records = {}
    for mode in modes:
        flank = flanks.get(mode)
        if not flank:
            continue
        records[mode] = (f">{header_token}~LTRlen:{len(flank)}\n"
                         f"{flank}{internal_seq}{flank}\n")
    return records


def _build_optional_records(seq, end5p, start3p, seq_len, header_token, full_header,
                            clean_data, verbose, debug_dir):
    """
    Build the optional per-element FASTA records gated by ARGS flags: the
    internal-sequence record (--internal-fasta), the consensus-LTR record
    (--ltr-consensus/--ltr-cluster), and the perfect-LTR-RT records
    (--make-perfect-ltr-rt). Shared by both the fast and full pipeline paths.

    end5p/start3p are the 1-based LTR-proper boundaries: the 5' LTR is
    seq[0:end5p], the 3' LTR is seq[start3p-1:seq_len], the internal region is
    seq[end5p:start3p-1]. The consensus sequence (if any flag needs it) is
    computed once here and reused for both the consensus FASTA and the
    'consensus' perfect mode.

    Returns (consensus_record, internal_record, perfect_records); perfect_records
    is a {mode: record_str} dict (possibly empty) or None when the feature is off.
    """
    perfect_modes = getattr(ARGS, "make_perfect_ltr_rt", None)
    need_internal = bool(getattr(ARGS, "internal_outfile", None)) or bool(perfect_modes)
    internal_seq = seq[end5p:start3p - 1] if (need_internal and start3p - 1 > end5p) else ""

    internal_record = None
    if getattr(ARGS, "internal_outfile", None) and internal_seq:
        locus = _internal_genomic_locus(header_token, end5p, start3p, seq_len)
        hdr = f"{header_token}\t{locus}" if locus else header_token
        internal_record = f">{hdr}\n{internal_seq}\n"

    want_consensus_fa = ((getattr(ARGS, 'ltr_cluster', False) or getattr(ARGS, 'ltr_consensus', False))
                         and not getattr(ARGS, 'wfa_align', False))
    want_perfect_cons = (bool(perfect_modes) and "consensus" in perfect_modes
                         and not getattr(ARGS, 'wfa_align', False))
    cons_seq = None
    if want_consensus_fa or want_perfect_cons:
        cons_seq = _consensus_seq_from_trimmed(clean_data, verbose, full_header, debug_dir=debug_dir)

    consensus_record = None
    if want_consensus_fa and cons_seq:
        consensus_record = f">{full_header}\n{cons_seq}\n"
        if debug_dir is not None:
            _debug_write(debug_dir, "11_consensus.fa", consensus_record)

    perfect_records = None
    if perfect_modes:
        perfect_records = _make_perfect_ltr_rt_records(
            header_token, internal_seq, seq[0:end5p], seq[start3p - 1:seq_len],
            cons_seq, perfect_modes,
        )

    return (consensus_record, internal_record, perfect_records)


def _format_hms(seconds: float) -> str:
    """Return 'Hh:Mm:Ss' for a nonnegative seconds value."""
    if not math.isfinite(seconds) or seconds < 0:
        return "0h:0m:0s"
    s = int(round(seconds))
    h, s = divmod(s, 3600)
    m, s = divmod(s, 60)
    return f"{h}h:{m}m:{s}s"
    
def _pool_init(args_ns, domains_map, log_path):
    """Initializer for multiprocessing workers (macOS spawn-safe)."""
    global ARGS, DOMAINS, LOGFILE, LOG_PATH
    ARGS = args_ns
    DOMAINS = domains_map
    LOG_PATH = log_path
    LOGFILE = None  # don't share a handle across processes

def has_data_rows(path: Path) -> bool:
    """
    True if file exists and contains at least one non-empty, non-header line.
    Treats a header-only file as empty.
    """
    try:
        with open(path) as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                if s.lower().startswith("kmer"):
                    continue
                return True
    except FileNotFoundError:
        return False
    return False

def log_msg(msg: str):
    """Write warnings/skips/etc. to the logfile instead of cluttering stderr."""
    global LOGFILE, LOG_PATH
    # Prefer path-based logging to avoid sharing file handles across processes.
    if LOG_PATH:
        try:
            with open(LOG_PATH, "a") as lf:
                lf.write(msg.strip() + "\n")
        except Exception:
            pass
    elif LOGFILE:
        LOGFILE.write(msg.strip() + "\n")
        LOGFILE.flush()


def run_cmd(cmd, verbose):
    """
    Run a command (list or string). If verbose, print the command.
    """
    if verbose:
        if isinstance(cmd, list):
            print("Running:", " ".join(map(str, cmd)))
        else:
            print("Running:", cmd)
    subprocess.run(cmd, shell=not isinstance(cmd, list), check=True)


def run_cmd_output(cmd, output_path, stderr=None, verbose=False):
    """
    Run a command and redirect its stdout to output_path. Prints if verbose.
    """
    if verbose:
        if isinstance(cmd, list):
            print("Running:", " ".join(map(str, cmd)), ">", output_path)
        else:
            print("Running:", cmd, ">", output_path)
    with open(output_path, "w") as out:
        subprocess.run(cmd, shell=not isinstance(cmd, list), stdout=out, stderr=stderr, check=True)

def read_domains(domains_tsv: str):
    """
    Read domains TSV: <name> <TAB> <ltr_len>. Ignores blank/comment lines.
    Returns dict[name] = int(ltr_len)
    """
    if not domains_tsv:
        return None
    mapping = {}
    with open(domains_tsv) as fh:
        for ln, line in enumerate(fh, 1):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split("\t")
            if len(parts) < 2:
                print(f"[DOMAINS] Skipping malformed line {ln}: {s}")
                continue
            name, ltr = parts[0], parts[1]
            try:
                ltr_len = int(ltr)
            except ValueError:
                print(f"[DOMAINS] Skipping non-integer LTR length at line {ln}: {s}")
                continue
            if ltr_len <= 0:
                print(f"[DOMAINS] Skipping non-positive LTR length at line {ln}: {s}")
                continue
            mapping[name] = ltr_len
    if not mapping:
        print("[DOMAINS] No valid entries parsed; ignoring domains file.")
        return None
    print(f"[DOMAINS] Loaded {len(mapping)} entries from {domains_tsv}")
    return mapping


def split_fasta(input_fasta, temp_dir):
    """
    Split a multi-sequence FASTA into one seq.fa per sequence under
    temp_dir/<sanitized_seq_id>[/__dupN]/, preserving the original header in seq.fa.

    Writes a header_map.tsv mapping: sanitized_name <TAB> original_header_token

    If duplicate header tokens occur, create unique dirs with a __dupN suffix and
    write a DUPLICATE_NAME marker file in *all* such directories so we can safely
    fall back to the full pipeline for those.
    """
    temp_dir = Path(temp_dir)
    map_path = temp_dir / "header_map.tsv"
    counts = {}
    with open(input_fasta) as infile, open(map_path, "w") as map_out:
        current_out = None
        current_dir = None
        for line in infile:
            if line.startswith(">"):
                header_line = line[1:].strip()
                header_token = header_line.split()[0]  # token before first whitespace
                counts[header_token] = counts.get(header_token, 0) + 1

                base_safe = sanitize_name(header_token)
                # First occurrence: base name; duplicates get a suffix
                if counts[header_token] == 1:
                    safe = base_safe
                else:
                    safe = f"{base_safe}__dup{counts[header_token]}"

                dir_path = temp_dir / safe
                dir_path.mkdir(parents=True, exist_ok=True)

                # If we just learned this token is a duplicate (count==2),
                # go back and mark the first directory as duplicate as well.
                if counts[header_token] == 2:
                    first_dir = temp_dir / base_safe
                    try:
                        (first_dir / "DUPLICATE_NAME").write_text("")
                    except Exception:
                        pass

                # Always mark duplicates (count>1)
                if counts[header_token] > 1:
                    try:
                        (dir_path / "DUPLICATE_NAME").write_text("")
                    except Exception:
                        pass

                # mapping: sanitized dir -> original header token
                map_out.write(f"{safe}\t{header_token}\n")

                if current_out:
                    current_out.close()
                current_dir = dir_path
                current_out = open(dir_path / "seq.fa", "w")
                current_out.write(">" + header_line + "\n")
            else:
                if current_out:
                    current_out.write(line)
        if current_out:
            current_out.close()


FastaEntry = namedtuple("FastaEntry", ["safe_name", "header_token", "file_offset", "length_bytes", "is_duplicate"])


def index_fasta(input_fasta, temp_dir):
    """
    Scan the input FASTA in a single pass WITHOUT writing any seq.fa files.

    Returns:
        entries: list[FastaEntry] — one per sequence, recording file offset/length
                 so each sequence can be materialized later via write_batch().

    Side effects:
        Writes header_map.tsv into temp_dir (needed for --reuse-existing filtering).
    """
    temp_dir = Path(temp_dir)
    map_path = temp_dir / "header_map.tsv"
    counts = {}       # header_token -> occurrence count
    entries = []
    dup_tokens = set() # tokens that appear more than once

    with open(input_fasta, "rb") as infile, open(map_path, "w") as map_out:
        current_offset = None
        current_safe = None
        current_token = None

        for line in infile:
            if line.startswith(b">"):
                # Finalize previous entry
                if current_offset is not None:
                    length = infile.tell() - len(line) - current_offset
                    entries.append(FastaEntry(
                        safe_name=current_safe,
                        header_token=current_token,
                        file_offset=current_offset,
                        length_bytes=length,
                        is_duplicate=False,  # placeholder, resolved below
                    ))

                header_line = line[1:].strip().decode("utf-8", errors="replace")
                header_token = header_line.split()[0] if header_line else ""
                counts[header_token] = counts.get(header_token, 0) + 1

                base_safe = sanitize_name(header_token)
                if counts[header_token] == 1:
                    safe = base_safe
                else:
                    safe = f"{base_safe}__dup{counts[header_token]}"

                if counts[header_token] == 2:
                    dup_tokens.add(header_token)

                map_out.write(f"{safe}\t{header_token}\n")

                current_offset = infile.tell() - len(line)
                current_safe = safe
                current_token = header_token

        # Finalize the last entry
        if current_offset is not None:
            length = infile.tell() - current_offset
            entries.append(FastaEntry(
                safe_name=current_safe,
                header_token=current_token,
                file_offset=current_offset,
                length_bytes=length,
                is_duplicate=False,
            ))

    # Mark duplicate entries
    if dup_tokens:
        entries = [
            e._replace(is_duplicate=True) if e.header_token in dup_tokens else e
            for e in entries
        ]

    return entries


def write_batch(entries, input_fasta, temp_dir):
    """
    Given a slice of FastaEntry items, seek into the source FASTA and write
    each entry's seq.fa into its temp subdir. Also creates DUPLICATE_NAME
    marker files where needed.
    """
    temp_dir = Path(temp_dir)
    with open(input_fasta, "rb") as fh:
        for entry in entries:
            dir_path = temp_dir / entry.safe_name
            dir_path.mkdir(parents=True, exist_ok=True)

            # Write seq.fa
            fh.seek(entry.file_offset)
            data = fh.read(entry.length_bytes)
            with open(dir_path / "seq.fa", "wb") as out:
                out.write(data)

            # Write DUPLICATE_NAME marker if needed
            if entry.is_duplicate:
                try:
                    (dir_path / "DUPLICATE_NAME").write_text("")
                except Exception:
                    pass


def read_seq_string(seq_fa: Path) -> str:
    """Read a single FASTA sequence (concatenate all non-header lines)."""
    seq_chunks = []
    with open(seq_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            seq_chunks.append(line.strip())
    return "".join(seq_chunks)


def _read_fasta_entry(seq_fa: Path):
    """Read header text and sequence string from a single-sequence FASTA in one pass."""
    header = ""
    seq_chunks = []
    with open(seq_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip()
            else:
                seq_chunks.append(line.strip())
    return header, "".join(seq_chunks)


def _lis_indices(values):
    """
    Longest Increasing Subsequence (non-strict) via patience sort.
    Returns the indices into `values` that form the LIS.
    O(n log n) time.
    """
    import bisect
    n = len(values)
    if n == 0:
        return []

    # tails[i] = smallest tail value for an increasing subsequence of length i+1
    tails = []
    # For each position, which LIS length it extends
    lis_len_at = [0] * n
    # For backtracking: predecessor index
    predecessor = [-1] * n
    # tail_idx[i] = index in values[] of tails[i]
    tail_idx = []

    for i in range(n):
        v = values[i]
        # bisect_right for non-strict (>=) increasing
        pos = bisect.bisect_right(tails, v)
        if pos == len(tails):
            tails.append(v)
            tail_idx.append(i)
        else:
            tails[pos] = v
            tail_idx[pos] = i
        lis_len_at[i] = pos
        predecessor[i] = tail_idx[pos - 1] if pos > 0 else -1

    # Backtrack to recover the actual subsequence
    lis_length = len(tails)
    result = []
    idx = tail_idx[lis_length - 1]
    for _ in range(lis_length):
        result.append(idx)
        idx = predecessor[idx]
    result.reverse()
    return result


# Kmer-occurrence handling. A kmer occurring N times across the input emits
# O(N^2) cross-half pairs, so the cap both bounds that blow-up and screens
# microsatellite/low-complexity noise. The OLD cap of 10 was far too
# aggressive: young (near-identical) LTR-RTs that are short and repetitive
# have *every* shared kmer occur >10x, so the real LTR signal was filtered to
# zero pairs and the element was rejected outright (56/254 of the no-domains
# rejections were exactly this -- LTR copies ~99% identical, 0 pairs kept).
# 40 keeps that signal; on real data it barely changes pair counts even for
# 20+ kb elements. If a sequence still yields no pairs we escalate through
# _KMER_ESCALATION before giving up.
_MAX_KMER_OCCURRENCES = 40
# Hard ceiling on pairs emitted by a single kmer: O(N^2) safety valve for
# pathological low-complexity input. Does not bind on normal LTR-RTs.
_MAX_PAIRS_PER_KMER = 400
# Progressive relaxations tried, in order, when the default params yield no
# cross-half kmer pairs: (kmin_override, max_occ_override). Lower kmin
# survives higher LTR divergence; higher cap survives repetitive short LTRs.
_KMER_ESCALATION = ((6, 60), (5, 120))

# Collinear-support threshold separating the two boundary-call tiers:
#   >= this many LIS pairs -> trust the per-position percentile boundary.
#   <  this many           -> fall back to the offset-implied LTR length
#                             (the same symmetric cut the --domains fast path
#                             uses). NEITHER tier rejects the sequence, so the
#                             non-fast path no longer returns None for a real
#                             LTR-RT and emits exactly one line per input,
#                             matching the fast path's line count.
_MIN_LIS_PAIRS = 20

# Conservative implied-LTR cap used only by the absolute last-resort boundary
# (no kmer signal at all even after escalation -- expected ~never).
_FALLBACK_LTR_CAP_BP = 600

# Diagonal-detection geometry. Offsets (s2 - s1) are histogrammed at
# _DIAG_BIN_WIDTH resolution, but a single true LTR<->LTR diagonal is NOT
# confined to one bin: indels in the LTR-vs-LTR alignment make the offset
# drift smoothly along the diagonal (40-60 bp of drift observed on real
# rejected elements). _DIAG_DRIFT_BP is the half-width of the offset band
# merged around a candidate bin so an indel-fragmented diagonal is scored
# and chained as ONE diagonal instead of being split below threshold.
_DIAG_BIN_WIDTH = 24
_DIAG_DRIFT_BP = 72
# Minimum merged-band support for an offset to be a *preferred* candidate.
# If none clear it, the best-supported physically-valid offset is still
# returned (no terminus-reach assumption; no outright rejection).
_DIAG_MIN_PAIRS_PER_BIN = 5
# A true LTR-RT has its two LTRs at the element termini, so the true
# LTR<->LTR diagonal has the LARGEST offset (s2-s1 = seq_len - LTR_len, with
# LTR < seq_len/2); internal-repeat diagonals sit at SMALLER offsets and
# scattered coincidences form no collinear chain. The discriminator for "real
# LTR diagonal" is therefore the length of the COLLINEAR chain (tight-band
# LIS), not raw pair count: pair count is inflated by dense internal repeats
# and starves genuine short LTRs. Among offsets whose tight-band LIS is at
# least _DIAG_LIS_FRAC of the strongest chain's (absolute floor
# _DIAG_MIN_LIS_FLOOR to kill high-offset flukes), the LARGEST offset is the
# true LTR diagonal. On the hard recovered set this located the LTR within
# 80 bp 110/149 times (mean err 80 bp) vs 93/149 (mean 152) for the
# density-weighted score, while also tightening the easy set (mean 19 vs 37).
_DIAG_LIS_FRAC = 0.25
_DIAG_MIN_LIS_FLOOR = 10
# The wide drift band is used ONLY to *select* the offset robustly (so an
# indel-fragmented diagonal is never rejected). The pairs fed to LIS and the
# percentile boundary are then restricted to this TIGHT half-width around the
# chosen offset: the wide band also admits a parallel internal-repeat
# sub-diagonal, and letting those into the percentile makes it grab outliers
# and over-extract (true 100 bp LTR -> 1.4 kb extract observed). Tight here
# means clean diagonals still clear LIS>=_MIN_LIS_PAIRS (no regression on the
# elements that already worked) while noisy recovered ones correctly fall to
# the offset-implied tier.
_DIAG_TIGHT_BP = _DIAG_BIN_WIDTH


def _pick_ltr_diagonal(all_mapped, seq_len,
                       bin_width=_DIAG_BIN_WIDTH,
                       drift_bp=_DIAG_DRIFT_BP,
                       min_pairs_per_bin=_DIAG_MIN_PAIRS_PER_BIN):
    """
    Pick the kmer-pair subset lying on the LTR-RT 5'LTR<->3'LTR dot-plot
    diagonal, tolerant to indel-induced offset drift.

    Why a diagonal pre-filter at all: LIS on s2 alone returns the LONGEST
    monotone kmer-pair chain, which on internally repetitive LTR-RTs is often
    a spurious internal-repeat diagonal rather than the true LTR<->LTR one.
    Restricting to one diagonal before LIS fixes the boundary call.

    Why drift tolerance: a single true diagonal is NOT one offset. Indels in
    the (implicit) LTR-vs-LTR alignment step the offset s2 - s1 by a few bp
    each, so the true diagonal smears across a band of offsets (40-60 bp of
    drift seen on real elements). The PREVIOUS version kept exactly one
    bin_width-wide bin and additionally required a pair within a fixed bp of
    *both physical termini*; indel-drifted diagonals and diverged/short LTRs
    whose shared kmers sit in the LTR interior were rejected outright (198 of
    the 254 no-domains rejections). This version sums support over a merged
    band [b - drift, b + bin_width + drift) and makes NO physical-terminus
    assumption.

    Selection among physically valid offsets (implied LTR seq_len - offset
    does not force the two LTRs to overlap): for each offset compute the
    length of the collinear chain (tight-band LIS) and take the LARGEST
    offset whose chain is at least _DIAG_LIS_FRAC of the strongest chain
    (absolute floor _DIAG_MIN_LIS_FLOOR), ties broken by chain length. This
    matches LTR-RT geometry -- the LTRs sit at the element termini so the
    true diagonal is the highest-offset diagonal that forms a real collinear
    chain, while internal repeats sit at smaller offsets and coincidences
    form no chain. Chain length, not raw pair count, is the discriminator:
    raw count is inflated by dense internal repeats and starves genuine
    short LTRs (located the LTR within 80 bp on 110/149 of the hard
    recovered set vs 93/149 for a density-weighted pair-count score).

    Never returns None when all_mapped is non-empty: if no offset clears
    `min_pairs_per_bin`, the best-supported physically-valid offset is still
    returned so the caller can always produce a boundary (exact line-count
    parity with the --domains fast path). Returns (keep_indices,
    chosen_offset); indices are positions in `all_mapped`.
    """
    if not all_mapped:
        return None

    from collections import Counter
    offsets = [(p[2] - p[0]) for p in all_mapped]
    bin_counts = Counter((o // bin_width) * bin_width for o in offsets)

    def band_count(center):
        lo = center - drift_bp
        hi = center + bin_width + drift_bp
        return sum(c for b, c in bin_counts.items() if lo <= b < hi)

    cand = []  # (band_support, offset_bin, implied_ltr), physically valid
    for b in bin_counts:
        implied_ltr = seq_len - b
        # Non-overlap: offset too small => the two LTRs would overlap; that is
        # an internal-overlap diagonal, not an LTR<->LTR one. (No rejected
        # real element in the test set lands here.)
        if implied_ltr <= 0 or 2 * implied_ltr > seq_len:
            continue
        cand.append((band_count(b), b, implied_ltr))

    if cand:
        # Collinear-chain (tight-band LIS) per candidate offset. Pre-sort
        # pairs by offset so each tight band is a contiguous slice (bisect),
        # keeping this O(N log N) instead of O(N * candidates).
        import bisect
        order = sorted(range(len(all_mapped)), key=lambda i: offsets[i])
        off_sorted = [offsets[i] for i in order]
        pairs_sorted = [all_mapped[i] for i in order]

        def tight_lis(center):
            lo_i = bisect.bisect_left(off_sorted, center - _DIAG_TIGHT_BP)
            hi_i = bisect.bisect_right(off_sorted, center + _DIAG_TIGHT_BP)
            sub = sorted(pairs_sorted[lo_i:hi_i], key=lambda x: (x[0], x[2]))
            if not sub:
                return 0
            return len(_lis_indices([p[2] for p in sub]))

        # Cheap prefilter: a band below min_pairs_per_bin can't host a
        # meaningful chain, so don't pay LIS for it.
        prefilter = [c for c in cand if c[0] >= min_pairs_per_bin] or cand
        lis_of = {c[1]: tight_lis(c[1]) for c in prefilter}
        best_lis = max(lis_of.values()) if lis_of else 0
        floor = max(_DIAG_MIN_LIS_FLOOR, _DIAG_LIS_FRAC * best_lis)
        strong = [c for c in prefilter if lis_of[c[1]] >= floor] or prefilter
        # Largest offset (= smallest implied LTR; the LTRs sit at the element
        # termini) wins; the longer collinear chain breaks ties.
        best_off = max(strong, key=lambda c: (c[1], lis_of[c[1]]))[1]
    else:
        # Every offset implies overlapping LTRs (degenerate); fall back to the
        # largest observed offset so the caller still gets a boundary.
        best_off = max(offsets)

    lo = best_off - drift_bp
    hi = best_off + bin_width + drift_bp
    keep = [i for i, o in enumerate(offsets) if lo <= o < hi]
    return keep, best_off


def _fallback_boundary(seq, seq_len, extension, debug_dir, reason):
    """
    Absolute last-resort boundary: emit a conservative symmetric cut so the
    element still appears in the output even with no usable kmer signal at
    all (guarantees exact line-count parity with the --domains fast path).
    Expected to fire ~never once the kmer cap is relaxed + escalated; logged
    loudly via log_msg when it does so the user can spot it.

    Returns the same 4-tuple as _discover_and_extract_ltrs:
        (ltr_5p, ltr_3p, end5p, start3p), 1-based.
    """
    implied_ltr = min(seq_len // 4, _FALLBACK_LTR_CAP_BP)
    final_len = max(1, min(seq_len // 2, implied_ltr + extension))
    log_msg(f"[FALLBACK] No usable kmer signal ({reason}); emitting "
            f"conservative symmetric cut LTR~{implied_ltr}+ext{extension} "
            f"(seq_len={seq_len}).")
    if debug_dir is not None:
        _debug_log(debug_dir,
                   f"[FULL] last-resort boundary ({reason}): "
                   f"implied_ltr={implied_ltr} final_len={final_len}")
        _debug_write(debug_dir, "03_ltr_boundaries.txt",
                     f"# LAST-RESORT fallback ({reason})\n"
                     f"sequence_length\t{seq_len}\n"
                     f"final_5p_length\t{final_len}\n"
                     f"final_3p_length\t{final_len}\n")
    return (seq[0:final_len], seq[seq_len - final_len:],
            final_len, seq_len - final_len + 1)


def _discover_and_extract_ltrs(seq, kmin, kmax, dist, extension, debug_dir=None):
    """
    In-process replacement for the jellyfish + map_kmers + filter_kmers + extract_ltrs
    subprocess chain.  Returns (ltr_5p, ltr_3p, end5p, start3p) or None.
    All coordinates are 1-based inclusive.

    debug_dir: optional Path; when set, write
        01_kmer_pairs.tsv   (all candidate pairs incl. kmer size)
        02_lis_pairs.tsv    (pairs that survived LIS)
        03_ltr_boundaries.txt (raw percentile picks, symmetrization, extension)
    """
    seq_upper = seq.upper()
    seq_len = len(seq_upper)
    half_len = seq_len // 2

    # --- Kmer discovery + position mapping (replaces jellyfish + map_kmers) ---
    # All valid cross-half pairs are generated; the diagonal filter + LIS
    # resolve ambiguity downstream. A kmer occurring N times emits O(N^2)
    # pairs, so kmers above max_occ are dropped (low-complexity) and each
    # kmer is additionally capped at _MAX_PAIRS_PER_KMER. If the default
    # params yield zero pairs (short, repetitive, near-identical LTRs whose
    # every shared kmer exceeds the occurrence cap) we escalate through
    # _KMER_ESCALATION before deferring to the last-resort boundary -- this
    # alone recovers every element the old hard cap of 10 filtered to nothing.
    def _collect_pairs(kmin_, max_occ):
        mapped, mapped_k = [], []
        for k in range(kmin_, kmax + 1):
            kmer_positions = {}
            for i in range(seq_len - k + 1):
                kmer_positions.setdefault(seq_upper[i:i + k], []).append(i)
            for positions in kmer_positions.values():
                if len(positions) < 2 or len(positions) > max_occ:
                    continue
                first_half = [p for p in positions if p + 1 <= half_len]
                second_half = [p for p in positions if p + 1 > half_len]
                if len(first_half) * len(second_half) > _MAX_PAIRS_PER_KMER:
                    continue  # O(N^2) safety valve for low-complexity kmers
                for pos1 in first_half:
                    for pos2 in second_half:
                        if pos2 - pos1 < dist:
                            continue
                        mapped.append((pos1 + 1, pos1 + k, pos2 + 1, pos2 + k))
                        if debug_dir is not None:
                            mapped_k.append(k)
        return mapped, mapped_k

    all_mapped, all_mapped_k = _collect_pairs(kmin, _MAX_KMER_OCCURRENCES)
    escalation_note = None
    if not all_mapped:
        for esc_kmin, esc_occ in _KMER_ESCALATION:
            all_mapped, all_mapped_k = _collect_pairs(min(esc_kmin, kmin), esc_occ)
            if all_mapped:
                escalation_note = f"kmin={min(esc_kmin, kmin)} max_occ={esc_occ}"
                break

    if debug_dir is not None:
        rows = ["# all cross-half kmer pairs (1-based, inclusive)\n"
                "# columns: kmer_size, start_5p, end_5p, start_3p, end_3p"]
        if escalation_note:
            rows.append(f"# NOTE: default params gave 0 pairs; escalated to "
                        f"{escalation_note}")
        for (s1, e1, s2, e2), k in zip(all_mapped, all_mapped_k):
            rows.append(f"{k}\t{s1}\t{e1}\t{s2}\t{e2}")
        _debug_write(debug_dir, "01_kmer_pairs.tsv", "\n".join(rows))

    if not all_mapped:
        # Genuinely no cross-half kmer signal even after escalation
        # (degenerate input). Emit a conservative cut so the element still
        # appears in the output -- never return None for a real LTR-RT.
        return _fallback_boundary(seq, seq_len, extension, debug_dir,
                                  reason="no_kmer_pairs_after_escalation")

    # Snapshot the full pair set for the debug dot plot before the diagonal
    # filter overwrites all_mapped with only its survivors.
    all_pairs_snapshot = list(all_mapped) if debug_dir is not None else None

    # --- LTR-RT diagonal filter (run BEFORE LIS) ---
    # True 5'LTR<->3'LTR matches lie on a dot-plot diagonal with offset
    # s2 - s1 ~ seq_len - LTR_len, smeared across an offset band by indel
    # drift. Internally repetitive LTR-RTs can produce spurious diagonals
    # (internal-repeat phase, LTR-internal coincidence) at SMALLER offsets;
    # the density-weighted score x non-overlap constraint in
    # _pick_ltr_diagonal favors the true (large-offset, dense) diagonal,
    # then LIS picks the collinear subset within the drift-merged band.
    # _pick_ltr_diagonal returns None only for an empty pair set (already
    # handled above); for any non-empty set it returns the best physically
    # valid drift-merged offset band -- never an outright rejection.
    keep_idx, chosen_offset = _pick_ltr_diagonal(all_mapped, seq_len)
    all_mapped = [all_mapped[i] for i in keep_idx]
    if debug_dir is not None:
        all_mapped_k = [all_mapped_k[i] for i in keep_idx]
        rows = [
            f"# kmer pairs surviving the LTR-RT diagonal filter\n"
            f"# chosen offset {chosen_offset} merged over +/-{_DIAG_DRIFT_BP} "
            f"bp drift; seq_len={seq_len}; implied LTR_len ~ seq_len - offset "
            f"= {seq_len - chosen_offset}\n"
            "# columns: kmer_size, start_5p, end_5p, start_3p, end_3p"
        ]
        for (s1, e1, s2, e2), k in zip(all_mapped, all_mapped_k):
            rows.append(f"{k}\t{s1}\t{e1}\t{s2}\t{e2}")
        _debug_write(debug_dir, "01b_diagonal_pairs.tsv", "\n".join(rows))

    # Restrict to a TIGHT offset band around the chosen offset before LIS.
    # _pick_ltr_diagonal used a wide drift band only to *select* the offset
    # without rejecting indel-fragmented diagonals; feeding that wide band to
    # the percentile boundary lets a parallel internal-repeat sub-diagonal
    # pull the 98th/2nd percentiles into a gross over-extract. The wide set
    # was already written to 01b above for debugging.
    tight = [(p, k) for p, k in
             zip(all_mapped, all_mapped_k if debug_dir is not None
                 else [None] * len(all_mapped))
             if abs((p[2] - p[0]) - chosen_offset) <= _DIAG_TIGHT_BP]
    if tight:
        all_mapped = [pk[0] for pk in tight]
        if debug_dir is not None:
            all_mapped_k = [pk[1] for pk in tight]

    # --- Longest Increasing Subsequence on s2 (replaces greedy filter) ---
    # Sort by s1, break ties by s2 so overlapping kmer sizes don't collide.
    if debug_dir is not None:
        # Sort the parallel k list along with all_mapped to preserve the mapping.
        combined = sorted(zip(all_mapped, all_mapped_k), key=lambda x: (x[0][0], x[0][2]))
        all_mapped = [c[0] for c in combined]
        all_mapped_k = [c[1] for c in combined]
    else:
        all_mapped.sort(key=lambda x: (x[0], x[2]))
    s2_values = [row[2] for row in all_mapped]
    lis_idx = _lis_indices(s2_values)
    monotonic = [all_mapped[i] for i in lis_idx]

    if debug_dir is not None:
        rows = ["# kmer pairs surviving the LIS collinearity filter\n"
                "# columns: kmer_size, start_5p, end_5p, start_3p, end_3p"]
        for i in lis_idx:
            s1, e1, s2, e2 = all_mapped[i]
            rows.append(f"{all_mapped_k[i]}\t{s1}\t{e1}\t{s2}\t{e2}")
        _debug_write(debug_dir, "02_lis_pairs.tsv", "\n".join(rows))

    n = len(monotonic)
    max_no_overlap = seq_len // 2

    if n >= _MIN_LIS_PAIRS:
        # ---- Tier 1: strong collinear support -> percentile boundary ----
        # Unchanged math: proven to match the --domains fast path to ~5e-4
        # pooled raw_d on the 2878 elements both paths already handled.
        boundary_tier = f"percentile (LIS n={n} >= {_MIN_LIS_PAIRS})"
        end1_vals = sorted(e1 for _, e1, _, _ in monotonic)
        start2_vals = sorted(s2 for _, _, s2, _ in monotonic)

        # 98th pct -> outer boundary of 5' LTR; 2nd pct -> inner start of 3'.
        idx_98 = min(int(n * 0.98), n - 1)
        max_end1 = end1_vals[idx_98]
        idx_02 = max(int(n * 0.02), 0)
        min_start2 = start2_vals[idx_02]

        len5p = max_end1
        len3p = seq_len - (min_start2 - 1)
        new_end1 = max_end1
        new_start2 = min_start2
        raw_end1, raw_start2 = max_end1, min_start2  # debug snapshot

        # Symmetrize to MAX(len5p, len3p) by growing the shorter side. The
        # diagonal filter already restricted pairs to the true LTR<->LTR
        # diagonal, so growth adds only a little LTR/flank symmetric to the
        # longer raw length -- the small flank (+ --extension) is what MAFFT
        # needs to anchor a shifted global LTR-vs-LTR alignment.
        if len5p < len3p:
            new_end1 = min(new_end1 + (len3p - len5p), seq_len)
        elif len3p < len5p:
            new_start2 = max(new_start2 - (len5p - len3p), 1)
        sym_end1, sym_start2 = new_end1, new_start2  # debug snapshot

        new_end1 = min(new_end1 + extension, seq_len)
        new_start2 = max(new_start2 - extension, 1)
        # Offset-anchored guard. The diagonal OFFSET is a robust geometric
        # measurement of the inter-LTR spacing, so the implied LTR length is
        # a hard prior the percentile must not blow past. On clean diagonals
        # the percentile sits well inside this bound (no effect on elements
        # that already worked); on a noisy recovered diagonal it stops the
        # 98th/2nd percentile + symmetrize from running away (true ~100 bp
        # LTR was extracting as ~1.4 kb -> inflated divergence, some pushed
        # past the raw_d<=0.35 filter and lost entirely).
        implied_ltr = max(1, seq_len - chosen_offset)
        lim = implied_ltr + extension + max(implied_ltr // 2, 100)
        final_len = min(max_no_overlap, new_end1,
                        seq_len - new_start2 + 1, lim)
    else:
        # ---- Tier 2: sparse support -> offset-implied LTR length ----
        # Too few collinear pairs for trustworthy per-position percentiles,
        # but the diagonal's offset still pins the inter-LTR spacing. Use the
        # median offset of the chained pairs (robust to a few drift outliers)
        # and apply the SAME symmetric cut the --domains fast path uses:
        #   LTR_len ~ seq_len - offset ; cut first/last (LTR_len + extension).
        # Principled (offset == inter-LTR spacing) and by construction close
        # to the fast path whenever the offset is recovered correctly -- so
        # the element is RETAINED (line-count parity) instead of rejected.
        src = monotonic if monotonic else all_mapped
        offs = sorted((s2 - s1) for s1, _, s2, _ in src)
        med_off = offs[len(offs) // 2]
        implied_ltr = max(1, seq_len - med_off)
        final_len = min(max_no_overlap, implied_ltr + extension)
        boundary_tier = (f"offset-implied (LIS n={n} < {_MIN_LIS_PAIRS}; "
                         f"med_offset={med_off}, implied_LTR={implied_ltr})")
        raw_end1 = raw_start2 = sym_end1 = sym_start2 = None

    new_end1 = final_len
    new_start2 = seq_len - final_len + 1

    if debug_dir is not None:
        boundaries = (
            f"# Per-stage 5'/3' boundary decisions for this LTR-RT\n"
            f"sequence_length\t{seq_len}\n"
            f"half_length\t{half_len}\n"
            f"n_lis_pairs\t{n}\n"
            f"chosen_offset\t{chosen_offset}\n"
            f"boundary_tier\t{boundary_tier}\n"
            f"raw_end1_5p\t{raw_end1}\n"
            f"raw_start2_3p\t{raw_start2}\n"
            f"sym_end1_5p\t{sym_end1}\n"
            f"sym_start2_3p\t{sym_start2}\n"
            f"# After --extension {extension} bp and capping to seq_len//2:\n"
            f"final_end1_5p\t{new_end1}\n"
            f"final_start2_3p\t{new_start2}\n"
            f"final_5p_length\t{new_end1}\n"
            f"final_3p_length\t{seq_len - new_start2 + 1}\n"
        )
        _debug_write(debug_dir, "03_ltr_boundaries.txt", boundaries)
        _plot_dotplot(debug_dir, seq_len, all_pairs_snapshot, all_mapped, monotonic,
                      chosen_offset=chosen_offset,
                      final_end1=new_end1, final_start2=new_start2)

    return (seq[0:new_end1], seq[new_start2 - 1:], new_end1, new_start2)


def _run_wfa_and_filter(aln_clean, proposed_len, mutation_rate, max_win_overdisp, verbose, debug_dir=None):
    """
    Run WFA on a trimmed alignment and post-process in Python.
    aln_clean: Path (read from file) or str (pipe via stdin).
    debug_dir: optional Path; when set, write the WFA cmd/stdout/stderr
               and add wfa.cpp's -d flag so we capture its alignment view.
    """
    # Base flags used in both modes. -k 5 -K trims unreliable termini
    # (require 5 consecutive matches to enter/exit reliable region; exclude
    # those k columns from divergence math). With debug_dir we additionally
    # pass -d so wfa.cpp emits a 3-line alignment view + boundary kmers.
    base_flags = [
        "-E", "10000", "-e", "10000", "-o", "10000", "-O", "10000",
        "-u", str(mutation_rate), "-W", "50", "-k", "5", "-K",
    ]
    if debug_dir is not None:
        base_flags.append("-d")

    if isinstance(aln_clean, str):
        cmd = [str(WFA_BIN), *base_flags, "-"]
        if verbose:
            print("Running:", " ".join(cmd), "(stdin)")
        try:
            result = subprocess.run(cmd, input=aln_clean, capture_output=True, text=True, check=True)
        except subprocess.CalledProcessError as exc:
            print(f"[SKIP] WFA failed (exit {exc.returncode}): {exc.stderr.strip()[:200]}", flush=True)
            if debug_dir is not None:
                _debug_write(debug_dir, "07_wfa_cmd.txt",
                             "stdin=clean_data (piped)\n" + " ".join(cmd))
                _debug_write(debug_dir, "08_wfa_stdout.txt",
                             f"[ERROR] WFA exited {exc.returncode}\n")
                _debug_write(debug_dir, "09_wfa_stderr.txt",
                             (exc.stderr or "") + f"\n[ERROR] exit={exc.returncode}\n")
            return
    else:
        cmd = [str(WFA_BIN), *base_flags, str(aln_clean)]
        if verbose:
            print("Running:", " ".join(cmd))
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        except subprocess.CalledProcessError as exc:
            print(f"[SKIP] WFA failed (exit {exc.returncode}): {exc.stderr.strip()[:200]}", flush=True)
            if debug_dir is not None:
                _debug_write(debug_dir, "07_wfa_cmd.txt", " ".join(cmd))
                _debug_write(debug_dir, "08_wfa_stdout.txt",
                             f"[ERROR] WFA exited {exc.returncode}\n")
                _debug_write(debug_dir, "09_wfa_stderr.txt",
                             (exc.stderr or "") + f"\n[ERROR] exit={exc.returncode}\n")
            return

    # Persist the divergence call for debugging even on success.
    if debug_dir is not None:
        cmd_note = (
            "# Exact WFA divergence command:\n"
            f"{' '.join(cmd)}\n"
            "# Flag meanings:\n"
            "#   -E/-e/-o/-O 10000  : large gap penalties (we expect few gaps in true LTR pairs)\n"
            f"#   -u {mutation_rate}             : mutation rate mu, used to convert divergence -> time\n"
            "#   -W 50              : 50-bp window for win_mean / win_overdisp metrics\n"
            "#   -k 5               : require 5 consecutive matches to enter/exit reliable region\n"
            "#   -K                 : exclude those k boundary-match columns from metrics\n"
            "#   -d                 : (debug-only) emit alignment view + boundary kmers to stderr\n"
        )
        _debug_write(debug_dir, "07_wfa_cmd.txt", cmd_note)
        _debug_write(debug_dir, "08_wfa_stdout.txt", result.stdout or "")
        _debug_write(debug_dir, "09_wfa_stderr.txt", result.stderr or "")

    line = result.stdout.strip()
    if not line:
        return

    fields = line.split("\t")
    # WFA output (format=full, -W 50, -k 5 -K): 19 columns
    # 0:h1  1:h2  2:cigar  3:identity  4:pairs  5:total_subs  6:transitions
    # 7:transversions  8:raw_d  9:raw_T  10:JC69_d  11:JC69_T  12:K2P_d
    # 13:K2P_T  14:left_trim  15:right_trim  16:win_n  17:win_mean  18:win_overdisp
    if len(fields) < 14:
        return

    # Equivalent of cut -f1,5-  (keep h1 and cols 5+, i.e. fields[0] + fields[4:])
    h1 = fields[0]
    kept = list(fields[4:])  # pairs onward

    # Fix negative zeros
    kept = [f.replace("-0.000000", "0.000000") for f in kept]

    # Clean header: strip _5prime* or _3prime* suffix
    h1 = re.sub(r'_(5prime|3prime).*$', '', h1)

    # kept[4] = raw_d (p-distance).  Filter: raw_d <= 0.35
    # NaN comparisons return False, so check explicitly.
    try:
        raw_d = float(kept[4])
        if raw_d != raw_d or raw_d > 0.35:  # NaN != NaN is True
            return
    except (ValueError, IndexError):
        return

    # Optional overdispersion filter on last column (always present with -W 50)
    if max_win_overdisp is not None and len(kept) > 3:
        try:
            if float(kept[-1]) > max_win_overdisp:
                return
        except ValueError:
            pass

    # Drop last 3 columns (win_n, win_mean, win_overdisp) if present
    if len(kept) > 3:
        kept = kept[:-3]

    # Insert proposed_len as second column
    return "\t".join([h1, str(proposed_len)] + kept) + "\n"


def read_existing_ids(results_path: str) -> set[str]:
    """
    Return the set of first-column IDs already present in an existing results file.
    Lines may be blank; tolerate non-numeric fields elsewhere.
    """
    ids = set()
    try:
        with open(results_path) as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                # first token is the LTR-RT name after awk header cleanup in the pipeline
                ids.add(s.split()[0])
    except FileNotFoundError:
        pass
    return ids

def parse_proposed_ltr_len_from_aln(aln_fa: Path) -> int | None:
    """
    Look for a 5' header line like:
    >... 5p:1-2688
    Return the integer (e.g., 2688) or None if not found.
    """
    try:
        with open(aln_fa) as fh:
            for line in fh:
                if not line.startswith(">"):
                    continue
                # tolerate tabs/spaces; search only the 5p tag
                m = re.search(r"5p:1-(\d+)", line)
                if m:
                    return int(m.group(1))
    except FileNotFoundError:
        return None
    return None


def _internal_genomic_locus(header_token: str, end5p: int, start3p: int, seq_len: int):
    """Genomic interval of the between-LTR (internal) region for one element.

    Sequence space is 1-based: the 5' LTR occupies bp 1..end5p and the 3' LTR
    occupies bp start3p..seq_len, so the 5' LTR is `end5p` bp and the 3' LTR is
    `seq_len - start3p + 1` bp. If the header token carries the element's locus
    as 'chrom:start-end' (anything from the first '#' on is ignored, and '..' is
    accepted in place of '-'), the internal region's locus is the element locus
    shrunk by each LTR length:
        istart = start + 5'LTR_len
        iend   = end   - 3'LTR_len

    For an element with a nested insertion the header span is larger than the
    stored sequence; istart..iend then bound the full genomic region between the
    LTRs (which in the genome still contains the excised insertion), so the
    interval can be longer than the sequence written to the internal FASTA.

    Returns 'chrom:istart-iend', or None when the token has no parseable locus.
    """
    locus = header_token.split("#", 1)[0]
    m = re.match(r"^(.+):(\d+)(?:-|\.\.)(\d+)$", locus)
    if not m:
        return None
    chrom, start, end = m.group(1), int(m.group(2)), int(m.group(3))
    istart = start + end5p
    iend = end - (seq_len - start3p + 1)
    return f"{chrom}:{istart}-{iend}"


def try_fast_path(dir_path: Path, header_token: str, full_header: str, seq_len: int, seq: str):
    """
    Fast-path when domains TSV provides LTR length:
      - Safety checks
      - Extract first/last min(ltr_len + extension, seq_len//2) bp
      - Run MAFFT -> trimal -> WFA, return result line
      - Optionally also build an IUPAC consensus and/or perfect LTR-RTs from the LTRs.

    Returns (attempted, (result_line, consensus_record, internal_record, perfect_records)):
      (False, (None, None, None, None))   fast-path doesn't apply (caller falls back)
      (True,  (None, None, None, None))   fast-path ran but result was filtered/skipped
      (True,  (result, ...))              result produced, with whatever optional
                                          records the active flags requested
    perfect_records is a {mode: record_str} dict (or None when --make-perfect-ltr-rt is off).
    """
    global ARGS, DOMAINS
    if not DOMAINS:
        return (False, (None, None, None, None))

    # Duplicate name? -> uncertain mapping -> full pipeline unless user overrides.
    if (dir_path / "DUPLICATE_NAME").exists() and not ARGS.assume_dup_same_ltr:
        if ARGS.verbose:
            print(f"[FAST-PATH SKIP] Duplicate header name detected for '{header_token}'. "
                  f"Use --assume-duplicate-same-ltr to override (risky).")
        return (False, (None, None, None, None))
    # If ARGS.assume_dup_same_ltr is True, proceed assuming all duplicates with this
    # header token share the same LTR length from DOMAINS.

    if header_token not in DOMAINS:
        return (False, (None, None, None, None))

    ltr_len = DOMAINS[header_token]

    # Safety check: length_of_element > 2*ltr_len + 50 (unchanged)
    if not (seq_len > (2 * ltr_len + 50)):
        if ARGS.verbose:
            print(f"[FAST-PATH SKIP] Safety check failed for '{header_token}': "
                  f"seq_len={seq_len} <= 2*{ltr_len}+50")
        return (False, (None, None, None, None))

    debug_dir = _ensure_debug_dir(dir_path)
    _debug_log(debug_dir,
               f"=== FAST PATH ===\n"
               f"header_token: {header_token}\n"
               f"seq_len: {seq_len}\n"
               f"domains_ltr_len: {ltr_len}\n"
               f"extension: {ARGS.extension}\n")

    # Determine extraction length: min(ltr_len + extension, seq_len//2)
    ext_len = ltr_len + ARGS.extension
    cap = seq_len // 2
    if ext_len > cap:
        ext_len = cap

    # Perform direct extraction
    five_p = seq[:ext_len]
    three_p = seq[-ext_len:]

    fasta_str = (f">{header_token}_5prime_LTR_len{ltr_len}_ext{ext_len}\n"
                 f"{five_p}\n"
                 f">{header_token}_3prime_LTR_len{ltr_len}_ext{ext_len}\n"
                 f"{three_p}\n")

    _debug_write(debug_dir, "01_fastpath_extracted.fa", fasta_str)
    _debug_log(debug_dir,
               f"Cut first/last {ext_len} bp (capped at seq_len//2={cap}).\n"
               f"5' coords: 1-{ext_len}\n"
               f"3' coords: {seq_len - ext_len + 1}-{seq_len}\n"
               f"Note: in the FULL pipeline the boundaries come from kmer LIS,\n"
               f"      which can pick very different coordinates. If --domains\n"
               f"      and no-domains give very different divergence, the most\n"
               f"      common cause is exactly this — the cuts disagree, and so\n"
               f"      do all downstream alignments.")

    if ARGS.verbose:
        print(f"[FAST-PATH] {dir_path.name}: extracted 5′/3′ ({ext_len} bp each) using domains TSV (LTR={ltr_len}, ext={ARGS.extension}).")

    # In-memory pipeline: MAFFT -> trimal -> quality check
    try:
        aln_data = _run_align_mem(fasta_str, ARGS.verbose)
    except subprocess.CalledProcessError:
        print(f"[SKIP] mafft failed for {dir_path.name}")
        _debug_log(debug_dir, "[FAST] alignment step failed.")
        return (True, (None, None, None, None))

    aligner_name = "WFA (--wfa-align)" if getattr(ARGS, "wfa_align", False) else "MAFFT --auto"
    _debug_write(debug_dir, "05_alignment.fa", aln_data)
    _debug_log(debug_dir, f"Pairwise alignment via {aligner_name} written to 05_alignment.fa.")

    raw_bp = _sum_ungapped_bp_str(aln_data)

    try:
        clean_data = _run_trimal_mem(aln_data, ARGS.verbose)
    except subprocess.CalledProcessError:
        print(f"[SKIP] trimal failed for {dir_path.name}")
        _debug_log(debug_dir, "[FAST] trimal step failed.")
        return (True, (None, None, None, None))

    _debug_write(debug_dir, "06_trimal.fa", clean_data)
    _debug_log(debug_dir, "trimal -automated1 -keepheader written to 06_trimal.fa.")

    clean_bp = _sum_ungapped_bp_str(clean_data)

    threshold = ARGS.min_retained_fraction * raw_bp
    if (clean_bp + ARGS.extension) <= threshold:
        log_msg(
            f"[SKIP] Trimmed alignment too short for {dir_path.name}: "
            f"clean_bp({clean_bp}) + ext({ARGS.extension}) <= "
            f"{ARGS.min_retained_fraction:.3f} * raw_bp({raw_bp:.0f})"
        )
        _debug_log(debug_dir,
                   f"[FAST] SKIP: clean_bp({clean_bp}) + ext({ARGS.extension}) "
                   f"<= {ARGS.min_retained_fraction:.3f} * raw_bp({raw_bp:.0f}).")
        return (True, (None, None, None, None))  # fast-path executed, but result skipped

    # Fast-path: use DOMAINS_TSV value directly, do NOT subtract extension
    reported_len = ltr_len

    result = _run_wfa_and_filter(
        clean_data, reported_len,
        ARGS.mutation_rate, ARGS.max_win_overdisp, ARGS.verbose,
        debug_dir=debug_dir,
    )
    if debug_dir is not None:
        _debug_log(debug_dir,
                   ("[FAST] WFA divergence produced a result (see 08_wfa_stdout.txt)."
                    if result is not None
                    else "[FAST] WFA divergence yielded nothing (filtered or error)."))

    consensus_record = None
    internal_record = None
    perfect_records = None
    if result is not None:
        # Fast-path LTR boundaries come directly from the domains TSV: the
        # 5' LTR proper is bp 1..ltr_len, the 3' LTR proper is bp
        # (seq_len - ltr_len + 1)..seq_len. The extension flank is only used
        # to feed MAFFT, not to define the LTR.
        end5p = ltr_len
        start3p = seq_len - ltr_len + 1
        result = result.rstrip("\n") + f"\t{end5p}\t{start3p}\n"
        consensus_record, internal_record, perfect_records = _build_optional_records(
            seq, end5p, start3p, seq_len, header_token, full_header,
            clean_data, ARGS.verbose, debug_dir,
        )

    return (True, (result, consensus_record, internal_record, perfect_records))


def process_dir(dir_path):
    """
    Process one sequence directory:
      - If domains TSV provides a safe fast-path, extract LTRs directly with extension,
        then run MAFFT -> trimal -> WFA.
      - Otherwise run the original heavy pipeline (k-mers -> map -> filter -> extract LTRs -> MAFFT -> trimal -> WFA).

    When ARGS.purge_subdirs is enabled, the per-sequence temp directory is removed
    at the end of processing (even if skipped or errors occur).

    Always returns a tuple (divergence_line, consensus_record, internal_record,
    perfect_records); any element may be None.
    """
    dir_path = Path(dir_path)

    try:
        args = ARGS
        verbose = args.verbose
        dist = args.dist
        kmin = args.kmin
        kmax = args.kmax
        extension = args.extension

        if ARGS.verbose:
            print(f"Processing {dir_path}")
        seq_fa = dir_path / "seq.fa"

        # Read header and sequence once (avoids repeated file reads)
        full_header, seq = _read_fasta_entry(seq_fa)
        header_token = full_header.split()[0] if full_header else dir_path.name
        seq_len = len(seq)

        if seq_len < MIN_SEQ_BP:
            log_msg(f"[SKIP] {dir_path.name} length {seq_len} < {MIN_SEQ_BP} bp; skipping as likely erroneous.")
            try:
                (dir_path / "SKIPPED.too_short").write_text(f"seq_len={seq_len}\nmin={MIN_SEQ_BP}\n")
            except Exception:
                pass
            d = _ensure_debug_dir(dir_path)
            _debug_log(d, f"=== SKIPPED.too_short ===\nseq_len={seq_len} < MIN_SEQ_BP={MIN_SEQ_BP}.")
            return (None, None, None, None)

        # ===== FAST-PATH TRY =====
        try:
            attempted, result_tuple = try_fast_path(dir_path, header_token, full_header, seq_len, seq)
            if attempted:
                return result_tuple
        except Exception as e:
            print(f"[FAST-PATH ERROR] {header_token}: {e}. Falling back to full pipeline.")

        # ===== HEAVY PIPELINE (in-process kmer discovery) =====

        debug_dir = _ensure_debug_dir(dir_path)
        _debug_log(debug_dir,
                   f"=== FULL PIPELINE ===\n"
                   f"header_token: {header_token}\n"
                   f"seq_len: {seq_len}\n"
                   f"kmin: {kmin}  kmax: {kmax}  dist: {dist}  extension: {extension}\n")

        ltr_result = _discover_and_extract_ltrs(seq, kmin, kmax, dist, extension, debug_dir=debug_dir)
        if ltr_result is None:
            log_msg(f"[SKIP] No valid kmer pairs for {dir_path.name}.")
            try:
                (dir_path / "SKIPPED.no_filtered_pairs").write_text("")
            except Exception:
                pass
            _debug_log(debug_dir, "[FULL] No filtered kmer pairs; sequence skipped.")
            return (None, None, None, None)

        ltr_5p, ltr_3p, end5p_raw, start3p_raw = ltr_result
        fasta_str = (f">{full_header}\t5p:1-{end5p_raw}\n{ltr_5p}\n"
                     f">{full_header}\t3p:{start3p_raw}-{seq_len}\n{ltr_3p}\n")

        _debug_write(debug_dir, "04_extracted_ltrs.fa", fasta_str)
        _debug_log(debug_dir,
                   f"Extracted 5' LTR (1-{end5p_raw}, {end5p_raw} bp) and 3' LTR "
                   f"({start3p_raw}-{seq_len}, {seq_len - start3p_raw + 1} bp).")

        # In-memory pipeline: MAFFT -> trimal -> quality check -> WFA
        try:
            aln_data = _run_align_mem(fasta_str, verbose)
        except subprocess.CalledProcessError:
            print(f"[SKIP] mafft failed for {dir_path.name}")
            _debug_log(debug_dir, "[FULL] alignment step failed.")
            return (None, None, None, None)

        aligner_name = "WFA (--wfa-align)" if getattr(ARGS, "wfa_align", False) else "MAFFT --auto"
        _debug_write(debug_dir, "05_alignment.fa", aln_data)
        _debug_log(debug_dir, f"Pairwise alignment via {aligner_name} written to 05_alignment.fa.")

        proposed_len, raw_bp = _read_aln_stats_str(aln_data)

        try:
            clean_data = _run_trimal_mem(aln_data, verbose)
        except subprocess.CalledProcessError:
            print(f"[SKIP] trimal failed for {dir_path.name}")
            _debug_log(debug_dir, "[FULL] trimal step failed.")
            return (None, None, None, None)

        _debug_write(debug_dir, "06_trimal.fa", clean_data)
        _debug_log(debug_dir, "trimal -automated1 -keepheader written to 06_trimal.fa.")

        clean_bp = _sum_ungapped_bp_str(clean_data)

        # Require: sum_bp(clean) + extension > (min_retained_fraction * sum_bp(raw))
        threshold = args.min_retained_fraction * raw_bp

        if (clean_bp + extension) <= threshold:
            log_msg(
                f"[SKIP] Trimmed alignment too short for {dir_path.name}: "
                f"clean_bp({clean_bp}) + ext({extension}) <= "
                f"{args.min_retained_fraction:.3f} * raw_bp({raw_bp:.0f})"
            )
            _debug_log(debug_dir,
                       f"[FULL] SKIP: clean_bp({clean_bp}) + ext({extension}) "
                       f"<= {args.min_retained_fraction:.3f} * raw_bp({raw_bp:.0f}).")
            return (None, None, None, None)

        # Reported LTR length = column count of the trimal-trimmed pairwise
        # alignment. MAFFT aligned (5'LTR+flank) vs (3'LTR+flank); the
        # homologous LTR aligns while the non-homologous flanks do not, and
        # trimal -automated1 strips exactly those flank columns -- so the
        # surviving columns ARE the LTR span. This tracks homology through
        # divergence far better than the raw kmer anchor
        # (proposed_len - extension), which retreats inward from diverged
        # termini: on synthetic ground truth the kmer anchor under-calls the
        # boundary by ~8-33 bp (worsening with divergence) while the trimal
        # column count is exact across the whole usable divergence range.
        # Isolated to this reported field: divergence (from WFA), the pooled
        # summary (uses aln_len), and line counts are unaffected. Falls back
        # to the old kmer estimate only if the trimmed alignment can't be read.
        aln_cols = 0
        for _h, _s in _parse_fasta_records(clean_data):
            aln_cols = len(_s)
            break
        if aln_cols > 0:
            proposed_adj = aln_cols
        elif proposed_len is None:
            proposed_adj = 0
            if ARGS.verbose:
                print(f"[WARN] Could not parse proposed LTR length for {dir_path.name}; inserting 0.")
        else:
            proposed_adj = max(proposed_len - ARGS.extension, 0)

        # Final WFA (in-memory via stdin)
        result = _run_wfa_and_filter(
            clean_data, proposed_adj,
            args.mutation_rate, args.max_win_overdisp, verbose,
            debug_dir=debug_dir,
        )
        if debug_dir is not None:
            _debug_log(debug_dir,
                       ("[FULL] WFA divergence produced a result (see 08_wfa_stdout.txt)."
                        if result is not None
                        else "[FULL] WFA divergence yielded nothing (filtered or error)."))

        consensus_record = None
        internal_record = None
        perfect_records = None
        if result is not None:
            # _discover_and_extract_ltrs returns boundaries that include the
            # --extension flank on the inner side. Back the extension out to
            # report the LTR proper: 5' LTR proper ends at end5p_raw - extension,
            # 3' LTR proper starts at start3p_raw + extension. Clamp to keep
            # them inside [1, seq_len] when the seq was so short the extension
            # was capped during extraction.
            end5p = max(1, end5p_raw - extension)
            start3p = min(seq_len, start3p_raw + extension)
            result = result.rstrip("\n") + f"\t{end5p}\t{start3p}\n"
            consensus_record, internal_record, perfect_records = _build_optional_records(
                seq, end5p, start3p, seq_len, header_token, full_header,
                clean_data, verbose, debug_dir,
            )

        return (result, consensus_record, internal_record, perfect_records)

    finally:
        # Always try to remove the subdir if purge_subdirs is enabled
        if getattr(ARGS, "purge_subdirs", False):
            try:
                shutil.rmtree(dir_path)
            except FileNotFoundError:
                # already removed or never created; that's fine
                pass
            except Exception as e:
                log_msg(f"[WARN] Failed to remove temp subdir {dir_path}: {e}")

def write_summary(main_out_path: str):
    """
    Read the main outfile (one row per element), sum length/transition/transversion,
    and write pooled distances to '<outfile>.summary'.

    Columns (no header), tab-separated:
    1 LTR-RT     2 LTR_LEN     3 ALN_LEN      4 substitutions
    5 transitions  6 transversions  7 p-dist     8 p-time
    9 JC69-dist  10 JC69-time  11 K2P-dist   12 K2P-time
    13 left_trim 14 right_trim 15 end5p      16 start3p

    end5p / start3p are 1-based bp coordinates of the LAST bp of the 5' LTR
    and the FIRST bp of the 3' LTR, respectively (extension flank excluded).
    left_trim / right_trim are bp trimmed by WFA's -k 5 -K boundary detector.
    """
    total_len = 0
    total_ts = 0.0
    total_tv = 0.0

    with open(main_out_path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            # need at least 12 columns (end5p/start3p in 13-14 are optional for parsing)
            if len(parts) < 12:
                continue
            try:
                L = int(parts[2])             # ALN_LEN (pairs from WFA)
                ts = float(parts[4])          # transitions
                tv = float(parts[5])          # transversions
            except ValueError:
                continue
            total_len += L
            total_ts += ts
            total_tv += tv

    summary_path = main_out_path + ".summary"
    if total_len == 0:
        with open(summary_path, "w") as out:
            out.write("total_length\t0\n")
            out.write("total_transitions\t0\n")
            out.write("total_transversions\t0\n")
            out.write("raw_d\tNA\nJC69_d\tNA\nK2P_d\tNA\n")
        return

    P = total_ts / total_len
    Q = total_tv / total_len
    raw_d = P + Q

    jc_term = 1.0 - (4.0/3.0) * raw_d
    JC69_d = None if jc_term <= 0 else -0.75 * math.log(jc_term)

    k2p_t1 = 1.0 - 2.0 * P - Q
    k2p_t2 = 1.0 - 2.0 * Q
    K2P_d = None if (k2p_t1 <= 0 or k2p_t2 <= 0) else (-0.5 * math.log(k2p_t1) - 0.25 * math.log(k2p_t2))

    with open(summary_path, "w") as out:
        out.write(f"total_length\t{total_len}\n")
        out.write(f"total_transitions\t{total_ts:.0f}\n")
        out.write(f"total_transversions\t{total_tv:.0f}\n")
        out.write(f"raw_d\t{raw_d:.6f}\n")
        out.write(f"JC69_d\t{('NA' if JC69_d is None else f'{JC69_d:.6f}')}\n")
        out.write(f"K2P_d\t{('NA' if K2P_d is None else f'{K2P_d:.6f}')}\n")


def prefix_before_dot(path_like: str) -> str:
    """Return filename stem up to the first '.' (e.g., 'ZMHA_mod.pass.list.fa' -> 'ZMHA_mod')."""
    name = Path(path_like).name
    return name.split('.', 1)[0]


def domains_prefix(path_like: str) -> str:
    """Return domains file prefix for matching input FASTA prefixes.
    We take the part before the first '.' and strip a trailing '_domains' if present.
    e.g., 'ZMHA_mod_domains.tsv' -> 'ZMHA_mod'
    """
    stem = Path(path_like).name.split('.', 1)[0]
    return re.sub(r'_domains$', '', stem)


def _progress_update(completed, total, start, last_update, update_interval):
    """Print a progress update to stderr if enough time has elapsed. Returns new last_update."""
    now = time.monotonic()
    if (now - last_update) >= update_interval or completed == total:
        elapsed = now - start
        pct = (completed / total) * 100 if total else 100.0
        rate = (completed / elapsed) if elapsed > 0 else 0.0
        remaining = ((total - completed) / rate) if rate > 0 else float("inf")
        eta_text = _format_hms(remaining)
        msg = (f"\rProcessing {completed}/{total}. "
               f"{pct:.2f}% complete. Estimated time remaining {eta_text}")
        print(msg, end="", file=sys.stderr, flush=True)
        return now
    return last_update


def _consensus_path_for_outfile(outfile: str) -> str:
    """Derive consensus FASTA path from the divergence outfile path.
    If outfile ends with '.results', replace it with '.consensus.fa'; otherwise append '.consensus.fa'.
    """
    p = Path(outfile)
    if p.suffix == ".results":
        return str(p.with_suffix(".consensus.fa"))
    return f"{outfile}.consensus.fa"


def _internal_path_for_outfile(outfile: str) -> str:
    """Derive internal-sequence FASTA path from the divergence outfile path.
    If outfile ends with '.results', replace it with '.internal.fa'; otherwise append '.internal.fa'.
    """
    p = Path(outfile)
    if p.suffix == ".results":
        return str(p.with_suffix(".internal.fa"))
    return f"{outfile}.internal.fa"


def _perfect_path_for_outfile(outfile: str, mode: str) -> str:
    """Derive a perfect-LTR-RT FASTA path (one per mode) from the divergence outfile path.
    If outfile ends with '.results', replace it with '.perfect_<mode>.fa'; otherwise append.
    """
    p = Path(outfile)
    if p.suffix == ".results":
        return str(p.with_suffix(f".perfect_{mode}.fa"))
    return f"{outfile}.perfect_{mode}.fa"


def _density_path_for_outfile(outfile: str) -> str:
    """Derive the density-plot PDF path from the divergence outfile path.
    If outfile ends with '.results', replace it with '.density.pdf'; otherwise append '.density.pdf'.
    """
    p = Path(outfile)
    if p.suffix == ".results":
        return str(p.with_suffix(".density.pdf"))
    return f"{outfile}.density.pdf"


# Hardcoded --min-seq-id sweep. mmseqs easy-cluster is run once per value and
# every resulting *_cluster.tsv is retained. --min-seq-id sets the depth of
# clustering: low values lump at the superfamily/lineage level, high values
# split toward family/clade/recent-burst level. Different downstream analyses
# want different depths, so we keep them all rather than pick one. 1.0 is
# omitted (degenerate / per-sequence); 0.98 is the practical near-identical tier.
_MIN_SEQ_ID_SWEEP = (0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.98)


def _run_mmseqs_cluster(consensus_fasta, threads: int, verbose: bool,
                        min_seq_id: float = None, coverage: float = 0.5):
    """
    Cluster a FASTA (consensus LTRs or internals) with mmseqs easy-cluster.

    By default (min_seq_id is None) --min-seq-id is swept over
    _MIN_SEQ_ID_SWEEP, retaining one *_cluster.tsv per value. If min_seq_id is
    given, a single run is performed at that identity instead. Outputs are
    named <prefix>_id<min-seq-id>_cluster.tsv (e.g. ..._id0.70_cluster.tsv ...
    ..._id0.98_cluster.tsv). Auxiliary outputs (*_all_seqs.fasta,
    *_rep_seq.fasta, and the per-run mmseqs tmp dir) are deleted after each run.

    The `coverage` arg maps to mmseqs -c. It defaults to 0.5, the value tuned
    for consensus LTRs by the grid search below. Internal-sequence clustering
    passes coverage=0.5: internal coverage was tuned based on B73. -c 0.4 
    overclusts. 0.6 underclusters. In maize, clustering internals gives 23k
    clusters with 16% singletons. Clustering consensus LTRs gives to 7k 
    clusters and 4% singleton (both using -c 0.5 --min-seq-id 0.7). Consensus
    LTR clusters are families. Consensus internal clusters are only useful for
    crosschecking the consensus LTR clusters. 

    Fixed parameters (--cov-mode 0, --cluster-mode 1, --mask 0, -s 7.5) and the
    default coverage (-c 0.5) were chosen via a large grid search benchmarked
    on Arabidopsis LTR annotations, with the goal of jointly minimizing:
      - singletons (single-copy clusters), and
      - family mixing (e.g., a Tork co-clustering with an Ogre is a bad sign;
        Tork co-clustering with Unknown is acceptable).

    Findings from that grid search:
      (1) mmseqs easy-cluster outperformed cd-hit-est and a custom wavefront
          alignment + clustering pipeline. Wavefront also doesn't scale: it is
          not feasible for species with more than ~2k LTR-RTs.
      (2) The IUPAC consensus LTR FASTA (this pipeline's output) outperformed
          both the full-length LTR-RT FASTA and a 5'-LTR-only FASTA as input
          to mmseqs.
    mmseqs is fast, so even the full sweep adds little to total runtime.

    Returns a list of Paths to the created *_cluster.tsv files (one per
    --min-seq-id that succeeded; possibly fewer than the sweep length if some
    runs failed). Returns an empty list if the consensus FASTA is
    missing/empty or mmseqs is unavailable.
    """
    consensus_fasta = Path(consensus_fasta)
    if not consensus_fasta.exists() or consensus_fasta.stat().st_size == 0:
        print(f"[CLUSTER] Consensus FASTA {consensus_fasta} is missing or empty; "
              f"skipping mmseqs.")
        return []

    base_prefix = consensus_fasta.with_suffix("")  # strips final '.fa'
    cluster_tsvs = []

    seq_ids = (min_seq_id,) if min_seq_id is not None else _MIN_SEQ_ID_SWEEP
    for seq_id in seq_ids:
        id_tag = f"{seq_id:.2f}"
        run_prefix = Path(f"{base_prefix}_id{id_tag}")
        tmp_dir = Path(tempfile.mkdtemp(
            prefix=f"{consensus_fasta.stem}_mmseqs_id{id_tag}_",
            dir=str(consensus_fasta.parent),
        ))

        cmd = [
            "mmseqs", "easy-cluster",
            str(consensus_fasta), str(run_prefix), str(tmp_dir),
            "--min-seq-id", id_tag,
            "-c", f"{coverage:g}",
            "--cov-mode", "0",
            "--cluster-mode", "1",
            "--mask", "0",
            "-s", "7.5",
            "--threads", str(threads),
        ]
        if verbose:
            print("Running:", " ".join(cmd))

        try:
            subprocess.run(
                cmd,
                stdout=(None if verbose else subprocess.DEVNULL),
                stderr=(None if verbose else subprocess.DEVNULL),
                check=True,
            )
        except FileNotFoundError:
            print("[CLUSTER] mmseqs not found in PATH; cannot cluster consensus LTRs.",
                  file=sys.stderr)
            shutil.rmtree(tmp_dir, ignore_errors=True)
            return cluster_tsvs
        except subprocess.CalledProcessError as exc:
            print(f"[CLUSTER] mmseqs easy-cluster failed at --min-seq-id {id_tag} "
                  f"(exit {exc.returncode}); continuing with remaining values.",
                  file=sys.stderr)
            shutil.rmtree(tmp_dir, ignore_errors=True)
            continue

        shutil.rmtree(tmp_dir, ignore_errors=True)
        for ext in ("_all_seqs.fasta", "_rep_seq.fasta"):
            aux = Path(f"{run_prefix}{ext}")
            try:
                aux.unlink()
            except FileNotFoundError:
                pass

        cluster_tsv = Path(f"{run_prefix}_cluster.tsv")
        if not cluster_tsv.exists():
            print(f"[CLUSTER] Expected cluster TSV not found: {cluster_tsv}",
                  file=sys.stderr)
            continue
        cluster_tsvs.append(cluster_tsv)
        print(f"[CLUSTER] --min-seq-id {id_tag} -> {cluster_tsv}")

    return cluster_tsvs


def process_one_input(args_base: argparse.Namespace, in_fasta: str, per_prefix_domains: dict, multi_mode: bool):
    """Process a single input FASTA using (possibly) matched domains mapping in multi-input mode."""
    global ARGS, DOMAINS, LOGFILE

    pref = prefix_before_dot(in_fasta)
    # Decide temp/out per mode
    temp_dir = f"{pref}_temp" if multi_mode else args_base.temp_dir
    outfile = f"{pref}.LTRs.alns.results" if multi_mode else args_base.outfile

    # Prepare workspace (per input)
    if os.path.exists(temp_dir):
        shutil.rmtree(temp_dir)
    os.makedirs(temp_dir, exist_ok=True)

    if args_base.reuse_existing and os.path.exists(outfile):
        # do not truncate; we will append only missing items
        pass
    else:
        open(outfile, "w").close()

    # Optional consensus FASTA output. Built for --ltr-consensus (FASTA only)
    # and for --ltr-cluster (FASTA + clustering); clustering is gated separately
    # below so --ltr-consensus alone never shells out to mmseqs.
    consensus_outfile = None
    if getattr(args_base, "ltr_cluster", False) or getattr(args_base, "ltr_consensus", False):
        consensus_outfile = _consensus_path_for_outfile(outfile)
        if args_base.reuse_existing and os.path.exists(consensus_outfile):
            # mirror reuse semantics: keep existing records, append new ones
            pass
        else:
            open(consensus_outfile, "w").close()

    # Optional internal-sequence FASTA output. Built for --internal-fasta
    # (FASTA only) and for --internal-cluster (FASTA + clustering); clustering
    # is gated separately below so --internal-fasta alone never shells out.
    internal_outfile = None
    if getattr(args_base, "internal_fasta", False) or getattr(args_base, "internal_cluster", False):
        internal_outfile = _internal_path_for_outfile(outfile)
        if args_base.reuse_existing and os.path.exists(internal_outfile):
            pass
        else:
            open(internal_outfile, "w").close()

    # Optional perfect (unmutated) LTR-RT FASTA output(s): one file per requested
    # mode (5p / 3p / consensus), keyed by mode -> path.
    perfect_outfiles = {}
    for mode in (getattr(args_base, "make_perfect_ltr_rt", None) or []):
        path = _perfect_path_for_outfile(outfile, mode)
        perfect_outfiles[mode] = path
        if args_base.reuse_existing and os.path.exists(path):
            pass
        else:
            open(path, "w").close()

    # Pick matching domains mapping (None if absent)
    DOMAINS = per_prefix_domains.get(pref)
    if args_base.domains_tsvs and multi_mode and DOMAINS is None:
        print(f"[DOMAINS] No matching domains TSV for prefix '{pref}'. Proceeding without fast-path.")

    # Create a fresh ARGS namespace for this input
    ARGS = deepcopy(args_base)
    ARGS.temp_dir = temp_dir
    ARGS.outfile = outfile
    ARGS.consensus_outfile = consensus_outfile
    ARGS.internal_outfile = internal_outfile
    ARGS.perfect_outfiles = perfect_outfiles
    ARGS.input_fasta = in_fasta

    log_path = outfile + ".log"
    # create/clear the log file once in the parent
    with open(log_path, "w") as _lf:
        _lf.write("")  # truncate

    use_batching = args_base.purge_subdirs

    if use_batching:
        _process_batched(ARGS, DOMAINS, log_path, in_fasta, pref)
    else:
        _process_unbatched(ARGS, DOMAINS, log_path, in_fasta, pref)

    write_summary(ARGS.outfile)

    # Cleanup
    if ARGS.keep_temp:
        print(f"Keeping temporary directory {ARGS.temp_dir}")
    else:
        print(f"Removing temporary directory {ARGS.temp_dir}")
        shutil.rmtree(ARGS.temp_dir)

    print(f"All sequences processed for {pref}. Output in {ARGS.outfile}")
    if internal_outfile:
        print(f"Internal-sequence FASTA in {internal_outfile}")
        # Only --internal-cluster clusters; --internal-fasta stops at the FASTA.
        # Internals reuse the consensus-LTR clustering verbatim except coverage:
        # -c 0.5.
        if getattr(args_base, "internal_cluster", False):
            internal_cluster_tsvs = _run_mmseqs_cluster(
                internal_outfile, args_base.threads, args_base.verbose,
                min_seq_id=getattr(args_base, "min_seq_id", None),
                coverage=0.5,
            )
            for cluster_tsv in internal_cluster_tsvs:
                print(f"Internal cluster TSV in {cluster_tsv}")
    for mode, path in perfect_outfiles.items():
        print(f"Perfect LTR-RT FASTA ({mode}) in {path}")
    if consensus_outfile:
        print(f"LTR consensus FASTA in {consensus_outfile}")
        # Only --ltr-cluster clusters; --ltr-consensus stops at the FASTA.
        if getattr(args_base, "ltr_cluster", False):
            cluster_tsvs = _run_mmseqs_cluster(
                consensus_outfile, args_base.threads, args_base.verbose,
                min_seq_id=getattr(args_base, "min_seq_id", None),
            )
            for cluster_tsv in cluster_tsvs:
                print(f"LTR cluster TSV in {cluster_tsv}")


def _process_unbatched(args, domains, log_path, in_fasta, pref):
    """Original flow: split all sequences upfront, then process all at once."""
    # Split FASTA into separate seq.fa files
    split_fasta(args.input_fasta, args.temp_dir)

    # Map sanitized dir -> original header token
    header_map = _read_header_map(args.temp_dir)

    # Discover sequence directories
    dirs = [p for p in Path(args.temp_dir).iterdir() if p.is_dir()]

    # Filter to only missing IDs if reusing
    if args.reuse_existing:
        already = read_existing_ids(args.outfile)
        def needs_run(p: Path) -> bool:
            token = header_map.get(p.name)
            if token is None:
                try:
                    with open(p / "seq.fa") as fh:
                        first = next((ln for ln in fh if ln.startswith(">")), None)
                    token = first[1:].strip().split()[0] if first else p.name
                except Exception:
                    token = p.name
            return token not in already

        dirs = [str(p) for p in dirs if needs_run(p)]
        if args.verbose:
            print(f"[REUSE] {len(already)} already in {args.outfile}; {len(dirs)} remaining to process.")
    else:
        dirs = [str(p) for p in dirs]

    total = len(dirs)
    start = time.monotonic()
    last_update = 0.0
    update_interval = 0.25
    completed = 0
    print("", file=sys.stderr)

    consensus_fh = open(args.consensus_outfile, "a") if args.consensus_outfile else None
    internal_fh = open(args.internal_outfile, "a") if getattr(args, "internal_outfile", None) else None
    perfect_fhs = {m: open(p, "a") for m, p in (getattr(args, "perfect_outfiles", None) or {}).items()}
    try:
        with open(args.outfile, "a") as outfh, Pool(
            processes=args.threads,
            initializer=_pool_init,
            initargs=(args, domains, log_path),
        ) as pool:
            for result_tuple in pool.imap_unordered(process_dir, dirs, chunksize=1):
                result_line, consensus_record, internal_record, perfect_records = result_tuple
                if result_line:
                    outfh.write(result_line)
                    outfh.flush()
                if consensus_record and consensus_fh is not None:
                    consensus_fh.write(consensus_record)
                    consensus_fh.flush()
                if internal_record and internal_fh is not None:
                    internal_fh.write(internal_record)
                    internal_fh.flush()
                if perfect_records:
                    for _m, _rec in perfect_records.items():
                        _fh = perfect_fhs.get(_m)
                        if _fh is not None and _rec:
                            _fh.write(_rec)
                            _fh.flush()
                completed += 1
                last_update = _progress_update(completed, total, start, last_update, update_interval)
    finally:
        if consensus_fh is not None:
            consensus_fh.close()
        if internal_fh is not None:
            internal_fh.close()
        for _fh in perfect_fhs.values():
            _fh.close()

    print("", file=sys.stderr)


def _process_batched(args, domains, log_path, in_fasta, pref):
    """
    Batched flow: index the FASTA without writing seq.fa files,
    then materialize and process one batch at a time.
    """
    # In batched mode --purge-subdirs holds the batch size (a positive int).
    batch_size = args.purge_subdirs

    # Step 1: Index — scan only, no files written (except header_map.tsv)
    entries = index_fasta(args.input_fasta, args.temp_dir)

    # Step 2: Filter for reuse
    if args.reuse_existing:
        already = read_existing_ids(args.outfile)
        entries = [e for e in entries if e.header_token not in already]
        if args.verbose:
            print(f"[REUSE] {len(already)} already in {args.outfile}; {len(entries)} remaining to process.")

    total = len(entries)
    start = time.monotonic()
    last_update = 0.0
    update_interval = 0.25
    completed = 0
    print("", file=sys.stderr)

    consensus_fh = open(args.consensus_outfile, "a") if args.consensus_outfile else None
    internal_fh = open(args.internal_outfile, "a") if getattr(args, "internal_outfile", None) else None
    perfect_fhs = {m: open(p, "a") for m, p in (getattr(args, "perfect_outfiles", None) or {}).items()}
    try:
        # Create pool once, reuse across all batches
        with open(args.outfile, "a") as outfh, Pool(
            processes=args.threads,
            initializer=_pool_init,
            initargs=(args, domains, log_path),
        ) as pool:
            # Process in batches
            for batch_start in range(0, total, batch_size):
                batch = entries[batch_start:batch_start + batch_size]

                # Step 3a: Write only this batch's seq.fa files
                write_batch(batch, args.input_fasta, args.temp_dir)

                # Step 3b: Process this batch
                batch_dirs = [str(Path(args.temp_dir) / e.safe_name) for e in batch]
                for result_tuple in pool.imap_unordered(process_dir, batch_dirs, chunksize=1):
                    result_line, consensus_record, internal_record, perfect_records = result_tuple
                    if result_line:
                        outfh.write(result_line)
                        outfh.flush()
                    if consensus_record and consensus_fh is not None:
                        consensus_fh.write(consensus_record)
                        consensus_fh.flush()
                    if internal_record and internal_fh is not None:
                        internal_fh.write(internal_record)
                        internal_fh.flush()
                    if perfect_records:
                        for _m, _rec in perfect_records.items():
                            _fh = perfect_fhs.get(_m)
                            if _fh is not None and _rec:
                                _fh.write(_rec)
                                _fh.flush()
                    completed += 1
                    last_update = _progress_update(completed, total, start, last_update, update_interval)
                # purge_subdirs is active, so process_dir already removed each subdir
    finally:
        if consensus_fh is not None:
            consensus_fh.close()
        if internal_fh is not None:
            internal_fh.close()
        for _fh in perfect_fhs.values():
            _fh.close()

    print("", file=sys.stderr)


def _read_header_map(temp_dir):
    """Read header_map.tsv: sanitized_name -> original_header_token."""
    header_map = {}
    try:
        with open(Path(temp_dir) / "header_map.tsv") as hm:
            for line in hm:
                s = line.strip()
                if not s:
                    continue
                safe, token = s.split("\t", 1)
                header_map[safe] = token
    except FileNotFoundError:
        pass
    return header_map


_BRIEF_HELP = """\
Kmer2LTR -- estimate LTR retrotransposon age from terminal-repeat divergence.

For each element in an LTR-RT FASTA, it locates the two LTRs, aligns them, and
reports their divergence (a proxy for time since insertion).

Usage:
  {prog} -i elements.fa                  basic run -> ./LTRs.alns.results
  {prog} -i elements.fa -D domains.tsv   fast path when LTR lengths are known
  {prog} -i elements.fa --ltr-cluster    also build + cluster consensus LTRs

Key options:
  -i  input LTR-RT FASTA(s)              (required)
  -o  output results table              (default: ./LTRs.alns.results)
  -D  domains TSV (name + LTR length)   (optional fast path)
  -u  mutation rate for age estimate    (default: 3e-8)
  --ltr-consensus / --ltr-cluster       build / build + cluster consensus LTRs

Run  {prog} -h  for the full list of options.
"""


if __name__ == "__main__":
    prog = os.path.basename(sys.argv[0]) or "Kmer2LTR.py"
    parser = argparse.ArgumentParser(
        prog=prog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        usage=(
            "%(prog)s -i ELEMENTS.fa [-o OUT] [-D DOMAINS.tsv] [options]\n"
            "       %(prog)s --cluster-only CONSENSUS.fa [options]"
        ),
        description=(
            "Estimate LTR retrotransposon age from the divergence between an\n"
            "element's two long terminal repeats (LTRs).\n\n"
            "For each sequence in the input FASTA, Kmer2LTR locates the 5' and 3'\n"
            "LTRs (by kmer anchoring, or directly from a domains TSV), aligns\n"
            "them, trims unreliable termini, and reports their divergence plus a\n"
            "mutation-rate-scaled age estimate.\n\n"
            "Single input    : -o/-t set the output and temp paths.\n"
            "Multiple inputs : -o/-t are ignored; per-file paths are derived from\n"
            "                  each input filename's prefix (text before the first '.')."
        ),
        epilog=(
            "examples:\n"
            "  # basic divergence run\n"
            "  %(prog)s -i elements.fa -o elements.results\n\n"
            "  # use known LTR lengths (fast path), 8 workers\n"
            "  %(prog)s -i elements.fa -D elements_domains.tsv -p 8\n\n"
            "  # build consensus LTRs only (no clustering)\n"
            "  %(prog)s -i elements.fa --ltr-consensus\n\n"
            "  # build consensus LTRs and cluster them\n"
            "  %(prog)s -i elements.fa --ltr-cluster\n\n"
            "  # cluster a pre-existing consensus FASTA\n"
            "  %(prog)s --cluster-only elements.consensus.fa"
        ),
    )

    # --- input / output --------------------------------------------------- #
    g_io = parser.add_argument_group("input / output")
    g_io.add_argument(
        "-i", "--input-fastas", nargs="+", required=False, default=None,
        help="Input LTR-RT FASTA file(s), each containing many elements. "
             "Required unless --cluster-only is given. Multiple inputs are "
             "processed independently."
    )
    g_io.add_argument(
        "-o", default=None, dest="outfile",
        help="Output results table (single input only; ignored with multiple "
             "inputs). Default: <input-prefix>.LTRs.alns.results, derived from "
             "the input filename."
    )
    g_io.add_argument(
        "-t", default=None, dest="temp_dir",
        help="Temp working directory (single input only; ignored with multiple "
             "inputs). Default: <input-prefix>_temp. Point this at fast local "
             "scratch on HPC."
    )

    # --- LTR detection & divergence -------------------------------------- #
    g_detect = parser.add_argument_group("LTR detection & divergence")
    g_detect.add_argument(
        "-D", "--domains", dest="domains_tsvs", nargs="*", default=None,
        help="Domains TSV(s): two columns, element name and LTR length. Enables "
             "the fast path (cut LTRs at the given length instead of searching). "
             "One TSV per input, matched by filename prefix; a trailing "
             "'_domains' is ignored when matching."
    )
    g_detect.add_argument(
        "-u", type=float, default=3e-8, dest="mutation_rate",
        help="Neutral mutation rate (mu) used to convert divergence to age. "
             "Default: 3e-8."
    )
    g_detect.add_argument(
        "-e", type=int, default=120, dest="extension",
        help="Extra bp kept on each LTR end before alignment, to anchor diverged "
             "termini. Default: 120."
    )
    g_detect.add_argument(
        "--wfa-align", action="store_true", dest="wfa_align",
        help="Align LTR pairs with WFA instead of MAFFT (~30-50x faster; "
             "divergence may differ slightly). Cannot be combined with consensus "
             "building. Default: MAFFT."
    )

    # --- quality filters (both disabled by default) ---------------------- #
    g_filter = parser.add_argument_group("quality filters (disabled by default)")
    g_filter.add_argument(
        "--max-win-overdisp", type=float, default=float("inf"),
        dest="max_win_overdisp",
        help="Drop elements whose substitutions are too clumped along the "
             "alignment (windowed overdispersion). Disabled by default; try 6 "
             "to enable. Lower = more aggressive filtering."
    )
    g_filter.add_argument(
        "--min-retained-fraction", type=float, default=0.0,
        dest="min_retained_fraction",
        help="Require at least this fraction of alignment columns to survive "
             "trimming, else drop the element. Disabled by default (0); try 0.6 "
             "to enable. Higher = more aggressive filtering."
    )

    # --- consensus & clustering ------------------------------------------ #
    g_cons = parser.add_argument_group("consensus & clustering")
    g_cons.add_argument(
        "--ltr-consensus", action="store_true", dest="ltr_consensus",
        help="Build a FASTA of IUPAC consensus LTRs (one per element; headers "
             "match the input). Requires MAFFT (not --wfa-align). Output: "
             "<outfile>.consensus.fa. Does not cluster."
    )
    g_cons.add_argument(
        "--ltr-cluster", action="store_true", dest="ltr_cluster",
        help="Build consensus LTRs (as --ltr-consensus) AND cluster them with "
             "mmseqs, writing <outfile>.consensus_id<id>_cluster.tsv (one per "
             "identity in the default 0.70-0.98 sweep, or a single file if "
             "--min-seq-id is set). Requires mmseqs in PATH; not compatible "
             "with --wfa-align."
    )
    g_cons.add_argument(
        "--cluster-only", dest="cluster_only", metavar="FASTA",
        help="Skip the whole pipeline and only run mmseqs clustering on an "
             "existing FASTA (consensus or internal), writing "
             "<stem>_id<id>_cluster.tsv alongside it. -i is not required; other "
             "options are ignored. Requires mmseqs in PATH."
    )
    g_cons.add_argument(
        "--min-seq-id", type=float, default=None, dest="min_seq_id",
        metavar="FLOAT",
        help="Cluster at this single mmseqs identity (0-1) instead of the "
             "default 0.70-0.98 sweep. Applies to --ltr-cluster, "
             "--internal-cluster, and --cluster-only."
    )
    g_cons.add_argument(
        "--internal-fasta", action="store_true", dest="internal_fasta",
        help="Also write each element's internal (between-LTR) sequence to "
             "<outfile>.internal.fa, and append the 5'/3' LTR boundary positions "
             "as two extra columns of the results table. When an element's header "
             "carries a 'chrom:start-end' locus, the internal FASTA header gains a "
             "tab-separated second field with the internal region's genomic interval "
             "(the locus shrunk by the 5'/3' LTR lengths); for elements with a nested "
             "insertion this interval spans the excised insertion and so can be longer "
             "than the internal sequence itself."
    )
    g_cons.add_argument(
        "--internal-cluster", action="store_true", dest="internal_cluster",
        help="Build the internal FASTA (as --internal-fasta) AND cluster it "
             "with mmseqs, exactly as --ltr-cluster does for consensus LTRs "
             "(writing <outfile>.internal_id<id>_cluster.tsv). Requires mmseqs "
             "in PATH; works with --wfa-align."
    )
    g_cons.add_argument(
        "--make-perfect-ltr-rt", dest="make_perfect_ltr_rt", nargs="+",
        choices=["5p", "3p", "consensus"], default=None,
        metavar="{5p,3p,consensus}",
        help="Write FASTA(s) of 'perfect' (unmutated) LTR-RTs: the internal "
             "sequence flanked on BOTH ends by one identical LTR copy, so the two "
             "LTRs match as at insertion. Give one or more modes; one output per "
             "mode: 5p uses the 5' LTR (-> <outfile>.perfect_5p.fa), 3p uses the "
             "3' LTR (-> .perfect_3p.fa), consensus uses the IUPAC consensus LTR "
             "(-> .perfect_consensus.fa). Headers gain '~LTRlen:<len>'. 'consensus' "
             "requires MAFFT (not --wfa-align); 5p/3p work with either aligner."
    )

    # --- kmer boundary tuning (advanced) --------------------------------- #
    g_kmer = parser.add_argument_group("kmer boundary tuning (advanced)")
    g_kmer.add_argument(
        "--kmer-range", nargs=2, type=int, default=[8, 12],
        metavar=("MIN", "MAX"), dest="kmer_range",
        help="kmer length range (MIN MAX) used to anchor LTR boundaries. "
             "Default: 8 12."
    )
    g_kmer.add_argument(
        "-d", type=int, default=80, dest="dist",
        help="Minimum bp between the two copies of a shared kmer. Default: 80."
    )

    # --- performance & temp files ---------------------------------------- #
    g_perf = parser.add_argument_group("performance & temp files")
    g_perf.add_argument(
        "-p", type=int, default=20, dest="threads",
        help="Parallel worker processes per input. Default: 20."
    )
    g_perf.add_argument(
        "-k", action="store_true", dest="keep_temp",
        help="Keep the temp directory after finishing (default: delete it)."
    )
    g_perf.add_argument(
        "--purge-subdirs", nargs="?", type=int, const=100, default=None,
        metavar="N", dest="purge_subdirs",
        help="Delete each element's temp subdir as soon as it finishes, to keep "
             "file counts low (helps with very large inputs). Optionally give N "
             "to also cap how many element files are materialized at once (bare "
             "flag = 100). Disabled by default; mutually exclusive with -k."
    )
    g_perf.add_argument(
        "--reuse-existing", action="store_true", dest="reuse_existing",
        help="Resume: keep an existing results file and only process the "
             "elements missing from it, appending the rest."
    )
    g_perf.add_argument(
        "--assume-duplicate-same-ltr", action="store_true",
        dest="assume_dup_same_ltr",
        help="Fast path only: assume duplicate headers share one LTR length from "
             "the domains TSV (skips a safety fallback). Use with caution."
    )

    # --- diagnostics ----------------------------------------------------- #
    g_diag = parser.add_argument_group("diagnostics")
    g_diag.add_argument(
        "-v", action="store_true", dest="verbose",
        help="Verbose: echo each command before running it."
    )
    g_diag.add_argument(
        "--debug", action="store_true", dest="debug",
        help="Debug: implies -v and -k, prints a pipeline banner, and writes "
             "per-element intermediates under <temp>/<seq>/debug/ (kmer pairs, "
             "alignments, trimal, WFA stats). Slow; for diagnosing disagreements "
             "or unexpected skips. Not compatible with --purge-subdirs."
    )
    g_diag.add_argument(
        "--no-plot", action="store_true", dest="no_plot",
        help="Skip the divergence density plot (single input: "
             "<outfile-stem>.density.pdf; multiple inputs: kmer2ltr_density.pdf)."
    )

    # No arguments at all: print a short, friendly summary and exit.
    if len(sys.argv) == 1:
        print(_BRIEF_HELP.format(prog=prog))
        sys.exit(0)

    args = parser.parse_args()

    # --kmer-range MIN MAX -> internal kmin/kmax (rest of the code is unchanged).
    args.kmin, args.kmax = args.kmer_range
    if args.kmin < 1 or args.kmin > args.kmax:
        parser.error("--kmer-range MIN MAX requires 1 <= MIN <= MAX.")

    # --purge-subdirs is either disabled (None) or a positive batch size (int).
    if args.purge_subdirs is not None and args.purge_subdirs < 1:
        parser.error("--purge-subdirs N requires N >= 1.")

    # --debug overrides perf-oriented flags so we keep everything for inspection.
    if args.debug:
        if args.purge_subdirs:
            parser.error("--debug is incompatible with --purge-subdirs "
                         "(debug needs temp subdirs retained for inspection).")
        args.verbose = True
        args.keep_temp = True
        # Wire ARGS up here so the banner / any pre-pool prints know debug is on.
        ARGS = args
        print_debug_banner()

    # Enforce mutual exclusivity: keep_temp vs purge_subdirs
    if args.keep_temp and args.purge_subdirs:
        parser.error("Options -k/--keep_temp and --purge-subdirs are mutually exclusive.")

    # Enforce mutual exclusivity: consensus building vs wfa_align
    if (args.ltr_cluster or args.ltr_consensus) and args.wfa_align:
        parser.error("--ltr-consensus/--ltr-cluster are incompatible with --wfa-align: "
                     "consensus building requires the pairwise alignment to be MAFFT.")

    # --make-perfect-ltr-rt consensus also builds a consensus LTR -> needs MAFFT.
    if args.make_perfect_ltr_rt and "consensus" in args.make_perfect_ltr_rt and args.wfa_align:
        parser.error("--make-perfect-ltr-rt consensus is incompatible with --wfa-align: "
                     "the consensus LTR requires the pairwise alignment to be MAFFT "
                     "(5p/3p modes work with --wfa-align).")

    # --ltr-cluster, --internal-cluster, and --cluster-only all shell out to
    # mmseqs; fail fast if it isn't installed.
    if (args.ltr_cluster or args.internal_cluster or args.cluster_only) and shutil.which("mmseqs") is None:
        parser.error("clustering requires mmseqs in PATH; "
                     "install (e.g. 'mamba install -c bioconda mmseqs2') and retry.")

    # --min-seq-id: optional single-identity override for the clustering sweep.
    if args.min_seq_id is not None:
        if not (0.0 < args.min_seq_id <= 1.0):
            parser.error("--min-seq-id must be in (0, 1].")
        if not (args.ltr_cluster or args.internal_cluster or args.cluster_only):
            parser.error("--min-seq-id has no effect without a clustering mode "
                         "(--ltr-cluster, --internal-cluster, or --cluster-only).")

    # --cluster-only: skip the whole LTR pipeline and just run the mmseqs
    # --min-seq-id sweep on a pre-existing consensus FASTA, then exit.
    if args.cluster_only:
        if not os.path.exists(args.cluster_only):
            parser.error(f"--cluster-only: consensus FASTA not found: {args.cluster_only}")
        cluster_tsvs = _run_mmseqs_cluster(
            args.cluster_only, args.threads, args.verbose,
            min_seq_id=args.min_seq_id,
        )
        for cluster_tsv in cluster_tsvs:
            print(f"LTR cluster TSV in {cluster_tsv}")
        sys.exit(0 if cluster_tsvs else 1)

    # Normal mode requires input FASTAs (relaxed in argparse for --cluster-only).
    if not args.input_fastas:
        parser.error("-i/--input-fastas is required unless --cluster-only is given.")

    # Multi-input mode check and warnings for -t/-o
    multi_mode = len(args.input_fastas) > 1
    if multi_mode:
        if args.temp_dir is not None or args.outfile is not None:
            print("[WARN] Multiple inputs provided; -t/--temp-dir and -o/--outfile are ignored.", file=sys.stderr)
    else:
        # Single input: default -o/-t to the input filename prefix (matching
        # multi-input behavior), so separate runs in one directory don't collide.
        pref0 = prefix_before_dot(args.input_fastas[0])
        if args.outfile is None:
            args.outfile = f"{pref0}.LTRs.alns.results"
        if args.temp_dir is None:
            args.temp_dir = f"{pref0}_temp"

    # Build per-prefix domains mapping
    per_prefix_domains: dict[str, dict[str, int] | None] = {}
    if args.domains_tsvs:
        for dpath in args.domains_tsvs:
            pref = domains_prefix(dpath)
            if pref in per_prefix_domains:
                print(f"[DOMAINS] Warning: duplicate domains TSV for prefix '{pref}'. Overwriting previous mapping.")
            mapping = read_domains(dpath)
            if mapping:
                per_prefix_domains[pref] = mapping

    # Process inputs in the order provided
    for in_fa in args.input_fastas:
        process_one_input(args, in_fa, per_prefix_domains, multi_mode)

    # === Plotting step (optional) ===
    # Collect all output results files
    if multi_mode:
        result_files = [f"{prefix_before_dot(fa)}.LTRs.alns.results" for fa in args.input_fastas]
    else:
        result_files = [args.outfile]

    # Filter to existing files (in case some were skipped entirely)
    result_files = [rf for rf in result_files if os.path.exists(rf)]
    if not args.no_plot:
        if not result_files:
            print("[PLOT] No results found to plot; skipping.", file=sys.stderr)
        else:
            # Single input: recycle the -o prefix (<stem>.density.pdf). Multiple
            # inputs: -o is ignored, so fall back to a fixed generic name.
            plot_out = ("kmer2ltr_density.pdf" if multi_mode
                        else _density_path_for_outfile(args.outfile))
            plot_cmd = [
                sys.executable, str(SCRIPT_DIR / "plot_density.py"),
                "-in", *result_files,
                "-model", "K2P",
                "-miu", str(args.mutation_rate),
                "-out", plot_out,
                "--xmax", "0.2",
                "--bins", "auto",
                "--label-peaks"
            ]
            if args.verbose:
                print("Running:", " ".join(map(str, plot_cmd)))
            subprocess.run(plot_cmd, check=True)
            print(f"Density plot saved as {plot_out}")
    else:
        print("Skipping plotting step (--no-plot).")
