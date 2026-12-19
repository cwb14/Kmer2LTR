"""Family clustering of the per-element sequences Kmer2LTR derives.

Clustering consensus LTRs groups elements into families; clustering internal
regions is a mostly independent check on that grouping. Consensus LTRs follow
three steps:

1. Tight groups. mmseqs set cover at TIGHT_ID or more over at least
   TIGHT_COVERAGE of both sequences.
2. Representative links. Each representative is searched against all the
   others, both strands. A link is an alignment at the family identity or more
   over at least COVERAGE of both sequences.
3. Majority-supported linkage. Links are taken from the most similar downward.
   Two groups merge once, on each side, the members that sit in a tight group
   linked into the other side add up to at least SUPPORT of the smaller group.

Step 3 replaces connected-component clustering, under which one linking pair
is enough to fuse two families of any size, and which at genome scale returned
what the search heuristics happened to list rather than what the rule says.
The pass is a single descent in identity, so among the identities up to
TIGHT_ID the family set at one identity is a refinement of the set at any
lower one.

Identities above TIGHT_ID are finer than a tight group and are clustered as
before, by connected components over links at that identity.

Internal regions are clustered by connected components at every identity. An
internal region can carry nested copies of other families, so a match between
two of them need not mean the two elements are related, and linkage built on
those matches mixed clades in a nested genome.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

# --min-seq-id sets the DEPTH of the clustering rather than its correctness:
# low values lump at the lineage level, high values split toward recent bursts.
# Different downstream questions want different depths, so the whole sweep is
# kept rather than one value picked. 1.00 is degenerate (one cluster per
# sequence); 0.98 is the practical near-identical tier.
SWEEP = (0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.98)

# A link needs the family identity over at least half of both sequences. LTRs
# of one family differ in length by indels, so 0.8 of both splits families
# (most curated names broken in Arabidopsis, rice and maize); 0.8 of the
# shorter alone joins unrelated families through shared segments.
COVERAGE = 0.5

# Tight groups stand in for their members in steps 2 and 3, so a member has to
# be close to its representative in sequence and in extent. They also bound the
# search: a burst of near-identical copies collapses to one representative.
# 0.85 and 0.95 here moved the family score by at most 0.04 either way.
# mmseqs clusters in cascaded steps, so about 1 member in 20 matched an
# intermediate representative and is further than this from its final one;
# moving those members out changed the family score by at most 0.003.
TIGHT_ID = 0.90
TIGHT_COVERAGE = 0.8

# A merge needs half of the smaller group linked into the larger, and as many
# members of the larger linked back. The second half matters: without it one
# element that matches a whole other family (an internal region carrying a
# nested copy of it, say) pulls that family in.
SUPPORT = 0.5

# Hits kept per representative (the mmseqs default). On maize B73 the families
# built from 300 hits and from all hits scored within 0.001 of each other.
MAX_HITS = 300

# Connected-component clustering lists this many candidates per sequence, the
# number `mmseqs easy-cluster` passes, so identities above TIGHT_ID and
# internal regions come out as they did when that command ran them.
COMPONENT_HITS = 20

_SEARCH = ("--mask", "0", "-s", "7.5")


def available() -> bool:
    """True if mmseqs is on PATH."""
    return shutil.which("mmseqs") is not None


def identities(min_seq_id: float | None) -> tuple[float, ...]:
    """The identities `cluster` will attempt."""
    return (min_seq_id,) if min_seq_id is not None else SWEEP


def majority_linkage(sizes, links, thresholds, support: float = SUPPORT,
                     two_sided: bool = True):
    """Join tight groups into families at each identity threshold.

    sizes: {group: member count}. links: (group_a, group_b, identity, score),
    any order, duplicates allowed (the best per pair is used). Returns
    {threshold: [[group, ...], ...]}, each family a sorted list of groups.

    two_sided=False drops the test on the larger group, for comparison only.

    Links are processed one identity level at a time, highest first. Within a
    level all links are registered first, merges are then tried link by link
    from the best score down, and each group a merge produced is re-tested
    against its neighbours afterwards. The result does not depend on the order
    links arrive in. Those re-tests run in name order, the one place a name
    can decide between two merges that exclude each other.
    """
    names = sorted(sizes)
    index = {n: i for i, n in enumerate(names)}
    size = [sizes[n] for n in names]
    n_groups = len(names)

    best = {}
    for a, b, identity, score in links:
        i, j = index[a], index[b]
        if i == j:
            continue
        key = (i, j) if i < j else (j, i)
        value = (identity, score)
        if key not in best or value > best[key]:
            best[key] = value
    levels = defaultdict(list)
    for (i, j), (identity, score) in best.items():
        levels[identity].append((-score, i, j))

    parent = list(range(n_groups))
    weight = size[:]                          # members per family, at its root
    held = [[i] for i in range(n_groups)]     # tight groups per family, at its root
    # linked[g][h]: tight groups of family g with a link into family h, and
    # linked_weight[g][h] their member count. sources[h]: the families g that
    # hold an entry for h, so a merge can re-key them without a scan.
    linked = [dict() for _ in range(n_groups)]
    linked_weight = [dict() for _ in range(n_groups)]
    sources = [set() for _ in range(n_groups)]

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def add(g, h, groups, w):
        have = linked[g].get(h)
        if have is None:
            linked[g][h] = groups
            linked_weight[g][h] = w
            sources[h].add(g)
            return
        if len(have) < len(groups):
            have, groups = groups, have
            linked[g][h] = have
            linked_weight[g][h] = w
        for u in groups:
            if u not in have:
                have.add(u)
                linked_weight[g][h] += size[u]

    def merge(r, o):
        if len(linked[r]) + len(sources[r]) < len(linked[o]) + len(sources[o]):
            r, o = o, r
        parent[o] = r
        weight[r] += weight[o]
        held[r] += held[o]
        held[o] = []
        out, out_weight = linked[o], linked_weight[o]
        linked[o], linked_weight[o] = {}, {}
        for h, groups in out.items():
            sources[h].discard(o)
            if h != r:
                add(r, h, groups, out_weight[h])
        if o in linked[r]:
            del linked[r][o], linked_weight[r][o]
        for g in sources[o]:
            if g != r:
                add(g, r, linked[g].pop(o), linked_weight[g].pop(o))
        sources[o] = set()
        sources[r].discard(o)
        sources[r].discard(r)
        return r

    def supported(g, h):
        if (weight[g], g) > (weight[h], h):
            g, h = h, g
        need = support * weight[g]
        out, back = linked_weight[g].get(h, 0), linked_weight[h].get(g, 0)
        return out > 0 and out >= need and (back >= need or not two_sided)

    def settle(batch):
        retest = []

        def attempt(g, h):
            g, h = find(g), find(h)
            if g != h and supported(g, h):
                r = merge(g, h)
                retest.extend((r, t) for t in sorted(set(linked[r]) | sources[r], reverse=True))

        for _, i, j in batch:
            attempt(i, j)
        while retest:
            attempt(*retest.pop())

    def families():
        return sorted(sorted(names[u] for u in held[r])
                      for r in range(n_groups) if parent[r] == r)

    result = {}
    todo = sorted(set(thresholds), reverse=True)
    for identity in sorted(levels, reverse=True):
        while todo and identity < todo[0]:
            result[todo.pop(0)] = families()
        if not todo:
            break
        batch = sorted(levels[identity])
        for _, i, j in batch:
            g, h = find(i), find(j)
            if g != h:
                add(g, h, {i}, size[i])
                add(h, g, {j}, size[j])
        settle(batch)
    for threshold in todo:
        result[threshold] = families()
    return result


def _mmseqs(args, verbose: bool) -> None:
    cmd = ["mmseqs", *map(str, args)]
    if verbose:
        print("  " + " ".join(cmd), file=sys.stderr)
    subprocess.run(cmd, check=True,
                   stdout=None if verbose else subprocess.DEVNULL,
                   stderr=None if verbose else subprocess.DEVNULL)


def _groups(work: Path, identity: float, tight: bool, threads: int, verbose: bool):
    """{representative: [members]} from one mmseqs clustering at `identity`.

    tight: set cover over TIGHT_COVERAGE of both sequences. Otherwise
    connected components over links at `identity`.
    """
    tag = f"{identity:.2f}"
    clu, tsv = work / f"clu_{tag}", work / f"clu_{tag}.tsv"
    rule = (["-c", f"{TIGHT_COVERAGE:g}", "--cov-mode", "0", "--cluster-mode", "0"] if tight else
            ["-c", f"{COVERAGE:g}", "--cov-mode", "0", "--cluster-mode", "1",
             "--max-seqs", COMPONENT_HITS])
    _mmseqs(["cluster", work / "db", clu, work / "tmp", "--min-seq-id", tag,
             *rule, *_SEARCH, "--threads", threads], verbose)
    _mmseqs(["createtsv", work / "db", work / "db", clu, tsv], verbose)
    groups = defaultdict(list)
    if tsv.exists():
        with open(tsv) as fh:
            for line in fh:
                rep, member = line.rstrip("\n").split("\t")
                groups[rep].append(member)
    return groups


def _representative_links(work: Path, identity: float, threads: int, verbose: bool):
    """(rep_a, rep_b, identity, bit score) for representatives of the TIGHT_ID groups."""
    clu, rep, hits = work / f"clu_{TIGHT_ID:.2f}", work / "rep", work / "hits.tsv"
    _mmseqs(["createsubdb", clu, work / "db", rep], verbose)
    _mmseqs(["createsubdb", clu, work / "db_h", f"{rep}_h"], verbose)
    _mmseqs(["search", rep, rep, work / "res", work / "tmp", "--search-type", "3",
             "--strand", "2", "--min-seq-id", f"{identity:.2f}",
             "-c", f"{COVERAGE:g}", "--cov-mode", "0", "--max-seqs", MAX_HITS,
             *_SEARCH, "--threads", threads], verbose)
    _mmseqs(["convertalis", rep, rep, work / "res", hits, "--search-type", "3",
             "--format-output", "query,target,fident,bits"], verbose)
    if not hits.exists():
        return
    with open(hits) as fh:
        for line in fh:
            a, b, identity_, bits = line.rstrip("\n").split("\t")
            yield a, b, float(identity_), float(bits)


def _write(tsv: Path, families) -> None:
    """families: [(representative, [members])]; largest family first."""
    with open(tsv, "w") as fh:
        for rep, members in sorted(families, key=lambda f: (-len(f[1]), f[0])):
            for member in members:
                fh.write(f"{rep}\t{member}\n")


def cluster(fasta, threads: int = 1, min_seq_id: float | None = None,
            verbose: bool = False, linkage: bool = True) -> list[Path]:
    """Cluster a FASTA over the identity sweep; return the cluster TSVs written.

    One `<stem>_id<ID>_cluster.tsv` per identity (representative, member), or a
    single file when `min_seq_id` pins one. mmseqs' scratch is removed after
    every run, including the failing ones.

    Identities up to TIGHT_ID share the tight groups and the representative
    search, so they succeed or fail together. Each higher identity is its own
    mmseqs run; one that fails is reported and skipped. With linkage=False
    every identity is clustered by connected components.
    """
    fasta = Path(fasta)
    if not fasta.exists() or fasta.stat().st_size == 0:
        print(f"Kmer2LTR: warning: nothing to cluster in {fasta}", file=sys.stderr)
        return []

    wanted = identities(min_seq_id)
    base = fasta.with_suffix("")                             # elements.consensus
    tables = {v: Path(f"{base.with_name(f'{base.name}_id{v:.2f}')}_cluster.tsv")
              for v in wanted}
    # Remove any table from an earlier run FIRST. If an identity fails, the
    # stale file would otherwise survive beside fresh ones and the directory
    # would look like a complete sweep of the current input.
    for tsv in tables.values():
        tsv.unlink(missing_ok=True)

    linked_ids = [v for v in wanted if linkage and v <= TIGHT_ID]
    work = Path(tempfile.mkdtemp(prefix=f".{fasta.stem}_mmseqs_", dir=str(fasta.parent)))
    done, failed = set(), set()
    try:
        # The type is stated: mmseqs guesses protein for a FASTA rich in
        # ambiguity codes and then compares the sequences as protein. Input
        # order is kept, as `mmseqs easy-cluster` keeps it.
        _mmseqs(["createdb", fasta, work / "db", "--dbtype", "2", "--shuffle", "0"], verbose)
        if linked_ids:
            try:
                groups = _groups(work, TIGHT_ID, True, threads, verbose)
                links = (_representative_links(work, min(linked_ids), threads, verbose)
                         if groups else ())
                sizes = {rep: len(members) for rep, members in groups.items()}
                for value, fams in majority_linkage(sizes, links, linked_ids, SUPPORT).items():
                    if not fams:
                        continue
                    _write(tables[value], [
                        (max(reps, key=lambda r: (sizes[r], r)),
                         [m for r in reps for m in groups[r]]) for reps in fams])
                    done.add(value)
            except subprocess.CalledProcessError as exc:
                print(f"Kmer2LTR: warning: mmseqs failed building families at "
                      f"--min-seq-id {', '.join(f'{v:.2f}' for v in linked_ids)} "
                      f"(exit {exc.returncode}); continuing", file=sys.stderr)
                failed.update(linked_ids)
        for value in wanted:
            if value in linked_ids:
                continue
            try:
                groups = _groups(work, value, False, threads, verbose)
            except subprocess.CalledProcessError as exc:
                print(f"Kmer2LTR: warning: mmseqs failed at --min-seq-id {value:.2f} "
                      f"(exit {exc.returncode}); continuing", file=sys.stderr)
                failed.add(value)
                continue
            if groups:
                _write(tables[value], groups.items())
                done.add(value)
    except subprocess.CalledProcessError as exc:
        print(f"Kmer2LTR: warning: mmseqs could not read {fasta.name} "
              f"(exit {exc.returncode})", file=sys.stderr)
        failed.update(wanted)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    written = []
    for value in wanted:
        if value in done and tables[value].exists():
            written.append(tables[value])
        else:
            tables[value].unlink(missing_ok=True)
            if value not in failed:
                print(f"Kmer2LTR: warning: mmseqs wrote no {tables[value].name}", file=sys.stderr)
    return written
