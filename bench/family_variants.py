#!/usr/bin/env python3
"""Cluster a consensus-LTR or internal-region FASTA under one variant of the family rule.

The variant changes one thing in `kmer2ltr.cluster` and leaves the rest as shipped:

  shipped          no change
  components       connected components at every identity (the rule before majority linkage)
  one-sided        half of the smaller group linked into the larger is enough for a merge
  support=<x>      SUPPORT
  coverage=<x>     COVERAGE
  tight=<x>        TIGHT_ID
  hits=<n>         MAX_HITS

The FASTA is clustered the way consensus LTRs are, with linkage, whatever it
holds; `components` is how internal regions are clustered. Tables go to
<outdir>/<variant>/ and are scored with bench/family_score.py.
"""
from __future__ import annotations

import argparse
import functools
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from kmer2ltr import cluster  # noqa: E402

_CONSTANTS = {"support": ("SUPPORT", float), "coverage": ("COVERAGE", float),
              "tight": ("TIGHT_ID", float), "hits": ("MAX_HITS", int)}


def apply(variant: str) -> None:
    """Change `kmer2ltr.cluster` in place to the named variant."""
    if variant == "shipped":
        return
    if variant == "components":
        cluster.TIGHT_ID = 0.0
    elif variant == "one-sided":
        cluster.majority_linkage = functools.partial(cluster.majority_linkage, two_sided=False)
    else:
        name, _, value = variant.partition("=")
        if name not in _CONSTANTS or not value:
            raise SystemExit(f"unknown variant: {variant}")
        constant, kind = _CONSTANTS[name]
        setattr(cluster, constant, kind(value))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta", help="<out>.consensus.fa or an internal-region FASTA")
    ap.add_argument("outdir", help="tables are written to <outdir>/<variant>/")
    ap.add_argument("--variant", default="shipped", help="see above (default: shipped)")
    ap.add_argument("--identities", default="0.75,0.80",
                    help="comma-separated identities (default: 0.75,0.80)")
    ap.add_argument("-t", "--threads", type=int, default=1)
    ap.add_argument("-v", "--verbose", action="store_true", help="show the mmseqs output")
    args = ap.parse_args(argv)
    if not cluster.available():
        raise SystemExit("mmseqs is not on PATH")
    apply(args.variant)
    out = Path(args.outdir) / args.variant
    out.mkdir(parents=True, exist_ok=True)
    fasta = out / Path(args.fasta).name
    shutil.copyfile(args.fasta, fasta)
    try:
        cluster.SWEEP = tuple(float(x) for x in args.identities.split(","))
        tables = cluster.cluster(fasta, threads=args.threads, verbose=args.verbose)
    finally:
        fasta.unlink()
    for table in tables:
        print(table)
    return 0 if len(tables) == len(cluster.SWEEP) else 1


if __name__ == "__main__":
    sys.exit(main())
