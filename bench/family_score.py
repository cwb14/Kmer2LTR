#!/usr/bin/env python3
"""Score family cluster tables against curated family names.

Each element gets the name of its best library hit (highest bit score) among hits
with identity >= 80% to an entry that covers >= 80% of its consensus LTR (blastn
qcovs); elements with no such hit are left out. Clade purity leaves out unknown
and mixed clades. For every cluster table:

  purity          labeled elements carrying the majority name of their family
  inverse purity  labeled elements inside the family that holds most of their name
  F               harmonic mean of the two
  swallowed       curated names (>= 5 elements) whose main family is led by another name
  broken          curated names (>= 5 elements) with < 80% of their elements in one family

The hits table is blastn tabular output of the consensus LTRs against the LTR
entries of a curated library:

  blastn -task dc-megablast -query <out>.consensus.fa -db <library> -evalue 1e-10 \\
    -max_target_seqs 5 -outfmt '6 qseqid sseqid pident length qlen qcovs bitscore'
"""
import argparse
import re
import sys
from collections import Counter, defaultdict

# How a library entry names its family.
NAME_STYLES = {
    "maize": lambda n: None if re.match(r"^chr\d+-[A-Z]-\d+$", n) else n.split("_")[0],
    "rice": lambda n: re.sub(r"_(LTR|INT)$", "", n),
    "arabidopsis": lambda n: re.sub(r"(_?LTR|_?I)$", "", n),
}


def read_clusters(path):
    """[[member, ...], ...] from a (representative, member) table."""
    families = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            rep, member = line.rstrip("\n").split("\t")
            families[rep].append(member)
    return list(families.values())


def curated_names(path, style, min_identity=80.0, min_coverage=80.0):
    """{element: curated family name} from the blastn table."""
    name_of = NAME_STYLES[style]
    best = {}
    with open(path) as fh:
        for line in fh:
            query, subject, identity, _, _, coverage, bits = line.rstrip("\n").split("\t")
            if float(identity) < min_identity or float(coverage) < min_coverage:
                continue
            name = name_of(subject.split("#")[0])
            if name is not None and (query not in best or float(bits) > best[query][0]):
                best[query] = (float(bits), name)
    return {query: name for query, (_, name) in best.items()}


def clade(element):
    """Superfamily/clade from an `id#LTR/Superfamily/Clade` header, or None."""
    parts = element.split("#", 1)[1].split("/") if "#" in element else []
    if len(parts) < 3 or any(p.lower() in ("unknown", "mixture") for p in parts):
        return None
    return f"{parts[1]}/{parts[2]}"


def score(families, label):
    """Purity statistics of `families` against {element: label}.

    Ties are broken by name, so the result does not depend on row order.
    """
    families = sorted(sorted(members) for members in families)
    labeled = pure = 0
    lead, by_label = {}, defaultdict(Counter)
    for i, members in enumerate(families):
        counts = Counter(label[m] for m in members if label.get(m) is not None)
        if not counts:
            continue
        labeled += sum(counts.values())
        lead[i], top = max(counts.items(), key=lambda kv: (kv[1], kv[0]))
        pure += top
        for name, n in counts.items():
            by_label[name][i] = n
    if not labeled:
        return dict(labeled=0, purity=float("nan"), inverse_purity=float("nan"), f=float("nan"),
                    names=0, swallowed=0, broken=0)
    main = {name: max(c.items(), key=lambda kv: (kv[1], -kv[0])) for name, c in by_label.items()}
    inverse = sum(n for _, n in main.values())
    big = [name for name, c in by_label.items() if sum(c.values()) >= 5]
    purity, inverse_purity = pure / labeled, inverse / labeled
    return dict(
        labeled=labeled, purity=purity, inverse_purity=inverse_purity,
        f=2 * purity * inverse_purity / (purity + inverse_purity),
        names=len(big),
        swallowed=sum(1 for name in big if lead[main[name][0]] != name),
        broken=sum(1 for name in big if main[name][1] / sum(by_label[name].values()) < 0.8))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("clusters", nargs="+", help="<out>.consensus_id<ID>_cluster.tsv table(s)")
    ap.add_argument("--hits", required=True, help="blastn table of consensus LTRs vs a curated library")
    ap.add_argument("--names", required=True, choices=sorted(NAME_STYLES),
                    help="how the library names its families")
    args = ap.parse_args(argv)
    curated = curated_names(args.hits, args.names)
    cols = ["table", "elements", "families", "single_copy", "largest", "clade_purity",
            "labeled", "purity", "inverse_purity", "F", "names", "swallowed", "broken"]
    print("\t".join(cols))
    for path in args.clusters:
        families = read_clusters(path)
        n = sum(map(len, families))
        if not n:
            print(f"warning: {path} is empty, skipped", file=sys.stderr)
            continue
        by_clade = score(families, {m: clade(m) for members in families for m in members})
        s = score(families, curated)
        print("\t".join(map(str, [
            path, n, len(families), f"{sum(len(f) == 1 for f in families) / n:.4f}",
            f"{max(map(len, families)) / n:.4f}", f"{by_clade['purity']:.4f}", s["labeled"],
            f"{s['purity']:.4f}", f"{s['inverse_purity']:.4f}", f"{s['f']:.4f}",
            s["names"], s["swallowed"], s["broken"]])))
    return 0


if __name__ == "__main__":
    sys.exit(main())
