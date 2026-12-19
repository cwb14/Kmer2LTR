import random
import subprocess
from pathlib import Path

import pytest

from kmer2ltr import cluster

_FASTA = ">a\nACGTACGTACGTACGTACGTACGTACGTACGT\n>b\nACGTACGTACGTACGTACGTACGTACGTACGA\n"


def _fa(tmp_path, name="out.consensus.fa", text=_FASTA):
    p = tmp_path / name
    p.write_text(text)
    return p


def _stub(calls, fail_at=(), write_tsv=True):
    """Stand in for mmseqs: record the command and lay down its output files.

    fail_at names what fails: an identity tag ("0.95") fails the tight-group
    clustering at that identity, "search" fails the representative search.
    """
    def run(cmd, **kw):
        calls.append(cmd)
        step = cmd[1]
        if step == "cluster" and cmd[cmd.index("--min-seq-id") + 1] in fail_at:
            raise subprocess.CalledProcessError(1, cmd)
        if step == "search" and "search" in fail_at:
            raise subprocess.CalledProcessError(1, cmd)
        if step == "createtsv" and write_tsv:
            Path(cmd[5]).write_text("a\ta\na\tb\n")
        if step == "convertalis":
            Path(cmd[5]).write_text("")
        return subprocess.CompletedProcess(cmd, 0)
    return run


def _steps(calls, step):
    return [c for c in calls if c[1] == step]


def test_sweep_runs_every_identity_and_names_each_table(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cluster.subprocess, "run", _stub(calls))
    tsvs = cluster.cluster(_fa(tmp_path), threads=4)
    assert len(tsvs) == len(cluster.SWEEP)
    assert [t.name for t in tsvs] == [
        f"out.consensus_id{v:.2f}_cluster.tsv" for v in cluster.SWEEP]


def test_identities_up_to_the_tight_tier_share_one_clustering_and_one_search(tmp_path, monkeypatch):
    """The family identities are read off a single descent in identity. One
    mmseqs clustering per identity would cost more and would not nest."""
    calls = []
    monkeypatch.setattr(cluster.subprocess, "run", _stub(calls))
    cluster.cluster(_fa(tmp_path), threads=1)
    above = [v for v in cluster.SWEEP if v > cluster.TIGHT_ID]
    assert len(_steps(calls, "cluster")) == 1 + len(above)
    assert len(_steps(calls, "search")) == 1


def test_a_pinned_identity_runs_once(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cluster.subprocess, "run", _stub(calls))
    tsvs = cluster.cluster(_fa(tmp_path), threads=1, min_seq_id=0.85)
    assert len(_steps(calls, "cluster")) == 1 and len(tsvs) == 1
    assert tsvs[0].name == "out.consensus_id0.85_cluster.tsv"


def test_an_identity_above_the_tight_tier_is_clustered_by_connected_components(tmp_path, monkeypatch):
    """Finer than a tight group, so there is nothing to link: these identities
    keep the clustering they always had."""
    calls = []
    monkeypatch.setattr(cluster.subprocess, "run", _stub(calls))
    tsvs = cluster.cluster(_fa(tmp_path), threads=3, min_seq_id=0.98)
    assert [t.name for t in tsvs] == ["out.consensus_id0.98_cluster.tsv"]
    assert _steps(calls, "search") == []
    cmd = _steps(calls, "cluster")[0]
    for flag, value in (("--min-seq-id", "0.98"), ("-c", "0.5"), ("--cov-mode", "0"),
                        ("--cluster-mode", "1"), ("--max-seqs", "20"),
                        ("--mask", "0"), ("-s", "7.5"), ("--threads", "3")):
        assert cmd[cmd.index(flag) + 1] == value, f"{flag} changed"
    assert "--cluster-reassign" not in cmd


def test_without_linkage_every_identity_is_clustered_by_connected_components(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cluster.subprocess, "run", _stub(calls))
    tsvs = cluster.cluster(_fa(tmp_path), threads=3, linkage=False)
    assert len(tsvs) == len(cluster.SWEEP)
    assert _steps(calls, "search") == []
    runs = _steps(calls, "cluster")
    assert len(runs) == len(cluster.SWEEP)
    for cmd in runs:
        assert cmd[cmd.index("--cluster-mode") + 1] == "1"
        assert cmd[cmd.index("--max-seqs") + 1] == "20"
        assert "--cluster-reassign" not in cmd


def test_the_rule_s_parameters_are_passed_verbatim(tmp_path, monkeypatch):
    """Drifting any of these silently changes what a "family" means in the
    output."""
    calls = []
    monkeypatch.setattr(cluster.subprocess, "run", _stub(calls))
    cluster.cluster(_fa(tmp_path), threads=7, min_seq_id=0.8)
    assert _steps(calls, "createdb")[0][-4:] == ["--dbtype", "2", "--shuffle", "0"]
    tight = _steps(calls, "cluster")[0]
    for flag, value in (("--min-seq-id", "0.90"), ("-c", "0.8"), ("--cov-mode", "0"),
                        ("--cluster-mode", "0"),
                        ("--mask", "0"), ("-s", "7.5"), ("--threads", "7")):
        assert tight[tight.index(flag) + 1] == value, f"tight groups: {flag} changed"
    search = _steps(calls, "search")[0]
    for flag, value in (("--min-seq-id", "0.80"), ("-c", "0.5"), ("--cov-mode", "0"),
                        ("--strand", "2"), ("--max-seqs", "300"), ("--mask", "0"),
                        ("-s", "7.5"), ("--threads", "7")):
        assert search[search.index(flag) + 1] == value, f"links: {flag} changed"


def test_mmseqs_scratch_never_survives_a_run(tmp_path, monkeypatch):
    monkeypatch.setattr(cluster.subprocess, "run", _stub([]))
    cluster.cluster(_fa(tmp_path), min_seq_id=0.8)
    left = sorted(p.name for p in tmp_path.iterdir())
    assert left == ["out.consensus.fa", "out.consensus_id0.80_cluster.tsv"], left


def test_scratch_is_removed_even_when_mmseqs_fails(tmp_path, monkeypatch):
    monkeypatch.setattr(cluster.subprocess, "run", _stub([], fail_at=("search",)))
    assert cluster.cluster(_fa(tmp_path), min_seq_id=0.8) == []
    assert [p.name for p in tmp_path.iterdir()] == ["out.consensus.fa"]


def test_one_failing_identity_does_not_abort_the_sweep(tmp_path, monkeypatch):
    """The identities above the tight tier are independent runs -- losing the
    other tables to one bad one would be the expensive mistake."""
    monkeypatch.setattr(cluster.subprocess, "run", _stub([], fail_at=("0.95",)))
    tsvs = cluster.cluster(_fa(tmp_path))
    assert [t.name for t in tsvs] == [
        f"out.consensus_id{v:.2f}_cluster.tsv" for v in cluster.SWEEP if v != 0.95]


def test_a_failed_search_loses_the_family_identities_only(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(cluster.subprocess, "run", _stub([], fail_at=("search",)))
    tsvs = cluster.cluster(_fa(tmp_path))
    assert [t.name for t in tsvs] == [
        f"out.consensus_id{v:.2f}_cluster.tsv" for v in cluster.SWEEP if v > cluster.TIGHT_ID]
    assert "failed building families" in capsys.readouterr().err


def test_a_missing_or_empty_fasta_is_a_warning_not_a_crash(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(cluster.subprocess, "run", _stub([]))
    assert cluster.cluster(tmp_path / "absent.fa") == []
    assert cluster.cluster(_fa(tmp_path, "empty.fa", "")) == []
    assert capsys.readouterr().err.count("nothing to cluster") == 2


def test_a_run_that_writes_no_table_is_reported(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(cluster.subprocess, "run", _stub([], write_tsv=False))
    assert cluster.cluster(_fa(tmp_path), min_seq_id=0.7) == []
    assert "wrote no" in capsys.readouterr().err


def test_a_failed_identity_does_not_leave_the_previous_run_s_table(tmp_path, monkeypatch):
    """A stale table beside fresh ones makes the directory look like a
    complete sweep of the current input while one identity silently describes
    a different one."""
    fa = _fa(tmp_path)
    monkeypatch.setattr(cluster.subprocess, "run", _stub([]))
    first = cluster.cluster(fa)
    assert len(first) == len(cluster.SWEEP)
    for t in first:
        t.write_text("STALE\tSTALE\n")

    monkeypatch.setattr(cluster.subprocess, "run", _stub([], fail_at=("search", "0.98")))
    second = cluster.cluster(fa)
    assert [t.name for t in second] == ["out.consensus_id0.95_cluster.tsv"]
    stale = [p.name for p in tmp_path.glob("*_cluster.tsv")
             if "STALE" in p.read_text()]
    assert stale == [], f"tables left over from the previous run: {stale}"


def test_identities_reports_what_the_sweep_will_attempt():
    """The CLI compares this against what came back to decide whether the sweep
    finished -- and, from that, whether the internal FASTA is safe to drop."""
    assert cluster.identities(None) == cluster.SWEEP
    assert cluster.identities(0.85) == (0.85,)


# --- majority-supported linkage -------------------------------------------

def _two_families(n=5, size=100):
    """Families A and B, each n tight groups of `size`, every pair inside a
    family linked at 0.95."""
    sizes = {f"{f}{i}": size for f in "AB" for i in range(n)}
    links = [(f"{f}{i}", f"{f}{j}", 0.95, 500.0)
             for f in "AB" for i in range(n) for j in range(i + 1, n)]
    return sizes, links


def _family_of(families, group):
    return next(f for f in families if group in f)


def test_one_link_does_not_fuse_two_large_families():
    sizes, links = _two_families()
    links.append(("A0", "B0", 0.85, 300.0))
    fams = cluster.majority_linkage(sizes, links, [0.80])[0.80]
    assert fams == [[f"A{i}" for i in range(5)], [f"B{i}" for i in range(5)]]


def test_without_the_support_test_the_same_link_fuses_them():
    """What connected-component clustering did. Pins that the veto, not the
    link set, is what keeps the two families apart above."""
    sizes, links = _two_families()
    links.append(("A0", "B0", 0.85, 300.0))
    fams = cluster.majority_linkage(sizes, links, [0.80], support=0)[0.80]
    assert len(fams) == 1 and len(fams[0]) == 10


def test_a_group_joins_when_most_of_its_members_are_linked():
    sizes, links = _two_families()
    sizes.update(c0=6, c1=4)
    links += [("c0", "c1", 0.95, 500.0), ("c0", "A0", 0.85, 300.0)]
    fams = cluster.majority_linkage(sizes, links, [0.80])[0.80]
    assert {"c0", "c1"} <= set(_family_of(fams, "A0"))
    assert "B0" not in _family_of(fams, "A0")


def test_a_group_stays_out_when_a_minority_of_its_members_is_linked():
    sizes, links = _two_families()
    sizes.update(c0=6, c1=4)
    links += [("c0", "c1", 0.95, 500.0), ("c1", "A0", 0.85, 300.0)]
    fams = cluster.majority_linkage(sizes, links, [0.80])[0.80]
    assert _family_of(fams, "c0") == ["c0", "c1"]


def test_one_odd_member_cannot_pull_a_whole_family_in():
    """x sits in A and every group of B matches x, as when x carries a nested
    copy of B. All of B is linked into A, but only through one element."""
    sizes, links = _two_families()
    sizes["x"] = 1
    links.append(("x", "A0", 0.90, 400.0))
    links += [("x", f"B{i}", 0.85, 300.0) for i in range(5)]
    fams = cluster.majority_linkage(sizes, links, [0.80])[0.80]
    assert "x" in _family_of(fams, "A0")
    assert "B0" not in _family_of(fams, "A0")


def test_without_the_test_on_the_larger_family_the_odd_member_fuses_them():
    sizes, links = _two_families()
    sizes["x"] = 1
    links.append(("x", "A0", 0.90, 400.0))
    links += [("x", f"B{i}", 0.85, 300.0) for i in range(5)]
    fams = cluster.majority_linkage(sizes, links, [0.80], two_sided=False)[0.80]
    assert len(fams) == 1


def test_a_family_joins_when_enough_of_the_other_side_is_matched_too():
    """The same links spread over half of A's members do join B to A."""
    sizes, links = _two_families()
    links += [(f"A{i}", f"B{j}", 0.85, 300.0) for i in range(3) for j in range(5)]
    fams = cluster.majority_linkage(sizes, links, [0.80])[0.80]
    assert len(fams) == 1


@pytest.mark.parametrize("first, second", [("g1", "g2"), ("g2", "g1")])
def test_within_one_identity_the_better_scoring_link_merges_first(first, second):
    """g0 can join either neighbour but not both. The higher score decides,
    whatever the groups are called."""
    sizes = {"g0": 3, "g4": 2, first: 10, second: 10}
    links = [("g0", "g4", 0.90, 4239.0), ("g0", first, 0.90, 4046.0),
             ("g0", second, 0.90, 3507.0)]
    fams = cluster.majority_linkage(sizes, links, [0.80])[0.80]
    assert sorted(fams) == sorted([sorted(["g0", "g4", first]), [second]])


def test_a_lone_element_joins_its_closest_family_without_bridging():
    """A single copy matching two families is placed with the more similar one
    and the families stay apart: it can join, it cannot connect."""
    sizes, links = _two_families()
    sizes["x"] = 1
    links += [("x", "B0", 0.82, 200.0), ("x", "A0", 0.90, 400.0)]
    fams = cluster.majority_linkage(sizes, links, [0.80])[0.80]
    assert "x" in _family_of(fams, "A0")
    assert "B0" not in _family_of(fams, "A0")


def test_a_link_below_the_threshold_is_not_used():
    sizes, links = _two_families()
    sizes["x"] = 1
    links.append(("x", "A0", 0.78, 200.0))
    fams = cluster.majority_linkage(sizes, links, [0.80, 0.75])
    assert _family_of(fams[0.80], "x") == ["x"]
    assert "x" in _family_of(fams[0.75], "A0")


def _random_graph(seed, n=60, n_links=400):
    rng = random.Random(seed)
    sizes = {f"g{i:02d}": rng.choice([1, 1, 1, 2, 5, 20, 100]) for i in range(n)}
    names = sorted(sizes)
    links = [(*rng.sample(names, 2), round(rng.uniform(0.70, 0.99), 3), rng.uniform(50, 900))
             for _ in range(n_links)]
    return sizes, links


@pytest.mark.parametrize("seed", range(5))
def test_families_nest_across_identities(seed):
    """A family at one identity is contained in one family at every lower
    identity: a stricter threshold can only split. This holds for the
    identities that go through linkage, which `cluster` limits to TIGHT_ID."""
    sizes, links = _random_graph(seed)
    fams = cluster.majority_linkage(sizes, links, cluster.SWEEP)
    ordered = sorted(fams, reverse=True)
    for hi, lo in zip(ordered, ordered[1:]):
        owner = {g: i for i, f in enumerate(fams[lo]) for g in f}
        for family in fams[hi]:
            assert len({owner[g] for g in family}) == 1, (hi, lo, family)


@pytest.mark.parametrize("seed", range(5))
def test_the_order_links_arrive_in_does_not_matter(seed):
    sizes, links = _random_graph(seed)
    expected = cluster.majority_linkage(sizes, links, [0.75, 0.90])
    shuffled = links[:]
    random.Random(seed + 100).shuffle(shuffled)
    flipped = [(b, a, identity, score) for a, b, identity, score in shuffled]
    assert cluster.majority_linkage(sizes, flipped + shuffled, [0.75, 0.90]) == expected


def test_every_group_is_reported_exactly_once():
    sizes, links = _random_graph(11)
    links.append(("g00", "g00", 0.99, 900.0))            # a self hit is not a link
    for fams in cluster.majority_linkage(sizes, links, [0.70, 0.98]).values():
        assert sorted(g for f in fams for g in f) == sorted(sizes)


# --- real mmseqs ----------------------------------------------------------

def _mutate(seq, rate, rng):
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c
                   for c in seq)


def _revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def _read(tsv):
    members = {}
    for line in tsv.read_text().splitlines():
        rep, member = line.split("\t")
        members.setdefault(rep, set()).add(member)
    return list(members.values())


@pytest.mark.skipif(not cluster.available(), reason="mmseqs not on PATH")
def test_real_mmseqs_clusters_identical_sequences_together(tmp_path):
    """The stubbed tests pin the commands; this one pins that the commands
    actually do what the rest of the tool assumes they do."""
    rng = random.Random(3)
    ltr = "".join(rng.choice("ACGT") for _ in range(240))
    far = "".join(rng.choice("ACGT") for _ in range(240))
    fa = _fa(tmp_path, text="".join(f">e{i}\n{ltr}\n" for i in range(3)) + f">far\n{far}\n")
    tsvs = cluster.cluster(fa, threads=1, min_seq_id=0.9)
    assert len(tsvs) == 1
    fams = _read(tsvs[0])
    assert {"e0", "e1", "e2"} in fams and {"far"} in fams
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "out.consensus.fa", "out.consensus_id0.90_cluster.tsv"]


@pytest.mark.skipif(not cluster.available(), reason="mmseqs not on PATH")
def test_real_mmseqs_recovers_planted_families(tmp_path):
    """Two unrelated families, one member stored reverse-complemented, one old
    copy too diverged for the tight tier, and an unrelated decoy."""
    rng = random.Random(5)
    base = {f: "".join(rng.choice("ACGT") for _ in range(600)) for f in "AB"}
    seqs = {f"{f}{i}": _mutate(base[f], 0.02, rng) for f in "AB" for i in range(8)}
    seqs["A_rc"] = _revcomp(_mutate(base["A"], 0.02, rng))
    seqs["A_old"] = _mutate(base["A"], 0.12, rng)
    seqs["decoy"] = "".join(rng.choice("ACGT") for _ in range(600))
    fa = _fa(tmp_path, text="".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    tsvs = cluster.cluster(fa, threads=2)
    assert len(tsvs) == len(cluster.SWEEP)
    by_id = {t.name.split("_id")[1][:4]: _read(t) for t in tsvs}

    family_a = {f"A{i}" for i in range(8)} | {"A_rc"}
    family_b = {f"B{i}" for i in range(8)}
    assert family_a | {"A_old"} in by_id["0.80"]
    assert family_b in by_id["0.80"] and {"decoy"} in by_id["0.80"]
    assert family_a in by_id["0.90"] and {"A_old"} in by_id["0.90"]
