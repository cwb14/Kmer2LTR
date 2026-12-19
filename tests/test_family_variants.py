import pytest

from bench import family_variants
from kmer2ltr import cluster


@pytest.fixture(autouse=True)
def _restore(monkeypatch):
    for name in ("SUPPORT", "COVERAGE", "TIGHT_ID", "MAX_HITS", "SWEEP", "majority_linkage"):
        monkeypatch.setattr(cluster, name, getattr(cluster, name))


@pytest.mark.parametrize("variant, constant, value", [
    ("support=0.25", "SUPPORT", 0.25), ("coverage=0.8", "COVERAGE", 0.8),
    ("tight=0.85", "TIGHT_ID", 0.85), ("hits=1000", "MAX_HITS", 1000),
    ("components", "TIGHT_ID", 0.0)])
def test_a_variant_changes_one_constant(variant, constant, value):
    before = {n: getattr(cluster, n) for n in ("SUPPORT", "COVERAGE", "TIGHT_ID", "MAX_HITS")}
    family_variants.apply(variant)
    after = {n: getattr(cluster, n) for n in before}
    assert after.pop(constant) == value
    before.pop(constant)
    assert after == before


def test_shipped_changes_nothing():
    before = (cluster.SUPPORT, cluster.COVERAGE, cluster.TIGHT_ID, cluster.MAX_HITS,
              cluster.majority_linkage)
    family_variants.apply("shipped")
    assert before == (cluster.SUPPORT, cluster.COVERAGE, cluster.TIGHT_ID, cluster.MAX_HITS,
                      cluster.majority_linkage)


def test_one_sided_drops_the_test_on_the_larger_family():
    sizes = {f"{f}{i}": 100 for f in "AB" for i in range(5)} | {"x": 1}
    links = [(f"{f}{i}", f"{f}{j}", 0.95, 500.0)
             for f in "AB" for i in range(5) for j in range(i + 1, 5)]
    links += [("x", "A0", 0.90, 400.0)] + [("x", f"B{i}", 0.85, 300.0) for i in range(5)]
    assert len(cluster.majority_linkage(sizes, links, [0.80])[0.80]) == 2
    family_variants.apply("one-sided")
    assert len(cluster.majority_linkage(sizes, links, [0.80])[0.80]) == 1


@pytest.mark.parametrize("variant", ["nonsense", "support=", "depth=3"])
def test_an_unknown_variant_is_refused(variant):
    with pytest.raises(SystemExit):
        family_variants.apply(variant)
