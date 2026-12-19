import math

from bench.family_score import clade, curated_names, main, read_clusters, score


def _hits(tmp_path):
    rows = [("e1", "ji_AC1-1#LTR/Copia", 95, 80),
            ("e1", "opie_AC2-2#LTR/Copia", 99, 500),      # best bit score wins
            ("e2", "opie_AC2-2#LTR/Copia", 90, 400),
            ("e3", "ji_AC1-1#LTR/Copia", 79, 900),        # identity below 80
            ("e4", "ji_AC1-1#LTR/Copia", 90, 300),
            ("e5", "chr9-D-120499978#LTR/Copia", 99, 900)]  # an unnamed entry
    p = tmp_path / "hits.tsv"
    p.write_text("".join(f"{q}\t{s}\t{pid}\t500\t600\t{90 if q != 'e4' else 70}\t{bits}\n"
                         for q, s, pid, bits in rows))
    return p


def test_a_curated_name_needs_identity_and_coverage_and_takes_the_best_hit(tmp_path):
    assert curated_names(_hits(tmp_path), "maize") == {"e1": "opie", "e2": "opie"}


def test_library_naming_styles():
    from bench.family_score import NAME_STYLES
    assert NAME_STYLES["arabidopsis"]("ATCOPIA5I") == "ATCOPIA5"
    assert NAME_STYLES["arabidopsis"]("ATCOPIA23_LTR") == "ATCOPIA23"
    assert NAME_STYLES["rice"]("Os0025_INT") == "Os0025"
    assert NAME_STYLES["maize"]("cinful-zeon_AC1-1") == "cinful-zeon"


def test_unknown_and_mixed_clades_are_wildcards():
    assert clade("chr1:1-9#LTR/Gypsy/CRM") == "Gypsy/CRM"
    assert clade("chr1:1-9#LTR/unknown/unknown") is None
    assert clade("chr1:1-9#LTR/Gypsy/mixture") is None
    assert clade("chr1:1-9") is None


def test_purity_and_inverse_purity_pull_in_opposite_directions():
    label = {f"a{i}": "A" for i in range(6)} | {f"b{i}": "B" for i in range(6)}
    lumped = score([sorted(label)], label)
    assert lumped["purity"] == 0.5 and lumped["inverse_purity"] == 1.0
    assert lumped["swallowed"] == 1 and lumped["broken"] == 0
    split = score([[k] for k in label], label)
    assert split["purity"] == 1.0 and math.isclose(split["inverse_purity"], 2 / 12)
    assert split["broken"] == 2
    exact = score([[k for k in label if k[0] == "a"], [k for k in label if k[0] == "b"]], label)
    assert exact["f"] == 1.0 and exact["swallowed"] == exact["broken"] == 0


def test_unlabeled_elements_do_not_count():
    label = {"a0": "A", "a1": "A"}
    assert score([["a0", "x", "y"], ["a1", "z"]], label)["labeled"] == 2
    assert score([["x"], ["y"]], label)["labeled"] == 0


def test_the_command_writes_one_row_per_table(tmp_path, capsys):
    table = tmp_path / "t.tsv"
    table.write_text("e1\te1\ne1\te2\ne3\te3\n")
    assert read_clusters(table) == [["e1", "e2"], ["e3"]]
    assert main([str(table), "--hits", str(_hits(tmp_path)), "--names", "maize"]) == 0
    out = capsys.readouterr().out.splitlines()
    assert len(out) == 2 and out[1].split("\t")[1:3] == ["3", "2"]


def test_an_empty_table_is_skipped(tmp_path, capsys):
    empty, full = tmp_path / "empty.tsv", tmp_path / "t.tsv"
    empty.write_text("")
    full.write_text("e1\te1\n")
    assert main([str(empty), str(full), "--hits", str(_hits(tmp_path)), "--names", "maize"]) == 0
    captured = capsys.readouterr()
    assert len(captured.out.splitlines()) == 2 and "empty" in captured.err


def test_row_order_does_not_change_the_score():
    label = {"a0": "A", "a1": "A", "a2": "A", "b0": "B", "b1": "B", "b2": "B",
             "c0": "C", "c1": "C", "c2": "C", "c3": "C", "c4": "C"}
    families = [["a0", "a1", "b0", "b1", "c0"], ["a2", "b2", "c1", "c2"], ["c3", "c4"]]
    shuffled = [list(reversed(f)) for f in reversed(families)]
    assert score(families, label) == score(shuffled, label)
