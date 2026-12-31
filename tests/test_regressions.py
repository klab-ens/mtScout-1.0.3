"""Regression coverage for the six defects identified in the 2026-12-29 review."""
from collections import Counter
import gzip
from types import SimpleNamespace

import numpy as np
import pytest

from mtscout import cohort, pipeline, sample
from mtscout.annotate import Databases
from mtscout.reference import load


@pytest.fixture(scope="module")
def mouse():
    ref = load("mouse")
    return ref, Databases(ref)


def variant(passed=True, af=0.1):
    return dict(pos=100, ref="A", alt="G", name="m.100A>G", gene="-", consequence="noncoding",
                protein="", known="", clinvar="", af=af, type="SNV", **{"pass": passed},
                filter="PASS" if passed else "StrandBias")


def result(name, variants, covered=True, group=""):
    return dict(id=name, group=group, variants=variants, covered=np.full(200, covered))


def test_filtered_call_is_missing_instead_of_a_carrier():
    rows = cohort.matrix([result("A", [variant()]), result("B", [variant(False, 0.3)])])
    assert rows[0]["levels"] == [0.1, None]


def test_group_comparison_excludes_filtered_sample_from_denominator():
    results = [result("A1", [variant()], group="A"), result("A2", [], group="A"),
               result("A3", [variant(False, 0.3)], group="A"),
               result("B1", [variant(af=0.2)], group="B"), result("B2", [variant(af=0.4)], group="B")]
    rows = cohort.group_tests(results, cohort.matrix(results), control="A")
    assert len(rows) == 1
    assert rows[0]["carriers_a"] == "1/2" and rows[0]["carriers_b"] == "2/2"
    assert rows[0]["mean_a"] == pytest.approx(0.05)


def test_filtered_only_variant_does_not_enter_matrix():
    assert cohort.matrix([result("A", [variant(False)])]) == []


def test_callable_reference_is_zero_and_undercovered_pass_call_is_missing():
    rows = cohort.matrix([result("A", [variant()]), result("B", []),
                          result("C", [variant()], covered=False)])
    assert rows[0]["levels"] == [0.1, 0.0, None]


def finished_at_depth(mouse, depth, min_depth=20, platform="short"):
    ref, db = mouse
    ev = SimpleNamespace(depth=np.full(ref.L, depth))
    return sample.finish(dict(id="B", group="B", r1="B.fastq"), ref, db,
                         dict(sample.DEFAULTS, min_depth=min_depth, platform_used=platform),
                         ev, [], [], Counter(reads=depth, mapped=depth), {})


def test_ten_read_site_is_missing_at_default_twenty_read_threshold(mouse):
    r = finished_at_depth(mouse, 10)
    rows = cohort.matrix([result("A", [variant()]), r])
    assert rows[0]["levels"] == [0.1, None]


@pytest.mark.parametrize("threshold,depth,expected", [(20, 19, False), (20, 20, True),
                                                      (50, 20, False), (5, 5, True)])
def test_callability_uses_configured_minimum(mouse, threshold, depth, expected):
    r = finished_at_depth(mouse, depth, threshold)
    assert bool(r["covered"].all()) == expected
    assert r["callable"] == (mouse[0].L if expected else 0)
    assert r["qc"]["breadth"] == float(expected)


def test_assembly_remains_callable_at_one_observation(mouse):
    r = finished_at_depth(mouse, 1, platform="assembly")
    assert r["covered"].all() and r["callable"] == mouse[0].L


def write_fastq(path, names, newline="\n"):
    text = "".join("@" + name + "\nACGT\n+\nIIII\n" for name in names).replace("\n", newline)
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt", newline="") as fh:
            fh.write(text)
    else:
        path.write_text(text)


@pytest.mark.parametrize("n1,n2", [(2, 1), (1, 2), (0, 1), (1, 0)])
def test_unequal_pair_counts_rejected(tmp_path, n1, n2):
    a, b = tmp_path / "R1.fastq", tmp_path / "R2.fastq"
    write_fastq(a, [f"read{i}" for i in range(n1)])
    write_fastq(b, [f"read{i}" for i in range(n2)])
    with pytest.raises(ValueError, match="unequal record counts"):
        list(sample.fragments(dict(r1=str(a), r2=str(b)), Counter()))


def test_wrong_read_ids_rejected(tmp_path):
    a, b = tmp_path / "R1.fastq", tmp_path / "R2.fastq"
    write_fastq(a, ["read1"])
    write_fastq(b, ["different_read"])
    with pytest.raises(ValueError, match="read IDs differ"):
        list(sample.fragments(dict(r1=str(a), r2=str(b)), Counter()))


@pytest.mark.parametrize("left,right", [("read1", "read1"), ("read1/1", "read1/2"),
                                       ("read1 1:N:0:ACGT", "read1 2:N:0:ACGT"),
                                       ("read1/1 1:N:0:ACGT", "read1/2 2:N:0:ACGT")])
@pytest.mark.parametrize("suffix,newline", [(".fastq", "\n"), (".fastq.gz", "\r\n")])
def test_valid_pair_formats(tmp_path, left, right, suffix, newline):
    a, b = tmp_path / ("R1" + suffix), tmp_path / ("R2" + suffix)
    write_fastq(a, [left], newline)
    write_fastq(b, [right], newline)
    pairs = list(sample.fragments(dict(r1=str(a), r2=str(b)), Counter()))
    assert len(pairs) == 1 and [read[0] for read in pairs[0]] == ["ACGT", "ACGT"]
    assert pairs[0][0][1].tolist() == [40] * 4


@pytest.mark.parametrize("left,right", [("read1/2", "read1/1"),
                                       ("read1 2:N:0:X", "read1 1:N:0:X"),
                                       ("read1/1 2:N:0:X", "read1/2")])
def test_invalid_mate_annotations_rejected(tmp_path, left, right):
    a, b = tmp_path / "R1.fastq", tmp_path / "R2.fastq"
    write_fastq(a, [left])
    write_fastq(b, [right])
    with pytest.raises(ValueError, match="mate annotations"):
        list(sample.fragments(dict(r1=str(a), r2=str(b)), Counter()))


@pytest.mark.parametrize("text,reason", [("@x\nACGT\n+\n", "incomplete"),
                                        ("x\nACGT\n+\nIIII\n", "identifier"),
                                        ("@x\nACGT\n-\nIIII\n", "separator"),
                                        ("@x\nACGT\n+\nIII\n", "lengths"),
                                        ("@x\nACGT\n+\n III\n", "quality character")])
def test_malformed_fastq_rejected(tmp_path, text, reason):
    p = tmp_path / "bad.fastq"
    p.write_text(text)
    with pytest.raises(ValueError, match=reason):
        list(sample.fastq(str(p)))


def test_single_end_fastq_api_unchanged(tmp_path):
    p = tmp_path / "reads.fastq"
    write_fastq(p, ["read1", "read2"])
    reads = list(sample.fastq(str(p)))
    assert len(reads) == 2 and reads[0][0] == "ACGT"
    assert reads[0][1].tolist() == [40] * 4
    assert len(list(sample.fragments(dict(r1=str(p), r2=""), Counter()))) == 2


def test_custom_fasta_handles_supported_read_rearrangement(tmp_path, mouse):
    p = tmp_path / "custom.fa"
    p.write_text(">custom\n" + mouse[0].seq + "\n")
    ref = load("mouse", str(p))
    assert ref.oriH is None and ref.oriL is None
    ev = sample.Evidence(ref.L)
    ev.juncs[(7999, 1, 12001, 1)] = {0, 1, 2}
    ev.start.update({0: (100, 1), 1: (200, 1), 2: (300, 1)})
    ev.finish()
    calls = sample.call_sv(ev, ref, dict(sample.DEFAULTS, platform_used="short"), SimpleNamespace(extra=None))
    assert len(calls) == 1 and calls[0]["type"] == "deletion" and calls[0]["size"] == 4001


@pytest.mark.parametrize("ids", [["x", "x", "x_2"], ["x_2", "x", "x"], ["x", "x"]])
def test_duplicate_ids_rejected_without_renaming(tmp_path, ids):
    p = tmp_path / "a.fastq"
    write_fastq(p, ["read1"])
    inputs = [dict(id=name, r1=str(p), r2="", group="") for name in ids]
    with pytest.raises(ValueError, match="Duplicate sample ID"):
        pipeline.expand(inputs)
    assert [s["id"] for s in inputs] == ids


def test_sanitized_output_name_collision_rejected(tmp_path):
    p = tmp_path / "a.fastq"
    write_fastq(p, ["read1"])
    with pytest.raises(ValueError, match="same output filename"):
        pipeline.expand([dict(id=name, r1=str(p)) for name in ["mouse one", "mouse?one"]])


def test_unique_ids_preserved(tmp_path):
    p = tmp_path / "a.fastq"
    write_fastq(p, ["read1"])
    ids = ["GroupA-01", "GroupB-01", "x", "x_2"]
    assert [s["id"] for s in pipeline.expand([dict(id=name, r1=str(p)) for name in ids])] == ids


def test_duplicate_ids_fail_before_output_creation(tmp_path):
    p = tmp_path / "a.fastq"
    write_fastq(p, ["read1"])
    out = tmp_path / "outputs"
    with pytest.raises(ValueError, match="Duplicate sample ID"):
        pipeline.run([dict(id="same", r1=str(p))] * 2, str(out), threads=1)
    assert not out.exists()
