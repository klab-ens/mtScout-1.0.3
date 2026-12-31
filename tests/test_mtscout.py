import numpy as np
import pytest

from mtscout import events as E, sample as S, simulate as M
from mtscout.annotate import Databases, cds_of, effect, translate
from mtscout.cohort import rank_test
from mtscout.reference import load, revcomp


@pytest.fixture(scope="module", params=["mouse", "human"])
def g(request):
    ref = load(request.param)
    return ref, Databases(ref), E.Aligner(ref, "asm")


def contig(g, seq):
    ref, db, al = g
    return S.analyse_contig(dict(id="x", r1="x"), "x", seq, ref, db, S.DEFAULTS, al=al)


def test_reading_frames(g):
    for f in g[0].features:
        if f.kind == "CDS":
            p = translate(cds_of(g[0], f))
            assert p[0] == "M" and p[-1] == "*" and "*" not in p[:-1], f.name


@pytest.mark.parametrize("rot", [0, 1, 7000, 16000])
@pytest.mark.parametrize("rc", [False, True])
def test_rotation_and_strand(g, rot, rc):
    ref = g[0]
    s = M.mutate(ref, snvs=[(5024, "G" if ref.base(5024) != "G" else "A")])
    s = s[rot:] + s[:rot]
    r = contig(g, revcomp(s) if rc else s)
    assert [v["pos"] for v in r["variants"]] == [5024] and not r["svs"]


@pytest.mark.parametrize("sv,kind,size", [(("del", 8000, 12000), "deletion", 4001), (("del", 16200, 200), "deletion", None),
                                          (("dup", 2000, 3500), "tandem_duplication", 1501), (("inv", 6000, 9000), "inversion", 3001),
                                          (("move", 3000, 3900, 11000), "translocation", 901), (("copy", 7000, 7800, 13000), "insertional_duplication", 801)])
def test_rearrangements(g, sv, kind, size):
    q = M.mutate(g[0], sv=sv)
    r = contig(g, q[5000:] + q[:5000])
    assert [s["type"] for s in r["svs"]] == [kind]
    assert abs(r["svs"][0]["size"] - (size or (201 - 16200) % g[0].L)) <= 12


def test_frameshift(g):
    ref = g[0]
    f = next(f for f in ref.features if f.name == "CO1")
    p = f.start + 300
    assert effect(ref, p, ref.base(p), ref.base(p) + "A")[0][1] == "frameshift"
    assert effect(ref, p, ref.base(p), ref.base(p) + "ACG")[0][1] == "inframe_insertion"


def test_known_mutations():
    ref = load("mouse")
    assert effect(ref, 13997, "G", "A")[0][2] == "p.Pro25Leu"
    assert effect(ref, 6589, "T", "C")[0][2] == "p.Val421Ala"
    ref = load("human")
    assert effect(ref, 11778, "G", "A")[0] == ("ND4", "missense", "p.Arg340His")
    assert effect(ref, 8993, "T", "G")[0] == ("ATP6", "missense", "p.Leu156Arg")
    assert effect(ref, 3243, "A", "G")[0][:2] == ("TRNL1", "tRNA")


def test_exact_rank():
    assert abs(rank_test([0, 0, 0, 0], [1, 2, 3, 4]) - 2 / 70) < 1e-9


def test_short_reads(tmp_path):
    ref = load("mouse")
    rng = np.random.default_rng(1)
    p = str(tmp_path / "a")
    mols = [(M.mutate(ref), .8), (M.mutate(ref, snvs=[(5024, "T")], sv=("del", 7759, 12454)), .2)]
    M.write(p, M.reads(mols, 400, ref.L, rng), rng)
    r = S.analyse_reads(dict(id="a", r1=p + "_R1.fastq.gz", r2=p + "_R2.fastq.gz"), ref, Databases(ref), S.DEFAULTS)
    v = [v for v in r["variants"] if v["pass"]]
    assert [x["name"] for x in v] == ["m.5024C>T"] and .1 < v[0]["af"] < .35
    assert [(s["type"], s["size"]) for s in r["svs"] if s["pass"]] == [("deletion", 4696)]
