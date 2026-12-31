"""A simulated wild-type versus mutant mouse study with a truth table."""
import csv
import os

import numpy as np

from .pipeline import read_sheet, run
from .reference import load
from .simulate import mutate, reads, write


def demo(out, depth=600):
    ref = load("mouse")
    rng = np.random.default_rng(11)
    d = os.path.join(out, "simulated_reads")
    os.makedirs(d, exist_ok=True)
    m = lambda **k: mutate(ref, **k)
    wt = m()
    truth, sheet = [], []
    novel = "".join(rng.choice(list("ACGT"), 500))
    plan = [("WT_1", "", None, 0), ("WT_2", "", None, 0), ("WT_3", "", None, 0), ("WT_4", "", None, 0),
            ("MUT_1", "inversion of 6000-9000", ("inv", 6000, 9000), .15), ("MUT_2", "deletion 7759-12454 (4,696 bp)", ("del", 7759, 12454), .25),
            ("MUT_3", "tandem duplication of 2100-3600", ("dup", 2100, 3600), .15),
            ("MUT_4", "segment 3000-3900 moved to after 11000", ("move", 3000, 3900, 11000), .15)]
    lev = dict(MUT_1=.62, MUT_2=.48, MUT_3=.71, MUT_4=.55)
    for name, what, sv, f in plan:
        mols = [(wt, 1.0)]
        if name.startswith("MUT"):
            h = lev[name]
            mols = [(wt, 1 - h - f), (m(snvs=[(5024, "T")]), h), (m(sv=sv), f)]
            truth += [(name, "m.5024C>T (tRNA-Ala)", h), (name, what, f)]
            p = [int(x) for x in rng.integers(300, 15300, 6)]
            for q in p:
                a = {"A": "G", "G": "A", "C": "T", "T": "C"}[ref.seq[q - 1]]
                g = float(rng.uniform(.04, .12))
                mols.append((m(snvs=[(q, a)]), g))
                mols[0] = (wt, mols[0][1] - g) if mols[0][1] - g > 0 else mols[0]
                truth.append((name, f"m.{q}{ref.seq[q - 1]}>{a}", round(g, 3)))
            if name == "MUT_1":
                mols.append((m(inss=[(13885, "C")]), .1))
                truth.append((name, "one-base insertion after 13885 (ND6 frameshift)", .1))
            if name == "MUT_4":
                mols.append((m(sv=("foreign", 15600, novel)), .1))
                truth.append((name, "500 bp foreign insertion after 15600", .1))
            t = sum(x for _, x in mols)
            truth = [(a, b, round(c / t, 3)) if a == name else (a, b, c) for a, b, c in truth]
        write(os.path.join(d, name), reads(mols, depth, ref.L, rng), rng)
        sheet.append((name, "mutant" if name.startswith("MUT") else "wild-type", f"{name}_R1.fastq.gz", f"{name}_R2.fastq.gz"))
    with open(os.path.join(d, "samples.csv"), "w", newline="") as fh:
        csv.writer(fh).writerows([("sample", "group", "r1", "r2"), *sheet])
    with open(os.path.join(out, "planted_mutations.csv"), "w", newline="") as fh:
        csv.writer(fh).writerows([("sample", "mutation", "fraction of mtDNA"), *truth])
    return run(read_sheet(os.path.join(d, "samples.csv")), os.path.join(out, "results"), "mouse", control="wild-type", assay="enriched")
