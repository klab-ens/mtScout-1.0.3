"""Simulated mouse or human mtDNA libraries with known mutations, used by `mtscout demo` and the tests."""
import gzip
import os

import numpy as np

from .reference import BASES, revcomp


def mutate(ref, snvs=(), dels=(), inss=(), sv=None):
    """One circular molecule. Small changes are 1-based: snv (pos, alt), del (first, n), ins (after, seq).

    sv: ("del", first, last) | ("dup", first, last) | ("inv", first, last) | ("move", first, last, after)
        | ("copy", first, last, after) | ("foreign", after, seq). Coordinates may wrap past the origin.
    """
    s = [b for b in ref.seq.replace("N", "C")]
    for p, a in snvs:
        s[p - 1] = a
    for p, n in dels:
        for i in range(n):
            s[(p - 1 + i) % ref.L] = ""
    for p, x in inss:
        s[p - 1] += x
    if sv:
        k = sv[0]
        if k == "foreign":
            s[sv[1] - 1] += sv[2]
        else:
            a, b = sv[1] - 1, sv[2] - 1
            idx = [(a + i) % ref.L for i in range((b - a) % ref.L + 1)]
            seg = "".join(s[i] for i in idx)
            if k == "dup":
                s[b] += seg
            elif k == "copy":
                s[sv[3] - 1] += seg
            else:
                for i in idx:
                    s[i] = ""
                if k == "inv":
                    s[a] = revcomp(seg)
                elif k == "move":
                    s[sv[3] - 1] += seg
    return "".join(s)


def reads(mols, depth, L, rng, n=150, insert=350, sd=60, err=0.002, extra=()):
    """Paired reads from circular molecules [(sequence, copy fraction)]; `extra` holds linear contaminants."""
    w = np.array([len(m) * f for m, f in mols], float)
    total = int(depth * L / (2 * n))
    for mi, k in enumerate(rng.multinomial(total, w / w.sum())):
        m = mols[mi][0]
        t = m * 3
        for st in rng.integers(0, len(m), k):
            f = int(max(n + 10, rng.normal(insert, sd)))
            yield t[st:st + f]
    for seq, cov in extra:
        for st in rng.integers(0, max(1, len(seq) - insert), int(cov * len(seq) / (2 * n))):
            yield seq[st:st + insert]


def write(path, frags, rng, n=150, err=0.002):
    arr = np.frombuffer(b"ACGT", np.uint8)
    with gzip.open(path + "_R1.fastq.gz", "wt", 1) as a, gzip.open(path + "_R2.fastq.gz", "wt", 1) as b:
        for i, f in enumerate(frags):
            if rng.random() < .5:
                f = revcomp(f)
            for h, s in ((a, f[:n]), (b, revcomp(f)[:n])):
                x = np.frombuffer(s.encode(), np.uint8).copy()
                q = np.clip(rng.normal(36, 3, len(x)), 8, 41).astype(int)
                e = np.flatnonzero(rng.random(len(x)) < err)
                if len(e):
                    x[e] = rng.choice(arr, len(e))
                    q[e] = rng.integers(8, 38, len(e))
                h.write(f"@r{i}\n{x.tobytes().decode()}\n+\n{''.join(chr(33 + v) for v in q)}\n")


def long_reads(path, mols, depth, L, rng, mean=8000, err=0.03):
    w = np.array([len(m) * f for m, f in mols], float)
    with gzip.open(path + ".fastq.gz", "wt", 1) as h:
        for i in range(int(depth * L / mean)):
            m = mols[rng.choice(len(mols), p=w / w.sum())][0]
            n = int(np.clip(rng.gamma(4, mean / 4), 1000, 2 * len(m)))
            st = rng.integers(len(m))
            s = (m * 4)[st:st + n]
            if rng.random() < .5:
                s = revcomp(s)
            out = []
            r = rng.random(len(s))
            for c, x in zip(s, r):
                if x < err / 3:
                    continue
                if x < 2 * err / 3:
                    c = BASES[rng.integers(4)]
                elif x < err:
                    c += BASES[rng.integers(4)]
                out.append(c)
            s = "".join(out)
            h.write(f"@l{i}\n{s}\n+\n{chr(33 + (30 if err < .01 else 14)) * len(s)}\n")
