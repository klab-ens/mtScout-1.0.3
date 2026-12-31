"""Human haplogroups (PhyloTree 17) and mouse strain matching."""
import re

import numpy as np

from .reference import load_json

HOTSPOT = {"315.1C", "309.1C", "309.1CC", "523d", "524d", "524.1AC", "524.1ACAC", "3107d", "16182C", "16183C", "16193.1C", "16193.1CC", "16519C"}


def phylo_codes(ref, calls):
    """Variant names in PhyloTree style with 3' placement of indels."""
    from .sample import hgvs, is_major
    out = set()
    for c in calls:
        if not is_major(c, True):
            continue
        if c["type"] == "SNV":
            out.add(f"{c['pos']}{c['alt']}")
        elif c["type"] == "DEL":
            m = re.findall(r"\d+", hgvs(ref, c))
            a, b = int(m[0]), int(m[-1])
            out |= {f"{p}d" for p in range(a, b + 1)}
        else:
            m = hgvs(ref, c)
            d = [int(x) for x in re.findall(r"\d+", m)]
            ins = m.split("ins")[1] if "ins" in m else "".join(ref.seq[p - 1] for p in range(d[0], d[-1] + 1))
            out.add(f"{d[-1] if 'dup' in m else d[0]}.1{ins}")
    return out


class Haplogroups:
    def __init__(self, ref):
        t = load_json("phylotree17.json")
        self.ok = bool(t) and ref.species == "human"
        if not self.ok:
            return
        self.ref = ref
        self.names, self.motifs, self.weights = t["names"], [set(m) for m in t["motifs"]], t["weights"]
        self.polys = sorted(set().union(*self.motifs))
        self.idx = {p: i for i, p in enumerate(self.polys)}
        self.M = np.zeros((len(self.names), len(self.polys)), bool)
        for i, m in enumerate(self.motifs):
            for p in m:
                self.M[i, self.idx[p]] = True
        self.w = np.array([self.weights.get(p, 5.0) for p in self.polys], np.float32)
        self.w[[self.idx[p] for p in self.polys if p in HOTSPOT]] = 0
        self.pos = np.array([int(re.match(r"\d+", p)[0]) for p in self.polys])

    def classify(self, calls, covered):
        have = phylo_codes(self.ref, calls)
        # 573.XC style entries stand for any number of inserted C's
        for p in list(have):
            m = re.match(r"(\d+)\.1(C+)$", p)
            if m:
                have.add(f"{m[1]}.XC")
        x = np.array([p in have for p in self.polys])
        w = self.w * covered[self.pos - 1]
        found = (self.M[:, x] * w[x]).sum(1)
        exp = np.maximum((self.M * w).sum(1), 1e-9)
        tot = max(float(w[x].sum()), 1e-9)
        q = 0.5 * (found / exp + found / tot)
        if tot < 1e-6:  # a sample identical to the reference lineage
            q = 1.0 / (1 + (self.M * w).sum(1))
        i = int(np.argmax(np.round(q, 6) - 1e-9 * self.M.sum(1)))
        miss = sorted((p for p in self.motifs[i] - have if w[self.idx[p]] > 0), key=lambda p: int(re.match(r"\d+", p)[0]))
        extra = sorted((p for p in have if p in self.idx and p not in self.motifs[i] and w[self.idx[p]] > 0), key=lambda p: int(re.match(r"\d+", p)[0]))
        return dict(call=self.names[i], quality=round(float(q[i]), 3), missing=miss, extra=extra, coverage=round(float(covered.mean()), 3))


def macro(h):
    m = re.match(r"(L\d|HV|[A-Z])", h or "")
    return m[1] if m else ""


def match_strain(calls, strains, covered):
    """Closest published mouse mitochondrial genomes, by differences over the covered bases."""
    from .sample import is_major
    have = {f"{c['pos']}{c['ref']}>{c['alt']}" for c in calls if c["type"] == "SNV" and is_major(c)}
    res = []
    for name, d in strains.items():
        v = {x for x in d["variants"] if covered[int(re.match(r"\d+", x)[0]) - 1]}
        res.append((len(have ^ v), -d["n"], name, d["accession"]))
    res.sort()
    if not res:
        return None
    best = [r for r in res if r[0] == res[0][0]]
    return dict(call=best[0][2], diff=best[0][0], accession=best[0][3], ties=[r[2] for r in best[1:12]],
                next=[dict(name=r[2], diff=r[0]) for r in res[len(best):len(best) + 3]])
