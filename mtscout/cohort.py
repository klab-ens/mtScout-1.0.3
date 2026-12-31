"""Comparisons across samples: matrices, group tests, burden, spectra and population statistics."""
import itertools
from math import comb

import numpy as np
from scipy import stats

from .sample import bh, is_major

SPECTRUM = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G", "G>T", "G>C", "G>A", "A>T", "A>G", "A>C"]


def rank_test(x, y, _cache={}):
    """Two-sided Mann-Whitney p value; exact by enumeration (ties included) when groups are small."""
    v = np.array(list(x) + list(y), float)
    n, k = len(v), len(x)
    if np.ptp(v) == 0:
        return 1.0
    if comb(n, k) > 15000:
        return float(stats.mannwhitneyu(x, y, alternative="two-sided").pvalue)
    if (n, k) not in _cache:
        _cache[n, k] = np.array(list(itertools.combinations(range(n), k)))
    r = stats.rankdata(v)
    s = np.abs(r[_cache[n, k]].sum(1) - k * (n + 1) / 2)
    return float((s >= s[0] - 1e-9).mean())


def key(v):
    return (v["pos"], v["ref"], v["alt"])


def matrix(results):
    """PASS variants across samples; None means insufficient coverage or a filtered call."""
    rows = {}
    for r in results:
        for v in r["variants"]:
            if v["pass"]:
                rows.setdefault(key(v), v)
    out = []
    for k, v in sorted(rows.items(), key=lambda x: x[0][0]):
        lv = []
        for r in results:
            hit = next((x for x in r["variants"] if key(x) == k), None)
            if not r["covered"][k[0] - 1] or (hit is not None and not hit["pass"]):
                lv.append(None)
            elif hit is not None:
                lv.append(round(hit["af"], 5))
            else:
                lv.append(0.0)
        out.append(dict(name=v["name"], pos=v["pos"], ref=v["ref"], alt=v["alt"], gene=v["gene"], consequence=v["consequence"],
                        protein=v["protein"], known=v["known"], clinvar=v["clinvar"], levels=lv))
    return out


def fixed(results, control):
    """Variants near-homoplasmic in every control: the background strain or maternal lineage, not new mutations."""
    c = [r for r in results if r["group"] == control]
    if not c:
        return set()
    return set.intersection(*[{key(v) for v in r["variants"] if v["pass"] and v["af"] >= 0.9} for r in c])


def group_tests(results, rows, control=None):
    """Two-sided tests per variant. The animal or person is the unit of replication, never the read."""
    groups = [g for g in dict.fromkeys(r["group"] for r in results) if g]
    if len(groups) < 2:
        return []
    pairs = [(control, g) for g in groups if g != control] if control in groups else list(itertools.combinations(groups, 2))
    out = []
    for a, b in pairs:
        ia = [i for i, r in enumerate(results) if r["group"] == a]
        ib = [i for i, r in enumerate(results) if r["group"] == b]
        block = []
        for row in rows:
            x = [row["levels"][i] for i in ia if row["levels"][i] is not None]
            y = [row["levels"][i] for i in ib if row["levels"][i] is not None]
            if len(x) < 2 or len(y) < 2:
                continue
            px, py = sum(v > 0 for v in x), sum(v > 0 for v in y)
            if px + py < 2 or (px == len(x) and py == len(y) and np.ptp(x + y) < 0.05):
                continue
            pf = stats.fisher_exact([[px, len(x) - px], [py, len(y) - py]])[1]
            pm = rank_test(x, y)
            block.append(dict(comparison=f"{b} vs {a}", variant=row["name"], gene=row["gene"], consequence=row["consequence"],
                              carriers_a=f"{px}/{len(x)}", carriers_b=f"{py}/{len(y)}", mean_a=float(np.mean(x)), mean_b=float(np.mean(y)),
                              p_carriers=float(pf), p_level=float(pm)))
        for t, q1, q2 in zip(block, bh([t["p_carriers"] for t in block]), bh([t["p_level"] for t in block])):
            t["q_carriers"], t["q_level"] = float(q1), float(q2)
        out += sorted(block, key=lambda t: (t["p_level"], t["p_carriers"]))
    return out


def burden(results, background):
    """Per-sample counts and rates, leaving out the shared background."""
    out = []
    for r in results:
        v = [x for x in r["variants"] if x["pass"] and key(x) not in background]
        sn = [x for x in v if x["type"] == "SNV"]
        n = max(r["callable"], 1)
        spec = dict.fromkeys(SPECTRUM, 0)
        for x in sn:
            spec[f"{x['ref']}>{x['alt']}"] += 1
        sv = [s for s in r["svs"] if s["pass"]]
        out.append(dict(sample=r["id"], group=r["group"], snvs=len(sn), indels=len(v) - len(sn),
                        heteroplasmic=sum(x["state"] == "heteroplasmic" for x in v), homoplasmic=sum(x["state"] == "homoplasmic" for x in v),
                        unique_per_10kb=1e4 * len(v) / n, load_per_molecule=float(sum(x["af"] for x in v)),
                        protein_altering=sum(x["consequence"] in ("missense", "stop_gained", "frameshift", "start_lost", "stop_lost",
                                                                  "inframe_deletion", "inframe_insertion") for x in v),
                        deletions=sum(s["type"] == "deletion" for s in sv), rearrangements=len(sv),
                        deletion_load=float(min(1, sum(s["af"] for s in sv if s["type"] == "deletion"))),
                        median_depth=r["qc"]["median_depth"], spectrum=spec))
    return out


def burden_tests(rows, control=None):
    groups = [g for g in dict.fromkeys(r["group"] for r in rows) if g]
    pairs = [(control, g) for g in groups if g != control] if control in groups else list(itertools.combinations(groups, 2))
    out = []
    for a, b in pairs:
        block = []
        for m, lab in (("unique_per_10kb", "Distinct small variants per 10 kb"), ("load_per_molecule", "Small variants per mtDNA molecule"),
                       ("protein_altering", "Protein-altering variants"), ("rearrangements", "Rearrangements"),
                       ("deletion_load", "Deletion load"), ("median_depth", "Sequencing depth (check for bias)")):
            x, y = [r[m] for r in rows if r["group"] == a], [r[m] for r in rows if r["group"] == b]
            if len(x) < 2 or len(y) < 2:
                continue
            p = rank_test(x, y)
            block.append(dict(comparison=f"{b} vs {a}", measure=lab, n_a=len(x), n_b=len(y), median_a=float(np.median(x)),
                              median_b=float(np.median(y)), p=float(p)))
        for t, q in zip(block, bh([t["p"] for t in block])):
            t["q"] = float(q)
        out += block
    return out


def haplotype_matrix(results, L):
    """Major-allele substitutions as a samples x sites table, over positions callable in every sample."""
    ok = np.logical_and.reduce([r["covered"] for r in results])
    alle = [{v["pos"]: v["alt"] for v in r["variants"] if v["type"] == "SNV" and is_major(v) and ok[v["pos"] - 1]} for r in results]
    pos = sorted(set().union(*alle))
    return pos, np.array([[a.get(p, "") for p in pos] for a in alle], dtype="U1").reshape(len(results), len(pos)), int(ok.sum())


def popgen(results, L):
    """Diversity within groups and divergence between them, from consensus sequences."""
    pos, H, n_sites = haplotype_matrix(results, L)
    d = np.array([[int((a != b).sum()) for b in H] for a in H]).reshape(len(H), len(H))
    groups = list(dict.fromkeys(r["group"] or "all" for r in results))
    within, between = [], []
    idx = {g: [i for i, r in enumerate(results) if (r["group"] or "all") == g] for g in groups}
    if len(groups) > 1:
        idx = {**idx, "all samples": list(range(len(results)))}
    for g, ix in idx.items():
        n = len(ix)
        if n < 2 or not n_sites:
            continue
        h = H[ix]
        S = int(sum(len(set(h[:, j])) > 1 for j in range(h.shape[1])))
        k = d[np.ix_(ix, ix)].sum() / (n * (n - 1))
        hc = np.unique(h, axis=0, return_counts=True)[1] if h.shape[1] else np.array([n])
        a1 = sum(1 / i for i in range(1, n))
        a2 = sum(1 / i ** 2 for i in range(1, n))
        D = None
        if S and n >= 4:
            b1, b2 = (n + 1) / (3 * (n - 1)), 2 * (n * n + n + 3) / (9 * n * (n - 1))
            c1 = b1 - 1 / a1
            c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
            e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
            D = float((k - S / a1) / np.sqrt(e1 * S + e2 * S * (S - 1)))
        within.append(dict(group=g, n=n, haplotypes=len(hc), segregating_sites=S, haplotype_diversity=float(n / (n - 1) * (1 - ((hc / n) ** 2).sum())),
                           nucleotide_diversity=float(k / n_sites), mean_differences=float(k), tajima_d=D))
    real = [g for g in groups if len(idx[g]) >= 2]
    for a, b in itertools.combinations(real, 2):
        x = d[np.ix_(idx[a], idx[b])].mean()
        w = np.mean([d[np.ix_(idx[g], idx[g])].sum() / (len(idx[g]) * (len(idx[g]) - 1)) for g in (a, b)])
        between.append(dict(a=a, b=b, mean_differences=float(x), net_differences=float(x - w), fst=float(1 - w / x) if x else 0.0))
    return dict(within=within, between=between, distance=d.tolist(), sites=n_sites)


def tree(d, names):
    """Neighbour-joining tree in Newick format."""
    n = len(names)
    if n < 3:
        return ""
    D = np.array(d, float)
    lab = [f"'{x}'" for x in names]
    while len(lab) > 2:
        m = len(lab)
        t = D.sum(1)
        Q = (m - 2) * D - t[:, None] - t[None]
        np.fill_diagonal(Q, np.inf)
        i, j = sorted(np.unravel_index(Q.argmin(), Q.shape))
        li = D[i, j] / 2 + (t[i] - t[j]) / (2 * (m - 2))
        new = (D[i] + D[j] - D[i, j]) / 2
        lab[i] = f"({lab[i]}:{max(li, 0):.3f},{lab[j]}:{max(D[i, j] - li, 0):.3f})"
        D[i], D[:, i] = new, new
        D[i, i] = 0
        D = np.delete(np.delete(D, j, 0), j, 1)
        del lab[j]
    return f"({lab[0]}:{D[0, 1] / 2:.3f},{lab[1]}:{D[0, 1] / 2:.3f});"
