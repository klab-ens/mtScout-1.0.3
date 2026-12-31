"""Per-sample analysis: read files, pile up evidence, test it, and return calls."""
import collections
import gzip
import itertools
import os

import numpy as np
from scipy import stats

from . import events as E
from .annotate import effect, fusion, genes_in_arc, translate, cds_of
from .reference import BASES, revcomp

MT_NAMES = {"chrM", "MT", "M", "chrMT", "chrMt", "mt", "NC_012920.1", "NC_005089.1", "NC_001807.4"}
COMMON_DELETION = {"human": [(8470, 13447, "4,977 bp 'common deletion'")],
                   "mouse": [(7758, 12455, "ΔmtDNA4696, the mito-mouse deletion")]}

DEFAULTS = dict(min_het=0.02, min_baseq=20, min_depth=20, min_alt=4, min_sv=3, min_sv_frac=0.0, homoplasmy=0.95, fdr=0.01,
                assay="wgs", platform="auto", max_reads=2_000_000)


# ------------------------------------------------------------------ input
def is_fasta(path):
    return path.lower().removesuffix(".gz").endswith((".fa", ".fasta", ".fna", ".fas", ".gb", ".gbk"))


def is_fastq(path):
    return path.lower().removesuffix(".gz").endswith((".fq", ".fastq"))


def is_bam(path):
    return path.lower().endswith((".bam", ".cram", ".sam"))


def opener(p):
    return gzip.open(p, "rt") if p.lower().endswith(".gz") else open(p)


def read_fasta(path):
    name, buf = None, []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf).upper()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf).upper()


def _fastq_records(path, headers=False):
    """Read validated four-line FASTQ records, retaining read IDs and mate labels."""
    with opener(path) as fh:
        record = 0
        while True:
            h = fh.readline()
            if not h:
                return
            record += 1
            s, plus, q = fh.readline(), fh.readline(), fh.readline()
            where = f"{path}: FASTQ record {record}"
            if not s or not plus or not q:
                raise ValueError(f"{where}: incomplete four-line record")
            if not h.startswith("@") or not h[1:].split():
                raise ValueError(f"{where}: missing read identifier after '@'")
            if not plus.startswith("+"):
                raise ValueError(f"{where}: expected '+' separator")
            s, q = s.rstrip("\r\n").upper(), q.rstrip("\r\n")
            if not s or any(c.isspace() for c in s) or len(s) != len(q):
                raise ValueError(f"{where}: sequence and quality lengths differ or sequence is empty/invalid")
            quality = np.frombuffer(q.encode("ascii"), np.uint8)
            if np.any(quality < 33) or np.any(quality > 126):
                raise ValueError(f"{where}: invalid Phred+33 quality character")
            fields = h[1:].split()
            name, mate = fields[0], None
            if name.endswith(("/1", "/2")):
                name, mate = name[:-2], int(name[-1])
            if len(fields) > 1 and fields[1].startswith(("1:", "2:")):
                labelled = int(fields[1][0])
                if mate is not None and mate != labelled:
                    raise ValueError(f"{where}: conflicting mate annotations")
                mate = labelled
            if not name:
                raise ValueError(f"{where}: empty normalized read identifier")
            record_data = (name, mate, s, quality - 33)
            if headers:
                tag = fields[1].split(":")[-1] if len(fields)>1 and fields[1].count(":")==3 else None
                yield record_data + (tag,)
            else:
                yield record_data


def fastq(path):
    """Yield sequence and quality arrays, preserving the existing public iterator API."""
    for _, _, s, q in _fastq_records(path):
        yield s, q


def fragments(sample, stats_out, genome=None):
    """Yield fragments as lists of (seq, qual, nuclear partner)."""
    r1, r2 = sample["r1"], sample.get("r2")
    if is_bam(r1):
        import pysam
        kw = dict(reference_filename=genome) if genome else {}
        bam = pysam.AlignmentFile(r1, check_sq=False, **kw)
        mt = [r for r in bam.references if r in MT_NAMES or r.split()[0] in MT_NAMES]
        if not mt:
            raise ValueError(f"{os.path.basename(r1)}: no mitochondrial contig found (looked for chrM, MT, M ...)")
        nuclear = len(bam.references) > 1
        stats_out["competitive"] = nuclear
        try:
            it = bam.fetch(mt[0]) if bam.has_index() else bam.fetch(until_eof=True)
        except (ValueError, AttributeError):
            it = bam.fetch(until_eof=True)
        wait = {}
        for r in it:
            if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail or r.query_sequence is None:
                continue
            if r.is_unmapped or r.reference_name != mt[0]:
                continue
            if r.is_paired and nuclear and not r.mate_is_unmapped and r.next_reference_id != r.reference_id:
                stats_out["mate_nuclear"] += 1
                continue
            partner = None
            if r.has_tag("SA"):
                for sa in r.get_tag("SA").split(";"):
                    f = sa.split(",")
                    if len(f) > 3 and f[0] != mt[0]:
                        partner = f"{f[0]}:{f[1]}({f[2]})"
            q = r.get_forward_qualities()
            rec = (r.get_forward_sequence().upper(), np.asarray(q, np.uint8) if q is not None else None, partner)
            if r.is_paired and not r.mate_is_unmapped:
                o = wait.pop(r.query_name, None)
                if o is None:
                    wait[r.query_name] = rec
                else:
                    yield [o, rec]
            else:
                yield [rec]
        for rec in wait.values():
            yield [rec]
    elif r2:
        for i, (a, b) in enumerate(itertools.zip_longest(_fastq_records(r1), _fastq_records(r2)), 1):
            if a is None or b is None:
                raise ValueError(f"FASTQ pair {i}: unequal record counts in {r1} and {r2}")
            if a[0] != b[0]:
                raise ValueError(f"FASTQ pair {i}: read IDs differ ({a[0]!r} in {r1}, {b[0]!r} in {r2})")
            if a[1] not in (None, 1) or b[1] not in (None, 2):
                raise ValueError(f"FASTQ pair {i}: mate annotations do not match R1/R2 file order")
            yield [(a[2], a[3], None), (b[2], b[3], None)]
    else:
        for a in fastq(r1):
            yield [(*a, None)]


# ------------------------------------------------------------------ evidence
class Evidence:
    def __init__(self, L):
        self.L = L
        self.counts = np.zeros((2, 5, L), np.int32)
        self.qsum = np.zeros((5, L), np.int64)
        self.esum = np.zeros((5, L), np.int64)
        self.nobs = np.zeros((5, L), np.int64)
        self.dels, self.inss = collections.defaultdict(set), collections.defaultdict(set)
        self.del_str, self.ins_str = collections.defaultdict(lambda: [0, 0]), collections.defaultdict(lambda: [0, 0])
        self.juncs = collections.defaultdict(set)
        self.clips = collections.defaultdict(list)
        self.spans = []
        self.mm = collections.defaultdict(list)  # (pos, base) -> fragment ids
        self.frag_mm = {}
        self.dup_proof = collections.Counter()
        self.start = {}

    def add(self, fid, evs, min_q, partners):
        L = self.L
        arrs = []
        for ev in evs:
            if ev.cov:
                p = np.concatenate([np.arange(r, r + len(s)) for r, s, _ in ev.cov]) % L
                s = np.concatenate([s for _, s, _ in ev.cov])
                q = np.concatenate([q for _, _, q in ev.cov])
                m = len(p)
                x = np.arange(m)
                x = np.minimum(np.minimum(x, m - 1 - x), 50)  # distance from the nearer read end, capped
                k = q >= min_q
                p, s, q, x = p[k], s[k], q[k], x[k]
                if ev.nseg > 1 or len(p) > L:
                    p, ix = np.unique(p, return_index=True)
                    s, q, x = s[ix], q[ix], x[ix]
                self.qsum[s, p] += q
                self.esum[s, p] += x
                self.nobs[s, p] += 1
                arrs.append([p, s, 0 if ev.strand > 0 else 1])
        if len(arrs) == 2 and len(arrs[0][0]) and len(arrs[1][0]):
            (p1, s1, _), (p2, s2, _) = arrs
            c, i1, i2 = np.intersect1d(p1, p2, return_indices=True)
            if len(c):  # count an overlapping pair once; drop bases on which the mates disagree
                bad = s1[i1] != s2[i2]
                k2 = np.ones(len(p2), bool)
                k2[i2] = False
                arrs[1][0], arrs[1][1] = p2[k2], s2[k2]
                if bad.any():
                    k1 = np.ones(len(p1), bool)
                    k1[i1[bad]] = False
                    arrs[0][0], arrs[0][1] = p1[k1], s1[k1]
        for p, s, st in arrs:
            self.counts[st][s, p] += 1
        good = set()
        for ev in evs:
            for p, b, q in zip(ev.mpos, ev.mbase, ev.mq):
                if q >= min_q and b < 4:
                    good.add((p, b))
        for k in good:
            self.mm[k].append(fid)
        if good:
            self.frag_mm[fid] = good
        iv = []
        for ev in evs:
            st = 0 if ev.strand > 0 else 1
            for d in ev.dels:
                if fid not in self.dels[d]:
                    self.dels[d].add(fid)
                    self.del_str[d][st] += 1
            for d in ev.inss:
                if fid not in self.inss[d]:
                    self.inss[d].add(fid)
                    self.ins_str[d][st] += 1
            for a, sa, b, sb, hom, gap in ev.juncs:
                self.juncs[(a, sa, b, sb)].add(fid)
                if gap:
                    self.start.setdefault(("gap", a, sa, b, sb), []).append(gap)
            for bp, side, s in ev.clips:
                self.clips[(bp, side)].append((fid, s, partners))
            iv += ev.spans
        if evs:
            self.start[fid] = (evs[0].spans[0][0] % L, evs[0].strand) if evs[0].spans else (0, 0)
        # overlapping mates form one observation of the molecule
        iv.sort()
        out = []
        for a, b in iv:
            if out and a <= out[-1][1] and len(evs) == 2:
                out[-1][1] = max(b, out[-1][1])
            else:
                out.append([a, b])
        self.spans += [(a, b) for a, b in out]

    def finish(self):
        s = np.array(self.spans or [(0, 0)], np.int64)
        s[:, 1] -= s[:, 0] // self.L * self.L
        s[:, 0] %= self.L
        self.s0, self.s1 = s[:, 0], s[:, 1]
        self.depth = self.counts[:, :4].sum((0, 1))

    def spanning(self, lo, hi):
        """Fragments whose uninterrupted alignment covers 0-based lo..hi inclusive (lo may be negative)."""
        L, n = self.L, 0
        w = hi - lo
        lo %= L
        for k in (0, L):
            n += int(((self.s0 <= lo + k) & (self.s1 > lo + k + w)).sum())
        return n


# ------------------------------------------------------------------ calling
def error_model(ev, ref):
    """Background rate and overdispersion for each of the 12 substitution types, from sites with almost no signal."""
    depth = np.maximum(ev.depth, 1)
    out = {}
    tot = ev.counts.sum(0)
    for r in range(4):
        site = (ref.codes == r) & (ev.depth >= 50)
        for a in range(4):
            if a == r:
                continue
            f = tot[a][site] / depth[site]
            if site.sum() < 100:
                out[r, a] = (1e-3, 500.0)
                continue
            keep = f <= np.quantile(f, 0.98)
            k, n = tot[a][site][keep], depth[site][keep]
            e = max(k.sum() / n.sum(), 5e-5)
            # method of moments: extra variance of site rates beyond binomial sampling
            v = np.var(k / n) - np.mean(e * (1 - e) / n)
            m = min(1e5, max(50.0, e * (1 - e) / v - 1)) if v > 0 else 1e5
            out[r, a] = (max(e, 2e-4), m)
    return out


def bh(p):
    p = np.asarray(p, float)
    if not len(p):
        return p
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    r = np.empty(len(p))
    r[o] = np.minimum(q, 1)
    return r


def call_small(ev, ref, opt, db):
    L = ref.L
    depth, tot = ev.depth, ev.counts.sum(0)
    err = error_model(ev, ref)
    calls = []
    cand = []
    long_reads = opt["platform_used"] in ("ont", "hifi")
    floor = {"ont": 0.02, "hifi": 5e-4}.get(opt["platform_used"], 0)
    for a in range(4):
        pos = np.flatnonzero((ref.codes != a) & (ref.codes < 4) & (tot[a] >= 2) & (depth > 0) &
                             (tot[a] >= np.minimum(opt["min_het"], .5) * np.maximum(depth, 1)))
        cand += [(int(p), a) for p in pos]
    pv = []
    for p, a in cand:
        e, m = err[int(ref.codes[p]), a]
        e = max(e, floor)
        pv.append(float(stats.betabinom.sf(tot[a][p] - 1, int(depth[p]), e * m, (1 - e) * m)))
    ntest = 3 * max(1, int((depth > 0).sum()))
    # Benjamini-Hochberg over every site and base tested, not only those that showed something
    qv = bh(np.concatenate([pv, np.ones(max(0, ntest - len(pv)))]))[:len(pv)] if pv else []
    # sites where this sample simply differs from the reference: not counted against a read
    own = {(p, a) for p, a in cand if depth[p] >= 5 and tot[a][p] / depth[p] >= 0.3}
    for (p, a), pval, q in zip(cand, pv, qv):
        n, k = int(depth[p]), int(tot[a][p])
        af = k / n
        fr = [int(ev.counts[s, a, p]) for s in (0, 1)]
        rf = [int(ev.counts[s, :4, p].sum()) - fr[s] for s in (0, 1)]
        flt = []
        if n < opt["min_depth"]:
            flt.append("LowDepth")
        if k < opt["min_alt"]:
            flt.append("LowSupport")
        if q > opt["fdr"]:
            flt.append("NotSignificant")
        ds = [fr[0] + rf[0], fr[1] + rf[1]]
        if af < 0.9 and k >= 5 and min(ds) >= 10:
            pb = stats.fisher_exact([[fr[0], fr[1]], [rf[0], rf[1]]])[1]
            hi, lo = max(fr[0] / ds[0], fr[1] / ds[1]), min(fr[0] / ds[0], fr[1] / ds[1])
            if (pb < 1e-3 and hi > 4 * lo) or (min(fr) == 0 and pb < 0.05):
                flt.append("StrandBias")
        r0 = int(ref.codes[p])
        if af < 0.2 and ev.nobs[r0, p] and not long_reads:
            qa, qr = (ev.qsum[x, p] / max(1, ev.nobs[x, p]) for x in (a, r0))
            ea, er = (ev.esum[x, p] / max(1, ev.nobs[x, p]) for x in (a, r0))
            if qa < 25 and qr - qa >= 1:
                flt.append("LowBaseQuality")
            if ea < 8 and er > 1.8 * ea:
                flt.append("ReadEnd")
        fids = ev.mm.get((p, a), [])
        ex = np.mean([len(ev.frag_mm[f] - own) - ((p, a) not in own) for f in fids[:2000]]) if fids else 0
        numt = db.numt_hit(p + 1, ref.seq[p], BASES[a])
        # a second real lineage also carries several differences per read, but its variants are known ones
        lineage = (p + 1, ref.seq[p], BASES[a]) in db.known_lineage
        if af < 0.5 and not long_reads and ex >= 3 and not lineage and opt["assay"] == "wgs":
            flt.append("LinkedMismatches")
        if numt and af < 0.10 and opt["assay"] == "wgs":
            flt.append("NUMT")
        calls.append(dict(pos=p + 1, ref=ref.seq[p], alt=BASES[a], type="SNV", depth=n, alt_n=k, af=af, fwd=fr[0], rev=fr[1],
                          q=float(q), filter=flt, extra_mm=round(float(ex), 2), numt=numt))
    for table, strs, typ in ((ev.dels, ev.del_str, "DEL"), (ev.inss, ev.ins_str, "INS")):
        for key, fr in table.items():
            k = len(fr)
            if k < 2:
                continue
            if typ == "DEL":
                s, n = key
                _, room = E.left_align_del(ref, s, n)
                wt = ev.spanning(s - 5, s + n + room + 4)
                r, a = "".join(ref.seq[(s - 1 + i) % L] for i in range(n + 1)), ref.seq[(s - 1) % L]
                run = max(ref.run[(s + i) % L] for i in (0, n - 1))
                size = -n
            else:
                s, ins = key
                _, _, room = E.left_align_ins(ref, s, ins)
                wt = ev.spanning(s - 6, s + room + 5)
                r = ref.seq[(s - 1) % L]
                a = r + ins
                run = max(ref.run[s % L] if ins[0] == ref.seq[s % L] else 1, ref.run[(s - 1) % L] if ins[-1] == ref.seq[s - 1] else 1)
                size = len(ins)
            n = max(wt, k)
            af = k / n
            if "N" in r or af < opt["min_het"]:
                continue
            st = strs[key]
            flt = []
            if n < opt["min_depth"]:
                flt.append("LowDepth")
            if k < opt["min_alt"]:
                flt.append("LowSupport")
            # polymerase slippage and sequencer error grow steeply with the length of a single-base run
            e = {6: 0.01, 7: 0.015, 8: 0.03, 9: 0.05}.get(run, 0.1 if run >= 10 else 2e-3)
            if run >= 6 and af < (0.5 if long_reads else 3 * e):
                flt.append("Homopolymer")
            elif long_reads and opt["platform_used"] == "ont" and af < 0.25:
                flt.append("LongReadIndel")
            if k >= 6 and min(st) == 0 and af < 0.9:
                flt.append("StrandBias")
            pos = (s - 1) % L + 1
            q = min(1.0, float(stats.binom.sf(k - 1, n, e)) * L)
            if q > opt["fdr"]:
                flt.append("NotSignificant")
            numt = db.numt_hit(pos, r, a)
            if numt and af < 0.10 and opt["assay"] == "wgs":
                flt.append("NUMT")
            calls.append(dict(pos=pos, ref=r, alt=a, type=typ, depth=n, alt_n=k, af=af, fwd=st[0], rev=st[1], q=q, filter=flt,
                              extra_mm=0, numt=numt, size=size))
    return calls, err


def cluster_junctions(juncs, L, tol):
    """Merge junctions whose ends differ by a few bases of alignment jitter into the best supported one."""
    keys = sorted(juncs, key=lambda k: -len(juncs[k]))
    out = []
    for k in keys:
        for c in out:
            o = c["key"]
            if o[1] == k[1] and o[3] == k[3] and circ(o[0], k[0], L) <= tol and circ(o[2], k[2], L) <= tol:
                c["frags"] |= juncs[k]
                break
        else:
            out.append(dict(key=k, frags=set(juncs[k])))
    return out


def circ(a, b, L):
    d = abs(a - b) % L
    return min(d, L - d)


SIZED_SV_TYPES = {"deletion", "tandem_duplication", "inversion", "translocation",
                  "insertional_duplication", "foreign_insertion"}


def size_qualified_sv(event):
    """A resolved structural event with an explicit size at least SV_MIN.

    A size of zero for a foreign insertion means unknown size, not a zero-base
    insertion. Junction-only observations do not establish a structural size.
    """
    return event["type"] in SIZED_SV_TYPES and event["size"] >= E.SV_MIN


def filter_sv_candidate(event, opt):
    """Retain sub-threshold candidates for audit, but never pass them as SVs."""
    known_size = event["type"] in SIZED_SV_TYPES and not (
        event["type"] == "foreign_insertion" and event["size"] == 0)
    if known_size and event["size"] < E.SV_MIN and "BelowMinSVSize" not in event["filter"]:
        event["filter"].append("BelowMinSVSize")
    if event["af"] < opt["min_sv_frac"] and "LowFraction" not in event["filter"]:
        event["filter"].append("LowFraction")


def structural_breakpoints(svs):
    """One-based breakpoints of passing, size-qualified events only.

    Called before finish(), while candidate filters are lists. Unknown-size
    insertions and junction-only observations cannot justify masking SNPs.
    """
    return [p for s in svs if not s["filter"] and size_qualified_sv(s)
            for p in (s["start"], s["end"], s.get("at", s["start"]))]


def filter_near_sv_breakpoints(calls, svs, L):
    """Flag low-frequency small calls only beside credible structural events."""
    ends = structural_breakpoints(svs)
    for c in calls:
        if c["af"] < 0.9 and any(circ(c["pos"], p, L) <= 8 for p in ends):
            if "NearBreakpoint" not in c["filter"]:
                c["filter"].append("NearBreakpoint")


def call_sv(ev, ref, opt, al, contig_len=None):
    """Turn junctions into deletions, duplications, inversions, moved segments and foreign insertions."""
    L = ref.L
    tol = 5 if opt["platform_used"] in ("short", "assembly") else 20
    cl = cluster_junctions(ev.juncs, L, tol)
    need = 1 if contig_len else opt["min_sv"]
    js = []
    for c in cl:
        starts = len({ev.start.get(f) for f in c["frags"]})
        if len(c["frags"]) < need or starts < min(need, 2):
            continue
        a, sa, b, sb = c["key"]
        hom = E.norm_junction(ref, a, sa, b, sb)[4]
        gaps = ev.start.get(("gap", a, sa, b, sb), [])
        w = 15 if tol == 5 else 150  # flank an intact read must show, matched to what a split read needs to align
        wa = ev.spanning(a - w + 1, a + w) if sa > 0 else ev.spanning(a - w, a + w - 1)
        wb = ev.spanning(b - w, b + w - 1) if sb > 0 else ev.spanning(b - w + 1, b + w)
        n = len(c["frags"])
        js.append(dict(a=a, sa=sa, b=b, sb=sb, hom=hom, n=n, starts=starts, wa=wa, wb=wb, frags=c["frags"],
                       af=n / (n + (wa + wb) / 2), gap=max(set(gaps), key=gaps.count) if gaps else "", used=False))
    out = []

    def base(kind, j, start, end, size, **kw):
        d = dict(type=kind, start=start % L + 1, end=end % L + 1, size=int(size), reads=j["n"], af=j["af"], hom=j["hom"],
                 insert=j["gap"], filter=[], note="", detail="")
        d.update(kw)
        return d

    def near(x, y, t=None):
        return circ(x, y, L) <= (t or tol + 15)

    def similar(x, y):
        return contig_len or max(x["af"], y["af"]) <= 4 * min(x["af"], y["af"]) + 0.02

    same = [j for j in js if j["sa"] == j["sb"]]
    pm = [j for j in js if j["sa"] > 0 > j["sb"]]
    mp = [j for j in js if j["sa"] < 0 < j["sb"]]

    # inversions: both breakpoints agree
    for x in pm:
        for y in mp:
            if x["used"] or y["used"]:
                continue
            h = max(x["hom"], y["hom"])
            if near(y["a"], x["a"] + 1, tol + h + 2) and near(y["b"], x["b"] + 1, tol + h + 2) and similar(x, y):
                s, e = x["a"] + 1, x["b"]
                n = (e - s) % L + 1
                if n > L / 2:  # flipping one arc of a circle equals flipping the other
                    s, e = x["b"] + 1, x["a"]
                    n = L - n
                x["used"] = y["used"] = True
                out.append(base("inversion", x, s, e, n, reads=x["n"] + y["n"], af=(x["af"] + y["af"]) / 2, hom=h, end2=None))

    # a segment found at a new place: two junctions flank one insertion point
    def moved(x, y, s, e, at, inverted):
        n = (e - s) % L + 1
        if not SVMIN <= n <= L * 0.6:
            return False
        dele = None
        for j in same:
            if j is not x and j is not y and not j["used"] and near(j["a"], s - 1) and near(j["b"], e + 1):
                dele = j
        x["used"] = y["used"] = True
        if dele:
            dele["used"] = True
        k = "translocation" if dele else "insertional_duplication"
        if dele and not inverted:  # swapping two neighbouring arcs of a circle: describe it by the shortest arc
            arcs = [(s, e, at), (e + 1, at, s - 1), (at + 1, s - 1, e)]
            s, e, at = min(arcs, key=lambda t: (t[1] - t[0]) % L)
            n = (e - s) % L + 1
        out.append(base(k, x, s, e, n, reads=x["n"] + y["n"] + (dele["n"] if dele else 0), af=(x["af"] + y["af"]) / 2, at=at % L + 1,
                        detail=f"segment {s % L + 1}-{e % L + 1} {'inverted and ' if inverted else ''}inserted after {at % L + 1}"
                        + ("; removed from its original position" if dele else "; original copy retained")))
        return True

    SVMIN = E.SV_MIN
    for i, x in enumerate(same):
        for y in same:
            if x is y or x["used"] or y["used"] or not similar(x, y):
                continue
            # x: at -> s ; y: e -> at+1
            if near(y["b"], x["a"] + 1, tol + 3) and circ(x["b"], y["a"], L) >= SVMIN and (y["a"] - x["b"]) % L < L * 0.6 \
                    and not near(x["b"], x["a"], 40) and not near(y["a"], y["b"], 40):
                moved(x, y, x["b"], y["a"], x["a"], False)
    for x0 in pm:
        for y0 in mp:
            if x0["used"] or y0["used"] or not similar(x0, y0):
                continue
            for xa, xb in ((x0["a"], x0["b"]), (x0["b"], x0["a"])):
                for ya, yb in ((y0["a"], y0["b"]), (y0["b"], y0["a"])):
                    if not x0["used"] and near(yb, xa + 1, tol + 3) and (xb - ya) % L < L * 0.6 and circ(ya, xb, L) >= SVMIN:
                        moved(x0, y0, ya, xb, xa, True)

    # remaining same-strand junctions: one arc deleted or the complementary arc duplicated
    rest = [j for j in same if not j["used"] and SVMIN <= (j["b"] - j["a"] - 1) % L <= L - SVMIN]
    if contig_len and rest:
        best = None
        for mask in range(1 << min(len(rest), 10)):
            ln = L
            for i, j in enumerate(rest[:10]):
                d = (j["b"] - j["a"] - 1) % L
                ln += (L - d) if mask >> i & 1 else -d
            if best is None or abs(ln - contig_len) < best[0]:
                best = (abs(ln - contig_len), mask)
        for i, j in enumerate(rest):
            j["dup"] = bool(best[1] >> i & 1)
            j["why"] = "assembly length"
    for j in rest:
        a, b = j["a"], j["b"]
        d = (b - a - 1) % L
        if "dup" not in j:
            proof = ev.dup_proof[(a, b)]
            _, partD, oriD = genes_in_arc(ref, (a + 1) % L + 1, (b - 1) % L + 1)
            _, partC, oriC = genes_in_arc(ref, b % L + 1, a % L + 1)
            lostD = bool(oriD) or ori_h_lost(ref, a + 1, b - 1)
            lostC = bool(oriC) or ori_h_lost(ref, b, a)
            if proof >= 2:
                j["dup"], j["why"] = True, f"{proof} long reads carry the junction plus an intact copy"
            elif lostD != lostC:
                j["dup"], j["why"] = lostD, "replication origins kept"
            else:
                j["dup"], j["why"] = d > L / 2, "shorter event"
        if j["dup"]:
            f = min(1.0, j["n"] / max(1, (j["wa"] + j["wb"]) / 2)) if not contig_len else 1.0
            out.append(base("tandem_duplication", j, b, a, L - d, af=f, note=f"Read as a duplication ({j['why']}); "
                            f"the same junction could be a {d:,} bp deletion." if not contig_len else ""))
        else:
            s = base("deletion", j, a + 1, b - 1, d, note=f"Read as a deletion ({j['why']}); the same junction could be a "
                     f"{L - d:,} bp tandem duplication." if not contig_len else "")
            s["detail"] = fusion(ref, a % L + 1, b % L + 1)
            for x, y, nm in COMMON_DELETION.get(ref.species, []):
                if abs(s["size"] - (y - x - 1)) <= 2 and min(abs(s["start"] + k - 1 - x) for k in range(0, j["hom"] + 1)) <= 3:
                    s["known"] = nm
            out.append(s)
    for j in pm + mp:
        if not j["used"]:
            s = base("inverted_junction", j, j["a"], j["b"], circ(j["a"], j["b"], L))
            s["note"] = "One side of an inversion or inverted repeat. Single inverted junctions are a common library artefact."
            if not contig_len:
                s["filter"].append("SingleSided")
            out.append(s)
    edge = 12 if tol == 5 else 40
    for s in out:
        filter_sv_candidate(s, opt)
    ends = [p - 1 for p in structural_breakpoints(out)]
    out += [f for f in foreign(ev, ref, opt, al, need, contig_len)
            if f["type"] == "foreign_insertion" or not any(circ(f["start"] - 1, p, L) <= edge for p in ends)]
    for s in out:
        if s["type"] in ("deletion", "tandem_duplication", "inversion", "translocation", "insertional_duplication"):
            full, part, ori = genes_in_arc(ref, s["start"], s["end"])
            s["genes"], s["genes_part"], s["origins"] = full, part, ori
        else:
            hits = sorted({f.name for p in (s["start"], s["end"]) for f in ref.at(p)})
            s["genes"], s["genes_part"], s["origins"] = [], hits, []
        filter_sv_candidate(s, opt)
    out.sort(key=lambda s: (bool(s["filter"]), -s["reads"]))
    return out


def ori_h_lost(ref, a, b):
    """True when an arc (0-based ends) removes the core of the control region, where heavy-strand synthesis starts."""
    f = ref.oriH
    if f is None:
        return False
    k = sum((p - 1 - a) % ref.L <= (b - a) % ref.L for p in f.pos.tolist())
    return k > 0.5 * len(f)


def foreign(ev, ref, opt, al, need, contig_len):
    """Breakpoints whose far side is not mitochondrial: transgene, nuclear fusion, or a novel insertion."""
    L, groups = ref.L, []
    for (bp, side), v in sorted(ev.clips.items(), key=lambda kv: -len(kv[1])):
        for g in groups:
            if g["side"] == side and circ(g["bp"], bp, L) <= 3:
                g["v"] += v
                break
        else:
            groups.append(dict(bp=bp, side=side, v=list(v)))
    ends = []
    for g in groups:
        ids = {f for f, _, _ in g["v"]}
        if len(ids) < need or len({ev.start.get(f) for f in ids}) < min(2, need):
            continue
        cons = E.consensus_clip([s for _, s, _ in g["v"]], g["side"])
        if E.low_complexity(cons):
            continue
        near = cons[:20] if g["side"] == "R" else cons[-20:]
        ok = {f for f, s, _ in g["v"]
              if sum(x == y for x, y in zip(near, s[:20] if g["side"] == "R" else s[-20:])) >= 17}
        if len(ok) < need:
            continue
        part = collections.Counter(p for f, _, ps in g["v"] for p in ps if p and f in ok)
        ends.append(dict(bp=g["bp"], side=g["side"], n=len(ok), cons=cons, partner=part.most_common(1)[0][0] if part else ""))
    out, used = [], set()
    for i, x in enumerate(ends):
        if i in used:
            continue
        mate = next((k for k, y in enumerate(ends) if k != i and k not in used and y["side"] != x["side"] and circ(x["bp"], y["bp"], L) <= 12), None)
        used.add(i)
        n, seq = x["n"], x["cons"]
        if mate is not None:
            y = ends[mate]
            used.add(mate)
            n += y["n"]
            left, right = (x, y) if x["side"] == "R" else (y, x)
            seq = left["cons"] if left["cons"] == right["cons"] else left["cons"] + "..." + right["cons"]
        w = 25 if opt["platform_used"] in ("short", "assembly") else 100
        wt = ev.spanning(x["bp"] - w + 1, x["bp"] + w)
        m = n / (2 if mate is not None else 1)
        hit = ""
        if al.extra:
            h = next(iter(al.extra.map(x["cons"])), None)
            if h:
                hit = f"{h.ctg}:{h.r_st + 1}-{h.r_en}({'+' if h.strand > 0 else '-'})"
        where = hit or x["partner"]
        kind = "foreign_insertion" if mate is not None else "foreign_junction"
        out.append(dict(type=kind, start=x["bp"] + 1, end=x["bp"] + 1, size=len(seq) if contig_len else 0, reads=n, af=m / max(1, m + wt), hom=0,
                        insert=seq[:400], filter=[] if mate is not None or where or contig_len else ["SingleSided"],
                        detail=f"joined to {where}" if where else "partner sequence not identified",
                        note="" if where else "Unmatched sequence may be a nuclear fusion, a transgene, or a chimeric library molecule. "
                        "Supply the construct or genome with --extra to name it."))
    return out


# ------------------------------------------------------------------ drivers
def detect_platform(path, given):
    if given != "auto":
        return given
    lens, quals = [], []
    if is_bam(path):
        import pysam
        with pysam.AlignmentFile(path, check_sq=False) as b:
            for i, r in enumerate(b.fetch(until_eof=True)):
                if r.query_sequence and not r.is_supplementary:
                    lens.append(r.query_length)
                    if r.query_qualities is not None:
                        quals.append(np.mean(r.query_qualities))
                if i > 1000:
                    break
    else:
        for i, (s, q) in enumerate(fastq(path)):
            lens.append(len(s))
            quals.append(q.mean() if len(q) else 0)
            if i > 1000:
                break
    if not lens:
        raise ValueError(f"{os.path.basename(path)}: no reads found")
    if np.median(lens) < 600:
        return "short"
    return "hifi" if quals and np.median(quals) >= 25 else "ont"


def analyse_reads(sample, ref, db, opt, progress=None, extra=None, genome=None):
    opt = dict(opt)
    opt["platform_used"] = detect_platform(sample["r1"], opt["platform"])
    pf = opt["platform_used"]
    al = E.Aligner(ref, {"short": "sr", "ont": "map-ont", "hifi": "map-hifi"}[pf], extra)
    minq = opt["min_baseq"] if pf != "ont" else min(opt["min_baseq"], 10)
    ev = Evidence(ref.L)
    st = collections.Counter()
    for fid, frag in enumerate(fragments(sample, st, genome)):
        if st["reads"] >= opt["max_reads"]:
            st["truncated"] = 1
            break
        evs, partners = [], []
        for s, q, partner in frag:
            st["reads"] += 1
            s, q = E.trim_adapter(s, q) if pf == "short" else (s, q)
            if len(s) < 35:
                continue
            e = E.analyse(al, s, q)
            if e:
                st["mapped"] += 1
                evs.append(e)
                partners.append(partner)
                if pf != "short":
                    long_read_proof(ev, e, ref.L)
        if evs:
            ev.add(fid, evs, minq, partners)
        if progress and fid % 20000 == 0:
            progress(st["reads"])
    ev.finish()
    calls, err = call_small(ev, ref, opt, db)
    svs = call_sv(ev, ref, opt, al)
    filter_near_sv_breakpoints(calls, svs, ref.L)
    return finish(sample, ref, db, opt, ev, calls, svs, st, err)


def long_read_proof(ev, e, L):
    """A read holding a junction and also an unbroken stretch across the same breakpoint must carry both copies."""
    for a, sa, b, sb, _, _ in e.juncs:
        if sa > 0 and sb > 0:
            for x, y in e.spans:
                if any(x + 50 <= a + k and a + k + 50 < y or x + 50 <= b + k and b + k + 50 < y for k in (0, L)):
                    ev.dup_proof[(a, b)] += 1
                    break


def analyse_contig(sample, name, seq, ref, db, opt, extra=None, al=None):
    opt = dict(opt, platform_used="assembly", min_depth=1, min_alt=1)
    al = al or E.Aligner(ref, "asm", extra)
    clean = "".join(c if c in "ACGT" else "N" for c in seq)
    e = E.analyse(al, clean, None, contig=True)
    if not e:
        raise ValueError(f"{name}: sequence does not align to {ref.accession}")
    ev = Evidence(ref.L)
    ev.add(0, [e], 0, [None])
    ev.finish()
    calls = []
    tot = ev.counts.sum(0)
    for (p, b) in ev.mm:
        if ref.seq[p] != "N" and tot[b, p]:
            calls.append(dict(pos=p + 1, ref=ref.seq[p], alt=BASES[b], type="SNV", af=1.0))
    for s, n in ev.dels:
        r = "".join(ref.seq[(s - 1 + i) % ref.L] for i in range(n + 1))
        if "N" not in r:
            calls.append(dict(pos=(s - 1) % ref.L + 1, ref=r, alt=r[0], type="DEL", af=1.0, size=-n))
    for s, ins in ev.inss:
        r = ref.seq[(s - 1) % ref.L]
        if "N" not in ins:
            calls.append(dict(pos=(s - 1) % ref.L + 1, ref=r, alt=r + ins, type="INS", af=1.0, size=len(ins)))
    for c in calls:
        c.update(depth=1, alt_n=1, fwd=1, rev=0, q=0.0, filter=[], extra_mm=0, numt=None)
    # assembled genomes are trusted for one junction each, and their length separates deletion from duplication
    cov = (ev.depth > 0).mean()
    svs = call_sv(ev, ref, opt, al, contig_len=len(seq)) if cov > 0 else []
    st = collections.Counter(reads=1, mapped=1, ambiguous=sum(c not in "ACGTN" for c in seq), length=len(seq))
    return finish(sample, ref, db, opt, ev, calls, svs, st, {})


def finish(sample, ref, db, opt, ev, calls, svs, st, err):
    major = {c["pos"]: c["alt"] for c in calls if c["type"] == "SNV" and c["af"] >= 0.9 and not c["filter"]}
    for c in calls:
        c["effects"] = effect(ref, c["pos"], c["ref"], c["alt"], major)
        c["gene"] = "/".join(dict.fromkeys(e[0] for e in c["effects"]))
        c["consequence"] = c["effects"][0][1]
        c["protein"] = "; ".join(f"{e[0]} {e[2]}" for e in c["effects"] if e[2])
        c["state"] = "homoplasmic" if c["af"] >= opt["homoplasmy"] else "heteroplasmic"
        c["name"] = hgvs(ref, c)
        k = (c["pos"], c["ref"], c["alt"])
        f, cl, mo = db.freq.get(k), db.clin.get(k), db.model.get(k)
        c["pop_af"] = float(f["af_hom"]) if f else None
        c["pop_max"] = f["popmax"] if f else ""
        c["clinvar"] = f"{cl['significance']}: {cl['conditions']}" if cl else ""
        c["known"] = f"{mo['label']} (PMID {mo['pmid']})" if mo else ""
        c["numt"] = "; ".join(x[0] for x in c["numt"]) if c["numt"] else ""
        c["pass"] = not c["filter"]
        c["filter"] = ";".join(c["filter"]) or "PASS"
    for s in svs:
        s["pass"] = not s["filter"]
        s["filter"] = ";".join(s["filter"]) or "PASS"
        s["name"] = sv_name(s, ref.L)
    calls.sort(key=lambda c: (c["pos"], c["alt"]))
    d = ev.depth
    callable_depth = 1 if opt["platform_used"] == "assembly" else opt["min_depth"]
    covered = d >= callable_depth
    n = np.array([w.mean() for w in np.array_split(d, 400)])
    return dict(id=sample["id"], group=sample.get("group", ""), platform=opt["platform_used"], source=os.path.basename(sample["r1"]),
                variants=calls, svs=svs, consensus=consensus(ref, ev, calls), depth=[round(float(x), 1) for x in n],
                mixture=mixture(calls, db), covered=covered,
                callable=int(covered.sum()),
                qc=dict(reads=st["reads"], mapped=st["mapped"], mean_depth=float(d.mean()), median_depth=float(np.median(d)),
                        breadth=float(covered.mean()), min_depth=int(d.min()),
                        mate_nuclear=st["mate_nuclear"], competitive=bool(st["competitive"]), truncated=bool(st["truncated"]),
                        ambiguous=st["ambiguous"], length=st["length"]))


def hgvs(ref, c):
    """HGVS-style m. name; indels are placed at their 3'-most position as the mtDNA convention requires."""
    L = ref.L
    if c["type"] == "SNV":
        return f"m.{c['pos']}{c['ref']}>{c['alt']}"
    if c["type"] == "DEL":
        n = len(c["ref"]) - 1
        _, room = E.left_align_del(ref, c["pos"] % L, n)
        a = (c["pos"] + room) % L + 1
        b = (a + n - 2) % L + 1
        return f"m.{a}del" if n == 1 else f"m.{a}_{b}del"
    ins = c["alt"][1:]
    _, _, room = E.left_align_ins(ref, c["pos"] % L, ins)
    p = c["pos"] % L + room
    r = room % len(ins)
    ins3 = ins[r:] + ins[:r]
    k = len(ins)
    prev = "".join(ref.seq[(p - k + i) % L] for i in range(k))
    if prev == ins3:
        a, b = (p - k) % L + 1, (p - 1) % L + 1
        return f"m.{a}dup" if k == 1 else f"m.{a}_{b}dup"
    return f"m.{(p - 1) % L + 1}_{p % L + 1}ins{ins3}"


def sv_name(s, L):
    if s["type"] in ("deletion", "tandem_duplication"):  # 3'-most placement, as for small indels
        s["start"], s["end"] = ((s[k] - 1 + s["hom"]) % L + 1 for k in ("start", "end"))
    r = f"{s['start']}_{s['end']}"
    return {"deletion": f"m.{r}del", "tandem_duplication": f"m.{r}dup", "inversion": f"m.{r}inv",
            "translocation": f"m.{r} moved to {s.get('at', '')}", "insertional_duplication": f"m.{r} copied to {s.get('at', '')}",
            "inverted_junction": f"m.{s['start']}::{s['end']} (inverted)"}.get(s["type"], f"m.{s['start']}::foreign")


SOFT = {"PASS", "LowDepth", "LowSupport", "NotSignificant"}


def is_major(c, indel=False):
    """Is this the sample's main allele? Thinly covered sites count when nearly every read agrees."""
    f = set(c["filter"].split(";"))
    if indel and c["type"] != "SNV":
        f.discard("Homopolymer")
    return c["af"] >= 0.5 and f <= {"PASS"} or (c["af"] >= 0.8 and c["alt_n"] >= 4 and f <= SOFT)


def mixture(calls, db):
    """Several known population variants at intermediate levels point to two mitochondrial lineages in one tube."""
    common = set().union(*[d["variants"] for d in db.strains.values()]) if db.strains else set()
    hit = [min(c["af"], 1 - c["af"]) for c in calls if c["pass"] and c["type"] == "SNV" and 0.01 <= min(c["af"], 1 - c["af"])
           and ((c["pop_af"] or 0) >= 1e-3 or f"{c['pos']}{c['ref']}>{c['alt']}" in common)]
    return dict(sites=len(hit), level=float(np.median(hit))) if len(hit) >= 5 else None


def consensus(ref, ev, calls):
    s = list(ref.seq)
    lo = 1 if ev.depth.max() <= 1 else 5
    for p in np.flatnonzero(ev.depth < lo):
        s[p] = "N"
    dels = []
    for c in calls:
        if not is_major(c, True):
            continue
        p = c["pos"] - 1
        if c["type"] == "SNV":
            s[p] = c["alt"]
        elif c["type"] == "INS":
            s[p] = s[p] + c["alt"][1:]
        else:
            dels += [(p + i) % ref.L for i in range(1, len(c["ref"]))]
    for p in dels:
        s[p] = ""
    return "".join(s)
