"""Alignment to a circular genome and extraction of substitutions, indels and rearrangement junctions.

The reference is doubled so molecules crossing the numbering origin align without a break; coordinates are folded back.
All positions here are 0-based unless a name says otherwise.
"""
import re

import mappy
import numpy as np

from .reference import ENC, revcomp

SV_MIN = 50  # events at least this long are reported as rearrangements
ADAPTERS = ("AGATCGGAAGAG", "CTGTCTCTTATACACATCT")
K = 15


class Aligner:
    def __init__(self, ref, preset="sr", extra=None):
        self.ref, self.L, self.dbl = ref, ref.L, ref.dbl
        kw = dict(best_n=10)
        if preset == "asm":
            kw.update(preset="asm20", k=15, w=5)
        else:
            kw.update(preset=preset)
        if preset == "sr":
            kw.update(k=17, w=7)
        self.al = mappy.Aligner(seq=self.dbl, **kw)
        self.preset = preset
        # a sensitive index for short pieces that genome-scale settings discard
        self.fine = self.al if preset == "sr" else mappy.Aligner(seq=self.dbl, k=13, w=3, min_cnt=2, min_chain_score=25, min_dp_score=40, best_n=10)
        self.kmers = {}
        self.rc_dbl = revcomp(self.dbl)
        for s, strand in ((self.dbl, 1), (self.rc_dbl, -1)):
            for i in range(self.L):
                self.kmers.setdefault(s[i:i + K], []).append((i, strand))
        self.extra = mappy.Aligner(extra, preset="sr" if preset == "sr" else None) if extra else None

    # ---- placing short clipped ends that the aligner leaves out
    def place(self, clip):
        """Find a unique near-exact home for a clipped sequence; returns (dbl start, strand) of its first base."""
        n = len(clip)
        for o in range(0, n - K + 1, 5):
            h = self.kmers.get(clip[o:o + K])
            if h and len(h) == 1:
                i, strand = h[0]
                src = self.dbl if strand > 0 else self.rc_dbl
                s = (i - o) % self.L
                t = src[s:s + n]
                if len(t) == n and sum(x == y for x, y in zip(t, clip)) >= 0.9 * n:
                    return (s, 1) if strand > 0 else (2 * self.L - 1 - s, -1)
        return None

    def segments(self, seq):
        """Non-overlapping aligned segments along the read, ordered by read position."""
        hits = [h for h in self.al.map(seq) if h.is_primary]
        segs = sorted(({"q0": h.q_st, "q1": h.q_en, "s": h.strand, "r0": h.r_st, "r1": h.r_en, "cig": h.cigar}
                       for h in hits), key=lambda d: d["q0"])
        if not segs:
            return segs
        # the aligner sometimes drops a middle piece (typically an inverted one); map uncovered stretches by themselves
        extra, at = [], 0
        for a, b in [(d["q0"], d["q1"]) for d in segs] + [(len(seq), len(seq))]:
            if a - at >= 60:
                h = max((h for h in self.fine.map(seq[at:a]) if h.is_primary), key=lambda h: h.mlen, default=None)
                if h and h.mlen >= 40:
                    extra.append({"q0": at + h.q_st, "q1": at + h.q_en, "s": h.strand, "r0": h.r_st, "r1": h.r_en, "cig": h.cigar})
            at = max(at, b)
        return sorted(segs + extra, key=lambda d: d["q0"]) if extra else segs


def left_align_del(ref, s, n):
    """0-based start of an n-base deletion, shifted left as far as the circle allows; also the right-shift room."""
    seq, L = ref.seq, ref.L
    k = 0
    while k < L and seq[(s - 1) % L] == seq[(s + n - 1) % L]:
        s -= 1
        k += 1
    s %= L
    e = 0
    while e < L and seq[(s + e) % L] == seq[(s + n + e) % L]:
        e += 1
    return s, e


def left_align_ins(ref, p, ins):
    """Insertion of `ins` before 0-based base p, shifted left; returns (p, ins, right-shift room)."""
    seq, L = ref.seq, ref.L
    k = 0
    while k < L and seq[(p - 1) % L] == ins[-1]:
        ins = ins[-1] + ins[:-1]
        p -= 1
        k += 1
    p %= L
    e, t = 0, ins
    while e < L and seq[(p + e) % L] == t[0]:
        t = t[1:] + t[0]
        e += 1
    return p, ins, e


def norm_junction(ref, a, sa, b, sb):
    """Canonical form of a junction: last base a read on strand sa, then base b read on strand sb.

    Returns (a, sa, b, sb, homology) with microhomology shifted to a fixed end.
    """
    seq, L = ref.seq, ref.L
    c = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
    if sa < 0 and sb < 0:
        a, sa, b, sb = b, 1, a, 1
    hom = 0
    if sa > 0 and sb > 0:
        while hom < L and seq[a % L] == seq[(b - 1) % L]:
            a, b, hom = a - 1, b - 1, hom + 1
        a, b = a % L, b % L
        hom = 0
        while hom < 1000 and seq[(a + 1 + hom) % L] == seq[(b + hom) % L]:
            hom += 1
        return a, 1, b, 1, hom
    if sa > 0:  # + then -
        if a % L > b % L:
            a, b = b, a
        a, b = a % L, b % L
        while hom < 1000 and seq[a % L] == c[seq[(b + 1) % L]]:
            a, b, hom = a - 1, b + 1, hom + 1
        hom = 0
        while hom < 1000 and seq[(a + 1 + hom) % L] == c[seq[(b - hom) % L]]:
            hom += 1
        return a % L, 1, b % L, -1, hom
    if a % L > b % L:
        a, b = b, a
    a, b = a % L, b % L
    while hom < 1000 and c[seq[(a - 1) % L]] == seq[b % L]:
        a, b, hom = a - 1, b + 1, hom + 1
    a, b = a % L, b % L
    hom = 0
    while hom < 1000 and seq[a % L + hom - L] == c[seq[(b - 1 - hom) % L]]:
        hom += 1
    return a, -1, b, 1, hom


class ReadEvents:
    """What one read (or contig) says about the mitochondrial genome."""
    __slots__ = ("mpos", "mbase", "mq", "strand", "cov", "dels", "inss", "juncs", "clips", "spans", "aligned", "nseg")

    def __init__(self):
        self.mpos, self.mbase, self.mq, self.cov = [], [], [], []
        self.dels, self.inss, self.juncs, self.clips, self.spans = [], [], [], [], []
        self.strand, self.aligned, self.nseg = 1, 0, 0


def trim_adapter(seq, qual):
    for a in ADAPTERS:
        i = seq.find(a)
        if i >= 0:
            return seq[:i], qual[:i] if qual is not None else None
    return seq, qual


def analyse(al, seq, qual, trim=3, anchor=15, contig=False):
    """Align one read and return its ReadEvents, or None if nothing aligns.

    seq/qual are in read orientation; qual is a uint8 array or None.
    """
    ref, L = al.ref, al.L
    segs = al.segments(seq)
    if not segs:
        return None
    n = len(seq)
    ev = ReadEvents()
    ev.strand = max(segs, key=lambda d: d["q1"] - d["q0"])["s"]
    min_clip = 25 if contig else anchor

    # try to place unaligned read ends (short sides of a breakpoint)
    def ungapped_ok(clip, start, strand):
        src = al.dbl[start:start + len(clip)] if strand > 0 else revcomp(al.dbl[max(0, start - len(clip) + 1):start + 1])
        m = min(len(src), len(clip))
        return m and sum(x == y for x, y in zip(src, clip)) >= 0.75 * m

    def lead(d):  # reference base (doubled) that precedes the segment in read direction
        return d["r0"] - 1 if d["s"] > 0 else d["r1"]

    def trail(d):
        return d["r1"] if d["s"] > 0 else d["r0"] - 1

    first, last = segs[0], segs[-1]
    foreign = []
    if first["q0"] >= min_clip:
        clip = seq[:first["q0"]]
        p = lead(first)
        # compare against the reference that would precede it
        rc = revcomp(clip)
        if not ungapped_ok(rc, p % L + (L if first["s"] > 0 else 0), -first["s"]):
            h = al.place(clip)
            if h:
                s, st = h
                m = len(clip)
                r0, r1 = (s, s + m) if st > 0 else (s - m + 1, s + 1)
                if r0 >= 0:
                    segs.insert(0, dict(q0=0, q1=m, s=st, r0=r0, r1=r1, cig=[[m, 0]]))
            elif len(clip) >= 25:
                foreign.append((None, clip, first))
    if n - last["q1"] >= min_clip:
        clip = seq[last["q1"]:]
        p = trail(last)
        if not ungapped_ok(clip, p % L + (0 if last["s"] > 0 else L), last["s"]):
            h = al.place(clip)
            if h:
                s, st = h
                m = len(clip)
                r0, r1 = (s, s + m) if st > 0 else (s - m + 1, s + 1)
                if r0 >= 0:
                    segs.append(dict(q0=last["q1"], q1=n, s=st, r0=r0, r1=r1, cig=[[m, 0]]))
            elif len(clip) >= 25:
                foreign.append((None, clip, last))
    for i, (_, clip, d) in enumerate(foreign):
        head = d is first and clip == seq[:first["q0"]]
        # side: which side of the breakpoint the unmapped sequence lies on, reading the reference + strand
        if head == (d["s"] > 0):
            side, bp = "L", d["r0"] % L       # foreign sequence precedes base bp
        else:
            side, bp = "R", (d["r1"] - 1) % L  # foreign sequence follows base bp
        out = clip if d["s"] > 0 else revcomp(clip)
        ev.clips.append((bp, side, out))

    if contig:  # recover the few bases an aligner leaves off at contig ends
        for d, head in ((segs[0], True), (segs[-1], False)):
            m = d["q0"] if head else n - d["q1"]
            if not 0 < m < 25:
                continue
            up = head != (d["s"] > 0)  # extend towards higher coordinates
            lo, hi = (d["r1"], d["r1"] + m) if up else (d["r0"] - m, d["r0"])
            if lo < 0 or hi > 2 * L:
                continue
            clip = seq[:m] if head else seq[-m:]
            clip = clip if d["s"] > 0 else revcomp(clip)
            if sum(x == y for x, y in zip(clip, al.dbl[lo:hi])) < 0.7 * m:
                continue
            d["cig"] = [list(c) for c in d["cig"]]
            if up:
                d["r1"] += m
                d["cig"].append([m, 0])
            else:
                d["r0"] -= m
                d["cig"].insert(0, [m, 0])
            if head:
                d["q0"] = 0
            else:
                d["q1"] = n

    codes = ENC[np.frombuffer(seq.encode(), np.uint8)]
    qual_f = qual if qual is not None else np.full(n, 40, np.uint8)
    rc_codes = None
    ev.nseg = len(segs)

    for d in segs:
        if d["s"] > 0:
            sc, sq, q = codes, qual_f, d["q0"]
            text = seq
        else:
            if rc_codes is None:
                rc_codes = np.where(codes[::-1] < 4, 3 - codes[::-1], 4).astype(np.uint8)
                rc_qual = qual_f[::-1]
                rc_text = revcomp(seq)
            sc, sq, q, text = rc_codes, rc_qual, n - d["q1"], rc_text
        r = d["r0"]
        q_start, r_start = q, r
        t0 = 0 if contig else trim
        blk = r
        for ln, op in d["cig"]:
            if op in (0, 7, 8):
                a, b = q, q + ln
                if q == q_start:
                    a += t0
                e = d["q1"] if d["s"] > 0 else n - d["q0"]
                if b == e:
                    b -= t0
                if b > a:
                    ra = r + (a - q)
                    ev.cov.append((ra, sc[a:b], sq[a:b]))
                    mm = np.flatnonzero(sc[a:b] != al.ref.dcodes[ra:ra + b - a])
                    if len(mm):
                        ev.mpos.extend(((mm + ra) % L).tolist())
                        ev.mbase.extend(sc[a:b][mm].tolist())
                        ev.mq.extend(sq[a:b][mm].tolist())
                q += ln
                r += ln
                ev.aligned += ln
            elif op == 1:
                ins = text[q:q + ln]
                edge = min(q - q_start, (d["q1"] if d["s"] > 0 else n - d["q0"]) - q - ln)
                if ln >= SV_MIN:
                    big_insertion(al, ev, r, ins, edge)
                elif "N" not in ins and (contig or sq[max(0, q - 1):q + ln + 1].mean() >= 15):
                    p, s2, room = left_align_ins(ref, r, ins)
                    # require the read to cover the whole repeat plus 5 bases each side
                    ok = contig or (r_start <= r - ((r - p) % L) - 5 and d["r1"] >= r - ((r - p) % L) + room + 5)
                    if ok:
                        ev.inss.append((p, s2))
                q += ln
            elif op in (2, 3):
                if ln >= SV_MIN:
                    ev.spans.append((blk, r))
                    blk = r + ln
                    if contig or min(q - q_start, (d["q1"] if d["s"] > 0 else n - d["q0"]) - q) >= anchor:
                        ev.juncs.append((*norm_junction(ref, r - 1, 1, r + ln, 1), ""))
                else:
                    p, room = left_align_del(ref, r, ln)
                    s = r - ((r - p) % L)
                    if contig or (r_start <= s - 5 and d["r1"] >= s + ln + room + 5):
                        ev.dels.append((p, ln))
                r += ln
        ev.spans.append((blk, r))

    # junctions between consecutive segments of the read
    for x, y in zip(segs, segs[1:]):
        if not contig and (x["q1"] - x["q0"] < anchor or y["q1"] - y["q0"] < anchor):
            continue
        ov = x["q1"] - y["q0"]
        if ov > 60 and not contig or ov > 2000:
            continue
        gap = seq[x["q1"]:y["q0"]] if ov < 0 else ""
        if len(gap) > 60 and not contig and al.preset == "sr":
            continue
        a = x["r1"] - 1 if x["s"] > 0 else x["r0"]
        b = y["r0"] if y["s"] > 0 else y["r1"] - 1
        if ov > 0:
            b = b + ov if y["s"] > 0 else b - ov
        if x["s"] == y["s"]:
            if x["s"] < 0:
                a, b, gap = b, a, revcomp(gap)
            a, b = a % L, b % L
            jump = (b - a - 1) % L
            if jump == 0 and not gap:
                continue
            if not contig and jump < SV_MIN or (contig and jump < SV_MIN):
                if jump == 0:
                    if len(gap) >= SV_MIN:
                        big_insertion(al, ev, a + 1, gap, 99)
                    else:
                        p, s2, _ = left_align_ins(ref, a + 1, gap)
                        ev.inss.append((p, s2))
                elif not gap or contig:
                    p, _ = left_align_del(ref, a + 1, jump)
                    ev.dels.append((p, jump))
                    if gap and len(gap) < SV_MIN:
                        p, s2, _ = left_align_ins(ref, a + 1, gap)
                        ev.inss.append((p, s2))
                continue
            back = L - jump  # length of the tandem duplication reading of this junction
            if back < SV_MIN and gap:
                if len(gap) >= SV_MIN:
                    big_insertion(al, ev, a + 1, gap, 99)
                continue
            if back < SV_MIN:
                p, s2, _ = left_align_ins(ref, a + 1, "".join(ref.seq[(b + i) % L] for i in range(back)))
                ev.inss.append((p, s2))
                continue
            ev.juncs.append((*norm_junction(ref, a, 1, b, 1), gap))
        else:
            ev.juncs.append((*norm_junction(ref, a, x["s"], b, y["s"]), gap))
    return ev


def big_insertion(al, ev, r, ins, edge):
    """An inserted block of 50 bases or more: tandem copy, mtDNA moved from elsewhere, or novel sequence."""
    L = al.L
    a, b = (r - 1) % L, r % L
    if edge < 15:
        return
    t = tandem(al, r % L + L, ins)
    if t:
        ev.juncs.append((*norm_junction(al.ref, t[1], 1, t[0], 1), ""))
        return
    hits = [h for h in al.fine.map(ins) if h.is_primary]
    if hits:
        h = max(hits, key=lambda h: h.mlen)
        if h.q_en - h.q_st >= 0.8 * len(ins):
            if h.strand > 0:
                s, e = h.r_st - h.q_st, h.r_en - 1 + (len(ins) - h.q_en)
                j1, j2 = (a, 1, s, 1), (e, 1, b, 1)
            else:
                s, e = h.r_st - (len(ins) - h.q_en), h.r_en - 1 + h.q_st
                j1, j2 = (a, 1, e, -1), (s, -1, b, 1)
            for j in (j1, j2):
                if j[1] == j[3] and (j[2] - j[0] - 1) % L == 0:
                    continue  # seamless side of a tandem duplication
                ev.juncs.append((*norm_junction(al.ref, *j), ""))
            return
    ev.clips.append((a, "R", ins))
    ev.clips.append((b, "L", ins))


def tandem(al, r, ins):
    """(first, last) base of the repeated unit if an insertion before doubled position r copies its neighbourhood.

    The aligner may open the gap anywhere inside the unit, so the insert can start with what follows r and end with
    what precedes it.
    """
    n = len(ins)
    x = ENC[np.frombuffer(ins.encode(), np.uint8)]
    c = al.ref.dcodes
    if n > al.L or r - n < 0:
        return None
    after = np.take(c, np.arange(r, r + n), mode="wrap") == x
    before = np.take(c, np.arange(r - n, r)) == x
    m = np.concatenate([[0], np.cumsum(after)]) + np.concatenate([np.cumsum(before[::-1])[::-1], [0]])
    i = int(m.argmax())
    if m[i] < 0.85 * n:
        return None
    return r - (n - i), r + i - 1


def consensus_clip(clips, side):
    """Majority sequence of clipped ends, read outwards from the breakpoint."""
    seqs = [c if side == "R" else c[::-1] for c in clips]
    out = []
    for i in range(max(map(len, seqs))):
        col = [s[i] for s in seqs if len(s) > i]
        if len(col) < 2 and len(seqs) > 1:
            break
        top = max(set(col), key=col.count)
        if col.count(top) < 0.6 * len(col):
            break
        out.append(top)
    s = "".join(out)
    return s if side == "R" else s[::-1]


def low_complexity(s):
    return len(s) < 20 or max(s.count(b) for b in "ACGTN") > 0.75 * len(s) or bool(re.search(r"^(.{1,3})\1{8,}", s))
