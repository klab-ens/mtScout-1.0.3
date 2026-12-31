"""Consequences of variants: coding effect, tRNA/rRNA/regulatory location, databases, rearrangement content."""
from .reference import AA3, CODON, STARTS, load_json, load_tsv, revcomp

RANK = ["frameshift", "stop_gained", "start_lost", "stop_lost", "inframe_deletion", "inframe_insertion", "missense",
        "tRNA", "rRNA", "synonymous", "origin", "control_region", "noncoding"]
KIND = {"tRNA": "tRNA", "rRNA": "rRNA", "D-loop": "control_region", "rep_origin": "origin"}


def cds_of(ref, f, changes=None):
    """Coding sequence with 1-based single-base `changes` applied. Trailing A's from polyadenylation complete the stop."""
    changes = changes or {}
    s = "".join(changes.get(p, ref.seq[p - 1]) for p in f.pos.tolist())
    if f.strand < 0:
        s = revcomp(s)
    if len(s) % 3:
        s += "A" * (3 - len(s) % 3)
    return s


def translate(s, first=True):
    p = "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
    return ("M" + p[1:]) if first and s[:3] in STARTS else p


def coding_index(f, pos):
    i = int((f.pos == pos).argmax())
    return i if f.strand > 0 else len(f) - 1 - i


def effect(ref, pos, r, a, background=None):
    """List of (gene, consequence, protein change) for a variant given as VCF-style ref/alt at 1-based pos.

    `background` holds the sample's other near-homoplasmic substitutions so that two changes in one codon are read together.
    """
    out = []
    L = ref.L
    if len(r) == len(a) == 1:
        for f in ref.at(pos):
            if f.kind != "CDS":
                out.append((f.name, KIND.get(f.kind, "noncoding"), ""))
                continue
            bg = {p: b for p, b in (background or {}).items() if p in f.set and p != pos}
            i = coding_index(f, pos) // 3
            wt, mu = cds_of(ref, f, bg), cds_of(ref, f, {**bg, pos: a})
            w, m = wt[3 * i:3 * i + 3], mu[3 * i:3 * i + 3]
            aw, am = CODON.get(w, "X"), CODON.get(m, "X")
            if i == 0:
                ok = m in STARTS
                out.append((f.name, "synonymous" if ok else "start_lost", "p.Met1=" if ok else "p.Met1?"))
            elif aw == am:
                out.append((f.name, "synonymous", f"p.{AA3.get(aw, 'Xaa')}{i + 1}="))
            else:
                c = "stop_gained" if am == "*" else "stop_lost" if aw == "*" else "missense"
                out.append((f.name, c, f"p.{AA3.get(aw, 'Xaa')}{i + 1}{AA3.get(am, 'Xaa')}"))
    else:
        d = len(a) - len(r)
        if d < 0:
            touched = [(pos + k - 1) % L + 1 for k in range(len(a), len(r))]
        else:
            touched = [pos, pos % L + 1]
        seen = []
        for p in touched:
            for f in ref.at(p):
                if f not in seen:
                    seen.append(f)
        for f in seen:
            hit = [p for p in touched if p in f.set]
            if d > 0 and len(hit) < 2:
                continue  # insertion at the edge, outside the gene
            if f.kind != "CDS":
                out.append((f.name, KIND.get(f.kind, "noncoding"), ""))
                continue
            n = len(hit) if d < 0 else d
            i = min(coding_index(f, p) for p in hit) + (1 if d > 0 else 0)
            aa = CODON.get(cds_of(ref, f)[3 * (i // 3):3 * (i // 3) + 3], "X")
            tag = f"p.{AA3.get(aa, 'Xaa')}{i // 3 + 1}"
            if i < 3 and d < 0:
                out.append((f.name, "start_lost", "p.Met1?"))
            elif n % 3:
                out.append((f.name, "frameshift", tag + "fs"))
            elif d < 0:
                out.append((f.name, "inframe_deletion", f"{tag}del ({n // 3} aa)"))
            else:
                out.append((f.name, "inframe_insertion", f"{tag}ins ({n // 3} aa)"))
    if not out:
        out = [("-", "noncoding", "")]
    out.sort(key=lambda x: RANK.index(x[1]))
    if any(o[1] not in ("control_region", "origin", "noncoding") for o in out):
        out = [o for o in out if o[1] not in ("noncoding",)]
    return out


class Databases:
    """Bundled public annotation. Every table is optional so a custom reference still works."""

    def __init__(self, ref):
        self.freq, self.clin, self.model, self.numt, self.numt_regions = {}, {}, {}, {}, []
        if ref.species == "human":
            for d in load_tsv("human_gnomad.tsv"):
                self.freq[(int(d["pos"]), d["ref"], d["alt"])] = d
            for d in load_tsv("human_clinvar.tsv"):
                self.clin[(int(d["pos"]), d["ref"], d["alt"])] = d
        if ref.species == "mouse":
            for d in load_json("mouse_models.json", []):
                self.model[(d["pos"], d["ref"], d["alt"])] = d
        if ref.species in ("human", "mouse"):
            for d in load_tsv(f"numt_{ref.species}.tsv"):
                loc = f"chr{d['chrom']}:{d['start']}-{d['end']}"
                self.numt_regions.append((int(d["mt_start"]), int(d["mt_end"]), float(d["identity"]), loc))
                for v in filter(None, d["variants"].split(",")):
                    self.numt.setdefault(v, []).append((loc, float(d["identity"])))
        self.strains = load_json("mouse_strains.json", {}) if ref.species == "mouse" else {}
        self.known_lineage = {k for k, d in self.freq.items() if float(d["af_hom"]) >= 1e-3}
        for d in self.strains.values():
            for v in d["variants"]:
                self.known_lineage.add((int(v[:-3]), v[-3], v[-1]))

    def numt_hit(self, pos, r, a):
        if len(r) == len(a) == 1:
            k = f"{pos}{r}>{a}"
        elif len(r) > len(a):
            k = f"{pos + len(a)}del{len(r) - len(a)}"
        else:
            k = f"{pos}ins{a[len(r):]}"
        return self.numt.get(k)


def arc(ref, a, b):
    """Positions from a to b (1-based, inclusive) walking forward round the circle."""
    n = (b - a) % ref.L + 1
    return n


def in_arc(ref, p, a, b):
    return (p - a) % ref.L <= (b - a) % ref.L


def genes_in_arc(ref, a, b):
    """(fully contained genes, partly contained genes, replication origins touched)."""
    n = (b - a) % ref.L + 1
    full, part, ori = [], [], []
    for f in ref.features:
        k = sum((p - a) % ref.L < n for p in f.pos.tolist())
        if not k:
            continue
        if f.kind == "rep_origin":
            ori.append(f.name)
        elif f.kind == "D-loop":
            (part if k < len(f) else full).append(f.name)
        else:
            (full if k == len(f) else part).append(f.name)
    return full, part, ori


def fusion(ref, a, b):
    """If a junction a|b joins two protein genes on the same strand, say whether the reading frame is kept."""
    fa = [f for f in ref.at(a) if f.kind == "CDS"]
    fb = [f for f in ref.at(b) if f.kind == "CDS"]
    for x in fa:
        for y in fb:
            if x.strand != y.strand:
                continue
            pa, pb = coding_index(x, a) % 3, coding_index(y, b) % 3
            ok = (pb - pa) % 3 == 1 if x.strand > 0 else (pa - pb) % 3 == 1
            up, dn = (x, y) if x.strand > 0 else (y, x)
            nm = f"{up.name}::{dn.name}" if up is not dn else up.name
            return f"{nm} {'in-frame' if ok else 'out-of-frame'}"
    return ""
