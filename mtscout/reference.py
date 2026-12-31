"""Reference genomes, gene annotation and the vertebrate mitochondrial genetic code."""
import json
import os
import re

import numpy as np

DATA = os.environ.get("MTSCOUT_DATA") or os.path.join(os.path.dirname(__file__), "data")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
AA1 = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"  # NCBI table 2
CODON = {a + b + c: AA1[16 * i + 4 * j + k]
         for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}
AA3 = dict(A="Ala", R="Arg", N="Asn", D="Asp", C="Cys", Q="Gln", E="Glu", G="Gly", H="His", I="Ile", L="Leu",
           K="Lys", M="Met", F="Phe", P="Pro", S="Ser", T="Thr", W="Trp", Y="Tyr", V="Val")
AA3["*"] = "Ter"
STARTS = {"ATG", "ATA", "ATT", "ATC", "GTG"}
BUNDLED = {"mouse": "NC_005089.1", "human": "NC_012920.1"}
ENC = np.full(256, 4, np.uint8)
for _i, _b in enumerate("ACGT"):
    ENC[ord(_b)] = ENC[ord(_b.lower())] = _i
BASES = "ACGTN"


def revcomp(s):
    return s.translate(COMP)[::-1]


class Feature:
    """A gene or region. `segs` holds 1-based inclusive (start, end) pairs in genome order of transcription start."""

    def __init__(self, name, kind, segs, strand):
        self.name, self.kind, self.segs, self.strand = name, kind, [tuple(s) for s in segs], strand
        self.pos = np.concatenate([np.arange(a, b + 1) for a, b in self.segs])
        self.start, self.end = self.segs[0][0], self.segs[-1][1]
        self.set = set(self.pos.tolist())

    def __len__(self):
        return len(self.pos)

    def json(self):
        return dict(name=self.name, kind=self.kind, segs=self.segs, strand=self.strand)


class Reference:
    def __init__(self, seq, features, species="custom", accession="custom"):
        self.seq = seq.upper()
        self.L = len(seq)
        self.features = features
        self.species, self.accession = species, accession
        self.dbl = self.seq * 2
        self.codes = ENC[np.frombuffer(self.seq.encode(), np.uint8)]
        self.dcodes = np.concatenate([self.codes, self.codes])
        self.by_pos = [[] for _ in range(self.L + 1)]
        for f in features:
            for p in f.pos.tolist():
                self.by_pos[p].append(f)
        run = np.ones(self.L, int)  # length of the homopolymer run each base sits in
        i = 0
        while i < self.L:
            j = i
            while j < self.L and self.seq[j] == self.seq[i]:
                j += 1
            run[i:j] = j - i
            i = j
        self.run = run

    def at(self, pos):
        """Features covering a 1-based position; genes come before regions."""
        return self.by_pos[(pos - 1) % self.L + 1]

    def base(self, pos):
        return self.seq[(pos - 1) % self.L]


GENE_ALIAS = {"COX1": "CO1", "COX2": "CO2", "COX3": "CO3", "COI": "CO1", "COII": "CO2", "COIII": "CO3"}


def parse_genbank(text):
    """Minimal GenBank reader: sequence plus CDS/tRNA/rRNA/D-loop/rep_origin features."""
    head, body = text.split("FEATURES", 1)
    ftxt, otxt = body.split("ORIGIN", 1)
    seq = re.sub(r"[^A-Za-z]", "", otxt.split("//")[0]).upper()
    acc = (re.search(r"VERSION\s+(\S+)", head) or [0, "custom"])[1]
    org = (re.search(r"ORGANISM\s+(.+)", head) or [0, ""])[1].strip()
    feats = []
    for m in re.finditer(r"^     (\S+) +(.+?)(?=^     \S|\Z)", ftxt, re.M | re.S):
        kind, rest = m[1], m[2]
        if kind not in ("CDS", "tRNA", "rRNA", "D-loop", "rep_origin", "misc_feature"):
            continue
        loc = re.sub(r"\s", "", rest.split("\n                     /")[0])
        segs = [(int(a), int(b or a)) for a, b in re.findall(r"(\d+)(?:\.\.[<>]?(\d+))?", loc)]
        gene = (re.search(r'/gene="([^"]+)"', rest) or [0, None])[1]
        if gene:
            gene = gene.replace("mt-", "").replace("MT-", "").upper()
            gene = GENE_ALIAS.get(gene, gene)
        elif kind == "D-loop":
            gene = "D-loop"
        elif kind == "rep_origin":
            gene = "Ori%d" % segs[0][0]
        else:
            continue
        if kind != "misc_feature":
            feats.append(Feature(gene, kind, segs, -1 if "complement" in loc else 1))
    if not any(f.kind == "D-loop" for f in feats):
        pass
    return seq, feats, acc, org


def load(species="mouse", custom=None):
    if custom:
        text = open(custom).read()
        if text.lstrip().startswith(">"):
            seq = "".join(text.split("\n")[1:]).replace(" ", "").strip()
            return finish(Reference(seq, [], "custom", text.split()[0][1:]))
        seq, feats, acc, org = parse_genbank(text)
        sp = "custom"
        for k, a in BUNDLED.items():
            if a == acc:
                sp = k
        return finish(Reference(seq, feats, sp, acc))
    acc = BUNDLED[species]
    seq, feats, acc, _ = parse_genbank(open(os.path.join(DATA, acc + ".gb")).read())
    return finish(Reference(seq, feats, species, acc))


def finish(ref):
    """Identify the light-strand origin and a heavy-strand origin proxy (the control region)."""
    ref.oriL = ref.oriH = None
    for f in ref.features:
        if f.kind == "D-loop":
            ref.oriH = f
    names = {f.name: f for f in ref.features}
    n, c = names.get("TRNN"), names.get("TRNC")
    if n and c:  # OriL sits between tRNA-Asn and tRNA-Cys (WANCY cluster)
        a, b = min(n.segs)[0], max(c.segs)[1]
        lo, hi = max(x for _, x in n.segs) + 1, min(x for x, _ in c.segs) - 1
        if a < lo <= hi < b:
            ref.oriL = Feature("OriL", "rep_origin", [(lo, hi)], -1)
            ref.features = [f for f in ref.features if f.kind != "rep_origin"] + [ref.oriL]
            for p in range(lo, hi + 1):
                ref.by_pos[p] = [f for f in ref.by_pos[p] if f.kind != "rep_origin"] + [ref.oriL]
    return ref


def load_json(name, default=None):
    p = os.path.join(DATA, name)
    return json.load(open(p)) if os.path.exists(p) else default


def load_tsv(name):
    p = os.path.join(DATA, name)
    if not os.path.exists(p):
        return []
    with open(p) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh]
