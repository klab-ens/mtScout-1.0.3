"""Reference-checked cohort matching and comparative mitochondrial alignments."""

import csv
from collections import Counter, defaultdict
from pathlib import Path
from .reference import load


def cohort(path, sites, reference, focal):
    if load(custom=reference).seq != focal.seq:
        raise ValueError("Published reference differs from focal sequence")
    with open(path, encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        needed = {"animal", "ref_num", "ref", "mutated_base"}
        for line in reader:
            keys = [k.strip().lower() for k in line]
            if needed.issubset(keys):
                break
        else:
            raise ValueError("Missing published call columns")
        animals = defaultdict(set)
        samples = defaultdict(set)
        seen = defaultdict(set)
        n = 0
        for line in reader:
            if not any(line):
                continue
            r = dict(zip(keys, map(str.strip, line)))
            if any(not r.get(k) for k in needed):
                raise ValueError("Incomplete cohort row")
            pos = int(r["ref_num"])
            a, b = r["ref"].upper(), r["mutated_base"].upper()
            if not 1 <= pos <= focal.L:
                raise ValueError("Position outside reference")
            key = f"m.{pos}{a}>{b}"
            seen[pos].add(key)
            animals[key].add(r["animal"])
            samples[key].add(
                (r["animal"], r.get("sample_name") or r.get("tissue") or "")
            )
            n += 1
        if not n:
            raise ValueError("Empty cohort")
    return [
        dict(
            variant=v,
            cohort=Path(path).name,
            status=(
                "unsupported deletion"
                if not b
                else "matched"
                if animals[v]
                else "unlisted"
            ),
            animals=len(animals[v]) if b else None,
            samples=len(samples[v]) if b else None,
            other_calls=",".join(sorted(seen[p + 1] - {v})),
        )
        for v, (p, a, b) in sites.items()
    ]


def conservation(reference, panel, sites):
    from Bio import Align, SeqIO
    from Bio.Seq import Seq
    from Bio.Align import substitution_matrices

    focal = SeqIO.read(reference, "genbank")
    matrix = substitution_matrices.load("BLOSUM62")
    aa = Align.PairwiseAligner(
        mode="global",
        substitution_matrix=matrix,
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )
    dna = Align.PairwiseAligner(
        mode="global",
        match_score=2,
        mismatch_score=-1,
        open_gap_score=-7,
        extend_gap_score=-0.5,
    )

    def features(record):
        for f in record.features:
            if f.type not in ("CDS", "tRNA", "rRNA"):
                continue
            label = f.qualifiers.get("product", f.qualifiers.get("gene", [""]))[
                0
            ].lower()
            if not label:
                continue
            if f.type == "CDS":
                seq = f.qualifiers.get("translation", [""])[0]
            else:
                seq = str(f.extract(record.seq))
            if seq:
                yield (f.type, label), f, seq

    queries = []
    for key, f, seq in features(focal):
        protein = f.type == "CDS"
        for v, (p, ref, alt) in sites.items():
            if p not in f.location or not alt:
                continue
            i = list(f.location).index(p)
            b = alt if f.location.strand == 1 else str(Seq(alt).complement())
            if protein:
                codon = list(str(f.extract(focal.seq))[i // 3 * 3 : i // 3 * 3 + 3])
                if len(codon) != 3:
                    continue
                codon[i % 3] = b
                b = str(Seq("".join(codon)).translate(table=2))
                i //= 3
            if i < len(seq):
                queries.append((v, key, seq, i, b))
    counts = defaultdict(Counter)
    seen = {focal.id}
    for path in panel:
        for record in SeqIO.parse(path, "genbank"):
            if record.id in seen or not record.seq.defined:
                continue
            seen.add(record.id)
            genes = defaultdict(list)
            for key, _, seq in features(record):
                genes[key].append(seq)
            cache = {}
            for v, key, seq, i, b in queries:
                if len(genes[key]) != 1:
                    continue
                q = genes[key][0]
                protein = key[0] == "CDS"
                if (key, seq) not in cache:
                    z = (aa if protein else dna).align(seq, q)[0]
                    cache[key, seq] = z.indices[1, z.inverse_indices[0]]
                j = cache[key, seq][i]
                if j >= 0 and q[j] in ("ACDEFGHIKLMNPQRSTVWY" if protein else "ACGT"):
                    counts[v, key][q[j]] += 1
    if len(seen) == 1:
        raise ValueError("No comparison records")
    rows = []
    for v, key, seq, i, b in queries:
        a = seq[i]
        c = counts[v, key]
        n = sum(c.values())
        rows.append(
            dict(
                variant=v,
                feature=key[1],
                type=key[0],
                position=i + 1,
                reference=a,
                alternate=b,
                aligned=n,
                reference_pct=100 * c[a] / n if n else None,
                alternate_count=c[b] if n else None,
                BLOSUM62=matrix[a, b] if key[0] == "CDS" and b != "*" else None,
            )
        )
    for v in sites:
        if not any(x["variant"] == v for x in rows):
            rows.append(
                dict(
                    variant=v,
                    feature="unmapped",
                    type="",
                    position="",
                    reference="",
                    alternate="",
                    aligned=0,
                    reference_pct=None,
                    alternate_count=None,
                    BLOSUM62=None,
                )
            )
    return rows
