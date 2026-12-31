"""Targeted, fragment-level follow-up independent of discovery thresholds."""

import csv
import hashlib
import itertools
import re
from collections import Counter, defaultdict
from pathlib import Path

from . import events
from .reference import BASES, load, revcomp
from .sample import _fastq_records


def configure(sub):
    p = sub.add_parser(
        "review", help="targeted paired reads, conservation and published calls"
    )
    p.add_argument("--targets", required=True)
    p.add_argument(
        "--reference", required=True, help="focal mitochondrial GenBank or FASTA"
    )
    p.add_argument("--samples", help="paired FASTQ sample sheet")
    p.add_argument("--control", help="control label for a two-group comparison")
    p.add_argument("--panel", nargs="+", help="comparison GenBank files")
    p.add_argument(
        "--cohort",
        action="append",
        default=[],
        help="published variant CSV, repeatable",
    )
    p.add_argument(
        "--cohort-reference", help="published coordinate system as FASTA or GenBank"
    )
    p.add_argument("--min-depth", type=int, default=20)
    p.add_argument("-o", "--out", required=True)


def table(path, rows):
    if not rows:
        return
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def targets(path, ref):
    sites = {}
    for line in Path(path).read_text(encoding="utf-8-sig").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        v = re.split("[,\t]", line)[0].strip()
        if v == "variant":
            continue
        m = re.fullmatch(r"m\.([1-9]\d*)(?:([ACGT])>([ACGT])|del)", v)
        if not m or v in sites:
            raise ValueError(f"Invalid or duplicate target {v}")
        i, a, b = m.groups()
        p = int(i) - 1
        if p >= ref.L or (a and (a == b or ref.seq[p] != a)):
            raise ValueError(f"Reference mismatch at {v}")
        sites[v] = (p, a or ref.seq[p], b)
    if not sites:
        raise ValueError("No targets")
    return sites


def repeat_pattern(seq, p):
    left = right = p
    while left and seq[left - 1] == seq[p]:
        left -= 1
    while right + 1 < len(seq) and seq[right + 1] == seq[p]:
        right += 1
    if left < 10 or right + 11 > len(seq) or left == right:
        raise ValueError(
            "Deletion needs an internal homopolymer and ten flanking bases"
        )
    return re.compile(
        seq[left - 10 : left] + "(" + seq[p] + "*)" + seq[right + 1 : right + 11]
    ), right - left + 1


def observe(read, quality, al, ref, snvs, patterns):
    s, q = events.trim_adapter(read, quality)
    calls = {}
    if snvs and len(s) >= 35:
        ev = events.analyse(al, s, q)
        if ev:
            for start, bases, scores in ev.cov:
                for v, p in snvs.items():
                    i = (p - start) % ref.L
                    if v in calls or i >= len(bases) or scores[i] < 20:
                        continue
                    edge = min(i, len(bases) - 1 - i)
                    strict = (
                        edge >= 10
                        and scores[i] >= 30
                        and min(scores[i - 10 : i + 11]) >= 20
                    )
                    if strict:
                        strict = all(
                            BASES[int(bases[i + j])] == ref.seq[(p + j) % ref.L]
                            for j in range(-10, 11)
                            if j
                        )
                    calls[v] = (
                        BASES[int(bases[i])],
                        ev.strand,
                        int(scores[i]),
                        edge,
                        strict,
                    )
    for v, (pattern, n) in patterns.items():
        matches = []
        for seq, qs, d in ((s, q, 1), (revcomp(s), q[::-1], -1)):
            for m in pattern.finditer(seq):
                score = int(min(qs[m.start() : m.end()]))
                if score >= 20:
                    matches.append(
                        (
                            len(m[1]) - n,
                            d,
                            score,
                            min(m.start(), len(seq) - m.end()),
                            score >= 30,
                        )
                    )
        if len(matches) == 1:
            calls[v] = matches[0]
    return calls


def pct(x, n):
    return 100 * x / n if n else None


def scan(sample, sites, ref, mindepth):
    al = events.Aligner(ref, "sr")
    snvs = {v: p for v, (p, _, b) in sites.items() if b}
    patterns = {
        v: repeat_pattern(ref.seq, p) for v, (p, _, b) in sites.items() if not b
    }
    counts = defaultdict(Counter)
    distinct = defaultdict(set)
    tiles = defaultdict(set)
    tags = Counter()
    indexed = defaultdict(Counter)
    reads = [_fastq_records(sample[k], headers=True) for k in ("r1", "r2")]
    for pair in itertools.zip_longest(*reads):
        x, y = pair
        if x is None or y is None or x[0] != y[0] or x[1] == 2 or y[1] == 1:
            raise ValueError("Unmatched FASTQ mates in " + sample["id"])
        tag = x[4] if x[4] and x[4] == y[4] else None
        if tag:
            tags[tag] += 1
        a, b = [observe(z[2], z[3], al, ref, snvs, patterns) for z in pair]
        if not (a or b):
            continue
        signature = hashlib.blake2b(
            (x[2] + "|" + y[2]).encode(), digest_size=16
        ).digest()
        for v in a.keys() | b.keys():
            c = counts[v]
            both = v in a and v in b
            if both and a[v][0] != b[v][0]:
                c["conflicts"] += 1
                continue
            base, strand, score, edge, strict = a.get(v) or b[v]
            if base == "N":
                continue
            _, r, t = sites[v]
            if not t:
                r, t = 0, -1
            kind = "alt" if base == t else "ref" if base == r else "other"
            c["depth"] += 1
            c[kind] += 1
            c[kind + ("_F" if strand > 0 else "_R")] += 1
            c[kind + "_Q"] += score
            c[kind + "_edge"] += edge
            c[kind + "_near"] += int(edge < 5)
            if both:
                c["pairs"] += 1
                c["paired_alt"] += int(kind == "alt")
            if strict or (both and b[v][4]):
                c["strict_depth"] += 1
                c["strict_alt"] += int(kind == "alt")
            if tag:
                indexed[v, tag]["depth"] += 1
                indexed[v, tag]["alt"] += int(kind == "alt")
            if kind != "other":
                distinct[v, kind].add(signature)
            if kind == "alt" and x[0].count(":") >= 6:
                tiles[v].add(":".join(x[0].split(":")[:-2]))
    modal = tags.most_common(1)[0][0] if tags else None
    for v in sites:
        c = counts[v]
        u, w = [len(distinct[v, k]) for k in ("alt", "ref")]
        ix = indexed[v, modal]
        row = dict(sample=sample["id"], group=sample["group"], variant=v)
        for k in "depth ref alt other alt_F alt_R ref_F ref_R conflicts strict_depth strict_alt pairs paired_alt".split():
            row[k] = c[k]
        row.update(
            distinct_alt=u,
            distinct_ref=w,
            alt_tiles=len(tiles[v]) or None,
            indexed_alt=ix["alt"],
            indexed_depth=ix["depth"],
        )
        for key, num, den in [
            ("AF", c["alt"], c["depth"]),
            ("strict", c["strict_alt"], c["strict_depth"]),
            ("paired", c["paired_alt"], c["pairs"]),
            ("distinct", u, u + w),
            ("indexed", ix["alt"], ix["depth"]),
        ]:
            row[key] = pct(num, den) if den >= mindepth else None
        for k in ("alt", "ref"):
            for metric in ("Q", "edge", "near"):
                row[k + "_" + metric] = c[k + "_" + metric] / c[k] if c[k] else None
        f, r = [pct(c["alt_" + s], c["alt_" + s] + c["ref_" + s]) for s in ("F", "R")]
        ratio = f / r if r and f is not None else None
        row["strand_ratio"] = ratio
        flags = []
        if row["AF"] is None:
            flags.append("low depth")
        elif c["alt"]:
            if not ratio or not 0.8 <= ratio <= 1.25:
                flags.append("strand imbalance")
            if row["alt_Q"] < 35 or (c["ref"] and row["alt_Q"] < row["ref_Q"] - 1):
                flags.append("quality")
            if c["ref"] and (
                row["alt_near"] > row["ref_near"] + 0.05
                or row["alt_edge"] < row["ref_edge"] - 5
            ):
                flags.append("block edge")
            if c["paired_alt"] < 50 or u < 100:
                flags.append("limited support")
            for k, lo, hi in [
                ("paired", 0.75, 1.25),
                ("strict", 0.75, 1.25),
                ("distinct", 2 / 3, 1.5),
            ]:
                if row[k] is None or not lo <= row[k] / row["AF"] <= hi:
                    flags.append(k + " shift or unavailable")
        else:
            flags.append("no alternate observed")
        row["review"] = " | ".join(flags) or "passes read checks"
        yield row


def statistics(rows, control):
    import numpy as np
    from scipy.stats import ttest_ind
    from math import comb

    groups = {r["group"] for r in rows}
    if len(groups) != 2 or control not in groups or "" in groups:
        raise ValueError("Specify two named groups including the control")
    output = []
    for metric in ("AF", "strict", "paired", "distinct", "indexed"):
        tests = []
        for v in dict.fromkeys(r["variant"] for r in rows):
            a, b = [
                [
                    r[metric]
                    for r in rows
                    if r["variant"] == v
                    and (r["group"] == control) == g
                    and r[metric] is not None
                ]
                for g in (True, False)
            ]
            if min(len(a), len(b)) < 2:
                continue
            delta = np.mean(b) - np.mean(a)
            n = comb(len(a + b), len(a))
            exact = None
            if n <= 100000:
                total = sum(a + b)

                def extreme(x):
                    return (
                        abs(sum(x) / len(a) - (total - sum(x)) / len(b))
                        >= abs(delta) - 1e-12
                    )

                exact = (
                    sum(extreme(x) for x in itertools.combinations(a + b, len(a))) / n
                )
            p = (
                ttest_ind(a, b, equal_var=False).pvalue
                if np.ptp(a) or np.ptp(b)
                else None
            )
            tests.append(
                dict(
                    variant=v,
                    metric=metric,
                    n_control=len(a),
                    n_case=len(b),
                    difference_pp=delta,
                    welch=p,
                    exact=exact,
                    welch_q=None,
                    exact_q=None,
                )
            )
        for k in ("welch", "exact"):
            ordered = sorted([r for r in tests if r[k] is not None], key=lambda r: r[k])
            q = 1.0
            for i in reversed(range(len(ordered))):
                q = min(q, ordered[i][k] * len(ordered) / (i + 1))
                ordered[i][k + "_q"] = q
        output.extend(tests)
    return output


def run(args):
    from .pipeline import read_sheet
    from .comparative import cohort, conservation

    if not (args.samples or args.panel or args.cohort) or args.min_depth < 1:
        raise ValueError("Provide samples, panel or cohort and a positive depth")
    if args.cohort and not args.cohort_reference:
        raise ValueError("Supply --cohort-reference")
    if args.control and not args.samples:
        raise ValueError("--control requires --samples")
    ref = load(custom=args.reference)
    sites = targets(args.targets, ref)
    outputs = {}
    out = Path(args.out)
    if out.exists():
        raise ValueError("Output path already exists")
    if args.cohort:
        outputs["published"] = [
            r
            for path in args.cohort
            for r in cohort(path, sites, args.cohort_reference, ref)
        ]
    if args.panel:
        outputs["conservation"] = conservation(args.reference, args.panel, sites)
    if args.samples:
        samples = read_sheet(args.samples)
        if (
            not samples
            or len({s["id"] for s in samples}) != len(samples)
            or any(not s["r2"] for s in samples)
        ):
            raise ValueError("Need unique samples with both FASTQ mates")
        rows = [r for s in samples for r in scan(s, sites, ref, args.min_depth)]
        outputs["evidence"] = rows
        if args.control:
            outputs["tests"] = statistics(rows, args.control)
    out.mkdir(parents=True)
    for name, rows in outputs.items():
        table(out / (name + ".tsv"), rows)
