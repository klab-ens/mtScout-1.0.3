"""Run a set of samples and write tables, VCFs, consensus sequences and the report."""
import csv
import json
import multiprocessing as mp
import os
import re
import sys
import time
import traceback

import numpy as np

from . import __version__, cohort, events, lineage
from .annotate import Databases
from .reference import load
from .sample import DEFAULTS, analyse_contig, analyse_reads, is_bam, is_fasta, is_fastq, read_fasta

PAIR = re.compile(r"(?:_R?([12])(?:_001)?|\.([12]))(?=\.(?:fastq|fq)(?:\.gz)?$)", re.I)


def discover(paths):
    """Find samples in files or folders. Pairs R1/R2 files; joins lanes only when names match exactly."""
    files = []
    for p in paths:
        if os.path.isdir(p):
            for d, sub, fs in os.walk(p):
                sub[:] = [s for s in sorted(sub) if not s.startswith(".") and not s.startswith("mtscout_results")]
                files += [os.path.join(d, f) for f in sorted(fs) if not f.startswith(".")]
        else:
            files.append(p)
    out, pairs = [], {}
    for f in files:
        b = os.path.basename(f)
        if is_fastq(f):
            m = PAIR.search(b)
            if m:
                pairs.setdefault((os.path.dirname(f), PAIR.sub("", b)), {})[m[1] or m[2]] = f
            else:
                out.append(dict(id=re.sub(r"\.(fastq|fq)(\.gz)?$", "", b, flags=re.I), r1=f, r2="", group=""))
        elif is_bam(f):
            out.append(dict(id=re.sub(r"\.(bam|cram|sam)$", "", b, flags=re.I), r1=f, r2="", group=""))
        elif is_fasta(f):
            out.append(dict(id=re.sub(r"\.\w+(\.gz)?$", "", b), r1=f, r2="", group=""))
    for (_, k), v in pairs.items():
        a = v.get("1") or v.get("2")
        out.append(dict(id=re.sub(r"\.(fastq|fq)(\.gz)?$", "", k, flags=re.I), r1=a, r2=v.get("2", "") if "1" in v else "", group=""))
    return sorted(out, key=lambda s: s["id"])


def read_sheet(path):
    base = os.path.dirname(os.path.abspath(path))
    with open(path, encoding="utf-8-sig") as fh:
        text = fh.read()
    rows = list(csv.DictReader(text.splitlines(), delimiter="\t" if "\t" in text.split("\n")[0] else ","))
    out = []
    for i, r in enumerate(rows):
        r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if isinstance(v, (str, type(None)))}
        f = r.get("r1") or r.get("file") or r.get("path")
        if not r.get("sample") or not f:
            raise ValueError(f"{os.path.basename(path)} line {i + 2}: needs a 'sample' name and an 'r1' (or 'file') entry")
        ab = lambda p: p if not p or os.path.isabs(p) else os.path.join(base, os.path.expanduser(p))
        out.append(dict(id=r["sample"], r1=ab(os.path.expanduser(f)), r2=ab(os.path.expanduser(r.get("r2", ""))), group=r.get("group", "")))
    return out


def expand(samples):
    """A multi-sequence FASTA becomes one sample per sequence."""
    out = []
    for s in samples:
        if not os.path.exists(s["r1"]):
            raise FileNotFoundError(f"{s['id']}: file not found: {s['r1']}")
        if s.get("r2") and not os.path.exists(s["r2"]):
            raise FileNotFoundError(f"{s['id']}: file not found: {s['r2']}")
        if is_fasta(s["r1"]):
            recs = list(read_fasta(s["r1"]))
            if not recs:
                raise ValueError(f"{s['id']}: no sequences in {os.path.basename(s['r1'])}")
            for n, q in recs:
                out.append(dict(s, id=s["id"] if len(recs) == 1 else re.sub(r"[^\w.-]+", "_", n.split()[0]), seq=q, title=n))
        else:
            out.append(dict(s))
    seen, output_names = set(), {}
    for s in out:
        k = s["id"]
        if not isinstance(k, str) or not k.strip():
            raise ValueError("Every sample needs a non-empty sample ID")
        if k in seen:
            raise ValueError(f"Duplicate sample ID {k!r}; assign unique IDs in the sample sheet")
        safe = re.sub(r"[^\w.-]+", "_", k)
        if safe in output_names:
            raise ValueError(f"Sample IDs {output_names[safe]!r} and {k!r} produce the same output filename {safe!r}; assign distinct IDs")
        seen.add(k)
        output_names[safe] = k
    return out


_W = {}


def _init(species, custom, opt, extra, genome):
    ref = load(species, custom)
    _W.update(ref=ref, db=Databases(ref), hap=lineage.Haplogroups(ref), opt=opt, extra=extra, genome=genome, asm=None)


def _one(s):
    t = time.time()
    try:
        if "seq" in s:
            if _W["asm"] is None:
                _W["asm"] = events.Aligner(_W["ref"], "asm", _W["extra"])
            r = analyse_contig(s, s["id"], s["seq"], _W["ref"], _W["db"], _W["opt"], al=_W["asm"])
        else:
            r = analyse_reads(s, _W["ref"], _W["db"], _W["opt"], extra=_W["extra"], genome=_W["genome"])
        if not r["qc"]["mapped"]:
            raise ValueError("no reads aligned to the mitochondrial genome; check the species setting")
        r["lineage"] = None
        if _W["hap"].ok:
            r["lineage"] = _W["hap"].classify(r["variants"], r["covered"])
        elif _W["db"].strains:
            r["lineage"] = lineage.match_strain(r["variants"], _W["db"].strains, r["covered"])
        r["seconds"] = round(time.time() - t, 1)
        return r
    except Exception as e:
        return dict(id=s["id"], error=f"{type(e).__name__}: {e}", trace=traceback.format_exc())


def run(samples, out, species="mouse", custom=None, control=None, threads=None, extra=None, genome=None, log=print, **opts):
    from .report import write_report
    opt = {**DEFAULTS, **{k: v for k, v in opts.items() if v is not None}}
    samples = expand(samples)
    if not samples:
        raise ValueError("No sequence files found (FASTQ, BAM, CRAM or FASTA).")
    if control and control not in {s.get("group") for s in samples}:
        raise ValueError(f"Control group '{control}' is not one of the groups: {sorted({s.get('group', '') for s in samples})}")
    os.makedirs(out, exist_ok=True)
    n = min(threads or max(1, (os.cpu_count() or 2) - 1), len(samples))
    args = (species, custom, opt, extra, genome)
    results, errors = [], []
    log(f"mtScout {__version__}: {len(samples)} sample(s), {n} at a time")

    def take(r):
        if "error" in r:
            errors.append(r)
            log(f"[{len(results) + len(errors)}/{len(samples)}] {r['id']}: FAILED - {r['error']}")
        else:
            results.append(r)
            lin = r["lineage"]["call"] if r["lineage"] else ""
            log(f"[{len(results) + len(errors)}/{len(samples)}] {r['id']}: {sum(v['pass'] for v in r['variants'])} small variants, "
                f"{sum(s['pass'] for s in r['svs'])} rearrangements, depth {r['qc']['mean_depth']:.0f}x {lin} ({r['seconds']} s)")

    if n == 1:
        _init(*args)
        for s in samples:
            take(_one(s))
    else:
        with mp.get_context("spawn").Pool(n, _init, args) as pool:
            for r in pool.imap_unordered(_one, samples):
                take(r)
    if not results:
        raise RuntimeError("Every sample failed. First error: " + errors[0]["error"])
    order = {s["id"]: i for i, s in enumerate(samples)}
    results.sort(key=lambda r: order[r["id"]])
    ref = load(species, custom)
    bg = cohort.fixed(results, control) if control else set()
    rows = cohort.matrix(results)
    bur = cohort.burden(results, bg)
    summary = dict(version=__version__, reference=ref.accession, length=ref.L, species=ref.species, control=control or "",
                   created=time.strftime("%Y-%m-%d %H:%M"), options={k: v for k, v in opt.items()},
                   features=[f.json() for f in ref.features], results=results, matrix=rows,
                   tests=cohort.group_tests(results, rows, control), burden=bur, burden_tests=cohort.burden_tests(bur, control),
                   popgen=cohort.popgen(results, ref.L) if len(results) > 1 else None,
                   background=[f"{k[0]}{k[1]}>{k[2]}" for k in sorted(bg)], errors=[dict(id=e["id"], error=e["error"]) for e in errors])
    write_tables(summary, ref, out)
    if errors:
        with open(os.path.join(out, "errors.log"), "w") as fh:
            fh.write("\n".join(f"{e['id']}\n{e['trace']}" for e in errors))
    path = write_report(summary, os.path.join(out, "report.html"))
    log(f"Report: {path}")
    return path, summary


def tsv(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) else ",".join(map(str, x)) if isinstance(x, (list, tuple)) else "" if x is None else x
                        for x in (r.get(c) for c in cols)])


def write_tables(s, ref, out):
    j = lambda *a: os.path.join(out, *a)
    os.makedirs(j("vcf"), exist_ok=True)
    os.makedirs(j("consensus"), exist_ok=True)
    R = s["results"]
    tag = lambda r, v: dict(v, sample=r["id"], group=r["group"], extra_mismatches=v.get("extra_mm"))
    tsv(j("variants.tsv"), [tag(r, v) for r in R for v in r["variants"]],
        ["sample", "group", "name", "pos", "ref", "alt", "type", "gene", "consequence", "protein", "af", "state", "depth", "alt_n", "fwd", "rev",
         "q", "filter", "pop_af", "pop_max", "clinvar", "known", "numt", "extra_mismatches"])
    tsv(j("rearrangements.tsv"), [tag(r, v) for r in R for v in r["svs"]],
        ["sample", "group", "name", "type", "start", "end", "at", "size", "af", "reads", "hom", "insert", "genes", "genes_part", "origins", "known", "detail",
         "filter", "note"])
    q = []
    for r in R:
        l = r["lineage"] or {}
        q.append(dict(r["qc"], sample=r["id"], group=r["group"], source=r["source"], platform=r["platform"], lineage=l.get("call", ""),
                      lineage_quality=l.get("quality"), lineage_differences=l.get("diff"), also_matches=l.get("ties", []),
                      mixture_sites=(r["mixture"] or {}).get("sites", 0), mixture_level=(r["mixture"] or {}).get("level")))
    tsv(j("samples.tsv"), q, ["sample", "group", "source", "platform", "reads", "mapped", "mean_depth", "median_depth", "breadth", "min_depth", "lineage",
                              "lineage_quality", "lineage_differences", "also_matches", "mixture_sites", "mixture_level", "mate_nuclear", "ambiguous"])
    ids = [r["id"] for r in R]
    tsv(j("variant_matrix.tsv"), [dict(m, **{f"s:{i}": v for i, v in zip(ids, m["levels"])}) for m in s["matrix"]],
        ["name", "pos", "ref", "alt", "gene", "consequence", "protein"] + [f"s:{i}" for i in ids])
    tsv(j("burden.tsv"), [dict(b, **b["spectrum"]) for b in s["burden"]],
        ["sample", "group", "snvs", "indels", "heteroplasmic", "homoplasmic", "unique_per_10kb", "load_per_molecule", "protein_altering", "deletions",
         "rearrangements", "deletion_load", "median_depth"] + cohort.SPECTRUM)
    if s["tests"]:
        tsv(j("group_tests.tsv"), s["tests"], ["comparison", "variant", "gene", "consequence", "carriers_a", "carriers_b", "mean_a", "mean_b", "p_carriers",
                                              "q_carriers", "p_level", "q_level"])
    if s["burden_tests"]:
        tsv(j("burden_tests.tsv"), s["burden_tests"], ["comparison", "measure", "n_a", "n_b", "median_a", "median_b", "p", "q"])
    if s["popgen"]:
        tsv(j("diversity.tsv"), s["popgen"]["within"], ["group", "n", "haplotypes", "segregating_sites", "haplotype_diversity", "nucleotide_diversity",
                                                        "mean_differences", "tajima_d"])
        tsv(j("distances.tsv"), [dict(zip(["sample"] + ids, [i] + d)) for i, d in zip(ids, s["popgen"]["distance"])], ["sample"] + ids)
        nwk = cohort.tree(s["popgen"]["distance"], ids) if len(ids) <= 500 else ""
        if nwk:
            open(j("tree.nwk"), "w").write(nwk + "\n")
    for r in R:
        safe = re.sub(r"[^\w.-]+", "_", r["id"])
        with open(j("consensus", safe + ".fasta"), "w") as fh:
            c = r["consensus"]
            fh.write(f">{r['id']} consensus against {ref.accession}\n" + "\n".join(c[i:i + 70] for i in range(0, len(c), 70)) + "\n")
        write_vcf(j("vcf", safe + ".vcf"), r, ref)
    with open(j("run.json"), "w") as fh:
        json.dump({k: s[k] for k in ("version", "reference", "species", "control", "created", "options", "background", "errors")} |
                  dict(python=sys.version.split()[0]), fh, indent=1)


def write_vcf(path, r, ref):
    L = ref.L
    filt = sorted({f for v in r["variants"] + r["svs"] for f in v["filter"].split(";")} - {"PASS"})
    with open(path, "w") as fh:
        p = lambda *a: print(*a, sep="\t", file=fh)
        p("##fileformat=VCFv4.3")
        p(f"##source=mtScout {__version__}")
        p(f"##contig=<ID={ref.accession},length={L}>")
        for f in filt:
            p(f'##FILTER=<ID={f},Description="{f}">')
        for a, n, t, d in (("GENE", ".", "String", "Gene"), ("CSQ", "1", "String", "Consequence"), ("SVTYPE", "1", "String", "Type of rearrangement"),
                           ("END", "1", "Integer", "End position; smaller than POS when the event crosses the origin"), ("SVLEN", "1", "Integer", "Size"),
                           ("EVENT", "1", "String", "mtScout description"), ("HOMLEN", "1", "Integer", "Microhomology")):
            p(f'##INFO=<ID={a},Number={n},Type={t},Description="{d}">')
        p('##FORMAT=<ID=GT,Number=1,Type=String,Description="1 near-homoplasmic, 0/1 heteroplasmic">')
        p('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">')
        p('##FORMAT=<ID=AF,Number=A,Type=Float,Description="Heteroplasmy level">')
        p("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", re.sub(r"\s+", "_", r["id"]))
        rows = []
        for v in r["variants"]:
            rows.append((v["pos"], ".", v["ref"], v["alt"], ".", v["filter"], f"GENE={v['gene'].replace('/', ',')};CSQ={v['consequence']}", "GT:DP:AF",
                         f"{'1' if v['state'] == 'homoplasmic' else '0/1'}:{v['depth']}:{v['af']:.4f}"))
        alt = dict(deletion="<DEL>", tandem_duplication="<DUP:TANDEM>", inversion="<INV>", translocation="<DUP:TRANSLOCATED>",
                   insertional_duplication="<DUP:INTERSPERSED>", foreign_insertion="<INS>", foreign_junction="<BND>", inverted_junction="<BND>")
        for v in r["svs"]:
            pos = (v["start"] - 2) % L + 1
            rows.append((pos, ".", ref.seq[pos - 1], alt[v["type"]], ".", v["filter"],
                         f"SVTYPE={alt[v['type']].strip('<>').split(':')[0]};END={v['end']};SVLEN={-v['size'] if v['type'] == 'deletion' else v['size']};"
                         f"HOMLEN={v['hom']};EVENT={re.sub(r'[ ;=,]+', '_', v['name'])}", "GT:DP:AF", f"0/1:{v['reads']}:{v['af']:.4f}"))
        for x in sorted(rows, key=lambda x: x[0]):
            p(ref.accession, *x)
