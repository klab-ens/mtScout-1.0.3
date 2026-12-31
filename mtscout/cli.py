"""Command line entry point."""
import argparse
import os
import sys

from . import __version__


def main(argv=None):
    ap = argparse.ArgumentParser(prog="mtscout", description="Find SNPs, indels, frameshifts, deletions, duplications, inversions and "
                                 "translocations in mouse and human mitochondrial DNA.")
    ap.add_argument("--version", action="version", version=__version__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="analyse sequence files", formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    r.add_argument("input", nargs="+", help="a sample sheet (.csv/.tsv), a folder, or FASTQ/BAM/CRAM/FASTA files")
    r.add_argument("-o", "--out", default="mtscout_results", help="results folder")
    r.add_argument("-s", "--species", choices=["mouse", "human"], required=True)
    r.add_argument("--reference", help="your own reference as GenBank (annotated) or FASTA, in place of the built-in one")
    r.add_argument("--control", help="name of the control group; variants fixed in it are treated as background")
    r.add_argument("--assay", choices=["wgs", "enriched"], default="wgs",
                   help="wgs: nuclear pseudogenes (NUMTs) can contaminate. enriched: long-range PCR or purified mtDNA")
    r.add_argument("--platform", choices=["auto", "short", "ont", "hifi"], default="auto")
    r.add_argument("--min-het", type=float, default=0.02, help="lowest heteroplasmy level to report for SNVs and small indels")
    r.add_argument("--min-depth", type=int, default=20)
    r.add_argument("--min-baseq", type=int, default=20)
    r.add_argument("--min-alt", type=int, default=4, help="fewest molecules supporting a small variant")
    r.add_argument("--min-sv", type=int, default=3, help="fewest molecules supporting a rearrangement")
    r.add_argument("--max-reads", type=int, default=2_000_000, help="stop after this many reads per sample")
    r.add_argument("--extra", help="FASTA of a transgene or other sequence to look for at foreign junctions")
    r.add_argument("--genome", help="genome FASTA needed to decode some CRAM files")
    r.add_argument("-t", "--threads", type=int, help="samples analysed at the same time")
    a = sub.add_parser("app", help="open the point-and-click version in your browser")
    a.add_argument("--port", type=int, default=0)
    a.add_argument("--no-browser", action="store_true")
    d = sub.add_parser("demo", help="simulate a small mouse study with known mutations and analyse it")
    d.add_argument("-o", "--out", default="mtscout_demo")
    from . import review
    review.configure(sub)
    x = ap.parse_args(argv)
    try:
        if x.cmd == "review":
            return review.run(x)
        if x.cmd == "app":
            from .app import serve
            return serve(x.port, not x.no_browser)
        if x.cmd == "demo":
            from .demo import demo
            return demo(x.out)
        from .pipeline import discover, read_sheet, run
        samples, loose = [], []
        for p in x.input:
            if not os.path.exists(p):
                sys.exit(f"Not found: {p}")
            if p.lower().endswith((".csv", ".tsv", ".txt")):
                samples += read_sheet(p)
            else:
                loose.append(p)
        samples += discover(loose)
        run(samples, x.out, x.species, x.reference, x.control, x.threads, x.extra, x.genome, assay=x.assay, platform=x.platform, min_het=x.min_het,
            min_depth=x.min_depth, min_baseq=x.min_baseq, min_alt=x.min_alt, min_sv=x.min_sv, max_reads=x.max_reads)
    except (ValueError, FileNotFoundError, RuntimeError) as e:
        sys.exit(f"mtScout stopped: {e}")


if __name__ == "__main__":
    main()
