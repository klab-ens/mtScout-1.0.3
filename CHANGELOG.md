# mtScout 1.0.3

Added directed SNV and repeat-deletion review, paired-read QC, group tests, evolutionary conservation and reference-checked published-cohort matching. Added external resource directory support.

# mtScout 1.0.2


- Enforce the existing 50-bp structural-variant cutoff for every resolved event type, including inversions. Sub-threshold candidates remain visible with `BelowMinSVSize` and do not count as passing rearrangements.
- Restrict `NearBreakpoint` filtering to passing, size-qualified structural events. Rejected short calls, unknown-size foreign insertions and junction-only observations cannot suppress nearby SNPs or small indels.
- Apply the same eligibility rule when deduplicating foreign-junction observations near structural breakpoints, so a rejected short event cannot hide other evidence.
- Keep the prior sequence evidence, AF thresholds, error model, NUMT filters, homopolymer filters and read-pair handling unchanged. Retain valid large-event breakpoint filtering, including across the circular reference origin.
- Add regression coverage for the 49/50-bp boundary, retained rejected candidates, nearby SNP recovery, unknown-size events and circular coordinates.

## mtScout 1.0.1


- Cohort allele-frequency matrices now use a missing value for sample calls that failed filtering. Such calls are excluded from carrier counts and group-test denominators. They remain visible with their filters in the variant outputs.
- The configured minimum depth now controls the shared callability mask, callable-site count, and QC coverage fraction. Assemblies remain callable at one observation. Undercovered sites are missing in cohort matrices, even if a candidate is present.
- Paired FASTQ streams now reject unequal record counts instead of dropping unmatched trailing reads.
- FASTQ parsing retains read IDs and checks mate identity and optional `/1`, `/2`, and CASAVA mate annotations. Invalid four-line records and sequence/quality lengths raise clear errors. The existing `fastq()` sequence/quality iterator API remains available.
- Custom FASTA references now receive the same reference initialization as GenBank references, with unavailable replication origins explicitly set to `None`.
- Duplicate sample IDs and IDs that become the same output filename are rejected before output creation. Sample IDs are no longer silently renamed.

The 1.0.0 folder and its review records are preserved separately. New regression tests cover these defects and valid input formats. The read cap, assay selection, duplicate handling, and statistical methods are unchanged; they still require an appropriate configuration before analysis of the mouse libraries.
