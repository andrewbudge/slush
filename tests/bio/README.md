# Biological evaluation (not byte A/B)

`make check-bio` runs slush on 636 nanopore reads (1–4 kb) from a MeSS
metagenome and scores the hits against the golden BAM truth.

Dataset: `dev/bio` by default (gitignored) or `SLUSH_BIO_DATA`. Expected layout:

- `refs.faa` – reference CDS sequences (the harness builds the v18
  `.slsh` compare index and the `.slshdb` search database from it)
- `reads.fq.gz` – nanopore reads
- `truth.bam` – golden BAM placements
- `panel/` – NCBI dataset dirs for CDS truth lookups (`SLUSH_BIO_PANEL` overrides)

Truth is joined by **sequence hash**, because MeSS anonymizes read names between
FASTQ and BAM. `score_real.py` reports recovery (hits), genome/locus precision
against the BAM placement, and mean pident for alignment mode. `compare.py`
checks the run against the recorded baselines in `baseline/` with ±5% hit
count, ±0.02 genome precision and ±0.5 pident tolerance.

Regenerate the baselines after an intentional behavior change with
`SLUSH_BIO_UPDATE=1 make check-bio`.

Note the split semantics: `sketch` mode is Tier-1 compare only
(sketch-only near-exact matching; long reads are windowed so embedded
CDS loci can hit, without base-level alignment), while `align` mode is
positional `.slshdb` search (CDS loci contained in reads hit at ~5%
nanopore error). Baselines reflect that.
