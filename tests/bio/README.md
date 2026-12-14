# Biological evaluation (not byte A/B)

`make check-bio` runs slush on 636 nanopore reads (1–4 kb) from a MeSS
metagenome and scores the hits against the golden BAM truth.

Dataset: `dev/bio` by default (gitignored) or `SLUSH_BIO_DATA`. Expected layout:

- `index.slsh` (+ `.seqpt`) – reference CDS sketch index
- `refs.faa` – reference CDS sequences for alignment
- `reads.fq.gz` – nanopore reads
- `truth.bam` – golden BAM placements
- `panel/` – NCBI dataset dirs for CDS truth lookups (`SLUSH_BIO_PANEL` overrides)

Truth is joined by **sequence hash**, because MeSS anonymizes read names between
FASTQ and BAM. `score_real.py` reports recovery (hits), genome/locus precision
against the BAM placement, and mean pident for alignment mode. `compare.py`
checks the run against the recorded baselines in `baseline/` with ±5% hit
count, ±0.02 genome precision and ±0.5 pident tolerance.

Regenerate the baselines after an intentional behavior change by rerunning both
modes and replacing `baseline/sketch.json` / `baseline/align.json`.
