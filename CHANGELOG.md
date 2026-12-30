# Changelog

All notable changes to slush are documented here. Format versions are
`.slsh` (`PLSH_VERSION`) and `.slshdb` (`DB_VERSION`).

## [Unreleased]

### Breaking changes

- `.slsh` format bumped from v17 to v18: band and exact postings are now
  bit-packed (key suffix below the bucket prefix + ref id, sized to the
  ref count) instead of fixed 8/12-byte entries — typically 4/8 bytes,
  shrinking indexes by roughly a quarter at poster-catalog scale.
- `.slshdb` format bumped from v4 to v5: seed entries form one
  continuous LSB-first bitstream with no per-entry byte padding
  (entry `i` starts at bit `i * entry_bits`).

The format bumps are accuracy-neutral: rebuild indexes/databases with
`index`/`createdb`.

- Removed the dead `--frag-occ-gate` option (parsed and validated but
  never used by any search path). `search` also no longer accepts
  `--sketch-score`/`--min-len`, which were no-ops there (`compare`
  retains both); passing them to `search` is now an error.
- Removed `--alphabet`/`-a` from `index` and `createdb`; `--profile
  protein|nucleotide` is now the single sequence-type selector. Unknown
  profile names are rejected. `--kmer`, `--bins`/`--window`, and
  `--canonical` remain explicit overrides.

### Added

- `compare` auto-windows queries longer than 2 kb into overlapping 2 kb
  windows (1 kb stride, with a final flush to the query end) and
  aggregates window hits per reference using best bin distance and
  qualifying-window support before applying `--topk`. This recovers
  embedded near-exact matches in long contigs while remaining
  sketch-only (no alignment); queries up to 2 kb keep the existing
  whole-query path and output.
- Short flag forms are documented in `--help` output for every option
  (e.g. `-t` for `--threads`); `-V` aliases `--version`.
- `index` and `createdb` auto-detect protein vs nucleotide input when
  `--profile` is omitted; explicit profiles and parameter overrides still
  win.

### Changed

- Default nucleotide `.slsh` sketch is now `k=8, bins=1024` (previously
  `bins=256`), improving near-exact recall; use `--bins 256` for the
  previous smaller/faster footprint. Protein `.slsh` defaults are
  unchanged.
- Default protein `.slshdb` seeds are now `k=6, w=16` (previously
  `k=5, w=8`), cutting candidate volume/search time and slightly
  improving precision with unchanged near-exact/Tier-1 recall; use
  `--kmer 5 --window 8` for the previous sensitivity.

### Fixed

- `-t` on `index`/`createdb` segfaulted (missing required-argument
  marker in the short-option string, leaving the value NULL).
- Log/status `[INFO]` timestamps now show the wall-clock time at
  emission instead of the program start time on every line.

## [0.2.0] - 2026-12-19

### Breaking changes

- `.slsh` format bumped from v15 (0.1.0) to v17: sketch switched to 8-bit
  bins with 4-bin bands (v17), and v16 made `.slsh` compare-only. Indexes
  built by 0.1.0 are incompatible and must be rebuilt with `index`.
- `search` no longer accepts a `.slsh` index. Sketch-only queries against
  `.slsh` use `compare`; alignment search now runs against a `.slshdb`
  database built with the new `createdb` command.
- Removed the legacy `.slsh` bundle sidecars (`.seqpt`, `.seqs`).
- `--bucket-bits` on `index` now defaults adaptively by reference count
  (clamped 12..24) instead of a fixed profile default.

### Added

- New `createdb` command building positional-seed databases (`.slshdb`
  v4, with compressed reference sequences) for alignment `search`.
- DB search: seed chaining with banded ksw2 gg2 alignment and anchor
  extension candidate confirmation, alphabet-specific default identity
  gates (`--min-pident` unset defaults to 90 nucleotide / 70 protein),
  bounded repetitive-seed chaining, and linear-time minimizer selection.
- `--threads N` option on all commands (default `min(cpus, 8)`, honoring
  `SLUSH_THREADS`); `index` and `createdb` builds are threaded and remain
  byte-identical across thread counts.
- Progress status lines during `index` and `createdb`.
- Alignment equivalence fuzzing in the sketch test suite.

### Fixed

- Heap overflow in the `anchor_diagonal` vote table.
- Reverse-complement groups in DB search being blocked by failed forward
  chains.

### Changed

- Dropped unused vendored dependencies; the Makefile now uses generated
  depfiles. Build now requires zlib and zstd development libraries.
- Reduced per-query allocations in the search paths and refined
  containment ranking for DB search.

## [0.1.0] - 2026-12-14

First release: alignment-free protein search over binned MinHash sketches
and bucket-indexed LSH postings, written in C (`index`, `info`, `compare`,
and sketch-plus-alignment `search` over `.slsh` v15 bundles).
