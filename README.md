# slush

**This tool is under active development and subject to change. Features may be missing and errors may be present. Please report issues to help improve the tool.**

Fast protein and nucleotide sequence search over binned MinHash sketches
and bucket-indexed LSH postings, with sketch-only compare and
alignment-based search, written in C.

## Usage

```
slush index    INPUT.fasta OUTPUT.slsh            [options]
slush createdb INPUT.fasta OUTPUT.slshdb          [options]
slush info     INDEX.slsh
slush compare  QUERIES.faa INDEX.slsh [OUT.tsv]   [options]
slush search   QUERIES.faa DB.slshdb  [OUT.tsv]   [options]
```

- `index` builds a sketch index (`.slsh`) from a reference FASTA.
- `createdb` builds a positional-seed database (`.slshdb`) from a reference FASTA.
- `info` prints index metadata and parameters.
- `compare` does a fast sketch-only search against a `.slsh` index (no alignment). Queries longer than 2 kb are matched as overlapping 2 kb windows and hits are aggregated per reference.
- `search` does alignment search against a `.slshdb` database; `.slsh` indexes are compare-only.

`index` and `createdb` auto-detect protein vs nucleotide input; override with `--profile protein|nucleotide`. `--kmer`, `--bins`/`--window`, and `--canonical` override profile defaults.

Index and database formats are not stable yet: rebuild indexes/databases when upgrading (currently `.slsh` v18, `.slshdb` v5). See `CHANGELOG.md`.

Run `slush <command> --help` for command-specific options.

## Build

Requires a C11 compiler, pthread, zlib, and zstd (e.g. `build-essential
zlib1g-dev libzstd-dev` on Debian/Ubuntu).

```
make
make check
```

## License

MIT. See `LICENSE`.
