# slush

**This tool is under active development and subject to change. Features may be missing and errors may be present. Please report issues to help improve the tool.**

Fast alignment-free protein search over binned MinHash sketches and
bucket-indexed LSH postings, written in C.

## Usage

```
slush index   INPUT.fasta OUTPUT.slsh            [options]
slush info    INDEX.slsh
slush compare QUERIES.faa INDEX.slsh [OUT.tsv]   [options]
slush search  QUERIES.faa INDEX.slsh [OUT.tsv]   [options]
```

- `index` builds a sketch index from a reference FASTA.
- `info` prints index metadata and parameters.
- `compare` does a fast sketch-only search (no alignment).
- `search` adds alignment verification of the candidates.

Run `slush <command> --help` for command-specific options.

## Build

```
make
make check
```

## License

MIT. See `LICENSE`.
