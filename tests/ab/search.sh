#!/bin/sh
# Golden search checks: TSV output must match the recorded golden files.
# Covers `compare` (sketch-only), `search` (sketch + alignment) and
# `search` against a bundled `.seqs` index.
set -eu
SLUSH=${SLUSH:-./slush}
G=tests/fixtures/golden
tmp=$(mktemp -d /tmp/opencode/slush-search.XXXXXX)
trap 'rm -rf "$tmp"' EXIT

# run NAME GOLDEN_TSV command...
run() {
    name=$1 golden=$2; shift 2
    "$@" > "$tmp/out.tsv" 2>/dev/null
    if ! diff -u "$golden" "$tmp/out.tsv"; then
        echo "search FAILED: $name" >&2
        exit 1
    fi
    echo "search ok: $name"
}

# compare (sketch-only)
run compare-pipe-small "$G/compare-pipe-small.tsv" \
    "$SLUSH" compare --header-format pipe tests/fixtures/queries.faa tests/fixtures/small.slsh
run compare-token-small "$G/compare-token-small.tsv" \
    "$SLUSH" compare tests/fixtures/queries.faa tests/fixtures/small.slsh
run compare-topk "$G/compare-topk.tsv" \
    "$SLUSH" compare --header-format pipe --topk 3 tests/fixtures/queries.faa tests/fixtures/small.slsh
run compare-nucleotide "$G/compare-nucleotide.tsv" \
    "$SLUSH" compare --header-format pipe tests/fixtures/nt-queries.faa tests/fixtures/nt.slsh

# search (sketch + alignment)
run search-basic "$G/search-basic.tsv" \
    "$SLUSH" search --header-format pipe --refs tests/fixtures/refs.faa tests/fixtures/queries.faa tests/fixtures/small.slsh
run search-topk "$G/search-topk.tsv" \
    "$SLUSH" search --header-format pipe --topk 3 --refs tests/fixtures/refs.faa tests/fixtures/queries.faa tests/fixtures/small.slsh
run align-fragments "$G/align-fragments.tsv" \
    "$SLUSH" search --header-format pipe --topk 3 --refs tests/fixtures/refs.faa tests/fixtures/align-queries.faa tests/fixtures/small.slsh
run align-nucleotide "$G/align-nucleotide.tsv" \
    "$SLUSH" search --header-format pipe --topk 3 --refs tests/fixtures/nt.faa tests/fixtures/nt-align-queries.faa tests/fixtures/nt.slsh

# search with references from the bundled .seqs index (no --refs)
run bundle-align "$G/bundle-align.tsv" \
    "$SLUSH" search --header-format pipe --topk 3 tests/fixtures/align-queries.faa "$G/bundle.slsh"
