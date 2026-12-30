#!/bin/sh
# Golden search checks: TSV output must match the recorded golden files.
# Covers `compare` (.slsh sketch-only) and `search` (.slshdb positional).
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

# compare (sketch-only, .slsh v18)
run compare-pipe-small "$G/compare-pipe-small.tsv" \
    "$SLUSH" compare --header-format pipe tests/fixtures/queries.faa tests/fixtures/small.slsh
run compare-token-small "$G/compare-token-small.tsv" \
    "$SLUSH" compare tests/fixtures/queries.faa tests/fixtures/small.slsh
run compare-topk "$G/compare-topk.tsv" \
    "$SLUSH" compare --header-format pipe --topk 3 tests/fixtures/queries.faa tests/fixtures/small.slsh
run compare-nucleotide "$G/compare-nucleotide.tsv" \
    "$SLUSH" compare --header-format pipe tests/fixtures/nt-queries.faa tests/fixtures/nt.slsh

# Long-query windowing / multi-window aggregation (built in temp from text fixture)
longidx="$tmp/nt-long.slsh"
"$SLUSH" index --header-format pipe --profile nucleotide --bucket-bits 12 \
    tests/fixtures/nt-long.faa "$longidx" >/dev/null 2>&1
run compare-windowed "$G/compare-windowed.tsv" \
    "$SLUSH" compare --header-format pipe tests/fixtures/nt-long-queries.faa "$longidx"
run compare-windowed-topk "$G/compare-windowed-topk.tsv" \
    "$SLUSH" compare --header-format pipe --topk 2 tests/fixtures/nt-long-queries.faa "$longidx"

# search (positional .slshdb)
run search-basic "$G/search-basic.tsv" \
    "$SLUSH" search --header-format pipe tests/fixtures/queries.faa "$G/smalldb.slshdb"
run search-topk "$G/search-topk.tsv" \
    "$SLUSH" search --header-format pipe --topk 3 tests/fixtures/queries.faa "$G/smalldb.slshdb"
run align-fragments "$G/align-fragments.tsv" \
    "$SLUSH" search --header-format pipe --topk 3 tests/fixtures/align-queries.faa "$G/smalldb.slshdb"
run align-nucleotide "$G/align-nucleotide.tsv" \
    "$SLUSH" search --header-format pipe --topk 3 tests/fixtures/nt-align-queries.faa "$G/ntdb.slshdb"
