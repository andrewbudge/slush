#!/bin/sh
# Regenerate golden outputs from the current build.
# Run after an intentional behavior change; review the diff before committing.
set -eu
SLUSH=${SLUSH:-./slush}
G=tests/fixtures/golden
mkdir -p "$G"
tmp=$(mktemp -d /tmp/opencode/slush-golden.XXXXXX)
trap 'rm -rf "$tmp"' EXIT

# --- committed fixture indexes (v18 compare-only .slsh) ---
"$SLUSH" index --header-format pipe --bucket-bits 12 tests/fixtures/refs.faa tests/fixtures/small.slsh 2>/dev/null
"$SLUSH" index --header-format pipe --profile nucleotide --bucket-bits 12 tests/fixtures/nt.faa tests/fixtures/nt.slsh 2>/dev/null

# --- golden indexes + databases ---
"$SLUSH" index --bucket-bits 12 tests/fixtures/refs.faa "$G/token.slsh" 2>/dev/null
"$SLUSH" createdb tests/fixtures/refs.faa "$G/smalldb.slshdb" 2>/dev/null
"$SLUSH" createdb --profile nucleotide tests/fixtures/nt.faa "$G/ntdb.slshdb" 2>/dev/null

# --- info ---
"$SLUSH" info tests/fixtures/small.slsh > tests/fixtures/info-small.expected 2>/dev/null
"$SLUSH" info tests/fixtures/nt.slsh    > tests/fixtures/info-nt.expected 2>/dev/null

# --- compare (sketch-only, .slsh) ---
"$SLUSH" compare --header-format pipe tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/compare-pipe-small.tsv" 2>/dev/null
"$SLUSH" compare tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/compare-token-small.tsv" 2>/dev/null
"$SLUSH" compare --header-format pipe --topk 3 tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/compare-topk.tsv" 2>/dev/null
"$SLUSH" compare --header-format pipe tests/fixtures/nt-queries.faa tests/fixtures/nt.slsh > "$G/compare-nucleotide.tsv" 2>/dev/null
"$SLUSH" index --header-format pipe --profile nucleotide --bucket-bits 12 tests/fixtures/nt-long.faa "$tmp/nt-long.slsh" 2>/dev/null
"$SLUSH" compare --header-format pipe tests/fixtures/nt-long-queries.faa "$tmp/nt-long.slsh" > "$G/compare-windowed.tsv" 2>/dev/null
"$SLUSH" compare --header-format pipe --topk 2 tests/fixtures/nt-long-queries.faa "$tmp/nt-long.slsh" > "$G/compare-windowed-topk.tsv" 2>/dev/null

# --- search (positional .slshdb) ---
"$SLUSH" search --header-format pipe tests/fixtures/queries.faa "$G/smalldb.slshdb" > "$G/search-basic.tsv" 2>/dev/null
"$SLUSH" search --header-format pipe --topk 3 tests/fixtures/queries.faa "$G/smalldb.slshdb" > "$G/search-topk.tsv" 2>/dev/null
"$SLUSH" search --header-format pipe --topk 3 tests/fixtures/align-queries.faa "$G/smalldb.slshdb" > "$G/align-fragments.tsv" 2>/dev/null
"$SLUSH" search --header-format pipe --topk 3 tests/fixtures/nt-align-queries.faa "$G/ntdb.slshdb" > "$G/align-nucleotide.tsv" 2>/dev/null

echo "golden files regenerated"
