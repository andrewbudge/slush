#!/bin/sh
# Regenerate golden outputs from the current build.
# Run after an intentional behavior change; review the diff before committing.
set -eu
SLUSH=${SLUSH:-./slush}
G=tests/fixtures/golden
mkdir -p "$G"

# --- committed fixture indexes ---
"$SLUSH" index --header-format pipe --bucket-bits 12 tests/fixtures/refs.faa tests/fixtures/small.slsh 2>/dev/null
"$SLUSH" index --header-format pipe --profile nucleotide --bucket-bits 12 tests/fixtures/nt.faa tests/fixtures/nt.slsh 2>/dev/null

# --- golden indexes ---
"$SLUSH" index --bucket-bits 12 tests/fixtures/refs.faa "$G/token.slsh" 2>/dev/null
"$SLUSH" index --header-format pipe --bucket-bits 12 --bundle-sequences tests/fixtures/refs.faa "$G/bundle.slsh" 2>/dev/null

# --- info ---
"$SLUSH" info tests/fixtures/small.slsh > tests/fixtures/info-small.expected 2>/dev/null
"$SLUSH" info tests/fixtures/nt.slsh    > tests/fixtures/info-nt.expected 2>/dev/null

# --- compare (sketch-only) ---
"$SLUSH" compare --header-format pipe tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/compare-pipe-small.tsv" 2>/dev/null
"$SLUSH" compare tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/compare-token-small.tsv" 2>/dev/null
"$SLUSH" compare --header-format pipe --topk 3 tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/compare-topk.tsv" 2>/dev/null
"$SLUSH" compare --header-format pipe tests/fixtures/nt-queries.faa tests/fixtures/nt.slsh > "$G/compare-nucleotide.tsv" 2>/dev/null

# --- search (sketch + alignment) ---
"$SLUSH" search --header-format pipe --refs tests/fixtures/refs.faa tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/search-basic.tsv" 2>/dev/null
"$SLUSH" search --header-format pipe --topk 3 --refs tests/fixtures/refs.faa tests/fixtures/queries.faa tests/fixtures/small.slsh > "$G/search-topk.tsv" 2>/dev/null
"$SLUSH" search --header-format pipe --topk 3 --refs tests/fixtures/refs.faa tests/fixtures/align-queries.faa tests/fixtures/small.slsh > "$G/align-fragments.tsv" 2>/dev/null
"$SLUSH" search --header-format pipe --topk 3 --refs tests/fixtures/nt.faa tests/fixtures/nt-align-queries.faa tests/fixtures/nt.slsh > "$G/align-nucleotide.tsv" 2>/dev/null

# --- bundle search (references come from the .seqs bundle) ---
"$SLUSH" search --header-format pipe --topk 3 tests/fixtures/align-queries.faa "$G/bundle.slsh" > "$G/bundle-align.tsv" 2>/dev/null

echo "golden files regenerated"
