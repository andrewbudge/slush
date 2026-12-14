#!/bin/sh
# Golden index checks: built indexes must be byte-identical to the committed
# fixtures, and `info` output must match the recorded expected files.
set -eu
SLUSH=${SLUSH:-./slush}
G=tests/fixtures/golden
tmp=$(mktemp -d /tmp/opencode/slush-index.XXXXXX)
trap 'rm -rf "$tmp"' EXIT

# build_golden NAME GOLDEN_INDEX INPUT [flags...]
# The golden's basename is reused for the build so meta.json matches.
build_golden() {
    name=$1 golden=$2 input=$3; shift 3
    base=$(basename "$golden")
    "$SLUSH" index "$@" "$input" "$tmp/$base" >/dev/null 2>&1
    for suffix in "" ".seqpt" ".meta.json"; do
        if [ -e "$golden$suffix" ] || [ -e "$tmp/$base$suffix" ]; then
            if ! cmp "$golden$suffix" "$tmp/$base$suffix"; then
                echo "index FAILED: $name ($base$suffix)" >&2
                exit 1
            fi
        fi
    done
    echo "index ok: $name"
}

build_golden protein-b12     tests/fixtures/small.slsh tests/fixtures/refs.faa --header-format pipe --bucket-bits 12
build_golden token           "$G/token.slsh"          tests/fixtures/refs.faa --bucket-bits 12
build_golden nucleotide      tests/fixtures/nt.slsh   tests/fixtures/nt.faa   --header-format pipe --profile nucleotide --bucket-bits 12

# Bundled sequences: index, seqpt, seqs and meta must all match.
base=bundle.slsh
"$SLUSH" index --header-format pipe --bucket-bits 12 --bundle-sequences tests/fixtures/refs.faa "$tmp/$base" >/dev/null 2>&1
for suffix in "" ".seqpt" ".seqs" ".meta.json"; do
    if ! cmp "$G/$base$suffix" "$tmp/$base$suffix"; then
        echo "index FAILED: bundle ($base$suffix)" >&2
        exit 1
    fi
done
echo "index ok: bundle"

# info output against the recorded expected files.
for f in tests/fixtures/small.slsh tests/fixtures/nt.slsh; do
    expected="tests/fixtures/info-$(basename "$f" .slsh).expected"
    "$SLUSH" info "$f" > "$tmp/info.txt" 2>/dev/null
    if ! diff -u "$expected" "$tmp/info.txt"; then
        echo "info FAILED: $f" >&2
        exit 1
    fi
    echo "info ok: $(basename "$f")"
done
