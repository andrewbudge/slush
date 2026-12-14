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
    for suffix in "" ".meta.json"; do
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

# Databases (.slshdb) must also build byte-identically.
for spec in "smalldb:tests/fixtures/refs.faa:" "ntdb:tests/fixtures/nt.faa:--profile nucleotide"; do
    name=${spec%%:*}; rest=${spec#*:}; input=${rest%%:*}; flags=${rest#*:}
    # shellcheck disable=SC2086
    "$SLUSH" createdb $flags "$input" "$tmp/$name.slshdb" >/dev/null 2>&1
    if ! cmp "$G/$name.slshdb" "$tmp/$name.slshdb"; then
        echo "index FAILED: $name (.slshdb)" >&2
        exit 1
    fi
    echo "index ok: $name"
done
