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
build_golden nucleotide-auto tests/fixtures/nt.slsh   tests/fixtures/nt.faa   --header-format pipe --bucket-bits 12

# Explicit profile overrides auto-detection.
"$SLUSH" index --header-format pipe --profile protein --bucket-bits 12 \
    tests/fixtures/nt.faa "$tmp/nt-as-protein.slsh" >/dev/null 2>&1
if ! "$SLUSH" info "$tmp/nt-as-protein.slsh" 2>/dev/null | grep -q 'alphabet:.*protein'; then
    echo "index FAILED: --profile protein did not override auto-detection" >&2
    exit 1
fi
if "$SLUSH" index --alphabet nucleotide tests/fixtures/nt.faa "$tmp/x.slsh" >/dev/null 2>&1; then
    echo "index FAILED: removed --alphabet flag was accepted" >&2
    exit 1
fi
if "$SLUSH" index --profile bogus tests/fixtures/nt.faa "$tmp/x.slsh" >/dev/null 2>&1 ||
   "$SLUSH" createdb --profile bogus tests/fixtures/nt.faa "$tmp/x.slshdb" >/dev/null 2>&1; then
    echo "index FAILED: invalid --profile was accepted" >&2
    exit 1
fi

# Explicit sketch parameters override profile defaults.
"$SLUSH" index --header-format pipe --profile nucleotide --bins 256 --kmer 7 \
    --bucket-bits 12 tests/fixtures/nt.faa "$tmp/nt-override.slsh" >/dev/null 2>&1
if ! "$SLUSH" info "$tmp/nt-override.slsh" 2>/dev/null | grep -q '^kmer:.*7$' ||
   ! "$SLUSH" info "$tmp/nt-override.slsh" 2>/dev/null | grep -q '^bins:.*256 '; then
    echo "index FAILED: explicit --kmer/--bins did not override profile defaults" >&2
    exit 1
fi

# Threaded/sharded builds must be byte-identical to the single-threaded
# goldens: shards are merged in input order into one index.
build_golden token-t1s1      "$G/token.slsh"          tests/fixtures/refs.faa --bucket-bits 12 --threads 1 --shards 1
build_golden token-t8s7      "$G/token.slsh"          tests/fixtures/refs.faa --bucket-bits 12 --threads 8 --shards 7
build_golden nucleotide-t8s5 tests/fixtures/nt.slsh   tests/fixtures/nt.faa   --header-format pipe --profile nucleotide --bucket-bits 12 --threads 8 --shards 5

# Databases (.slshdb) must also build byte-identically, including across
# thread counts (worker results are merged in input order).
check_db() {
    golden=$1 input=$2; shift 2
    # shellcheck disable=SC2086
    "$SLUSH" createdb "$@" "$input" "$tmp/out.slshdb" >/dev/null 2>&1
    if ! cmp "$G/$golden.slshdb" "$tmp/out.slshdb"; then
        echo "index FAILED: $golden (.slshdb)" >&2
        exit 1
    fi
    echo "index ok: $golden $*"
}
check_db smalldb tests/fixtures/refs.faa
check_db ntdb tests/fixtures/nt.faa
check_db ntdb tests/fixtures/nt.faa --profile nucleotide
check_db smalldb tests/fixtures/refs.faa --threads 1
check_db smalldb tests/fixtures/refs.faa --threads 8
check_db ntdb tests/fixtures/nt.faa --profile nucleotide --threads 1
check_db ntdb tests/fixtures/nt.faa --profile nucleotide --threads 8
