#!/bin/sh
# Leak/peak check wrapper. Usage: tools/memcheck.sh BINARY [ARGS...]
# Valgrind gates correctness (definite/indirect leaks are fatal); heaptrack
# reports allocation churn and peak RSS, including mmap-backed regions.
set -eu

bin="$1"
shift || true
fail=0

echo "== valgrind =="
if valgrind --error-exitcode=99 --leak-check=full --show-leak-kinds=all \
        --errors-for-leak-kinds=definite,indirect --track-origins=yes \
        "$bin" "$@"; then
    echo "valgrind: clean"
else
    echo "valgrind: FAILED" >&2
    fail=1
fi

if command -v heaptrack >/dev/null 2>&1; then
    out=$(mktemp -d /tmp/opencode/slush-heaptrack.XXXXXX)
    echo "== heaptrack (data: $out) =="
    if heaptrack -o "$out/slush" "$bin" "$@"; then
        heaptrack_print "$out/slush.zst" 2>/dev/null | tail -n 18 || true
    else
        echo "heaptrack: FAILED" >&2
        fail=1
    fi
fi

exit "$fail"
