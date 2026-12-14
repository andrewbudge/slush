#!/bin/sh
# Biological evaluation on MeSS metagenome reads with golden-BAM truth.
# Runs slush only and compares against the recorded baseline JSONs with
# tolerance (recovery / genome precision / identity), not byte equality.
#
# Dataset location: dev/bio by default (gitignored), or set SLUSH_BIO_DATA.
# Layout expected there: index.slsh(+.seqpt), refs.faa, reads.fq.gz, truth.bam,
# and panel/ (NCBI dataset dirs for CDS truth lookups).
set -eu
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
BIN="$ROOT/slush"
DATA=${SLUSH_BIO_DATA:-$ROOT/dev/bio}
IDX="$DATA/index.slsh"
REFS="$DATA/refs.faa"
BAM="$DATA/truth.bam"
FQ="$DATA/reads.fq.gz"
tmp=$(mktemp -d /tmp/opencode/slush-bio.XXXXXX)
trap 'rm -rf "$tmp"' EXIT

for f in "$IDX" "$REFS" "$BAM" "$FQ"; do
    [ -e "$f" ] || { echo "missing $f (see tests/bio/README.md)" >&2; exit 1; }
done

python3 - "$FQ" "$tmp/sub.fq" <<'PY'
import gzip, sys
src, dst = sys.argv[1:]
n = 0
with gzip.open(src, "rt") as fh, open(dst, "w") as out:
    while True:
        h = fh.readline()
        if not h:
            break
        s, plus, qual = fh.readline(), fh.readline(), fh.readline()
        if 1000 <= len(s.strip()) < 4000:
            out.write(h + s + plus + qual)
            n += 1
print(f"subset: {n} reads")
PY

for mode in sketch align; do
    case $mode in
        sketch) "$BIN" compare -m 50 "$tmp/sub.fq" "$IDX" "$tmp/s.tsv" >/dev/null 2>&1 ;;
        align)  "$BIN" search -m 50 --refs "$REFS" --topk 5 "$tmp/sub.fq" "$IDX" "$tmp/s.tsv" >/dev/null 2>&1 ;;
    esac
    SLUSH_BIO_PANEL=${SLUSH_BIO_PANEL:-$DATA/panel} \
        python3 "$(dirname "$0")/score_real.py" --hits "$tmp/s.tsv" \
            --queries "$tmp/sub.fq" --bam "$BAM" --kind cds \
            --out "$tmp/s-$mode.json" >/dev/null
    python3 "$(dirname "$0")/compare.py" "$(dirname "$0")/baseline/$mode.json" "$tmp/s-$mode.json" "$mode"
done
