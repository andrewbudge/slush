#!/usr/bin/env python3
"""Compare two scored biological result JSONs with tolerance, not byte equality."""
import json
import sys
from pathlib import Path


def load(p):
    return json.loads(Path(p).read_text())


def hits(d):
    return sum(v["hits"] for v in d.values() if v["hits"])


def precision(d):
    c = sum(v["genome_correct"] for v in d.values() if v["hits"])
    h = hits(d)
    return c / h if h else 1.0


def mean_pid(d):
    total = sum(v["pid_sum"] for v in d.values())
    n = sum(v["pid_n"] for v in d.values())
    return total / n if n else 0.0


def main():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    label = sys.argv[3] if len(sys.argv) > 3 else "bio"
    ha, hb = hits(a), hits(b)
    pa, pb = precision(a), precision(b)
    ma, mb = mean_pid(a), mean_pid(b)
    ok = True
    if ha == 0 and hb == 0:
        pass
    elif abs(ha - hb) / max(ha, hb, 1) > 0.05:
        ok = False
    if abs(pa - pb) > 0.02:
        ok = False
    if ma and mb and abs(ma - mb) > 0.5:
        ok = False
    print(f"{label}: hits {ha} vs {hb}, genome_precision {pa:.3f} vs {pb:.3f}, "
          f"mean_pident {ma:.2f} vs {mb:.2f} -> {'PASS' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
