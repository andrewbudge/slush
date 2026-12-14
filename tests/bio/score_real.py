#!/usr/bin/env python3
"""Score a slush hits TSV against MeSS golden BAM truth.

Truth join is by sequence hash (MeSS anonymizes read names between FASTQ and
BAM). Reports recovery, genome/locus correctness and (for --align) identity,
rather than requiring byte-identical evidence columns.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PANEL = Path(os.environ.get("SLUSH_BIO_PANEL", ROOT / "dev" / "bio" / "panel"))
SLUGS = ["buchnera", "mycoplasma", "sulfolobus", "bacillus", "ecoli",
         "pseudomonas", "halobacterium", "streptomyces", "yeast", "arabidopsis"]
ACC = {"buchnera": "GCF_000007365.1", "mycoplasma": "GCF_000027325.1",
       "sulfolobus": "GCF_000007005.1", "bacillus": "GCF_000009045.1",
       "ecoli": "GCF_000005845.2", "pseudomonas": "GCF_000006765.1",
       "halobacterium": "GCF_000006805.1", "streptomyces": "GCF_000203835.1",
       "yeast": "GCF_000146045.2", "arabidopsis": "GCF_000001735.4"}
COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    header, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:].strip(), []
            elif header is not None:
                chunks.append("".join(line.split()))
    if header is not None:
        yield header, "".join(chunks)


def read_fastq(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().strip()
            fh.readline(), fh.readline()
            yield h[1:].split()[0], s


def ref_spans(cigar):
    return sum(int(n) for n, _ in re.findall(r"(\d+)([MDN=X])", cigar))


def bam_origins(bam):
    seqid_slug = {}
    for slug in SLUGS:
        gf = next((PANEL / "data" / slug).glob(
            f"ncbi_dataset/data/{ACC[slug]}/{ACC[slug]}_*_genomic.fna"))
        with open(gf) as fh:
            for line in fh:
                if line.startswith(">"):
                    seqid_slug[line[1:].split()[0]] = slug
    origins = {}
    p = subprocess.Popen(["samtools", "view", str(bam)], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 0x100 or flag & 0x800:
            continue
        h = md5(f[9])
        org = (seqid_slug.get(f[2], "?"), f[2], int(f[3]),
               int(f[3]) + ref_spans(f[5]) - 1)
        origins[h] = org
        origins[md5(rc(f[9]))] = org
    p.wait()
    if p.returncode != 0:
        raise RuntimeError("samtools view failed")
    return origins


def cds_locations():
    locs = {}
    for slug in SLUGS:
        path = (PANEL / "data" / slug / "ncbi_dataset" / "data" /
                ACC[slug] / "cds_from_genomic.fna")
        for header, _ in read_fasta(path):
            pm = re.search(r"\[protein_id=([^\]]+)\]", header)
            lm = re.search(r"\[location=([^\]]+)\]", header)
            if not pm or not lm:
                continue
            seqid = header.split()[0].split("|")[-1].split("_cds_")[0]
            ranges = [(int(a), int(b)) for a, b in re.findall(r"(\d+)\.\.(\d+)", lm.group(1))]
            locs[pm.group(1)] = (slug, seqid, ranges)
    return locs


def overlaps(a, b, ranges):
    return any(a <= e and s <= b for s, e in ranges)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", required=True)
    ap.add_argument("--queries", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--kind", choices=["cds", "tiles"], default="cds")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    origins = bam_origins(args.bam)
    truth = {}
    for qid, seq in read_fastq(args.queries):
        truth[qid] = origins.get(md5(seq)) or origins.get(md5(rc(seq)))
    cds = cds_locations() if args.kind == "cds" else {}
    stat = defaultdict(lambda: {"n": 0, "hits": 0, "genome_correct": 0,
                                "locus_correct": 0, "pid_sum": 0.0, "pid_n": 0})
    first = {}
    for line in Path(args.hits).read_text().splitlines()[1:]:
        f = line.split("\t")
        if f[1] not in first:
            first[f[1]] = f
    for qid, f in first.items():
        st = f[0]
        g = stat[st]
        g["n"] += 1
        if st == "U":
            continue
        g["hits"] += 1
        org = truth.get(qid)
        if not org:
            continue
        slug, seqid, pos, end = org
        hit = f[2]
        if args.kind == "tiles":
            hit_slug = hit.split("__")[0]
            parts = hit.split("__")[-1].split("_")
            ok = hit_slug == slug and len(parts) >= 3
            if ok:
                ts, te = int(parts[-2]), int(parts[-1])
                ok = ts <= end and pos <= te
        else:
            loc = cds.get(hit)
            ok = bool(loc) and loc[0] == slug
            if ok:
                ok = loc[1] == seqid and overlaps(pos, end, loc[2])
        if ok:
            g["genome_correct"] += 1
            g["locus_correct"] += 1
        if len(f) > 8:
            try:
                g["pid_sum"] += float(f[8])
                g["pid_n"] += 1
            except ValueError:
                pass
    result = {st: {**v,
                   "hit_rate": round(v["hits"] / v["n"], 4) if v["n"] else None,
                   "genome_precision": round(v["genome_correct"] / v["hits"], 4) if v["hits"] else None,
                   "locus_precision": round(v["locus_correct"] / v["hits"], 4) if v["hits"] else None,
                   "mean_pident": round(v["pid_sum"] / v["pid_n"], 2) if v["pid_n"] else None}
              for st, v in stat.items()}
    Path(args.out).write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
