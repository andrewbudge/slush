# Dependency and profiling survey (2026-12-12)

## Candidate dependencies

| Library | Language / license | What it could replace here | Verdict |
|---|---|---|---|
| `kseq.h` (klib) | C single header, MIT | FASTA/Q parsing | Already vendored; fast enough. htslib only needed for BGZF/faidx. |
| `htslib` | C, MIT/BSD | random access to compressed references, `.fai`/`.gzi` | Heavy; our `.seqpt` sidecar + `.seqs` bundle already cover plain FASTA. Skip. |
| RabbitFX | C++, academic | parallel FASTA/Q parsing; reported 11.6× parse speedups | Interesting only if parsing becomes the bottleneck at GTDB scale; C++ dependency. |
| parasail | C99, BSD-3 | SIMD NW/SW | Evaluated and dropped: ksw2 is the single backend now. Traceback tie-breaking differed from our scalar DP. |
| edlib | C/C++, MIT | edit-distance alignment (reported 12–1000× faster than parasail on near-identical sequences) | Different scoring model and tie-break; cannot be byte-exact with the current path. Opt-in at best. |
| WFA2-lib | C, MIT | exact wavefront alignment, very fast for similar sequences | Conceptually ideal for the near-exact niche, but same scoring/tie-break caveat. |
| libgaba | C, BSD | 8-bit SIMD semi-global banded DP for long sequences | Could implement the currently-skipped over-budget local path. |
| simdcomp | C, BSD-3 | SIMD-compressed posting lists / Elias-Fano (~15 GB/s decode) | Only if we revisit compressed postings to shrink the 6.5 GiB index; bucket ranges are ~27 entries, so likely little win. |
| CRoaring | C, Apache-2 | compressed bitmap for candidate sets | Only if candidate overflow (>4096) becomes real. |
| mimalloc / jemalloc | C, MIT/BSD | allocator | Profile showed libc at 18% of alignment CPU; reusable DP buffers removed most churn. Optional. |
| cJSON, xxHash, zstd | C | JSON, hash, compression | Already vendored/linked. |

## Tools to find hot zones (checked on this host)

| Tool | Available? | Use |
|---|---|---|
| `gprofng collect app` + `gprofng display text -functions <exp>.er` | yes | Sampling profiler; no recompile needed, pthread-aware. Experiment path must end in `.er`. |
| `valgrind --tool=cachegrind` + `cg_annotate` | yes | Exact instruction counts and simulated cache misses; 20–50× slower, use short fixtures. |
| `heaptrack` | yes | Already in `make check-mem`: allocation hotspots, peak RSS, temporary allocations. Rule of thumb: temporaries >10% of allocations or >10k/s is a problem. |
| `bpftrace` | yes | Off-CPU tracing (page faults, I/O stalls, lock waits) — useful for mmap-driven latency. |
| `perf stat` / flame graphs / Hotspot | installed but **blocked**: `perf_event_paranoid=4`, needs CAP_PERFMON/CAP_SYS_ADMIN | Hardware counters (cache/TLB misses) would be ideal for the memory-latency question. |
| `hyperfine` | no | Would replace our `/usr/bin/time` min-of-3 loops. |

## Biological validation and WFA2-lib (2026-12-12, continued)

The MeSS metagenome dataset (golden BAMs, anonymized read names, so truth
joins by sequence hash) lives under `dev/bio`. `make check-bio` runs 636
nanopore reads and scores recovery/genome precision/identity against the BAM
instead of byte-diffing columns:

```
sketch: hits 142, genome_precision 0.972 -> PASS
align:  hits  69, genome_precision 0.957, mean_pident 98.19 -> PASS
```

This exposed a real recall gap the byte-exact fixtures missed: 5 long reads
were `U` because the over-budget local alignment was skipped. The anchor-sliced
band path was fixed (two slice-bound formulas had to be corrected); all 5 are
recovered and biological metrics now match the recorded baseline.

WFA2-lib (`smarco/WFA2-lib`) builds cleanly here. It supports edit distance and
gap-affine penalties but **not arbitrary substitution matrices such as
BLOSUM62**, so it is not a drop-in for protein evidence without changing the
scoring model and recalibrating thresholds. Quick score-only benchmark on a
3758×5313 pair: 2.9 ms/alignment; our anchor-banded local DP is faster on that
case in the full search. Keep it as a future option for nucleotide/edit-distance
mode, not the protein path.

## Measured hot zone

`gprofng` on the DP-heavy fixture (200 queries × 10 candidates × 2000×2000
BLOSUM62 alignments, 4 worker threads):

```
28.050 s 100.00%  <Total>
22.926 s  81.73%  align_full
 5.094 s  18.16%  <static>@0x1971b0 (<libc.so.6>)
 0.030 s   0.11%  finish_traceback
```

Conclusion: the DP inner loop dominates; libc time is mostly allocation and
zeroing of the per-candidate score/traceback tables. Per-thread reusable DP
buffers were added to address the latter; further speed would require a
different DP algorithm (SIMD/WFA/edlib) with the byte-exactness tradeoff above.
