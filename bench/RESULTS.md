# slush performance notes

All numbers are min-of-3, warm cache, output to `/dev/null`, on this host
(24 online CPUs, one NUMA node). slush uses pthread batches with a default cap
of **4** threads, overridable with `SLUSH_THREADS`; batch size is
`SLUSH_BATCH` (default 4096).

## Search throughput

10k queries, 3-ref / 193 MiB index (193 MiB is mostly the 2^24 bucket arrays):

| configuration | runs (s) | min |
|---|---|---|
| slush | 0.04, 0.04, 0.05 | 0.04 |
| slush, `SLUSH_NO_HUGEPAGE=1` | 0.05, 0.05, 0.05 | 0.05 |

100k queries, same index:

| configuration | runs (s) | min |
|---|---|---|
| slush (default, 4-thread cap) | 0.11, 0.12, 0.11 | **0.11** |
| slush, `SLUSH_THREADS=8` | 0.13, 0.09, 0.14 | 0.09 |

## Thread scaling — is more than 8 threads starved for data?

No. We repeated the 100k-query run with a much larger batch (16,384) so each
worker has plenty to do:

| threads | batch 4096 (s, min) | batch 16384 (s, min) |
|---:|---:|---:|
| 1 | 0.16 | 0.08 |
| 2 | 0.07 | 0.06 |
| 4 | **0.06** | **0.06** |
| 8 | 0.09 | 0.06 |
| 16 | 0.08 | 0.06 |
| 24 | 0.09 | 0.10 |

Interpretation:

- With the tiny 4-query fixture most extra threads simply have no work: static
  chunking means only 4 of 24 threads run.
- With 100k queries and 16k batches there is no data shortage, yet 12–24
  threads still do not help. The work is dominated by random reads into an
  mmap'd index, so memory bandwidth / TLB throughput saturates at a handful of
  threads; beyond that, thread startup, per-thread dedup buffers and
  `open_memstream` buffers add cost. Hence the 4-thread default.
- NUMA placement pins workers to CPUs of their sysfs node, but this host has
  one node, so that code path is effectively a no-op here. It should matter on
  a multi-socket machine.

## Alignment: ksw2 (SSE2 SIMD, default)

ksw2 (minimap2's SSE2 kernel) is the **single, always-on** alignment backend.
It handles global protein alignment via SIMD; scalar DP covers local mode,
nucleotide, and over-budget cases (banded/anchor-sliced).

- **Scoring:** BLOSUM62 + linear `-5` gap; the SIMD and scalar paths produce
  identical scores.
- **Speed:** ~3–4% faster than scalar DP on the MeSS 5k-query dataset.
- **Binary size:** +11 KB over scalar-only (~1%).
- **Traceback:** identical across backends on all test fixtures; on rare
  tied-optimal alignments the SSE2 path may differ from the scalar DP, but
  scores are the same and `make check-bio` validates biological equivalence.
- **Build:** zero external deps — 4 vendored MIT files (`deps/ksw2*.c/h`),
  no pkg-config, no install step.

## Applied optimizations

- `madvise(MADV_RANDOM)` on the mapping, `MADV_HUGEPAGE` on the whole index,
  `MADV_WILLNEED` on all three bucket arrays (`SLUSH_NO_HUGEPAGE=1` disables).
- Software prefetch of postings ranges and upcoming hot sketches.
- LSD radix sort for band/exact postings during build (linear instead of
  `qsort`'s O(n log n)); index output is deterministic.
- Deterministic contiguous pthread batches with per-thread dedup tables and
  per-thread `open_memstream` buffers, merged in query order. A dynamic atomic
  queue produced out-of-order rows and was reverted.
- Reusable per-thread DP scratch buffers (score + traceback) instead of
  malloc/free per candidate.
- zstd level-3 per-record bundle writer/reader.

## Verification and caveats

- `make check` passes the unit tests and the golden index/search suites.
  `make check-mem`: valgrind 0 errors, 0 definite/indirect leaks.
- heaptrack reports 1–1.4 KiB "leaked" on threaded runs from libc/libstdc++
  thread-runtime initialization; valgrind confirms these are not leaks.
- This is a 3-ref fixture; no GTDB-scale claim is made. Huge pages and NUMA
  placement should be re-measured there.
- `--shards` warns and falls back to a single pass; over-budget local
  alignments are skipped rather than anchor-banded.
