# Dependency survey — boilerplate we could stop writing (2026-12-12, deeper pass)

Legend: **add** = worthwhile now; **consider** = real benefit but a tradeoff;
**skip** = solves a problem we do not have or breaks the format contract.

## CLI parsing (currently ~180 lines of `getopt_long` in `src/cli.c`)

| Library | License | Why | Verdict |
|---|---|---|---|
| `ketopt.h` (klib) | MIT | Single header, no malloc, no globals, supports subcommands and options after non-options; same family as kseq/khash already vendored. | **Add before M7** — directly replaces our hand-rolled parser and makes flag redesign declarative. |
| `argtable3` | BSD-3 | Single-file ANSI C, declarative arg table, auto-generates help/errors. | Consider if we want GNU-style help text with no code. |
| `cargs` | MIT | Single header, no malloc, auto help output. | Consider; smaller feature set than ketopt. |
| `argp` (glibc) | LGPL/glibc | Auto `--help`/`--version`, suboption parsers. | Skip — GNU-only, adds portability concern. |
| `gengetopt` | GPL tool | Generates parser from a spec. | Skip — generated code in repo, extra build step. |

## Test harness (currently a 12-line `tests/test.h` + 3 mains)

| Library | License | Why | Verdict |
|---|---|---|---|
| `greatest.h` | ISC | 1 header, <1000 LOC, no allocation, named tests, filtering, suites. | **Add** as test suites grow (alignment/biological). |
| `acutest.h` | MIT | 1 header, provides `main`, TAP/XML output, per-test child process. | Consider if CI reporting matters. |
| `atto.h` | MIT | Tiny, no malloc/fork. | Skip — our harness is already about this size. |
| Criterion | MIT | Process isolation, parameterised tests. | Skip — heavy dependency for a CLI tool. |

## Alignment (currently scalar DP + optional parasail)

| Library | License | Why | Verdict |
|---|---|---|---|
| `ksw2` (lh3/minimap2) | MIT | SIMD (SSE2/4.1) affine DP with **int8 substitution matrix → BLOSUM62 fits**, banded, CIGAR traceback, 16-way diagonal formulation, tiny source. | **Default backend** — global protein alignment via SSE2, scalar DP for local/nucleotide/over-budget. Four vendored files, MIT license, no external build. |
| `parasail` | BSD-3 | Already integrated, opt-in. | Keep. |
| WFA2-lib | MIT | Very fast on similar sequences, but edit/gap-affine penalties only, no BLOSUM62. | Skip for protein; future nucleotide/edit-distance option. |
| `edlib` | MIT | Edit distance, extremely fast, single header. | Skip — different scoring model, needs recalibration. |
| `libgaba` / `singletrack` (2025) | BSD / academic | 8-bit SIMD semi-global banded; single-matrix traceback, 1.1–1.4× over KSW2. | Consider for the long-read local path if KSW2 is adopted. |

## Sketching / hashing

| Library | License | Why | Verdict |
|---|---|---|---|
| `kseq.h`, `khash.h`, `kvec.h`, `xxhash`, `zstd`, `cJSON` | MIT/BSD | Already in use. | Keep. |
| `ksort.h` (klib) | MIT | Generic introsort. | Skip — our LSD radix sort is faster for postings and byte-exact. |
| `ntHash` / RabbitSketch / `kmer-sketch` | MIT / academic | C++17 SIMD rolling hashes/sketching (2.3–49× reported). | Skip — changes the frozen sketch format; interesting only for a future containment tier. |

## Concurrency / allocation

| Library | License | Why | Verdict |
|---|---|---|---|
| `sched.h` (vurtun, ANSI-C port of enkiTS) | permissive | Single-header work-stealing scheduler, pinned tasks, zero allocation during scheduling. | **Consider** — replaces our static pthread chunks and could balance variable-cost alignments. |
| enkiTS | permissive | Same, but C++ core. | Skip — keeps the tool pure C. |
| `mimalloc` / `tcmalloc` | MIT / BSD | Per-thread heaps; large gains in multithreaded malloc-heavy workloads. | Defer — reusable DP buffers removed our allocation hotspot; a custom allocator complicates valgrind/heaptrack gates. jemalloc is reported effectively unmaintained since 2025. |
| `htslib` | MIT/BSD | BGZF/CRAM/faidx random access. | Skip until compressed references are required. |

## Bottom line

Highest value, lowest risk, in order:

1. **`ketopt.h`** ✅ — replaced hand-written parser; done before M7 flag redesign.
2. **`greatest.h`** ✅ — test harness with suites/filtering; done.
3. **`ksw2`** ✅ — opt-in SIMD alignment backend (`make SLUSH_KSW2=1`); ~4% speedup,
   four vendored files, MIT license.
4. **`sched.h`** (single-header enkiTS port) — work-stealing scheduler; only
   worth it if alignment-mode load imbalance shows up.

Everything else either changes the frozen format/scoring contract or solves a
bottleneck we have already removed.
