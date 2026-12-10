# Parallel Triangle Counting

Exact triangle counter for undirected graphs, written in C with OpenMP.

The program reads an edge list, cleans it into a simple undirected graph, remaps
the vertex ids to a dense range, orients every edge from the lower to the higher
degree endpoint, builds a CSR matrix of the oriented graph and counts triangles
with a merge intersection of out-neighbourhoods. The counting loop over the CSR
rows is the parallel region, and it carries a `reduction(+ : triangles)`.

## Build

```sh
make build-release        # -O3, asserts disabled
make build-debug          # -g, AddressSanitizer + UndefinedBehaviorSanitizer
```

`build-release` writes `build/out`. The flags are `-std=c17 -fopenmp -O3` plus
the warnings configured in the `Makefile`.

## Run

```sh
./build/out <DATASET_PATH>
```

The program preprocesses the graph once, counts triangles once, and prints
machine-readable lines. There is no in-process benchmark harness: a _sample_ is
one run of the process, and median, 90th percentile, speedup $T_1/T_p$ and
efficiency $S_p/p$ are derived later from many runs. Repetition is therefore the
job of the shell, see [Batch runs](#batch-runs).

Two parts are timed and reported separately:

- `STAT,timed count_triangles,<ms>` is the counting kernel alone.
- `STAT,timed preprocess,<ms>` is the whole pipeline before it (parsing,
  deduplication, id remapping, the degree orientation and the CSR construction).
  If `ORIENT_BY_DEGREE=false` then it also includes the time used to calculate
  vertex degree, the value returned by `STAT,timed calculate_vertex_degrees`
  must be subtracted from the preprocessing time.

Threads and scheduling come from the environment:

```sh
OMP_NUM_THREADS=8 OMP_PROC_BIND=close OMP_PLACES=cores ./build/out datasets/wiki-Talk.txt
```

The scheduling strategy is a compile-time constant of the kernel
(`COUNT_TRIANGLES_SCHED_TYPE`), so it is selected at build time:

```sh
make build-release CPPFLAGS='-D COUNT_TRIANGLES_SCHED_TYPE=dynamic,64'
```

`runtime` makes the kernel honour `OMP_SCHEDULE` instead, which is the cheapest
way to sweep strategies, but it needs a `libomp` at least as new as the
compiler: clang 23 emits `__kmpc_dispatch_deinit`, which the `libomp` 18 in the
dev container does not export, so the link fails there. On the cluster use
`-D COUNT_TRIANGLES_SCHED_TYPE=runtime` and set `OMP_SCHEDULE` per run.

## Input format

One edge per line, `int separator int`, where the separator is any run of
non-digit characters (spaces, tabs or `,`). A line that is not exactly two
integers is rejected and counted as malformed, and the count is printed; this
includes comment and header lines, blank lines, and lines with trailing text, so
a SNAP `#` header is reported rather than silently skipped. Self-loops `a a` are
dropped, and `(a, b)` is normalized to `(min, max)`. Duplicate edges are removed
after sorting, so files that list both directions of an undirected edge are
fine.

## Graph statistics

Alongside the timings the binary prints one `STAT,<label>,<value>` line per
structural quantity. These are the source of every structural number in
`report/report.typ`:

```sh
OMP_NUM_THREADS=1 ./build/out datasets/wiki-Talk.txt
```

```
TIMED,count_triangles,1576.262
STAT,T(G),9203519
STAT,d(v) max,100029
STAT,d(v) mean,3.89
STAT,d(v) rms,102.58
STAT,d+(v) max,340
STAT,d+(v) mean,1.95
STAT,sqrt(2 |E|),3053
STAT,sum d+(v) d(v),333310060
```

- `d(v)` is the undirected degree of the cleaned graph.
- `d+(v)` is the length of each CSR row after the degree orientation, i.e. the
  oriented out-degree, with `max` and `mean` over all vertices.
- `sqrt(2 |E|)` is the bound the orientation guarantees for every `d+(v)`.
- `sum d+(v) d(v)` is the cost model used in the report: the merge intersection
  of row `u` scans one element of `N+(u)` or of a neighbour's out-list per step,
  so the row cost is proportional to `d+(u) + sum_{v in N+(u)} d+(v)`.

`STAT,threads` and `STAT,procs` record the OpenMP thread count actually used and
the processors visible to the runtime, so a sample can be validated against the
configuration it claims to belong to. All the statistics are printed for the
same run that produced the triangle count.

## Correctness

- The kernel counts exactly: a 64-bit integer `+` under `reduction`, no atomics,
  no floating point. The accumulator is 64-bit, so a graph with more than
  $2^{32}-1$ triangles cannot wrap.
- A 3-edge triangle, `K_4`, `K_5`, a path and a bowtie have known counts and are
  used to check the pipeline end to end.
- The count must be identical for every thread count and every schedule.
  `run.pbs` aborts as soon as a run of a configuration disagrees with the first
  run of that configuration.

## Datasets

From the [SNAP Large Network Dataset Collection](http://snap.stanford.edu/data).
Download into `datasets/` (git-ignored):

| File | Source | `|V|` | `|E|` | max `d` | triangles | | --- | --- | ---: |
---: | ---: | ---: | | `musae_git_edges.csv` |
[Musae git](https://snap.stanford.edu/data/github-social.html) | 37 700 | 289
003 | 9 458 | 523 810 | | `large_twitch_edges.csv` |
[Twitch](https://snap.stanford.edu/data/twitch-social-networks.html) | 168 114 |
6 797 557 | 35 279 | 54 148 895 | | `twitter_combined.txt` |
[Twitter](https://snap.stanford.edu/data/ego-Twitter.html) | 81 306 | 1 342 296
| 3 383 | 13 082 506 | | `wiki-Talk.txt` |
[WikiTalk](https://snap.stanford.edu/data/wiki-Talk.html) | 2 394 385 | 4 659
565 | 100 029 | 9 203 519 |

The `|V|` and `|E|` columns are _after_ preprocessing. Regenerate the whole
table with:

```sh
for f in musae_git_edges.csv large_twitch_edges.csv twitter_combined.txt wiki-Talk.txt; do
  echo "=== $f ==="
  ./build/out "datasets/$f" 0 1 | sed -n '/Graph statistics/,$p'
done
```

## Layout

| File                | Contents                                                          |
| ------------------- | ----------------------------------------------------------------- |
| `src/dataset.c`     | parallel edge-list parsing, self-loop removal                     |
| `src/vec/vec.c`     | dynamic array, binary search, deduplication                       |
| `src/vec/sort.c`    | parallel merge sort (`omp task`)                                  |
| `src/main.c`        | pipeline: clean, dense ids, degree orientation, CSR, count, stats |
| `src/csr.c`         | CSR construction (count, prefix sum, scatter)                     |
| `src/count.c`       | merge-intersection triangle kernel                                |
| `src/macros.h`      | `TIMED` and `STAT` output macros                                  |
| `report/report.typ` | the report (Typst)                                                |

## Batch runs

`run.pbs` is the whole measurement campaign. It sweeps datasets × schedules ×
thread counts, runs each configuration `WARMUP_RUNS` times without recording and
`MEASURED_RUNS` times with recording, and writes **raw samples only** — it does
not aggregate:

| File                  | Contents                                                                                  |
| --------------------- | ----------------------------------------------------------------------------------------- |
| `results/samples.csv` | one row per measured run: `dataset,schedule,threads,run,count_ms,preprocess_ms,triangles` |
| `results/meta.csv`    | the `TIMED`/`STAT` lines, one set per configuration                                       |
| `results/raw/*.log`   | the full output of every run, for auditing                                                |

Median, 90th percentile, speedup $T_1/T_p$ and efficiency $S_p/p$ are computed
later from `results/samples.csv`. Every knob is an environment variable:

```sh
DATASETS="musae_git_edges.csv twitter_combined.txt" \
THREAD_COUNTS="1 2 4 8 16" \
SCHEDULES="static dynamic,64 guided,64" \
MEASURED_RUNS=20 \
sh run.pbs
```

`SCHED_TYPE` selects how the schedule is applied: `runtime` (default) builds
once and sets `OMP_SCHEDULE` per run; any other value builds once per schedule
entry, which is the fallback for a `libomp` too old for `schedule(runtime)`.

```sh
SCHED_TYPE=static sh run.pbs    # rebuild per schedule, works with libomp 18
```

## Report

```sh
typst compile report/report.typ
```
