# Parallel Deliverable 1

Exact triangle counter for undirected graphs, written in C with OpenMP.

The program reads an edge list, cleans it into a simple undirected graph, remaps
the vertex ids to a dense range, orients every edge from the lower to the higher
degree endpoint, builds a CSR matrix of the oriented graph and counts triangles
with a merge intersection of out-neighbourhoods. The counting loop over the CSR
rows is the parallel region, and it carries a `reduction(+ : triangles)`.

## Build

```sh
make build-release        # -O3, -march=native asserts disabled
make build-debug          # -g, AddressSanitizer + UndefinedBehaviorSanitizer
```

The executable is written into `build/out`. The full compilation flags are in
the `Makefile`.

## Run

```sh
./build/out <DATASET_PATH>
```

The program preprocesses the graph once, counts triangles once, and prints
machine-readable lines. A _sample_ is one run of the process, and median, 90th
percentile, speedup $T_1/T_p$ and efficiency $S_p/p$ are derived later from
repeated runs (see [Batch runs](#batch-runs)).

Two parts are timed and reported separately:

- `STAT,timed count_triangles,<ms>` is the counting kernel alone.
- `STAT,timed preprocess,<ms>` is the whole pipeline before it (parsing,
  deduplication, id remapping, the degree orientation and the CSR construction).

  If `ORIENT_BY_DEGREE=false` then the value of
  `STAT,timed calculate_vertex_degrees` must be subtracted from the
  preprocessing time.

Threads and scheduling come from the environment:

```sh
OMP_SCHEDULE=static OMP_NUM_THREADS=8 OMP_PROC_BIND=close OMP_PLACES=cores ./build/out datasets/wiki-Talk.txt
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

## Output

Alongside the timings the binary prints one `STAT,<label>,<value>` line per
structural quantity, the source of every structural number in the report.

```text
STAT,timed count_triangles,1390.527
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
- `d+(v)` is the oriented out-degree, i.e. the CSR row length, with `max` and
  `mean` over all vertices; the orientation guarantees `d+(v) <= sqrt(2 |E|)`.
- `sum d+(v) d(v)` is the cost model used in the report: the merge intersection
  of row `u` scans one element of `N+(u)` or of a neighbour's out-list per step,
  so the row cost is proportional to `d+(u) + sum_{v in N+(u)} d+(v)`.

`STAT,threads` and `STAT,procs` record the OpenMP thread count actually used and
the processors visible to the runtime, so a sample can be validated against the
configuration it claims to belong to.

## Correctness

The kernel counts exactly: a 64-bit integer `+` under `reduction`, no atomics,
no floating point. It must be identical for every thread count and schedule;
`run.sh` aborts as soon as a run disagrees with the first run of that
graph. The [tiny graphs](#datasets) have hand-checked counts and
exercise the pipeline end to end.

## Datasets

`datasets/tiny/` holds hand-written inputs with known counts:

| File           | Vertices | Edges | Triangles |
| -------------- | -------- | ----- | --------- |
| `path.txt`     | 4        | 3     | 0         |
| `triangle.txt` | 3        | 3     | 1         |
| `bowtie.txt`   | 5        | 6     | 2         |
| `k4.txt`       | 4        | 6     | 4         |
| `k5.txt`       | 5        | 10    | 10        |

The large graphs in `datasets/` come from the
[SNAP Large Network Dataset Collection](http://snap.stanford.edu/data);

| File                    | Source                                                       | Vertices  | Edges     | Max degree | Triangles |
| ----------------------- | ------------------------------------------------------------ | --------- | --------- | ---------- | --------- |
| `ca-AstroPh.txt`        | [AstroPh](https://snap.stanford.edu/data/ca-AstroPh.html)    | 18 771    | 198 050   | 504        | 1 351 441 |
| `ca-CondMat.txt`        | [CondMat](https://snap.stanford.edu/data/ca-CondMat.html)    | 23 133    | 93 439    | 279        | 173 361   |
| `ca-HepTh.txt`          | [HepTh](https://snap.stanford.edu/data/ca-HepTh.html)        | 9 875     | 25 973    | 65         | 28 339    |
| `com-dblp.ungraph.txt`  | [DBLP](https://snap.stanford.edu/data/com-DBLP.html)         | 317 080   | 1 049 866 | 343        | 2 224 385 |
| `facebook_combined.txt` | [Facebook](https://snap.stanford.edu/data/ego-Facebook.html) | 4 039     | 88 234    | 1 045      | 1 612 010 |
| `wiki-Talk.txt`         | [WikiTalk](https://snap.stanford.edu/data/wiki-Talk.html)    | 2 394 385 | 4 659 565 | 100 029    | 9 203 519 |

## Layout

| File             | Contents                                                          |
| ---------------- | ----------------------------------------------------------------- |
| `src/dataset.c`  | parallel edge-list parsing, self-loop removal                     |
| `src/vec/vec.c`  | dynamic array, binary search, deduplication                       |
| `src/vec/sort.c` | parallel merge sort (using `omp task`)                            |
| `src/main.c`     | pipeline: clean, dense ids, degree orientation, CSR, count, stats |
| `src/csr.c`      | CSR construction (count, prefix sum, scatter)                     |
| `src/count.c`    | merge-intersection triangle kernel                                |
| `src/macros.h`   | `TIMED` and `STAT` output macros                                  |

## Batch runs

`run.sh` is the whole measurement campaign, submitted on the cluster through
`job.pbs`. It sweeps datasets × variants × schedules × thread counts, runs each
configuration `WARMUP_RUNS` times without recording and `MEASURED_RUNS` times
with recording, and writes raw samples only:

| File                      | Contents                                                                                                |
| ------------------------- | ------------------------------------------------------------------------------------------------------- |
| `results/samples.csv`     | one row per measured run: `dataset,variant,schedule,chunk,threads,run,count_ms,preprocess_ms,triangles` |
| `results/phases.csv`      | one row per run and preprocessing phase: `...,phase,ms`                                                 |
| `results/meta.csv`        | the structural `STAT` lines, once per configuration                                                     |
| `results/environment.txt` | machine, compiler, git commit and build flags                                                           |
| `results/raw/*.log`       | the full output of every measured run, for auditing                                                      |

Median, 90th percentile, speedup $T_1/T_p$ and efficiency $S_p/p$ are computed
from `results/samples.csv` by `analysis/analyze.py`, which writes the tables and
figures into `analysis/out/` (see `analysis/README.md`).
