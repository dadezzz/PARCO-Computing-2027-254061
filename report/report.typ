#set document(
  title: "Project Report: Parallel Triangle Counting with OpenMP",
  author: "Davide Zarantonello (ID: 254061) <davide.zarantonello\@studenti.unitn.it>",
)

#set text(size: 9.5pt, lang: "en", hyphenate: true)
#set page(paper: "a4", margin: (x: 1.5cm, y: 1.5cm), columns: 2)
#set heading(numbering: "1.")
#show figure.caption: it => text(size: 7pt, it)
#show table.cell.where(y: 0): it => strong(it)
#show table.cell: it => text(size: 8pt, it)

#let graph_file_to_name = (
  "ca-AstroPh.txt": "ca-AstroPh",
  "ca-CondMat.txt": "ca-CondMat",
  "ca-HepTh.txt": "ca-HepTh",
  "com-dblp.ungraph.txt": "com-dblp",
  "facebook_combined.txt": "facebook",
  "wiki-Talk.txt": "wiki-Talk",
)

#let dataset_order = (
  "ca-AstroPh.txt",
  "ca-CondMat.txt",
  "ca-HepTh.txt",
  "com-dblp.ungraph.txt",
  "facebook_combined.txt",
  "wiki-Talk.txt",
)

#let structural_rows = csv(
  "../analysis/out/structural.csv",
  row-type: dictionary,
)
#let timings_rows = csv("../analysis/out/timings.csv", row-type: dictionary)
#let breakeven_rows = csv("../analysis/out/breakeven.csv", row-type: dictionary)

#let find_row(rows, preds) = {
  rows.find(r => preds.all(((k, v)) => str(r.at(k, default: "")) == str(v)))
}

#let fmt_num(val, dec: 2) = {
  let x = float(val)
  if dec == 0 {
    str(calc.round(x))
  } else {
    let factor = calc.pow(10, dec)
    str(calc.round(x * factor) / factor)
  }
}

#place(top + center, float: true, scope: "parent")[
  #title()

  Davide Zarantonello (ID: 254061) #h(3pt)
  \<davide.zarantonello\@studenti.unitn.it>

  Course: Introduction to Parallel Computing (2026-2027) \
  Keywords: Parallel Computing, OpenMP, Triangle Counting

  #v(0.5cm)
]

*Abstract*. Triangle counting, the number of vertex triples that are pairwise
connected in an undirected graph $G = (V, E)$, underlies large-scale graph and
social network analysis and fraud detection. We count triangles exactly in
C/OpenMP by intersecting sorted out-neighborhoods in a CSR graph whose edges are
oriented by ascending degree, which bounds every out-neighborhood by
$sqrt(2|E|)$: on `wiki-Talk` the largest degree drops from $100 029$ to $340$.
On a Xeon Gold 6252N the `omp-degree` counting kernel reaches $10.96 times$ at
$p = 16$ (mean over six SNAP graphs, relative to `seq-degree`). On `wiki-Talk`
the ascending orientation is $6.2 times$ faster than id ordering and its extra
preprocessing is repaid after $1.34$ counting runs; the default `static`
schedule is $2.1$-$11.7 times$ slower than the best chunked one.

= Introduction

Let $G = (V, E)$ be an undirected graph with $n = |V|$ and $m = |E|$. We will
annotate the degree of $v$ as $d(v)$ and the out-neighbors as $N^+(v)$.

*Related work.* Degree ordering for triangle listing was introduced by
@chiba1985arboricity with more practical variants introduced by
@schank2005finding. Shared memory implementations include @shun2015multicore. We
use the combinatorial formulation rather than the algebraic @azad2015parallel or
the binning-based @green2018logarithmic ones: sorted-set intersection on an
oriented CSR needs no matrix products or auxiliary structures, so the effect of
orientation and schedule can be studied in isolation.

*Objectives.* We aim to analyze the performance trade-off between the additional
preprocessing time spent reordering the edges by degree versus the time gained
from the more balanced work distribution on the six SNAP @snapnets graphs of
@datasets. For each graph we also want to explore how the chosen OpenMP schedule
influences the performance of the counting algorithm.

= Methodology

*Preprocessing.* Edges are read line by line (malformed lines discarded),
self-loops are dropped, each edge is normalized to $(min, max)$, and the vector
is sorted and deduplicated into a simple undirected graph. Vertex ids are
remapped to a dense range, which gives $n$. For the degree orientation, vertices
are sorted by $(d(v), v)$ and relabeled by rank, so $a' < b' => d(a') <= d(b')$
with ties broken by id; each edge is stored as $(min, max)$ of the new ids and
the edge vector is sorted again, since the relabeling is not monotonic. The CSR
is built with a prefix sum over row counts; because edges are sorted by
$(a, b)$, every row is already sorted, as the merge intersection requires. The
id and descending variants skip or reverse the relabeling. Parsing, the two
sorts and the dense remap make up almost all of the $approx 290$ ms median
preprocessing at $p = 1$ (per-phase costs in `analysis/out/`).

#figure(
  image("../analysis/out/fig_preprocess_phases.svg"),
  caption: [
    Share of preprocessing time by phase group at $p = 1$ and $p = 16$ on
    `omp-degree`.
  ],
)

*Correctness.* The kernel only adds integer $1$s and reduces with an integer
sum, so no floating-point error can enter. Five hand-built graphs (path,
triangle, bowtie, $K_4$, $K_5$, checked against $binom(k, 3)$) reproduce the
expected counts through the whole pipeline; `run.sh` and the aggregation script
verify that all 4470 runs return the same $T(G)$ per graph and that
`STAT,threads` matches the configuration; a build with
`-fsanitize=address,undefined` ran clean on all code paths.

== Algorithm

*Kernel.* For every oriented edge $(v_1, v_2) in E^+$ we count the vertices
$v_3$ in $N^+(v_1) inter N^+(v_2)$ with a merge of the two sorted rows. Since
the orientation is acyclic, every triangle $v_1 -> v_2 -> v_3$ has a unique
source and is counted exactly once, with no deduplication or division by $6$
needed.

$
  T(G) = sum_((v_1, v_2) in E^+) |N^+(v_1) inter N^+(v_2)|
$

*Cost.* With ascending orientation $d^+(v) <= sqrt(2|E|)$ @chiba1985arboricity,
which bounds the cost of the heaviest row; with descending orientation a hub
keeps its whole neighborhood.

#figure(
  kind: "algorithm",
  supplement: "Algorithm",
  align(left, [
    #set enum(numbering: (..) => "", body-indent: 0pt, indent: 8pt)

    + $T <- 0$
    + *parallel for* $v_1 in [0, n)$ with *schedule*($S$) *reduction*($+: T$)
      + $N_1 <- "cols"["rows"[v_1] : "rows"[v_1 + 1]]$
      + *for each* $v_2 in N_1$
        + $N_2 <- "cols"["rows"[v_2] : "rows"[v_2 + 1]]$
        + $i <- 0, j <- 0$
        + *while* $i < |N_1|$ *and* $j < |N_2|$
          + *if* $N_1[i] < N_2[j]$ *then* $i <- i + 1$
          + *else if* $N_1[i] > N_2[j]$ *then* $j <- j + 1$
          + *else* $T <- T + 1$; $i <- i + 1$; $j <- j + 1$
      + *end*
    + *end*
  ]),
  caption: [Parallel counting kernel.],
) <counting-algorithm>

*Variants.* The three orientations compared in the experiments only change the
relabeling that happens before the CSR is built, not the kernel in
@counting-algorithm: by vertex id (baseline), ascending degree (proposed), and
descending degree (worst case).

#figure(
  scope: "parent",
  placement: auto,
  table(
    columns: 4,
    stroke: 0.2pt,
    inset: 3pt,

    table.header([Step], [Decision], [Hypothesis], [Measurement]),

    [Partitioning],
    [One task = one CSR row $u$. Its cost is at most
      $d^+(u)^2 + sum_(v in N^+(u)) d^+(v)$ merge steps, so the total is bounded
      by $W = sum_v d^+(v) dot d(v)$ (@sec-h1).],
    [Ascending orientation bounds $d^+(v) <= sqrt(2 m)$, so the heaviest row
      stays small. Descending orientation produces a few very heavy rows.],
    [$d^+_max$, $sqrt(2 m)$ and $W$ per graph and orientation (`STAT` output);
      time of id, ascending and descending variants at $p = 16$.],

    [Communication],
    [The CSR is read-only. The only shared write is the final sum, via
      `reduction(+ : triangles)`: no atomics, no locks.],
    [With no synchronization inside the loop, scaling is limited only by load
      imbalance and memory bandwidth, not by contention.],
    [Time vs. $p$ (speedup, efficiency); identical $T(G)$ across all runs and
      configurations.],

    [Agglomeration],
    [Rows are grouped by the schedule: `static` gives contiguous blocks,
      `dynamic,k` gives chunks of $k$ rows.],
    [Small graphs with tiny rows pay more for dynamic scheduling than they gain.
      Skewed graphs (`wiki-Talk`) gain from dynamic when the row cost is
      uneven.],
    [`OMP_SCHEDULE` $in$ {`static`, `dynamic,k`, `guided`}, $k$ swept, per
      graph, ascending orientation.],

    [Mapping],
    [
      One thread per core, $p in {1, ..., 16}$, `OMP_SCHEDULE` at runtime,
      `OMP_PROC_BIND=close`, `OMP_PLACES=cores`
    ],
    [
      The default `static` blocks follow the degree-sorted ids and give the
      heavy rows to the last threads.
    ],
    [Default `static` vs. the best schedule at $p = 16$.],
  ),
  caption: [Foster's PCAM @foster1995designing: decisions and the measurement
    attached to each.],
)

= Experimental setup <setup>

*Machine.* Intel(R) Xeon(R) Gold 6252N, 4 sockets $times$ 24 physical cores (96
hardware threads), 4 NUMA nodes, OpenMP from gcc 13.3.0 (`libgomp`), measured
through a PBS job with `OMP_PROC_BIND=close OMP_PLACES=cores`. Built with
`make build-release`, i.e. `-std=c17 -fopenmp -O3 -march=native -s`. All runs
use `OMP_NUM_THREADS=p` and `OMP_PROC_BIND=close` unless a sweep says otherwise.
Each configuration is run with 1 warm-up and 10-15 measured repetitions. The
campaign is not fully factorial: the schedule/chunk sweep is only at $p = 16$,
`guided` was measured only with chunk 64, and the `wiki-Talk` id and descending
variants only at $p = 1, 4, 16$.

#let datasets_cells = (
  structural_rows
    .map(s => (
      graph_file_to_name.at(s.dataset),
      s.vertices,
      s.edges,
      s.triangles,
      s.d_max,
    ))
    .dedup()
)

#figure(
  table(
    columns: 5,
    align: (left, center, center, center, center),
    stroke: 0.2pt,
    inset: 3pt,
    table.header([Graph], [$|V|$], [$|E|$], [Triangles], [$max_d(v)$]),
    ..datasets_cells.flatten(),
  ),
  caption: [Graphs after preprocessing.],
) <datasets>

*Graphs.* We evaluate six SNAP networks spanning small collaboration graphs
(`ca-HepTh`, `ca-CondMat`, `ca-AstroPh`), a dense ego-network with hubs
(`facebook`), a larger moderately skewed collaboration graph (`com-dblp`), and a
large hub-dominated network (`wiki-Talk`, maximum raw degree $100 029$) to
stress degree orientation and scheduling across different scales and skews.

= Results

The campaign contains 306 configurations and 4470 measured runs. Unless stated
otherwise, every number below is the median counting time at $p = 16$ with
`schedule(dynamic, 64)`; the 90th percentile, min/max and the full
per-configuration tables are in `analysis/out/`.

== Orientation vs load imbalance <sec-h1>

The claim to test is that orienting edges by ascending degree bounds the work
per vertex and therefore reduces load imbalance. Orienting edges from lower to
higher degree gives an out-degree bound of $d^+(v) <= sqrt{2 m}$
@chiba1985arboricity, and the measured maximum $d^+$ stays well below
$sqrt(2 m)$ across all six graphs (@tab-h1). Even when the raw maximum degree is
already below $sqrt(2 m)$ on four graphs, ascending orientation still shrinks
out-neighborhoods and reduces total merge work. On `wiki-Talk`, the largest
out-degree drops from $100 029$ to $340$ (a $approx 294 times$ reduction).

For a vertex $u$, each of its $d^+(u)$ outgoing edges $(u, v) in E^+$ intersects
two sorted lists of lengths $d^+(u)$ and $d^+(v)$, requiring at most
$d^+(u) + d^+(v)$ comparisons, or at most $d^+(u)^2 + sum_(v in N^+(u)) d^+(v)$
merge steps across all out-edges of $u$. Because ascending degree orientation
keeps both $d^+(u)$ and $d^+(v)$ small, we summarize work scale using
$W = sum_(v in V) d^+(v) dot d(v)$ (computed in `main.c`), whereas id ordering
can leave high-degree vertices with large out-lists
($W_"id" = sum_v d^+_"id"(v) dot d(v)$). The id and descending variants
correspond to `omp-id`/`seq-id` and `omp-degree-desc`/`seq-degree-desc`,
respectively.

The measured $p = 1$ times follow the trend $t prop W^0.77$ with $R^2 = 0.976$
across all 18 graph/orientation points, at a median cost of 4.59 ns per
predicted merge step; the exponent is below one because $W$ is an upper bound
that is loose for hub rows, where a merge can stop as soon as either list is
exhausted. Ascending orientation is the fastest at every point of
@fig-thread-scaling, while the descending orientation flattens at high $p$ (e.g.
`ca-AstroPh`, `facebook`): a few heavy rows bound the runtime.

#let h1_cells = (
  dataset_order
    .map(ds => {
      let s_asc = find_row(structural_rows, (
        ("dataset", ds),
        ("orientation", "ascending"),
      ))
      let s_id = find_row(structural_rows, (
        ("dataset", ds),
        ("orientation", "id"),
      ))
      let s_desc = find_row(structural_rows, (
        ("dataset", ds),
        ("orientation", "descending"),
      ))

      let t_asc = find_row(timings_rows, (
        ("dataset", ds),
        ("variant", "omp-degree"),
        ("schedule", "dynamic"),
        ("chunk", "64"),
        ("threads", "16"),
      ))
      let t_id = find_row(timings_rows, (
        ("dataset", ds),
        ("variant", "omp-id"),
        ("schedule", "dynamic"),
        ("chunk", "64"),
        ("threads", "16"),
      ))
      let t_desc = find_row(timings_rows, (
        ("dataset", ds),
        ("variant", "omp-degree-desc"),
        ("schedule", "dynamic"),
        ("chunk", "64"),
        ("threads", "16"),
      ))

      (
        graph_file_to_name.at(ds),
        fmt_num(s_asc.dp_max, dec: 0),
        fmt_num(s_asc.sqrt2m, dec: 0),
        fmt_num(float(s_asc.W) / 1e6, dec: 2),
        fmt_num(float(s_id.W) / 1e6, dec: 2),
        fmt_num(float(s_desc.W) / 1e6, dec: 2),
        fmt_num(t_asc.median, dec: 2),
        fmt_num(t_id.median, dec: 2),
        fmt_num(t_desc.median, dec: 2),
      )
    })
    .flatten()
)

#figure(
  scope: "parent",
  placement: auto,
  table(
    columns: 9,
    align: (left, right, right, right, right, right, right, right, right),
    stroke: 0.2pt,
    inset: 3pt,

    table.header(
      [Graph],
      [max $d^+_"asc"$],
      [$sqrt(2 m)$],
      [$W_"asc"$ ($10^6$)],
      [$W_"id"$ ($10^6$)],
      [$W_"desc"$ ($10^6$)],
      [$t_"asc"$ (ms)],
      [$t_"id"$ (ms)],
      [$t_"desc"$ (ms)],
    ),

    ..h1_cells.flatten(),
  ),
  caption: [Out-degree bound and cost model per graph: maximum out-degree of the
    ascending orientation against $sqrt(2 m)$, predicted merge-step bound
    $W = sum_v d^+(v) dot d(v)$ (in millions) and measured median counting time
    at $p = 16$ with `dynamic,64`. On `wiki-Talk` the bound separates the three
    variants by a factor of 74 in $W$ but only 6.2 and 24 in measured time,
    because $W$ is loose for the hub rows.],
) <tab-h1>

#figure(
  scope: "parent",
  placement: auto,
  image("../analysis/out/fig_thread_scaling.svg"),
  caption: [Median counting time vs threads for the three orientations
    (`dynamic,64`; band is the 10th-90th percentile). `wiki-Talk` id and
    descending were measured only at $p = 1, 4, 16$.],
) <fig-thread-scaling>

== Scheduling and chunk size vs degree skew <sec-h2>

The default `static` schedule splits the rows into $approx n / p$ contiguous
blocks, which is only right if the block costs are similar; here vertex ids are
sorted by degree, so the last block gets all the heavy rows. A chunked schedule
therefore beats the default split on every graph (@fig-schedule-heatmap): the
best configuration is `dynamic,64` on `ca-AstroPh` (2.77 ms) and `wiki-Talk`
(93.59 ms), `guided,64` on `ca-CondMat` (0.47 ms), `dynamic,8` on `com-dblp`
(5.72 ms), `dynamic,1` on `facebook` (2.05 ms) and `static,1` on `ca-HepTh`
(0.13 ms), i.e. $2.13$-$11.66 times$ faster than the default split. Chunks of
4096 reproduce the degree-sorted blocks and are up to $6.8 times$ off the best.
Cyclic `static,1` comes within about 7% of `dynamic,64` on `wiki-Talk` and
`ca-AstroPh`: interleaving rows breaks up the degree-sorted blocks without
runtime scheduling overhead. `guided,64` is within 5% of `dynamic,64` on every
graph. The full grid is in `analysis/out/schedule_p16.csv`.

#figure(
  scope: "parent",
  placement: auto,
  image("../analysis/out/fig_schedule_heatmap.svg"),
  caption: [All measured schedule/chunk combinations at $p = 16$, normalized to
    the default `static` split. Green is faster, red is slower. Large chunks
    (4096) reproduce the degree-sorted blocks of the default split and are
    consistently bad.],
) <fig-schedule-heatmap>

== Preprocessing cost <sec-prepro>

The orientation adds a degree sort and a second edge sort to the preprocessing.
We compare this extra preprocessing (relative to the id ordering) with the
counting time it saves at $p = 1$ and $p = 16$; their ratio is the break-even
number of counting runs (@tab-breakeven).

#let be_cells = (
  dataset_order
    .map(ds => {
      let b1 = find_row(breakeven_rows, (("dataset", ds), ("threads", "1")))
      let b16 = find_row(breakeven_rows, (("dataset", ds), ("threads", "16")))

      let be1_str = if b1.break_even_runs == "" or b1.break_even_runs == "nan" {
        "free"
      } else {
        fmt_num(b1.break_even_runs, dec: 2)
      }

      let be16_str = if (
        b16.break_even_runs == "" or b16.break_even_runs == "nan"
      ) {
        "free"
      } else {
        fmt_num(b16.break_even_runs, dec: 2)
      }

      (
        graph_file_to_name.at(ds),
        fmt_num(b1.extra_preprocess_ms, dec: 2),
        fmt_num(b1.saved_count_ms, dec: 2),
        be1_str,
        fmt_num(b16.extra_preprocess_ms, dec: 2),
        fmt_num(b16.saved_count_ms, dec: 2),
        be16_str,
      )
    })
    .flatten()
)

#figure(
  scope: "parent",
  placement: auto,
  table(
    columns: 7,
    align: (left, right, right, right, right, right, right),
    stroke: 0.2pt,
    inset: 3pt,

    table.header(
      [Graph],
      [extra pre ($p=1$)],
      [saved ($p=1$)],
      [break-even ($p=1$)],
      [extra pre ($p=16$)],
      [saved ($p=16$)],
      [break-even ($p=16$)],
    ),

    ..be_cells.flatten(),
  ),
  caption: [Break-even of the degree orientation. Times in ms; *extra pre* is
    `preprocess`(degree) minus `preprocess`(id); *saved* is one counting run of
    the id variant minus one of the ascending variant; *break-even* is their
    ratio, i.e. the number of counting runs needed to repay the extra
    preprocessing. A negative extra cost means the degree variant was free.],
) <tab-breakeven>

The degree orientation is repaid in 0.28-5.63 runs at $p = 1$. At $p = 16$ the
per-run saving shrinks and the break-even grows to 1.34-31.75 runs. On ca-HepTh
at $p = 16$, the measured difference ($-1.22 thick upright("ms")$) falls within
run-to-run OpenMP thread-pool and OS scheduling jitter on a $25973$-edge graph
whose preprocessing takes only a few milliseconds, making the extra sorting cost
effectively negligible rather than truly negative. On `wiki-Talk` at $p = 16$
the extra preprocessing is 651 ms and one count saves 487 ms, so the second run
already wins end-to-end. On `com-dblp` it takes 31.75 runs. A full preprocessing
pass costs 4-51 counting runs at $p = 1$ and 19-233 at $p = 16$.

== Negative results

The orientation does not pay off everywhere: at $p = 16$ it needs $15.12$ and
$31.75$ counting runs to break even on `ca-CondMat` and `com-dblp`. A
flat-degree graph, where the orientation should only add sorting time, was not
tested, but we expect it to perform worse.

= Limitations and conclusion

Ascending-degree orientation is the fastest on every graph (`wiki-Talk`,
$p = 16$: $93.59 thick upright("ms")$ vs $580.62 thick upright("ms")$ for id and
2 252.32 ms for descending), because it bounds the heaviest row and $W$ predicts
the ordering. The default `static` split is never competitive: a chunked
schedule is $2.1$-$11.7 times$ faster. The kernel reaches $10.96 times$ over
`seq-degree` at $p = 16$ (arithmetic mean over the six graphs; parallel
efficiency 95.5%, 88.8%, 80.5% and 68.5% at $p = 2, 4, 8, 16$), and the extra
preprocessing is repaid within $1.34$ runs on `wiki-Talk` but needs up to
$31.75$ on `com-dblp`.

*Limitations.* All runs are pinned to 16 cores of one NUMA domain, so there is
no cross-socket result; the schedule sweep covers only $p = 16$ and one `guided`
chunk; `wiki-Talk` id/descending were run only at $p = 1, 4, 16$; there is no
flat-degree control; and the loader's peak memory is about $6 times$ the input
(384 MB for the 66 MB `wiki-Talk`), which rules out multi-gigabyte graphs.

= Reproducibility

Code, scripts, and raw timing samples are available at
https://github.com/dadezzz/PARCO-Computing-2027-254061, the commit hash used to
generate the results is in `results/environment.txt`. Binaries are built with
`make build-release` (`-std=c17 -fopenmp -O3 -march=native -s`) and executed via
`run.sh` under the thread, affinity, and schedule settings in @setup. Dataset
links, preprocessing commands, and the `Graph statistics` output behind
@datasets are documented in the repository `README`, and `analysis/analyze.py`
regenerates all tables and figures in `analysis/out/` (including preprocessing
phase breakdowns, cost-model fits, chunk-size curves, and break-even plots).

#bibliography("sources.bib", style: "ieee")
