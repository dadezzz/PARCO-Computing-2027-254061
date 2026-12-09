#ifndef BENCH_H
#define BENCH_H

#include <stddef.h>

#include "compare.h"
#include "result.h"
#include "vec/vec.h"

typedef Result (*BenchFn)(void* args, void* result);

// A named counting strategy that can be benchmarked.
typedef struct {
  // Name of the benchmark.
  const char* name;
  // The function that is timed.
  BenchFn bench_fn;
  // Used to verify that results returned by bench_fn are consistent between
  // runs.
  CompareFn compare_fn;
  // Opaque arguments forwarded to `fn` on every run.
  Vec* args;
  // Vec configured to store results of bench_fn.
  Vec* results;
  // Runs executed before measuring, to warm up caches and the OpenMP thread
  // pool. Their timings are discarded.
  size_t warmup_runs;
  // Runs whose timings are recorded and summarised.
  size_t measured_runs;
} Benchmark;

typedef struct {
  const char* name;
  size_t runs;
  double min_ms;
  double max_ms;
  double mean_ms;
  double median_ms;
  // Sample standard deviation (n - 1). Zero when only one run was measured.
  double stddev_ms;
} BenchStats;

// Runs `benchmark` `config.warmup_runs` times without recording timings, then
// `config.measured_runs` times while recording them, and fills `stats`.
Result bench_run(const Benchmark* benchmark, BenchStats* stats);

// Prints the summary of a completed benchmark.
void bench_stats_print(const BenchStats* stats);

// Get a result of the benchmark form results_buf.
void* bench_get_result(const Benchmark* benchmark);

#endif
