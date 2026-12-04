#ifndef BENCH_H
#define BENCH_H

#include <stddef.h>
#include <stdint.h>

#include "result.h"

// Counts the triangles in the prepared graph described by `args` and stores the
// result in `triangles`.
//
// Everything the implementation does after receiving the prepared graph is part
// of the benchmarked region: building auxiliary structures (e.g. a CSR matrix),
// reordering vertices, and the counting kernel itself. The implementation must
// not mutate `args->edges`.
typedef Result (*BenchFn)(void* args, uint32_t* triangles);

// A named counting strategy that can be benchmarked.
typedef struct {
  const char* name;
  BenchFn fn;
  // Opaque arguments forwarded to `fn` on every run.
  void* args;
} Benchmark;

typedef struct {
  // Runs executed before measuring, to warm up caches and the OpenMP thread
  // pool. Their timings are discarded.
  size_t warmup_runs;
  // Runs whose timings are recorded and summarised.
  size_t measured_runs;
} BenchConfig;

typedef struct {
  size_t runs;
  uint32_t triangles;
  double min_ms;
  double max_ms;
  double mean_ms;
  double median_ms;
  // Sample standard deviation (n - 1). Zero when only one run was measured.
  double stddev_ms;
} BenchStats;

// Runs `benchmark` `config.warmup_runs` times without recording timings, then
// `config.measured_runs` times while recording them, and fills `stats`.
Result bench_run(const Benchmark* benchmark,
                 BenchConfig config,
                 BenchStats* stats);

// Prints the summary of a completed benchmark.
void bench_stats_print(const BenchStats* stats, const char* name);

#endif
