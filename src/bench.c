#include "bench.h"

#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>

#include "compare.h"
#include "result.h"
#include "sort.h"
#include "vec.h"

Result bench_run(const Benchmark* benchmark,
                 BenchConfig config,
                 BenchStats* stats) {
  if (config.measured_runs == 0) {
    return RESULT_BENCH_INVALID_CONFIG;
  }

  Result res = RESULT_OK;
  uint32_t triangles = 0;

  printf("Benchmarking '%s' with %lu warm-up and %lu measured runs.\n",
         benchmark->name, config.warmup_runs, config.measured_runs);

  for (size_t i = 0; i < config.warmup_runs; i++) {
    res = benchmark->fn(benchmark->args, &triangles);
    if (res != RESULT_OK) {
      return res;
    }
  }

  Vec times;
  res = vec_init(&times, sizeof(double), config.measured_runs);
  if (res != RESULT_OK) {
    return res;
  }

  uint32_t expected = 0;

  for (size_t i = 0; i < config.measured_runs; i++) {
    double start = omp_get_wtime();
    res = benchmark->fn(benchmark->args, &triangles);
    double end = omp_get_wtime();

    if (res != RESULT_OK) {
      goto exit;
    }

    double elapsed = (end - start) * 1e3;
    (void)vec_push(&times, &elapsed);

    if (i == 0) {
      expected = triangles;
    } else if (triangles != expected) {
      fprintf(stderr, "Warning: run %lu returned %u triangles, expected %u.\n",
              i + 1, triangles, expected);
    }

    printf("  run %lu: %10.3f ms (%u triangles)\n", i + 1, elapsed, triangles);
  }

  double sum = 0.0;
  double min = *(double*)vec_at(&times, 0);
  double max = *(double*)vec_at(&times, 0);

  for (size_t i = 0; i < times.length; i++) {
    double t = *(double*)vec_at(&times, i);
    sum += t;

    if (t < min) {
      min = t;
    }

    if (t > max) {
      max = t;
    }
  }

  double mean = sum / (double)times.length;

  double variance = 0.0;
  if (times.length > 1) {
    double squared = 0.0;

    for (size_t i = 0; i < times.length; i++) {
      double delta = *(double*)vec_at(&times, i) - mean;
      squared += delta * delta;
    }

    variance = squared / (double)(times.length - 1);
  }

  res = merge_sort(&times, compare_doubles);
  if (res != RESULT_OK) {
    goto exit;
  }

  double median;
  if (times.length % 2 == 1) {
    median = *(double*)vec_at(&times, times.length / 2);
  } else {
    median = (*(double*)vec_at(&times, (times.length / 2) - 1) +
              *(double*)vec_at(&times, times.length / 2)) /
             2.0;
  }

  stats->runs = times.length;
  stats->triangles = expected;
  stats->min_ms = min;
  stats->max_ms = max;
  stats->mean_ms = mean;
  stats->median_ms = median;
  stats->stddev_ms = sqrt(variance);

exit:
  vec_drop(&times);
  return res;
}

void bench_stats_print(const BenchStats* stats, const char* name) {
  printf("\nStatistics for '%s' (%lu runs):\n", name, stats->runs);
  printf("  triangles: %u\n", stats->triangles);
  printf("  min:       %10.3f ms\n", stats->min_ms);
  printf("  max:       %10.3f ms\n", stats->max_ms);
  printf("  mean:      %10.3f ms\n", stats->mean_ms);
  printf("  median:    %10.3f ms\n", stats->median_ms);
  printf("  stddev:    %10.3f ms\n", stats->stddev_ms);
}
