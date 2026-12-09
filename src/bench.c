#include "bench.h"

#include <assert.h>
#include <math.h>
#include <omp.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

#include "compare.h"
#include "result.h"
#include "vec/sort.h"
#include "vec/vec.h"

static Result bench_warmup(const Benchmark* b) {
  for (size_t i = 0; i < b->warmup_runs; i++) {
    Result res = b->bench_fn(vec_at(b->args, i), vec_at(b->results, i));
    if (res != RESULT_OK) {
      return res;
    }
  }

  return RESULT_OK;
}

static Result bench_verify_results(const Benchmark* b) {
  if (b->compare_fn != NULL) {
    void* first_result = vec_at(b->results, 0);
    for (size_t i = 1; i < b->results->length; i++) {
      void* run_result = vec_at(b->results, i);
      if (b->compare_fn(first_result, run_result) != 0) {
        return RESULT_BENCH_INVALID_RESULT;
      }
    }
  }

  return RESULT_OK;
}

Result bench_run(const Benchmark* b, BenchStats* stats) {
  assert(b->measured_runs > 0);
  assert(b->results->capacity >= b->warmup_runs + b->measured_runs);
  assert(b->results->length == 0);
  assert(b->args->length == b->warmup_runs + b->measured_runs);

  b->results->length = b->warmup_runs + b->measured_runs;

  Vec times;
  Result res = vec_init(&times, sizeof(double), b->measured_runs);
  if (res != RESULT_OK) {
    goto error;
  }

  printf("\nBenchmarking '%s' with %zu warm-up and %zu measured runs.\n",
         b->name, b->warmup_runs, b->measured_runs);

  res = bench_warmup(b);
  if (res != RESULT_OK) {
    goto error;
  }

  for (size_t i = 0; i < b->measured_runs; i++) {
    size_t ii = b->warmup_runs + i;

    double start = omp_get_wtime();
    res = b->bench_fn(vec_at(b->args, ii), vec_at(b->results, ii));
    double end = omp_get_wtime();

    if (res != RESULT_OK) {
      goto error;
    }

    double elapsed = (end - start) * 1e3;
    (void)vec_push(&times, &elapsed);

    printf("  run %zu: %10.3f ms\n", i + 1, elapsed);
  }

  res = bench_verify_results(b);
  if (res != RESULT_OK) {
    goto error;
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

  double squared = 0.0;
  for (size_t i = 0; i < times.length; i++) {
    double delta = *(double*)vec_at(&times, i) - mean;
    squared += delta * delta;
  }
  double variance = times.length > 1 ? squared / (double)(times.length - 1) : 0;

  res = vec_sort(&times, compare_doubles);
  if (res != RESULT_OK) {
    goto error;
  }

  double median;
  if (times.length % 2 == 1) {
    median = *(double*)vec_at(&times, times.length / 2);
  } else {
    median = (*(double*)vec_at(&times, (times.length / 2) - 1) +
              *(double*)vec_at(&times, times.length / 2)) /
             2.0;
  }

  stats->name = b->name;
  stats->runs = times.length;
  stats->min_ms = min;
  stats->max_ms = max;
  stats->mean_ms = mean;
  stats->median_ms = median;
  stats->stddev_ms = sqrt(variance);

error:
  vec_drop(&times);
  return res;
}

void bench_stats_print(const BenchStats* stats) {
  printf("\nStatistics for '%s' (%lu runs):\n", stats->name, stats->runs);
  printf("  min:       %10.3f ms\n", stats->min_ms);
  printf("  max:       %10.3f ms\n", stats->max_ms);
  printf("  mean:      %10.3f ms\n", stats->mean_ms);
  printf("  median:    %10.3f ms\n", stats->median_ms);
  printf("  stddev:    %10.3f ms\n", stats->stddev_ms);
}

void* bench_get_result(const Benchmark* benchmark) {
  return vec_at(benchmark->results, 0);
}
