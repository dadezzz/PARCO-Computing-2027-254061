#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include "bench.h"
#include "compare.h"
#include "count.h"
#include "dataset.h"
#include "edge.h"
#include "result.h"
#include "sort.h"
#include "vec.h"

#define DEFAULT_WARMUP_RUNS 1
#define DEFAULT_MEASURED_RUNS 5

static Result remap_ids(Vec* edges, size_t* vertex_count) {
  *vertex_count = 0;

  Vec map;
  Result res = vec_init(&map, sizeof(uint32_t), 2 * edges->length);
  if (res != RESULT_OK) {
    goto exit;
  }

  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    // Allocation cannot fail since we already reserved capacity.
    (void)vec_push(&map, &edge->a);
    (void)vec_push(&map, &edge->b);
  }

  res = merge_sort(&map, compare_ids);
  if (res != RESULT_OK) {
    goto exit;
  }

  vec_deduplicate(&map, compare_ids);
  *vertex_count = map.length;

#pragma omp parallel for
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);

    size_t new_idx;
    uint32_t search;
    int found;

    search = edge->a;
    found = vec_find(&map, &new_idx, compare_ids, &search);
    assert(found);
    edge->a = (uint32_t)new_idx;

    search = edge->b;
    found = vec_find(&map, &new_idx, compare_ids, &search);
    assert(found);
    edge->b = (uint32_t)new_idx;
  }

  printf("Remapped vertex ids, new max value is %lu.\n", map.length);

exit:
  vec_drop(&map);
  return res;
}

static int parse_size(char* value, size_t* out) {
  char* end = NULL;
  unsigned long parsed = strtoul(value, &end, 10);

  if (end == value || *end != '\0') {
    return 0;
  }

  *out = (size_t)parsed;
  return 1;
}

int main(int argc, char* argv[]) {
  if (argc < 2 || argc > 4) {
    fprintf(stderr,
            "Usage: counter <DATASET_PATH> [WARMUP_RUNS] [MEASURED_RUNS]\n");
    return RESULT_INVALID_ARGS;
  }

  BenchConfig config = {
      .warmup_runs = DEFAULT_WARMUP_RUNS,
      .measured_runs = DEFAULT_MEASURED_RUNS,
  };

  if (argc >= 3 && !parse_size(argv[2], &config.warmup_runs)) {
    fprintf(stderr, "Invalid WARMUP_RUNS value: %s\n", argv[2]);
    return RESULT_INVALID_ARGS;
  }

  if (argc >= 4 && !parse_size(argv[3], &config.measured_runs)) {
    fprintf(stderr, "Invalid MEASURED_RUNS value: %s\n", argv[3]);
    return RESULT_INVALID_ARGS;
  }

  if (config.measured_runs == 0) {
    fprintf(stderr, "MEASURED_RUNS must be at least 1.\n");
    return RESULT_INVALID_ARGS;
  }

  Vec edges;

  Result res = vec_init(&edges, sizeof(Edge), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

  // Data preparation: everything below up to the benchmark is not measured.
  res = load_dataset(argv[1], &edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = merge_sort(&edges, compare_edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  vec_deduplicate(&edges, compare_edges);
  printf("Deduplicated edges, new length is %lu.\n", edges.length);

  size_t vertex_count = 0;
  res = remap_ids(&edges, &vertex_count);
  if (res != RESULT_OK) {
    goto exit;
  }

  // Benchmark: the counting strategy owns everything from here on, including
  // any auxiliary structure it builds (e.g. the CSR matrix).
  CountArgs count_args = {
      .edges = &edges,
      .vertex_count = vertex_count,
  };

  Benchmark benchmark = {
      .name = "csr-by-id",
      .fn = count_triangles_csr,
      .args = &count_args,
  };

  BenchStats stats;
  res = bench_run(&benchmark, config, &stats);
  if (res != RESULT_OK) {
    goto exit;
  }

  bench_stats_print(&stats, benchmark.name);

exit:
  vec_drop(&edges);
  return (int)res;
}
