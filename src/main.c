#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bench.h"
#include "compare.h"
#include "count.h"
#include "csr.h"
#include "dataset.h"
#include "edge.h"
#include "result.h"
#include "sort.h"
#include "vec.h"

#define DEFAULT_WARMUP_RUNS 1
#define DEFAULT_MEASURED_RUNS 5

static Result remap_ids_without_spaces(Vec* edges, size_t* vertex_count) {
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
    int found;

    found = vec_find(&map, &new_idx, compare_ids, &edge->a);
    assert(found);
    edge->a = (uint32_t)new_idx;

    found = vec_find(&map, &new_idx, compare_ids, &edge->b);
    assert(found);
    edge->b = (uint32_t)new_idx;
  }

  printf("Remapped vertex ids, new max value is %lu.\n", map.length);

exit:
  vec_drop(&map);
  return res;
}

static Result remap_ids_by_rank(Vec* edges, size_t vertex_count) {
  Vec v_ranks;
  Result res = vec_init(&v_ranks, sizeof(Edge), vertex_count);
  if (res != RESULT_OK) {
    goto exit;
  }

  v_ranks.length = vertex_count;

#pragma omp parallel for
  for (size_t i = 0; i < v_ranks.length; i++) {
    Edge* v_rank = vec_at(&v_ranks, i);
    // The a number stores the vertex id to allow mapping after reordering.
    v_rank->a = (uint32_t)i;
    // The b number stores the vertex degree to compare in merge sort.
    v_rank->b = 0;
  }

  // For each vertex id, augment its degree each time it is found connected to
  // another vertex.
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);

    Edge* vertex_a_degree = vec_at(&v_ranks, edge->a);
    vertex_a_degree->b++;

    Edge* vertex_b_degree = vec_at(&v_ranks, edge->b);
    vertex_b_degree->b++;
  }

  // Order by rank ascending.
  res = merge_sort(&v_ranks, compare_vertex_rank);
  if (res != RESULT_OK) {
    goto exit;
  }

  Vec map;
  res = vec_init(&map, sizeof(uint32_t), vertex_count);
  if (res != RESULT_OK) {
    goto exit_map;
  }

  map.length = vertex_count;

  // Assign an unique id in order of ascending rank.
  // Vertices with low rank get low id.
#pragma omp parallel for
  for (size_t i = 0; i < map.length; i++) {
    Edge* v_rank = vec_at(&v_ranks, i);
    uint32_t* v_id = vec_at(&map, v_rank->a);
    *v_id = (uint32_t)i;
  }

#pragma omp parallel for
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    edge->a = *(uint32_t*)vec_at(&map, edge->a);
    edge->b = *(uint32_t*)vec_at(&map, edge->b);

    // Orient edges from lower ranked to higher ranked.
    if (edge->a > edge->b) {
      uint32_t tmp = edge->a;
      edge->a = edge->b;
      edge->b = tmp;
    }
  }

exit_map:
  vec_drop(&map);
exit:
  vec_drop(&v_ranks);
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

  res = load_dataset(argv[1], &edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  // Sort edges to make vec_deduplicate work.
  res = merge_sort(&edges, compare_edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  // Remove duplicate edges, especially in directed graphs, load_dataset() would
  // make a->b == b->a orienting by vertex id, here we must keep only one.
  vec_deduplicate(&edges, compare_edges);
  printf("Deduplicated edges, new length is %lu.\n", edges.length);

  size_t vertex_count;
  // Remove spaces in vertex ids, i.e. if vertex ids are 1,2,5 they become
  // 1,2,3.
  res = remap_ids_without_spaces(&edges, &vertex_count);
  if (res != RESULT_OK) {
    goto exit;
  }

  // Assign to each vertex an id based on its ascending rank.
  res = remap_ids_by_rank(&edges, vertex_count);
  if (res != RESULT_OK) {
    goto exit;
  }

  // Sort the vec again to correctly build the CSR.
  res = merge_sort(&edges, compare_edges);
  if (res != RESULT_OK) {
    goto exit_csr;
  }

  CSRMatrix csr;
  res = csr_adjacency_init(&csr, &edges, vertex_count);
  if (res != RESULT_OK) {
    goto exit_csr;
  }

  CountArgs count_args = {.csr = &csr};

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

exit_csr:
  csr_drop(&csr);
exit:
  vec_drop(&edges);
  return (int)res;
}
