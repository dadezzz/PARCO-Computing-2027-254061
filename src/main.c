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
#include "stats.h"
#include "vec/sort.h"
#include "vec/vec.h"

#ifndef WARMUP_RUNS
#define WARMUP_RUNS 1
#endif

#ifndef MEASURED_RUNS
#define MEASURED_RUNS 5
#endif

#define TOTAL_RUNS (WARMUP_RUNS + MEASURED_RUNS)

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

  res = vec_sort(&map, compare_ids);
  if (res != RESULT_OK) {
    goto exit;
  }

  vec_deduplicate(&map, compare_ids);
  *vertex_count = map.length;

#pragma omp parallel for schedule(static)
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

static Result remap_ids_by_degree(Vec* edges, size_t vertex_count) {
  Vec v_ranks;
  Result res = vec_init(&v_ranks, sizeof(Edge), vertex_count);
  if (res != RESULT_OK) {
    goto exit;
  }

  v_ranks.length = vertex_count;

#pragma omp parallel for schedule(static)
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
  res = vec_sort(&v_ranks, compare_vertex_rank);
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
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < map.length; i++) {
    Edge* v_rank = vec_at(&v_ranks, i);
    uint32_t* v_id = vec_at(&map, v_rank->a);
    *v_id = (uint32_t)i;
  }

#pragma omp parallel for schedule(static)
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

typedef struct {
  Vec edges;
  size_t vertex_count;
} RemapIdsByDegreeWrapperArgs;

static Result remap_ids_by_degree_wrapper(void* _args, void* result) {
  RemapIdsByDegreeWrapperArgs* args = _args;
  Result res = remap_ids_by_degree(&args->edges, args->vertex_count);

  // Edges arg is modified in place, we then copy it to result to integrate with
  // the benchmark harness.
  memcpy(result, &args->edges, sizeof(Vec));

  return res;
}

static Result remap_ids_by_degree_benchmark(Vec* edges, size_t vertex_count) {
  Vec benchmark_args;
  Result res = vec_init(&benchmark_args, sizeof(RemapIdsByDegreeWrapperArgs),
                        TOTAL_RUNS);
  if (res != RESULT_OK) {
    goto args_error;
  }
  // Copy the vec to each function call since it is modified in place.
  benchmark_args.length = TOTAL_RUNS;
  for (size_t i = 0; i < benchmark_args.length; i++) {
    RemapIdsByDegreeWrapperArgs* args = vec_at(&benchmark_args, i);
    res = vec_init(&args->edges, edges->value_size, edges->length);
    args->edges.length = edges->length;
    memcpy(args->edges.values, edges->values,
           edges->length * edges->value_size);
    args->vertex_count = vertex_count;
  }

  Vec benchmark_results;
  res = vec_init(&benchmark_results, sizeof(Vec), TOTAL_RUNS);
  if (res != RESULT_OK) {
    goto results_error;
  }

  Benchmark benchmark = {
      .name = "remap_ids_by_degree",
      .bench_fn = remap_ids_by_degree_wrapper,
      .compare_fn = NULL,
      .args = &benchmark_args,
      .results = &benchmark_results,
      .warmup_runs = WARMUP_RUNS,
      .measured_runs = MEASURED_RUNS,
  };

  BenchStats benchmark_stats;
  res = bench_run(&benchmark, &benchmark_stats);
  if (res != RESULT_OK) {
    goto run_error;
  }

  bench_stats_print(&benchmark_stats);

  Vec* new_edges = bench_get_result(&benchmark);
  vec_drop(edges);
  memcpy(edges, new_edges, sizeof(Vec));

run_error:
results_error:
  vec_drop(&benchmark_results);
args_error:
  // Start from one since the first result is copied into edges.
  for (size_t i = 1; i < benchmark_args.length; i++) {
    vec_drop(vec_at(&benchmark_args, i));
  }
  vec_drop(&benchmark_args);
  return res;
}

static Result count_triangles_benchmark(CSR* csr, uint64_t* triangles) {
  Vec benchmark_args;
  Result res = vec_init(&benchmark_args, sizeof(CSR*), TOTAL_RUNS);
  if (res != RESULT_OK) {
    goto args_error;
  }
  // Simply give a pointer to the same CSR matrix.
  benchmark_args.length = TOTAL_RUNS;
  for (size_t i = 0; i < benchmark_args.length; i++) {
    CSR** csr_arg = vec_at(&benchmark_args, i);
    *csr_arg = csr;
  }

  Vec benchmark_results;
  res = vec_init(&benchmark_results, sizeof(triangles), TOTAL_RUNS);
  if (res != RESULT_OK) {
    goto results_error;
  }

  Benchmark benchmark = {
      .name = "count_triangles",
      .bench_fn = count_triangles,
      .compare_fn = compare_triangles_count,
      .args = &benchmark_args,
      .results = &benchmark_results,
      .warmup_runs = WARMUP_RUNS,
      .measured_runs = MEASURED_RUNS,
  };

  BenchStats benchmark_stats;
  res = bench_run(&benchmark, &benchmark_stats);
  if (res != RESULT_OK) {
    goto run_error;
  }

  bench_stats_print(&benchmark_stats);

  *triangles = *(uint64_t*)bench_get_result(&benchmark);

run_error:
results_error:
  vec_drop(&benchmark_results);
args_error:
  vec_drop(&benchmark_args);
  return res;
}

int main(int argc, char* argv[]) {
  if (argc != 2) {
    fprintf(stderr, "Usage: counter <DATASET_PATH>\n");
    return RESULT_INVALID_ARGS;
  }

  Vec edges;

  Result res = vec_init(&edges, sizeof(Edge), 1);
  if (res != RESULT_OK) {
    goto edges_error;
  }

  res = load_dataset(argv[1], &edges);
  if (res != RESULT_OK) {
    goto edges_error;
  }

  // Sort edges to make vec_deduplicate work.
  res = vec_sort(&edges, compare_edges);
  if (res != RESULT_OK) {
    goto edges_error;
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
    goto edges_error;
  }

  // Sort the vec again to correctly build the CSR.
  res = vec_sort(&edges, compare_edges);
  if (res != RESULT_OK) {
    goto edges_error;
  }

  res = remap_ids_by_degree_benchmark(&edges, vertex_count);
  if (res != RESULT_OK) {
    goto edges_error;
  }

  CSR csr;
  res = csr_init(&csr, &edges, vertex_count);
  if (res != RESULT_OK) {
    goto csr_error;
  }

  uint64_t triangles = 0;
  res = count_triangles_benchmark(&csr, &triangles);
  if (res != RESULT_OK) {
    goto count_error;
  }

  res = stats_print(&edges, vertex_count, &csr, triangles);

count_error:
csr_error:
  csr_drop(&csr);
edges_error:
  vec_drop(&edges);
  return (int)res;
}
