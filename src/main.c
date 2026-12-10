#include <assert.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "compare.h"
#include "count.h"
#include "csr.h"
#include "dataset.h"
#include "edge.h"
#include "macros.h"
#include "result.h"
#include "vec/sort.h"
#include "vec/vec.h"

static Result remap_ids_without_spaces(Vec* edges, size_t* vertex_count) {
  *vertex_count = 0;

  Vec map;
  Result res = vec_init(&map, sizeof(uint32_t), 2 * edges->length);
  ON_ERROR(res, goto pre_map_error);

  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    // Allocation cannot fail since we already reserved capacity.
    (void)vec_push(&map, &edge->a);
    (void)vec_push(&map, &edge->b);
  }

  res = vec_sort(&map, compare_ids);
  ON_ERROR(res, goto error);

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

error:
  vec_drop(&map);
pre_map_error:
  return res;
}

static void calculate_vertex_degrees(Vec* edges,
                                     Vec* v_and_dvs,
                                     size_t vertex_count) {
  v_and_dvs->length = vertex_count;

  for (size_t i = 0; i < v_and_dvs->length; i++) {
    Edge* v_rank = vec_at(v_and_dvs, i);
    // The a number stores the vertex id to allow mapping after reordering.
    v_rank->a = (uint32_t)i;
    // The b number stores the vertex degree to compare in merge sort.
    v_rank->b = 0;
  }

  // For each vertex id, augment its degree each time it is found connected to
  // another vertex.
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);

    Edge* vertex_a_degree = vec_at(v_and_dvs, edge->a);
    vertex_a_degree->b++;
    Edge* vertex_b_degree = vec_at(v_and_dvs, edge->b);
    vertex_b_degree->b++;
  }
}

static Result remap_ids_by_degree(Vec* edges,
                                  Vec* v_and_dvs,
                                  size_t vertex_count) {
  Vec map;
  Result res = vec_init(&map, sizeof(uint32_t), vertex_count);
  ON_ERROR(res, goto pre_map_error);
  map.length = vertex_count;

  // Assign an unique id in order of ascending rank.
  // Vertices with low rank get low id.
  // #pragma omp parallel for schedule(static)
  for (size_t new_id = 0; new_id < map.length; new_id++) {
    Edge* v_and_dv = vec_at(v_and_dvs, new_id);
    uint32_t* old_id = vec_at(&map, v_and_dv->a);
    *old_id = (uint32_t)new_id;
  }

#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    edge->a = *(uint32_t*)vec_at(&map, edge->a);
    edge->b = *(uint32_t*)vec_at(&map, edge->b);

#ifdef ORIENT_BY_DEGREE_DESCENDING
    if (edge->a < edge->b) {
#else
    // Orient edges from lower ranked to higher ranked.
    if (edge->a > edge->b) {
#endif
      uint32_t tmp = edge->a;
      edge->a = edge->b;
      edge->b = tmp;
    }
  }

  vec_drop(&map);
pre_map_error:
  return res;
}

static void print_binary_config(void) {
  STAT("threads", "%d", omp_get_max_threads());
  STAT("procs", "%d", omp_get_num_procs());

#ifdef _OPENMP
  STAT("openmp", "%d", 1);
  omp_sched_t sched_kind;
  int sched_chunk;
  omp_get_schedule(&sched_kind, &sched_chunk);
  STAT("omp schedule kind", "%d",
       (int)sched_kind);  // 1 static, 2 dynamic, 3 guided
  STAT("omp schedule chunk", "%d", sched_chunk);
#else
  STAT("openmp", "%d", 0);
#endif

#ifdef ORIENT_BY_DEGREE
  STAT("orient_by_degree", "%d", 1);
#ifdef ORIENT_BY_DEGREE_DESCENDING
  STAT("orient_by_degree_order", "%s", "descending");
#else
  STAT("orient_by_degree_order", "%s", "ascending");
#endif
#else
  STAT("orient_by_degree", "%d", 0);
#endif
}

int main(int argc, char* argv[]) {
  if (argc != 2) {
    fprintf(stderr, "Usage: counter <DATASET_PATH>\n");
    return RESULT_INVALID_ARGS;
  }

  // Everything from here to the CSR is preprocessing: it is reported on its own
  // so that it can be separated from the counting kernel.
  double preprocess_t0 = omp_get_wtime();

  Vec edges;
  Result res = vec_init(&edges, sizeof(Edge), 0);
  ON_ERROR(res, goto pre_edges_error);

  res = load_dataset(argv[1], &edges);
  ON_ERROR(res, goto pre_csr_error);

  // Remove loops and orient edges by (min, max).
  TIMED("normalize_dataset", normalize_dataset(&edges));

  // Sort edges to make vec_deduplicate work.
  TIMED("vec_sort by id", res = vec_sort(&edges, compare_edges));
  ON_ERROR(res, goto pre_csr_error);

  // Remove duplicate edges, especially in directed graphs, load_dataset() would
  // make a->b == b->a orienting by vertex id, here we must keep only one.
  TIMED("vec_deduplicate", vec_deduplicate(&edges, compare_edges));
  STAT("|E|", "%zu", edges.length)

  size_t vertex_count;
  // Remove spaces in vertex ids, i.e. if vertex ids are 1,2,5 they become
  // 1,2,3.
  TIMED("remap_ids_without_spaces",
        res = remap_ids_without_spaces(&edges, &vertex_count));
  ON_ERROR(res, goto pre_csr_error);
  STAT("|V|", "%zu", vertex_count)

  Vec v_and_dvs;
  res = vec_init(&v_and_dvs, sizeof(Edge), vertex_count);
  ON_ERROR(res, goto pre_v_and_dvs_error);
  TIMED("calculate_vertex_degrees",
        calculate_vertex_degrees(&edges, &v_and_dvs, vertex_count));

#ifdef ORIENT_BY_DEGREE
  // Order by degree ascending.
  TIMED("vec_sort v_and_dvs", res = vec_sort(&v_and_dvs, compare_vertex_rank));
  ON_ERROR(res, goto pre_csr_error);

  TIMED("remap_ids_by_degree",
        res = remap_ids_by_degree(&edges, &v_and_dvs, vertex_count));
  ON_ERROR(res, goto pre_csr_error);

  TIMED("vec_sort by degree", res = vec_sort(&edges, compare_edges));
  ON_ERROR(res, goto pre_csr_error);
#endif

  CSR csr;
  TIMED("csr_init", res = csr_init(&csr, &edges, vertex_count));
  ON_ERROR(res, goto pre_csr_error);

  STAT("timed preprocess", "%.3f", (omp_get_wtime() - preprocess_t0) * 1e3);

  uint64_t triangles;
  TIMED("count_triangles", triangles = count_triangles(&csr));
  STAT("T(G)", "%lu", triangles);

  uint64_t degree_sum = 0;
  uint64_t degree_max = 0;
  uint64_t out_sum = 0;
  uint64_t out_max = 0;
  double degree_squared = 0.0;
  double work = 0.0;

  for (size_t v = 0; v < vertex_count; v++) {
    Edge* v_and_dv = vec_at(&v_and_dvs, v);
    uint32_t d = v_and_dv->b;

    // The CSR stores only out-edges, so the row length is the oriented
    // out-degree d+(v).
    uint32_t* row_start = vec_at(&csr.rows, v);
    uint32_t* row_end = vec_at(&csr.rows, v + 1);
    uint32_t out = *row_end - *row_start;

    degree_sum += d;
    out_sum += out;

    if (d > degree_max) {
      degree_max = d;
    }

    if (out > out_max) {
      out_max = out;
    }

    degree_squared += (double)d * (double)d;
    // Each merge step of the kernel scans one element of N+(u) or of the list
    // of one of its out-neighbours, hence the cost of row u is proportional to
    // d+(u) + sum over v in N+(u) of d+(v).
    work += (double)out * (double)d;
  }

  STAT("d(v) max", "%lu", degree_max);
  STAT("d(v) mean", "%.2f",
       vertex_count > 0 ? (double)degree_sum / (double)vertex_count : 0);
  STAT("d(v) rms", "%.2f",
       vertex_count > 0 ? sqrt(degree_squared / (double)vertex_count) : 0);
  STAT("d+(v) max", "%lu", out_max);
  STAT("d+(v) mean", "%.2f", (double)out_sum / (double)vertex_count);
  STAT("sqrt(2 |E|)", "%.0f", sqrt(2 * (double)edges.length));
  STAT("sum d+(v) d(v)", "%.0f", work);

  print_binary_config();

  csr_drop(&csr);
pre_csr_error:
  vec_drop(&v_and_dvs);
pre_v_and_dvs_error:
  vec_drop(&edges);
pre_edges_error:
  return (int)res;
}
