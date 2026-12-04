#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "compare.h"
#include "csr.h"
#include "dataset.h"
#include "edge.h"
#include "result.h"
#include "sort.h"
#include "vec.h"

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
    bool found;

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

int main(int argc, char* argv[]) {
  if (argc != 2) {
    fprintf(stderr, "Usage: counter <DATASET_PATH>\n");
    exit(1);
  }

  Vec edges = {};
  CSRMatrix csr = {};

  Result res = vec_init(&edges, sizeof(Edge), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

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

  res = csr_adjacency_init(&csr, &edges, vertex_count);
  if (res != RESULT_OK) {
    goto exit;
  }

  auto triangles = 0;

#pragma omp parallel for reduction(+ : triangles)
  for (size_t va = 0; va < csr.rows.length - 1; va++) {
    Vec va_ns;
    csr_row_slice(&csr, &va_ns, va);

    for (size_t va_n_i = 0; va_n_i < va_ns.length; va_n_i++) {
      uint32_t vb = *(uint32_t*)vec_at(&va_ns, va_n_i);

      Vec vb_ns;
      csr_row_slice(&csr, &vb_ns, vb);

      size_t c = 0;
      size_t d = 0;

      while (c < va_ns.length && d < vb_ns.length) {
        uint32_t ca = *(uint32_t*)vec_at(&va_ns, c);
        uint32_t cb = *(uint32_t*)vec_at(&vb_ns, d);

        if (ca < cb) {
          c++;
        } else if (ca > cb) {
          d++;
        } else {
          triangles++;
          c++;
          d++;
        }
      }
    }
  }

  printf("The number of triangles is %d\n", triangles);

exit:
  csr_drop(&csr);
  vec_drop(&edges);
  return (int)res;
}
