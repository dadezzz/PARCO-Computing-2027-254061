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

static Result remap_ids(Vec* edges) {
  Vec ids_map;
  Result res = vec_init(&ids_map, sizeof(uint32_t), 2 * edges->length);
  if (res != RESULT_OK) {
    goto exit;
  }

  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    // Allocation cannot fail since we already reserved capacity.
    (void)vec_push(&ids_map, &edge->a);
    (void)vec_push(&ids_map, &edge->b);
  }

  res = merge_sort(&ids_map, compare_ids);
  if (res != RESULT_OK) {
    goto exit;
  }

  vec_deduplicate(&ids_map, compare_ids);

#pragma omp parallel for
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);

    size_t new_idx;
    uint32_t search;
    bool found;

    search = edge->a;
    found = vec_find(&ids_map, &new_idx, compare_ids, &search);
    assert(found);
    edge->a = (uint32_t)new_idx;

    search = edge->b;
    found = vec_find(&ids_map, &new_idx, compare_ids, &search);
    assert(found);
    edge->b = (uint32_t)new_idx;
  }

exit:
  vec_drop(&ids_map);
  return res;
}

int main(int argc, char* argv[]) {
  if (argc != 3) {
    fprintf(stderr, "Usage: counter <DATASET_TYPE> <DATASET_PATH>\n");
    exit(1);
  }

  char* dataset_format_str = argv[1];
  DatasetFormat dataset_format;
  if (strcmp(dataset_format_str, "CSV") == 0) {
    dataset_format = DATASET_FORMAT_CSV;
  } else if (strcmp(dataset_format_str, "CSV_NO_HEADER") == 0) {
    dataset_format = DATASET_FORMAT_CSV_NO_HEADER;
  } else {
    fprintf(stderr, "Error: DATASET_TYPE must be one of CSV, CSV_NO_HEADER\n");
    exit(1);
  }

  Vec edges;
  Result res = vec_init(&edges, sizeof(Edge), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = load_dataset(argv[2], dataset_format, &edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  printf("Loaded %lu edges from dataset.\n", edges.length);

  res = merge_sort(&edges, compare_edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  vec_deduplicate(&edges, compare_edges);

  res = remap_ids(&edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = merge_sort(&edges, compare_edges);
  if (res != RESULT_OK) {
    goto exit;
  }

  CSRMatrix csr;
  res = csr_adjacency_init(&csr, &edges);
  if (res != RESULT_OK) {
    goto exit;
  }

exit:
  csr_drop(&csr);
  vec_drop(&edges);
  return (int)res;
}
