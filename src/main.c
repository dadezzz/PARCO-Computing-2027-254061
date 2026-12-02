#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "dataset.h"
#include "edge.h"
#include "result.h"
#include "sort.h"
#include "vec.h"

static int compare_edge_ids(const void* a, const void* b) {
  auto av = *(const uint32_t*)a;
  auto bv = *(const uint32_t*)b;

  if (av < bv) {
    return -1;
  }

  if (av > bv) {
    return 1;
  }

  return 0;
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

  printf("Loaded %lu wedges from dataset.\n", edges.length);

  Vec edges_map;
  res = vec_init(&edges_map, sizeof(uint32_t), 2 * edges.length);
  if (res != RESULT_OK) {
    goto exit;
  }

  for (size_t i = 0; i < edges.length; i++) {
    Edge* edge = vec_at(&edges, i);
    vec_push(&edges_map, &edge->a);
    vec_push(&edges_map, &edge->b);
  }

  merge_sort(&edges_map, &compare_edge_ids);
  vec_deduplicate(&edges_map, &compare_edge_ids);

  for (size_t i = 0; i < edges_map.length; i++) {
    auto v = *(uint32_t*)vec_at(&edges_map, i);
    printf("%u\n", v);
  }

  // Vec edges_dedup;
  // res = vec_init(&edges_dedup_compressed, sizeof(Edge), 1);
  // if (res != RESULT_OK) {
  //   goto exit;
  // }

  vec_drop(&edges_map);

  /*
   * TODO:
   * - deduplicate entries
   * - build csr matrix (entries are min_id to max_id)
   * - sort csr matrix (entries become max_deg to min_deg)
   * -
   */

exit:
  vec_drop(&edges);
  return (int)res;
}
