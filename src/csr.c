#include "csr.h"

#include <stddef.h>
#include <stdint.h>

#include "compare.h"
#include "edge.h"
#include "result.h"
#include "vec.h"

Result csr_adjacency_init(CSRMatrix* csr, Vec* edges) {
  Result res = RESULT_OK;

  res = vec_init(&csr->rows, sizeof(uint32_t), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = vec_init(&csr->cols, sizeof(uint32_t), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

  Edge* edge = vec_at(edges, 0);
  uint32_t last_row = edge->a;

  int non_zeros = 0;
  // Cannot fail, capacity already 1.
  (void)vec_push(&csr->rows, &non_zeros);

  for (size_t i = 0; i < edges->length; i++) {
    edge = vec_at(edges, i);

    if (last_row != edge->a) {
      res = vec_push(&csr->rows, &non_zeros);
      if (res != RESULT_OK) {
        goto exit;
      }

      last_row = edge->a;
    }

    // edge->b is already deduplicated.
    res = vec_push(&csr->cols, &edge->b);
    if (res != RESULT_OK) {
      goto exit;
    }

    non_zeros++;
  }

exit:
  return res;
}

void csr_drop(CSRMatrix* csr) {
  vec_drop(&csr->rows);
  vec_drop(&csr->cols);
}

bool csr_at(CSRMatrix* csr, size_t row, size_t col) {
  auto row_start = *(uint32_t*)vec_at(&csr->rows, row);
  auto row_end = *(uint32_t*)vec_at(&csr->rows, row + 1);
  Vec row_slice;
  vec_slice_init(&csr->cols, &row_slice, row_start, row_end);

  size_t i;
  printf("row_start %d\n", row_start);
  printf("row_end %d\n", row_end);
  bool res = vec_find(&row_slice, &i, compare_ids, &col);
  printf("i %d\n", (int)i);
  return res;
}
