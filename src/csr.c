#include "csr.h"

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "compare.h"
#include "edge.h"
#include "result.h"
#include "vec.h"

Result csr_adjacency_init(CSRMatrix* csr, Vec* edges, size_t vertex_count) {
  Result res = RESULT_OK;

  res = vec_init(&csr->rows, sizeof(uint32_t), vertex_count + 1);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = vec_init(&csr->cols, sizeof(uint32_t), edges->length);
  if (res != RESULT_OK) {
    goto exit;
  }

  uint32_t zero = 0;
  for (size_t row = 0; row <= vertex_count; row++) {
    (void)vec_push(&csr->rows, &zero);
  }

  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    uint32_t* row_count = vec_at(&csr->rows, (size_t)edge->a + 1);
    (*row_count)++;

    // edge->b is already deduplicated.
    res = vec_push(&csr->cols, &edge->b);
    if (res != RESULT_OK) {
      goto exit;
    }
  }

  for (size_t row = 1; row < csr->rows.length; row++) {
    uint32_t* row_start = vec_at(&csr->rows, row - 1);
    uint32_t* row_end = vec_at(&csr->rows, row);
    *row_end += *row_start;
  }

  printf("Built CSR matrix.\n");
  printf("Length of col index is %lu.\n", csr->cols.length);
  printf("Length of row index is %lu.\n", csr->rows.length);

exit:
  return res;
}

void csr_drop(CSRMatrix* csr) {
  vec_drop(&csr->rows);
  vec_drop(&csr->cols);
}

void csr_row_slice(CSRMatrix* csr, Vec* slice, size_t row) {
  auto row_start = *(uint32_t*)vec_at(&csr->rows, row);
  auto row_end = *(uint32_t*)vec_at(&csr->rows, row + 1);
  vec_slice_init(&csr->cols, slice, row_start, row_end);
}

bool csr_at(CSRMatrix* csr, size_t row, size_t col) {
  Vec row_slice;
  csr_row_slice(csr, &row_slice, row);

  size_t i;
  uint32_t target = (uint32_t)col;
  return vec_find(&row_slice, &i, compare_ids, &target);
}
