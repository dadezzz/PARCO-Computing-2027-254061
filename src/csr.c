#include "csr.h"

#include <stddef.h>
#include <stdint.h>
#include <string.h>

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

  csr->rows.length = vertex_count;
  memset(csr->rows.values, 0, csr->rows.length * csr->rows.value_size);

  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    uint32_t* row_count = vec_at(&csr->rows, edge->a + 1);
    (*row_count)++;

    // Assuming edge->b is already deduplicated.
    res = vec_push(&csr->cols, &edge->b);
    if (res != RESULT_OK) {
      goto exit;
    }
  }

  for (size_t i = 1; i < csr->rows.length; i++) {
    uint32_t* row_start = vec_at(&csr->rows, i - 1);
    uint32_t* row_end = vec_at(&csr->rows, i);
    *row_end += *row_start;
  }

exit:
  return res;
}

void csr_drop(CSRMatrix* csr) {
  vec_drop(&csr->rows);
  vec_drop(&csr->cols);
}

void csr_row_slice(CSRMatrix* csr, Vec* slice, size_t row) {
  uint32_t row_start = *(uint32_t*)vec_at(&csr->rows, row);
  uint32_t row_end = *(uint32_t*)vec_at(&csr->rows, row + 1);
  vec_slice_init(&csr->cols, slice, row_start, row_end);
}
