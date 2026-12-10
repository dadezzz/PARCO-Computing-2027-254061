#include "csr.h"

#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "edge.h"
#include "macros.h"
#include "result.h"
#include "vec/vec.h"

Result csr_init(CSR* csr, Vec* edges, size_t vertex_count) {
  Result res = RESULT_OK;

  res = vec_init(&csr->rows, sizeof(uint32_t), vertex_count + 1);
  ON_ERROR(res, goto error)
  res = vec_init(&csr->cols, sizeof(uint32_t), edges->length);
  ON_ERROR(res, vec_drop(&csr->rows); goto error)

  csr->rows.length = vertex_count + 1;
  memset(csr->rows.values, 0, csr->rows.length * csr->rows.value_size);

  csr->cols.length = edges->length;
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    uint32_t* row_count = vec_at(&csr->rows, edge->a + 1);
    (*row_count)++;
    uint32_t* b = vec_at(&csr->cols, i);
    *b = edge->b;
  }

  for (size_t i = 1; i < csr->rows.length; i++) {
    uint32_t* row_start = vec_at(&csr->rows, i - 1);
    uint32_t* row_end = vec_at(&csr->rows, i);
    *row_end += *row_start;
  }

error:
  return res;
}

void csr_drop(CSR* csr) {
  vec_drop(&csr->rows);
  vec_drop(&csr->cols);
}

void csr_row_slice(CSR* csr, Vec* slice, size_t row) {
  uint32_t row_start = *(uint32_t*)vec_at(&csr->rows, row);
  uint32_t row_end = *(uint32_t*)vec_at(&csr->rows, row + 1);
  vec_slice_init(&csr->cols, slice, row_start, row_end);
}
