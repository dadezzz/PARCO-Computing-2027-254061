#ifndef CSR_H
#define CSR_H

#include <stddef.h>

#include "vec.h"

typedef struct {
  Vec cols;
  Vec rows;
} CSRMatrix;

Result csr_adjacency_init(CSRMatrix* csr, Vec* edges, size_t vertex_count);
void csr_drop(CSRMatrix* csr);
void csr_row_slice(CSRMatrix* csr, Vec* slice, size_t row);
// Returns just whether an element is non-zero at that pos.
bool csr_at(CSRMatrix* csr, size_t row, size_t col);

#endif
