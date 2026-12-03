#ifndef CSR_H
#define CSR_H

#include <stddef.h>

#include "vec.h"

typedef struct {
  Vec cols;
  Vec rows;
} CSRMatrix;

Result csr_adjacency_init(CSRMatrix* csr, Vec* edges);
void csr_drop(CSRMatrix* csr);
// Returns just whether an element is non-zero at that pos.
bool csr_at(CSRMatrix* csr, size_t row, size_t col);

#endif
