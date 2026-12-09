#ifndef CSR_H
#define CSR_H

#include <stddef.h>

#include "vec/vec.h"

typedef struct {
  Vec cols;
  Vec rows;
} CSR;

Result csr_init(CSR* csr, Vec* edges, size_t vertex_count);
void csr_drop(CSR* csr);
void csr_row_slice(CSR* csr, Vec* slice, size_t row);

#endif
