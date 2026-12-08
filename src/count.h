#ifndef COUNT_H
#define COUNT_H

#include <stdint.h>

#include "csr.h"
#include "result.h"

// Arguments passed to a counting strategy. `edges` is the canonical edge list
// produced by the data preparation phase (loaded, deduplicated and with vertex
// ids remapped to a dense range) and `vertex_count` is the number of distinct
// vertices.
typedef struct {
  CSRMatrix* csr;
} CountArgs;

Result count_triangles_csr(void* args, uint32_t* triangles);

#endif
