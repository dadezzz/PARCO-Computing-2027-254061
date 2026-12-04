#ifndef COUNT_H
#define COUNT_H

#include <stddef.h>
#include <stdint.h>

#include "result.h"
#include "vec.h"

// Arguments passed to a counting strategy. `edges` is the canonical edge list
// produced by the data preparation phase (loaded, deduplicated and with vertex
// ids remapped to a dense range) and `vertex_count` is the number of distinct
// vertices.
typedef struct {
  Vec* edges;
  size_t vertex_count;
} CountArgs;

// Baseline strategy: build a CSR matrix ordered by vertex id and count
// triangles by intersecting the adjacency lists of the endpoints of every edge.
Result count_triangles_csr(void* args, uint32_t* triangles);

#endif
