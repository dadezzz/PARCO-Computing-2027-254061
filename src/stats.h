#ifndef STATS_H
#define STATS_H

#include <stddef.h>
#include <stdint.h>

#include "csr.h"
#include "result.h"
#include "vec/vec.h"

// Prints the structural statistics used in the report for the graph described
// by `edges` (the sorted, oriented edge list) and `csr` (the out-edge CSR built
// from it): the vertex and edge counts, the undirected degree distribution, the
// oriented out-degree distribution, the `sqrt(2 * |E|)` bound, the predicted
// work `sum_v d+(v) * d(v)` and the exact triangle count.
Result stats_print(Vec* edges,
                   size_t vertex_count,
                   CSR* csr,
                   uint64_t triangles);

#endif