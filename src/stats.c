#include "stats.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "csr.h"
#include "edge.h"
#include "result.h"
#include "vec/vec.h"

// Formats a ratio avoiding a division by zero on an empty graph.
static double ratio(uint64_t sum, size_t count) {
  if (count == 0) {
    return 0.0;
  }

  return (double)sum / (double)count;
}

Result stats_print(Vec* edges,
                   size_t vertex_count,
                   CSR* csr,
                   uint64_t triangles) {
  Vec degrees;
  Result res = vec_init(&degrees, sizeof(uint32_t), vertex_count);
  if (res != RESULT_OK) {
    goto degrees_error;
  }
  degrees.length = vertex_count;
  memset(degrees.values, 0, degrees.length * degrees.value_size);

  // Undirected degree of every vertex: count it once per incident edge.
  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);
    uint32_t* degree_a = vec_at(&degrees, edge->a);
    (*degree_a)++;
    uint32_t* degree_b = vec_at(&degrees, edge->b);
    (*degree_b)++;
  }

  uint64_t degree_sum = 0;
  uint64_t degree_max = 0;
  uint64_t out_sum = 0;
  uint64_t out_max = 0;
  double degree_squared = 0.0;
  double work = 0.0;

  for (size_t v = 0; v < vertex_count; v++) {
    uint32_t d = *(uint32_t*)vec_at(&degrees, v);
    // The CSR stores only out-edges, so the row length is the oriented
    // out-degree d+(v).
    uint32_t row_start = *(uint32_t*)vec_at(&csr->rows, v);
    uint32_t row_end = *(uint32_t*)vec_at(&csr->rows, v + 1);
    uint32_t out = row_end - row_start;

    degree_sum += d;
    out_sum += out;

    if (d > degree_max) {
      degree_max = d;
    }

    if (out > out_max) {
      out_max = out;
    }

    degree_squared += (double)d * (double)d;
    // Each merge step of the kernel scans one element of N+(u) or of the list
    // of one of its out-neighbours, hence the cost of row u is proportional to
    // d+(u) + sum over v in N+(u) of d+(v).
    work += (double)out * (double)d;
  }

  printf("\nGraph statistics:\n");
  printf("  |V|:          %zu\n", vertex_count);
  printf("  |E|:          %zu\n", edges->length);
  printf("  triangles:    %llu\n", (unsigned long long)triangles);
  printf("  degree:       max %llu, mean %.2f, rms %.2f\n",
         (unsigned long long)degree_max, ratio(degree_sum, vertex_count),
         vertex_count > 0 ? sqrt(degree_squared / (double)vertex_count) : 0.0);
  printf("  out-degree:   max %llu, mean %.2f\n", (unsigned long long)out_max,
         ratio(out_sum, vertex_count));
  printf("  sqrt(2 |E|):  %.0f\n", sqrt(2.0 * (double)edges->length));
  printf("  work:         sum d+(v) d(v) = %.0f\n", work);

degrees_error:
  vec_drop(&degrees);
  return RESULT_OK;
}