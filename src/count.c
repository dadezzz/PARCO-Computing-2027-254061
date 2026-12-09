#include "count.h"

#include <stddef.h>
#include <stdint.h>

#include "csr.h"
#include "result.h"
#include "vec/vec.h"

#ifndef COUNT_TRIANGLES_SCHED_TYPE
#define COUNT_TRIANGLES_SCHED_TYPE static
#endif

// Counts triangles by intersecting the adjacency lists of the endpoints of
// every edge. Assumes the CSR matrix is ordered by vertex id.
static inline uint32_t count_triangles_kernel(CSR* csr) {
  uint32_t triangles = 0;
  size_t rows = csr->rows.length - 1;

#pragma omp parallel for schedule(COUNT_TRIANGLES_SCHED_TYPE) \
    reduction(+ : triangles)
  for (size_t v1 = 0; v1 < rows; v1++) {
    Vec v1_ngbs;
    csr_row_slice(csr, &v1_ngbs, v1);

    for (size_t v1_ngbs_i = 0; v1_ngbs_i < v1_ngbs.length; v1_ngbs_i++) {
      uint32_t vb = *(uint32_t*)vec_at(&v1_ngbs, v1_ngbs_i);

      Vec v2_ngbs;
      csr_row_slice(csr, &v2_ngbs, vb);

      size_t v1_merge_i = 0;
      size_t v2_merge_i = 0;

      while (v1_merge_i < v1_ngbs.length && v2_merge_i < v2_ngbs.length) {
        uint32_t ngb_of_v1 = *(uint32_t*)vec_at(&v1_ngbs, v1_merge_i);
        uint32_t ngb_of_v2 = *(uint32_t*)vec_at(&v2_ngbs, v2_merge_i);

        if (ngb_of_v1 < ngb_of_v2) {
          v1_merge_i++;
        } else if (ngb_of_v1 > ngb_of_v2) {
          v2_merge_i++;
        } else {
          triangles++;
          v1_merge_i++;
          v2_merge_i++;
        }
      }
    }
  }

  return triangles;
}

Result count_triangles(void* args, void* result) {
  CSR** csr = args;
  uint64_t* triangles = result;
  *triangles = count_triangles_kernel(*csr);
  return RESULT_OK;
}
