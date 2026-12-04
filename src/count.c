#include "count.h"

#include <stddef.h>
#include <stdint.h>

#include "csr.h"
#include "result.h"
#include "vec.h"

// Counts triangles by intersecting the adjacency lists of the endpoints of
// every edge. Assumes the CSR matrix is ordered by vertex id.
static uint32_t count_csr_kernel(CSRMatrix* csr) {
  uint32_t triangles = 0;
  size_t rows = csr->rows.length - 1;

#pragma omp parallel for reduction(+ : triangles)
  for (size_t va = 0; va < rows; va++) {
    Vec va_ns;
    csr_row_slice(csr, &va_ns, va);

    for (size_t va_n_i = 0; va_n_i < va_ns.length; va_n_i++) {
      uint32_t vb = *(uint32_t*)vec_at(&va_ns, va_n_i);

      Vec vb_ns;
      csr_row_slice(csr, &vb_ns, vb);

      size_t c = 0;
      size_t d = 0;

      while (c < va_ns.length && d < vb_ns.length) {
        uint32_t ca = *(uint32_t*)vec_at(&va_ns, c);
        uint32_t cb = *(uint32_t*)vec_at(&vb_ns, d);

        if (ca < cb) {
          c++;
        } else if (ca > cb) {
          d++;
        } else {
          triangles++;
          c++;
          d++;
        }
      }
    }
  }

  return triangles;
}

Result count_triangles_csr(void* _args, uint32_t* triangles) {
  CountArgs* args = _args;

  CSRMatrix csr;
  Result res = csr_adjacency_init(&csr, args->edges, args->vertex_count);
  if (res != RESULT_OK) {
    goto exit;
  }

  *triangles = count_csr_kernel(&csr);

exit:
  csr_drop(&csr);
  return res;
}
