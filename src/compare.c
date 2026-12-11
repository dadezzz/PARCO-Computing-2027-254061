#include "compare.h"

#include <stdint.h>

#include "edge.h"

int compare_ids(const void* _v_1, const void* _v_2) {
  const uint32_t* v_1 = _v_1;
  const uint32_t* v_2 = _v_2;

  if (*v_1 < *v_2) {
    return -1;
  }

  if (*v_1 > *v_2) {
    return 1;
  }

  return 0;
}

int compare_edges(const void* _e_1, const void* _e_2) {
  const Edge* e_1 = _e_1;
  const Edge* e_2 = _e_2;

  int a_res = compare_ids(&e_1->a, &e_2->a);
  if (a_res != 0) {
    return a_res;
  }

  return compare_ids(&e_1->b, &e_2->b);
}

int compare_doubles(const void* _d_1, const void* _d_2) {
  const double* d_1 = _d_1;
  const double* d_2 = _d_2;

  if (*d_1 < *d_2) {
    return -1;
  }

  if (*d_1 > *d_2) {
    return 1;
  }

  return 0;
}
