#include "compare.h"

#include <stdint.h>

#include "edge.h"

int compare_ids(const void* a, const void* b) {
  uint32_t av = *(const uint32_t*)a;
  uint32_t bv = *(const uint32_t*)b;

  if (av < bv) {
    return -1;
  }

  if (av > bv) {
    return 1;
  }

  return 0;
}

int compare_edges(const void* a, const void* b) {
  Edge av = *(const Edge*)a;
  Edge bv = *(const Edge*)b;

  if (av.a < bv.a) {
    return -1;
  }

  if (av.a > bv.a) {
    return 1;
  }

  if (av.b < bv.b) {
    return -1;
  }

  if (av.b > bv.b) {
    return 1;
  }

  return 0;
}

int compare_doubles(const void* a, const void* b) {
  double av = *(const double*)a;
  double bv = *(const double*)b;

  if (av < bv) {
    return -1;
  }

  if (av > bv) {
    return 1;
  }

  return 0;
}

int compare_vertex_rank(const void* a, const void* b) {
  Edge av = *(const Edge*)a;
  Edge bv = *(const Edge*)b;

  if (av.b < bv.b) {
    return -1;
  }

  if (av.b > bv.b) {
    return 1;
  }

  if (av.a < bv.a) {
    return -1;
  }

  if (av.a > bv.a) {
    return 1;
  }

  return 0;
}

int compare_triangles_count(const void* a, const void* b) {
  uint64_t aa = *(const uint64_t*)a;
  uint64_t bb = *(const uint64_t*)b;
  return aa == bb ? 0 : 1;
}