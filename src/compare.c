#include "compare.h"

#include <stdint.h>

#include "edge.h"

int compare_ids(const void* a, const void* b) {
  auto av = *(const uint32_t*)a;
  auto bv = *(const uint32_t*)b;

  if (av < bv) {
    return -1;
  }

  if (av > bv) {
    return 1;
  }

  return 0;
}

int compare_edges(const void* a, const void* b) {
  auto av = (const Edge*)a;
  auto bv = (const Edge*)b;

  if (av->a < bv->a) {
    return -1;
  }

  if (av->a > bv->a) {
    return 1;
  }

  if (av->b < bv->b) {
    return -1;
  }

  if (av->b > bv->b) {
    return 1;
  }

  return 0;
}
