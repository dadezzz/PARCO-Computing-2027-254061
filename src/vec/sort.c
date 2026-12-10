#include "sort.h"

#include <string.h>

#include "../compare.h"
#include "../macros.h"
#include "../result.h"
#include "vec.h"

#ifndef PARALLEL_SORT_CUTOFF
#define PARALLEL_SORT_CUTOFF 64
#endif

static void merge_sorted(Vec* values, Vec* tmp, CompareFn compare) {
  size_t half = values->length / 2;

  size_t a = 0;
  size_t b = half;

  for (size_t t = 0; t < values->length; t++) {
    void* vt = vec_at(tmp, t);

    if (a == half) {
      memcpy(vt, vec_at(values, b), values->value_size);
      b++;
      continue;
    }

    if (b == values->length) {
      memcpy(vt, vec_at(values, a), values->value_size);
      a++;
      continue;
    }

    void* va = vec_at(values, a);
    void* vb = vec_at(values, b);

    // Take from the left run unless it is exhausted, or the right run is not
    // exhausted and holds the smaller element.
    if (compare(va, vb) < 0) {
      memcpy(vt, va, values->value_size);
      a++;
    } else {
      memcpy(vt, vb, values->value_size);
      b++;
    }
  }

  // The merged run lives in tmp, so copy it back into edges for the caller.
  memcpy(vec_at(values, 0), vec_at(tmp, 0),
         values->value_size * values->length);
}

static void merge_sort_sequential(Vec* values, Vec* tmp, CompareFn compare) {
  if (values->length < 2) {
    return;
  }

  size_t half = values->length / 2;

  Vec values0;
  vec_slice_init(values, &values0, 0, half);
  Vec values1;
  vec_slice_init(values, &values1, half, values->length);
  Vec tmp0;
  vec_slice_init(tmp, &tmp0, 0, half);
  Vec tmp1;
  vec_slice_init(tmp, &tmp1, half, tmp->length);

  merge_sort_sequential(&values0, &tmp0, compare);
  merge_sort_sequential(&values1, &tmp1, compare);
  merge_sorted(values, tmp, compare);
}

static void merge_sort_parallel(Vec* values, Vec* tmp, CompareFn compare) {
  if (values->length < PARALLEL_SORT_CUTOFF) {
    merge_sort_sequential(values, tmp, compare);
    return;
  }

  size_t half = values->length / 2;

  Vec values0;
  vec_slice_init(values, &values0, 0, half);
  Vec values1;
  vec_slice_init(values, &values1, half, values->length);
  Vec tmp0;
  vec_slice_init(tmp, &tmp0, 0, half);
  Vec tmp1;
  vec_slice_init(tmp, &tmp1, half, tmp->length);

#pragma omp task
  merge_sort_parallel(&values0, &tmp0, compare);
  merge_sort_parallel(&values1, &tmp1, compare);
#pragma omp taskwait

  merge_sorted(values, tmp, compare);
}

Result vec_sort(Vec* values, CompareFn compare) {
  Vec tmp;
  Result res = vec_init(&tmp, values->value_size, values->length);
  ON_ERROR(res, goto pre_tmp_error);

  // Satisfy vec_at assertion.
  tmp.length = values->length;

#pragma omp parallel
#pragma omp single
  merge_sort_parallel(values, &tmp, compare);

  vec_drop(&tmp);
pre_tmp_error:
  return res;
}