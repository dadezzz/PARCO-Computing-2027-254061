#include "sort.h"

#include <string.h>

#include "result.h"
#include "vec.h"

#define MERGE_SORT_CUTOFF 10

static void merge_sorted(Vec* values,
                         Vec* tmp,
                         CompareFn compare,
                         size_t start,
                         size_t end) {
  size_t length = end - start;
  size_t half = start + (length / 2);

  size_t a = start;
  size_t b = half;
  for (size_t t = start; t < end; t++) {
    void* vt = vec_at(tmp, t);

    if (a == half) {
      memcpy(vt, vec_at(values, b), values->value_size);
      b++;
      continue;
    }

    if (b == end) {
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
  memcpy(vec_at(values, start), vec_at(tmp, start),
         values->value_size * (end - start));
}

static void merge_sort_sequential(Vec* values,
                                  Vec* tmp,
                                  CompareFn compare,
                                  size_t start,
                                  size_t end) {
  size_t length = end - start;
  if (length < 2) {
    return;
  }

  size_t half = start + (length / 2);
  merge_sort_sequential(values, tmp, compare, start, half);
  merge_sort_sequential(values, tmp, compare, half, end);
  merge_sorted(values, tmp, compare, start, end);
}

static void merge_sort_parallel(Vec* values,
                                Vec* tmp,
                                CompareFn compare,
                                size_t start,
                                size_t end) {
  size_t length = end - start;
  if (length < MERGE_SORT_CUTOFF) {
    merge_sort_sequential(values, tmp, compare, start, end);
    return;
  }

  size_t half = start + (length / 2);

#pragma omp task
  merge_sort_parallel(values, tmp, compare, start, half);
  merge_sort_parallel(values, tmp, compare, half, end);
#pragma omp taskwait

  merge_sorted(values, tmp, compare, start, end);
}

Result merge_sort(Vec* values, CompareFn compare) {
  Vec tmp;
  Result res = vec_init(&tmp, values->value_size, values->length);
  if (res != RESULT_OK) {
    goto exit;
  }

  // Satisfy vec_at assertion.
  tmp.length = values->length;

#pragma omp parallel
#pragma omp single
  merge_sort_parallel(values, &tmp, compare, 0, values->length);

  memcpy(values->values, tmp.values, values->length * values->value_size);

exit:
  vec_drop(&tmp);
  return RESULT_OK;
}