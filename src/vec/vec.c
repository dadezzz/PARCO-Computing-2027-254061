#include "vec.h"

#include <assert.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../compare.h"
#include "../macros.h"
#include "../result.h"

Result vec_reserve(Vec* vec, size_t capacity) {
  assert(capacity != 0);

  if (vec->capacity < capacity) {
    size_t new_capacity =
        capacity > vec->capacity * 2 ? capacity : vec->capacity * 2;

    void* new_memory = realloc(vec->values, vec->value_size * new_capacity);
    if (new_memory == NULL) {
      return RESULT_VEC_OUT_OF_MEMORY;
    }

    vec->capacity = new_capacity;
    vec->values = new_memory;
  }

  return RESULT_OK;
}

Result vec_init(Vec* vec, size_t value_size, size_t capacity) {
  vec->value_size = value_size;
  vec->capacity = 0;
  vec->length = 0;
  vec->values = NULL;

  return vec_reserve(vec, capacity > 0 ? capacity : 1);
}

void vec_drop(Vec* vec) {
  free(vec->values);
}

Result vec_push(Vec* vec, void* new_value) {
  assert(vec->capacity != 0);

  Result res = vec_reserve(vec, vec->length + 1);
  ON_ERROR(res, return res);

  vec->length++;
  memcpy(vec_at(vec, vec->length - 1), new_value, vec->value_size);

  return RESULT_OK;
}

inline void* vec_at(Vec* vec, size_t position) {
  assert(position < vec->length);
  return vec->values + (vec->value_size * position);
}

void vec_slice_init(Vec* vec, Vec* slice, size_t start, size_t end) {
  assert(end <= vec->length);
  slice->capacity = 0;
  slice->length = end - start;
  slice->value_size = vec->value_size;
  slice->values = slice->length != 0 ? vec_at(vec, start) : NULL;
}

void vec_deduplicate(Vec* vec, CompareFn compare) {
  if (vec->length == 0) {
    return;
  }

  size_t last_i = 0;

  for (size_t i = 0; i < vec->length; i++) {
    void* current_v = vec_at(vec, i);

    if (compare(vec_at(vec, last_i), current_v) != 0) {
      last_i++;
      memcpy(vec_at(vec, last_i), current_v, vec->value_size);
    }
  }

  vec->length = last_i + 1;
}

int vec_find(Vec* vec, size_t* idx, CompareFn compare, void* compare_arg0) {
  size_t start = 0;
  size_t end = vec->length;

  while (1) {
    size_t length = end - start;
    *idx = start + (length / 2);

    if (length == 0) {
      return 0;
    }

    switch (compare(compare_arg0, vec_at(vec, *idx))) {
      case -1: {
        end = *idx;
        break;
      }
      case 0: {
        return 1;
      }
      case 1: {
        start = *idx + 1;
        break;
      }
      default: {
        assert(0);
      }
    }
  }
}
