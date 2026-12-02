#include "vec.h"

#include <assert.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#include "result.h"
#include "sort.h"

static Result vec_reserve(Vec* vec, size_t capacity) {
  if (vec->capacity < capacity) {
    size_t new_capacity =
        capacity > vec->capacity * 2 ? capacity : vec->capacity * 2;

    void* new_memory = realloc(vec->values, vec->value_size * new_capacity);

    if (new_memory == nullptr) {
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
  vec->values = nullptr;
  return vec_reserve(vec, capacity);
}

void vec_drop(Vec* vec) {
  free(vec->values);
}

Result vec_push(Vec* vec, void* new_value) {
  assert(vec->capacity != 0);

  Result res = vec_reserve(vec, vec->length + 1);
  if (res != RESULT_OK) {
    return res;
  }

  vec->length++;
  memcpy(vec_at(vec, vec->length - 1), new_value, vec->value_size);

  return RESULT_OK;
}

void* vec_at(Vec* vec, size_t position) {
  assert(position < vec->length);
  return vec->values + (vec->value_size * position);
}

static void vec_deduplicate(Vec* vec, CompareFn compare) {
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
