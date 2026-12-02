#ifndef VEC_H
#define VEC_H

#include <stddef.h>
#include <stdio.h>

#include "result.h"
#include "utils.h"

typedef struct {
  void* values;
  size_t value_size;
  // Capacity is set to 0 when the Vec is a slice and values shouldn't be
  // pushed to it.
  size_t capacity;
  size_t length;
} Vec;

Result vec_init(Vec* vec, size_t value_size, size_t capacity);
void vec_drop(Vec* vec);
Result vec_push(Vec* vec, void* new_value);
void* vec_at(Vec* vec, size_t position);
void vec_deduplicate(Vec* vec, CompareFn compare);

#endif
