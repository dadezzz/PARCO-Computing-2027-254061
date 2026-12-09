#ifndef VEC_VEC_H
#define VEC_VEC_H

#include <stddef.h>
#include <stdio.h>

#include "../compare.h"
#include "../result.h"

typedef struct {
  void* values;
  size_t value_size;
  // Capacity is set to 0 when the Vec is a slice and values shouldn't be
  // pushed to it.
  size_t capacity;
  size_t length;
} Vec;

Result vec_reserve(Vec* vec, size_t capacity);
Result vec_init(Vec* vec, size_t value_size, size_t capacity);
void vec_drop(Vec* vec);
Result vec_push(Vec* vec, void* new_value);
void* vec_at(Vec* vec, size_t position);
void vec_slice_init(Vec* vec, Vec* slice, size_t start, size_t end);

// Compare must return 0 to signal that values are duplicate.
void vec_deduplicate(Vec* vec, CompareFn compare);

// Return value of 0 indicates not found.
// The compare_arg0 value is passed as first argument of compare, the second
// argument is the value to compare.
int vec_find(Vec* vec, size_t* idx, CompareFn compare, void* compare_arg0);

#endif
