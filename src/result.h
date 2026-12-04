#ifndef RESULT_H
#define RESULT_H

__attribute__((warn_unused_result)) typedef enum {
  RESULT_OK,
  RESULT_DATASET_NOT_OPENED,
  RESULT_DATASET_INVALID,
  RESULT_DATASET_EDGE_LOOP,
  RESULT_VEC_OUT_OF_MEMORY,
} Result;

#endif
