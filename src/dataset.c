#include "dataset.h"

#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "edge.h"
#include "result.h"
#include "vec.h"

static Result parse_uint32_t(Vec* buf, uint32_t* value) {
  assert(buf->length > 0);

  *value = 0;

  for (size_t i = 0; i < buf->length; i++) {
    char c = *(char*)vec_at(buf, i);

    // Shouldn't happen because load_dataset already filters digits.
    assert(c >= '0' && c <= '9');

    *value *= 10;
    *value += (uint32_t)(c - '0');
  }

  return RESULT_OK;
}

static Result parse_line(Vec* line, Edge* edge) {
  Result res = RESULT_OK;

  Vec vertex_a_digits;
  vec_init(&vertex_a_digits, sizeof(char), 1);
  Vec vertex_b_digits;
  vec_init(&vertex_b_digits, sizeof(char), 1);

  bool found_separator = false;

  for (size_t i = 0; i < line->length; i++) {
    char c = *(char*)vec_at(line, i);

    if (c >= '0' && c <= '9') {
      if (found_separator) {
        res = vec_push(&vertex_b_digits, &c);
      } else {
        res = vec_push(&vertex_a_digits, &c);
      }

      if (res != RESULT_OK) {
        goto exit;
      }
    } else {
      if (found_separator) {
        res = RESULT_DATASET_INVALID;
        goto exit;
      } else {
        found_separator = true;
      }
    }
  }

  if (vertex_a_digits.length == 0 || !found_separator ||
      vertex_b_digits.length == 0) {
    res = RESULT_DATASET_INVALID;
    goto exit;
  }

  res = parse_uint32_t(&vertex_a_digits, &edge->a);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = parse_uint32_t(&vertex_b_digits, &edge->b);

exit:
  vec_drop(&vertex_a_digits);
  vec_drop(&vertex_b_digits);
  return res;
}

static Result normalize_and_push_edge(Vec* edges, Edge* edge) {
  // Invert edges order.
  if (edge->a > edge->b) {
    auto tmp = edge->a;
    edge->a = edge->b;
    edge->b = tmp;
  }

  if (edge->a == edge->b) {
    return RESULT_DATASET_EDGE_LOOP;
  }

  vec_push(edges, edge);
  return RESULT_OK;
}

Result load_dataset(char* datasetPath,
                    DatasetFormat datasetFormat,
                    Vec* edges) {
  FILE* file = fopen(datasetPath, "r");
  if (file == nullptr) {
    return RESULT_DATASET_NOT_OPENED;
  }

  // Skip header when file is a csv.
  bool skip_line = datasetFormat == DATASET_FORMAT_CSV;

  // Count looping edges, where edge.a == edge.b.
  auto loop_counter = 0;
  // Count malformed lines.
  auto malformed_counter = 0;

  Edge edge;

  Vec line;
  vec_init(&line, sizeof(char), 1);

  Result res = RESULT_OK;

  while (true) {
    char c = (char)getc(file);

    switch (c) {
      case EOF: {
        // File had final newline and that's ok.
        if (line.length == 0) {
          goto exit;
        }

        res = parse_line(&line, &edge);
        line.length = 0;

        if (res == RESULT_DATASET_INVALID) {
          res = RESULT_OK;
          malformed_counter++;
          goto exit;
        }

        res = normalize_and_push_edge(edges, &edge);

        if (res == RESULT_DATASET_EDGE_LOOP) {
          res = RESULT_OK;
          loop_counter++;
        }

        goto exit;
      }
      case '\n': {
        if (skip_line) {
          skip_line = false;
          continue;
        }

        res = parse_line(&line, &edge);
        line.length = 0;

        if (res == RESULT_DATASET_INVALID) {
          res = RESULT_OK;
          malformed_counter++;
          continue;
        }

        res = normalize_and_push_edge(edges, &edge);

        if (res == RESULT_DATASET_EDGE_LOOP) {
          res = RESULT_OK;
          loop_counter++;
        }

        continue;
      }
      default: {
        if (!skip_line) {
          vec_push(&line, &c);
        }
      }
    }
  }

exit:
  printf("Skipped loading %d edges because they were loops.\n", loop_counter);
  printf("Skipped loading %d edges because they were malformed.\n",
         malformed_counter);

  vec_drop(&line);
  return res;
}
