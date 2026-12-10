#include "dataset.h"

#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "edge.h"
#include "macros.h"
#include "result.h"
#include "vec/vec.h"

#ifndef PARSE_LINES_SCHED_TYPE
#define PARSE_LINES_SCHED_TYPE static
#endif

static void parse_uint32_t(Vec* buf, uint32_t* value) {
  *value = 0;

  for (size_t i = 0; i < buf->length; i++) {
    char* digit = vec_at(buf, i);
    *value *= 10;
    *value += (uint32_t)(*digit - '0');
  }
}

static Result parse_line(Vec* line, Edge* edge) {
  Result res = RESULT_OK;

  Vec digits_a;
  res = vec_init(&digits_a, sizeof(char), 16);
  ON_ERROR(res, goto pre_digits_a_error)
  Vec digits_b;
  res = vec_init(&digits_b, sizeof(char), 16);
  ON_ERROR(res, goto pre_digits_b_error)

  int found_separator = 0;

  for (size_t i = 0; i < line->length; i++) {
    char* c = vec_at(line, i);

    if (*c >= '0' && *c <= '9') {
      if (found_separator) {
        res = vec_push(&digits_b, c);
      } else {
        res = vec_push(&digits_a, c);
      }

      ON_ERROR(res, goto error);
    } else {
      // Allow for separators of multiple characters. But not for trailing
      // characters after digit_b.
      if (digits_b.length > 0) {
        res = RESULT_DATASET_INVALID;
        goto error;
      }

      found_separator = 1;
    }
  }

  // Check that line isn't missing parts.
  if (digits_a.length == 0 || digits_b.length == 0) {
    res = RESULT_DATASET_INVALID;
    goto error;
  }

  parse_uint32_t(&digits_a, &edge->a);
  parse_uint32_t(&digits_b, &edge->b);

error:
  vec_drop(&digits_b);
pre_digits_b_error:
  vec_drop(&digits_a);
pre_digits_a_error:
  return res;
}

static Result parse_lines(Vec* lines, Vec* edges) {
  // Pre-allocate memory enough for all lines.
  Result res = vec_reserve(edges, lines->length);
  ON_ERROR(res, goto pre_statuses_error);

  // Stores the result from parsing each line to discard malformed lines.
  Vec statuses;
  res = vec_init(&statuses, sizeof(Result), lines->length);
  ON_ERROR(res, goto pre_statuses_error);

  edges->length = lines->length;
  statuses.length = lines->length;

  // Parse each line in parallel. Uses schedule static since work for each line
  // should be roughly equal.
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < lines->length; i++) {
    Vec* line = vec_at(lines, i);
    Edge* edge = vec_at(edges, i);
    Result* line_res = vec_at(&statuses, i);
    *line_res = parse_line(line, edge);
  }

  size_t malformed_count = 0;

  // Compact the vec removing the malformed/loops lines.
  for (size_t i = 0; i < lines->length; i++) {
    Result* line_res = vec_at(&statuses, i);
    switch (*line_res) {
      case RESULT_OK:
        memcpy(vec_at(edges, i - malformed_count), vec_at(edges, i),
               sizeof(Edge));
        break;
      case RESULT_DATASET_INVALID:
        malformed_count++;
        break;
      default:
        res = *line_res;
        goto error;
    }
  }

  edges->length -= malformed_count;
  STAT("dataset malformed lines", "%zu", malformed_count);

error:
  vec_drop(&statuses);
pre_statuses_error:
  return res;
}

static Result read_lines(FILE* file, Vec* lines) {
  Vec line_tmp;
  Result res = vec_init(&line_tmp, sizeof(char), 0);
  ON_ERROR(res, goto pre_line_tmp_error);

  while (1) {
    int c = getc(file);

    // If the last line in the file is empty it's ok.
    if ((c == EOF && line_tmp.length != 0) || c == '\n') {
      res = vec_push(lines, &line_tmp);
      ON_ERROR(res, goto error);

      res = vec_init(&line_tmp, sizeof(char), 0);
      ON_ERROR(res, goto pre_line_tmp_error);

      continue;
    }

    if (c == EOF) {
      break;
    }

    // Ignore the '\r' in CLRF line endings.
    if (c != '\r') {
      res = vec_push(&line_tmp, &c);
      ON_ERROR(res, goto error);
    }
  }

  STAT("dataset lines", "%zu", lines->length);

error:
  vec_drop(&line_tmp);
pre_line_tmp_error:
  return res;
}

Result load_dataset(char* dataset_path, Vec* edges) {
  Result res = RESULT_OK;

  FILE* file = fopen(dataset_path, "r");
  if (file == NULL) {
    res = RESULT_DATASET_NOT_OPENED;
    goto pre_file_error;
  }

  Vec lines;
  res = vec_init(&lines, sizeof(Vec), 0);
  ON_ERROR(res, goto pre_lines_error);

  TIMED("read_lines", res = read_lines(file, &lines));
  ON_ERROR(res, goto error);

  TIMED("parse_lines", res = parse_lines(&lines, edges));

error:
  for (size_t i = 0; i < lines.length; i++) {
    Vec* line = vec_at(&lines, i);
    vec_drop(line);
  }
  vec_drop(&lines);
pre_lines_error:
  fclose(file);
pre_file_error:
  return res;
}

void normalize_dataset(Vec* edges) {
  size_t loops_count = 0;

  for (size_t i = 0; i < edges->length; i++) {
    Edge* edge = vec_at(edges, i);

    if (edge->a == edge->b) {
      loops_count++;
      continue;
    }

    if (edge->a > edge->b) {
      uint32_t tmp = edge->a;
      edge->a = edge->b;
      edge->b = tmp;
    }

    if (loops_count > 0) {
      memcpy(vec_at(edges, i - loops_count), edge, sizeof(Edge));
    }
  }

  STAT("loop edges", "%zu", loops_count);
  edges->length -= loops_count;
}
