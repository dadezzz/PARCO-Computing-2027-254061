#include "dataset.h"

#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "edge.h"
#include "result.h"
#include "vec/vec.h"

#ifndef PARSE_LINES_SCHED_TYPE
#define PARSE_LINES_SCHED_TYPE static
#endif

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

  Vec digits_a;
  res = vec_init(&digits_a, sizeof(char), 2);
  if (res != RESULT_OK) {
    goto digits_a_error;
  }

  Vec digits_b;
  res = vec_init(&digits_b, sizeof(char), 2);
  if (res != RESULT_OK) {
    goto digits_b_error;
  }

  int found_separator = 0;

  for (size_t i = 0; i < line->length; i++) {
    char c = *(char*)vec_at(line, i);

    if (c >= '0' && c <= '9') {
      if (found_separator) {
        res = vec_push(&digits_b, &c);
      } else {
        res = vec_push(&digits_a, &c);
      }

      if (res != RESULT_OK) {
        goto parse_error;
      }
    } else {
      // Allow also for separators of multiple characters.
      if (found_separator && digits_b.length > 0) {
        res = RESULT_DATASET_INVALID;
        goto parse_error;
      } else {
        found_separator = 1;
      }
    }
  }

  if (digits_a.length == 0 || !found_separator || digits_b.length == 0) {
    res = RESULT_DATASET_INVALID;
    goto parse_error;
  }

  res = parse_uint32_t(&digits_a, &edge->a);
  if (res != RESULT_OK) {
    goto parse_error;
  }

  res = parse_uint32_t(&digits_b, &edge->b);

parse_error:
digits_b_error:
  vec_drop(&digits_b);
digits_a_error:
  vec_drop(&digits_a);
  return res;
}

static Result parse_lines(Vec* lines, Vec* edges) {
  // Pre-allocate memory enough for all lines.
  Result res = vec_reserve(edges, lines->length);
  if (res != RESULT_OK) {
    return res;
  }

  Vec statuses;
  res = vec_init(&statuses, sizeof(Result), lines->length);
  if (res != RESULT_OK) {
    return res;
  }

  edges->length = lines->length;
  statuses.length = lines->length;

#pragma omp parallel for schedule(PARSE_LINES_SCHED_TYPE)
  for (size_t i = 0; i < lines->length; i++) {
    Vec* line = vec_at(lines, i);
    Edge edge;

    Result line_res = parse_line(line, &edge);
    if (line_res == RESULT_OK) {
      // Invert edges order.
      if (edge.a > edge.b) {
        uint32_t tmp = edge.a;
        edge.a = edge.b;
        edge.b = tmp;
      }

      if (edge.a == edge.b) {
        line_res = RESULT_DATASET_EDGE_LOOP;
      } else {
        memcpy(vec_at(edges, i), &edge, sizeof(Edge));
      }
    }

    memcpy(vec_at(&statuses, i), &line_res, sizeof(Result));
  }

  size_t lines_malformed = 0;
  size_t lines_loop = 0;

  // Compact the vec removing the malformed/loops lines.
  for (size_t i = 0; i < lines->length; i++) {
    Result line_res = *(Result*)vec_at(&statuses, i);

    if (line_res == RESULT_OK) {
      memcpy(vec_at(edges, i - lines_malformed - lines_loop), vec_at(edges, i),
             sizeof(Edge));
    } else if (line_res == RESULT_DATASET_INVALID) {
      lines_malformed++;
    } else if (line_res == RESULT_DATASET_EDGE_LOOP) {
      lines_loop++;
    } else {
      res = line_res;
      goto exit;
    }
  }

  edges->length -= lines_malformed + lines_loop;
  printf("Skipped loading %lu edges because they were malformed.\n",
         lines_malformed);
  printf("Skipped loading %lu edges because they were loops.\n", lines_loop);
  res = RESULT_OK;

exit:
  vec_drop(&statuses);
  return res;
}

static Result read_lines(FILE* file, Vec* lines) {
  Vec line_tmp;
  // Usually at least 3/4 chars per line.
  Result res = vec_init(&line_tmp, sizeof(char), 4);
  if (res != RESULT_OK) {
    goto error;
  }

  while (1) {
    int c = getc(file);

    // If the last line in the file is empty it's ok.
    if ((c == EOF && line_tmp.length != 0) || c == '\n') {
      res = vec_push(lines, &line_tmp);
      if (res != RESULT_OK) {
        goto error;
      }

      res = vec_init(&line_tmp, sizeof(char), 4);
      continue;
    }

    if (c == EOF) {
      break;
    }

    // Ignore the '\r' in CLRF line endings.
    if (c != '\r') {
      res = vec_push(&line_tmp, &c);
      if (res != RESULT_OK) {
        goto error;
      }
    }
  }

  printf("Read %lu lines of dataset into memory.\n", lines->length);

error:
  vec_drop(&line_tmp);
  return res;
}

Result load_dataset(char* dataset_path, Vec* edges) {
  Result res = RESULT_OK;

  FILE* file = fopen(dataset_path, "r");
  if (file == NULL) {
    res = RESULT_DATASET_NOT_OPENED;
    goto file_error;
  }

  Vec lines;
  res = vec_init(&lines, sizeof(Vec), 1);
  if (res != RESULT_OK) {
    goto lines_error;
  }

  res = read_lines(file, &lines);
  if (res != RESULT_OK) {
    goto lines_error;
  }

  res = parse_lines(&lines, edges);

  printf("Loaded %lu edges from dataset.\n", edges->length);

lines_error:
  for (size_t i = 0; i < lines.length; i++) {
    Vec* line = vec_at(&lines, i);
    vec_drop(line);
  }
  vec_drop(&lines);
  fclose(file);
file_error:
  return res;
}