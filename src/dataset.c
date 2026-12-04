#include "dataset.h"

#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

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
  res = vec_init(&vertex_a_digits, sizeof(char), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

  Vec vertex_b_digits;
  res = vec_init(&vertex_b_digits, sizeof(char), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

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
      // Allow also for separators of multiple characters.
      if (found_separator && vertex_b_digits.length > 0) {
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
  vec_drop(&vertex_b_digits);
  vec_drop(&vertex_a_digits);
  return res;
}

static Result parse_lines(Vec* lines, Vec* edges) {
  // Pre-allocate memory enough for all lines.
  Result res = vec_reserve(edges, lines->length);
  if (res != RESULT_OK) {
    return res;
  }

  Vec statuses = {};
  res = vec_init(&statuses, sizeof(Result), lines->length);
  if (res != RESULT_OK) {
    return res;
  }

  edges->length = lines->length;
  statuses.length = lines->length;

#pragma omp parallel for
  for (size_t i = 0; i < lines->length; i++) {
    Vec* line = vec_at(lines, i);
    Edge edge;

    Result line_res = parse_line(line, &edge);
    if (line_res == RESULT_OK) {
      // Invert edges order.
      if (edge.a > edge.b) {
        auto tmp = edge.a;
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
    goto exit;
  }

  while (true) {
    int c = getc(file);

    // If the last line in the file is empty it's ok.
    if ((c == EOF && line_tmp.length != 0) || c == '\n') {
      res = vec_push(lines, &line_tmp);
      if (res != RESULT_OK) {
        goto exit;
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
        goto exit;
      }
    }
  }

  printf("Read %lu lines of dataset into memory.\n", lines->length);

exit:
  vec_drop(&line_tmp);
  return res;
}

Result load_dataset(char* dataset_path, Vec* edges) {
  FILE* file = fopen(dataset_path, "r");
  if (file == nullptr) {
    return RESULT_DATASET_NOT_OPENED;
  }

  Result res = RESULT_OK;

  Vec lines;
  res = vec_init(&lines, sizeof(Vec), 1);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = read_lines(file, &lines);
  if (res != RESULT_OK) {
    goto exit;
  }

  res = parse_lines(&lines, edges);

  printf("Loaded %lu edges from dataset.\n", edges->length);

exit:
#pragma omp parallel for
  for (size_t i = 0; i < lines.length; i++) {
    Vec* line = vec_at(&lines, i);
    vec_drop(line);
  }

  vec_drop(&lines);
  fclose(file);
  return res;
}