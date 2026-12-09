#ifndef COMPARE_H
#define COMPARE_H

// Expected returns are -1, 0, 1 for lesser, equal and greater.
typedef int (*CompareFn)(const void* a, const void* b);

int compare_ids(const void* a, const void* b);
int compare_edges(const void* a, const void* b);
int compare_doubles(const void* a, const void* b);
int compare_vertex_rank(const void* a, const void* b);
int compare_triangles_count(const void* a, const void* b);

#endif