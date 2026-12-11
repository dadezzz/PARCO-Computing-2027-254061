#ifndef COMPARE_H
#define COMPARE_H

// Expected returns are -1, 0, 1 for lesser, equal and greater.
typedef int (*CompareFn)(const void* a, const void* b);

int compare_ids(const void* _v_1, const void* _v_2);
int compare_edges(const void* _e_1, const void* _e_2);
int compare_doubles(const void* _d_1, const void* _d_2);

#endif