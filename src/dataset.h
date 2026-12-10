#ifndef DATASET_H
#define DATASET_H

#include "vec/vec.h"

Result load_dataset(char* dataset_path, Vec* edges);
void normalize_dataset(Vec* edges);

#endif
