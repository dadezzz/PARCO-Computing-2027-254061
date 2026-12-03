#ifndef DATASET_H
#define DATASET_H

#include "vec.h"

typedef enum { DATASET_FORMAT_CSV, DATASET_FORMAT_CSV_NO_HEADER } DatasetFormat;

Result load_dataset(char* dataset_path,
                    DatasetFormat dataset_format,
                    Vec* edges);

#endif