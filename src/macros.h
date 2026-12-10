#ifndef MACROS_H
#define MACROS_H

#include <omp.h>

#define STAT(label, format, quantity)                \
  {                                                  \
    printf("STAT,%s," format "\n", label, quantity); \
  }

#define TIMED(label, code)                                      \
  {                                                             \
    double t0 = omp_get_wtime();                                \
    code;                                                       \
    STAT("timed " label, "%.3f", (omp_get_wtime() - t0) * 1e3); \
  }

#define ON_ERROR(res, code)   \
  {                           \
    if ((res) != RESULT_OK) { \
      code;                   \
    }                         \
  }

#endif
