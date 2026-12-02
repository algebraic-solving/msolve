/* SPDX-License-Identifier: GPL-2.0-or-later */

#include <stdio.h>

#ifndef _OPENMP
#error "This test requires OpenMP compiler flags"
#endif
#include <omp.h>

int main(void)
{
    int threads = 0;

    omp_set_dynamic(0);
#pragma omp parallel num_threads(2)
    {
#pragma omp single
        threads = omp_get_num_threads();
    }
    printf("_OPENMP=%d, threads=%d\n", _OPENMP, threads);
    return threads != 2;
}
