/* This file is part of msolve.
 *
 * msolve is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * (at your option) any later version.
 *
 * msolve is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with msolve.  If not, see <https://www.gnu.org/licenses/>
 *
 * Authors:
 * Jérémy Berthomieu
 * Christian Eder
 * Mohab Safey El Din */

/* gb.c compiled for a feature level of the runtime dispatch, see
 * ../msolve/simd_dispatch.h: Makefile.am gives the suffix of the level in
 * MSOLVE_SIMD_VARIANT and the compiler target flags of the level. */

#if HAVE_CONFIG_H
#include "config.h"
#endif

#ifndef MSOLVE_SIMD_VARIANT
#error MSOLVE_SIMD_VARIANT is not defined
#endif

#include "../msolve/simd_dispatch.h"

/* the system headers are included before the external functions of gb.c
 * are renamed, see simd_names.h */
#include <assert.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#if !HAVE_TIMESPEC_GET
#include <sys/time.h>
#endif
#ifdef _WIN32
#include <malloc.h>
#endif
#include <gmp.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <immintrin.h>

#include "simd_names.h"
#include "gb.c"
