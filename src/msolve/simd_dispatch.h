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

/* Runtime selection of the SIMD kernels on x86-64.
 *
 * The SIMD kernels of neogb and fglm follow the compiler target (see the
 * --enable-avx2, --enable-avx512f and --enable-avx512bw options of
 * configure). When this target lacks AVX2, as for the baseline x86-64
 * targets of Linux distributions, configure (--enable-simd-dispatch)
 * additionally compiles the unity translation units of neogb (gb.c) and
 * fglm (fglm_core.c) for the following feature levels, each as a
 * variant whose external functions get a suffix:
 *
 *   x86-64-v3       AVX2, FMA, BMI1, BMI2, POPCNT        suffix _v3
 *   x86-64-v4       x86-64-v3 and AVX-512F/BW/CD/DQ/VL   suffix _v4
 *   x86-64-v4-ifma  x86-64-v4 and AVX-512IFMA            suffix _v4ifma
 *                   (neogb only, fglm uses x86-64-v4)
 *
 * The entry points of the baseline translation units call, via
 * MSOLVE_SIMD_DISPATCH(), the variant of the highest level supported by
 * the CPU, so that a computation runs in one variant only; libmsolve
 * also follows this level, for the default size of the primes (see
 * gb_prime_bits_default()) and the dot products of the classical FGLM
 * (see fglm_classic.c). The
 * environment variable MSOLVE_SIMD can lower this level, to baseline,
 * x86-64-v3, x86-64-v4 or x86-64-v4-ifma (for tests and timings); other
 * values are ignored.
 *
 * In a variant (MSOLVE_SIMD_VARIANT defined to its suffix), the macros
 * HAVE_AVX2 and so on, which configure sets for the baseline compiler
 * target, are set for the target of the variant, so that its kernels are
 * those of a compilation for this target. */

#ifndef MSOLVE_SIMD_DISPATCH_H
#define MSOLVE_SIMD_DISPATCH_H

#define MSOLVE_SIMD_BASELINE 0
#define MSOLVE_SIMD_V3       1
#define MSOLVE_SIMD_V4       2
#define MSOLVE_SIMD_V4IFMA   3

#ifdef MSOLVE_SIMD_VARIANT

#if defined __AVX2__ && !defined MSOLVE_SIMD_NO_AVX2_KERNELS
#ifndef HAVE_AVX2
#define HAVE_AVX2 1
#endif
#if defined __FMA__ && !defined HAVE_FMA3
#define HAVE_FMA3 1
#endif
#endif
#if defined __SSSE3__ && !defined HAVE_SSSE3
#define HAVE_SSSE3 1
#endif
#if defined __AVX512F__
#ifndef HAVE_AVX512_F
#define HAVE_AVX512_F 1
#endif
#if defined __AVX512BW__ && !defined MSOLVE_SIMD_NO_AVX512BW_KERNELS \
    && !defined HAVE_AVX512_BW
#define HAVE_AVX512_BW 1
#endif
#if defined __AVX512DQ__ && !defined HAVE_AVX512_DQ
#define HAVE_AVX512_DQ 1
#endif
#if defined __AVX512IFMA__ && !defined HAVE_AVX512_IFMA
#define HAVE_AVX512_IFMA 1
#endif
#endif

/* the entry points of a variant do not dispatch */
#define MSOLVE_SIMD_DISPATCH(f, args)
#define MSOLVE_SIMD_DISPATCH_VOID(f, args)

#elif defined MSOLVE_SIMD_DISPATCH_ENABLED

#include <stdlib.h>
#include <string.h>

/* the highest level, among the levels of the variants built, which is
   supported by the CPU and not above the one given by MSOLVE_SIMD */
static int msolve_simd_detect(void)
{
    int max = MSOLVE_SIMD_V4IFMA;
    const char *env = getenv("MSOLVE_SIMD");
    if (env != NULL) {
        if (strcmp(env, "baseline") == 0) {
            max = MSOLVE_SIMD_BASELINE;
        } else if (strcmp(env, "x86-64-v3") == 0) {
            max = MSOLVE_SIMD_V3;
        } else if (strcmp(env, "x86-64-v4") == 0) {
            max = MSOLVE_SIMD_V4;
        } else if (strcmp(env, "x86-64-v4-ifma") == 0) {
            max = MSOLVE_SIMD_V4IFMA;
        }
    }
    /* the features of each level are those given by SIMD_V3_CFLAGS and so
       on in configure.ac, which checks that __builtin_cpu_supports()
       knows them */
    __builtin_cpu_init();
    int level = MSOLVE_SIMD_BASELINE;
    const int v3 = __builtin_cpu_supports("avx2")
        && __builtin_cpu_supports("fma")
        && __builtin_cpu_supports("bmi")
        && __builtin_cpu_supports("bmi2")
        && __builtin_cpu_supports("popcnt");
#ifdef MSOLVE_SIMD_HAVE_V3
    if (v3 && max >= MSOLVE_SIMD_V3) {
        level = MSOLVE_SIMD_V3;
    }
#endif
#ifdef MSOLVE_SIMD_HAVE_V4
    const int v4 = v3
        && __builtin_cpu_supports("avx512f")
        && __builtin_cpu_supports("avx512bw")
        && __builtin_cpu_supports("avx512cd")
        && __builtin_cpu_supports("avx512dq")
        && __builtin_cpu_supports("avx512vl");
    if (v4 && max >= MSOLVE_SIMD_V4) {
        level = MSOLVE_SIMD_V4;
    }
#ifdef MSOLVE_SIMD_HAVE_V4IFMA
    if (v4 && __builtin_cpu_supports("avx512ifma")
            && max >= MSOLVE_SIMD_V4IFMA) {
        level = MSOLVE_SIMD_V4IFMA;
    }
#endif
#endif
    return level;
}

/* the level of the variants called by the entry points, detected once */
static inline int msolve_simd_level(void)
{
    static int level = -1;
    int l = __atomic_load_n(&level, __ATOMIC_RELAXED);
    if (l < 0) {
        l = msolve_simd_detect();
        __atomic_store_n(&level, l, __ATOMIC_RELAXED);
    }
    return l;
}

/* the call of the variant of a level, ret(call) returns its result */
#ifdef MSOLVE_SIMD_HAVE_V3
#define MSOLVE_SIMD_CASE_V3(f, args, ret)                     \
    {                                                         \
        extern __typeof__(f) f##_v3;                          \
        ret(f##_v3 args);                                     \
    }
#else
#define MSOLVE_SIMD_CASE_V3(f, args, ret)
#endif
#ifdef MSOLVE_SIMD_HAVE_V4
#define MSOLVE_SIMD_CASE_V4(f, args, ret)                     \
    {                                                         \
        extern __typeof__(f) f##_v4;                          \
        ret(f##_v4 args);                                     \
    }
#else
#define MSOLVE_SIMD_CASE_V4(f, args, ret)
#endif
/* a library without an x86-64-v4-ifma variant (fglm) defines
   MSOLVE_SIMD_NO_V4IFMA_VARIANT and uses its x86-64-v4 variant instead */
#if defined MSOLVE_SIMD_HAVE_V4IFMA && !defined MSOLVE_SIMD_NO_V4IFMA_VARIANT
#define MSOLVE_SIMD_CASE_V4IFMA(f, args, ret)                 \
    {                                                         \
        extern __typeof__(f) f##_v4ifma;                      \
        ret(f##_v4ifma args);                                 \
    }
#else
#define MSOLVE_SIMD_CASE_V4IFMA(f, args, ret)
#endif

/* a level without a variant of the library goes on with the next lower
   level */
#define MSOLVE_SIMD_SELECT(f, args, ret)                      \
    switch (msolve_simd_level()) {                            \
        case MSOLVE_SIMD_V4IFMA:                              \
            MSOLVE_SIMD_CASE_V4IFMA(f, args, ret)             \
        case MSOLVE_SIMD_V4:                                  \
            MSOLVE_SIMD_CASE_V4(f, args, ret)                 \
        case MSOLVE_SIMD_V3:                                  \
            MSOLVE_SIMD_CASE_V3(f, args, ret)                 \
        default:                                              \
            break;                                            \
    }
#define MSOLVE_SIMD_RETURN(call) return call
#define MSOLVE_SIMD_RETURN_VOID(call) do { call; return; } while (0)

/* at the beginning of an entry point f with arguments args, e.g.
   MSOLVE_SIMD_DISPATCH(core_gba, (gbs, md, errp, fc)); returns the result
   of the variant of f selected at runtime, if any */
#define MSOLVE_SIMD_DISPATCH(f, args)                         \
    do {                                                      \
        MSOLVE_SIMD_SELECT(f, args, MSOLVE_SIMD_RETURN)       \
    } while (0)
/* the same for a function returning void */
#define MSOLVE_SIMD_DISPATCH_VOID(f, args)                    \
    do {                                                      \
        MSOLVE_SIMD_SELECT(f, args, MSOLVE_SIMD_RETURN_VOID)  \
    } while (0)

#else /* no runtime dispatch */

static inline int msolve_simd_level(void)
{
    return MSOLVE_SIMD_BASELINE;
}

#define MSOLVE_SIMD_DISPATCH(f, args)
#define MSOLVE_SIMD_DISPATCH_VOID(f, args)

#endif

#endif
