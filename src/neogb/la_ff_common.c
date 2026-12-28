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


/* Field independent part of the finite field linear algebra.
 *
 * This file is a template: it is not compiled on its own, but included
 * once at the end of each of la_ff_8.c, la_ff_16.c, la_ff_32.c and
 * la_ff_64.c. Those files contain the reduction kernels specific to the
 * corresponding coefficient size and define the following macros before
 * including this file:
 *
 * LA_CF_T                  coefficient type, e.g. cf8_t
 * LA_CF                    name of the coefficient arrays in bs_t and
 *                          mat_t, e.g. cf_8
 * LA_FF(name)              appends the field suffix to name, e.g.
 *                          LA_FF(foo) expands to foo_ff_8
 * LA_RANDOM_MULTIPLIER(fc) random multiplier for the probabilistic
 *                          linear algebra
 *
 * Moreover, the following functions have to be defined:
 *
 * LA_FF(normalize_dense_matrix_row)
 * LA_FF(normalize_sparse_matrix_row)
 * LA_FF(reduce_dense_row_by_known_pivots_sparse)
 * LA_FF(trace_reduce_dense_row_by_known_pivots_sparse)
 * LA_FF(reduce_dense_row_by_all_pivots)
 * LA_FF(reduce_dense_row_by_dense_new_pivots)
 *
 * If LA_WIDE is defined (la_ff_64.c), the products of coefficients do
 * not fit into 64 bits: the dense rows are always reduced to [0,p), the
 * helpers ff64_init(), ff64_mont(), ff64_submul(), ff64_submul_dense()
 * and ff64_submul_sparse() are used for the updates, and the functions
 * LA_FF(reduce_dense_rows_by_known_pivots) and
 * LA_FF(reduce_dense_rows_by_dense_block) have to be defined as well.
 *
 * LA_ACC_BITS is the size of the entries of the interleaved rows of
 * LA_FF(reduce_dense_rows_by_known_pivots), LA_ACC_T is their type:
 * 16 bits in la_ff_8.c and 32 bits in la_ff_16.c, i.e. p^2 <
 * 2^LA_ACC_BITS, and 32 bits in la_ff_32.c, where p < 2^31 and
 * LA_ACC_REDUCED is defined: the entries are kept in [0,p), or in [0,2p)
 * if p < 2^30, and the products are reduced with Shoup's method. With
 * AVX2, AVX-512 resp. NEON la_ff_16.c defines LA_ACC_MONT and has entries
 * of 16 bits in [0,p), the products are reduced by Montgomery's method.
 * Otherwise (la_ff_64.c)
 * the entries have 64 bits.
 *
 * All macros are undefined at the end of this file. */

#ifdef _WIN32
#include <malloc.h>
#endif

#if defined HAVE_AVX2 || defined HAVE_AVX512_F
#include <immintrin.h>
#elif defined __aarch64__
#include <arm_neon.h>
#endif

/* -l 46: the rows of the first block of random linear combinations, and
 * the pivots after which a grown block stops, see
 * LA_FF(probabilistic_sparse_reduced_echelon_form) */
#ifndef LA_PB_BLOCK
#define LA_PB_BLOCK 64
#define LA_PB_GROWN 16
#endif

/* maximal number of rows reduced together by the known pivots, see
 * LA_FF(reduce_dense_rows_by_known_pivots). With 16 and 32 bit entries
 * one column of the interleaved rows fills an AVX-512 vector, resp. an
 * AVX2 vector, with AVX2 and 32 bit entries 16 rows are not faster than
 * 8 rows. */
#if LA_ACC_BITS == 16
#if defined HAVE_AVX512_BW
#define LA_NR 32
#else
#define LA_NR 16
#endif
#define LA_ACC_T uint16_t
#elif LA_ACC_BITS == 32
#if defined HAVE_AVX512_F
#define LA_NR 16
#else
#define LA_NR 8
#endif
#define LA_ACC_T uint32_t
#else
#define LA_NR 8
#define LA_ACC_T int64_t
#endif

/* With LA_ACC_REDUCED the multipliers m' of Shoup's method are
 * floor(m*2^LA_MP_SHIFT/p). NEON gets floor(m'*c/2^31) with one vqdmulh,
 * x86 and the scalar code get floor(m'*c/2^32). */
#if defined LA_ACC_REDUCED
#if defined __aarch64__ && !defined HAVE_AVX2 && !defined HAVE_AVX512_F
#define LA_MP_SHIFT 31
#else
#define LA_MP_SHIFT 32
#endif
#endif

/* Fewest rows to be reduced for which the rows are reduced in groups with one
 * thread, and fewest rows of a group which is reduced as such (the cost of a
 * group does not depend on its number of rows). */
#define LA_GRP_MIN_ROWS 4
#define LA_GRP_MIN_FILL 4

/* Number of rows reduced together by the known pivots when reducing nrl
 * rows with nthrds threads. The rows of a group are interleaved with
 * LA_NR rows, so a group with fewer rows costs as much as a full one.
 * Thus we only use full groups and only if each thread gets at least two
 * of them, otherwise matrices with few rows to be reduced would only use
 * some of the threads. Returns 0 if the rows should be reduced one by
 * one. With LA_ACC_MONT a group of 32 rows costs less than two of 16
 * rows with 32 bit entries, so groups are taken from as many rows as
 * these would be. */
static inline len_t LA_FF(rows_per_group)(
        const len_t nrl,
        const int32_t nthrds
        )
{
    /* With one thread there is no balancing to do: a group pays from a few
     * rows on, since the rows of a group share most of their pivots (the
     * trace of a computation over the rationals applied at a prime has
     * matrices of a few dozen rows to be reduced by tens of thousands of
     * pivots) and a pivot is applied to the whole group with one vector
     * operation per term, while the rows on their own take one scattered
     * update per term and row. The last group of a matrix is reduced as
     * a group only if it has LA_GRP_MIN_FILL rows, see the callers. */
    if (nthrds <= 1) {
        return (uint64_t)nrl >= LA_GRP_MIN_ROWS ? LA_NR : 0;
    }
#if defined LA_ACC_MONT && LA_NR > 16
    return (uint64_t)nrl >= 2 * (uint64_t)nthrds * 16 ? LA_NR : 0;
#else
    return (uint64_t)nrl >= 2 * (uint64_t)nthrds * LA_NR ? LA_NR : 0;
#endif
}

/* Returns floor((2^64-1)/fc), from which the multipliers of Shoup's method
 * are computed, see LA_FF(reduce_dense_rows_by_known_pivots), or 0 if
 * they are not used. */
static inline uint64_t LA_FF(shoup_pinv)(
        const uint64_t fc
        )
{
#if defined LA_ACC_REDUCED
    return UINT64_MAX / fc;
#else
    (void)fc;
    return 0;
#endif
}

/* Returns 1 if the entries of the interleaved rows are kept in [0,2p)
 * instead of [0,p), see LA_FF(reduce_dense_rows_by_known_pivots): this
 * needs 4p <= 2^32, i.e. p < 2^30, for the borrow of a difference to be
 * told from the entries by taking the minimum with the sum. Returns 2 for
 * the primes up to 2^31 if the borrow is found by an unsigned comparison
 * of the entry and the product, which AVX-512, NEON and the scalar code
 * have (AVX2 has not, there the comparison costs as much as the reduction
 * of the products), the entries are in [0,2p) as for 1. */
static inline int LA_FF(acc_lazy)(
        const uint64_t fc
        )
{
#if defined LA_ACC_REDUCED
    if (fc < ((uint64_t)1 << 30)) {
        return 1;
    }
#if defined HAVE_AVX512_F || !defined HAVE_AVX2
    return 2;
#else
    return 0;
#endif
#else
    (void)fc;
    return 0;
#endif
}

/* Zeroed buffer of n entries for interleaved rows, aligned to 64 bytes so
 * that the LA_NR entries of one column (32 or 64 bytes with AVX2 resp.
 * AVX-512) do not cross a cache line. calloc returns blocks that are only
 * 16 byte aligned. Free with LA_FF(free_rows). */
static inline LA_ACC_T *LA_FF(alloc_rows)(
        const uint64_t n
        )
{
    const uint64_t sz = n * sizeof(LA_ACC_T);
    void *p = NULL;
#ifdef _WIN32
    p = _aligned_malloc(sz, 64);
#else
    if (posix_memalign(&p, 64, sz) != 0) {
        p = NULL;
    }
#endif
    if (p != NULL) {
        memset(p, 0, sz);
    }
    return (LA_ACC_T *)p;
}

static inline void LA_FF(free_rows)(
        LA_ACC_T *p
        )
{
#ifdef _WIN32
    _aligned_free(p);
#else
    free(p);
#endif
}

#ifndef LA_WIDE
/* Subtracts mlt[r]*cfs[j] from the entry of row r in column ds[j] of the
 * LA_NR interleaved rows dr, for all r < LA_NR and 0 <= j < len, with
 * 0 <= mlt[r] < fc. The entries stay in the range described at
 * LA_FF(reduce_dense_rows_by_known_pivots); a row with mlt[r] = 0 does
 * not change modulo fc. All multipliers are read before the first entry
 * is updated, so mlt may point into dr. pinv is LA_FF(shoup_pinv)(fc) and
 * lazy is LA_FF(acc_lazy)(fc); call it with a constant lazy, so that the
 * compiler generates one loop for each case. */
static inline void LA_FF(submul_interleaved_rows)(
        LA_ACC_T *dr,
        const LA_ACC_T * const mlt,
        const LA_CF_T * const cfs,
        const hm_t * const ds,
        const len_t len,
        const uint64_t fc,
        const uint64_t pinv,
        const int lazy
        )
{
    len_t j, r;
#ifndef LA_ACC_REDUCED
    const int64_t mod2  = (int64_t)fc * fc;
    (void)pinv;
    (void)lazy;
#endif
#if defined LA_ACC_REDUCED
    /* a borrow in t - (m*c - q*p) is corrected by adding pt */
    const uint32_t pt = (uint32_t)(lazy ? 2*fc : fc);
#if defined HAVE_AVX512_F
    const __m512i pv = _mm512_set1_epi32((int32_t)fc);
    const __m512i ptv = _mm512_set1_epi32((int32_t)pt);
    /* for gathering the high halves of the products of the even and of
     * the odd lanes, see below */
    const __m512i qi = _mm512_setr_epi32(1, 17, 3, 19, 5, 21, 7, 23,
            9, 25, 11, 27, 13, 29, 15, 31);
#elif defined HAVE_AVX2
    const __m256i pv = _mm256_set1_epi32((int32_t)fc);
    const __m256i ptv = _mm256_set1_epi32((int32_t)pt);
#elif defined __aarch64__
    const uint32x4_t pv = vdupq_n_u32((uint32_t)fc);
    const uint32x4_t ptv = vdupq_n_u32(pt);
#endif
#elif defined LA_ACC_MONT
    /* see below */
#elif LA_ACC_BITS == 16
#if defined HAVE_AVX512_BW
    const __m512i mod2v = _mm512_set1_epi16((int16_t)mod2);
#elif defined HAVE_AVX2
    const __m256i mod2v = _mm256_set1_epi16((int16_t)mod2);
#elif defined __aarch64__
    const uint16x8_t mod2v = vdupq_n_u16((uint16_t)mod2);
#endif
#elif LA_ACC_BITS == 32
#if defined HAVE_AVX512_F
    const __m512i mod2v = _mm512_set1_epi32((int32_t)mod2);
#elif defined HAVE_AVX2
    const __m256i mod2v = _mm256_set1_epi32((int32_t)mod2);
#elif defined __aarch64__
    const uint32x4_t mod2v = vdupq_n_u32((uint32_t)mod2);
#endif
#elif defined HAVE_AVX512_F
    const __m512i zerov = _mm512_setzero_si512();
    const __m512i mod2v = _mm512_set1_epi64(mod2);
#elif defined HAVE_AVX2
    const __m256i zerov = _mm256_setzero_si256();
    const __m256i mod2v = _mm256_set1_epi64x(mod2);
#elif defined __aarch64__
    const int64x2_t mod2v = vdupq_n_s64(mod2);
#endif

#if defined LA_ACC_MONT
    /* Montgomery's method with R = 2^16: for T = m'*c with m' = m*R mod p
     * and u = T*p^(-1) mod R, (T - u*p)/R = hi(T) - hi(u*p) is congruent
     * to m*c, both halves are below p, so it lies in (-p,p), and the low
     * halves of T and u*p cancel. All products are 16 x 16 bit ones. */
    (void)mod2;
    (void)pinv;
    (void)lazy;
    uint16_t pi = (uint16_t)fc;
    for (r = 0; r < 4; ++r) {
        pi = (uint16_t)(pi * (uint16_t)(2 - (uint16_t)fc * pi));
    }
    /* m' = m*R mod p is the Montgomery product of m and R^2 mod p, which
     * needs no division for each multiplier: pivot rows may be short */
    const uint32_t rp = (uint32_t)(((uint32_t)1 << 16) % fc);
    const uint32_t r2 = (uint32_t)(((uint64_t)rp * rp) % fc);
    uint16_t mm[LA_NR];
    for (r = 0; r < LA_NR; ++r) {
        const uint32_t x = (uint32_t)mlt[r] * r2;
        const uint32_t u = (uint16_t)((uint16_t)x * pi);
        const uint32_t h = x >> 16;
        const uint32_t b = (u * (uint32_t)fc) >> 16;
        mm[r] = (uint16_t)(h >= b ? h - b : h + (uint32_t)fc - b);
    }
#endif
#if defined LA_ACC_MONT && defined HAVE_AVX512_BW
    const __m512i pv  = _mm512_set1_epi16((int16_t)fc);
    const __m512i piv = _mm512_set1_epi16((int16_t)pi);
    __m512i mulv[LA_NR/32];
    for (r = 0; r < LA_NR/32; ++r) {
        mulv[r] = _mm512_loadu_si512((void *)(mm+32*r));
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m512i cfv = _mm512_set1_epi16((int16_t)cfs[j]);
        for (r = 0; r < LA_NR/32; ++r) {
            const __m512i hv = _mm512_mulhi_epu16(mulv[r], cfv);
            const __m512i bv = _mm512_mulhi_epu16(_mm512_mullo_epi16(
                        _mm512_mullo_epi16(mulv[r], cfv), piv), pv);
            __m512i prodv    = _mm512_sub_epi16(hv, bv);
            prodv = _mm512_mask_add_epi16(prodv,
                    _mm512_cmplt_epu16_mask(hv, bv), prodv, pv);
            const __m512i tv = _mm512_loadu_si512((void *)(t+32*r));
            __m512i resv     = _mm512_sub_epi16(tv, prodv);
            resv = _mm512_mask_add_epi16(resv,
                    _mm512_cmplt_epu16_mask(tv, prodv), resv, pv);
            _mm512_storeu_si512((void *)(t+32*r), resv);
        }
    }
#elif defined LA_ACC_MONT && (defined HAVE_AVX2 || defined HAVE_AVX512_F)
    const __m256i pv  = _mm256_set1_epi16((int16_t)fc);
    const __m256i piv = _mm256_set1_epi16((int16_t)pi);
    __m256i mulv[LA_NR/16];
    for (r = 0; r < LA_NR/16; ++r) {
        mulv[r] = _mm256_loadu_si256((__m256i *)(mm+16*r));
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m256i cfv = _mm256_set1_epi16((int16_t)cfs[j]);
        for (r = 0; r < LA_NR/16; ++r) {
            const __m256i hv = _mm256_mulhi_epu16(mulv[r], cfv);
            const __m256i bv = _mm256_mulhi_epu16(_mm256_mullo_epi16(
                        _mm256_mullo_epi16(mulv[r], cfv), piv), pv);
            /* hv < bv iff min(hv,bv) != bv */
            __m256i prodv    = _mm256_sub_epi16(hv, bv);
            prodv = _mm256_add_epi16(prodv, _mm256_andnot_si256(
                        _mm256_cmpeq_epi16(_mm256_min_epu16(hv, bv), bv), pv));
            const __m256i tv = _mm256_loadu_si256((__m256i *)(t+16*r));
            __m256i resv     = _mm256_sub_epi16(tv, prodv);
            resv = _mm256_add_epi16(resv, _mm256_andnot_si256(
                        _mm256_cmpeq_epi16(_mm256_min_epu16(tv, prodv), prodv), pv));
            _mm256_storeu_si256((__m256i *)(t+16*r), resv);
        }
    }
#elif defined LA_ACC_MONT && defined __aarch64__
    const uint16x8_t pv  = vdupq_n_u16((uint16_t)fc);
    const uint16x8_t piv = vdupq_n_u16(pi);
    uint16x8_t mulv[LA_NR/8];
    for (r = 0; r < LA_NR/8; ++r) {
        mulv[r] = vld1q_u16(mm+8*r);
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t           = dr + (uint64_t)LA_NR * ds[j];
        const uint16x8_t cfv  = vdupq_n_u16((uint16_t)cfs[j]);
        for (r = 0; r < LA_NR/8; ++r) {
            /* the high halves of the 32 bit products of the widening
             * multiplies are their odd 16 bit halves */
            const uint16x8_t hv = vuzp2q_u16(
                    vreinterpretq_u16_u32(vmull_u16(
                            vget_low_u16(mulv[r]), vget_low_u16(cfv))),
                    vreinterpretq_u16_u32(vmull_high_u16(mulv[r], cfv)));
            const uint16x8_t uv = vmulq_u16(vmulq_u16(mulv[r], cfv), piv);
            const uint16x8_t bv = vuzp2q_u16(
                    vreinterpretq_u16_u32(vmull_u16(
                            vget_low_u16(uv), vget_low_u16(pv))),
                    vreinterpretq_u16_u32(vmull_high_u16(uv, pv)));
            uint16x8_t prodv    = vsubq_u16(hv, bv);
            prodv = vaddq_u16(prodv, vandq_u16(vcltq_u16(hv, bv), pv));
            const uint16x8_t tv = vld1q_u16(t+8*r);
            uint16x8_t resv     = vsubq_u16(tv, prodv);
            resv = vaddq_u16(resv, vandq_u16(vcltq_u16(tv, prodv), pv));
            vst1q_u16(t+8*r, resv);
        }
    }
#elif defined LA_ACC_MONT
    const uint32_t p32 = (uint32_t)fc;
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const uint32_t c  = (uint32_t)cfs[j];
        for (r = 0; r < LA_NR; ++r) {
            const uint32_t x = (uint32_t)mm[r] * c;
            const uint16_t u = (uint16_t)((uint16_t)x * pi);
            const uint32_t h = x >> 16;
            const uint32_t b = ((uint32_t)u * p32) >> 16;
            const uint32_t prod = h >= b ? h - b : h + p32 - b;
            t[r] = (LA_ACC_T)(t[r] >= prod ? t[r] - prod : t[r] + p32 - prod);
        }
    }
#elif defined LA_ACC_REDUCED
    uint32_t mp[LA_NR];
    for (r = 0; r < LA_NR; ++r) {
        const uint64_t x  = (uint64_t)mlt[r] << LA_MP_SHIFT;
        uint64_t q        = (uint64_t)(((__uint128_t)x * pinv) >> 64);
        while (x - q * fc >= fc) {
            q++;
        }
        mp[r] = (uint32_t)q;
    }
#endif
#if defined LA_ACC_MONT
    /* the rows are updated above */
#elif defined LA_ACC_REDUCED && defined HAVE_AVX512_F
    __m512i mulv[LA_NR/16], mpev[LA_NR/16], mpov[LA_NR/16];
    for (r = 0; r < LA_NR/16; ++r) {
        mulv[r] = _mm512_loadu_si512((void *)(mlt+16*r));
        mpev[r] = _mm512_loadu_si512((void *)(mp+16*r));
        mpov[r] = _mm512_srli_epi64(mpev[r], 32);
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m512i cfv = _mm512_set1_epi32((int32_t)cfs[j]);
        for (r = 0; r < LA_NR/16; ++r) {
            /* q = floor(m'*c/2^32): the high halves of the products of
             * the even lanes and of the odd lanes, gathered by one vpermt2d */
            const __m512i qv = _mm512_permutex2var_epi32(
                    _mm512_mul_epu32(mpev[r], cfv), qi,
                    _mm512_mul_epu32(mpov[r], cfv));
            __m512i prodv     = _mm512_sub_epi32(
                    _mm512_mullo_epi32(mulv[r], cfv),
                    _mm512_mullo_epi32(qv, pv));
            if (lazy == 2) {
                /* the borrow of the difference by a comparison */
                const __m512i t0  = _mm512_loadu_si512((void *)(t+16*r));
                const __m512i tv  = _mm512_sub_epi32(t0, prodv);
                _mm512_storeu_si512((void *)(t+16*r), _mm512_mask_add_epi32(
                            tv, _mm512_cmplt_epu32_mask(t0, prodv), tv, ptv));
                continue;
            }
            if (!lazy) {
                prodv = _mm512_min_epu32(prodv, _mm512_sub_epi32(prodv, pv));
            }
            __m512i tv        = _mm512_sub_epi32(
                    _mm512_loadu_si512((void *)(t+16*r)), prodv);
            tv    = _mm512_min_epu32(tv, _mm512_add_epi32(tv, ptv));
            _mm512_storeu_si512((void *)(t+16*r), tv);
        }
    }
#elif defined LA_ACC_REDUCED && defined HAVE_AVX2
    __m256i mulv[LA_NR/8], mpev[LA_NR/8], mpov[LA_NR/8];
    for (r = 0; r < LA_NR/8; ++r) {
        mulv[r] = _mm256_loadu_si256((__m256i *)(mlt+8*r));
        mpev[r] = _mm256_loadu_si256((__m256i *)(mp+8*r));
        mpov[r] = _mm256_srli_epi64(mpev[r], 32);
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m256i cfv = _mm256_set1_epi32((int32_t)cfs[j]);
        for (r = 0; r < LA_NR/8; ++r) {
            /* q = floor(m'*c/2^32) for the even and the odd lanes */
            const __m256i qv  = _mm256_blend_epi32(_mm256_srli_epi64(
                        _mm256_mul_epu32(mpev[r], cfv), 32),
                    _mm256_mul_epu32(mpov[r], cfv), 0xAA);
            __m256i prodv     = _mm256_sub_epi32(
                    _mm256_mullo_epi32(mulv[r], cfv),
                    _mm256_mullo_epi32(qv, pv));
            if (!lazy) {
                prodv = _mm256_min_epu32(prodv, _mm256_sub_epi32(prodv, pv));
            }
            __m256i tv        = _mm256_sub_epi32(
                    _mm256_loadu_si256((__m256i *)(t+8*r)), prodv);
            tv    = _mm256_min_epu32(tv, _mm256_add_epi32(tv, ptv));
            _mm256_storeu_si256((__m256i *)(t+8*r), tv);
        }
    }
#elif defined LA_ACC_REDUCED && defined __aarch64__
    uint32x4_t mulv[LA_NR/4];
    int32x4_t mpv[LA_NR/4];
    for (r = 0; r < LA_NR/4; ++r) {
        mulv[r] = vld1q_u32(mlt+4*r);
        mpv[r]  = vreinterpretq_s32_u32(vld1q_u32(mp+4*r));
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t           = dr + (uint64_t)LA_NR * ds[j];
        const uint32x4_t cfv  = vdupq_n_u32((uint32_t)cfs[j]);
        for (r = 0; r < LA_NR/4; ++r) {
            /* q = floor(2*m'*c/2^32) = floor(m'*c/2^31), m' and c are
             * smaller than 2^31, so vqdmulh does not saturate */
            const uint32x4_t qv = vreinterpretq_u32_s32(vqdmulhq_s32(
                        mpv[r], vreinterpretq_s32_u32(cfv)));
            uint32x4_t prodv    = vmlsq_u32(vmulq_u32(mulv[r], cfv), qv, pv);
            if (lazy == 2) {
                /* the borrow of the difference by a comparison */
                const uint32x4_t t0 = vld1q_u32(t+4*r);
                vst1q_u32(t+4*r, vaddq_u32(vsubq_u32(t0, prodv),
                            vandq_u32(vcltq_u32(t0, prodv), ptv)));
                continue;
            }
            if (!lazy) {
                prodv = vminq_u32(prodv, vsubq_u32(prodv, pv));
            }
            uint32x4_t tv       = vsubq_u32(vld1q_u32(t+4*r), prodv);
            tv    = vminq_u32(tv, vaddq_u32(tv, ptv));
            vst1q_u32(t+4*r, tv);
        }
    }
#elif defined LA_ACC_REDUCED
    const uint32_t p32 = (uint32_t)fc;
    uint32_t mul[LA_NR];
    for (r = 0; r < LA_NR; ++r) {
        mul[r] = mlt[r];
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const uint32_t c  = (uint32_t)cfs[j];
        for (r = 0; r < LA_NR; ++r) {
            const uint32_t q  = (uint32_t)(((uint64_t)mp[r] * c) >> 32);
            uint32_t prod     = mul[r] * c - q * p32;
            if (!lazy) {
                prod  -=  prod >= p32 ? p32 : 0;
            }
            t[r]  =   t[r] - prod + (t[r] < prod ? pt : 0);
        }
    }
#elif LA_ACC_BITS == 16 && defined HAVE_AVX512_BW
    __m512i mulv[LA_NR/32];
    for (r = 0; r < LA_NR/32; ++r) {
        mulv[r] = _mm512_loadu_si512((void *)(mlt+32*r));
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m512i cfv = _mm512_set1_epi16((int16_t)cfs[j]);
        for (r = 0; r < LA_NR/32; ++r) {
            const __m512i prodv = _mm512_mullo_epi16(mulv[r], cfv);
            const __m512i tv    = _mm512_loadu_si512((void *)(t+32*r));
            const __mmask32 bv  = _mm512_cmple_epu16_mask(tv, prodv);
            const __m512i resv  = _mm512_sub_epi16(tv, prodv);
            _mm512_storeu_si512((void *)(t+32*r),
                    _mm512_mask_add_epi16(resv, bv, resv, mod2v));
        }
    }
#elif LA_ACC_BITS == 16 && defined HAVE_AVX2
    __m256i mulv[LA_NR/16];
    for (r = 0; r < LA_NR/16; ++r) {
        mulv[r] = _mm256_loadu_si256((__m256i *)(mlt+16*r));
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m256i cfv = _mm256_set1_epi16((int16_t)cfs[j]);
        for (r = 0; r < LA_NR/16; ++r) {
            const __m256i prodv = _mm256_mullo_epi16(mulv[r], cfv);
            const __m256i tv    = _mm256_loadu_si256((__m256i *)(t+16*r));
            const __m256i bv    = _mm256_cmpeq_epi16(
                    _mm256_min_epu16(tv, prodv), tv);
            _mm256_storeu_si256((__m256i *)(t+16*r), _mm256_add_epi16(
                        _mm256_sub_epi16(tv, prodv),
                        _mm256_and_si256(bv, mod2v)));
        }
    }
#elif LA_ACC_BITS == 16 && defined __aarch64__
    uint16x8_t mulv[LA_NR/8];
    for (r = 0; r < LA_NR/8; ++r) {
        mulv[r] = vld1q_u16(mlt+8*r);
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t           = dr + (uint64_t)LA_NR * ds[j];
        const uint16x8_t cfv  = vdupq_n_u16((uint16_t)cfs[j]);
        for (r = 0; r < LA_NR/8; ++r) {
            const uint16x8_t prodv  = vmulq_u16(mulv[r], cfv);
            const uint16x8_t tv     = vld1q_u16(t+8*r);
            const uint16x8_t bv     = vcleq_u16(tv, prodv);
            vst1q_u16(t+8*r, vaddq_u16(vsubq_u16(tv, prodv),
                        vandq_u16(bv, mod2v)));
        }
    }
#elif LA_ACC_BITS == 32 && defined HAVE_AVX512_F
    __m512i mulv[LA_NR/16];
    for (r = 0; r < LA_NR/16; ++r) {
        mulv[r] = _mm512_loadu_si512((void *)(mlt+16*r));
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m512i cfv = _mm512_set1_epi32((int32_t)cfs[j]);
        for (r = 0; r < LA_NR/16; ++r) {
            const __m512i prodv = _mm512_mullo_epi32(mulv[r], cfv);
            const __m512i tv    = _mm512_loadu_si512((void *)(t+16*r));
            const __mmask16 bv  = _mm512_cmple_epu32_mask(tv, prodv);
            const __m512i resv  = _mm512_sub_epi32(tv, prodv);
            _mm512_storeu_si512((void *)(t+16*r),
                    _mm512_mask_add_epi32(resv, bv, resv, mod2v));
        }
    }
#elif LA_ACC_BITS == 32 && defined HAVE_AVX2
    __m256i mulv[LA_NR/8];
    for (r = 0; r < LA_NR/8; ++r) {
        mulv[r] = _mm256_loadu_si256((__m256i *)(mlt+8*r));
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const __m256i cfv = _mm256_set1_epi32((int32_t)cfs[j]);
        for (r = 0; r < LA_NR/8; ++r) {
            const __m256i prodv = _mm256_mullo_epi32(mulv[r], cfv);
            const __m256i tv    = _mm256_loadu_si256((__m256i *)(t+8*r));
            const __m256i bv    = _mm256_cmpeq_epi32(
                    _mm256_min_epu32(tv, prodv), tv);
            _mm256_storeu_si256((__m256i *)(t+8*r), _mm256_add_epi32(
                        _mm256_sub_epi32(tv, prodv),
                        _mm256_and_si256(bv, mod2v)));
        }
    }
#elif LA_ACC_BITS == 32 && defined __aarch64__
    uint32x4_t mulv[LA_NR/4];
    for (r = 0; r < LA_NR/4; ++r) {
        mulv[r] = vld1q_u32(mlt+4*r);
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t           = dr + (uint64_t)LA_NR * ds[j];
        const uint32x4_t cfv  = vdupq_n_u32((uint32_t)cfs[j]);
        for (r = 0; r < LA_NR/4; ++r) {
            const uint32x4_t prodv  = vmulq_u32(mulv[r], cfv);
            const uint32x4_t tv     = vld1q_u32(t+4*r);
            const uint32x4_t bv     = vcleq_u32(tv, prodv);
            vst1q_u32(t+4*r, vaddq_u32(vsubq_u32(tv, prodv),
                        vandq_u32(bv, mod2v)));
        }
    }
#elif LA_ACC_BITS == 16 || LA_ACC_BITS == 32
    LA_ACC_T mul[LA_NR];
    for (r = 0; r < LA_NR; ++r) {
        mul[r] = mlt[r];
    }
    for (j = 0; j < len; ++j) {
        LA_ACC_T *t       = dr + (uint64_t)LA_NR * ds[j];
        const LA_ACC_T c  = (LA_ACC_T)cfs[j];
        for (r = 0; r < LA_NR; ++r) {
            const LA_ACC_T prod = (LA_ACC_T)(mul[r] * c);
            t[r] = (LA_ACC_T)(t[r] - prod
                    + (t[r] <= prod ? (LA_ACC_T)mod2 : 0));
        }
    }
#elif defined HAVE_AVX512_F
    __m512i mulv[LA_NR/8];
    for (r = 0; r < LA_NR/8; ++r) {
        mulv[r] = _mm512_loadu_si512((void *)(mlt+8*r));
    }
    for (j = 0; j < len; ++j) {
        int64_t *t        = dr + (uint64_t)LA_NR * ds[j];
        const __m512i cfv = _mm512_set1_epi64((int64_t)cfs[j]);
        for (r = 0; r < LA_NR/8; ++r) {
            __m512i prodv = _mm512_mul_epu32(mulv[r], cfv);
            __m512i resv  = _mm512_sub_epi64(
                    _mm512_loadu_si512((void *)(t+8*r)), prodv);
            const __mmask8 cmpv = _mm512_cmpgt_epi64_mask(zerov, resv);
            resv  = _mm512_mask_add_epi64(resv, cmpv, resv, mod2v);
            _mm512_storeu_si512((void *)(t+8*r), resv);
        }
    }
#elif defined HAVE_AVX2
    __m256i mulv[LA_NR/4];
    for (r = 0; r < LA_NR/4; ++r) {
        mulv[r] = _mm256_loadu_si256((__m256i *)(mlt+4*r));
    }
    for (j = 0; j < len; ++j) {
        int64_t *t        = dr + (uint64_t)LA_NR * ds[j];
        const __m256i cfv = _mm256_set1_epi64x((int64_t)cfs[j]);
        for (r = 0; r < LA_NR/4; ++r) {
            __m256i prodv = _mm256_mul_epu32(mulv[r], cfv);
            __m256i resv  = _mm256_sub_epi64(
                    _mm256_loadu_si256((__m256i *)(t+4*r)), prodv);
            resv  = _mm256_add_epi64(resv, _mm256_and_si256(
                        _mm256_cmpgt_epi64(zerov, resv), mod2v));
            _mm256_storeu_si256((__m256i *)(t+4*r), resv);
        }
    }
#elif defined __aarch64__
    uint32x2_t mulv[LA_NR/2];
    for (r = 0; r < LA_NR/2; ++r) {
        mulv[r] = vmovn_u64(vld1q_u64((const uint64_t *)(mlt+2*r)));
    }
    for (j = 0; j < len; ++j) {
        int64_t *t            = dr + (uint64_t)LA_NR * ds[j];
        const uint32x2_t cfv  = vdup_n_u32((uint32_t)cfs[j]);
        for (r = 0; r < LA_NR/2; ++r) {
            int64x2_t resv  = vsubq_s64(vld1q_s64(t+2*r),
                    vreinterpretq_s64_u64(vmull_u32(mulv[r], cfv)));
            const int64x2_t mask = vreinterpretq_s64_u64(vcltzq_s64(resv));
            resv  = vaddq_s64(resv, vandq_s64(mask, mod2v));
            vst1q_s64(t+2*r, resv);
        }
    }
#else
    int64_t mul[LA_NR];
    for (r = 0; r < LA_NR; ++r) {
        mul[r] = mlt[r];
    }
    for (j = 0; j < len; ++j) {
        int64_t *t  = dr + (uint64_t)LA_NR * ds[j];
        const int64_t c = (int64_t)cfs[j];
        for (r = 0; r < LA_NR; ++r) {
            t[r] -= mul[r] * c;
            t[r] += (t[r] >> 63) & mod2;
        }
    }
#endif
}
#endif

#ifndef LA_WIDE
/* Reduces LA_NR rows at once by the known pivots pivs[sc],...,
 * pivs[ncl-1]. The dense rows are interleaved in dr, i.e. dr[LA_NR*c+r]
 * is the entry of row r in column c, so applying a pivot updates all
 * rows with one vector operation per term of the pivot. The remainders
 * of the rows live in the columns ncl,...,ncols-1, they are written to
 * drs[0],...,drs[LA_NR-1] as dense rows of length ncr, NULL for zero
 * remainders. If drs is NULL, the remainders are left in dr. If rbas is
 * not NULL, the pivots used for row r are marked in the reducer bit
 * array rbas[r] for the tracer, rbas[r] may be NULL if row r is zero.
 * If ec > ncl, the new pivots pivs[ncl],...,pivs[ec-1] which are there
 * (other threads may add them meanwhile) are applied as well, the
 * remainders keep their entries in the columns of the missing ones.
 * The entries of dr are kept in [0,p^2], for LA_ACC_BITS < 64 a borrow
 * in t - m*c, i.e. t <= m*c, is corrected by adding p^2. With
 * LA_ACC_REDUCED they are kept in [0,p): with s = LA_MP_SHIFT,
 * m' = floor(m*2^s/p) and q = floor(m'*c/2^s) we get m*c - q*p in [0,2p),
 * see V. Shoup, NTL, which is reduced to [0,p) before it is subtracted.
 * With LA_FF(acc_lazy) the entries are kept in [0,2p) instead:
 * m*c - q*p is subtracted without that reduction and a borrow is
 * corrected by adding 2p, found as t < m*c where that is one comparison,
 * else by the minimum of t - m*c and t - m*c + 2p, which needs 4p <= 2^32.
 * The multipliers are reduced to [0,p) when their column is reached, as
 * they are without LA_ACC_REDUCED. */
static void LA_FF(reduce_dense_rows_by_known_pivots)(
        LA_ACC_T *dr,
        LA_CF_T **drs,
        rba_t * const * const rbas,
        const mat_t * const mat,
        hm_t * const * const pivs,
        const len_t sc,
        const len_t ec,
        const uint64_t fc
        )
{
    len_t i, r;

    const len_t ncl     = mat->ncl;
    const len_t ncols   = mat->nc;
    const uint64_t bm   = barrett_multiplier(fc);
    LA_CF_T * const * const mcf = mat->LA_CF;
    /* floor(2^64/p) up to one, for computing the m' (0 if unused) */
    const uint64_t pinv = LA_FF(shoup_pinv)(fc);
    const int lazy      = LA_FF(acc_lazy)(fc);

    for (i = sc; i < ec; ++i) {
        LA_ACC_T *d = dr + (uint64_t)LA_NR * i;
        int64_t nz = 0;
        for (r = 0; r < LA_NR; ++r) {
            if (d[r] != 0) {
                d[r] = (LA_ACC_T)barrett_reduce((uint64_t)d[r], fc, bm);
            }
            nz |= d[r];
        }
        if (nz == 0) {
            continue;
        }
        if (i >= ncl) {
            /* a new pivot which is already there, the rows keep their
             * entries in the other columns of the new pivots */
            if (__atomic_load_n(pivs + i, __ATOMIC_ACQUIRE) == NULL) {
                continue;
            }
        } else if (pivs[i] == NULL) {
            for (r = 0; r < LA_NR; ++r) {
                d[r] = 0;
            }
            continue;
        }
        if (rbas != NULL && i < ncl) {
            for (r = 0; r < LA_NR; ++r) {
                if (d[r] != 0) {
                    rbas[r][i/32] |= 1U << (i % 32);
                }
            }
        }
        const hm_t * const piv  = pivs[i];
        const LA_CF_T * const cfs = mcf[piv[COEFFS]];
        const len_t len         = piv[LENGTH];
        const hm_t * const ds   = piv + OFFSET;
        if (lazy == 2) {
            LA_FF(submul_interleaved_rows)(dr, d, cfs, ds, len, fc, pinv, 2);
        } else if (lazy) {
            LA_FF(submul_interleaved_rows)(dr, d, cfs, ds, len, fc, pinv, 1);
        } else {
            LA_FF(submul_interleaved_rows)(dr, d, cfs, ds, len, fc, pinv, 0);
        }
        for (r = 0; r < LA_NR; ++r) {
            d[r] = 0;
        }
    }
    if (drs == NULL) {
        return;
    }
    const len_t ncr = ncols - ncl;
    for (r = 0; r < LA_NR; ++r) {
        LA_CF_T *row = NULL;
        for (i = ncl; i < ncols; ++i) {
            LA_ACC_T *d = dr + (uint64_t)LA_NR * i + r;
            if (*d == 0) {
                continue;
            }
            const LA_CF_T c = (LA_CF_T)barrett_reduce((uint64_t)*d, fc, bm);
            *d = 0;
            if (c != 0) {
                if (row == NULL) {
                    row = (LA_CF_T *)calloc((uint64_t)ncr, sizeof(LA_CF_T));
                }
                row[i-ncl] = c;
            }
        }
        drs[r] = row;
    }
}

/* load 4 resp. 8 coefficients as 64 bit integers */
#if defined HAVE_AVX512_F
static inline __m512i LA_FF(load_cfs_8)(
        const LA_CF_T * const p
        )
{
    if (sizeof(LA_CF_T) == 4) {
        return _mm512_cvtepu32_epi64(_mm256_loadu_si256((__m256i *)p));
    }
    if (sizeof(LA_CF_T) == 2) {
        return _mm512_cvtepu16_epi64(_mm_loadu_si128((__m128i *)p));
    }
    return _mm512_cvtepu8_epi64(_mm_loadl_epi64((__m128i *)p));
}
#elif defined HAVE_AVX2
static inline __m256i LA_FF(load_cfs_4)(
        const LA_CF_T * const p
        )
{
    if (sizeof(LA_CF_T) == 4) {
        return _mm256_cvtepu32_epi64(_mm_loadu_si128((__m128i *)p));
    }
    if (sizeof(LA_CF_T) == 2) {
        return _mm256_cvtepu16_epi64(_mm_loadl_epi64((__m128i *)p));
    }
    int32_t v;
    memcpy(&v, p, sizeof(int32_t));
    return _mm256_cvtepu8_epi64(_mm_cvtsi32_si128(v));
}
#endif

/* number of rows reduced together in LA_FF(interreduce_dense_matrix) */
#define LA_NRB 2
#ifndef LA_NRP
#define LA_NRP 4
#endif

/* Reduces the nr <= LA_NRB dense rows rows[0],...,rows[nr-1], whose pivots
 * are in the columns rc[0],...,rc[nr-1], by the nb pivots
 * dm[bpc[0]],...,dm[bpc[nb-1]] with rc[r] < bpc[0] < ... < bpc[nb-1].
 * The rows of dm are dense and start at their pivot column, i.e. rows[r]
 * has ncr-rc[r] entries. The pivots have to be zero in the pivot columns
 * of each other, so the coefficients of the rows in all pivot columns
 * can be used as multipliers without updating them in between. Each
 * loaded part of a pivot is applied to all rows. dr is a buffer for
 * LA_NRB*ncr entries. */
static void LA_FF(reduce_dense_rows_by_dense_block)(
        LA_CF_T **rows,
        const len_t * const rc,
        len_t nr,
        const len_t * const bpc,
        const len_t nb,
        LA_CF_T * const * const dm,
        const len_t ncr,
        const uint64_t fc,
        int64_t *dr
        )
{
    len_t i, j, r;
    LA_CF_T *rs[LA_NRB];
    int64_t *drs[LA_NRB];

    /* skip the rows which are zero in all pivot columns of the block */
    len_t n = 0;
    for (r = 0; r < nr; ++r) {
        LA_CF_T * const row = rows[r] - rc[r];
        for (i = 0; i < nb; ++i) {
            if (row[bpc[i]] != 0) {
                break;
            }
        }
        if (i < nb) {
            rs[n]   = row;
            drs[n]  = dr + (uint64_t)n * ncr;
            n++;
        }
    }
    if (n == 0) {
        return;
    }
    nr = n;
    const len_t fb      = bpc[0];
    const int64_t mod2  = (int64_t)fc * fc;
    const uint64_t bm   = barrett_multiplier(fc);

    for (r = 0; r < nr; ++r) {
        for (j = fb; j < ncr; ++j) {
            drs[r][j] = (int64_t)rs[r][j];
        }
    }
    /* the loops below always handle LA_NRB rows, missing rows get the
     * multiplier zero and a scratch row in dr */
    for (r = nr; r < LA_NRB; ++r) {
        drs[r]  = dr + (uint64_t)r * ncr;
    }
#if defined HAVE_AVX512_F
    const __m512i zerov = _mm512_setzero_si512();
    const __m512i mod2v = _mm512_set1_epi64(mod2);
#elif defined HAVE_AVX2
    const __m256i zerov = _mm256_setzero_si256();
    const __m256i mod2v = _mm256_set1_epi64x(mod2);
#elif defined __aarch64__
    const int64x2_t mod2v = vdupq_n_s64(mod2);
#endif
    for (i = 0; i < nb; ++i) {
        const len_t c = bpc[i];
        int64_t mul[LA_NRB] = {0};
        int64_t nz = 0;
        for (r = 0; r < nr; ++r) {
            mul[r]  = (int64_t)rs[r][c];
            nz      |= mul[r];
        }
        if (nz == 0) {
            continue;
        }
        const LA_CF_T * const piv = dm[c] - c;
        j = c;
#if defined HAVE_AVX512_F
        __m512i mulv[LA_NRB];
        for (r = 0; r < LA_NRB; ++r) {
            mulv[r] = _mm512_set1_epi64(mul[r]);
        }
        for (; j + 8 <= ncr; j += 8) {
            const __m512i cfv = LA_FF(load_cfs_8)(piv+j);
            for (r = 0; r < LA_NRB; ++r) {
                __m512i resv  = _mm512_sub_epi64(
                        _mm512_loadu_si512((void *)(drs[r]+j)),
                        _mm512_mul_epu32(mulv[r], cfv));
                const __mmask8 cmpv = _mm512_cmpgt_epi64_mask(zerov, resv);
                resv  = _mm512_mask_add_epi64(resv, cmpv, resv, mod2v);
                _mm512_storeu_si512((void *)(drs[r]+j), resv);
            }
        }
#elif defined HAVE_AVX2
        __m256i mulv[LA_NRB];
        for (r = 0; r < LA_NRB; ++r) {
            mulv[r] = _mm256_set1_epi64x(mul[r]);
        }
        for (; j + 4 <= ncr; j += 4) {
            const __m256i cfv = LA_FF(load_cfs_4)(piv+j);
            for (r = 0; r < LA_NRB; ++r) {
                __m256i resv  = _mm256_sub_epi64(
                        _mm256_loadu_si256((__m256i *)(drs[r]+j)),
                        _mm256_mul_epu32(mulv[r], cfv));
                resv  = _mm256_add_epi64(resv, _mm256_and_si256(
                            _mm256_cmpgt_epi64(zerov, resv), mod2v));
                _mm256_storeu_si256((__m256i *)(drs[r]+j), resv);
            }
        }
#elif defined __aarch64__
        uint32x2_t mulv[LA_NRB];
        for (r = 0; r < LA_NRB; ++r) {
            mulv[r] = vdup_n_u32((uint32_t)mul[r]);
        }
        for (; j + 2 <= ncr; j += 2) {
            const uint32x2_t cfv  = vcreate_u32(
                    (uint64_t)piv[j] | ((uint64_t)piv[j+1] << 32));
            for (r = 0; r < LA_NRB; ++r) {
                int64x2_t resv  = vsubq_s64(vld1q_s64(drs[r]+j),
                        vreinterpretq_s64_u64(vmull_u32(mulv[r], cfv)));
                const int64x2_t mask = vreinterpretq_s64_u64(vcltzq_s64(resv));
                resv  = vaddq_s64(resv, vandq_s64(mask, mod2v));
                vst1q_s64(drs[r]+j, resv);
            }
        }
#endif
        for (; j < ncr; ++j) {
            for (r = 0; r < LA_NRB; ++r) {
                drs[r][j] -=  mul[r] * piv[j];
                drs[r][j] +=  (drs[r][j] >> 63) & mod2;
            }
        }
    }
    for (r = 0; r < nr; ++r) {
        for (j = fb; j < ncr; ++j) {
            rs[r][j] = (LA_CF_T)barrett_reduce((uint64_t)drs[r][j], fc, bm);
        }
    }
}


/* As LA_FF(reduce_dense_rows_by_dense_block), but on packed rows: the row
 * of the pivot with index i (among the n pivots, in the order of their
 * columns) is stored as its lead coefficient, then its entries in the
 * columns of the pivots i+1,...,n-1, then its entries in the non-pivot
 * columns right of its lead, the first of which is the st[i]-th non-pivot
 * column. The pivots of a block are zero in the pivot columns of each
 * other and of the pivots right of the block, so a pivot only changes the
 * non-pivot columns of a row, and the entries of a row in the pivot
 * columns of a block are the multipliers. The entries of the rows in the
 * pivot columns of the block are not changed, they are not read anymore.
 * dr is a buffer for LA_NRB*nnp entries. */
static void LA_FF(reduce_packed_rows_by_dense_block)(
        LA_CF_T **rows,
        const len_t * const ri,
        len_t nr,
        const len_t b0,
        const len_t b1,
        LA_CF_T * const * const prow,
        const len_t * const st,
        const len_t n,
        const len_t nnp,
        const uint64_t fc,
        int64_t *dr
        )
{
    len_t i, j, r;
    LA_CF_T *rp[LA_NRP];
    LA_CF_T *rn[LA_NRP];
    int64_t *drs[LA_NRP];

    /* skip the rows which are zero in all pivot columns of the block */
    len_t m = 0;
    for (r = 0; r < nr; ++r) {
        LA_CF_T * const row = rows[r] - ri[r];
        for (i = b0; i < b1; ++i) {
            if (row[i] != 0) {
                break;
            }
        }
        if (i < b1) {
            rp[m]   = row;
            rn[m]   = rows[r] + n - ri[r] - st[ri[r]];
            drs[m]  = dr + (uint64_t)m * nnp;
            m++;
        }
    }
    if (m == 0) {
        return;
    }
    nr = m;
    const len_t fb      = st[b0];
    const int64_t mod2  = (int64_t)fc * fc;
    const uint64_t bm   = barrett_multiplier(fc);

    for (r = 0; r < nr; ++r) {
        for (j = fb; j < nnp; ++j) {
            drs[r][j] = (int64_t)rn[r][j];
        }
    }
    for (r = nr; r < LA_NRP; ++r) {
        drs[r]  = dr + (uint64_t)r * nnp;
    }
#if defined HAVE_AVX512_F
    const __m512i zerov = _mm512_setzero_si512();
    const __m512i mod2v = _mm512_set1_epi64(mod2);
#elif defined HAVE_AVX2
    const __m256i zerov = _mm256_setzero_si256();
    const __m256i mod2v = _mm256_set1_epi64x(mod2);
#elif defined __aarch64__
    const int64x2_t mod2v = vdupq_n_s64(mod2);
#endif
    /* the columns are handled in tiles, so that the parts of the rows of a
     * tile stay in the first level cache while all pivots of the block are
     * applied to them */
    const len_t tw = 512;
    len_t j0;
    for (j0 = fb; j0 < nnp; j0 += tw) {
    const len_t je = j0 + tw < nnp ? j0 + tw : nnp;
    for (i = b0; i < b1; ++i) {
        if (st[i] >= je) {
            break;
        }
        int64_t mul[LA_NRP] = {0};
        int64_t nz = 0;
        for (r = 0; r < nr; ++r) {
            mul[r]  = (int64_t)rp[r][i];
            nz      |= mul[r];
        }
        if (nz == 0) {
            continue;
        }
        const LA_CF_T * const piv = prow[i] + n - i - st[i];
        j = st[i] > j0 ? st[i] : j0;
        if (sizeof(LA_CF_T) <= 2) {
            /* the products are below 2^32 and at most n < 2^31 of them
             * are added to an entry below fc, so the sums of the
             * negated products need no reduction */
            int64_t ng[LA_NRP];
            for (r = 0; r < LA_NRP; ++r) {
                ng[r] = mul[r] != 0 ? (int64_t)fc - mul[r] : 0;
            }
#if defined HAVE_AVX512_F
            __m512i ngv[LA_NRP];
            for (r = 0; r < LA_NRP; ++r) {
                ngv[r] = _mm512_set1_epi64(ng[r]);
            }
            for (; j + 8 <= je; j += 8) {
                const __m512i cfv = LA_FF(load_cfs_8)(piv+j);
                for (r = 0; r < LA_NRP; ++r) {
                    _mm512_storeu_si512((void *)(drs[r]+j), _mm512_add_epi64(
                                _mm512_loadu_si512((void *)(drs[r]+j)),
                                _mm512_mul_epu32(ngv[r], cfv)));
                }
            }
#elif defined HAVE_AVX2
            __m256i ngv[LA_NRP];
            for (r = 0; r < LA_NRP; ++r) {
                ngv[r] = _mm256_set1_epi64x(ng[r]);
            }
            for (; j + 4 <= je; j += 4) {
                const __m256i cfv = LA_FF(load_cfs_4)(piv+j);
                for (r = 0; r < LA_NRP; ++r) {
                    _mm256_storeu_si256((__m256i *)(drs[r]+j), _mm256_add_epi64(
                                _mm256_loadu_si256((__m256i *)(drs[r]+j)),
                                _mm256_mul_epu32(ngv[r], cfv)));
                }
            }
#endif
            for (; j < je; ++j) {
                for (r = 0; r < LA_NRP; ++r) {
                    drs[r][j] += ng[r] * piv[j];
                }
            }
            continue;
        }
#if defined HAVE_AVX512_F
        __m512i mulv[LA_NRP];
        for (r = 0; r < LA_NRP; ++r) {
            mulv[r] = _mm512_set1_epi64(mul[r]);
        }
        for (; j + 8 <= je; j += 8) {
            const __m512i cfv = LA_FF(load_cfs_8)(piv+j);
            for (r = 0; r < LA_NRP; ++r) {
                __m512i resv  = _mm512_sub_epi64(
                        _mm512_loadu_si512((void *)(drs[r]+j)),
                        _mm512_mul_epu32(mulv[r], cfv));
                const __mmask8 cmpv = _mm512_cmpgt_epi64_mask(zerov, resv);
                resv  = _mm512_mask_add_epi64(resv, cmpv, resv, mod2v);
                _mm512_storeu_si512((void *)(drs[r]+j), resv);
            }
        }
#elif defined HAVE_AVX2
        __m256i mulv[LA_NRP];
        for (r = 0; r < LA_NRP; ++r) {
            mulv[r] = _mm256_set1_epi64x(mul[r]);
        }
        for (; j + 4 <= je; j += 4) {
            const __m256i cfv = LA_FF(load_cfs_4)(piv+j);
            for (r = 0; r < LA_NRP; ++r) {
                __m256i resv  = _mm256_sub_epi64(
                        _mm256_loadu_si256((__m256i *)(drs[r]+j)),
                        _mm256_mul_epu32(mulv[r], cfv));
                resv  = _mm256_add_epi64(resv, _mm256_and_si256(
                            _mm256_cmpgt_epi64(zerov, resv), mod2v));
                _mm256_storeu_si256((__m256i *)(drs[r]+j), resv);
            }
        }
#elif defined __aarch64__
        uint32x2_t mulv[LA_NRP];
        for (r = 0; r < LA_NRP; ++r) {
            mulv[r] = vdup_n_u32((uint32_t)mul[r]);
        }
        for (; j + 2 <= je; j += 2) {
            const uint32x2_t cfv  = vcreate_u32(
                    (uint64_t)piv[j] | ((uint64_t)piv[j+1] << 32));
            for (r = 0; r < LA_NRP; ++r) {
                int64x2_t resv  = vsubq_s64(vld1q_s64(drs[r]+j),
                        vreinterpretq_s64_u64(vmull_u32(mulv[r], cfv)));
                const int64x2_t mask = vreinterpretq_s64_u64(vcltzq_s64(resv));
                resv  = vaddq_s64(resv, vandq_s64(mask, mod2v));
                vst1q_s64(drs[r]+j, resv);
            }
        }
#endif
        for (; j < je; ++j) {
            for (r = 0; r < LA_NRP; ++r) {
                drs[r][j] -=  mul[r] * piv[j];
                drs[r][j] +=  (drs[r][j] >> 63) & mod2;
            }
        }
    }
    }
    for (r = 0; r < nr; ++r) {
        for (j = fb; j < nnp; ++j) {
            rn[r][j] = (LA_CF_T)barrett_reduce((uint64_t)drs[r][j], fc, bm);
        }
    }
}

/* packs (pack != 0) resp. unpacks the dense row d of the pivot with index
 * i, see LA_FF(reduce_packed_rows_by_dense_block); pc are the n pivot
 * columns, the row has ncr-pc[i] entries, buf is a buffer for them. The
 * unpacked row is zero in the other pivot columns. */
static void LA_FF(pack_dense_row)(
        LA_CF_T *d,
        const len_t i,
        const len_t * const pc,
        const len_t n,
        const len_t ncr,
        LA_CF_T *buf,
        const int pack
        )
{
    const len_t c   = pc[i];
    const len_t len = ncr - c;
    len_t j, l, p = i + 1;
    LA_CF_T *np = buf + n - i;
    if (pack) {
        buf[0] = d[0];
        for (j = 1; j < len; ++j) {
            if (p < n && pc[p] == c + j) {
                buf[p - i] = d[j];
                p++;
            } else {
                *np++ = d[j];
            }
        }
        memcpy(d, buf, (uint64_t)len * sizeof(LA_CF_T));
    } else {
        memcpy(buf, d, (uint64_t)len * sizeof(LA_CF_T));
        l = 0;
        for (j = 1; j < len; ++j) {
            if (p < n && pc[p] == c + j) {
                d[j] = 0;
                p++;
            } else {
                d[j] = np[l++];
            }
        }
    }
}
#endif /* LA_WIDE */

/* Interreduces the dense rows dm[0],...,dm[ncr-1] (NULL if there is no
 * pivot in this column), each row starts at its pivot column and has a
 * leading coefficient of 1. The pivots are handled in blocks from the
 * right to the left: the rows of a block are interreduced, afterwards
 * all rows left of the block are reduced by the pivots of the block in
 * parallel. The result is the reduced row echelon form, so it does not
 * depend on the number of threads. */
static LA_CF_T **LA_FF(interreduce_dense_matrix)(
        LA_CF_T **dm,
        const len_t ncr,
        const uint64_t fc,
        const int32_t nthrds
        )
{
    len_t i, n = 0;
    int64_t t;
    const len_t bs = 64;

    len_t *pc = (len_t *)malloc((uint64_t)ncr * sizeof(len_t));
    for (i = 0; i < ncr; ++i) {
        if (dm[i] != NULL) {
            pc[n++] = i;
        }
    }
    int64_t *dr = (int64_t *)malloc(
            (uint64_t)ncr * (LA_NRB > LA_NRP ? LA_NRB : LA_NRP) * nthrds
            * sizeof(int64_t));

#ifndef LA_WIDE
    /* the rows are packed, the reductions only touch the non-pivot
     * columns, see LA_FF(reduce_packed_rows_by_dense_block) */
    if (n > 1) {
        const len_t nnp = ncr - n;
        len_t *st = (len_t *)malloc((uint64_t)n * sizeof(len_t));
        LA_CF_T **prow = (LA_CF_T **)malloc((uint64_t)n * sizeof(LA_CF_T *));
        for (i = 0; i < n; ++i) {
            st[i]   = pc[i] - i;
            prow[i] = dm[pc[i]];
        }
#pragma omp parallel for num_threads(nthrds) private(t) schedule(dynamic, 16)
        for (t = 0; t < (int64_t)n; ++t) {
            LA_CF_T *buf = (LA_CF_T *)(dr + (uint64_t)omp_get_thread_num() * ncr * LA_NRP);
            LA_FF(pack_dense_row)(prow[t], (len_t)t, pc, n, ncr, buf, 1);
        }
        len_t e = n;
        while (e > 1) {
            const len_t s = e > bs ? e - bs : 0;
            for (t = (int64_t)e-2; t >= (int64_t)s; --t) {
                const len_t ri = (len_t)t;
                LA_FF(reduce_packed_rows_by_dense_block)(prow+t, &ri, 1,
                        ri+1, e, prow, st, n, nnp, fc, dr);
            }
            const int64_t ng = ((int64_t)s + LA_NRP - 1) / LA_NRP;
#pragma omp parallel for num_threads(nthrds) private(t) schedule(dynamic, 2)
            for (t = 0; t < ng; ++t) {
                int64_t *drl = dr + (uint64_t)omp_get_thread_num() * ncr * LA_NRP;
                const len_t f = (len_t)t * LA_NRP;
                const len_t l = f + LA_NRP < s ? LA_NRP : s - f;
                len_t ri[LA_NRP];
                for (len_t r = 0; r < l; ++r) {
                    ri[r] = f + r;
                }
                LA_FF(reduce_packed_rows_by_dense_block)(prow+f, ri, l,
                        s, e, prow, st, n, nnp, fc, drl);
            }
            e = s;
        }
#pragma omp parallel for num_threads(nthrds) private(t) schedule(dynamic, 16)
        for (t = 0; t < (int64_t)n; ++t) {
            LA_CF_T *buf = (LA_CF_T *)(dr + (uint64_t)omp_get_thread_num() * ncr * LA_NRP);
            LA_FF(pack_dense_row)(prow[t], (len_t)t, pc, n, ncr, buf, 0);
        }
        free(prow);
        free(st);
        free(dr);
        free(pc);
        return dm;
    }
#endif
    len_t e = n;
    while (e > 1) {
        const len_t s = e > bs ? e - bs : 0;
        /* interreduce the rows of the block */
        for (t = (int64_t)e-2; t >= (int64_t)s; --t) {
            LA_FF(reduce_dense_rows_by_dense_block)(dm+pc[t], pc+t, 1,
                    pc+t+1, e-1-(len_t)t, dm, ncr, fc, dr);
        }
        /* reduce all rows left of the block by the block, LA_NRB rows
         * at once */
        const int64_t ng = ((int64_t)s + LA_NRB - 1) / LA_NRB;
#pragma omp parallel for num_threads(nthrds) private(t) schedule(dynamic, 2)
        for (t = 0; t < ng; ++t) {
            int64_t *drl = dr + (uint64_t)omp_get_thread_num() * ncr * LA_NRB;
            const len_t f = (len_t)t * LA_NRB;
            const len_t l = f + LA_NRB < s ? LA_NRB : s - f;
            LA_CF_T *rows[LA_NRB];
            for (len_t r = 0; r < l; ++r) {
                rows[r] = dm[pc[f+r]];
            }
            LA_FF(reduce_dense_rows_by_dense_block)(rows, pc+f, l,
                    pc+s, e-s, dm, ncr, fc, drl);
        }
        e = s;
    }
    free(dr);
    free(pc);
    return dm;
}

/* Interreduces the new pivots pivs[ncl],...,pivs[ncl+ncr-1] as dense rows
 * if they are dense enough and stores them in mat->tr from the right to
 * the left. Returns 0 if the pivots are too sparse, they are not changed
 * then. */
static int LA_FF(interreduce_new_pivots_dense)(
        mat_t *mat,
        hm_t **pivs,
        const len_t ncl,
        const len_t ncr,
        const uint64_t fc,
        const int32_t nthrds,
        len_t *npivsp
        )
{
    len_t i, j;
    uint64_t nnz = 0, dsz = 0;
    len_t n = 0;

    for (i = 0; i < ncr; ++i) {
        if (pivs[ncl+i] != NULL) {
            n++;
            nnz += pivs[ncl+i][LENGTH];
            dsz += ncr - i;
        }
    }
    if (n < 2 || 4 * nnz < dsz) {
        return 0;
    }
    LA_CF_T **dm  = (LA_CF_T **)calloc((uint64_t)ncr, sizeof(LA_CF_T *));
    hm_t *hdr     = (hm_t *)malloc((uint64_t)ncr * OFFSET * sizeof(hm_t));
    for (i = 0; i < ncr; ++i) {
        hm_t *row = pivs[ncl+i];
        if (row == NULL) {
            continue;
        }
        memcpy(hdr + (uint64_t)i * OFFSET, row, OFFSET * sizeof(hm_t));
        LA_CF_T *cfs  = mat->LA_CF[row[COEFFS]];
        dm[i]         = (LA_CF_T *)calloc((uint64_t)(ncr-i), sizeof(LA_CF_T));
        const hm_t * const ds = row + OFFSET;
        for (j = 0; j < row[LENGTH]; ++j) {
            dm[i][ds[j]-ncl-i] = cfs[j];
        }
        free(cfs);
        mat->LA_CF[row[COEFFS]] = NULL;
        free(row);
        pivs[ncl+i] = NULL;
    }
    dm = LA_FF(interreduce_dense_matrix)(dm, ncr, fc, nthrds);

    len_t npivs = 0;
    for (i = ncr; i > 0; --i) {
        LA_CF_T *d = dm[i-1];
        if (d == NULL) {
            continue;
        }
        const len_t len = ncr-i+1;
        len_t k = 0;
        for (j = 0; j < len; ++j) {
            k += d[j] != 0;
        }
        hm_t *row     = (hm_t *)malloc((uint64_t)(k+OFFSET) * sizeof(hm_t));
        LA_CF_T *cfs  = (LA_CF_T *)malloc((uint64_t)k * sizeof(LA_CF_T));
        memcpy(row, hdr + (uint64_t)(i-1) * OFFSET, OFFSET * sizeof(hm_t));
        hm_t *rs = row + OFFSET;
        k = 0;
        for (j = 0; j < len; ++j) {
            if (d[j] != 0) {
                rs[k]   = ncl+i-1+j;
                cfs[k]  = d[j];
                k++;
            }
        }
        row[PRELOOP]  = k % UNROLL;
        row[LENGTH]   = k;
        mat->LA_CF[row[COEFFS]] = cfs;
        pivs[ncl+i-1] = mat->tr[npivs++] = row;
        free(d);
    }
    free(dm);
    free(hdr);
    *npivsp = npivs;
    return 1;
}

/* Reduces random linear combinations of the rows upivs[b0], ...,
 * upivs[b1-1] by the pivots in pivs and adds the new pivots to pivs, until
 * zs combinations reduce to zero or all rows of the block gave a pivot.
 * The coefficients of the new pivots are stored in mat->LA_CF at bctr + b0
 * for the bctr-th new pivot of the block, or at *slot, which is then
 * incremented, if slot is not NULL. If maxp > 0 the block stops after
 * maxp + 1 new pivots and *stopped is set, otherwise it is not changed.
 * drl and mull are buffers of ncols and b1 - b0 entries, *dmp a buffer for
 * LA_NR combinations, allocated here if needed. Returns the number of new
 * pivots if maxp > 0. */
#if defined LA_DENSE_PIVOTS
/* A new pivot row which fills a fourth of its columns or more is also
 * kept as a dense array from its lead column on, it is added to the dense
 * rows with contiguous loads, see LA_FF(reduce_dense_row_by_known_pivots_sparse) */
static void LA_FF(add_dense_pivot)(
        mat_t *mat,
        const hm_t * const piv
        )
{
    if (mat->dnp == NULL) {
        return;
    }
    const len_t len = piv[LENGTH];
    const len_t sc  = piv[OFFSET];
    const len_t sp  = mat->nc - sc;
    if (len < 64 || 4 * (uint64_t)len < sp) {
        return;
    }
    cf16_t *d = (cf16_t *)calloc((uint64_t)sp + 8, sizeof(cf16_t));
    const cf16_t * const cfs = mat->cf_16[piv[COEFFS]];
    const hm_t * const ds    = piv + OFFSET;
    for (len_t j = 0; j < len; ++j) {
        d[ds[j]-sc] = cfs[j];
    }
    mat->dnp[piv[COEFFS]] = d;
}
#endif

static len_t LA_FF(probabilistic_reduce_block)(
        mat_t *mat,
        const bs_t * const bs,
        md_t *st,
        hm_t **pivs,
        hm_t * const * const upivs,
        const len_t b0,
        const len_t b1,
        int64_t *drl,
        int64_t *mull,
        LA_ACC_T **dmp,
        const int multi_rows,
        const len_t zs,
        len_t *slot,
        const len_t maxp,
        int *stopped
        )
{
    len_t j, k, l, m;
    len_t npb = 0;

    const len_t ncols   = mat->nc;
    const len_t ncl     = mat->ncl;
    const uint64_t fc   = st->fc;
    /* Why do we generate the random linear combinations so strangely?
     * We can have fc > 2^31, so shifting the result of random multiplier
     * and coefficient may lead to elements of size > 2^63 which cannot
     * be represented by int64_t anymore. Thus, for 32 bit primes,
     * LA_RANDOM_MULTIPLIER restricts the multiplier to < 2^15. Then,
     * after subtracting the multiplied values we have to check if at some
     * point the result gets negative as int64_t, i.e. if drl[i] >> 63 is 1.
     * If so, we add a corresponding multiple of fc. Again, if fc > 2^31 we cannot just
     * add fc * fc, but we have to restrict to fc/2 * fc.
     * Note: We cannot apply this trick to the reduction itself, there we
     * cannot restrict the multiplier to be < 2^31, so we have to handle the
     * fc > 2^31 case differently. */
#ifdef LA_WIDE
    const ff64_t f  = ff64_init(fc);
#else
    uint64_t tmp  = (uint64_t)fc * fc;
    while (tmp > pow(2,63)) {
      tmp -=  (uint64_t)(fc/2) * fc;
    }
    const int64_t mod2  = tmp;
#endif
    const int32_t nbl   = (int32_t)b1;
    const int32_t nrbl  = (int32_t)(b1 - b0);
    (void)ncl;
    if (mat->lz_n > 0) {
        /* rows to be reduced kept as headers, see lazy_tbr_row() */
        for (m = b0; m < b1; ++m) {
            hm_t *head  = upivs[m];
            ((hm_t **)upivs)[m] = lazy_tbr_row(mat, head);
            free(head);
        }
    }

        hm_t *npiv  = NULL;
        LA_CF_T *cfs;
        /* starting column, offset, coefficient array position in tmpcf */
        hm_t sc, cfp;
        len_t bctr  = 0;
        /* the block is done once zs combinations reduced to zero:
         * then all rows of the block reduce to zero with probability
         * at least 1 - 2^-30, see zs in
         * LA_FF(probabilistic_sparse_reduced_echelon_form) */
        len_t nz    = 0;
        /* the combinations start at the smallest lead term of the
         * rows of the block. As in the exact linear algebra, they are
         * only reduced together if the rows fill at least 1/32 of
         * their columns on average, otherwise the passes over all
         * columns of the interleaved combinations do not pay off. */
        hm_t bsc        = ncols;
        uint64_t blen   = 0;
        for (m = b0; m < (len_t)nbl; ++m) {
            if (upivs[m][OFFSET] < bsc) {
                bsc = upivs[m][OFFSET];
            }
            blen  +=  upivs[m][LENGTH];
        }
        const int batch = multi_rows
            && blen * 32 >= (uint64_t)nrbl * (ncols - bsc);
        /* the first combination is reduced on its own, most blocks
         * do not add a new pivot */
        while (bctr < nrbl && (batch == 0 || bctr == 0)) {
            cfp = slot != NULL ? *slot : bctr + b0;
            sc  = 0;

            /* fill random value array */
            for (j = 0; j < nrbl; ++j) {
                do {
                    mull[j] = LA_RANDOM_MULTIPLIER(fc);
                } while (mull[j] == 0);
            }
            /* generate one dense row as random linear combination
             * of the rows of the block */
            memset(drl, 0, (uint64_t)ncols * sizeof(int64_t));

            for (k = 0, m = b0; m < nbl; ++k, ++m) {
                npiv  = upivs[m];
                cfs   = bs->LA_CF[npiv[COEFFS]];
                const len_t os  = npiv[PRELOOP];
                const len_t len = npiv[LENGTH];
                const hm_t * const ds = npiv + OFFSET;
                sc    = sc < ds[0] ? sc : ds[0];
#ifdef LA_WIDE
                (void)os;
                (void)l;
                ff64_submul_sparse(drl, ds, cfs, len, (uint64_t)mull[k], &f);
#else
                for (l = 0; l < os; ++l) {
                    drl[ds[l]]  -=  mull[k] * cfs[l];
                    drl[ds[l]]  +=  (drl[ds[l]] >> 63) & mod2;
                }
                for (; l < len; l += UNROLL) {
                    drl[ds[l]]    -=  mull[k] * cfs[l];
                    drl[ds[l]]    +=  (drl[ds[l]] >> 63) & mod2;
                    drl[ds[l+1]]  -=  mull[k] * cfs[l+1];
                    drl[ds[l+1]]  +=  (drl[ds[l+1]] >> 63) & mod2;
                    drl[ds[l+2]]  -=  mull[k] * cfs[l+2];
                    drl[ds[l+2]]  +=  (drl[ds[l+2]] >> 63) & mod2;
                    drl[ds[l+3]]  -=  mull[k] * cfs[l+3];
                    drl[ds[l+3]]  +=  (drl[ds[l+3]] >> 63) & mod2;
                }
#endif
            }
            k     = 0;
            cfs   = NULL;
            npiv  = NULL;
            /* do the reduction */
            do {
                free(cfs);
                cfs = NULL;
                free(npiv);
                npiv  = NULL;
                npiv  = LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                        drl, mat, bs, pivs, sc, cfp, 0, 0, 0, st);
                if (!npiv) {
                    if (++nz >= zs) {
                        bctr  = nrbl;
                    }
                    break;
                }
                /* normalize coefficient array
                * NOTE: this has to be done here, otherwise the reduction may
                * lead to wrong results in a parallel computation since other
                * threads might directly use the new pivot once it is synced. */
                if (mat->LA_CF[npiv[COEFFS]][0] != 1) {
                    LA_FF(normalize_sparse_matrix_row)(
                            mat->LA_CF[npiv[COEFFS]], npiv[PRELOOP], npiv[LENGTH], st->fc);
                }
                cfs = mat->LA_CF[npiv[COEFFS]];
                sc  = npiv[OFFSET];
                k   = __sync_bool_compare_and_swap(&pivs[npiv[OFFSET]], NULL, npiv);
#if defined LA_DENSE_PIVOTS
                if (k) {
                    LA_FF(add_dense_pivot)(mat, npiv);
                }
#endif
            } while (!k);
            if (npiv != NULL) {
                bctr++;
                if (slot != NULL) {
                    (*slot)++;
                }
                if (maxp > 0 && ++npb > maxp) {
                    *stopped  = 1;
                    bctr      = nrbl;
                }
            }
        }
        if (batch && bctr < (len_t)nrbl) {
            if (*dmp == NULL) {
                *dmp = LA_FF(alloc_rows)(
                        (uint64_t)ncols * LA_NR);
            }
            LA_ACC_T *dm = *dmp;
#ifndef LA_WIDE
            const uint64_t pinv = LA_FF(shoup_pinv)(fc);
            const int lazy      = LA_FF(acc_lazy)(fc);
#endif
            while (bctr < (len_t)nrbl) {
                const len_t nl = (len_t)nrbl - bctr < LA_NR
                    ? (len_t)nrbl - bctr : LA_NR;
                /* generate the combinations in the lanes 0,...,nl-1 */
                for (k = 0, m = b0; m < (len_t)nbl; ++k, ++m) {
                    const hm_t * const r      = upivs[m];
                    const LA_CF_T * const cfs = bs->LA_CF[r[COEFFS]];
                    const hm_t * const ds     = r + OFFSET;
                    const len_t len           = r[LENGTH];
#ifdef LA_WIDE
                    uint64_t mm[LA_NR];
                    for (j = 0; j < nl; ++j) {
                        int64_t c;
                        do {
                            c = LA_RANDOM_MULTIPLIER(fc);
                        } while (c == 0);
                        mm[j] = ff64_mont((uint64_t)c, &f);
                    }
                    for (l = 0; l < len; ++l) {
                        int64_t *t = dm + (uint64_t)LA_NR * ds[l];
                        for (j = 0; j < nl; ++j) {
                            t[j] = ff64_submul(t[j], cfs[l], mm[j], &f);
                        }
                    }
#else
                    /* the lanes nl,...,LA_NR-1 get the multiplier 0 */
                    LA_ACC_T mc[LA_NR];
                    for (j = 0; j < LA_NR; ++j) {
                        mc[j] = 0;
                    }
                    for (j = 0; j < nl; ++j) {
                        int64_t c;
                        do {
                            c = LA_RANDOM_MULTIPLIER(fc);
                        } while (c == 0);
                        mc[j] = (LA_ACC_T)c;
                    }
                    if (lazy == 2) {
                        LA_FF(submul_interleaved_rows)(
                                dm, mc, cfs, ds, len, fc, pinv, 2);
                    } else if (lazy) {
                        LA_FF(submul_interleaved_rows)(
                                dm, mc, cfs, ds, len, fc, pinv, 1);
                    } else {
                        LA_FF(submul_interleaved_rows)(
                                dm, mc, cfs, ds, len, fc, pinv, 0);
                    }
#endif
                }
                /* the remainders are taken out of the lanes in one
                 * pass, they only have entries in the columns of new
                 * pivots */
                LA_CF_T *rems[LA_NR];
                /* the new pivots found so far are applied to the
                 * combinations as well */
                LA_FF(reduce_dense_rows_by_known_pivots)(
                        dm, rems, NULL, mat, pivs, bsc,
                        st->nf == 0 ? ncols : ncl, fc);
                len_t lane;
                for (lane = 0; lane < nl; ++lane) {
                    if (rems[lane] == NULL) {
                        /* the combination reduces to zero */
                        if (++nz >= zs) {
                            bctr  = nrbl;
                            break;
                        }
                        continue;
                    }
                    memset(drl, 0, (uint64_t)ncl * sizeof(int64_t));
                    for (j = ncl; j < ncols; ++j) {
                        drl[j] = (int64_t)rems[lane][j-ncl];
                    }
                    free(rems[lane]);
                    rems[lane] = NULL;
                    const hm_t cfp  = slot != NULL ? *slot : bctr + b0;
                    hm_t sc         = ncl;
                    hm_t *npiv      = NULL;
                    LA_CF_T *cfs    = NULL;
                    do {
                        free(cfs);
                        free(npiv);
                        npiv  = LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                                drl, mat, bs, pivs, sc, cfp, 0, 0, 0, st);
                        cfs   = NULL;
                        if (!npiv) {
                            break;
                        }
                        /* normalize before other threads may use it */
                        if (mat->LA_CF[npiv[COEFFS]][0] != 1) {
                            LA_FF(normalize_sparse_matrix_row)(
                                    mat->LA_CF[npiv[COEFFS]], npiv[PRELOOP],
                                    npiv[LENGTH], st->fc);
                        }
                        cfs = mat->LA_CF[npiv[COEFFS]];
                        sc  = npiv[OFFSET];
                        k   = __sync_bool_compare_and_swap(
                                &pivs[npiv[OFFSET]], NULL, npiv);
#if defined LA_DENSE_PIVOTS
                        if (k) {
                            LA_FF(add_dense_pivot)(mat, npiv);
                        }
#endif
                    } while (!k);
                    if (!npiv) {
                        if (++nz >= zs) {
                            bctr  = nrbl;
                            break;
                        }
                        continue;
                    }
                    bctr++;
                    if (slot != NULL) {
                        (*slot)++;
                    }
                    if (maxp > 0 && ++npb > maxp) {
                        *stopped  = 1;
                        bctr      = nrbl;
                        lane++;
                        break;
                    }
                }
                /* the block is done, free the remaining remainders */
                for (; lane < nl; ++lane) {
                    free(rems[lane]);
                }
            }
        }
    return npb;
}

#if defined LA_PB_RANGES && !defined LA_WIDE
/* NEOGB_FF_PB=0 turns LA_FF(probabilistic_reduce_ranges) off */
static inline int LA_FF(pb_ranges_wanted)(void)
{
    static int v = -1;
    if (v < 0) {
        const char *e = getenv("NEOGB_FF_PB");
        v = e != NULL ? atoi(e) : 1;
    }
    return v;
}

/* the least z with (fc-1)^z >= 2^64: the number of combinations of a range
 * of rows which have to reduce to zero in
 * LA_FF(probabilistic_reduce_ranges), 8 for 257, 5 for 2^15 < fc < 2^16
 * (65521: 65520^4 < 2^64), 4 for 2^16 < fc <= 2^(64/3)+1, 3 above. A range
 * is discarded wrongly with probability at most (fc-1)^-z <= 2^-64, a
 * computation with at most 2^-64 times the number of ranges tested. With
 * NEOGB_FF_PB=0 (and with -l 46 and one thread) the blocks of
 * LA_FF(probabilistic_reduce_block) are tested instead, see zs in
 * LA_FF(probabilistic_sparse_reduced_echelon_form): at most about 2^-30
 * per block. */
static inline len_t LA_FF(pb_zero_lanes)(
        const uint64_t fc
        )
{
    len_t z = 0;
    long double q = 1.0L;
    while (q < 18446744073709551616.0L) {
        q *= (long double)(fc - 1);
        z++;
    }
    return z;
}

/* rows of a block, blocks of the first range of a thread, and the factor
 * of the split of a range in LA_FF(probabilistic_reduce_ranges) */
#ifndef LA_PB_RBLOCK
#define LA_PB_RBLOCK 64
#define LA_PB_FIRST 4
#define LA_PB_SPLIT 32
#endif

/* -l 44 over GF(p): the rows to be reduced are handed out in ranges of
 * blocks, as in probabilistic_AB_CD_linear_algebra_gf2x(). For a range,
 * LA_NR random combinations of its rows with nonzero multipliers, uniform
 * in [1,fc-1], are reduced at once by the known pivots and the new pivots
 * which are there, see LA_FF(reduce_dense_rows_by_known_pivots), and each
 * remainder that is not zero is then reduced by the new pivots and
 * becomes a new pivot unless it reduces to zero. This is repeated with
 * new combinations until zneed combinations reduced to zero or the range
 * gave as many new pivots as it has rows. If a row r of the range does not
 * reduce to zero by the known and the new pivots in the end, each of
 * these combinations reduces to zero with probability at most 1/(fc-1):
 * its multipliers are independent of the pivots it is reduced by, the
 * pivots only grow, and if all multipliers but the one of r are fixed, at
 * most one multiplier of r makes the combination zero. So the result is
 * the one of the exact linear algebra with probability at least
 * 1 - (fc-1)^-zneed >= 1 - 2^-64 per range (the multipliers are uniform
 * up to a relative error below 2^-22), see LA_FF(pb_zero_lanes).
 * A range costs one reduction by the known pivots per LA_NR
 * combinations, whatever its number of rows, so the ranges of a thread
 * grow twice as large after each range, and after a round whose rows all
 * reduced to zero each thread takes one range with a share of the terms of
 * the rows. Rows kept as headers (NEOGB_LAZY_TBR) are made while the
 * combinations are formed and freed at once.
 * Making the combinations costs about as much as reducing them if the
 * rows have as many terms as the known pivots: if all combinations of a
 * reduction gave new pivots, a range whose rows have more than
 * 1/LA_PB_SPLIT of the terms of the known pivots goes on with its first
 * half only, its second half is a range of its own afterwards (combinations
 * of the whole range that reduced to zero count for the first half as
 * well: they are zero tests of each of its rows). The new pivots of the
 * range of rows rs, ..., re-1 keep their coefficients at rs, ..., re-1 in
 * mat->LA_CF. */
static void LA_FF(probabilistic_reduce_ranges)(
        mat_t *mat,
        const bs_t * const bs,
        md_t *st,
        hm_t **pivs,
        hm_t **upivs,
        const len_t zneed
        )
{
    const len_t ncols     = mat->nc;
    const len_t ncl       = mat->ncl;
    const len_t nrl       = mat->nrl;
    const uint64_t fc     = st->fc;
    const int32_t nthrds  = st->nthrds;
    const uint64_t pinv   = LA_FF(shoup_pinv)(fc);
    const int lazy        = LA_FF(acc_lazy)(fc);

    /* blocks of up to LA_PB_RBLOCK rows, at least one per thread: a
     * range costs one reduction of combinations if its rows reduce to
     * zero, whatever their number */
    len_t br = (nrl + (len_t)nthrds - 1) / (len_t)nthrds;
    br = br < 1 ? 1 : (br > LA_PB_RBLOCK ? LA_PB_RBLOCK : br);
    const len_t nbl = (nrl + br - 1) / br;
    len_t nextb = 0;
    /* after a round whose rows all reduced to zero the rows are split
     * between the threads in ranges of about the same number of terms
     * (the rows are sorted by their lead terms, their lengths differ a
     * lot): range k has the blocks eb[k], ..., eb[k+1]-1 */
    const int even = st->zt_prev_zero;
    len_t *eb = NULL;
    len_t nextr = 0;
    if (even) {
        uint64_t tt = 0;
        for (len_t i = 0; i < nrl; ++i) {
            tt += upivs[i][LENGTH];
        }
        eb = (len_t *)malloc(((uint64_t)nthrds + 1) * sizeof(len_t));
        eb[0] = 0;
        len_t k = 1;
        uint64_t acc = 0;
        for (len_t b = 0; b < nbl && k < (len_t)nthrds; ++b) {
            const len_t re = (b + 1) * br < nrl ? (b + 1) * br : nrl;
            for (len_t i = b * br; i < re; ++i) {
                acc += upivs[i][LENGTH];
            }
            while (k < (len_t)nthrds && acc * nthrds >= tt * k) {
                eb[k++] = b + 1;
            }
        }
        for (; k <= (len_t)nthrds; ++k) {
            eb[k] = nbl;
        }
    }
    /* the multipliers depend on the seed of the run */
    const uint64_t seed = ((uint64_t)rand() << 31) ^ (uint64_t)rand();
    /* the terms of the known pivots */
    uint64_t tpiv = 0;
    for (len_t i = 0; i < ncl; ++i) {
        if (pivs[i] != NULL) {
            tpiv += pivs[i][LENGTH];
        }
    }

#pragma omp parallel num_threads(nthrds)
    {
    LA_ACC_T *dm  = LA_FF(alloc_rows)((uint64_t)ncols * LA_NR);
    int64_t *drl  = (int64_t *)malloc((uint64_t)ncols * sizeof(int64_t));
    len_t s       = LA_PB_FIRST;
    /* the second halves of split ranges */
    len_t stb[64], stn[64];
    int sp = 0;
    for (;;) {
        len_t b0, nb;
        int half = 0;
        if (sp > 0) {
            sp--;
            b0    = stb[sp];
            nb    = stn[sp];
            half  = 1;
        } else if (even) {
            const len_t k = __atomic_fetch_add(&nextr, 1, __ATOMIC_RELAXED);
            if (k >= (len_t)nthrds) {
                break;
            }
            b0  = eb[k];
            nb  = eb[k+1] - eb[k];
            if (nb == 0) {
                continue;
            }
        } else {
            /* leave blocks for the other threads */
            const len_t nx  = __atomic_load_n(&nextb, __ATOMIC_RELAXED);
            const len_t rb  = nx < nbl ? (nbl - nx) / (len_t)nthrds : 0;
            len_t want      = s < rb ? s : rb;
            want            = want > 0 ? want : 1;
            b0  = __atomic_fetch_add(&nextb, want, __ATOMIC_RELAXED);
            if (b0 >= nbl) {
                break;
            }
            nb  = b0 + want <= nbl ? want : nbl - b0;
        }
        const len_t rs  = b0 * br;
        len_t re        = (b0 + nb) * br < nrl ? (b0 + nb) * br : nrl;
        len_t m, j, lane;

        /* the rows to be reduced may be kept as headers, see
         * lazy_tbr_row(): then each row is made when the combinations are
         * formed and freed right after, the header has its length */
        const int lzr = mat->lz_n > 0;
        hm_t bsc = ncols;
        uint64_t tr = 0;
        for (m = rs; m < re; ++m) {
            if (!lzr && upivs[m][OFFSET] < bsc) {
                bsc = upivs[m][OFFSET];
            }
            tr += upivs[m][LENGTH];
        }
        uint64_t rng = (0x9e3779b97f4a7c15ULL ^ seed)
            ^ ((uint64_t)(b0 + 1) * 0xbf58476d1ce4e5b9ULL)
            ^ ((uint64_t)nb * 0x94d049bb133111ebULL);
        rng = rng != 0 ? rng : 1;
        len_t nz = 0, nn = 0;
        while (nz < zneed && nn < re - rs) {
            /* the combinations in the lanes */
            for (m = rs; m < re; ++m) {
                hm_t * const r            = lzr
                    ? lazy_tbr_row(mat, upivs[m]) : upivs[m];
                const LA_CF_T * const cfs = bs->LA_CF[r[COEFFS]];
                const hm_t * const ds     = r + OFFSET;
                const len_t len           = r[LENGTH];
                LA_ACC_T mc[LA_NR];
                for (j = 0; j < LA_NR; ++j) {
                    rng ^= rng << 13;
                    rng ^= rng >> 7;
                    rng ^= rng << 17;
                    mc[j] = (LA_ACC_T)(1 + (rng >> 11) % (fc - 1));
                }
                if (lazy == 2) {
                    LA_FF(submul_interleaved_rows)(
                            dm, mc, cfs, ds, len, fc, pinv, 2);
                } else if (lazy) {
                    LA_FF(submul_interleaved_rows)(
                            dm, mc, cfs, ds, len, fc, pinv, 1);
                } else {
                    LA_FF(submul_interleaved_rows)(
                            dm, mc, cfs, ds, len, fc, pinv, 0);
                }
                if (lzr) {
                    bsc = ds[0] < bsc ? ds[0] : bsc;
                    free(r);
                }
            }
            const len_t nz0 = nz;
            /* the remainders stay in the lanes, reduced to [0,fc), see
             * LA_FF(reduce_dense_rows_by_known_pivots): no row is allocated
             * for them (with many threads the many short lived rows of
             * ncr entries kept freed memory in the arenas of malloc) */
            LA_FF(reduce_dense_rows_by_known_pivots)(
                    dm, NULL, NULL, mat, pivs, bsc, ncols, fc);
            uint64_t nzl = 0;
            for (j = ncl; j < ncols; ++j) {
                const LA_ACC_T * const d = dm + (uint64_t)LA_NR * j;
                for (lane = 0; lane < LA_NR; ++lane) {
                    nzl |= (uint64_t)(d[lane] != 0) << lane;
                }
            }
            for (lane = 0; lane < LA_NR && nz < zneed
                    && nn < re - rs; ++lane) {
                if (((nzl >> lane) & 1) == 0) {
                    nz++;
                    continue;
                }
                memset(drl, 0, (uint64_t)ncl * sizeof(int64_t));
                for (j = ncl; j < ncols; ++j) {
                    drl[j] = (int64_t)dm[(uint64_t)LA_NR * j + lane];
                }
                const hm_t cfp  = rs + nn;
                hm_t sc         = ncl;
                hm_t *npiv      = NULL;
                LA_CF_T *cfs    = NULL;
                int k           = 0;
                do {
                    free(cfs);
                    free(npiv);
                    npiv  = LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                            drl, mat, bs, pivs, sc, cfp, 0, 0, 0, st);
                    cfs   = NULL;
                    if (!npiv) {
                        break;
                    }
                    /* normalize before other threads may use it */
                    if (mat->LA_CF[npiv[COEFFS]][0] != 1) {
                        LA_FF(normalize_sparse_matrix_row)(
                                mat->LA_CF[npiv[COEFFS]], npiv[PRELOOP],
                                npiv[LENGTH], fc);
                    }
                    cfs = mat->LA_CF[npiv[COEFFS]];
                    sc  = npiv[OFFSET];
                    k   = __sync_bool_compare_and_swap(
                            &pivs[npiv[OFFSET]], NULL, npiv);
#if defined LA_DENSE_PIVOTS
                    if (k) {
                        LA_FF(add_dense_pivot)(mat, npiv);
                    }
#endif
                } while (!k);
                if (npiv == NULL) {
                    nz++;
                } else {
                    nn++;
                }
            }
            const int full = lane == LA_NR && nz == nz0;
            memset(dm + (uint64_t)LA_NR * ncl, 0,
                    (uint64_t)LA_NR * (ncols - ncl) * sizeof(LA_ACC_T));
            /* all combinations gave new pivots: the second half of a
             * large range is handled on its own later */
            if (full && nb > 1 && sp < 64 && (uint64_t)LA_PB_SPLIT * tr > tpiv) {
                const len_t h   = nb / 2;
                const len_t mid = (b0 + h) * br;
                if (mid - rs > nn) {
                    stb[sp] = b0 + h;
                    stn[sp] = nb - h;
                    sp++;
                    nb  = h;
                    re  = mid;
                    tr  = 0;
                    for (m = rs; m < re; ++m) {
                        tr += upivs[m][LENGTH];
                    }
                }
            }
        }
        for (m = rs; m < re; ++m) {
            free(upivs[m]);
            upivs[m] = NULL;
        }
        if (half) {
            continue;
        }
        /* the next range is twice as large */
        if (!even) {
            s = s < ((len_t)1 << 20) ? 2 * s : s;
        }
    }
    LA_FF(free_rows)(dm);
    free(drl);
    }
    free(eb);
}
#endif

/* rows by decreasing column of their lead terms */
static int LA_FF(row_lead_cmp_decreasing)(
        const void *a,
        const void *b
        )
{
    const hm_t x = (*(hm_t * const *)a)[OFFSET];
    const hm_t y = (*(hm_t * const *)b)[OFFSET];
    return (x < y) - (x > y);
}

static void LA_FF(probabilistic_sparse_reduced_echelon_form)(
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i = 0, j, k;

    const len_t ncols = mat->nc;
    const len_t nrl   = mat->nrl;
    const len_t ncr   = mat->ncr;
    const len_t ncl   = mat->ncl;

    /* we fill in all known lead terms in pivs */
    hm_t **pivs   = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
    /* known pivot rows in one block in the order of their lead terms */
    hm_t *kpivs   = NULL;
    if (mat->rr != NULL) {
        kpivs = reducer_rows_to_block(mat);
        memcpy(pivs, mat->rr, (uint64_t)mat->nru * sizeof(hm_t *));
    }
    j = nrl;
    for (i = 0; i < mat->nru; ++i) {
        /* reducer rows stored in the trace already hold j, see tc_t */
        mat->LA_CF[j] = bs->LA_CF[mat->rcf != NULL ? mat->rcf[i] : mat->rr[i][COEFFS]];
        if (mat->rcf == NULL) {
            mat->rr[i][COEFFS] = j;
        }
        ++j;
    }

#if defined LA_DENSE_PIVOTS
    mat->dnp = (cf16_t **)calloc((uint64_t)mat->nr, sizeof(cf16_t *));
#endif
    /* unkown pivot rows we have to reduce with the known pivots first */
    hm_t **upivs  = mat->tr;

    const uint64_t fc   = st->fc;
    /* the least number zs of combinations reducing to zero with
     * (fc-1)^zs >= 2^31, i.e. 2 for fc > 2^16. A block with a row that
     * does not reduce to zero is discarded with probability at most
     * (fc-1)^-zs <= 2^-31 for fc < 2^16, and (2^15-1)^-2, about 2^-30,
     * above, where LA_RANDOM_MULTIPLIER is below 2^15 (la_ff_32.c); a
     * computation with at most this times the number of blocks tested.
     * See LA_FF(pb_zero_lanes) for the ranges used by default. */
    len_t zs = 1;
    {
        long double q = (long double)(fc - 1);
        while (q < 2147483648.0L) {
            q *= (long double)(fc - 1);
            zs++;
        }
    }
    /* compute rows per block */
    /* A block costs zs reductions of a dense row if all its rows reduce to
     * zero, and one more for each new pivot, whatever the size of the
     * block. Thus the blocks of the zero rounds of bilinear systems are
     * 16 times larger than sqrt(nrl/3) rows would give, but there are
     * at least 2 per thread; NEOGB_PB_NBDIV sets the factor (1: the
     * former number of blocks). */
    len_t nb  = (len_t)(floor(sqrt(nrl/3)))+1;
    {
        double dv = 16.0;
        const char *e = getenv("NEOGB_PB_NBDIV");
        if (e && atof(e) >= 1.0) {
            dv = atof(e);
        }
        const len_t n2 = (len_t)((double)nb / dv);
        const len_t mn = 2 * (len_t)st->nthrds;
        nb = n2 < mn ? (nb < mn ? nb : mn) : n2;
    }
    const len_t rem = (nrl % nb == 0) ? 0 : 1;
    const len_t rpb = (nrl / nb) + rem;

    int64_t *dr   = (int64_t *)malloc(
        (uint64_t)(ncols) * st->nthrds * sizeof(int64_t));
    int64_t *mul  = (int64_t *)malloc(
        (uint64_t)(rpb) * st->nthrds * sizeof(int64_t));

    /* if there are enough rows and the first random linear combination of
     * a block gives a new pivot, the next up to LA_NR combinations of the
     * block are generated at once and reduced together by the known
     * pivots, see LA_FF(reduce_dense_rows_by_known_pivots). Afterwards
     * each remainder is reduced by the new pivots, as long as no
     * remainder becomes zero. The buffers for the combinations are
     * allocated by the threads when they need them. */
    const int multi_rows = st->nf == 0 && mat->nru > 0
        && LA_FF(rows_per_group)(nrl, st->nthrds) > 0;
    LA_ACC_T **drm = NULL;
    if (multi_rows) {
        drm = (LA_ACC_T **)calloc((uint64_t)st->nthrds, sizeof(LA_ACC_T *));
    }

#if defined LA_PB_RANGES && !defined LA_WIDE
    if (st->nf == 0 && st->laopt >= 44 && st->laopt <= 46
            && !(st->laopt == 46 && st->nthrds == 1)
            && LA_FF(pb_ranges_wanted)()) {
        LA_FF(probabilistic_reduce_ranges)(mat, bs, st, pivs, upivs,
                LA_FF(pb_zero_lanes)(fc));
    } else
#endif
    if (st->laopt == 46 && st->nthrds == 1) {
        /* the rows leading farthest right come first, in blocks of
         * LA_PB_BLOCK rows; a block after one that made no pivot has twice
         * its rows, a grown block stops after LA_PB_GROWN pivots and its
         * rows are taken again from its first in a block of LA_PB_BLOCK
         * rows. Thus rounds where most rows reduce to zero need only a few
         * combinations. */
        qsort(upivs, (uint64_t)nrl, sizeof(hm_t *),
                LA_FF(row_lead_cmp_decreasing));
        free(mul);
        mul = (int64_t *)malloc((uint64_t)(nrl > 0 ? nrl : 1) * sizeof(int64_t));
        len_t slot  = 0;
        len_t b0    = 0;
        len_t bsz   = LA_PB_BLOCK;
        while (b0 < nrl) {
            const len_t b1  = nrl - b0 > bsz ? b0 + bsz : nrl;
            int stopped     = 0;
            const len_t np  = LA_FF(probabilistic_reduce_block)(mat, bs, st,
                    pivs, upivs, b0, b1, dr, mul,
                    drm, multi_rows, zs, &slot,
                    b1 - b0 > LA_PB_BLOCK ? LA_PB_GROWN : nrl + 1, &stopped);
            if (stopped) {
                bsz = LA_PB_BLOCK;
                continue;
            }
            for (j = b0; j < b1; ++j) {
                free(upivs[j]);
                upivs[j]  = NULL;
            }
            bsz = np == 0 ? 2 * (b1 - b0) : LA_PB_BLOCK;
            b0  = b1;
        }
    } else {
    /* mo need to have any sharing dependencies on parallel computation,
     * no data to be synchronized at this step of the linear algebra */
#pragma omp parallel for num_threads(st->nthrds) \
    private(i, j) \
    schedule(dynamic)
    for (i = 0; i < nb; ++i) {
        int64_t *drl  = dr + (omp_get_thread_num() * (uint64_t)(ncols));
        int64_t *mull = mul + (omp_get_thread_num() * (uint64_t)(rpb));
        const len_t nbl = nrl > (i+1)*rpb ? (i+1)*rpb : nrl;
        if (nbl > i*rpb) {
            int stopped = 0;
            LA_FF(probabilistic_reduce_block)(mat, bs, st, pivs, upivs,
                    i*rpb, nbl, drl, mull,
                    drm != NULL ? drm + omp_get_thread_num() : NULL,
                    multi_rows, zs, NULL, 0, &stopped);
            for (j = i*rpb; j < nbl; ++j) {
                free(upivs[j]);
                upivs[j]  = NULL;
            }
        }
    }
    }
    free(mul);
    mul   = NULL;
    if (drm != NULL) {
        for (i = 0; i < (len_t)st->nthrds; ++i) {
            LA_FF(free_rows)(drm[i]);
        }
        free(drm);
    }

#if defined LA_DENSE_PIVOTS
    /* the pivots are reduced by each other below, their rows change */
    for (i = 0; i < mat->nr; ++i) {
        free(mat->dnp[i]);
    }
    free(mat->dnp);
    mat->dnp = NULL;
#endif
    /* we do not need the old pivots anymore */
    for (i = 0; i < ncl; ++i) {
        pivs[i] = NULL;
    }
    free(kpivs);
    kpivs = NULL;

    len_t npivs = 0; /* number of new pivots */

    dr      = realloc(dr, (uint64_t)ncols * sizeof(int64_t));
    mat->tr = realloc(mat->tr, (uint64_t)ncr * sizeof(hm_t *));

    /* interreduce new pivots */
    LA_CF_T *cfs;
    /* starting column, coefficient array position in tmpcf */
    hm_t sc, cfp;
    if (!LA_FF(interreduce_new_pivots_dense)(mat, pivs, ncl, ncr,
                st->fc, st->nthrds, &npivs)) {
        for (i = 0; i < ncr; ++i) {
            k = ncols-1-i;
            if (pivs[k]) {
                memset(dr, 0, (uint64_t)ncols * sizeof(int64_t));
                cfs = mat->LA_CF[pivs[k][COEFFS]];
                cfp = pivs[k][COEFFS];
                const len_t bi  = pivs[k][BINDEX];
                const len_t mh  = pivs[k][MULT];
                const len_t os  = pivs[k][PRELOOP];
                const len_t len = pivs[k][LENGTH];
                const hm_t * const ds = pivs[k] + OFFSET;
                sc  = ds[0];
                for (j = 0; j < os; ++j) {
                    dr[ds[j]] = (int64_t)cfs[j];
                }
                for (; j < len; j += UNROLL) {
                    dr[ds[j]]   = (int64_t)cfs[j];
                    dr[ds[j+1]] = (int64_t)cfs[j+1];
                    dr[ds[j+2]] = (int64_t)cfs[j+2];
                    dr[ds[j+3]] = (int64_t)cfs[j+3];
                }
                free(pivs[k]);
                free(cfs);
                pivs[k] = NULL;
                pivs[k] = mat->tr[npivs++] =
                    LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                            dr, mat, bs, pivs, sc, cfp, mh, bi, 0, st);
            }
        }
    }
    free(mat->rr);
    mat->rr = NULL;

    free(pivs);
    pivs  = NULL;

    free(dr);
    dr  = NULL;

    mat->tr = realloc(mat->tr, (uint64_t)npivs * sizeof(hi_t *));
    st->np = mat->np = mat->nr = mat->sz = npivs;
}

/* Reduces the row given by the columns cols and the coefficients cfs by
 * the pivots like LA_FF(reduce_dense_row_by_known_pivots_sparse), but
 * only visits the columns that are nonzero at some point: they are kept
 * in a min heap and processed in increasing order. For very sparse rows
 * this avoids clearing and scanning the dense row over all columns.
 * dr and mark have to be zero on all ncols columns and are zero again on
 * return, heap and rem need space for ncols entries. The products are
 * accumulated with the correction by fc^2 known from the 31 bit kernels,
 * which works for all supported field characteristics. */
static hm_t *LA_FF(reduce_sparse_row_by_pivots)(
        int64_t *dr,
        uint8_t *mark,
        hm_t *heap,
        hm_t *rem,
        const hm_t * const cols,
        const LA_CF_T * const cfs,
        const len_t len,
        mat_t *mat,
        hm_t * const *pivs,
        const hm_t tmp_pos, /* position of new coeffs array in tmpcf */
        const len_t mh,     /* multiplier hash for tracing */
        const len_t bi,     /* basis index of generating element */
        const len_t tr,     /* trace data? */
        md_t *st
        )
{
    len_t j, nh = 0, k = 0;
#ifdef LA_WIDE
    const ff64_t f      = ff64_init(st->fc);
#else
    const int64_t mod   = (int64_t)st->fc;
    const int64_t mod2  = (int64_t)st->fc * st->fc;
    const uint64_t bm   = barrett_multiplier(st->fc);
#endif
    const len_t ncl     = mat->ncl;
    LA_CF_T * const * const mcf = mat->LA_CF;
    rba_t *rba = tr > 0 ? mat->rba[tmp_pos] : NULL;

    for (j = 0; j < len; ++j) {
        dr[cols[j]]   = (int64_t)cfs[j];
        mark[cols[j]] = 1;
        push_column_to_heap(heap, &nh, cols[j]);
    }
    while (nh > 0) {
        const hm_t c  = pop_column_from_heap(heap, &nh);
        mark[c] = 0;
        if (dr[c] == 0) {
            continue;
        }
#ifdef LA_WIDE
        const int64_t mul = dr[c];
        const uint64_t mm = ff64_mont((uint64_t)mul, &f);
#else
        const int64_t mul = (int64_t)barrett_reduce((uint64_t)dr[c], mod, bm);
#endif
        if (mul == 0) {
            dr[c] = 0;
            continue;
        }
        if (pivs[c] == NULL) {
            dr[c]    = mul;
            rem[k++] = c;
            continue;
        }
        if (rba != NULL && c < ncl) {
            rba[c/32] |= 1U << (c % 32);
        }
        /* pivots are monic, their first column is c */
        const hm_t * const ds = pivs[c] + OFFSET;
        const LA_CF_T * const pcfs = mcf[pivs[c][COEFFS]];
        const len_t plen = pivs[c][LENGTH];
        dr[c] = 0;
        for (j = 1; j < plen; ++j) {
            const hm_t d = ds[j];
            if (mark[d] == 0) {
                mark[d] = 1;
                push_column_to_heap(heap, &nh, d);
            }
#ifdef LA_WIDE
            dr[d] = ff64_submul(dr[d], pcfs[j], mm, &f);
#else
            dr[d] -= mul * pcfs[j];
            dr[d] += (dr[d] >> 63) & mod2;
#endif
        }
    }
    if (k == 0) {
        return NULL;
    }

    hm_t *row   = (hm_t *)malloc((uint64_t)(k+OFFSET) * sizeof(hm_t));
    LA_CF_T *cf = (LA_CF_T *)malloc((uint64_t)k * sizeof(LA_CF_T));
    hm_t *rs    = row + OFFSET;
    for (j = 0; j < k; ++j) {
        rs[j]       = rem[j];
        cf[j]       = (LA_CF_T)dr[rem[j]];
        dr[rem[j]]  = 0;
    }
    row[BINDEX]   = bi;
    row[MULT]     = mh;
    row[COEFFS]   = tmp_pos;
    row[PRELOOP]  = k % UNROLL;
    row[LENGTH]   = k;
    mat->LA_CF[tmp_pos] = cf;

    return row;
}

/* For strong Groebner bases over the integers the computation modulo a
 * prime is the image of the integer computation as long as all pivots have
 * lead coefficients +-1, see st->zz_unit. lc is the lead coefficient of a
 * row which has become a pivot, before its normalization. */
static inline void LA_FF(check_unit_lead_coefficient)(
        md_t *st,
        const LA_CF_T lc
        )
{
    if (st->zz_unit != 0 && lc != 1 && (uint64_t)lc != st->fc - 1) {
        __atomic_store_n(&st->zz_nonunit, 1, __ATOMIC_RELAXED);
    }
}

static void LA_FF(exact_sparse_reduced_echelon_form)(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i = 0, j, k;
    hi_t sc = 0;    /* starting column */

    const len_t ncols = mat->nc;
    const len_t nrl   = mat->nrl;
    const len_t ncr   = mat->ncr;
    const len_t ncl   = mat->ncl;

    const int32_t nthrds = st->nthrds;

    len_t bad_prime = 0;

    /* we fill in all known lead terms in pivs */
    hm_t **pivs   = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
    j = nrl;
    for (i = 0; i < mat->nru; ++i) {
        /* reducer rows stored in the trace already hold j, see tc_t */
        mat->LA_CF[j] = bs->LA_CF[mat->rcf != NULL ? mat->rcf[i] : mat->rr[i][COEFFS]];
        if (mat->rcf == NULL) {
            mat->rr[i][COEFFS] = j;
        }
        ++j;
    }
    /* copy the known pivot rows into one block in the order of their
     * lead terms, the reduction applies them in this order */
    hm_t *kpivs = reducer_rows_to_block_opt(mat, 0);
    hm_t **kch  = NULL;
    if (kpivs == NULL && !mat->rin) {
        kch = copy_rows_to_chunks(mat->rr, mat->nru);
    }
    if (mat->nru > 0) {
        memcpy(pivs, mat->rr, (uint64_t)mat->nru * sizeof(hm_t *));
    }

    /* unkown pivot rows we have to reduce with the known pivots first */
    hm_t **upivs  = mat->tr;

    /* very sparse rows are reduced via a heap of their nonzero columns,
     * see LA_FF(reduce_sparse_row_by_pivots) */
    const int final       = st->in_final_reduction_step;
    /* in the final reduction step the basis elements are only reduced by
     * the known pivots (kpivs holds them alone) before they become new
     * pivots: the lead terms of the basis elements differ, the
     * interreduction of the new pivots below reduces them by each other
     * anyway. A row whose lead term became a pivot of another row in the
     * meantime is reduced by all pivots. */
    hm_t **kpv = NULL;
    if (final && st->nf == 0 && st->trace_level != APPLY_TRACER) {
        kpv = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
        memcpy(kpv, pivs, (uint64_t)ncols * sizeof(hm_t *));
    }
    const int sparse_rows = st->nf == 0;
    uint64_t apl = 1; /* average length of the known pivots */
    if (sparse_rows && mat->nru > 0) {
        for (i = 0; i < mat->nru; ++i) {
            apl += mat->rr[i][LENGTH];
        }
        apl = apl / mat->nru + 1;
    }

    int64_t *dr  = (int64_t *)calloc(
            (uint64_t)ncols * nthrds, sizeof(int64_t));
    uint8_t *mark = NULL;
    hm_t *heap    = NULL;
    hm_t *rem     = NULL;
    if (sparse_rows) {
        mark = (uint8_t *)calloc((uint64_t)ncols * nthrds, sizeof(uint8_t));
        heap = (hm_t *)malloc((uint64_t)ncols * nthrds * sizeof(hm_t));
        rem  = (hm_t *)malloc((uint64_t)ncols * nthrds * sizeof(hm_t));
    }
    /* the rows which fill at least 1/32 of their remaining columns are
     * first reduced by the known pivots in groups of LA_NR rows, see
     * LA_FF(reduce_dense_rows_by_known_pivots), afterwards each remainder
     * is reduced by the new pivots. For sparser rows the reductions of
     * the rows of a group rarely hit the same pivots, then the grouping
     * does not pay off. */
    const len_t gsz = LA_FF(rows_per_group)(nrl, nthrds);
    const int multi_rows = st->nf == 0 && gsz > 0;
    /* when learning the trace the kernel marks the used pivots of each
     * row in its reducer bit array */
    const int learn = st->trace_level == LEARN_TRACER
        && st->in_final_reduction_step == 0;
    /* the buffers for the groups are allocated by the threads when
     * they need them */
    LA_ACC_T **drm = NULL;
    if (multi_rows) {
        drm = (LA_ACC_T **)calloc((uint64_t)nthrds, sizeof(LA_ACC_T *));
    }
    /* without groups each row is handled on its own */
    const len_t gl  = multi_rows ? gsz : 1;
    const len_t ngr = (nrl + gl - 1) / gl;
    len_t g;
    /* mo need to have any sharing dependencies on parallel computation,
     * no data to be synchronized at this step of the linear algebra */
#pragma omp parallel for num_threads(nthrds) \
    private(g, i, j, k, sc) \
    schedule(dynamic)
    for (g = 0; g < ngr; ++g) {
        if (bad_prime != 0) {
            continue;
        }
        const len_t gs  = g * gl;
        const len_t ge  = gs + gl < nrl ? gs + gl : nrl;
        len_t grp[LA_NR];
        len_t ng        = 0;
        LA_ACC_T *dm    = NULL;
        if (multi_rows && (nthrds > 1 || ge - gs >= LA_GRP_MIN_FILL)) {
            sc  = ncols;
            for (i = gs; i < ge; ++i) {
                const hm_t * const r = upivs[i];
                const hm_t * const ds = r + OFFSET;
                const hm_t c0     = final ? first_column(r) : ds[0];
                const uint64_t rc = ncols - c0;
                const len_t len   = r[LENGTH];
                if ((uint64_t)len * 32 < rc || (final && c0 >= ncl)) {
                    continue;
                }
                if (dm == NULL) {
                    const int tid = omp_get_thread_num();
                    if (drm[tid] == NULL) {
                        drm[tid] = LA_FF(alloc_rows)(
                                (uint64_t)ncols * LA_NR);
                    }
                    dm = drm[tid];
                }
                const LA_CF_T * const cfs = tbr->LA_CF[r[COEFFS]];
                for (j = 0; j < len; ++j) {
                    dm[(uint64_t)LA_NR * ds[j] + ng] = (LA_ACC_T)cfs[j];
                }
                if (c0 < sc) {
                    sc = c0;
                }
                grp[ng++] = i;
            }
            if (ng > 0) {
                rba_t *rbas[LA_NR];
                if (learn) {
                    for (j = 0; j < LA_NR; ++j) {
                        rbas[j] = j < ng ? mat->rba[grp[j]] : NULL;
                    }
                }
                /* the new pivots found so far are applied as well,
                 * except when learning the trace (it records the known
                 * pivots of each row) and in the final step (the
                 * interreduction does the rest there); only for bilinear
                 * systems: lag p4 n14 -l 2 63.5 s to 47.9 s, kat14-31
                 * 10.5 s to 10.8 s */
                LA_FF(reduce_dense_rows_by_known_pivots)(
                        dm, NULL, learn ? rbas : NULL, mat, pivs, sc,
                        learn || final || st->trace_level != NO_TRACER
                        || neogb_bilin_block <= 0 ? ncl : ncols, st->fc);
            }
        }
        len_t lane = 0;
        for (i = gs; i < ge && bad_prime == 0; ++i) {
            /* is the row already reduced by the known pivots? */
            const int pre = lane < ng && grp[lane] == i;
            /* in the final reduction step a basis element without terms
             * in the columns of the known pivots is not changed by them,
             * it directly becomes a new pivot */
            if (final && pre == 0 && first_column(upivs[i]) >= ncl) {
                hm_t *row       = upivs[i];
                const len_t len = row[LENGTH];
                const hm_t opos = row[COEFFS];
                LA_CF_T *cf     = (LA_CF_T *)malloc(
                        (uint64_t)len * sizeof(LA_CF_T));
                memcpy(cf, tbr->LA_CF[opos], (uint64_t)len * sizeof(LA_CF_T));
                if (cf[0] != 1) {
                    LA_FF(normalize_sparse_matrix_row)(
                            cf, row[PRELOOP], len, st->fc);
                }
                mat->LA_CF[i] = cf;
                row[COEFFS]   = i;
                if (__sync_bool_compare_and_swap(&pivs[row[OFFSET]], NULL, row)) {
                    continue;
                }
                /* the lead term is already a pivot, reduce the row */
                row[COEFFS]   = opos;
                mat->LA_CF[i] = NULL;
                free(cf);
            }
            const uint64_t tn = (uint64_t)omp_get_thread_num() * ncols;
            int64_t *drl  = dr + tn;
            hm_t *npiv      = upivs[i];
            LA_CF_T *cfs     = tbr->LA_CF[npiv[COEFFS]];
            const len_t os  = npiv[PRELOOP];
            const len_t len = npiv[LENGTH];
            const len_t bi  = npiv[BINDEX];
            const len_t mh  = npiv[MULT];
            const hm_t * const ds = npiv + OFFSET;
            const uint64_t rc = ncols - ds[0];
            const int sparse  = pre == 0 && sparse_rows
                && (uint64_t)len * 32 < rc && (uint64_t)len * apl * 64 < rc;
            k = 0;
            if (pre) {
                /* take the remainder of the row from its lane, it only
                 * has entries in the columns of new pivots */
                memset(drl, 0, (uint64_t)ncl * sizeof(int64_t));
                for (j = ncl; j < ncols; ++j) {
                    drl[j]  = dm[(uint64_t)LA_NR * j + lane];
                    dm[(uint64_t)LA_NR * j + lane] = 0;
                }
                lane++;
                cfs = NULL;
            } else if (sparse == 0) {
                /* the dense row is zero after a sparse reduction */
                memset(drl, 0, (uint64_t)ncols * sizeof(int64_t));
                for (j = 0; j < os; ++j) {
                    drl[ds[j]]  = (int64_t)cfs[j];
                }
                for (; j < len; j += UNROLL) {
                    drl[ds[j]]    = (int64_t)cfs[j];
                    drl[ds[j+1]]  = (int64_t)cfs[j+1];
                    drl[ds[j+2]]  = (int64_t)cfs[j+2];
                    drl[ds[j+3]]  = (int64_t)cfs[j+3];
                }
                cfs = NULL;
            }
            int first = 1;
            do {
                /* If we do normal form computations the first monomial in the polynomial might not
                be a known pivot, thus setting it to npiv[OFFSET] can lead to wrong results. */
                sc  = st->nf == 0 ? npiv[OFFSET] : 0;
                if (pre && first) {
                    sc = ncl;
                } else if (final && first) {
                    sc = first_column(npiv);
                }
                hm_t *prev      = npiv;
                LA_CF_T *pcfs   = cfs;
                hm_t * const * const rpv = kpv != NULL && first ? kpv : pivs;
                if (sparse) {
                    npiv = mat->tr[i] = LA_FF(reduce_sparse_row_by_pivots)(
                            drl, mark + tn, heap + tn, rem + tn, prev + OFFSET,
                            pcfs, prev[LENGTH], mat, rpv, i, mh, bi,
                            st->trace_level == LEARN_TRACER, st);
                    /* the first time cfs belongs to tbr */
                    if (first) {
                        pcfs = NULL;
                    }
                } else {
                    npiv  = mat->tr[i] = LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                            drl, mat, bs, rpv, sc, i, mh, bi, st->trace_level == LEARN_TRACER, st);
                }
                first = 0;
                free(prev);
                free(pcfs);
                if (st->nf > 0) {
                    if (!npiv) {
                        mat->tr[i]  = NULL;
                        break;
                    }
                    mat->tr[i]  = npiv;
                    cfs = mat->LA_CF[npiv[COEFFS]];
                    break;
                } else {
                    if (!npiv) {
                        if (st->trace_level == APPLY_TRACER) {
                            bad_prime = 1;
                        }
                        break;
                    }
                    /* normalize coefficient array
                     * NOTE: this has to be done here, otherwise the reduction may
                     * lead to wrong results in a parallel computation since other
                     * threads might directly use the new pivot once it is synced. */
                    const LA_CF_T lc = mat->LA_CF[npiv[COEFFS]][0];
                    if (lc != 1) {
                        LA_FF(normalize_sparse_matrix_row)(
                                mat->LA_CF[npiv[COEFFS]], npiv[PRELOOP], npiv[LENGTH], st->fc);
                    }
                    k   = __sync_bool_compare_and_swap(&pivs[npiv[OFFSET]], NULL, npiv);
                    /* only a row which becomes a pivot counts: a row which
                     * loses the race for its column is reduced further */
                    if (k) {
                        LA_FF(check_unit_lead_coefficient)(st, lc);
                    }
                    cfs = mat->LA_CF[npiv[COEFFS]];
                }
            } while (!k);
            /* a dense reduction leaves the new pivot's coefficients in the
             * dense row, the sparse reductions need it to be zero */
            if (sparse_rows && sparse == 0 && npiv != NULL) {
                for (j = 0; j < npiv[LENGTH]; ++j) {
                    drl[npiv[OFFSET+j]] = 0;
                }
            }
        }
    }
    if (drm != NULL) {
        for (i = 0; i < (len_t)nthrds; ++i) {
            LA_FF(free_rows)(drm[i]);
        }
        free(drm);
    }
    free(kpv);

    if (bad_prime == 1) {
        for (i = kpivs != NULL || kch != NULL || mat->rin ? ncl : 0; i < ncl+ncr; ++i) {
            free(pivs[i]);
            pivs[i] = NULL;
        }
        free(kpivs);
        free_row_chunks(kch);
        free(dr);
        free(mark);
        free(heap);
        free(rem);
        mat->np = 0;
        if (st->info_level > 0) {
            fprintf(ERRSTREAM, "Zero reduction while applying tracer, bad prime.\n");
        }
        return;
    }

    /* construct the trace */
    if (st->trace_level == LEARN_TRACER && st->in_final_reduction_step == 0) {
        construct_trace(st->tr, mat, tbr);
    }

    /* we do not need the old pivots anymore */
    for (i = 0; i < ncl; ++i) {
        if (kpivs == NULL && kch == NULL && !mat->rin) {
            free(pivs[i]);
        }
        pivs[i] = NULL;
    }
    free(kpivs);
    free_row_chunks(kch);
    kpivs = NULL;

    len_t npivs = 0; /* number of new pivots */

    if (st->nf == 0) {
        dr      = realloc(dr, (uint64_t)ncols * sizeof(int64_t));
        mat->tr = realloc(mat->tr, (uint64_t)ncr * sizeof(hm_t *));

        /* interreduce new pivots */
        LA_CF_T *cfs;
        hm_t cf_array_pos;
        int clean = 0; /* is dr zero? */
        if (!LA_FF(interreduce_new_pivots_dense)(mat, pivs, ncl, ncr,
                    st->fc, nthrds, &npivs)) {
            for (i = 0; i < ncr; ++i) {
                k = ncols-1-i;
                if (pivs[k]) {
                    cfs = mat->LA_CF[pivs[k][COEFFS]];
                    cf_array_pos    = pivs[k][COEFFS];
                    const len_t os  = pivs[k][PRELOOP];
                    const len_t len = pivs[k][LENGTH];
                    const len_t bi  = pivs[k][BINDEX];
                    const len_t mh  = pivs[k][MULT];
                    const hm_t * const ds = pivs[k] + OFFSET;
                    sc  = ds[0];
                    const uint64_t rc = ncols - sc;
                    if ((uint64_t)len * 32 < rc && (uint64_t)len * apl * 64 < rc) {
                        if (clean == 0) {
                            memset(dr, 0, (uint64_t)ncols * sizeof(int64_t));
                            clean = 1;
                        }
                        hm_t *prev  = pivs[k];
                        pivs[k]     = NULL;
                        pivs[k] = mat->tr[npivs++] =
                            LA_FF(reduce_sparse_row_by_pivots)(
                                    dr, mark, heap, rem, prev + OFFSET, cfs, len,
                                    mat, pivs, cf_array_pos, mh, bi, 0, st);
                        free(prev);
                        free(cfs);
                        continue;
                    }
                    clean = 0;
                    memset(dr, 0, (uint64_t)ncols * sizeof(int64_t));
                    for (j = 0; j < os; ++j) {
                        dr[ds[j]] = (int64_t)cfs[j];
                    }
                    for (; j < len; j += UNROLL) {
                        dr[ds[j]]    = (int64_t)cfs[j];
                        dr[ds[j+1]]  = (int64_t)cfs[j+1];
                        dr[ds[j+2]]  = (int64_t)cfs[j+2];
                        dr[ds[j+3]]  = (int64_t)cfs[j+3];
                    }
                    free(pivs[k]);
                    free(cfs);
                    pivs[k] = NULL;
                    pivs[k] = mat->tr[npivs++] =
                        LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                                dr, mat, bs, pivs, sc, cf_array_pos, mh, bi, 0, st);
                }
            }
        }
        mat->tr = realloc(mat->tr, (uint64_t)npivs * sizeof(hi_t *));
        st->np = mat->np = mat->nr = mat->sz = npivs;
    } else {
        st->np = mat->np = mat->nr = mat->sz = nrl;
    }
    free(pivs);
    pivs  = NULL;
    free(dr);
    dr  = NULL;
    free(mark);
    free(heap);
    free(rem);
}

static void LA_FF(exact_trace_sparse_reduced_echelon_form)(
        trace_t *trace,
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i = 0, j, k;
    hi_t sc = 0;    /* starting column */

    const len_t ncols = mat->nc;
    const len_t nrl   = mat->nrl;
    const len_t ncr   = mat->ncr;
    const len_t ncl   = mat->ncl;

    const int32_t nthrds = st->in_final_reduction_step == 1 ? 1 : st->nthrds;

    /* we fill in all known lead terms in pivs */
    hm_t **pivs   = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
    /* known pivot rows in one block in the order of their lead terms */
    hm_t *kpivs   = reducer_rows_to_block(mat);
    memcpy(pivs, mat->rr, (uint64_t)mat->nru * sizeof(hm_t *));

    /* unkown pivot rows we have to reduce with the known pivots first */
    hm_t **upivs  = mat->tr;

    int64_t *dr  = (int64_t *)malloc(
            (uint64_t)ncols * nthrds * sizeof(int64_t));
    /* mo need to have any sharing dependencies on parallel computation,
     * no data to be synchronized at this step of the linear algebra */
#pragma omp parallel for num_threads(nthrds) \
    private(i, j, k, sc) \
    schedule(dynamic)
    for (i = 0; i < nrl; ++i) {
        int64_t *drl  = dr + (omp_get_thread_num() * (uint64_t)ncols);
        hm_t *npiv      = upivs[i];
        rba_t *rba      = mat->rba[i];
        LA_CF_T *cfs     = bs->LA_CF[npiv[COEFFS]];
        const len_t bi  = npiv[BINDEX];
        const len_t mh  = npiv[MULT];
        const len_t os  = npiv[PRELOOP];
        const len_t len = npiv[LENGTH];
        const hm_t * const ds = npiv + OFFSET;
        k = 0;
        memset(drl, 0, (uint64_t)ncols * sizeof(int64_t));
        for (j = 0; j < os; ++j) {
            drl[ds[j]]  = (int64_t)cfs[j];
        }
        for (; j < len; j += UNROLL) {
            drl[ds[j]]    = (int64_t)cfs[j];
            drl[ds[j+1]]  = (int64_t)cfs[j+1];
            drl[ds[j+2]]  = (int64_t)cfs[j+2];
            drl[ds[j+3]]  = (int64_t)cfs[j+3];
        }
        cfs = NULL;
        do {
            sc  = npiv[OFFSET];
            free(npiv);
            free(cfs);
            npiv  = mat->tr[i]  = LA_FF(trace_reduce_dense_row_by_known_pivots_sparse)(
                    rba, drl, mat, bs, pivs, sc, i, mh, bi, st);
            if (!npiv) {
                break;
            }
            /* normalize coefficient array
             * NOTE: this has to be done here, otherwise the reduction may
             * lead to wrong results in a parallel computation since other
             * threads might directly use the new pivot once it is synced. */
            if (mat->LA_CF[npiv[COEFFS]][0] != 1) {
                LA_FF(normalize_sparse_matrix_row)(
                        mat->LA_CF[npiv[COEFFS]], npiv[PRELOOP], npiv[LENGTH], st->fc);
                st->trace_nr_mult  +=  npiv[LENGTH] / 1000.0;
            }
            k   = __sync_bool_compare_and_swap(&pivs[npiv[OFFSET]], NULL, npiv);
            cfs = mat->LA_CF[npiv[COEFFS]];
        } while (!k);
    }

    /* construct the trace */
    construct_trace(trace, mat, bs);

    /* we do not need the old pivots anymore */
    for (i = 0; i < ncl; ++i) {
        pivs[i] = NULL;
    }
    free(kpivs);
    kpivs = NULL;

    len_t npivs = 0; /* number of new pivots */

    dr      = realloc(dr, (uint64_t)ncols * sizeof(int64_t));
    mat->tr = realloc(mat->tr, (uint64_t)ncr * sizeof(hm_t *));

    /* interreduce new pivots */
    LA_CF_T *cfs;
    hm_t cf_array_pos;
    if (!LA_FF(interreduce_new_pivots_dense)(mat, pivs, ncl, ncr,
                st->fc, nthrds, &npivs)) {
        for (i = 0; i < ncr; ++i) {
            k = ncols-1-i;
            if (pivs[k]) {
                memset(dr, 0, (uint64_t)ncols * sizeof(int64_t));
                cfs = mat->LA_CF[pivs[k][COEFFS]];
                cf_array_pos    = pivs[k][COEFFS];
                const len_t os  = pivs[k][PRELOOP];
                const len_t len = pivs[k][LENGTH];
                const len_t bi  = pivs[k][BINDEX];
                const len_t mh  = pivs[k][MULT];
                const hm_t * const ds = pivs[k] + OFFSET;
                sc  = ds[0];
                for (j = 0; j < os; ++j) {
                    dr[ds[j]] = (int64_t)cfs[j];
                }
                for (; j < len; j += UNROLL) {
                    dr[ds[j]]    = (int64_t)cfs[j];
                    dr[ds[j+1]]  = (int64_t)cfs[j+1];
                    dr[ds[j+2]]  = (int64_t)cfs[j+2];
                    dr[ds[j+3]]  = (int64_t)cfs[j+3];
                }
                free(pivs[k]);
                free(cfs);
                pivs[k] = NULL;
                pivs[k] = mat->tr[npivs++] =
                    LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                            dr, mat, bs, pivs, sc, cf_array_pos, mh, bi, 0, st);
            }
        }
    }
    free(pivs);
    pivs  = NULL;
    free(dr);
    dr  = NULL;

    mat->tr = realloc(mat->tr, (uint64_t)npivs * sizeof(hi_t *));
    st->np = mat->np = mat->nr = mat->sz = npivs;
}

static int LA_FF(exact_application_sparse_reduced_echelon_form)(
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i = 0, j, k;
    hi_t sc = 0;    /* starting column */

    const len_t ncols = mat->nc;
    const len_t nrl   = mat->nrl;
    const len_t ncr   = mat->ncr;
    const len_t ncl   = mat->ncl;

    const int32_t nthrds = st->in_final_reduction_step == 1 ? 1 : st->nthrds;

    /* we fill in all known lead terms in pivs */
    hm_t **pivs   = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
    /* known pivot rows in one block in the order of their lead terms */
    hm_t *kpivs   = reducer_rows_to_block(mat);
    memcpy(pivs, mat->rr, (uint64_t)mat->nru * sizeof(hm_t *));

    /* unkown pivot rows we have to reduce with the known pivots first */
    hm_t **upivs  = mat->tr;

    int64_t *dr  = (int64_t *)malloc(
            (uint64_t)ncols * nthrds * sizeof(int64_t));
    /* mo need to have any sharing dependencies on parallel computation,
     * no data to be synchronized at this step of the linear algebra */
    int flag  = 1;
#pragma omp parallel for num_threads(nthrds) \
    private(i, j, k, sc) \
    schedule(dynamic)
    for (i = 0; i < nrl; ++i) {
        if (flag == 1) {
            int64_t *drl    = dr + (omp_get_thread_num() * (uint64_t)ncols);
            hm_t *npiv      = upivs[i];
            LA_CF_T *cfs     = bs->LA_CF[npiv[COEFFS]];
            const len_t os  = npiv[PRELOOP];
            const len_t len = npiv[LENGTH];
            const len_t bi  = npiv[BINDEX];
            const len_t mh  = npiv[MULT];
            const hm_t * const ds = npiv + OFFSET;
            k = 0;
            memset(drl, 0, (uint64_t)ncols * sizeof(int64_t));
            for (j = 0; j < os; ++j) {
                drl[ds[j]]  = (int64_t)cfs[j];
            }
            for (; j < len; j += UNROLL) {
                drl[ds[j]]    = (int64_t)cfs[j];
                drl[ds[j+1]]  = (int64_t)cfs[j+1];
                drl[ds[j+2]]  = (int64_t)cfs[j+2];
                drl[ds[j+3]]  = (int64_t)cfs[j+3];
            }
            cfs = NULL;
            do {
                sc  = npiv[OFFSET];
                free(npiv);
                free(cfs);
                npiv  = mat->tr[i]  = LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                        drl, mat, bs, pivs, sc, i, mh, bi, 0, st);
                if (!npiv) {
                    fprintf(ERRSTREAM, "Unlucky prime detected, row reduced to zero.");
                    flag  = 0;
                    break;
                }

                /* normalize coefficient array
                 * NOTE: this has to be done here, otherwise the reduction may
                 * lead to wrong results in a parallel computation since other
                 * threads might directly use the new pivot once it is synced. */
                const LA_CF_T lc = mat->LA_CF[npiv[COEFFS]][0];
                if (lc != 1) {
                    LA_FF(normalize_sparse_matrix_row)(
                            mat->LA_CF[npiv[COEFFS]], npiv[PRELOOP], npiv[LENGTH], st->fc);
                }
                k   = __sync_bool_compare_and_swap(&pivs[npiv[OFFSET]], NULL, npiv);
                /* only a row which becomes a pivot counts: a row which
                 * loses the race for its column is reduced further */
                if (k) {
                    LA_FF(check_unit_lead_coefficient)(st, lc);
                }
                cfs = mat->LA_CF[npiv[COEFFS]];
            } while (!k);
        }
    }
    /* unlucky prime found */
    if (flag == 0) {
        return 1;
    }
    /* we do not need the old pivots anymore */
    for (i = 0; i < ncl; ++i) {
        pivs[i] = NULL;
    }
    free(kpivs);
    kpivs = NULL;

    len_t npivs = 0; /* number of new pivots */

    dr      = realloc(dr, (uint64_t)ncols * sizeof(int64_t));
    mat->tr = realloc(mat->tr, (uint64_t)ncr * sizeof(hm_t *));

    /* interreduce new pivots */
    LA_CF_T *cfs;
    hm_t cf_array_pos;
    if (!LA_FF(interreduce_new_pivots_dense)(mat, pivs, ncl, ncr,
                st->fc, nthrds, &npivs)) {
        for (i = 0; i < ncr; ++i) {
            k = ncols-1-i;
            if (pivs[k]) {
                memset(dr, 0, (uint64_t)ncols * sizeof(int64_t));
                cfs = mat->LA_CF[pivs[k][COEFFS]];
                cf_array_pos    = pivs[k][COEFFS];
                const len_t os  = pivs[k][PRELOOP];
                const len_t len = pivs[k][LENGTH];
                const len_t bi  = pivs[k][BINDEX];
                const len_t mh  = pivs[k][MULT];
                const hm_t * const ds = pivs[k] + OFFSET;
                sc  = ds[0];
                for (j = 0; j < os; ++j) {
                    dr[ds[j]] = (int64_t)cfs[j];
                }
                for (; j < len; j += UNROLL) {
                    dr[ds[j]]    = (int64_t)cfs[j];
                    dr[ds[j+1]]  = (int64_t)cfs[j+1];
                    dr[ds[j+2]]  = (int64_t)cfs[j+2];
                    dr[ds[j+3]]  = (int64_t)cfs[j+3];
                }
                free(pivs[k]);
                free(cfs);
                pivs[k] = NULL;
                pivs[k] = mat->tr[npivs++] =
                    LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                            dr, mat, bs, pivs, sc, cf_array_pos, mh, bi, 0, st);
            }
        }
    }
    free(pivs);
    pivs  = NULL;
    free(dr);
    dr  = NULL;

    mat->tr = realloc(mat->tr, (uint64_t)npivs * sizeof(hi_t *));
    st->np = mat->np = mat->nr = mat->sz = npivs;

    return 0;
}

/* Reduces the rows to be reduced by the known pivots, returns their
 * nonzero remainders as dense rows on the columns of the D part. If rid
 * is not NULL, the trace is learned: the known pivots used for each row
 * are marked in its reducer bit array, the rows of mat->tr are kept for
 * constructing the trace and *rid maps the returned dense rows to the
 * rows of mat->tr. */
static LA_CF_T **LA_FF(sparse_AB_CD_linear_algebra)(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st,
        len_t **rid
        )
{
    len_t i = 0, j;
    hi_t sc = 0;    /* starting column */

    const len_t ncols = mat->nc;
    const len_t nrl   = mat->nrl;
    const len_t ncl   = mat->ncl;

    /* we fill in all known lead terms in pivs */
    hm_t **pivs   = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
    mat->LA_CF    = realloc(mat->LA_CF,
            (uint64_t)(nrl + mat->nru) * sizeof(LA_CF_T *));
    j = nrl;
    for (i = 0; i < mat->nru; ++i) {
        /* reducer rows stored in the trace already hold j, see tc_t */
        mat->LA_CF[j] = bs->LA_CF[mat->rcf != NULL ? mat->rcf[i] : mat->rr[i][COEFFS]];
        if (mat->rcf == NULL) {
            mat->rr[i][COEFFS] = j;
        }
        ++j;
    }
    /* known pivot rows in one block in the order of their lead terms */
    hm_t *kpivs   = reducer_rows_to_block_opt(mat, rid != NULL);
    hm_t **kch    = NULL;
    if (kpivs == NULL && !mat->rin) {
        kch = copy_rows_to_chunks(mat->rr, mat->nru);
    }
    memcpy(pivs, mat->rr, (uint64_t)mat->nru * sizeof(hm_t *));

    /* unkown pivot rows we have to reduce with the known pivots first */
    hm_t **upivs  = mat->tr;

    /* dense rows representing updated D part;
     * after reducing CD part with AB */
    LA_CF_T **drs    = (LA_CF_T **)calloc((uint64_t)nrl, sizeof(LA_CF_T *));

    /* the rows are reduced in groups of gs rows, see
     * LA_FF(reduce_dense_rows_by_known_pivots) */
    const len_t gs = LA_FF(rows_per_group)(nrl, st->nthrds);
    int64_t *dr  = NULL;
    if (gs > 0) {
        LA_ACC_T *dg  = LA_FF(alloc_rows)(
                (uint64_t)ncols * LA_NR * st->nthrds);
        const len_t ngr = (nrl + gs - 1) / gs;
#pragma omp parallel for num_threads(st->nthrds) \
    private(i, j, sc) \
    schedule(dynamic)
        for (i = 0; i < ngr; ++i) {
            LA_ACC_T *drl = dg + (omp_get_thread_num() * (uint64_t)ncols * LA_NR);
            const len_t f = i * gs;
            const len_t l = f + gs < nrl ? gs : nrl - f;
            sc = ncols;
            for (len_t r = 0; r < l; ++r) {
                hm_t *npiv              = upivs[f+r];
                const LA_CF_T * const cfs = tbr->LA_CF[npiv[COEFFS]];
                const len_t len         = npiv[LENGTH];
                const hm_t * const ds   = npiv + OFFSET;
                for (j = 0; j < len; ++j) {
                    drl[(uint64_t)LA_NR * ds[j] + r] = (LA_ACC_T)cfs[j];
                }
                if (ds[0] < sc) {
                    sc = ds[0];
                }
                if (rid == NULL) {
                    free(npiv);
                    upivs[f+r] = NULL;
                }
            }
            rba_t *rbas[LA_NR];
            if (rid != NULL) {
                for (len_t r = 0; r < LA_NR; ++r) {
                    rbas[r] = r < l ? mat->rba[f+r] : NULL;
                }
            }
            LA_CF_T *rows[LA_NR];
            /* the known pivots have their lead terms left of ncl, so the
             * remainders live in the columns of the D part; drl is zero
             * again afterwards */
            LA_FF(reduce_dense_rows_by_known_pivots)(
                    drl, rows, rid != NULL ? rbas : NULL, mat, pivs, sc, ncl,
                    st->fc);
            for (len_t r = 0; r < l; ++r) {
                drs[f+r] = rows[r];
            }
        }
        LA_FF(free_rows)(dg);
    } else {
        const len_t ncr = mat->ncr;
        dr  = (int64_t *)malloc(
                (uint64_t)ncols * st->nthrds * sizeof(int64_t));
#pragma omp parallel for num_threads(st->nthrds) \
    private(i, j, sc) \
    schedule(dynamic)
        for (i = 0; i < nrl; ++i) {
            LA_CF_T *cfs  = NULL;
            int64_t *drl  = dr + (omp_get_thread_num() * (uint64_t)ncols);
            hm_t *npiv    = upivs[i];
            memset(drl, 0, (uint64_t)ncols * sizeof(int64_t));
            cfs = tbr->LA_CF[npiv[COEFFS]];
            const len_t len = npiv[LENGTH];
            const hm_t * const ds = npiv + OFFSET;
            for (j = 0; j < len; ++j) {
                drl[ds[j]]  = (int64_t)cfs[j];
            }
            sc  = ds[0];
            if (rid == NULL) {
                free(npiv);
                upivs[i] = NULL;
            }
            npiv = LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                    drl, mat, bs, pivs, sc, i, 0, 0, rid != NULL, st);
            if (npiv != NULL) {
                cfs = mat->LA_CF[i];
                LA_CF_T *row = (LA_CF_T *)calloc((uint64_t)ncr, sizeof(LA_CF_T));
                const hm_t * const rs = npiv + OFFSET;
                for (j = 0; j < npiv[LENGTH]; ++j) {
                    row[rs[j]-ncl] = cfs[j];
                }
                free(cfs);
                free(npiv);
                mat->LA_CF[i] = NULL;
                drs[i]  = row;
            }
        }
    }
    free(dr);
    dr  = NULL;

    /* we do not need the old pivots anymore, when learning the trace
     * the caller frees them after constructing the trace, which needs
     * the basis indices and multipliers of the known pivots */
    for (i = 0; i < ncl; ++i) {
        if (kpivs == NULL && kch == NULL && !mat->rin) {
            free(pivs[i]);
        }
        pivs[i] = NULL;
    }
    if (rid != NULL) {
        mat->rrb = kpivs;
    } else {
        free(kpivs);
        free_row_chunks(kch);
    }
    kpivs = NULL;
    free(pivs);
    pivs  = NULL;

    /* remove NULL dense rows */
    len_t npivs = 0; /* number of new pivots */
    len_t *ri   = NULL;
    if (rid != NULL) {
        ri = (len_t *)malloc((uint64_t)nrl * sizeof(len_t));
    }
    for (i = 0; i < nrl; ++i) {
        if (drs[i] != NULL) {
            if (ri != NULL) {
                ri[npivs] = i;
            }
            drs[npivs++]  = drs[i];
        }
    }
    if (npivs == 0) {
        free(drs);
        drs = NULL;
    }
    if (rid != NULL) {
        *rid = ri;
    }
    st->np = mat->np = npivs;

    return drs;
}

/* Echelonizes the mat->np dense rows dm. If rid is not NULL, rid[i] is
 * the row of mat->tr the dense row dm[i] comes from and kept[rid[i]] is
 * set to 1 if dm[i] becomes a pivot, i.e. does not reduce to zero. */
static LA_CF_T **LA_FF(exact_dense_linear_algebra)(
        LA_CF_T **dm,
        mat_t *mat,
        md_t *st,
        const len_t * const rid,
        uint8_t *kept
        )
{
    len_t i, j, k, l, npivs;

    const len_t nrows = mat->np; /* we need the pivots until now here */
    const len_t ncr   = mat->ncr;

    /* rows already representing new pivots */
    LA_CF_T **nps  = (LA_CF_T **)calloc((uint64_t)ncr, sizeof(LA_CF_T *));
    /* rows to be further reduced */
    LA_CF_T **tbr  = (LA_CF_T **)calloc((uint64_t)nrows, sizeof(LA_CF_T *));
    /* rows of mat->tr the rows to be further reduced come from */
    len_t *tid     = NULL;
    if (rid != NULL) {
        tid = (len_t *)malloc((uint64_t)nrows * sizeof(len_t));
    }
    int64_t *dr   = (int64_t *)malloc(
            (uint64_t)ncr * st->nthrds * sizeof(int64_t));

    /* separate rows already representing new pivots and rows to
     * be further reduced by these new pivots */
    j     = 0;
    npivs = 0;
    for (i = 0; i < nrows; ++i) {
        if (dm[i] != NULL) {
            k = 0;
            while (dm[i][k] == 0) {
                ++k;
            }
            if (nps[k] == NULL) {
                /* we have a pivot, cut the dense row down to start
                 * at the first nonzero entry */
                memmove(dm[i], dm[i]+k, (uint64_t)(ncr-k) * sizeof(LA_CF_T));
                dm[i] = realloc(dm[i], (uint64_t)(ncr-k) * sizeof(LA_CF_T));
                nps[k] = dm[i];
                if (nps[k][0] != 1) {
                    nps[k]  = LA_FF(normalize_dense_matrix_row)(nps[k], ncr-k, st->fc);
                }
                if (rid != NULL) {
                    kept[rid[i]] = 1;
                }
            } else {
                if (rid != NULL) {
                    tid[j] = rid[i];
                }
                tbr[j++]  = dm[i];
            }
        }
    }
    free(dm);
    dm  = NULL;

    const len_t ntr = j;
    tbr = realloc(tbr, (uint64_t)ntr * sizeof(LA_CF_T *));
    /* offset modulo 4 for loop unrolling, +1 due to storing the first
     * nonzero entry at the first position */

    /* reduction process to get all possible pivots, no interreduction here */
#pragma omp parallel for num_threads(st->nthrds) \
    private(i, j, k, l) shared(nps, tbr) \
    schedule(dynamic)
    for (i = 0; i < ntr; ++i) {
        int64_t *drl  = dr + (omp_get_thread_num() * (uint64_t)ncr);
        memset(drl, 0, (uint64_t)ncr * sizeof(int64_t));
        hm_t npc  = 0;
        hm_t os   = 0;
        LA_CF_T *npiv  = tbr[i];
        os   = (ncr-npc) % UNROLL;
        for (l = 0, j = npc; l < os; ++l, ++j) {
            drl[j]  = (int64_t)npiv[l];
        }
        for (; j < ncr; l += UNROLL, j += UNROLL) {
            drl[j]    = (int64_t)npiv[l];
            drl[j+1]  = (int64_t)npiv[l+1];
            drl[j+2]  = (int64_t)npiv[l+2];
            drl[j+3]  = (int64_t)npiv[l+3];
        }
        do {
            free(npiv);
            npiv = NULL;
            npiv = LA_FF(reduce_dense_row_by_dense_new_pivots)(
                    drl, &npc, nps, mat->ncr, st->fc);
            if (npc == -1) {
                break;
            }
            k = __sync_bool_compare_and_swap(&nps[npc], NULL, npiv);
            /* some other thread has already added a pivot so we have to
             * recall the dense reduction process */
        } while (!k);
        if (npc != -1 && rid != NULL) {
            kept[tid[i]] = 1;
        }
    }
    /* count number of pivots */
    const len_t os  = ncr % UNROLL;
    for (i = 0; i < os; ++i) {
        if (nps[i] != NULL) {
            npivs++;
        }
    }
    for (; i < ncr; i += UNROLL) {
        if (nps[i] != NULL) {
            npivs++;
        }
        if (nps[i+1] != NULL) {
            npivs++;
        }
        if (nps[i+2] != NULL) {
            npivs++;
        }
        if (nps[i+3] != NULL) {
            npivs++;
        }
    }
    st->np = mat->np = npivs;

    free(tbr);
    free(tid);
    free(dr);

    return nps;
}

static LA_CF_T **LA_FF(probabilistic_dense_linear_algebra)(
        LA_CF_T **dm,
        mat_t *mat,
        md_t *st
        )
{
    len_t i, j, k, l, m, npivs;

    const uint64_t fc = st->fc;
    const len_t nrows = mat->np; /* we need the pivots until now here */
    const len_t ncols = mat->nc;
    const len_t ncr   = mat->ncr;

    /* rows already representing new pivots */
    LA_CF_T **nps  = (LA_CF_T **)calloc((uint64_t)ncr, sizeof(LA_CF_T *));
    /* rows to be further reduced */
    LA_CF_T **tbr  = (LA_CF_T **)calloc((uint64_t)nrows, sizeof(LA_CF_T *));

    /* separate rows already representing new pivots and rows to
     * be further reduced by these new pivots */
    j     = 0;
    npivs = 0;
    for (i = 0; i < nrows; ++i) {
        if (dm[i] != NULL) {
            k = 0;
            while (dm[i][k] == 0) {
                ++k;
            }
            if (nps[k] == NULL) {
                /* we have a pivot, cut the dense row down to start
                 * at the first nonzero entry */
                memmove(dm[i], dm[i]+k, (uint64_t)(ncr-k) * sizeof(LA_CF_T));
                dm[i] = realloc(dm[i], (uint64_t)(ncr-k) * sizeof(LA_CF_T));
                nps[k] = dm[i];
                if (nps[k][0] != 1) {
                    nps[k]  = LA_FF(normalize_dense_matrix_row)(nps[k], ncr-k, st->fc);
                }
            } else {
                tbr[j++]  = dm[i];
            }
        }
    }
    free(dm);
    dm  = NULL;

    const len_t ntr = j;
    tbr = realloc(tbr, (uint64_t)ntr * sizeof(LA_CF_T *));

    /* Why do we generate the random linear combinations so strangely?
     * We can have fc > 2^31, so shifting the result of random multiplier
     * and coefficient may lead to elements of size > 2^63 which cannot
     * be represented by int64_t anymore. Thus, for 32 bit primes,
     * LA_RANDOM_MULTIPLIER restricts the multiplier to < 2^15. Then,
     * after subtracting the multiplied values we have to check if at some
     * point the result gets negative as int64_t, i.e. if drl[i] >> 63 is 1.
     * If so, we add a corresponding multiple of fc. Again, if fc > 2^31 we cannot just
     * add fc * fc, but we have to restrict to fc/2 * fc.
     * Note: We cannot apply this trick to the reduction itself, there we
     * cannot restrict the multiplier to be < 2^31, so we have to handle the
     * fc > 2^31 case differently. */
#ifdef LA_WIDE
    const ff64_t f  = ff64_init(fc);
#else
    uint64_t tmp  = (uint64_t)fc * fc;
    while (tmp > pow(2,63)) {
      tmp -=  (uint64_t)(fc/2) * fc;
    }
    const int64_t mod2  = tmp;
#endif

    /* compute rows per block */
    const len_t nb  = (len_t)(floor(sqrt(ntr/3)))+1;
    const len_t rem = (ntr % nb == 0) ? 0 : 1;
    const len_t rpb = (ntr / nb) + rem;

    int64_t *dr   = (int64_t *)malloc(
        (uint64_t)ncols * st->nthrds * sizeof(int64_t));
    int64_t *mul  = (int64_t *)malloc(
        (uint64_t)rpb * st->nthrds * sizeof(int64_t));

    /* reduction process to get all possible pivots, no interreduction here */
#pragma omp parallel for num_threads(st->nthrds) \
    private(i, j, k, l) shared(nps, tbr) \
    schedule(dynamic)
    for (i = 0; i < nb; ++i) {
        int64_t *drl  = dr + (omp_get_thread_num() * (uint64_t)ncr);
        int64_t *mull = mul + (omp_get_thread_num() * (uint64_t)rpb);
        const int32_t nbl   = (int32_t) (ntr > (i+1)*rpb ? (i+1)*rpb : ntr);
        const int32_t nrbl  = (int32_t) (nbl - i*rpb);

        if (nrbl > 0) {
            hm_t npc;
            hm_t os;
            LA_CF_T *tmp;
            len_t bctr  = 0;
            while (bctr < nrbl) {
                npc = 0;
#ifndef LA_WIDE
                os  = ncr % UNROLL;
#endif

                /* fill random value array */
                for (j = 0; j < nrbl; ++j) {
                    do {
                        mull[j] = LA_RANDOM_MULTIPLIER(fc);
                    } while (mull[j] == 0);
                }
                /* generate one dense row as random linear combination
                 * of the rows of the block */
                memset(drl, 0, (uint64_t)ncr * sizeof(int64_t));

                for (k = 0, m = i*rpb; m < nbl; ++k, ++m) {
                    tmp  = tbr[m];
#ifdef LA_WIDE
                    (void)os;
                    (void)l;
                    ff64_submul_dense(drl, tmp, ncr, (uint64_t)mull[k], &f);
#else
                    for (l = 0, j = npc; l < os; ++l, ++j) {
                        drl[j]  -=  mull[k] * tmp[l];
                        drl[j]  +=  (drl[j] >> 63) & mod2;
                    }
                    for (; j < ncr; l += UNROLL, j += UNROLL) {
                        drl[j]    -=  mull[k] * tmp[l];
                        drl[j]    +=  (drl[j] >> 63) & mod2;
                        drl[j+1]  -=  mull[k] * tmp[l+1];
                        drl[j+1]  +=  (drl[j+1] >> 63) & mod2;
                        drl[j+2]  -=  mull[k] * tmp[l+2];
                        drl[j+2]  +=  (drl[j+2] >> 63) & mod2;
                        drl[j+3]  -=  mull[k] * tmp[l+3];
                        drl[j+3]  +=  (drl[j+3] >> 63) & mod2;
                    }
#endif
                }
                k   = 0;
                npc = 0;
                /* do the reduction */
                tmp = NULL;
                do {
                    free(tmp);
                    tmp = LA_FF(reduce_dense_row_by_dense_new_pivots)(
                            drl, &npc, nps, mat->ncr, st->fc);
                    if (npc == -1) {
                        bctr  = nrbl;
                        break;
                    }
                    k = __sync_bool_compare_and_swap(&nps[npc], NULL, tmp);
                    /* some other thread has already added a pivot so we have to
                    * recall the dense reduction process */
                } while (!k);
                bctr++;
            }
            for (j = i*rpb; j < nbl; ++j) {
                free(tbr[j]);
                tbr[j]  = NULL;
            }
        }
    }
    /* count number of pivots */
    const len_t os  = ncr % UNROLL;
    for (i = 0; i < os; ++i) {
        if (nps[i] != NULL) {
            npivs++;
        }
    }
    for (; i < ncr; i += UNROLL) {
        if (nps[i] != NULL) {
            npivs++;
        }
        if (nps[i+1] != NULL) {
            npivs++;
        }
        if (nps[i+2] != NULL) {
            npivs++;
        }
        if (nps[i+3] != NULL) {
            npivs++;
        }
    }
    st->np = mat->np = npivs;

    free(mul);
    free(tbr);
    free(dr);

    return nps;
}

static LA_CF_T **LA_FF(probabilistic_sparse_dense_echelon_form)(
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i = 0, j, k, l, m, npivs;

    const len_t nrl   = mat->nrl;
    const len_t ncr   = mat->ncr;
    const len_t ncols = mat->nc;

    /* we fill in all known lead terms in pivs */
    hm_t **pivs   = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
    /* known pivot rows in one block in the order of their lead terms */
    hm_t *kpivs   = reducer_rows_to_block(mat);
    memcpy(pivs, mat->rr, (uint64_t)mat->nru * sizeof(hm_t *));

    /* unkown pivot rows we have to reduce with the known pivots first */
    hm_t **upivs  = mat->tr;

    /* rows already representing new pivots */
    LA_CF_T **nps  = (LA_CF_T **)calloc((uint64_t)ncr, sizeof(LA_CF_T *));

    const uint64_t fc   = st->fc;
#ifdef LA_WIDE
    const ff64_t f      = ff64_init(fc);
#else
    const int64_t mod2  = (int64_t)fc * fc;
#endif

    /* compute rows per block */
    const len_t nb  = (len_t)(floor(sqrt(nrl/3)))+1;
    const len_t rem = (nrl % nb == 0) ? 0 : 1;
    const len_t rpb = (nrl / nb) + rem;

    int64_t *dr   = (int64_t *)malloc(
        (uint64_t)ncols * st->nthrds * sizeof(int64_t));
    int64_t *mul  = (int64_t *)malloc(
        (uint64_t)rpb * st->nthrds * sizeof(int64_t));

    /* reduction process to get all possible pivots, no interreduction here */
#pragma omp parallel for num_threads(st->nthrds) \
    private(i, j, k, l, m) shared(nps) \
    schedule(dynamic)
    for (i = 0; i < nb; ++i) {
        int64_t *drl  = dr + (omp_get_thread_num() * (uint64_t)ncols);
        int64_t *mull = mul + (omp_get_thread_num() * (uint64_t)rpb);
        const int32_t nbl   = (int32_t) (nrl > (i+1)*rpb ? (i+1)*rpb : nrl);
        const int32_t nrbl  = (int32_t) (nbl - i*rpb);
        if (nrbl > 0) {
            hm_t *npiv;
            LA_CF_T *tmp;
            hm_t npc;
            len_t bctr  = 0;
            while (bctr < nrbl) {
                npc = 0;

                /* fill random value array */
                for (j = 0; j < nrbl; ++j) {
                    do {
                        mull[j] = (int64_t)rand() % fc;
                    } while (mull[j] == 0);
                }
                /* generate one dense row as random linear combination
                 * of the rows of the block */
                memset(drl, 0, (uint64_t)ncols * sizeof(int64_t));

                for (k = 0, m = i*rpb; m < nbl; ++k, ++m) {
                    npiv  = upivs[m];
                    tmp   = bs->LA_CF[npiv[COEFFS]];
                    const len_t os  = npiv[PRELOOP];
                    const len_t len = npiv[LENGTH];
                    const hm_t * const ds = npiv + OFFSET;
#ifdef LA_WIDE
                    (void)os;
                    (void)l;
                    ff64_submul_sparse(drl, ds, tmp, len, (uint64_t)mull[k], &f);
#else
                    for (l = 0; l < os; ++l) {
                        drl[ds[l]]  -=  mull[k] * tmp[l];
                        drl[ds[l]]  +=  (drl[ds[l]] >> 63) & mod2;
                    }
                    for (; l < len; l += UNROLL) {
                        drl[ds[l]]    -=  mull[k] * tmp[l];
                        drl[ds[l]]    +=  (drl[ds[l]] >> 63) & mod2;
                        drl[ds[l+1]]  -=  mull[k] * tmp[l+1];
                        drl[ds[l+1]]  +=  (drl[ds[l+1]] >> 63) & mod2;
                        drl[ds[l+2]]  -=  mull[k] * tmp[l+2];
                        drl[ds[l+2]]  +=  (drl[ds[l+2]] >> 63) & mod2;
                        drl[ds[l+3]]  -=  mull[k] * tmp[l+3];
                        drl[ds[l+3]]  +=  (drl[ds[l+3]] >> 63) & mod2;
                    }
#endif
                }
                k   = 0;
                npc = 0;
                /* do the reduction */
                tmp = NULL;
                do {
                    free(tmp);
                    tmp = LA_FF(reduce_dense_row_by_all_pivots)(
                            drl, mat, bs, &npc, pivs, nps, st->fc);
                    if (npc == -1) {
                        bctr  = nrbl;
                        break;
                    }
                    k = __sync_bool_compare_and_swap(&nps[npc], NULL, tmp);
                    /* some other thread has already added a pivot so we have to
                    * recall the dense reduction process */
                } while (!k);
                bctr++;
            }
            for (j = i*rpb; j < nbl; ++j) {
                free(upivs[j]);
                upivs[j]  = NULL;
            }
        }
    }
    npivs = 0;
    /* count number of pivots */
    const len_t os  = ncr % UNROLL;
    for (i = 0; i < os; ++i) {
        if (nps[i] != NULL) {
            npivs++;
        }
    }
    for (; i < ncr; i += UNROLL) {
        if (nps[i] != NULL) {
            npivs++;
        }
        if (nps[i+1] != NULL) {
            npivs++;
        }
        if (nps[i+2] != NULL) {
            npivs++;
        }
        if (nps[i+3] != NULL) {
            npivs++;
        }
    }
    st->np = mat->np = npivs;


    free(kpivs);
    kpivs = NULL;
    free(pivs);
    pivs  = NULL;
    free(mul);
    mul = NULL;
    free(dr);
    dr  = NULL;

    return nps;
}

static void LA_FF(convert_to_sparse_matrix_rows)(
        mat_t *mat,
        LA_CF_T * const * const dm
        )
{
    if (mat->np == 0) {
        return;
    }

    len_t i, j, k, l, m;
    LA_CF_T *cfs;
    hm_t *dts, *dss;

    const len_t ncr = mat->ncr;
    const len_t ncl = mat->ncl;

    mat->tr     = realloc(mat->tr, (uint64_t)mat->np * sizeof(hm_t *));
    mat->LA_CF  = realloc(mat->LA_CF,
            (uint64_t)mat->np * sizeof(LA_CF_T *));

    l = 0;
    for (i = 0; i < ncr; ++i) {
        m = ncr-1-i;
        if (dm[m] != NULL) {
            cfs = malloc((uint64_t)(ncr-m) * sizeof(LA_CF_T));
            dts = malloc((uint64_t)(ncr-m+OFFSET) * sizeof(hm_t));
            const hm_t len    = ncr-m;
            const hm_t os     = len % UNROLL;
            const hm_t shift  = ncl+m;
            dss = dts + OFFSET;

            for (k = 0, j = 0; j < os; ++j) {
                if (dm[m][j] != 0) {
                    cfs[k]    = dm[m][j];
                    dss[k++]  = j+shift;
                }
            }
            for (; j < len; j += UNROLL) {
                if (dm[m][j] != 0) {
                    cfs[k]    = dm[m][j];
                    dss[k++]  = j+shift;
                }
                if (dm[m][j+1] != 0) {
                    cfs[k]    = dm[m][j+1];
                    dss[k++]  = j+1+shift;
                }
                if (dm[m][j+2] != 0) {
                    cfs[k]    = dm[m][j+2];
                    dss[k++]  = j+2+shift;
                }
                if (dm[m][j+3] != 0) {
                    cfs[k]    = dm[m][j+3];
                    dss[k++]  = j+3+shift;
                }
            }

            /* store meta data in first entries */
            dts[COEFFS]   = l; /* position of coefficient array in tmpcf */
            dts[PRELOOP]  = k % UNROLL;
            dts[LENGTH]   = k;

            /* adjust memory usage */
            dts = realloc(dts, (uint64_t)(k+OFFSET) * sizeof(hm_t));
            cfs = realloc(cfs, (uint64_t)k * sizeof(LA_CF_T));

            /* link to basis */
            mat->tr[l]    = dts;
            mat->LA_CF[l] = cfs;
            l++;
        }
    }
}

static void LA_FF(probabilistic_sparse_linear_algebra)(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* allocate temporary storage space for sparse
     * coefficients of all pivot rows */
    mat->LA_CF = realloc(mat->LA_CF,
            (uint64_t)mat->nr * sizeof(LA_CF_T *));
    LA_FF(probabilistic_sparse_reduced_echelon_form)(mat, bs, st);

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->la_ctime  +=  ct1 - ct0;
    st->la_rtime  +=  rt1 - rt0;

    st->num_zerored += (mat->nrl - mat->np);
    /* see LA_FF(probabilistic_reduce_ranges) */
    if (st->in_final_reduction_step == 0) {
        st->zt_prev_zero = mat->nrl > 0 && mat->np == 0;
    }
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%9d new %7d zero", mat->np, mat->nrl - mat->np);
        fflush(VERBSTREAM);
    }
}

/* In f4: tbr == bs
in nf: tbr are the polynomials to be reduced w.r.t. bs */
static void LA_FF(exact_sparse_linear_algebra)(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* if the rows to be reduced are dense on the columns of the D part,
     * their remainders are echelonized as dense rows */
    uint64_t nnz = 0;
    for (len_t i = 0; i < mat->nrl; ++i) {
        nnz += mat->tr[i][LENGTH];
    }
    /* the dense path does not check the lead coefficients of the new
     * pivots, see LA_FF(check_unit_lead_coefficient) */
    /* the rows of an application of the trace are the ones which lead to
     * new pivots: the block reduction pays from a lower density of the rows
     * than for the rows of the other runs, which include rows reduced to
     * zero */
    const uint64_t dense_ratio = st->trace_level == APPLY_TRACER ? 5 : 2;
    if (st->nf == 0 && st->in_final_reduction_step == 0 && mat->nrl > 0
            && st->zz_unit == 0
            && dense_ratio * nnz >= (uint64_t)mat->nrl * mat->ncr) {
        /* when learning the trace we need to know which rows of mat->tr
         * reduce to new pivots and which known pivots they used */
        const int learn = st->trace_level == LEARN_TRACER;
        const len_t nrl = mat->nrl;
        len_t *rid      = NULL;
        uint8_t *kept   = NULL;
        LA_CF_T **dm    = LA_FF(sparse_AB_CD_linear_algebra)(
                mat, tbr, bs, st, learn ? &rid : NULL);
        if (learn) {
            kept = (uint8_t *)calloc((uint64_t)nrl, sizeof(uint8_t));
        }
        if (mat->np > 0) {
            dm  = LA_FF(exact_dense_linear_algebra)(dm, mat, st, rid, kept);
            dm  = LA_FF(interreduce_dense_matrix)(dm, mat->ncr, st->fc, st->nthrds);
        }
        if (learn) {
            for (len_t i = 0; i < nrl; ++i) {
                if (kept[i] == 0) {
                    free(mat->tr[i]);
                    mat->tr[i] = NULL;
                }
            }
            construct_trace(st->tr, mat, tbr);
            free(mat->rrb);
            mat->rrb = NULL;
            for (len_t i = 0; i < nrl; ++i) {
                free(mat->tr[i]);
                mat->tr[i] = NULL;
            }
            free(kept);
            free(rid);
        }
        LA_FF(convert_to_sparse_matrix_rows)(mat, dm);
        if (dm) {
            for (len_t i = 0; i < mat->ncr; ++i) {
                free(dm[i]);
            }
            free(dm);
        }
        st->np = mat->nr = mat->sz = mat->np;
    } else {
        /* allocate temporary storage space for sparse
         * coefficients of all pivot rows */
        mat->LA_CF  = realloc(mat->LA_CF,
                (uint64_t)mat->nr * sizeof(LA_CF_T *));
        LA_FF(exact_sparse_reduced_echelon_form)(mat, tbr, bs, st);
    }

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->la_ctime  +=  ct1 - ct0;
    st->la_rtime  +=  rt1 - rt0;

    st->num_zerored += (mat->nrl - mat->np);
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%9d new %7d zero", mat->np, mat->nrl - mat->np);
        fflush(VERBSTREAM);
    }
}

static int LA_FF(exact_application_sparse_linear_algebra)(
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    int ret;

    /* allocate temporary storage space for sparse
     * coefficients of all pivot rows */
    mat->LA_CF = realloc(mat->LA_CF,
            (uint64_t)mat->nr * sizeof(LA_CF_T *));
    ret = LA_FF(exact_application_sparse_reduced_echelon_form)(mat, bs, st);

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->la_ctime  +=  ct1 - ct0;
    st->la_rtime  +=  rt1 - rt0;

    st->num_zerored += (mat->nrl - mat->np);
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%9d new %7d zero", mat->np, mat->nrl - mat->np);
        fflush(VERBSTREAM);
    }

    return ret;
}

static void LA_FF(exact_trace_sparse_linear_algebra)(
        trace_t *trace,
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* allocate temporary storage space for sparse
     * coefficients of all pivot rows */
    mat->LA_CF  = realloc(mat->LA_CF,
            (uint64_t)mat->nr * sizeof(LA_CF_T *));
    LA_FF(exact_trace_sparse_reduced_echelon_form)(trace, mat, bs, st);

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->la_ctime  +=  ct1 - ct0;
    st->la_rtime  +=  rt1 - rt0;

    st->num_zerored += (mat->nrl - mat->np);
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%9d new %7d zero", mat->np, mat->nrl - mat->np);
        fflush(VERBSTREAM);
    }
}

static void LA_FF(exact_sparse_dense_linear_algebra)(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    const len_t ncr = mat->ncr;

    /* generate updated dense D part via reduction of CD with AB */
    LA_CF_T **dm;
    dm  = LA_FF(sparse_AB_CD_linear_algebra)(mat, tbr, bs, st, NULL);
    if (mat->np > 0) {
        dm  = LA_FF(exact_dense_linear_algebra)(dm, mat, st, NULL, NULL);
        dm  = LA_FF(interreduce_dense_matrix)(dm, ncr, st->fc, st->nthrds);
    }

    /* convert dense matrix back to sparse matrix representation,
     * use tmpcf for storing the coefficient arrays */
    LA_FF(convert_to_sparse_matrix_rows)(mat, dm);

    /* free dm */
    if (dm) {
        for (i = 0; i < ncr; ++i) {
            free(dm[i]);
        }
        free(dm);
        dm  = NULL;
    }

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->la_ctime  +=  ct1 - ct0;
    st->la_rtime  +=  rt1 - rt0;

    st->num_zerored += (mat->nrl - mat->np);
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%9d new %7d zero", mat->np, mat->nrl - mat->np);
        fflush(VERBSTREAM);
    }
}

static void LA_FF(probabilistic_sparse_dense_linear_algebra_2)(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    const len_t ncr = mat->ncr;

    /* generate updated dense D part via reduction of CD with AB */
    LA_CF_T **dm;
    dm  = LA_FF(sparse_AB_CD_linear_algebra)(mat, tbr, bs, st, NULL);
    if (mat->np > 0) {
        dm  = LA_FF(probabilistic_dense_linear_algebra)(dm, mat, st);
        dm  = LA_FF(interreduce_dense_matrix)(dm, mat->ncr, st->fc, st->nthrds);
    }

    /* convert dense matrix back to sparse matrix representation,
     * use tmpcf for storing the coefficient arrays */
    LA_FF(convert_to_sparse_matrix_rows)(mat, dm);

    /* free dm */
    if (dm) {
        for (i = 0; i < ncr; ++i) {
            free(dm[i]);
        }
        free(dm);
        dm  = NULL;
    }

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->la_ctime  +=  ct1 - ct0;
    st->la_rtime  +=  rt1 - rt0;

    st->num_zerored += (mat->nrl - mat->np);
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%9d new %7d zero", mat->np, mat->nrl - mat->np);
        fflush(VERBSTREAM);
    }
}

static void LA_FF(probabilistic_sparse_dense_linear_algebra)(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        )
{
    len_t i;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    const len_t ncr = mat->ncr;

    /* generate updated dense D part via reduction of CD with AB */
    LA_CF_T **dm = NULL;
    mat->np = 0;
    dm      = LA_FF(probabilistic_sparse_dense_echelon_form)(mat, bs, st);
    dm      = LA_FF(interreduce_dense_matrix)(dm, mat->ncr, st->fc, st->nthrds);

    /* convert dense matrix back to sparse matrix representation,
     * use tmpcf for storing the coefficient arrays */
    LA_FF(convert_to_sparse_matrix_rows)(mat, dm);

    /* free dm */
    if (dm) {
        for (i = 0; i < ncr; ++i) {
            free(dm[i]);
        }
        free(dm);
        dm  = NULL;
    }

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->la_ctime  +=  ct1 - ct0;
    st->la_rtime  +=  rt1 - rt0;

    st->num_zerored += (mat->nrl - mat->np);
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%9d new %7d zero", mat->np, mat->nrl - mat->np);
        fflush(VERBSTREAM);
    }
}

static void LA_FF(interreduce_matrix_rows)(
        mat_t *mat,
        bs_t *bs,
        md_t *st,
        const int free_basis
        )
{
    len_t i, j, k, l;

    const len_t nrows = mat->nr;
    const len_t ncols = mat->nc;

    /* adjust displaying timings for statistic printout */
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "                          ");
    }

    mat->tr = realloc(mat->tr, (uint64_t)ncols * sizeof(hm_t *));

    mat->LA_CF  = realloc(mat->LA_CF,
            (uint64_t)ncols * sizeof(LA_CF_T *));
    memset(mat->LA_CF, 0, (uint64_t)ncols * sizeof(LA_CF_T *));
    hm_t **pivs = (hm_t **)calloc((uint64_t)ncols, sizeof(hm_t *));
    /* copy coefficient arrays from basis in matrix, maybe
     * several rows need the same coefficient arrays, but we
     * cannot share them here. */
    for (i = 0; i < nrows; ++i) {
        pivs[mat->rr[i][OFFSET]]  = mat->rr[i];
    }

    int64_t *dr = (int64_t *)malloc((uint64_t)ncols * sizeof(int64_t));
    /* interreduce new pivots */
    LA_CF_T *cfs;
    /* starting column, coefficient array position in tmpcf */
    hm_t sc;
    k = nrows - 1;
    for (i = 0; i < ncols; ++i) {
        l = ncols-1-i;
        if (pivs[l] != NULL) {
            memset(dr, 0, (uint64_t)ncols * sizeof(int64_t));
            cfs = bs->LA_CF[pivs[l][COEFFS]];
            const len_t os  = pivs[l][PRELOOP];
            const len_t len = pivs[l][LENGTH];
            const len_t bi  = pivs[l][BINDEX];
            const len_t mh  = pivs[l][MULT];
            const hm_t * const ds = pivs[l] + OFFSET;
            sc  = ds[0];
            for (j = 0; j < os; ++j) {
                dr[ds[j]] = (int64_t)cfs[j];
            }
            for (; j < len; j += UNROLL) {
                dr[ds[j]]   = (int64_t)cfs[j];
                dr[ds[j+1]] = (int64_t)cfs[j+1];
                dr[ds[j+2]] = (int64_t)cfs[j+2];
                dr[ds[j+3]] = (int64_t)cfs[j+3];
            }
            free(pivs[l]);
            pivs[l] = NULL;
            pivs[l] = mat->tr[k--] =
                LA_FF(reduce_dense_row_by_known_pivots_sparse)(
                        dr, mat, bs, pivs, sc, l, mh, bi, 0,  st);
        }
    }
    if (free_basis != 0) {
        /* free now all polynomials in the basis and reset bs->ld to 0. */
        free_basis_elements(bs);
    }
    free(mat->rr);
    mat->rr = NULL;
    mat->np = nrows;
    free(pivs);
    free(dr);
}

#undef LA_CF_T
#undef LA_CF
#undef LA_FF
#undef LA_RANDOM_MULTIPLIER
#undef LA_WIDE
#undef LA_ACC_BITS
#undef LA_ACC_REDUCED
#undef LA_ACC_MONT
#undef LA_MP_SHIFT
#undef LA_ACC_T
#undef LA_NR
