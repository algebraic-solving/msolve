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

/* Applying a learned trace at up to ML primes below 2^31 at once.
 *
 * The rounds of a trace are the same for all good primes, only the
 * coefficients differ. Once the matrices of all rounds are stored in the
 * trace, see tc_t, the trace is applied at ML primes in one pass: each
 * coefficient of a basis element is an array of ML coefficients, one per
 * prime or lane, and the dense rows of the linear algebra hold ML entries
 * per column side by side, so that a pivot row is read once for all
 * primes and its products are computed for all lanes by one vector
 * instruction. All lanes share the supports of the basis elements, those
 * of the elements stored in the trace: a coefficient vanishing at one
 * prime is a zero entry of its lane. A lane whose new element has
 * another lead term is the one of a bad prime and is dropped; the other
 * lanes go on. A lane whose new element has a term outside of the stored
 * support is dropped, too, but its prime is not taken as a bad one: the
 * stored support comes from a single prime, at which a coefficient may
 * vanish by chance, so that the support of the good primes is larger.
 * Such primes are left to an application of the trace at that prime
 * alone. */

#define ML 8

/* the matrices with at least this many reducer rows have their rows reduced
 * in pairs, see ml_round() */
#define ML_PAIR_MIN_ROWS 4000

typedef struct ml_t ml_t;
struct ml_t
{
    len_t nl;           /* number of lanes */
    uint64_t p[ML];     /* the primes, 1 for unused lanes */
    uint64_t big[ML];   /* the largest multiple of p below 2^63 */
    uint64_t mu[ML];    /* floor(2^64 / p) for the reductions mod p */
    uint32_t act;       /* the lanes still alive */
    uint32_t und;       /* the lanes dropped for a term outside of a
                           stored support, see above */
    len_t ld;           /* basis elements */
    len_t sz;
    hm_t **hm;          /* the elements, COEFFS is the index of cf */
    uint32_t **cf;      /* their coefficients, ML per term */
    len_t ncf;          /* size of cf */
    int dense;          /* the elimination of the rounds forced (0 or
                           1), -1 if not, see ml_dense_forced() */
};

/* x mod p for x < 2^63 by the pre-inverse mu = floor(2^64 / p): the
 * quotient mulhi(x, mu) is at most one too small */
static inline uint64_t ml_mod(
        const uint64_t x,
        const uint64_t p,
        const uint64_t mu
        )
{
    const uint64_t q = (uint64_t)(((unsigned __int128)x * mu) >> 64);
    const uint64_t r = x - q * p;
    return r >= p ? r - p : r;
}

#include "multi_dense.c" /* the dense elimination with the known pivots */

/* multiplies the coefficients of all active lanes of the row by the
 * inverse of their first coefficient; a lane whose first coefficient is
 * zero is dropped. The products are reduced by Shoup's method: with
 * w = floor(inv 2^32 / p), for a < 2^32 the remainder
 * a inv - floor(a w / 2^32) p lies in [0, 2p), and 2p < 2^32 as the
 * primes are below 2^31, so it is computed modulo 2^32. The other lanes
 * keep their coefficients. */
static void ml_normalize(
        ml_t *ml,
        uint32_t *cf,
        const len_t len
        )
{
    len_t j, l;
    uint32_t inv[ML], w[ML], p[ML], keep[ML];
    /* monic in all active lanes already, as the reduced elements are */
    for (l = 0; l < ML; ++l) {
        if ((ml->act >> l & 1) && cf[l] != 1) {
            break;
        }
    }
    if (l == ML) {
        return;
    }
    for (l = 0; l < ML; ++l) {
        inv[l]  = 1;
        w[l]    = 0;
        p[l]    = 1;
        keep[l] = 0;
        if (!(ml->act >> l & 1)) {
            continue;
        }
        if (cf[l] == 0) {
            ml->act &= ~((uint32_t)1 << l);
            continue;
        }
        inv[l]  = mod_p_inverse_32((int64_t)cf[l], (int64_t)ml->p[l]);
        w[l]    = (uint32_t)(((uint64_t)inv[l] << 32) / ml->p[l]);
        p[l]    = (uint32_t)ml->p[l];
        keep[l] = UINT32_MAX;
    }
    for (j = 0; j < len; ++j) {
        uint32_t * const c = cf + (unsigned long)j * ML;
        for (l = 0; l < ML; ++l) {
            const uint32_t a = c[l];
            const uint32_t q = (uint32_t)(((uint64_t)a * w[l]) >> 32);
            uint32_t r       = a * inv[l] - q * p[l];
            r = r >= p[l] ? r - p[l] : r;
            c[l] = (r & keep[l]) | (a & ~keep[l]);
        }
    }
}

/* adds m times the pivot row (pr, pc) of length pl but its first term to
 * the dense row dr, the entries of each lane stay below big */
static inline void ml_add_row(
        uint64_t *dr,
        const hm_t * const pr,
        const uint32_t * const pc,
        const len_t pl,
        const uint64_t * const m,
        const uint64_t * const big
        )
{
    len_t j;
#if defined HAVE_AVX512_F
    const __m512i vm = _mm512_loadu_si512((const void *)m);
    const __m512i vb = _mm512_loadu_si512((const void *)big);
    for (j = 1; j < pl; ++j) {
        uint64_t *y = dr + (unsigned long)pr[j] * ML;
        const __m512i c = _mm512_cvtepu32_epi64(
                _mm256_loadu_si256((const __m256i *)(pc + (unsigned long)j * ML)));
        __m512i t = _mm512_add_epi64(_mm512_loadu_si512((const void *)y),
                _mm512_mul_epu32(vm, c));
        const __mmask8 o = _mm512_cmpge_epu64_mask(t, vb);
        t = _mm512_mask_sub_epi64(t, o, t, vb);
        _mm512_storeu_si512((void *)y, t);
    }
#elif defined HAVE_AVX2
    /* the lanes in two halves of four; AVX2 compares 64-bit integers
     * only as signed ones, with the sign bits flipped t >= big becomes
     * t > big - 1 */
    const __m256i sg  = _mm256_set1_epi64x((long long)((uint64_t)1 << 63));
    const __m256i m0  = _mm256_loadu_si256((const __m256i *)m);
    const __m256i m1  = _mm256_loadu_si256((const __m256i *)(m + 4));
    const __m256i b0  = _mm256_loadu_si256((const __m256i *)big);
    const __m256i b1  = _mm256_loadu_si256((const __m256i *)(big + 4));
    const __m256i one = _mm256_set1_epi64x(1);
    const __m256i c0  = _mm256_xor_si256(_mm256_sub_epi64(b0, one), sg);
    const __m256i c1  = _mm256_xor_si256(_mm256_sub_epi64(b1, one), sg);
    for (j = 1; j < pl; ++j) {
        __m256i *y = (__m256i *)(dr + (unsigned long)pr[j] * ML);
        const uint32_t *c = pc + (unsigned long)j * ML;
        const __m256i v0 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)c));
        const __m256i v1 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(c + 4)));
        __m256i t0 = _mm256_add_epi64(_mm256_loadu_si256(y), _mm256_mul_epu32(m0, v0));
        __m256i t1 = _mm256_add_epi64(_mm256_loadu_si256(y + 1), _mm256_mul_epu32(m1, v1));
        const __m256i o0 = _mm256_cmpgt_epi64(_mm256_xor_si256(t0, sg), c0);
        const __m256i o1 = _mm256_cmpgt_epi64(_mm256_xor_si256(t1, sg), c1);
        t0 = _mm256_sub_epi64(t0, _mm256_and_si256(o0, b0));
        t1 = _mm256_sub_epi64(t1, _mm256_and_si256(o1, b1));
        _mm256_storeu_si256(y, t0);
        _mm256_storeu_si256(y + 1, t1);
    }
#elif defined __aarch64__
    /* the lanes in four pairs, vmull_u32 multiplies two 32-bit lanes to
     * 64-bit products; the multipliers are below 2^32 */
    len_t l;
    uint32x2_t mv[ML/2];
    uint64x2_t bv[ML/2];
    for (l = 0; l < ML/2; ++l) {
        mv[l] = vmovn_u64(vld1q_u64(m + 2*l));
        bv[l] = vld1q_u64(big + 2*l);
    }
    for (j = 1; j < pl; ++j) {
        uint64_t *y = dr + (unsigned long)pr[j] * ML;
        const uint32_t *c = pc + (unsigned long)j * ML;
        for (l = 0; l < ML/2; ++l) {
            uint64x2_t t = vaddq_u64(vld1q_u64(y + 2*l),
                    vmull_u32(mv[l], vld1_u32(c + 2*l)));
            const uint64x2_t o = vcgeq_u64(t, bv[l]);
            t = vsubq_u64(t, vandq_u64(o, bv[l]));
            vst1q_u64(y + 2*l, t);
        }
    }
#else
    len_t l;
    for (j = 1; j < pl; ++j) {
        uint64_t *y = dr + (unsigned long)pr[j] * ML;
        const uint32_t *c = pc + (unsigned long)j * ML;
        for (l = 0; l < ML; ++l) {
            const uint64_t t = y[l] + m[l] * c[l];
            y[l] = t >= big[l] ? t - big[l] : t;
        }
    }
#endif
}

/* as ml_add_row() for two dense rows, m1 times the pivot row to dr1 and m2
 * times to dr2, the data of the pivot row are read once */
static inline void ml_add_row2(
        uint64_t *dr1,
        uint64_t *dr2,
        const hm_t * const pr,
        const uint32_t * const pc,
        const len_t pl,
        const uint64_t * const m1,
        const uint64_t * const m2,
        const uint64_t * const big
        )
{
    len_t j;
#if defined HAVE_AVX512_F
    const __m512i vm1 = _mm512_loadu_si512((const void *)m1);
    const __m512i vm2 = _mm512_loadu_si512((const void *)m2);
    const __m512i vb  = _mm512_loadu_si512((const void *)big);
    for (j = 1; j < pl; ++j) {
        uint64_t *y1 = dr1 + (unsigned long)pr[j] * ML;
        uint64_t *y2 = dr2 + (unsigned long)pr[j] * ML;
        const __m512i c = _mm512_cvtepu32_epi64(
                _mm256_loadu_si256((const __m256i *)(pc + (unsigned long)j * ML)));
        __m512i t1 = _mm512_add_epi64(_mm512_loadu_si512((const void *)y1),
                _mm512_mul_epu32(vm1, c));
        __m512i t2 = _mm512_add_epi64(_mm512_loadu_si512((const void *)y2),
                _mm512_mul_epu32(vm2, c));
        t1 = _mm512_mask_sub_epi64(t1, _mm512_cmpge_epu64_mask(t1, vb), t1, vb);
        t2 = _mm512_mask_sub_epi64(t2, _mm512_cmpge_epu64_mask(t2, vb), t2, vb);
        _mm512_storeu_si512((void *)y1, t1);
        _mm512_storeu_si512((void *)y2, t2);
    }
#elif defined HAVE_AVX2
    /* as ml_add_row() for both rows, the entries of the pivot row are
     * read once; see there for the comparison */
    const __m256i sg  = _mm256_set1_epi64x((long long)((uint64_t)1 << 63));
    const __m256i one = _mm256_set1_epi64x(1);
    const __m256i b0  = _mm256_loadu_si256((const __m256i *)big);
    const __m256i b1  = _mm256_loadu_si256((const __m256i *)(big + 4));
    const __m256i c0  = _mm256_xor_si256(_mm256_sub_epi64(b0, one), sg);
    const __m256i c1  = _mm256_xor_si256(_mm256_sub_epi64(b1, one), sg);
    const __m256i p00 = _mm256_loadu_si256((const __m256i *)m1);
    const __m256i p01 = _mm256_loadu_si256((const __m256i *)(m1 + 4));
    const __m256i p10 = _mm256_loadu_si256((const __m256i *)m2);
    const __m256i p11 = _mm256_loadu_si256((const __m256i *)(m2 + 4));
    for (j = 1; j < pl; ++j) {
        __m256i *y1 = (__m256i *)(dr1 + (unsigned long)pr[j] * ML);
        __m256i *y2 = (__m256i *)(dr2 + (unsigned long)pr[j] * ML);
        const uint32_t *c = pc + (unsigned long)j * ML;
        const __m256i v0 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)c));
        const __m256i v1 = _mm256_cvtepu32_epi64(_mm_loadu_si128((const __m128i *)(c + 4)));
        __m256i t00 = _mm256_add_epi64(_mm256_loadu_si256(y1), _mm256_mul_epu32(p00, v0));
        __m256i t01 = _mm256_add_epi64(_mm256_loadu_si256(y1 + 1), _mm256_mul_epu32(p01, v1));
        __m256i t10 = _mm256_add_epi64(_mm256_loadu_si256(y2), _mm256_mul_epu32(p10, v0));
        __m256i t11 = _mm256_add_epi64(_mm256_loadu_si256(y2 + 1), _mm256_mul_epu32(p11, v1));
        t00 = _mm256_sub_epi64(t00, _mm256_and_si256(_mm256_cmpgt_epi64(
                        _mm256_xor_si256(t00, sg), c0), b0));
        t01 = _mm256_sub_epi64(t01, _mm256_and_si256(_mm256_cmpgt_epi64(
                        _mm256_xor_si256(t01, sg), c1), b1));
        t10 = _mm256_sub_epi64(t10, _mm256_and_si256(_mm256_cmpgt_epi64(
                        _mm256_xor_si256(t10, sg), c0), b0));
        t11 = _mm256_sub_epi64(t11, _mm256_and_si256(_mm256_cmpgt_epi64(
                        _mm256_xor_si256(t11, sg), c1), b1));
        _mm256_storeu_si256(y1, t00);
        _mm256_storeu_si256(y1 + 1, t01);
        _mm256_storeu_si256(y2, t10);
        _mm256_storeu_si256(y2 + 1, t11);
    }
#elif defined __aarch64__
    /* as ml_add_row() with the 32-bit products of both multipliers for
     * the entries of the pivot row read once */
    len_t l;
    uint32x2_t mv1[ML/2], mv2[ML/2];
    uint64x2_t bv[ML/2];
    for (l = 0; l < ML/2; ++l) {
        mv1[l] = vmovn_u64(vld1q_u64(m1 + 2*l));
        mv2[l] = vmovn_u64(vld1q_u64(m2 + 2*l));
        bv[l]  = vld1q_u64(big + 2*l);
    }
    for (j = 1; j < pl; ++j) {
        uint64_t *y1 = dr1 + (unsigned long)pr[j] * ML;
        uint64_t *y2 = dr2 + (unsigned long)pr[j] * ML;
        const uint32_t *c = pc + (unsigned long)j * ML;
        for (l = 0; l < ML/2; ++l) {
            const uint32x2_t cv = vld1_u32(c + 2*l);
            uint64x2_t t1 = vaddq_u64(vld1q_u64(y1 + 2*l),
                    vmull_u32(mv1[l], cv));
            uint64x2_t t2 = vaddq_u64(vld1q_u64(y2 + 2*l),
                    vmull_u32(mv2[l], cv));
            t1 = vsubq_u64(t1, vandq_u64(vcgeq_u64(t1, bv[l]), bv[l]));
            t2 = vsubq_u64(t2, vandq_u64(vcgeq_u64(t2, bv[l]), bv[l]));
            vst1q_u64(y1 + 2*l, t1);
            vst1q_u64(y2 + 2*l, t2);
        }
    }
#else
    ml_add_row(dr1, pr, pc, pl, m1, big);
    ml_add_row(dr2, pr, pc, pl, m2, big);
    (void)j;
#endif
}

/* reduces the dense rows dr1 and dr2 together, as ml_reduce_row() does for
 * each of them, the pivot rows are read once for both. The remainders go to
 * rc1, rv1 and rc2, rv2, their lengths to *n1 and *n2. */
static void ml_reduce_rows2(
        ml_t *ml,
        uint64_t *dr1,
        uint64_t *dr2,
        const len_t sc,
        const len_t nc,
        hm_t * const *piv,
        uint32_t * const *pcf,
        hm_t *rc1,
        uint32_t *rv1,
        len_t *n1,
        hm_t *rc2,
        uint32_t *rv2,
        len_t *n2
        )
{
    len_t c, l, nr1 = 0, nr2 = 0;
    uint64_t m1[ML], m2[ML];
    for (c = sc; c < nc; ++c) {
        uint64_t * const x1 = dr1 + (unsigned long)c * ML;
        uint64_t * const x2 = dr2 + (unsigned long)c * ML;
        uint64_t a1 = 0, a2 = 0;
        for (l = 0; l < ML; ++l) {
            a1 |= x1[l];
            a2 |= x2[l];
        }
        if ((a1 | a2) == 0) {
            continue;
        }
        a1 = a2 = 0;
        for (l = 0; l < ML; ++l) {
            const uint64_t v1 = ml_mod(x1[l], ml->p[l], ml->mu[l]);
            const uint64_t v2 = ml_mod(x2[l], ml->p[l], ml->mu[l]);
            x1[l] = 0;
            x2[l] = 0;
            const int live = ml->act >> l & 1;
            m1[l] = (v1 == 0 || !live) ? 0 : ml->p[l] - v1;
            m2[l] = (v2 == 0 || !live) ? 0 : ml->p[l] - v2;
            a1 |= m1[l];
            a2 |= m2[l];
        }
        if ((a1 | a2) == 0) {
            continue;
        }
        if (piv[c] != NULL) {
            if (a1 != 0 && a2 != 0) {
                ml_add_row2(dr1, dr2, piv[c] + OFFSET, pcf[c], piv[c][LENGTH],
                        m1, m2, ml->big);
            } else if (a1 != 0) {
                ml_add_row(dr1, piv[c] + OFFSET, pcf[c], piv[c][LENGTH], m1, ml->big);
            } else {
                ml_add_row(dr2, piv[c] + OFFSET, pcf[c], piv[c][LENGTH], m2, ml->big);
            }
            continue;
        }
        if (a1 != 0) {
            rc1[nr1] = c;
            for (l = 0; l < ML; ++l) {
                rv1[(unsigned long)nr1*ML + l] = (uint32_t)(m1[l] == 0 ? 0 : ml->p[l] - m1[l]);
            }
            nr1++;
        }
        if (a2 != 0) {
            rc2[nr2] = c;
            for (l = 0; l < ML; ++l) {
                rv2[(unsigned long)nr2*ML + l] = (uint32_t)(m2[l] == 0 ? 0 : ml->p[l] - m2[l]);
            }
            nr2++;
        }
    }
    *n1 = nr1;
    *n2 = nr2;
}

/* the rows of the matrix stored in the trace, decompressed if needed */
static hm_t **ml_rows(
        const tc_t * const tc,
        hm_t **buf
        )
{
    len_t i;
    const len_t nr = tc->nru + tc->nrl;
    hm_t **rows = (hm_t **)malloc((unsigned long)(nr + 1) * sizeof(hm_t *));
    *buf = NULL;
    if (tc->raw) {
        for (i = 0; i < nr; ++i) {
            rows[i] = (hm_t *)(tc->rows + tc->ro[i]);
        }
        return rows;
    }
    unsigned long sz = 0;
    for (i = 0; i < nr; ++i) {
        sz += cached_row_length(tc, i) + OFFSET;
    }
    *buf = (hm_t *)malloc(sz * sizeof(hm_t));
    sz = 0;
    for (i = 0; i < nr; ++i) {
        rows[i] = *buf + sz;
        decompress_row(rows[i], tc->rows + tc->ro[i]);
        sz += rows[i][LENGTH] + OFFSET;
    }
    return rows;
}

/* reduces the dense row dr from column sc on by the pivots, piv[c] is the
 * row of the pivot of column c and pcf[c] its coefficients. Writes the
 * columns of the remainder to rc and their coefficients, ML per column, to
 * rv, returns their number. dr is zero afterwards. */
static len_t ml_reduce_row(
        ml_t *ml,
        uint64_t *dr,
        const len_t sc,
        const len_t nc,
        hm_t * const *piv,
        uint32_t * const *pcf,
        hm_t *rc,
        uint32_t *rv
        )
{
    len_t c, l, nr = 0;
    uint64_t m[ML];
    for (c = sc; c < nc; ++c) {
        uint64_t * const x = dr + (unsigned long)c * ML;
        uint64_t any = 0;
        for (l = 0; l < ML; ++l) {
            any |= x[l];
        }
        if (any == 0) {
            continue;
        }
        any = 0;
        for (l = 0; l < ML; ++l) {
            const uint64_t v = ml_mod(x[l], ml->p[l], ml->mu[l]);
            x[l] = 0;
            m[l] = (v == 0 || !(ml->act >> l & 1)) ? 0 : ml->p[l] - v;
            any |= m[l];
        }
        if (any == 0) {
            continue;
        }
        if (piv[c] != NULL) {
            ml_add_row(dr, piv[c] + OFFSET, pcf[c], piv[c][LENGTH], m, ml->big);
            continue;
        }
        rc[nr] = c;
        for (l = 0; l < ML; ++l) {
            rv[(unsigned long)nr*ML + l] = (uint32_t)(m[l] == 0 ? 0 : ml->p[l] - m[l]);
        }
        nr++;
    }
    return nr;
}

/* makes the remainder of nr terms, columns rc and coefficients rv (ML per
 * term), a new pivot: the lanes without its lead term are the ones of bad
 * primes and are dropped, the others are made monic. The row of the pivot
 * goes to piv[] and pcf[] at its lead column and to np[], npc[] at *nnp.
 * Returns 0 if no lane is left. */
static int ml_new_pivot(
        ml_t *ml,
        const hm_t * const rc,
        const uint32_t * const rv,
        const len_t nr,
        hm_t **piv,
        uint32_t **pcf,
        hm_t **np,
        uint32_t **npc,
        len_t *nnp
        )
{
    len_t l;

    if (nr == 0) {
        /* reduces to zero in all lanes: no good prime */
        return 0;
    }
    for (l = 0; l < ML; ++l) {
        if ((ml->act >> l & 1) && rv[l] == 0) {
            ml->act &= ~((uint32_t)1 << l);
        }
    }
    if (ml->act == 0) {
        return 0;
    }
    hm_t *row = (hm_t *)malloc((unsigned long)(nr + OFFSET) * sizeof(hm_t));
    row[LENGTH]  = nr;
    row[PRELOOP] = nr % UNROLL;
    memcpy(row + OFFSET, rc, (unsigned long)nr * sizeof(hm_t));
    uint32_t *pc = (uint32_t *)malloc((unsigned long)nr * ML * sizeof(uint32_t));
    memcpy(pc, rv, (unsigned long)nr * ML * sizeof(uint32_t));
    ml_normalize(ml, pc, nr);
    piv[rc[0]] = row;
    pcf[rc[0]] = pc;
    np[*nnp]   = row;
    npc[*nnp]  = pc;
    (*nnp)++;
    return 1;
}

/* In the final reduction the rows to be reduced are the minimal basis
 * elements. A row none of whose terms but its lead one lies in the column
 * of a known pivot or in the lead column of a row is reduced already, its
 * remainder is the row itself. Returns the number of the rows to be
 * reduced and writes their indices to ord, by increasing index: all rows
 * if a lead term does not lie in a column of its own on the right or
 * vanishes in all active lanes, so that it would not be the lead term of
 * the remainder. */
static len_t ml_final_rows_to_reduce(
        const ml_t * const ml,
        hm_t * const *rows,
        const len_t nrl,
        const len_t ncl,
        const len_t nc,
        len_t *ord
        )
{
    len_t i, j, l, n = 0;

    uint8_t *lead = (uint8_t *)calloc((unsigned long)nc + 1, sizeof(uint8_t));
    int all = 0;
    for (i = 0; i < nrl && !all; ++i) {
        const hm_t * const r      = rows[i];
        const uint32_t * const cf = ml->cf[r[COEFFS]];
        uint32_t live = 0;
        for (l = 0; l < ML; ++l) {
            live |= (ml->act >> l & 1) && cf[l] != 0;
        }
        if (r[LENGTH] == 0 || r[OFFSET] < ncl || lead[r[OFFSET]] || !live) {
            all = 1;
            break;
        }
        lead[r[OFFSET]] = 1;
    }
    for (i = 0; i < nrl; ++i) {
        const hm_t * const r = rows[i] + OFFSET;
        const len_t len      = rows[i][LENGTH];
        int red = all;
        /* the columns of a row taken over have to increase */
        for (j = 1; j < len && !red; ++j) {
            red = r[j] <= r[j-1] || r[j] < ncl || lead[r[j]];
        }
        if (red) {
            ord[n++] = i;
        }
    }
    free(lead);
    return n;
}

/* the remainder of the row r of the final reduction which is reduced
 * already, see ml_final_rows_to_reduce(): its terms with a nonzero
 * coefficient in an active lane, the other lanes are zero, as
 * ml_reduce_row() leaves them. Returns their number. */
static len_t ml_reduced_row(
        const ml_t * const ml,
        const hm_t * const r,
        hm_t *rc,
        uint32_t *rv
        )
{
    len_t j, l, nr = 0;

    const uint32_t * const cf = ml->cf[r[COEFFS]];
    uint32_t keep[ML];
    for (l = 0; l < ML; ++l) {
        keep[l] = (ml->act >> l & 1) ? UINT32_MAX : 0;
    }
    for (j = 0; j < r[LENGTH]; ++j) {
        uint32_t any = 0;
        uint32_t * const v = rv + (unsigned long)nr * ML;
        for (l = 0; l < ML; ++l) {
            v[l] = cf[(unsigned long)j*ML + l] & keep[l];
            any |= v[l];
        }
        if (any != 0) {
            rc[nr++] = r[OFFSET+j];
        }
    }
    return nr;
}

static int ml_cmp_hm(
        const void *a,
        const void *b
        )
{
    const hm_t x = *(const hm_t *)a;
    const hm_t y = *(const hm_t *)b;
    return (x > y) - (x < y);
}

/* the columns of the new pivots of a round in its right part, those of the
 * lead terms nlms[0], ..., nlms[nn-1] of its new elements, by increasing
 * column to pp; hc holds the hash table positions of the columns. Returns
 * 0 if they are not nn columns. */
static int ml_new_pivot_columns(
        const hm_t * const hc,
        const len_t ncr,
        const hm_t * const nlms,
        const len_t nn,
        len_t *pp
        )
{
    len_t j, n = 0;

    hm_t *s = (hm_t *)malloc((unsigned long)(nn + 1) * sizeof(hm_t));
    memcpy(s, nlms, (unsigned long)nn * sizeof(hm_t));
    qsort(s, nn, sizeof(hm_t), ml_cmp_hm);
    int ok = 1;
    for (j = 0; j < ncr && ok; ++j) {
        if (bsearch(hc + j, s, nn, sizeof(hm_t), ml_cmp_hm) != NULL) {
            if (n == nn) {
                ok = 0;
            } else {
                pp[n++] = j;
            }
        }
    }
    free(s);
    return ok && n == nn;
}

/* the elimination of the rounds forced by NEOGB_MULTI_DENSE (0 or 1), -1 if
 * it is not, see ml_dense_choice(). Without the AVX2 kernel of
 * multi_dense.c the rounds are eliminated row by row: the portable one is
 * slower (on an Apple M4 Max, NEON, the passes of square1.sZ took 5%
 * longer when they timed it), it is only used where NEOGB_MULTI_DENSE is
 * 1. */
static int ml_dense_forced(
        void
        )
{
    const char * const e = getenv("NEOGB_MULTI_DENSE");
    if (e != NULL) {
        return atoi(e) != 0;
    }
#ifdef HAVE_AVX2
    return -1;
#else
    return 0;
#endif
}

/* The elimination of a round of a pass: by ml_dense_round() (1) or row by row
 * (0), see ml_round(). Unless NEOGB_MULTI_DENSE forces one, the first
 * application of a round in the passes is made row by row, the second one
 * by ml_dense_round(), the later ones by the one taking less time, see
 * ml_dense_record(): the first two trial passes of lifting-gb.c time both
 * ways, see core_f4_multi_round_times(). */
static int ml_dense_choice(
        const ml_t * const ml,
        const tc_t * const tc
        )
{
    if (ml->dense >= 0) {
        return ml->dense;
    }
    if (__atomic_load_n(&tc->mlno, __ATOMIC_RELAXED)) {
        return 0;
    }
    const uint32_t t0 = __atomic_load_n(tc->mlt, __ATOMIC_RELAXED);
    const uint32_t t1 = __atomic_load_n(tc->mlt + 1, __ATOMIC_RELAXED);
    if (t0 == 0) {
        return 0;
    }
    if (t1 == 0) {
        return 1;
    }
    return t1 < t0;
}

/* records the time t in seconds of an application of the round of tc by
 * the elimination e, see ml_dense_choice(): the least one is kept */
static void ml_dense_record(
        tc_t * const tc,
        const int e,
        const double t
        )
{
    const double x  = t * 1e7 + 1;
    const uint32_t v = x < (double)(UINT32_MAX - 1) ? (uint32_t)x : UINT32_MAX - 1;
    uint32_t o = __atomic_load_n(tc->mlt + e, __ATOMIC_RELAXED);
    while ((o == 0 || v < o) && !__atomic_compare_exchange_n(tc->mlt + e,
                &o, v, 0, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
    }
}

/* The elimination of a round by mld_rref(), see multi_dense.c: the rows to
 * be reduced are reduced by the known pivots (in pairs if dr2 is not
 * NULL, as in ml_round()), their remainders are put in reduced row
 * echelon form with the pivots of the columns of the lead terms nlms of
 * the nn new elements, part after part, see mld_split(); its rows become
 * new pivots as by ml_new_pivot() once all parts are, each part being
 * freed when its rows are converted. Returns 0, changing nothing but rc,
 * rv, rc2 and rv2, if the round does not apply so: not as many rows to be
 * reduced as new elements, a left column without a pivot, or pivots which
 * are not those of all active lanes; -1 likewise if the dense rows of a
 * part would take too much room, see mld_too_large(), unless
 * NEOGB_MULTI_DENSE forces the dense elimination. */
static int ml_dense_round(
        ml_t *ml,
        hm_t * const *rows,
        const len_t nru,
        const len_t nrl,
        const len_t ncl,
        const len_t nc,
        const hm_t * const hc,
        const hm_t * const nlms,
        const len_t nn,
        hm_t **piv,
        uint32_t **pcf,
        uint64_t *dr,
        uint64_t *dr2,
        hm_t *rc,
        uint32_t *rv,
        hm_t *rc2,
        uint32_t *rv2,
        hm_t **np,
        uint32_t **npc,
        len_t *nnp
        )
{
    len_t i, j, k, l;

    if (nn == 0 || nrl != nn) {
        return 0;
    }
    len_t *pp = (len_t *)malloc((unsigned long)(nn + 1) * sizeof(len_t));
    if (!ml_new_pivot_columns(hc, nc - ncl, nlms, nn, pp)) {
        free(pp);
        return 0;
    }
    mld_t d;
    mld_init(&d, ml->p, ml->mu, ml->act, nn, nc - ncl, pp);
    free(pp);
    int ok = 1;
    for (i = 0; i < nrl; i += dr2 != NULL ? 2 : 1) {
        const len_t n2 = dr2 != NULL && i + 1 < nrl ? 2 : 1;
        hm_t sc = nc;
        for (len_t q = 0; q < n2; ++q) {
            const hm_t * const r      = rows[nru+i+q];
            const uint32_t * const cf = ml->cf[r[COEFFS]];
            uint64_t * const x        = q == 0 ? dr : dr2;
            for (j = 0; j < r[LENGTH]; ++j) {
                const hm_t c = r[OFFSET+j];
                for (l = 0; l < ML; ++l) {
                    x[(unsigned long)c*ML + l] = cf[(unsigned long)j*ML + l];
                }
                if (c < sc) {
                    sc = c;
                }
            }
        }
        len_t nr[2] = {0, 0};
        if (n2 == 2) {
            ml_reduce_rows2(ml, dr, dr2, sc, ncl, piv, pcf, rc, rv, nr,
                    rc2, rv2, nr + 1);
            mld_set_row(&d, i + 1, dr2 + (unsigned long)ncl * ML);
        } else {
            nr[0] = ml_reduce_row(ml, dr, sc, ncl, piv, pcf, rc, rv);
        }
        mld_set_row(&d, i, dr + (unsigned long)ncl * ML);
        ok = ok && nr[0] == 0 && nr[1] == 0;
    }
    ok = ok && mld_split(&d) == 0;
    int room = 0;
    if (ok && ml->dense != 1 && mld_too_large(&d)) {
        ok   = 0;
        room = 1;
    }
    /* the rows of the new pivots, monic in the active lanes */
    hm_t **pr     = (hm_t **)malloc((unsigned long)(nn + 1) * sizeof(hm_t *));
    uint32_t **pv = (uint32_t **)malloc((unsigned long)(nn + 1) * sizeof(uint32_t *));
    len_t m = 0;
    for (len_t q = 0; q < d.ns && ok; ++q) {
        mld_t * const s = d.sub + q;
        mld_fill(&d, q);
        ok = mld_rref(s) == 0;
        for (k = 0; k < s->nb && ok; ++k) {
            const len_t n = mld_row(s, k, rc, rv);
            hm_t *row = (hm_t *)malloc((unsigned long)(n + OFFSET) * sizeof(hm_t));
            row[LENGTH]  = n;
            row[PRELOOP] = n % UNROLL;
            for (j = 0; j < n; ++j) {
                row[OFFSET+j] = rc[j] + ncl;
            }
            pv[m] = (uint32_t *)malloc((unsigned long)n * ML * sizeof(uint32_t));
            memcpy(pv[m], rv, (unsigned long)n * ML * sizeof(uint32_t));
            pr[m++] = row;
        }
    }
    mld_free(&d);
    for (k = 0; k < m; ++k) {
        if (ok) {
            piv[pr[k][OFFSET]] = pr[k];
            pcf[pr[k][OFFSET]] = pv[k];
            np[*nnp]  = pr[k];
            npc[*nnp] = pv[k];
            (*nnp)++;
        } else {
            free(pr[k]);
            free(pv[k]);
        }
    }
    free(pr);
    free(pv);
    return ok ? 1 : (room ? -1 : 0);
}

/* the positions of the columns ncl, ..., nc-1 of the round tc in the
 * hash table bht of the input basis: inserted there if the matrix was
 * stored with another hash table, and then kept with the round, so that
 * the later passes only read bht and several threads can make passes at
 * once, see core_f4_multi_read_only() */
static const hm_t *ml_columns(
        tc_t * const tc,
        ht_t *bht
        )
{
    const hm_t *hc = __atomic_load_n(&tc->hc, __ATOMIC_ACQUIRE);
    if (hc != NULL) {
        return hc;
    }
    hm_t *h = (hm_t *)malloc((unsigned long)(tc->ncr + 1) * sizeof(hm_t));
    for (len_t j = 0; j < tc->ncr; ++j) {
        if (bht->eld == bht->esz-1) {
            enlarge_hash_table(bht);
        }
        h[j] = insert_in_hash_table(tc->ev + (unsigned long)j * bht->evl, bht);
    }
    if (!__sync_bool_compare_and_swap(&tc->hc, NULL, h)) {
        free(h);
    }
    return __atomic_load_n(&tc->hc, __ATOMIC_ACQUIRE);
}

/* In the final reduction, the number of the rows of tc reading the
 * coefficients of each element, UINT16_MAX for the elements of the
 * reducer rows: the rows to be reduced release theirs once read, see
 * ml_final_release(). */
static uint16_t *ml_final_readers(
        const ml_t * const ml,
        const tc_t * const tc,
        hm_t * const *rows
        )
{
    len_t i;

    uint16_t *n = (uint16_t *)calloc((unsigned long)ml->ncf + 1, sizeof(uint16_t));
    for (i = 0; i < tc->nru; ++i) {
        const hm_t e = tc->rcf != NULL ? tc->rcf[i] : rows[i][COEFFS];
        if (e < ml->ncf) {
            n[e] = UINT16_MAX;
        }
    }
    for (i = tc->nru; i < tc->nru + tc->nrl; ++i) {
        const hm_t e = rows[i][COEFFS];
        if (e < ml->ncf && n[e] < UINT16_MAX - 1) {
            n[e]++;
        }
    }
    return n;
}

/* the row to be reduced of the element e in the final reduction is read:
 * its coefficients are freed if no other row reads them, the final
 * reduction being their last use, so that the reduced elements do not
 * add to all of them */
static void ml_final_release(
        ml_t *ml,
        uint16_t *n,
        const hm_t e
        )
{
    if (n != NULL && e < ml->ncf && n[e] < UINT16_MAX - 1 && --n[e] == 0) {
        free(ml->cf[e]);
        ml->cf[e] = NULL;
    }
}

/* applies the matrix of round rd stored in the trace, the new elements get
 * the lead terms nlms[0], ..., nlms[nn-1] and are appended to the basis;
 * for the final reduction (nlms == NULL) the reduced basis elements are
 * written to fin by decreasing lead columns, as in reduce_final_basis(). Returns the number of
 * new elements, -1 if the round does not apply. */
static int64_t ml_round(
        ml_t *ml,
        tc_t * const tc,
        const hm_t * const nlms,
        const len_t nn,
        const trace_t * const tr,
        ht_t *bht,
        hm_t ***finp,
        uint32_t ***fcfp
        )
{
    len_t i, j, k, l;

    const len_t nru = tc->nru;
    const len_t nrl = tc->nrl;
    const len_t ncl = tc->ncl;
    const len_t nc  = tc->ncl + tc->ncr;
    const hm_t * const hc = ml_columns(tc, bht);
    hm_t *buf   = NULL;
    hm_t **rows = ml_rows(tc, &buf);

    hm_t **piv      = (hm_t **)calloc((unsigned long)nc + 1, sizeof(hm_t *));
    uint32_t **pcf  = (uint32_t **)calloc((unsigned long)nc + 1, sizeof(uint32_t *));
    for (i = 0; i < nru; ++i) {
        const hm_t e = tc->rcf != NULL ? tc->rcf[i] : rows[i][COEFFS];
        piv[rows[i][OFFSET]] = rows[i];
        pcf[rows[i][OFFSET]] = ml->cf[e];
    }
    uint64_t *dr = (uint64_t *)calloc((unsigned long)nc * ML, sizeof(uint64_t));
    hm_t *rc     = (hm_t *)malloc((unsigned long)(nc + 1) * sizeof(hm_t));
    uint32_t *rv = (uint32_t *)malloc((unsigned long)(nc + 1) * ML * sizeof(uint32_t));
    /* the new pivots */
    hm_t **np       = (hm_t **)malloc((unsigned long)(nrl + 1) * sizeof(hm_t *));
    uint32_t **npc  = (uint32_t **)malloc((unsigned long)(nrl + 1) * sizeof(uint32_t *));
    len_t nnp = 0;
    int ok = 1;
    /* the rows to be reduced: in the final reduction the ones which are
     * not reduced already, the others are new pivots as they are */
    len_t *ord = (len_t *)malloc((unsigned long)(nrl + 1) * sizeof(len_t));
    len_t nord = nrl;
    uint16_t *frd = NULL;
    if (nlms == NULL) {
        nord = ml_final_rows_to_reduce(ml, rows + nru, nrl, ncl, nc, ord);
        frd  = ml_final_readers(ml, tc, rows);
        for (i = 0, k = 0; i < nrl && ok; ++i) {
            if (k < nord && ord[k] == i) {
                ++k;
                continue;
            }
            const len_t nr = ml_reduced_row(ml, rows[nru+i], rc, rv);
            ok = ml_new_pivot(ml, rc, rv, nr, piv, pcf, np, npc, &nnp);
            ml_final_release(ml, frd, rows[nru+i][COEFFS]);
        }
    } else {
        for (i = 0; i < nrl; ++i) {
            ord[i] = i;
        }
    }
    /* in large matrices the rows are reduced in pairs, the pivot rows are
     * read once for both; the second row of a pair does not see the new
     * pivot of the first, so its remainder is reduced further if it meets
     * one. In small ones the second dense row only costs. */
    const int pairs = nru >= ML_PAIR_MIN_ROWS;
    uint64_t *dr2  = pairs ? (uint64_t *)calloc((unsigned long)nc * ML, sizeof(uint64_t)) : NULL;
    hm_t *rc2      = pairs ? (hm_t *)malloc((unsigned long)(nc + 1) * sizeof(hm_t)) : NULL;
    uint32_t *rv2  = pairs ? (uint32_t *)malloc((unsigned long)(nc + 1) * ML * sizeof(uint32_t)) : NULL;
    /* the rows by the dense elimination with the known pivots, else, or if
     * it does not apply, one after the other */
    const int dense = nlms != NULL && ml_dense_choice(ml, tc);
    const double rt = realtime();
    int dn = 0;
    int refused = 0;
    if (dense) {
        dn = ml_dense_round(ml, rows, nru, nrl, ncl, nc, hc, nlms, nn, piv,
                pcf, dr, dr2, rc, rv, rc2, rv2, np, npc, &nnp);
        refused = dn < 0;
        dn      = dn > 0;
    }
    for (i = 0; i < nord && ok && !dn; i += pairs ? 2 : 1) {
        const len_t np2 = pairs && i + 1 < nord ? 2 : 1;
        hm_t sc = nc;
        for (len_t q = 0; q < np2; ++q) {
            const hm_t * const r      = rows[nru+ord[i+q]];
            const uint32_t * const cf = ml->cf[r[COEFFS]];
            const len_t len           = r[LENGTH];
            uint64_t * const d        = q == 0 ? dr : dr2;
            for (j = 0; j < len; ++j) {
                const hm_t c = r[OFFSET+j];
                for (l = 0; l < ML; ++l) {
                    d[(unsigned long)c*ML + l] = cf[(unsigned long)j*ML + l];
                }
                if (c < sc) {
                    sc = c;
                }
            }
            ml_final_release(ml, frd, r[COEFFS]);
        }
        len_t nr[2] = {0, 0};
        if (np2 == 2) {
            ml_reduce_rows2(ml, dr, dr2, sc, nc, piv, pcf, rc, rv, nr,
                    rc2, rv2, nr + 1);
        } else {
            nr[0] = ml_reduce_row(ml, dr, sc, nc, piv, pcf, rc, rv);
        }
        for (len_t q = 0; q < np2 && ok; ++q) {
            hm_t *rcq     = q == 0 ? rc : rc2;
            uint32_t *rvq = q == 0 ? rv : rv2;
            if (q == 1) {
                /* a column of the remainder which is a pivot now */
                len_t t;
                for (t = 0; t < nr[1]; ++t) {
                    if (piv[rcq[t]] != NULL) {
                        break;
                    }
                }
                if (t < nr[1]) {
                    const hm_t first = rcq[0];
                    for (t = 0; t < nr[1]; ++t) {
                        for (l = 0; l < ML; ++l) {
                            dr[(unsigned long)rcq[t]*ML + l] = rvq[(unsigned long)t*ML + l];
                        }
                    }
                    nr[1] = ml_reduce_row(ml, dr, first, nc, piv, pcf, rc, rv);
                    rcq = rc;
                    rvq = rv;
                }
            }
            ok = ml_new_pivot(ml, rcq, rvq, nr[q], piv, pcf, np, npc, &nnp);
        }
    }
    free(ord);
    free(frd);
    free(dr2);
    free(rc2);
    free(rv2);
    /* interreduce the new pivots, the ones leading farthest right first */
    for (k = nc; ok && k > ncl; --k) {
        const len_t c = k - 1;
        if (piv[c] == NULL || c < ncl) {
            continue;
        }
        hm_t *row = piv[c];
        uint32_t *pc = pcf[c];
        const len_t len = row[LENGTH];
        int red = 0;
        for (j = 1; j < len; ++j) {
            if (piv[row[OFFSET+j]] != NULL) {
                red = 1;
                break;
            }
        }
        if (!red) {
            continue;
        }
        for (j = 1; j < len; ++j) {
            for (l = 0; l < ML; ++l) {
                dr[(unsigned long)row[OFFSET+j]*ML + l] = pc[(unsigned long)j*ML + l];
            }
        }
        /* keep the lead term, reduce the rest */
        const len_t nr = ml_reduce_row(ml, dr, c + 1, nc, piv, pcf, rc + 1, rv + ML);
        rc[0] = c;
        for (l = 0; l < ML; ++l) {
            rv[l] = pc[l];
        }
        hm_t *nrow = (hm_t *)malloc((unsigned long)(nr + 1 + OFFSET) * sizeof(hm_t));
        nrow[LENGTH]  = nr + 1;
        nrow[PRELOOP] = (nr + 1) % UNROLL;
        memcpy(nrow + OFFSET, rc, (unsigned long)(nr + 1) * sizeof(hm_t));
        uint32_t *npcf = (uint32_t *)malloc((unsigned long)(nr + 1) * ML * sizeof(uint32_t));
        memcpy(npcf, rv, (unsigned long)(nr + 1) * ML * sizeof(uint32_t));
        for (i = 0; i < nnp; ++i) {
            if (np[i] == row) {
                np[i]  = nrow;
                npc[i] = npcf;
            }
        }
        free(row);
        free(pc);
        piv[c] = nrow;
        pcf[c] = npcf;
    }
    if (ok && nlms != NULL && dn == dense) {
        ml_dense_record(tc, dn, realtime() - rt);
    }
    if (ok && nlms != NULL && refused) {
        /* the time of this application, the failed dense one included,
         * for the trial passes of lifting-gb.c, see
         * core_f4_multi_round_times(); the later ones are row by row */
        ml_dense_record(tc, 1, realtime() - rt);
        __atomic_store_n(&tc->mlno, 1, __ATOMIC_RELAXED);
    }

    int64_t ret = -1;
    if (ok && nlms != NULL) {
        /* the new elements in the order of the trace */
        if (nnp == nn) {
            ret = nn;
            for (k = 0; k < nn && ret >= 0; ++k) {
                for (i = 0; i < nnp; ++i) {
                    if (np[i] != NULL && np[i][OFFSET] >= ncl
                            && hc[np[i][OFFSET] - ncl] == nlms[k]) {
                        break;
                    }
                }
                if (i == nnp) {
                    ret = -1;
                    break;
                }
                hm_t *row    = np[i];
                uint32_t *pc = npc[i];
                np[i] = NULL;
                const len_t bi = ml->ld;
                /* the support of the element: the one stored in the trace
                 * if there is one, lanes with terms outside of it are
                 * dropped, see above */
                const hm_t * const ref = bi < tr->bsz ? tr->bsp[bi] : NULL;
                hm_t *er;
                uint32_t *ec;
                if (ref != NULL) {
                    const len_t rl = ref[0];
                    er = (hm_t *)malloc((unsigned long)(rl + OFFSET) * sizeof(hm_t));
                    ec = (uint32_t *)calloc((unsigned long)rl * ML, sizeof(uint32_t));
                    er[LENGTH]  = rl;
                    er[PRELOOP] = rl % UNROLL;
                    memcpy(er + OFFSET, ref + 2, (unsigned long)rl * sizeof(hm_t));
                    len_t q = 0;
                    for (j = 0; j < row[LENGTH]; ++j) {
                        const hm_t h = hc[row[OFFSET+j] - ncl];
                        while (q < rl && ref[2+q] != h) {
                            ++q;
                        }
                        if (q == rl) {
                            /* a term outside of the stored support */
                            for (l = 0; l < ML; ++l) {
                                if ((ml->act >> l & 1)
                                        && pc[(unsigned long)j*ML + l] != 0) {
                                    ml->act &= ~((uint32_t)1 << l);
                                    ml->und |= (uint32_t)1 << l;
                                }
                            }
                            q = 0;
                            continue;
                        }
                        memcpy(ec + (unsigned long)q * ML, pc + (unsigned long)j * ML,
                                ML * sizeof(uint32_t));
                    }
                    free(row);
                    free(pc);
                } else {
                    er = row;
                    ec = pc;
                    for (j = 0; j < row[LENGTH]; ++j) {
                        er[OFFSET+j] = hc[row[OFFSET+j] - ncl];
                    }
                }
                er[COEFFS] = bi;
                er[DEG]    = bht->hd[er[OFFSET]].deg;
                if (ml->ld >= ml->sz) {
                    ml->sz *= 2;
                    ml->hm  = realloc(ml->hm, (unsigned long)ml->sz * sizeof(hm_t *));
                }
                if (bi >= ml->ncf) {
                    const len_t o = ml->ncf;
                    ml->ncf = 2 * (bi + 1);
                    ml->cf  = realloc(ml->cf, (unsigned long)ml->ncf * sizeof(uint32_t *));
                    memset(ml->cf + o, 0, (unsigned long)(ml->ncf - o) * sizeof(uint32_t *));
                }
                ml->hm[ml->ld++] = er;
                ml->cf[bi]       = ec;
            }
        }
    } else if (ok) {
        /* the final reduction: the reduced elements by their lead columns */
        hm_t **fin    = (hm_t **)malloc((unsigned long)(nnp + 1) * sizeof(hm_t *));
        uint32_t **fc = (uint32_t **)malloc((unsigned long)(nnp + 1) * sizeof(uint32_t *));
        len_t nf = 0;
        /* as sort_matrix_rows_increasing(): the largest column first. The
         * new pivots are the ones of the columns from ncl on, those of the
         * columns below are the known ones. */
        for (k = nc; k > ncl; --k) {
            hm_t *row = piv[k-1];
            if (row == NULL) {
                continue;
            }
            for (j = 0; j < row[LENGTH]; ++j) {
                row[OFFSET+j] = row[OFFSET+j] < ncl ? 0
                    : hc[row[OFFSET+j] - ncl];
            }
            fin[nf] = row;
            fc[nf]  = pcf[k-1];
            nf++;
        }
        for (i = 0; i < nnp; ++i) {
            np[i] = NULL;
        }
        *finp = fin;
        *fcfp = fc;
        ret   = nf;
    }
    /* the new pivots not taken over */
    for (i = 0; i < nnp; ++i) {
        if (np[i] != NULL) {
            free(np[i]);
            free(npc[i]);
        }
    }
    free(np);
    free(npc);
    free(piv);
    free(pcf);
    free(dr);
    free(rc);
    free(rv);
    free(rows);
    free(buf);
    return ret;
}

/* frees the elements of the basis held by ml, they are not needed once the
 * final reduction is done */
static void ml_free_elements(
        ml_t *ml
        )
{
    len_t i;

    for (i = 0; i < ml->ld; ++i) {
        free(ml->hm[i]);
    }
    for (i = 0; i < ml->ncf; ++i) {
        free(ml->cf[i]);
    }
    free(ml->hm);
    free(ml->cf);
    ml->hm  = NULL;
    ml->cf  = NULL;
    ml->ld  = ml->sz = ml->ncf = 0;
}

/* the reduced bases of the lanes l < n set in act, their elements without
 * the terms whose coefficients vanish at the prime of the lane (NULL for the
 * other lanes). The elements fin[i], fcf[i] are freed as soon as the row i
 * of each lane is built, so that the memory in use does not grow by the size
 * of all the lane bases at once. */
static void ml_lane_bases(
        const ml_t * const ml,
        hm_t * const *fin,
        uint32_t * const *fcf,
        const int64_t nfs,
        const len_t n,
        ht_t *bht,
        bs_t **out
        )
{
    len_t i, j;
    len_t l;

    const uint32_t act = ml->act;
    const len_t nf     = nfs > 0 ? (len_t)nfs : 0;
    const len_t sz     = nf > 0 ? nf : 1;
    for (l = 0; l < n; ++l) {
        out[l] = NULL;
        if (nfs < 0 || !(act >> l & 1)) {
            continue;
        }
        bs_t *bs    = (bs_t *)calloc(1, sizeof(bs_t));
        bs->ht      = bht;
        bs->ght     = 1;
        bs->ld      = bs->lml = nf;
        bs->sz      = sz;
        bs->hm      = (hm_t **)malloc((unsigned long)sz * sizeof(hm_t *));
        bs->cf_32   = (cf32_t **)malloc((unsigned long)sz * sizeof(cf32_t *));
        bs->lmps    = (bl_t *)malloc((unsigned long)sz * sizeof(bl_t));
        bs->lm      = (sdm_t *)malloc((unsigned long)sz * sizeof(sdm_t));
        bs->red     = (int8_t *)calloc((unsigned long)sz, sizeof(int8_t));
        out[l]      = bs;
    }
    for (i = 0; i < nf; ++i) {
        const hm_t * const r = fin[i];
        for (l = 0; l < n; ++l) {
            bs_t *bs = out[l];
            if (bs == NULL) {
                continue;
            }
            len_t m = 0;
            for (j = 0; j < r[LENGTH]; ++j) {
                m += fcf[i][(unsigned long)j*ML + l] != 0;
            }
            hm_t *row  = (hm_t *)malloc((unsigned long)(m + OFFSET) * sizeof(hm_t));
            cf32_t *cf = (cf32_t *)malloc((unsigned long)(m + 1) * sizeof(cf32_t));
            m = 0;
            for (j = 0; j < r[LENGTH]; ++j) {
                const uint32_t v = fcf[i][(unsigned long)j*ML + l];
                if (v != 0) {
                    row[OFFSET+m] = r[OFFSET+j];
                    cf[m++]       = v;
                }
            }
            row[LENGTH]  = m;
            row[PRELOOP] = m % UNROLL;
            row[COEFFS]  = i;
            row[MULT]    = 0;
            row[BINDEX]  = 0;
            row[DEG]     = bht->hd[row[OFFSET]].deg;
            if (row[DEG] == 0) {
                bs->constant = 1;
            }
            bs->hm[i]     = row;
            bs->cf_32[i]  = cf;
            bs->lmps[i]   = i;
            bs->lm[i]     = bht->hd[row[OFFSET]].sdm;
        }
        free(fin[i]);
        free(fcf[i]);
        ((hm_t **)fin)[i]      = NULL;
        ((uint32_t **)fcf)[i]  = NULL;
    }
}

/* the reduced input generators modulo p, as the applications of the trace
 * of a signature-based run start from them, see initialize_f4(); NULL if
 * p is bad */
static bs_t *ml_echelon_inputs(
        bs_t *gbs,
        const md_t * const gmd,
        const uint64_t p,
        len_t *ng
        )
{
    md_t *md  = copy_meta_data(gmd, p);
    md->hcm   = (hi_t *)malloc(sizeof(hi_t));
    bs_t *bs  = copy_basis_mod_p(gbs, md);
    normalize_initial_basis(bs, p);
    md->ht    = initialize_secondary_hash_table(bs->ht, md);
    mat_t *mat = (mat_t *)calloc(1, sizeof(mat_t));
    bs->ld    = 0;
    const int32_t bad = echelonize_input_generators(mat, bs, md);
    bs->ld    = md->ngens;
    *ng       = md->ngens;
    free(mat);
    free_meta_data(&md);
    if (bad) {
        free_basis_and_only_local_hash_table_data(&bs);
        return NULL;
    }
    return bs;
}

/* writes the coefficients of lane l of the polynomial (h, c) of length n
 * to cf at the positions of its terms in the support r, led by its length;
 * returns 0 if it has a nonzero term outside of r */
static int ml_place(
        uint32_t *cf,
        const hm_t * const r,
        const hm_t * const h,
        const uint32_t * const c,
        const len_t n,
        const len_t l
        )
{
    len_t j, q = 0;
    const len_t rl = r[0];
    for (j = 0; j < n; ++j) {
        if (c[j] == 0) {
            continue;
        }
        while (q < rl && r[1+q] != h[j]) {
            ++q;
        }
        if (q == rl) {
            return 0;
        }
        cf[(unsigned long)q*ML + l] = c[j];
    }
    return 1;
}

/* applies the trace of a signature-based run, see sig_f4_replay(), at the
 * primes of the lanes of ml, whose basis is empty; returns 0 if it does not
 * apply. The basis gets the elements of the run in the order of
 * sg_load_basis(). */
static int ml_sig_rounds(
        ml_t *ml,
        bs_t *gbs,
        const md_t * const gmd,
        const sg_rec_t * const rec
        )
{
    len_t i, j, k, l, r;

    /* the reduced input generators in each lane */
    bs_t *lb[ML];
    len_t ng = 0;
    for (l = 0; l < ML; ++l) {
        lb[l] = NULL;
        if (!(ml->act >> l & 1)) {
            continue;
        }
        len_t n = 0;
        lb[l] = ml_echelon_inputs(gbs, gmd, ml->p[l], &n);
        if (lb[l] == NULL || (ng > 0 && n != ng)) {
            ml->act &= ~((uint32_t)1 << l);
            continue;
        }
        ng = n;
    }
    int ok = ml->act != 0 && rec->gs != NULL && rec->ng == ng;
    len_t nel = ng;
    for (r = 0; ok && r < rec->nrd; ++r) {
        const sg_rrd_t * const rd = rec->rd + r;
        if (rd->n > 0 && (rd->rc == NULL || rd->ec == NULL || rd->eb == NULL)) {
            ok = 0;
        }
        nel += rd->nn;
    }
    len_t l0 = 0;
    while (l0 < ML && lb[l0] == NULL) {
        ++l0;
    }
    len_t *gi = ok ? sg_generator_order(lb[l0], ng) : NULL;
    if (ok) {
        ml->sz  = nel + 1;
        ml->hm  = (hm_t **)calloc((unsigned long)ml->sz, sizeof(hm_t *));
        ml->ncf = nel + 1;
        ml->cf  = (uint32_t **)calloc((unsigned long)ml->ncf, sizeof(uint32_t *));
        /* the generators in the order of their signatures, with the
         * supports of the run */
        for (i = 0; i < ng; ++i) {
            const hm_t * const gs = rec->gs[i];
            const len_t len = gs[0];
            hm_t *row = (hm_t *)malloc((unsigned long)(len + OFFSET) * sizeof(hm_t));
            memcpy(row + OFFSET, gs + 1, (unsigned long)len * sizeof(hm_t));
            row[LENGTH]  = len;
            row[PRELOOP] = len % UNROLL;
            row[COEFFS]  = i;
            row[MULT]    = 0;
            row[BINDEX]  = 0;
            row[DEG]     = gbs->ht->hd[row[OFFSET]].deg;
            uint32_t *cf = (uint32_t *)calloc((unsigned long)len * ML + 1, sizeof(uint32_t));
            for (l = 0; l < ML; ++l) {
                if (lb[l] == NULL || !(ml->act >> l & 1)) {
                    continue;
                }
                const hm_t * const g = lb[l]->hm[gi[i]];
                if (!ml_place(cf, gs, g + OFFSET, lb[l]->cf_32[g[COEFFS]],
                            g[LENGTH], l)) {
                    ml->act &= ~((uint32_t)1 << l);
                    ml->und |= (uint32_t)1 << l;
                }
                else if (cf[l] != 1) {
                    ml->act &= ~((uint32_t)1 << l);
                }
            }
            ml->hm[i] = row;
            ml->cf[i] = cf;
        }
        ml->ld = ng;
    }
    for (l = 0; l < ML; ++l) {
        if (lb[l] != NULL) {
            free_basis_and_only_local_hash_table_data(&lb[l]);
        }
    }
    free(gi);
    if (!ok || ml->act == 0) {
        return 0;
    }

    /* the rounds of the run */
    for (r = 0; r < rec->nrd && ml->act != 0; ++r) {
        const sg_rrd_t * const rd = rec->rd + r;
        const len_t nr = rd->n;
        if (nr == 0) {
            continue;
        }
        const len_t nc = rd->nc;
        hm_t **piv      = (hm_t **)calloc((unsigned long)nc + 1, sizeof(hm_t *));
        uint32_t **pcf  = (uint32_t **)calloc((unsigned long)nc + 1, sizeof(uint32_t *));
        hm_t **own      = (hm_t **)calloc((unsigned long)(nr + 1), sizeof(hm_t *));
        uint64_t *dr    = (uint64_t *)calloc((unsigned long)nc * ML, sizeof(uint64_t));
        hm_t *rc        = (hm_t *)malloc((unsigned long)(nc + 1) * sizeof(hm_t));
        uint32_t *rv    = (uint32_t *)malloc((unsigned long)(nc + 1) * ML * sizeof(uint32_t));
        len_t nn = 0;
        for (i = 0; i < nr && ok; ++i) {
            const len_t src = rd->src[i];
            const len_t e   = (src & SG_GEN) ? (src & ~SG_GEN) : src + ng;
            /* the recorded row is read in place */
            hm_t *row = rd->rc[i];
            const len_t len = row[LENGTH];
            const uint32_t * const cf = ml->cf[e];
            const hm_t lc = row[OFFSET];
            if (rd->kind[i] == 0) {
                if (piv[lc] != NULL) {
                    ok = 0;
                    break;
                }
                piv[lc] = row;
                pcf[lc] = (uint32_t *)cf;
                continue;
            }
            for (j = 0; j < len; ++j) {
                for (l = 0; l < ML; ++l) {
                    dr[(unsigned long)row[OFFSET+j]*ML + l] = cf[(unsigned long)j*ML + l];
                }
            }
            const len_t nrem = ml_reduce_row(ml, dr, lc, nc, piv, pcf, rc, rv);
            if (nn >= rd->nn || nrem == 0) {
                ok = 0;
                break;
            }
            /* the remainder in the columns of the run: lanes without its
             * lead term are bad, lanes with terms elsewhere are dropped,
             * see above */
            const hm_t * const ec = rd->ec[nn];
            const len_t el = ec[0];
            uint32_t *ncf = (uint32_t *)calloc((unsigned long)el * ML + 1, sizeof(uint32_t));
            for (l = 0; l < ML; ++l) {
                if (!(ml->act >> l & 1)) {
                    continue;
                }
                uint32_t c[nrem + 1];
                for (k = 0; k < nrem; ++k) {
                    c[k] = rv[(unsigned long)k*ML + l];
                }
                if (!ml_place(ncf, ec, rc, c, nrem, l)) {
                    ml->act &= ~((uint32_t)1 << l);
                    ml->und |= (uint32_t)1 << l;
                }
                else if (ncf[l] == 0) {
                    ml->act &= ~((uint32_t)1 << l);
                }
            }
            if (ml->act == 0) {
                free(ncf);
                ok = 0;
                break;
            }
            ml_normalize(ml, ncf, el);
            /* the new element: the pivot of its lead column in this round,
             * with the support of the run in the basis */
            hm_t *prow = (hm_t *)malloc((unsigned long)(el + OFFSET) * sizeof(hm_t));
            prow[LENGTH]  = el;
            prow[PRELOOP] = el % UNROLL;
            memcpy(prow + OFFSET, ec + 1, (unsigned long)el * sizeof(hm_t));
            piv[ec[1]] = prow;
            pcf[ec[1]] = ncf;
            own[i] = prow;
            const hm_t * const eb = rd->eb[nn];
            hm_t *er = (hm_t *)malloc((unsigned long)(el + OFFSET) * sizeof(hm_t));
            memcpy(er + OFFSET, eb + 1, (unsigned long)el * sizeof(hm_t));
            er[LENGTH]  = el;
            er[PRELOOP] = el % UNROLL;
            er[COEFFS]  = ml->ld;
            er[MULT]    = 0;
            er[BINDEX]  = 0;
            er[DEG]     = gbs->ht->hd[er[OFFSET]].deg;
            ml->hm[ml->ld] = er;
            ml->cf[ml->ld] = ncf;
            ml->ld++;
            nn++;
        }
        if (ok && nn != rd->nn) {
            ok = 0;
        }
        for (k = 0; k < nr; ++k) {
            free(own[k]);
        }
        free(own);
        free(piv);
        free(pcf);
        free(dr);
        free(rc);
        free(rv);
        if (!ok) {
            return 0;
        }
    }
    return ml->act != 0;
}

/* sets the primes p[0], ..., p[n-1] < 2^31 of the lanes of ml, n <= ML,
 * all lanes alive and no elements */
static void ml_init(
        ml_t *ml,
        const uint64_t * const p,
        const len_t n
        )
{
    len_t l;

    memset(ml, 0, sizeof(ml_t));
    ml->nl = n;
    for (l = 0; l < ML; ++l) {
        ml->p[l]   = l < n ? p[l] : p[0];
        ml->big[l] = ((uint64_t)1 << 63) / ml->p[l] * ml->p[l];
        ml->mu[l]  = (uint64_t)(((unsigned __int128)1 << 64) / ml->p[l]);
    }
    ml->act = ((uint32_t)1 << n) - 1;
    ml->dense = ml_dense_forced();
}

/* room in ml for the ng input generators of the trace tr of F4 and the
 * new elements of its rounds */
static void ml_alloc_elements(
        ml_t *ml,
        const trace_t * const tr,
        const len_t ng
        )
{
    len_t r;

    len_t ne = ng + 1;
    for (r = 0; r < tr->ltd; ++r) {
        ne += tr->td[r].nlm;
    }
    ml->ld  = 0;
    ml->sz  = ne;
    ml->hm  = (hm_t **)malloc((unsigned long)ml->sz * sizeof(hm_t *));
    ml->ncf = ne;
    ml->cf  = (uint32_t **)calloc((unsigned long)ml->ncf, sizeof(uint32_t *));
}


/* the input generators gbs->hm[0], ..., gbs->hm[ng-1] over the rationals,
 * monic in each lane */
static void ml_inputs_qq(
        ml_t *ml,
        const bs_t * const gbs,
        const len_t ng
        )
{
    len_t i, j, l;

    for (i = 0; i < ng; ++i) {
        const hm_t * const g = gbs->hm[i];
        const len_t len = g[LENGTH];
        const len_t idx = g[COEFFS];
        ml->hm[i] = (hm_t *)malloc((unsigned long)(len + OFFSET) * sizeof(hm_t));
        memcpy(ml->hm[i], g, (unsigned long)(len + OFFSET) * sizeof(hm_t));
        uint32_t *cf = (uint32_t *)malloc((unsigned long)(len + 1) * ML * sizeof(uint32_t));
        for (j = 0; j < len; ++j) {
            for (l = 0; l < ML; ++l) {
                cf[(unsigned long)j*ML + l] = (uint32_t)mpz_fdiv_ui(
                        gbs->cf_qq[idx][j], ml->p[l]);
            }
        }
        ml_normalize(ml, cf, len);
        ml->cf[idx] = cf;
    }
    ml->ld = ng;
}

/* the ng input generators of ml in the order of the trace tr */
static void ml_permute_inputs(
        ml_t *ml,
        const trace_t * const tr,
        const len_t ng
        )
{
    len_t i;

    if (tr->gperm != NULL) {
        hm_t **h = (hm_t **)malloc((unsigned long)ng * sizeof(hm_t *));
        for (i = 0; i < ng; ++i) {
            h[i] = ml->hm[tr->gperm[i]];
        }
        memcpy(ml->hm, h, (unsigned long)ng * sizeof(hm_t *));
        free(h);
    }
}

/* The basis elements of a pass whose coefficients no later round reads,
 * by round: the elements of round r < ltd are f[f[r]], ..., f[f[r+1]-1],
 * where f is the array returned, which is stored in tr->mlf for all the
 * passes. A round reads the coefficients of the elements of its rows, see
 * ml_round(); an element that no round reads is listed with the round
 * that makes it (the inputs with round 0). The elements read by the final
 * reduction (round ltd) are not listed, they are freed after it. A pass
 * thus holds the coefficients of the elements still to be read, ML per
 * term, instead of all of them. */
static const len_t *ml_last_uses(
        trace_t *tr,
        const len_t ng,
        const len_t ne
        )
{
    len_t i, r;

    const len_t *f = __atomic_load_n(&tr->mlf, __ATOMIC_ACQUIRE);
    if (f != NULL) {
        return f;
    }
    const len_t nr = tr->ltd;
    /* the last round reading each element, the round making it first */
    len_t *last = (len_t *)malloc((unsigned long)(ne + 1) * sizeof(len_t));
    len_t e = 0;
    for (i = 0; i < ng && e < ne; ++i) {
        last[e++] = 0;
    }
    for (r = 0; r < nr; ++r) {
        for (i = 0; i < tr->td[r].nlm && e < ne; ++i) {
            last[e++] = r;
        }
    }
    for (; e < ne; ++e) {
        last[e] = nr;
    }
    for (r = 0; r <= nr; ++r) {
        const tc_t * const tc = __atomic_load_n(tr->tc + r, __ATOMIC_ACQUIRE);
        hm_t *buf   = NULL;
        hm_t **rows = ml_rows(tc, &buf);
        for (i = 0; i < tc->nru + tc->nrl; ++i) {
            const hm_t c = i < tc->nru && tc->rcf != NULL ? tc->rcf[i]
                : rows[i][COEFFS];
            if (c < ne && last[c] < r) {
                last[c] = r;
            }
        }
        free(rows);
        free(buf);
    }
    /* the elements by round, as a counting sort */
    len_t *g = (len_t *)calloc((unsigned long)(nr + 2 + ne), sizeof(len_t));
    for (e = 0; e < ne; ++e) {
        if (last[e] < nr) {
            g[last[e] + 1]++;
        }
    }
    for (r = 0; r < nr; ++r) {
        g[r + 1] += g[r];
    }
    for (r = 0; r <= nr; ++r) {
        g[r] += nr + 1;
    }
    len_t *pos = (len_t *)malloc((unsigned long)(nr + 1) * sizeof(len_t));
    memcpy(pos, g, (unsigned long)(nr + 1) * sizeof(len_t));
    for (e = 0; e < ne; ++e) {
        if (last[e] < nr) {
            g[pos[last[e]]++] = e;
        }
    }
    free(pos);
    free(last);
    if (!__sync_bool_compare_and_swap(&tr->mlf, NULL, g)) {
        free(g);
    }
    return __atomic_load_n(&tr->mlf, __ATOMIC_ACQUIRE);
}

/* applies the rounds of the trace tr of F4 to the input generators of ml,
 * then its final reduction: returns the number of reduced elements, which
 * are written to *finp and *fcfp as by ml_round(), or -1 if the trace does
 * not apply. The coefficients of the elements are freed after the last
 * round reading them, see ml_last_uses(). */
static int64_t ml_f4_rounds(
        ml_t *ml,
        trace_t *tr,
        ht_t *bht,
        const len_t ng,
        hm_t ***finp,
        uint32_t ***fcfp
        )
{
    len_t i, r;

    *finp = NULL;
    *fcfp = NULL;
    const len_t * const f = ml_last_uses(tr, ng, ml->ncf);
    int ok = 1;
    for (r = 0; r < tr->ltd && ok && ml->act != 0; ++r) {
        const td_t * const td = tr->td + r;
        ok = ml_round(ml, tr->tc[r], td->nlms, td->nlm, tr, bht,
                NULL, NULL) == (int64_t)td->nlm;
        for (i = f[r]; i < f[r+1]; ++i) {
            free(ml->cf[f[i]]);
            ml->cf[f[i]] = NULL;
        }
    }
    if (ok && ml->act != 0) {
        return ml_round(ml, tr->tc[tr->ltd], NULL, 0, tr, bht, finp, fcfp);
    }
    return -1;
}

/* frees the nf reduced elements written by ml_f4_rounds() */
static void ml_free_final(
        hm_t **fin,
        uint32_t **fcf,
        const int64_t nf
        )
{
    int64_t i;

    for (i = 0; i < nf; ++i) {
        free(fin[i]);
        free(fcf[i]);
    }
    free(fin);
    free(fcf);
}

/* 1 if all matrices of the trace tr of F4 are stored, as needed by the
 * passes */
static int ml_trace_stored(
        const trace_t * const tr
        )
{
    len_t r;

    if (tr == NULL || tr->sgr != NULL || tr->ech || !tr->fin
            || tr->tc == NULL) {
        return 0;
    }
    for (r = 0; r <= tr->ltd; ++r) {
        const tc_t * const tc = __atomic_load_n(tr->tc + r, __ATOMIC_ACQUIRE);
        if (tc == NULL) {
            return 0;
        }
    }
    return 1;
}

/* 1 if the positions of the columns of all matrices of the trace tr in
 * the hash table they are applied on are stored, see
 * core_f4_multi_read_only() */
static int ml_trace_read_only(
        const trace_t * const tr
        )
{
    len_t r;

    if (tr == NULL || tr->tc == NULL) {
        return 0;
    }
    for (r = 0; r <= tr->ltd; ++r) {
        const tc_t * const tc = __atomic_load_n(tr->tc + r, __ATOMIC_ACQUIRE);
        if (tc == NULL || tc->hc == NULL) {
            return 0;
        }
    }
    return 1;
}

/* Over the rationals a Groebner basis w.r.t. an elimination order may be
 * computed via the DRL one, see core_f4_elim_via_drl(): a trace of F4
 * computes the DRL Groebner basis, whose elements w.r.t. the elimination
 * order are the input generators of a second trace. A pass applies both
 * at the primes of the lanes of ml: the reduced DRL basis of the first
 * trace is written w.r.t. the elimination order for all lanes at once,
 * then the second trace is applied to it. core_f4_elim_via_drl() rejects
 * a prime whose DRL basis has not the support of the one of the first
 * prime: a lane with a vanishing coefficient in the DRL basis is left to
 * an application of the traces at its prime alone, as all lanes are if
 * the support of the DRL basis differs. Returns the number of reduced
 * elements as ml_f4_rounds(). */
static int64_t ml_elim_via_drl(
        ml_t *ml,
        const bs_t * const gbs,
        const md_t * const gmd,
        hm_t ***finp,
        uint32_t ***fcfp
        )
{
    len_t i, j, l;

    *finp = NULL;
    *fcfp = NULL;

    const md_t * const dmd  = gmd->drl_md;
    const md_t * const emd  = gmd->elim_md;
    trace_t * const dtr = dmd->tr;
    trace_t * const etr = emd->tr;
    const bs_t * const dbs  = gmd->drl_bs;

    /* the DRL Groebner basis */
    const len_t dng = (len_t)dmd->ngens;
    hm_t **dfin    = NULL;
    uint32_t **dfc = NULL;
    ml_alloc_elements(ml, dtr, dng);
    ml_inputs_qq(ml, dbs, dng);
    ml_permute_inputs(ml, dtr, dng);
    const int64_t dnf = ml_f4_rounds(ml, dtr, dbs->ht, dng, &dfin, &dfc);
    ml_free_elements(ml);
    if (dnf < 0) {
        ml_free_final(dfin, dfc, dnf);
        return -1;
    }

    /* the lanes whose DRL basis has a vanishing coefficient */
    for (i = 0; i < (len_t)dnf; ++i) {
        const len_t len = dfin[i][LENGTH];
        for (j = 0; j < len; ++j) {
            for (l = 0; l < ML; ++l) {
                if ((ml->act >> l & 1)
                        && dfc[i][(unsigned long)j*ML + l] == 0) {
                    ml->act &= ~((uint32_t)1 << l);
                    ml->und |= (uint32_t)1 << l;
                }
            }
        }
    }

    /* the elements of the DRL basis w.r.t. the elimination order, as in
     * core_f4_elim_via_drl(): the terms are only looked up in the hash
     * table of gbs, the coefficients of the copy are the positions of
     * the terms in the elements of the DRL basis */
    bs_t src;
    memset(&src, 0, sizeof(bs_t));
    src.ht    = dbs->ht;
    src.hm    = dfin;
    src.ld    = (len_t)dnf;
    src.cf_32 = (cf32_t **)malloc((unsigned long)dnf * sizeof(cf32_t *));
    bl_t *idx = (bl_t *)malloc((unsigned long)dnf * sizeof(bl_t));
    for (i = 0; i < (len_t)dnf; ++i) {
        const len_t len = dfin[i][LENGTH];
        dfin[i][COEFFS] = i;
        src.cf_32[i] = (cf32_t *)malloc((unsigned long)(len + 1) * sizeof(cf32_t));
        for (j = 0; j < len; ++j) {
            src.cf_32[i][j] = j;
        }
        idx[i] = i;
    }
    md_t tmd    = *emd;
    tmd.ff_bits = 32;
    bs_t *ebs   = initialize_basis(&tmd, gbs->ht);
    int ok = ml->act != 0 && copy_basis_to_other_order(ebs, &src, idx,
            (len_t)dnf, gmd->nev, &tmd, 1);
    if (ok) {
        sort_r(ebs->hm, (unsigned long)ebs->ld, sizeof(hm_t *),
                initial_input_cmp, ebs->ht);
        ok = ebs->ld == (len_t)emd->ngens && same_supports(ebs, gmd->elim_bs);
    }

    int64_t nf = -1;
    if (!ok) {
        /* left to the applications at the primes alone, see above */
        ml->und |= ml->act;
        ml->act  = 0;
    } else {
        /* the input generators of the elimination step, monic in each
         * lane; as in core_f4_elim_via_drl() the coefficients of the
         * element hm[i] are those of the element hm[i][COEFFS] of the
         * DRL basis */
        const len_t eng = (len_t)emd->ngens;
        ml_alloc_elements(ml, etr, eng);
        for (i = 0; i < eng; ++i) {
            const hm_t * const h = ebs->hm[i];
            const len_t len = h[LENGTH];
            const len_t k   = h[COEFFS];
            const cf32_t * const pos = ebs->cf_32[k];
            ml->hm[i] = (hm_t *)malloc((unsigned long)(len + OFFSET) * sizeof(hm_t));
            memcpy(ml->hm[i], h, (unsigned long)(len + OFFSET) * sizeof(hm_t));
            uint32_t *cf = (uint32_t *)malloc((unsigned long)(len + 1) * ML * sizeof(uint32_t));
            for (j = 0; j < len; ++j) {
                memcpy(cf + (unsigned long)j * ML, dfc[k] + (unsigned long)pos[j] * ML,
                        ML * sizeof(uint32_t));
            }
            ml_normalize(ml, cf, len);
            ml->cf[k] = cf;
        }
        ml->ld = eng;
        ml_permute_inputs(ml, etr, eng);
        nf = ml_f4_rounds(ml, etr, gbs->ht, eng, finp, fcfp);
        ml_free_elements(ml);
    }

    free_basis_without_hash_table(&ebs);
    for (i = 0; i < (len_t)dnf; ++i) {
        free(src.cf_32[i]);
    }
    free(src.cf_32);
    free(idx);
    ml_free_final(dfin, dfc, dnf);
    return nf;
}

/* 1 if both traces of a computation via the DRL Groebner basis, see
 * ml_elim_via_drl(), can be applied by a pass */
static int ml_elim_via_drl_stored(
        const md_t * const gmd
        )
{
    return gmd->drl_md != NULL && gmd->elim_md != NULL
        && gmd->drl_bs != NULL && gmd->elim_bs != NULL
        && ml_trace_stored(gmd->drl_md->tr)
        && ml_trace_stored(gmd->elim_md->tr);
}

/* A trace of F4 is applied without new monomials in the hash table
 * once the positions of the columns of all its matrices in it are known,
 * as after an application or a pass on that hash table, see ml_round(). A
 * trace of a signature-based run reduces the input generators first,
 * which works on that hash table, too. Via the DRL Groebner basis, see
 * ml_elim_via_drl(), both traces are applied this way, the conversion
 * between the orders only looks the terms up. */
int core_f4_multi_read_only(
        const md_t * const gmd
        )
{
    if (use_drl_for_elimination(gmd)) {
        return gmd->drl_md != NULL && gmd->elim_md != NULL
            && ml_trace_read_only(gmd->drl_md->tr)
            && ml_trace_read_only(gmd->elim_md->tr);
    }
    const trace_t * const tr = gmd->tr;
    if (tr == NULL || tr->sgr != NULL) {
        return 0;
    }
    return ml_trace_read_only(tr);
}

/* stores the positions of the columns of the rounds of the trace tr in
 * the hash table bht, see ml_columns() */
static void ml_trace_columns(
        const trace_t * const tr,
        ht_t *bht
        )
{
    len_t r;

    for (r = 0; r <= tr->ltd; ++r) {
        tc_t * const tc = __atomic_load_n(tr->tc + r, __ATOMIC_ACQUIRE);
        ml_columns(tc, bht);
    }
}

/* Inserts the columns of all matrices of the traces of F4 learned for gmd
 * into the hash tables they are applied on, as a pass does, see
 * ml_columns(), so that the passes only read them: returns
 * core_f4_multi_read_only(), 0 if the traces cannot be applied by
 * core_f4_multi(), with all their matrices stored. */
int core_f4_multi_store_columns(
        bs_t *gbs,
        md_t *gmd
        )
{
    if (use_drl_for_elimination(gmd)) {
        if (!ml_elim_via_drl_stored(gmd)) {
            return 0;
        }
        ml_trace_columns(gmd->drl_md->tr, gmd->drl_bs->ht);
        ml_trace_columns(gmd->elim_md->tr, gbs->ht);
    } else {
        if (!ml_trace_stored(gmd->tr)) {
            return 0;
        }
        ml_trace_columns(gmd->tr, gbs->ht);
    }
    return core_f4_multi_read_only(gmd);
}

/* 1 if the traces learned for gmd are traces of F4, which the passes of
 * core_f4_multi() apply once all their matrices are stored, see
 * core_f4_multi() */
int core_f4_multi_learned(
        const md_t * const gmd
        )
{
    if (use_drl_for_elimination(gmd)) {
        return gmd->drl_md != NULL && gmd->elim_md != NULL
            && gmd->drl_md->tr != NULL && gmd->drl_md->tr->sgr == NULL
            && gmd->elim_md->tr != NULL && gmd->elim_md->tr->sgr == NULL;
    }
    return gmd->tr != NULL && gmd->tr->sgr == NULL;
}

/* adds the times of the rounds of the trace tr in the passes to t, see
 * core_f4_multi_round_times(), and returns the number of its rounds which
 * the next pass eliminates by ml_dense_round() for the first time */
static len_t ml_trace_round_times(
        const trace_t * const tr,
        double *t
        )
{
    len_t r, n = 0;

    if (tr == NULL || tr->tc == NULL) {
        return 0;
    }
    for (r = 0; r < tr->ltd; ++r) {
        const tc_t * const tc = __atomic_load_n(tr->tc + r, __ATOMIC_ACQUIRE);
        if (tc == NULL) {
            continue;
        }
        const uint32_t t0 = __atomic_load_n(tc->mlt, __ATOMIC_RELAXED);
        const uint32_t t1 = __atomic_load_n(tc->mlt + 1, __ATOMIC_RELAXED);
        if (t0 != 0 && t1 != 0) {
            /* see ml_dense_record() */
            t[0] += (t0 - 1) * 1e-7;
            t[1] += (t1 - 1) * 1e-7;
            t[2] += ((t0 < t1 || tc->mlno ? t0 : t1) - 1) * 1e-7;
        } else if (t0 != 0 && tr->td[r].nlm > 0 && tc->nrl == tr->td[r].nlm) {
            /* see ml_dense_round() */
            n++;
        }
    }
    return n;
}

/* The times of the rounds of the traces of gmd in the passes of
 * core_f4_multi() so far, see ml_dense_choice(): over the rounds timed
 * both ways, t[0] gets the sum of their least times with the rows reduced
 * one after the other, t[1] by the dense elimination with the known
 * pivots, and t[2] of the lesser of both, which the later passes take.
 * Returns the number of rounds which the next pass eliminates the dense
 * way for the first time, 0 if NEOGB_MULTI_DENSE forces one way. */
len_t core_f4_multi_round_times(
        const md_t * const gmd,
        double *t
        )
{
    len_t n = 0;

    t[0] = t[1] = t[2] = 0;
    if (use_drl_for_elimination(gmd)) {
        if (gmd->drl_md != NULL && gmd->elim_md != NULL) {
            n = ml_trace_round_times(gmd->drl_md->tr, t)
                + ml_trace_round_times(gmd->elim_md->tr, t);
        }
    } else {
        n = ml_trace_round_times(gmd->tr, t);
    }
    return ml_dense_forced() < 0 ? n : 0;
}

/* Applies the trace gmd->tr at the primes p[0], ..., p[n-1] < 2^31,
 * n <= ML, in one pass, see above, or both traces of a computation via
 * the DRL Groebner basis for an elimination order, see ml_elim_via_drl().
 * All matrices of the traces must be stored, as after their first
 * application. out[l] gets the reduced basis modulo p[l], or NULL if p[l]
 * is a bad prime or if the pass could not tell: then bit l of *und is
 * set, and the trace is to be applied at p[l] alone. Returns 0 if the
 * trace cannot be applied this way, then out is not set and *und is 0. */
int core_f4_multi(
        bs_t *gbs,
        md_t *gmd,
        const uint64_t * const p,
        const len_t n,
        bs_t **out,
        uint32_t *und
        )
{
    len_t l, r;

    *und = 0;

    if (use_drl_for_elimination(gmd)) {
        if (n == 0 || n > ML || gbs->ht->boolean
                || !ml_elim_via_drl_stored(gmd)) {
            return 0;
        }
        for (l = 0; l < n; ++l) {
            if (p[l] >= ((uint64_t)1 << 31)) {
                return 0;
            }
        }
        ml_t ml;
        ml_init(&ml, p, n);
        hm_t **fin    = NULL;
        uint32_t **fc = NULL;
        const int64_t nf = ml_elim_via_drl(&ml, gbs, gmd, &fin, &fc);
        ml_lane_bases(&ml, fin, fc, nf, n, gbs->ht, out);
        ml_free_final(fin, fc, nf);
        *und = ml.und & (((uint32_t)1 << n) - 1);
        return 1;
    }

    trace_t *tr = gmd->tr;
    if (tr == NULL || (tr->sgr == NULL && tr->ech) || !tr->fin
            || tr->tc == NULL || n == 0 || n > ML || gbs->ht->boolean) {
        return 0;
    }
    for (r = 0; r <= tr->ltd; ++r) {
        const tc_t * const tc = __atomic_load_n(tr->tc + r, __ATOMIC_ACQUIRE);
        if (tc == NULL) {
            return 0;
        }
    }
    for (l = 0; l < n; ++l) {
        if (p[l] >= ((uint64_t)1 << 31)) {
            return 0;
        }
    }
    ht_t *bht = gbs->ht;
    ml_t ml;
    ml_init(&ml, p, n);

    if (tr->sgr != NULL) {
        /* the rounds of the signature-based run, then its final reduction */
        int ok = ml_sig_rounds(&ml, gbs, gmd, (const sg_rec_t *)tr->sgr);
        hm_t **fin    = NULL;
        uint32_t **fc = NULL;
        int64_t nf    = -1;
        if (ok && ml.act != 0) {
            nf = ml_round(&ml, tr->tc[tr->ltd], NULL, 0, tr, bht, &fin, &fc);
        }
        /* the elements are no longer needed, see below */
        ml_free_elements(&ml);
        ml_lane_bases(&ml, fin, fc, nf, n, bht, out);
        ml_free_final(fin, fc, nf);
        *und = ml.und & (((uint32_t)1 << n) - 1);
        /* the trace applies, bad lanes or not */
        return 1;
    }

    /* the input generators, monic in each lane, in the order of the
     * trace; with an elimination order computed without the DRL Groebner
     * basis the trace is applied as for DRL */
    const len_t ng = (len_t)gmd->ngens;
    ml_alloc_elements(&ml, tr, ng);
    ml_inputs_qq(&ml, gbs, ng);
    ml_permute_inputs(&ml, tr, ng);

    hm_t **fin    = NULL;
    uint32_t **fc = NULL;
    const int64_t nf = ml_f4_rounds(&ml, tr, bht, ng, &fin, &fc);
    /* the elements are no longer needed: freed before the bases of the
     * lanes are built, which take about twice the memory of fin and fc */
    ml_free_elements(&ml);
    ml_lane_bases(&ml, fin, fc, nf, n, bht, out);
    ml_free_final(fin, fc, nf);
    *und = ml.und & (((uint32_t)1 << n) - 1);
    return 1;
}
