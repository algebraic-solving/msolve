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

/* Dense elimination with the pivots known from the trace, for the passes
 * of multi.c (included there, it uses ML and ml_mod()), see
 * ml_dense_round().
 *
 * In a round of a pass the rows to be reduced, once reduced by the known
 * pivots, have dense remainders in the right columns, and the trace tells
 * the columns of the pivots of their reduced row echelon form: those of
 * the lead terms of the new elements. Instead of reducing the remainders
 * one after the other and interreducing the new pivots, see ml_round(),
 * they are put in reduced row echelon form with these pivots, at the ML
 * primes at once, by a Gauss-Jordan elimination by panels of MLD_PANEL
 * pivots:
 *   - the columns of the pivots of the panel are eliminated in all rows by
 *     an in-place Gauss-Jordan elimination of these columns only: it gives
 *     Q (nb x MLD_PANEL) such that the rows become
 *       row_i = (i a pivot row of the panel ? 0 : row_i) + Q_i T,
 *     T the pivot rows of the panel before the elimination;
 *   - the rows are updated so from the column of the first pivot of the
 *     panel on, by products accumulated in registers; the rows with
 *     Q_i = 0 and the groups of MLD_NB columns where T vanishes are
 *     skipped.
 * The columns left of the first pivot of a panel are not updated. This is
 * exact as long as the pivot rows vanish there, that is iff the rows of
 * the result vanish left of their pivots, which is checked in the end: if
 * this fails in an active lane, or if a pivot vanishes in one, the pivots
 * of the trace are not the ones of that prime and mld_rref() fails, the
 * round is then left to the elimination of the passes.
 *
 * The rows are kept sparse once reduced by the known pivots. They may
 * split into parts sharing no column, as in the rounds of some systems,
 * see mld_split(): the parts are eliminated one after the other, each as
 * the dense matrix of its rows and of the columns where they have nonzero
 * entries, see mld_fill(), so that neither the products nor the room of
 * the rows run over the columns of the other parts, and only one part is
 * dense at a time.
 *
 * The SIMD lanes are the primes: an entry of a row holds ML residues in
 * symmetric representation as int32_t, the primes are odd and below 2^31.
 * Products of two residues are below 2^60 in absolute value, they are
 * accumulated in int64_t and folded, x = h 2^32 + l becomes h r + l with
 * r = 2^32 mod p in symmetric representation, every MLD_FOLD products: a
 * folded value lies in (-2^30 p, 2^30 p + 2^32), so that MLD_FOLD = 5
 * products more stay below 2^63. A folded x is reduced as x + bias, a
 * multiple bias of p keeping it in [0, 2^31 p + 2^33 + p).
 *
 * With AVX2 the reductions are Montgomery reductions of 4 lanes at once:
 * the rows are scaled by 2^-32 when they are read (their reduced row
 * echelon form does not change) and the multipliers of the products are
 * kept in Montgomery form. Without AVX2 the same steps are made lane by
 * lane with exact reductions. */

#ifdef _WIN32
#include <malloc.h> /* _aligned_malloc(), _aligned_free() */
#endif

/* pivots per panel */
#define MLD_PANEL 32
/* columns per group of the products */
#define MLD_NB 16
/* products between two folds */
#define MLD_FOLD 5

typedef struct mld_t mld_t;
struct mld_t
{
    len_t nb;           /* rows, as many as pivots */
    len_t w;            /* columns */
    len_t *pp;          /* the columns of the pivots, increasing */
    uint8_t *ip;        /* ip[j] is 1 iff j is the column of a pivot */
    int32_t **row;      /* the rows of a part, ML entries per column */
    len_t *rho;         /* rho[k]: the row of the pivot of column pp[k] */
    uint32_t act;       /* the active lanes */
    len_t ref;          /* the lane in which the pivot rows are chosen */
    uint64_t p[ML];
    uint64_t mu[ML];    /* floor(2^64 / p), see ml_mod() */
    int64_t rs[ML];     /* 2^32 mod p, symmetric */
    uint64_t r[ML];     /* 2^32 mod p */
    uint64_t pinv[ML];  /* -p^-1 mod 2^32 */
    uint64_t bias[ML];  /* (2^30 + ceil(2^32 / p)) p */
    uint64_t r3[ML];    /* 2^96 mod p */
    uint64_t rinv[ML];  /* 2^-32 mod p */
    len_t *cm;          /* for a part, see mld_split(): the columns of the
                           whole matrix of its columns, */
    len_t *ri;          /* and the rows of the whole matrix of its rows */
    len_t ns;           /* the number of parts, 0 before mld_split() */
    mld_t *sub;         /* the parts */
    len_t *pos;         /* the position of each column in its part */
    len_t *sn;          /* the rows of the whole matrix until mld_split():
                           sn[i] nonzero entries of row i, */
    len_t **sc;         /* in the columns sc[i][0], ..., */
    int32_t **sv;       /* ML entries per column in sv[i] */
    int32_t *tv;        /* room for a row being read, see mld_set_row() */
    len_t *tc;
};

static void *mld_alloc(
        const size_t sz
        )
{
    void *x = NULL;
#ifdef _WIN32
    x = _aligned_malloc(sz > 0 ? sz : 32, 32);
#else
    if (posix_memalign(&x, 32, sz > 0 ? sz : 32) != 0) {
        x = NULL;
    }
#endif
    if (x == NULL) {
        fprintf(stderr, "Could not allocate %lu bytes for the dense "
                "elimination of a pass.\n", (unsigned long)sz);
        exit(1);
    }
    return x;
}

/* frees what mld_alloc() returned: on Windows it must be freed by
 * _aligned_free() */
static void mld_dealloc(
        void *x
        )
{
#ifdef _WIN32
    _aligned_free(x);
#else
    free(x);
#endif
}

static inline int64_t mld_sym(
        const uint64_t v,
        const uint64_t p
        )
{
    return v > p / 2 ? (int64_t)v - (int64_t)p : (int64_t)v;
}

static inline int64_t mld_fold1(
        const int64_t x,
        const int64_t rs
        )
{
    return (x >> 32) * rs + (int64_t)(x & 0xffffffff);
}

/* the folded value x of lane l in [0, p) */
static inline uint64_t mld_mod1(
        const mld_t * const d,
        const int64_t x,
        const len_t l
        )
{
    return ml_mod((uint64_t)(x + (int64_t)d->bias[l]), d->p[l], d->mu[l]);
}

#ifdef HAVE_AVX2
static inline __m256i mld_fold4(
        const __m256i x,
        const __m256i rs,
        const __m256i lo
        )
{
    return _mm256_add_epi64(_mm256_mul_epi32(_mm256_srli_epi64(x, 32), rs),
            _mm256_and_si256(x, lo));
}

/* x 2^-32 mod p in [0, p) for x + bias in [0, p 2^32) */
static inline __m256i mld_redc4(
        __m256i x,
        const __m256i bias,
        const __m256i pinv,
        const __m256i p
        )
{
    x = _mm256_add_epi64(x, bias);
    const __m256i q = _mm256_mul_epu32(x, pinv);
    const __m256i t = _mm256_srli_epi64(_mm256_add_epi64(x, _mm256_mul_epu32(q, p)), 32);
    return _mm256_sub_epi64(t, _mm256_andnot_si256(_mm256_cmpgt_epi64(p, t), p));
}

static inline __m256i mld_sym4(
        const __m256i v,
        const __m256i p,
        const __m256i ph
        )
{
    return _mm256_sub_epi64(v, _mm256_and_si256(_mm256_cmpgt_epi64(v, ph), p));
}
#endif

/* the elimination of the nb rows of w columns at the primes p[] (all odd
 * and below 2^31) of the active lanes act, with the pivots of the columns
 * pp[0] < ... < pp[nb-1]; the rows are set by mld_set_row() */
static void mld_init(
        mld_t *d,
        const uint64_t * const p,
        const uint64_t * const mu,
        const uint32_t act,
        const len_t nb,
        const len_t w,
        const len_t * const pp
        )
{
    len_t k, l;

    d->nb  = nb;
    d->w   = w;
    d->act = act;
    d->ref = (len_t)__builtin_ctz(act);
    d->pp  = (len_t *)malloc((unsigned long)(nb + 1) * sizeof(len_t));
    memcpy(d->pp, pp, (unsigned long)nb * sizeof(len_t));
    d->ip  = (uint8_t *)calloc((unsigned long)w + 1, sizeof(uint8_t));
    for (k = 0; k < nb; ++k) {
        d->ip[pp[k]] = 1;
    }
    d->row = NULL;
    d->rho = NULL;
    d->cm  = NULL;
    d->ri  = NULL;
    d->ns  = 0;
    d->sub = NULL;
    d->pos = NULL;
    d->sn  = (len_t *)calloc((unsigned long)nb + 1, sizeof(len_t));
    d->sc  = (len_t **)calloc((unsigned long)nb + 1, sizeof(len_t *));
    d->sv  = (int32_t **)calloc((unsigned long)nb + 1, sizeof(int32_t *));
    d->tv  = (int32_t *)mld_alloc((size_t)w * ML * sizeof(int32_t));
    d->tc  = (len_t *)malloc((unsigned long)(w + 1) * sizeof(len_t));
    for (l = 0; l < ML; ++l) {
        const uint64_t q = p[l];
        const uint64_t r = ((uint64_t)1 << 32) % q;
        d->p[l]  = q;
        d->mu[l] = mu[l];
        d->r[l]  = r;
        d->rs[l] = mld_sym(r, q);
        /* p^-1 mod 2^32 by Newton's iteration */
        uint32_t x = (uint32_t)q;
        for (int i = 0; i < 5; ++i) {
            x *= 2 - (uint32_t)q * x;
        }
        d->pinv[l] = (uint32_t)(0u - x);
        d->bias[l] = (((uint64_t)1 << 30) + (((uint64_t)1 << 32) + q - 1) / q) * q;
        d->r3[l]   = (uint64_t)((unsigned __int128)r * r % q * r % q);
        d->rinv[l] = mod_p_inverse_32((int64_t)r, (int64_t)q);
    }
}

static void mld_free(
        mld_t *d
        )
{
    len_t i;
    for (i = 0; i < d->ns; ++i) {
        mld_free(d->sub + i);
    }
    free(d->sub);
    free(d->pos);
    for (i = 0; i < d->nb && d->row != NULL; ++i) {
        mld_dealloc(d->row[i]);
    }
    for (i = 0; i < d->nb && d->sn != NULL; ++i) {
        free(d->sc[i]);
        mld_dealloc(d->sv[i]);
    }
    free(d->row);
    free(d->rho);
    free(d->pp);
    free(d->ip);
    free(d->cm);
    free(d->ri);
    free(d->sn);
    free(d->sc);
    free(d->sv);
    mld_dealloc(d->tv);
    free(d->tc);
}

/* row i, kept sparse, from the dense row x of w columns, ML entries below
 * 2^63 per column, which is zero afterwards */
static void mld_set_row(
        mld_t *d,
        const len_t i,
        uint64_t *x
        )
{
    len_t j, l, n = 0;

    const len_t w = d->w;
    int32_t * const y = d->tv;
#ifdef HAVE_AVX2
    /* x 2^-32 mod p: twice x = h 2^32 + l -> h r + l, then x 2^-32 by
     * Montgomery's reduction, x being below (p/2 + 1) p + 2^32 */
    const __m256i lo  = _mm256_set1_epi64x(0xffffffffLL);
    const __m256i z   = _mm256_setzero_si256();
    const __m256i idx = _mm256_setr_epi32(0, 2, 4, 6, 1, 3, 5, 7);
    __m256i r[2], pi[2], p[2], ph[2], mk[2];
    for (int h = 0; h < 2; ++h) {
        r[h]  = _mm256_loadu_si256((const __m256i *)(d->r + 4 * h));
        pi[h] = _mm256_loadu_si256((const __m256i *)(d->pinv + 4 * h));
        p[h]  = _mm256_loadu_si256((const __m256i *)(d->p + 4 * h));
        ph[h] = _mm256_srli_epi64(p[h], 1);
        mk[h] = _mm256_setr_epi64x(
                (d->act >> (4 * h) & 1) ? -1 : 0, (d->act >> (4 * h + 1) & 1) ? -1 : 0,
                (d->act >> (4 * h + 2) & 1) ? -1 : 0, (d->act >> (4 * h + 3) & 1) ? -1 : 0);
    }
    for (j = 0; j < w; ++j) {
        __m256i *s = (__m256i *)(x + (unsigned long)j * ML);
        __m256i v[2];
        v[0] = _mm256_loadu_si256(s);
        v[1] = _mm256_loadu_si256(s + 1);
        const __m256i o = _mm256_or_si256(v[0], v[1]);
        if (_mm256_testz_si256(o, o)) {
            continue;
        }
        for (int h = 0; h < 2; ++h) {
            __m256i t = _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(v[h], 32), r[h]),
                    _mm256_and_si256(v[h], lo));
            t = _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(t, 32), r[h]),
                    _mm256_and_si256(t, lo));
            t = mld_redc4(t, z, pi[h], p[h]);
            v[h] = _mm256_permutevar8x32_epi32(_mm256_and_si256(mld_sym4(t, p[h], ph[h]), mk[h]), idx);
        }
        _mm256_storeu_si256(s, z);
        _mm256_storeu_si256(s + 1, z);
        const __m256i e = _mm256_permute2x128_si256(v[0], v[1], 0x20);
        if (_mm256_testz_si256(e, e)) {
            continue;
        }
        _mm256_store_si256((__m256i *)(y + (unsigned long)n * ML), e);
        d->tc[n++] = j;
    }
    (void)l;
#else
    for (j = 0; j < w; ++j) {
        uint64_t *s = x + (unsigned long)j * ML;
        int32_t *e  = y + (unsigned long)n * ML;
        uint32_t any = 0;
        for (l = 0; l < ML; ++l) {
            e[l] = (d->act >> l & 1)
                ? (int32_t)mld_sym(ml_mod(s[l], d->p[l], d->mu[l]), d->p[l]) : 0;
            any |= (uint32_t)e[l];
            s[l] = 0;
        }
        if (any != 0) {
            d->tc[n++] = j;
        }
    }
#endif
    d->sn[i] = n;
    d->sc[i] = (len_t *)malloc((unsigned long)(n + 1) * sizeof(len_t));
    d->sv[i] = (int32_t *)mld_alloc((size_t)n * ML * sizeof(int32_t));
    memcpy(d->sc[i], d->tc, (unsigned long)n * sizeof(len_t));
    memcpy(d->sv[i], y, (unsigned long)n * ML * sizeof(int32_t));
}

/* the reduced row echelon form of the rows, see above; returns 0 if the
 * pivots are the ones of all active lanes, 1 otherwise */
static int mld_rref(
        mld_t *d
        )
{
    len_t i, j, k, l, t;

    const len_t nb = d->nb;
    const len_t w  = d->w;
    const len_t pb = MLD_PANEL;
    int bad = 0;
    uint8_t *pvd  = (uint8_t *)calloc((unsigned long)nb + 1, sizeof(uint8_t));
    uint8_t *pend = (uint8_t *)malloc((unsigned long)nb + 1);
    len_t *ink    = (len_t *)calloc((unsigned long)nb + 1, sizeof(len_t));
    len_t *act    = (len_t *)malloc((unsigned long)(nb + 1) * sizeof(len_t));
    len_t *kr     = (len_t *)malloc((unsigned long)(2 * nb + 2) * sizeof(len_t));
    int64_t *Q    = (int64_t *)mld_alloc((size_t)nb * pb * ML * sizeof(int64_t));
    int64_t *Y    = (int64_t *)mld_alloc((size_t)nb * ML * sizeof(int64_t));
    int64_t *Qh   = (int64_t *)mld_alloc((size_t)pb * ML * sizeof(int64_t));
    int64_t *A    = (int64_t *)mld_alloc((size_t)nb * pb * ML * sizeof(int64_t));
    int64_t *Bp   = (int64_t *)mld_alloc((size_t)pb * MLD_NB * ML * sizeof(int64_t));
#ifdef HAVE_AVX2
    const __m256i lo = _mm256_set1_epi64x(0xffffffffLL);
    const __m256i z  = _mm256_setzero_si256();
    /* the lanes 0-3 and 4-7 */
    __m256i nrs[2], np[2], nph[2], nbi[2], npi[2], nr3[2];
    for (int h = 0; h < 2; ++h) {
        nrs[h] = _mm256_loadu_si256((const __m256i *)(d->rs + 4 * h));
        np[h]  = _mm256_loadu_si256((const __m256i *)(d->p + 4 * h));
        nph[h] = _mm256_srli_epi64(np[h], 1);
        nbi[h] = _mm256_loadu_si256((const __m256i *)(d->bias + 4 * h));
        npi[h] = _mm256_loadu_si256((const __m256i *)(d->pinv + 4 * h));
        nr3[h] = _mm256_loadu_si256((const __m256i *)(d->r3 + 4 * h));
    }
    /* the even and the odd lanes */
#define MLD_EV(x) _mm256_setr_epi64x((long long)(x)[0], (long long)(x)[2], (long long)(x)[4], (long long)(x)[6])
#define MLD_OD(x) _mm256_setr_epi64x((long long)(x)[1], (long long)(x)[3], (long long)(x)[5], (long long)(x)[7])
    const __m256i re  = MLD_EV(d->rs), ro = MLD_OD(d->rs);
    const __m256i pe  = MLD_EV(d->p), po = MLD_OD(d->p);
    const __m256i phe = _mm256_srli_epi64(pe, 1), pho = _mm256_srli_epi64(po, 1);
    const __m256i be  = MLD_EV(d->bias), bo = MLD_OD(d->bias);
    const __m256i ie  = MLD_EV(d->pinv), io = MLD_OD(d->pinv);
#undef MLD_EV
#undef MLD_OD
#define MLD_LD(P) _mm256_load_si256((const __m256i *)(P))
#define MLD_ST(P, V) _mm256_store_si256((__m256i *)(P), (V))
#endif

    for (len_t kb = 0; kb < nb; kb += pb) {
        const len_t bw = kb + pb < nb ? pb : nb - kb;
#define MLD_Q(i, t) (Q + ((size_t)(i) * bw + (t)) * ML)
        /* the columns of the pivots of the panel, all rows */
        for (i = 0; i < nb; ++i) {
            const int32_t * const y = d->row[i];
            for (t = 0; t < bw; ++t) {
                const int32_t * const e = y + (unsigned long)d->pp[kb+t] * ML;
                int64_t * const q = MLD_Q(i, t);
                for (l = 0; l < ML; ++l) {
                    q[l] = e[l];
                }
            }
            pend[i] = 0;
        }
        for (len_t c = 0; c < bw; ++c) {
            /* the column c of each row, in [0, p), times 2^-32 with AVX2 */
            len_t r = nb;
            for (i = 0; i < nb; ++i) {
                int64_t * const y = Y + (unsigned long)i * ML;
#ifdef HAVE_AVX2
                MLD_ST(y, mld_redc4(mld_fold4(MLD_LD(MLD_Q(i, c)), nrs[0], lo),
                            nbi[0], npi[0], np[0]));
                MLD_ST(y + 4, mld_redc4(mld_fold4(MLD_LD(MLD_Q(i, c) + 4), nrs[1], lo),
                            nbi[1], npi[1], np[1]));
#else
                const int64_t * const q = MLD_Q(i, c);
                for (l = 0; l < ML; ++l) {
                    y[l] = (int64_t)mld_mod1(d, mld_fold1(q[l], d->rs[l]), l);
                }
#endif
                if (r == nb && !pvd[i] && y[d->ref] != 0) {
                    r = i;
                }
            }
            if (r == nb) {
                bad = 1;
                goto done;
            }
            pvd[r] = 1;
            ink[r] = kb + 1;
            d->rho[kb+c] = r;
            /* the inverses of the pivot, times 2^32 with AVX2 */
            uint64_t iv[ML];
            for (l = 0; l < ML; ++l) {
                const uint64_t y = (uint64_t)Y[(unsigned long)r * ML + l];
                iv[l] = 0;
                if (d->act >> l & 1) {
                    if (y == 0) {
                        bad = 1;
                        goto done;
                    }
                    iv[l] = mod_p_inverse_32((int64_t)y, (int64_t)d->p[l]);
                }
                MLD_Q(r, c)[l] = 1;
            }
            /* the pivot row made monic, in Q as it is, in Qh as the
             * multiplier of the products (in Montgomery form with AVX2) */
            len_t tlo = bw, thi = 0;
            for (t = 0; t < bw; ++t) {
                int64_t * const e = MLD_Q(r, t);
                uint64_t any = 0;
                for (l = 0; l < ML; ++l) {
                    const uint64_t p  = d->p[l];
                    const uint64_t v  = mld_mod1(d, mld_fold1(e[l], d->rs[l]), l);
                    const uint64_t qh = ml_mod(v * iv[l], p, d->mu[l]);
#ifdef HAVE_AVX2
                    e[l] = mld_sym(ml_mod(qh * d->rinv[l], p, d->mu[l]), p);
#else
                    e[l] = mld_sym(qh, p);
#endif
                    Qh[(unsigned long)t * ML + l] = mld_sym(qh, p);
                    any |= qh;
                }
                if (any != 0) {
                    if (t < tlo) {
                        tlo = t;
                    }
                    thi = t + 1;
                }
            }
            pend[r] = 0;
            /* the column c eliminated in the other rows */
            for (i = 0; i < nb; ++i) {
                if (i == r) {
                    continue;
                }
                const int64_t * const y = Y + (unsigned long)i * ML;
#ifdef HAVE_AVX2
                const __m256i y0 = MLD_LD(y), y1 = MLD_LD(y + 4);
                const __m256i o  = _mm256_or_si256(y0, y1);
                if (_mm256_testz_si256(o, o)) {
                    continue;
                }
                const __m256i m0 = _mm256_sub_epi64(z, mld_sym4(y0, np[0], nph[0]));
                const __m256i m1 = _mm256_sub_epi64(z, mld_sym4(y1, np[1], nph[1]));
                MLD_ST(MLD_Q(i, c), z);
                MLD_ST(MLD_Q(i, c) + 4, z);
                for (t = tlo; t < thi; ++t) {
                    int64_t * const e = MLD_Q(i, t);
                    MLD_ST(e, _mm256_add_epi64(MLD_LD(e),
                                _mm256_mul_epi32(m0, MLD_LD(Qh + (unsigned long)t * ML))));
                    MLD_ST(e + 4, _mm256_add_epi64(MLD_LD(e + 4),
                                _mm256_mul_epi32(m1, MLD_LD(Qh + (unsigned long)t * ML + 4))));
                }
                if (++pend[i] == MLD_FOLD) {
                    pend[i] = 0;
                    for (t = 0; t < bw; ++t) {
                        int64_t * const e = MLD_Q(i, t);
                        MLD_ST(e, mld_fold4(MLD_LD(e), nrs[0], lo));
                        MLD_ST(e + 4, mld_fold4(MLD_LD(e + 4), nrs[1], lo));
                    }
                }
#else
                int64_t m[ML];
                uint64_t any = 0;
                for (l = 0; l < ML; ++l) {
                    m[l] = -mld_sym((uint64_t)y[l], d->p[l]);
                    any |= (uint64_t)y[l];
                }
                if (any == 0) {
                    continue;
                }
                for (l = 0; l < ML; ++l) {
                    MLD_Q(i, c)[l] = 0;
                }
                for (t = tlo; t < thi; ++t) {
                    int64_t * const e = MLD_Q(i, t);
                    const int64_t * const h = Qh + (unsigned long)t * ML;
                    for (l = 0; l < ML; ++l) {
                        e[l] += m[l] * h[l];
                    }
                }
                if (++pend[i] == MLD_FOLD) {
                    pend[i] = 0;
                    for (t = 0; t < bw; ++t) {
                        int64_t * const e = MLD_Q(i, t);
                        for (l = 0; l < ML; ++l) {
                            e[l] = mld_fold1(e[l], d->rs[l]);
                        }
                    }
                }
#endif
            }
        }
        /* Q in [0, p) (in Montgomery form, by even and odd lanes, with
         * AVX2) for the rows to be updated: the nonzero ones and the
         * pivot rows of the panel; kr: the range of its nonzero columns */
        len_t na = 0;
        for (i = 0; i < nb; ++i) {
            len_t kmin = bw, kmax = 0;
            for (t = 0; t < bw; ++t) {
#ifdef HAVE_AVX2
                const __m256i y0 = mld_redc4(mld_fold4(MLD_LD(MLD_Q(i, t)), nrs[0], lo),
                        nbi[0], npi[0], np[0]);
                const __m256i y1 = mld_redc4(mld_fold4(MLD_LD(MLD_Q(i, t) + 4), nrs[1], lo),
                        nbi[1], npi[1], np[1]);
                const __m256i z0 = mld_sym4(mld_redc4(_mm256_mul_epu32(y0, nr3[0]),
                            nbi[0], npi[0], np[0]), np[0], nph[0]);
                const __m256i z1 = mld_sym4(mld_redc4(_mm256_mul_epu32(y1, nr3[1]),
                            nbi[1], npi[1], np[1]), np[1], nph[1]);
                int64_t * const a = A + ((size_t)na * bw + t) * 4;
                MLD_ST(a, _mm256_permute4x64_epi64(_mm256_unpacklo_epi64(z0, z1), 0xD8));
                MLD_ST(a + (size_t)nb * bw * 4,
                        _mm256_permute4x64_epi64(_mm256_unpackhi_epi64(z0, z1), 0xD8));
                const __m256i o = _mm256_or_si256(z0, z1);
                const int nz = !_mm256_testz_si256(o, o);
#else
                const int64_t * const q = MLD_Q(i, t);
                int64_t * const a = A + ((size_t)na * bw + t) * ML;
                uint64_t any = 0;
                for (l = 0; l < ML; ++l) {
                    a[l] = mld_sym(mld_mod1(d, mld_fold1(q[l], d->rs[l]), l), d->p[l]);
                    any |= (uint64_t)a[l];
                }
                const int nz = any != 0;
#endif
                if (nz) {
                    if (t < kmin) {
                        kmin = t;
                    }
                    kmax = t + 1;
                }
            }
            if (kmax > 0 || ink[i] == kb + 1) {
                act[na]        = i;
                kr[2*na]       = kmax > 0 ? kmin : 0;
                kr[2*na + 1]   = kmax;
                na++;
            }
        }
#undef MLD_Q
        /* the rows from the column of the first pivot of the panel on, by
         * groups of MLD_NB columns */
        for (len_t jb = d->pp[kb]; jb < w; jb += MLD_NB) {
            const len_t je = jb + MLD_NB < w ? jb + MLD_NB : w;
            /* the group of T (by even and odd lanes with AVX2), its rows
             * are set to zero */
            uint64_t any = 0;
            for (t = 0; t < bw; ++t) {
                int32_t * const y = d->row[d->rho[kb+t]];
                for (j = jb; j < je; ++j) {
                    int32_t * const e = y + (unsigned long)j * ML;
                    int64_t * const b = Bp + ((size_t)t * MLD_NB + (j - jb)) * ML;
#ifdef HAVE_AVX2
                    const __m256i v = MLD_LD(e);
                    const __m256i o = _mm256_or_si256(v, v);
                    any |= !_mm256_testz_si256(o, o);
                    MLD_ST(b, v);
                    MLD_ST(b + 4, _mm256_srli_epi64(v, 32));
                    MLD_ST(e, z);
#else
                    for (l = 0; l < ML; ++l) {
                        b[l] = e[l];
                        any |= (uint64_t)(uint32_t)e[l];
                        e[l] = 0;
                    }
#endif
                }
            }
            if (any == 0) {
                continue;
            }
#ifdef HAVE_AVX2
            /* tiles of 2 x 2 entries, the accumulators start at the entries
             * times 2^32 (folded) */
            const int64_t * const Ae = A;
            const int64_t * const Ao = A + (size_t)nb * bw * 4;
            for (len_t a = 0; a < na; a += 2) {
                const int two_i = a + 1 < na;
                const len_t a1  = two_i ? a + 1 : a;
                int32_t * const c0 = d->row[act[a]];
                int32_t * const c1 = d->row[act[a1]];
                const int64_t * const xe0 = Ae + (size_t)a * bw * 4;
                const int64_t * const xo0 = Ao + (size_t)a * bw * 4;
                const int64_t * const xe1 = Ae + (size_t)a1 * bw * 4;
                const int64_t * const xo1 = Ao + (size_t)a1 * bw * 4;
                const len_t ks   = kr[2*a] < kr[2*a1] ? kr[2*a] : kr[2*a1];
                const len_t kend = kr[2*a+1] > kr[2*a1+1] ? kr[2*a+1] : kr[2*a1+1];
                for (j = jb; j < je; j += 2) {
                    const int two_j = j + 1 < je;
                    const len_t j1  = two_j ? j + 1 : j;
                    const __m256i v00 = MLD_LD(c0 + (unsigned long)j * ML);
                    const __m256i v01 = MLD_LD(c0 + (unsigned long)j1 * ML);
                    const __m256i v10 = MLD_LD(c1 + (unsigned long)j * ML);
                    const __m256i v11 = MLD_LD(c1 + (unsigned long)j1 * ML);
                    __m256i a00e = _mm256_mul_epi32(v00, re);
                    __m256i a00o = _mm256_mul_epi32(_mm256_srli_epi64(v00, 32), ro);
                    __m256i a01e = _mm256_mul_epi32(v01, re);
                    __m256i a01o = _mm256_mul_epi32(_mm256_srli_epi64(v01, 32), ro);
                    __m256i a10e = _mm256_mul_epi32(v10, re);
                    __m256i a10o = _mm256_mul_epi32(_mm256_srli_epi64(v10, 32), ro);
                    __m256i a11e = _mm256_mul_epi32(v11, re);
                    __m256i a11o = _mm256_mul_epi32(_mm256_srli_epi64(v11, 32), ro);
                    const int64_t * const pbj = Bp + (size_t)(j - jb) * ML;
                    const len_t jo = two_j ? ML : 0;
                    t = ks;
                    while (t < kend) {
                        const len_t te = t + MLD_FOLD < kend ? t + MLD_FOLD : kend;
                        for (; t < te; ++t) {
                            const __m256i x0e = MLD_LD(xe0 + (size_t)t * 4);
                            const __m256i x0o = MLD_LD(xo0 + (size_t)t * 4);
                            const __m256i x1e = MLD_LD(xe1 + (size_t)t * 4);
                            const __m256i x1o = MLD_LD(xo1 + (size_t)t * 4);
                            const int64_t * const yy = pbj + (size_t)t * MLD_NB * ML;
                            __m256i ye = MLD_LD(yy), yo = MLD_LD(yy + 4);
                            a00e = _mm256_add_epi64(a00e, _mm256_mul_epi32(x0e, ye));
                            a00o = _mm256_add_epi64(a00o, _mm256_mul_epi32(x0o, yo));
                            a10e = _mm256_add_epi64(a10e, _mm256_mul_epi32(x1e, ye));
                            a10o = _mm256_add_epi64(a10o, _mm256_mul_epi32(x1o, yo));
                            ye = MLD_LD(yy + jo);
                            yo = MLD_LD(yy + jo + 4);
                            a01e = _mm256_add_epi64(a01e, _mm256_mul_epi32(x0e, ye));
                            a01o = _mm256_add_epi64(a01o, _mm256_mul_epi32(x0o, yo));
                            a11e = _mm256_add_epi64(a11e, _mm256_mul_epi32(x1e, ye));
                            a11o = _mm256_add_epi64(a11o, _mm256_mul_epi32(x1o, yo));
                        }
                        a00e = mld_fold4(a00e, re, lo);
                        a00o = mld_fold4(a00o, ro, lo);
                        a01e = mld_fold4(a01e, re, lo);
                        a01o = mld_fold4(a01o, ro, lo);
                        a10e = mld_fold4(a10e, re, lo);
                        a10o = mld_fold4(a10o, ro, lo);
                        a11e = mld_fold4(a11e, re, lo);
                        a11o = mld_fold4(a11o, ro, lo);
                    }
#define MLD_OUT(ae, ao, P) do { \
    const __m256i e_ = mld_sym4(mld_redc4(ae, be, ie, pe), pe, phe); \
    const __m256i o_ = mld_sym4(mld_redc4(ao, bo, io, po), po, pho); \
    MLD_ST(P, _mm256_blend_epi32(e_, _mm256_slli_epi64(o_, 32), 0xAA)); } while (0)
                    MLD_OUT(a00e, a00o, c0 + (unsigned long)j * ML);
                    if (two_j) {
                        MLD_OUT(a01e, a01o, c0 + (unsigned long)j1 * ML);
                    }
                    if (two_i) {
                        MLD_OUT(a10e, a10o, c1 + (unsigned long)j * ML);
                        if (two_j) {
                            MLD_OUT(a11e, a11o, c1 + (unsigned long)j1 * ML);
                        }
                    }
#undef MLD_OUT
                }
            }
#else
            for (len_t a = 0; a < na; ++a) {
                int32_t * const y = d->row[act[a]];
                const int64_t * const x = A + (size_t)a * bw * ML;
                for (j = jb; j < je; ++j) {
                    int32_t * const e = y + (unsigned long)j * ML;
                    int64_t acc[ML];
                    for (l = 0; l < ML; ++l) {
                        acc[l] = e[l];
                    }
                    t = kr[2*a];
                    while (t < kr[2*a+1]) {
                        const len_t te = t + MLD_FOLD < kr[2*a+1] ? t + MLD_FOLD : kr[2*a+1];
                        for (; t < te; ++t) {
                            const int64_t * const xt = x + (size_t)t * ML;
                            const int64_t * const b  = Bp + ((size_t)t * MLD_NB + (j - jb)) * ML;
                            for (l = 0; l < ML; ++l) {
                                acc[l] += xt[l] * b[l];
                            }
                        }
                        for (l = 0; l < ML; ++l) {
                            acc[l] = mld_fold1(acc[l], d->rs[l]);
                        }
                    }
                    for (l = 0; l < ML; ++l) {
                        e[l] = (int32_t)mld_sym(mld_mod1(d, acc[l], l), d->p[l]);
                    }
                }
            }
#endif
        }
    }
    /* the rows vanish left of their pivots */
    for (k = 0; k < nb && !bad; ++k) {
        const int32_t * const y = d->row[d->rho[k]];
        for (j = 0; j < d->pp[k]; ++j) {
            if (d->ip[j]) {
                continue;
            }
            const int32_t * const e = y + (unsigned long)j * ML;
#ifdef HAVE_AVX2
            const __m256i v = MLD_LD(e);
            if (!_mm256_testz_si256(v, v)) {
                bad = 1;
                break;
            }
#else
            uint32_t any = 0;
            for (l = 0; l < ML; ++l) {
                any |= (uint32_t)e[l];
            }
            if (any != 0) {
                bad = 1;
                break;
            }
#endif
        }
    }
#ifdef HAVE_AVX2
#undef MLD_LD
#undef MLD_ST
#endif
done:
    free(pvd);
    free(pend);
    free(ink);
    free(act);
    free(kr);
    mld_dealloc(Q);
    mld_dealloc(Y);
    mld_dealloc(Qh);
    mld_dealloc(A);
    mld_dealloc(Bp);
    return bad;
}

/* the parts of the matrix: the connected components of the graph of its
 * rows, two rows being linked if they have a nonzero entry in the same
 * column. The reduced row echelon form of the matrix is the one of its
 * parts, each with its rows, its columns where they have nonzero entries
 * and the pivots of these columns; their rows are still the sparse rows of
 * the matrix, see mld_fill(). Returns 1 if a part has not as many rows as
 * pivots: they are not those of the rows. */
static int mld_split(
        mld_t *d
        )
{
    len_t i, j, k, q, t;

    const len_t nb = d->nb;
    const len_t w  = d->w;
    const len_t no = (len_t)-1;
    mld_dealloc(d->tv);
    free(d->tc);
    d->tv = NULL;
    d->tc = NULL;
    len_t *par   = (len_t *)malloc((unsigned long)(nb + 1) * sizeof(len_t));
    len_t *first = (len_t *)malloc((unsigned long)(w + 1) * sizeof(len_t));
    for (i = 0; i < nb; ++i) {
        par[i] = i;
    }
    for (j = 0; j < w; ++j) {
        first[j] = no;
    }
    for (i = 0; i < nb; ++i) {
        for (t = 0; t < d->sn[i]; ++t) {
            j = d->sc[i][t];
            if (first[j] == no) {
                first[j] = i;
                continue;
            }
            len_t a = i, b = first[j];
            while (par[a] != a) {
                a = par[a] = par[par[a]];
            }
            while (par[b] != b) {
                b = par[b] = par[par[b]];
            }
            if (a != b) {
                par[a] = b;
            }
        }
    }
    /* the part of each row */
    len_t *pid = (len_t *)malloc((unsigned long)(nb + 1) * sizeof(len_t));
    len_t ns = 0;
    for (i = 0; i < nb; ++i) {
        pid[i] = no;
    }
    for (i = 0; i < nb; ++i) {
        len_t a = i;
        while (par[a] != a) {
            a = par[a];
        }
        if (pid[a] == no) {
            pid[a] = ns++;
        }
        pid[i] = pid[a];
    }
    int bad = 0;
    len_t *nr = (len_t *)calloc((unsigned long)ns + 1, sizeof(len_t));
    len_t *nk = (len_t *)calloc((unsigned long)ns + 1, sizeof(len_t));
    len_t *nw = (len_t *)calloc((unsigned long)ns + 1, sizeof(len_t));
    for (i = 0; i < nb; ++i) {
        nr[pid[i]]++;
    }
    for (k = 0; k < nb && !bad; ++k) {
        if (first[d->pp[k]] == no) {
            bad = 1;
        } else {
            nk[pid[first[d->pp[k]]]]++;
        }
    }
    for (q = 0; q < ns && !bad; ++q) {
        bad = nr[q] != nk[q];
    }
    if (!bad) {
        for (j = 0; j < w; ++j) {
            if (first[j] != no) {
                nw[pid[first[j]]]++;
            }
        }
        d->ns  = ns;
        d->sub = (mld_t *)malloc((unsigned long)ns * sizeof(mld_t));
        for (q = 0; q < ns; ++q) {
            mld_t * const s = d->sub + q;
            *s = *d;
            s->nb  = nr[q];
            s->w   = nw[q];
            s->pp  = (len_t *)malloc((unsigned long)(nr[q] + 1) * sizeof(len_t));
            s->ip  = (uint8_t *)calloc((unsigned long)nw[q] + 1, sizeof(uint8_t));
            s->row = (int32_t **)calloc((unsigned long)nr[q] + 1, sizeof(int32_t *));
            s->rho = (len_t *)malloc((unsigned long)(nr[q] + 1) * sizeof(len_t));
            s->cm  = (len_t *)malloc((unsigned long)(nw[q] + 1) * sizeof(len_t));
            s->ri  = (len_t *)malloc((unsigned long)(nr[q] + 1) * sizeof(len_t));
            s->ns  = 0;
            s->sub = NULL;
            s->pos = NULL;
            s->sn  = NULL;
            s->sc  = NULL;
            s->sv  = NULL;
            s->tv  = NULL;
            s->tc  = NULL;
            nr[q] = nk[q] = nw[q] = 0;
        }
        /* the columns of the parts and their positions there */
        len_t *pos = (len_t *)malloc((unsigned long)(w + 1) * sizeof(len_t));
        d->pos = pos;
        for (j = 0; j < w; ++j) {
            if (first[j] != no) {
                q = pid[first[j]];
                pos[j] = nw[q];
                d->sub[q].cm[nw[q]++] = j;
            }
        }
        for (k = 0; k < nb; ++k) {
            mld_t * const s = d->sub + pid[first[d->pp[k]]];
            s->pp[nk[pid[first[d->pp[k]]]]++] = pos[d->pp[k]];
            s->ip[pos[d->pp[k]]] = 1;
        }
        for (i = 0; i < nb; ++i) {
            d->sub[pid[i]].ri[nr[pid[i]]++] = i;
        }
    }
    free(nr);
    free(nk);
    free(nw);
    free(par);
    free(first);
    free(pid);
    return bad;
}

/* A part whose dense rows take more than MLD_ROOM_MIN bytes and
 * MLD_ROOM_RATIO times the room of its sparse rows, see mld_fill(), is not
 * eliminated densely. In the rounds where the dense elimination pays
 * (bruno, square1.sZ, lozenge1.sZ, KLYZ22) a part took at most 122 MB and
 * 2.1 times its sparse rows; in the largest round of
 * fekete-valdes-n6p0idealMaxRank3 (8611 new elements, 25572 columns) it
 * took 6.7 GB, 4.04 times its sparse rows, and the run 7.2 GB instead of
 * 2 GB row by row. */
#define MLD_ROOM_MIN ((uint64_t)256 << 20)
#define MLD_ROOM_RATIO 3

/* 1 if the dense rows of a part of the matrix after mld_split() would take
 * too much room, see MLD_ROOM_MIN: the round is then left to the
 * elimination of the passes row by row */
static int mld_too_large(
        const mld_t * const d
        )
{
    for (len_t q = 0; q < d->ns; ++q) {
        const mld_t * const s = d->sub + q;
        const uint64_t dense = (uint64_t)s->nb * s->w * ML * sizeof(int32_t);
        uint64_t sparse = 0;
        for (len_t r = 0; r < s->nb; ++r) {
            sparse += (uint64_t)d->sn[s->ri[r]]
                * (ML * sizeof(int32_t) + sizeof(len_t));
        }
        if (dense > MLD_ROOM_MIN && dense > MLD_ROOM_RATIO * sparse) {
            return 1;
        }
    }
    return 0;
}

/* the dense rows of the part q after mld_split(), its columns only, from
 * the sparse rows of the matrix, which are freed */
static void mld_fill(
        mld_t *d,
        const len_t q
        )
{
    mld_t * const s = d->sub + q;
    for (len_t r = 0; r < s->nb; ++r) {
        const len_t i = s->ri[r];
        int32_t *y = (int32_t *)mld_alloc((size_t)s->w * ML * sizeof(int32_t));
        memset(y, 0, (size_t)s->w * ML * sizeof(int32_t));
        for (len_t t = 0; t < d->sn[i]; ++t) {
            memcpy(y + (unsigned long)d->pos[d->sc[i][t]] * ML,
                    d->sv[i] + (unsigned long)t * ML, ML * sizeof(int32_t));
        }
        s->row[r] = y;
        free(d->sc[i]);
        mld_dealloc(d->sv[i]);
        d->sc[i] = NULL;
        d->sv[i] = NULL;
    }
}

/* the row of the pivot k of a part after mld_rref(): its column pp[k]
 * with the coefficient 1 in the active lanes, then its nonzero entries in
 * the columns which are not the ones of pivots, with the coefficients in
 * [0, p), ML per column, the columns being those of the whole matrix.
 * Writes the columns to rc and the coefficients to rv, returns their
 * number. The row is freed. */
static len_t mld_row(
        mld_t *d,
        const len_t k,
        hm_t *rc,
        uint32_t *rv
        )
{
    len_t j, l, n = 1;

    int32_t * const y = d->row[d->rho[k]];
    rc[0] = d->cm[d->pp[k]];
    for (l = 0; l < ML; ++l) {
        rv[l] = (d->act >> l & 1) ? 1 : 0;
    }
#ifdef HAVE_AVX2
    const __m256i z = _mm256_setzero_si256();
    const __m256i p = _mm256_setr_epi32((int)d->p[0], (int)d->p[1], (int)d->p[2],
            (int)d->p[3], (int)d->p[4], (int)d->p[5], (int)d->p[6], (int)d->p[7]);
#endif
    for (j = d->pp[k] + 1; j < d->w; ++j) {
        if (d->ip[j]) {
            continue;
        }
        const int32_t * const e = y + (unsigned long)j * ML;
#ifdef HAVE_AVX2
        const __m256i v = _mm256_load_si256((const __m256i *)e);
        if (_mm256_testz_si256(v, v)) {
            continue;
        }
        _mm256_storeu_si256((__m256i *)(rv + (unsigned long)n * ML),
                _mm256_add_epi32(v, _mm256_and_si256(_mm256_cmpgt_epi32(z, v), p)));
#else
        uint32_t any = 0;
        for (l = 0; l < ML; ++l) {
            any |= (uint32_t)e[l];
        }
        if (any == 0) {
            continue;
        }
        uint32_t * const v = rv + (unsigned long)n * ML;
        for (l = 0; l < ML; ++l) {
            v[l] = (uint32_t)(e[l] < 0 ? e[l] + (int64_t)d->p[l] : e[l]);
        }
#endif
        rc[n] = d->cm[j];
        n++;
    }
    mld_dealloc(y);
    d->row[d->rho[k]] = NULL;
    return n;
}
