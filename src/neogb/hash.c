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


#include "hash.h"
#include "../msolve/streams.h"

#if defined __SSE2__
#include <emmintrin.h>
#elif defined __aarch64__
#include <arm_neon.h>
#endif

/* we have three different hash tables:
 * 1. one hash table for elements in the basis (bht)
 * 2. one hash table for the spairs during the update process (uht)
 * 3. one hash table for the multiplied elements during symbolic
 *    preprocessing (sht) */

/* The idea of the structure of the hash table is taken from an
 * implementation by Roman Pearce and Michael Monagan in Maple. */

static val_t pseudo_random_number_generator(
    uint32_t *seed
    )
{
    uint32_t rseed  = *seed;
    rseed ^=  (rseed << 13);
    rseed ^=  (rseed >> 17);
    rseed ^=  (rseed << 5);
    *seed =   rseed;
    return (val_t)rseed;
}

ht_t *initialize_basis_hash_table(
    md_t *st
    )
{
    len_t i;
    hl_t j;

    const len_t nv  = st->nvars;

    ht_t *ht  = (ht_t *)calloc(1, sizeof(ht_t));
    ht->nv    = nv;
    ht->mo    = st->mo;
    ht->boolean = st->boolean;
    ht->bvm   = NULL;
    ht->bvl   = 0;
    ht->bvsz  = 0;
    /* generate map */
    ht->bpv = (len_t)((CHAR_BIT * sizeof(sdm_t)) / (unsigned long)nv);
    if (ht->bpv == 0) {
        ht->bpv++;
    }
    /* every variable takes part in the divmask: past the number of bits
     * of the divmask, variable i sets bit i modulo this number, so a bit
     * stands for several variables */
    ht->ndv = nv;
    ht->dv  = (len_t *)calloc((unsigned long)ht->ndv, sizeof(len_t));

    ht->hsz   = (hl_t)pow(2, st->init_hts);
    ht->esz   = ht->hsz / 2;
    ht->hmap  = calloc(ht->hsz, sizeof(hi_t));

    if (st->nev == 0) {
        ht->evl = nv + 1; /* store also degree at first position */
        ht->ebl = 0;
        for (i = 1; i <= ht->ndv; ++i) {
            ht->dv[i-1] = i;
        }
    } else {
        ht->evl = nv + 2; /* store also degrees for both blocks, see
                           * data.h for more on exponent vector structure */
        ht->ebl = st->nev + 1; /* store also degree at first position */
        if (st->nev >= ht->ndv) {
            for (i = 1; i <= ht->ndv; ++i) {
                ht->dv[i-1] = i;
            }
        } else {
            len_t ctr = 0;
            for (i = 1; i <= st->nev; ++i) {
                ht->dv[ctr++] = i;
            }
            for (i = ht->ebl+1; i < ht->ndv+2; ++i) {
                ht->dv[ctr++] = i;
            }
        }

    }
    /* generate divmask map */
    ht->dm  = (sdm_t *)calloc(
            (unsigned long)(ht->ndv * ht->bpv), sizeof(sdm_t));

    /* generate random values */
    ht->rsd = 2463534242;
    ht->rn  = calloc((unsigned long)ht->evl, sizeof(val_t));
    for (i = ht->evl; i > 0; --i) {
        /* random values should not be zero */
        ht->rn[i-1] = pseudo_random_number_generator(&(ht->rsd)) | 1;
    }
    /* generate exponent vector */
    /* keep first entry empty for faster divisibility checks */
    ht->eld = 1;
    ht->hd  = (hd_t *)calloc(ht->esz, sizeof(hd_t));
    ht->ev  = (exp_t **)malloc(ht->esz * sizeof(exp_t *));
    if (ht->ev == NULL) {
        fprintf(ERRSTREAM, "Computation needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "could not initialize exponent vector for hash table,\n");
        fprintf(ERRSTREAM, "esz = %lu, segmentation fault will follow.\n", (unsigned long)ht->esz);
    }
    exp_t *tmp  = (exp_t *)malloc(
            (unsigned long)ht->evl * ht->esz * sizeof(exp_t));
    if (tmp == NULL) {
        fprintf(ERRSTREAM, "Exponent storage needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "initialization failed, esz = %lu,\n", (unsigned long)ht->esz);
        fprintf(ERRSTREAM, "segmentation fault will follow.\n");
    }
    const hl_t esz  = ht->esz;
    for (j = 0; j < esz; ++j) {
        ht->ev[j]  = tmp + (j*ht->evl);
    }
    st->max_bht_size  = ht->esz;
    ht->orig  = NULL;
    ht->spare = NULL;
    ht->next  = NULL;
    return ht;
}

/* frees the data of ht which is not shared with other hash tables */
/* The terms of the basis elements are few: the elements are reduced, the
 * terms of their tails are standard monomials when they are made, and
 * most rows of the matrices are basis elements times a variable. Thus the
 * products x_v * t of the rows are found in the hash table again and
 * again (in the zero rounds of bilinear systems each one about 2000
 * times). If the terms of the matrix rows are kept in the hash table of
 * the basis, their indices do not change, and the index of x_v * t is kept
 * in the table ht->mvt once it is found, in blocks of 2^MVT_SH entries t
 * (the terms of the basis elements are close to each other in the hash
 * table) that are allocated when they are needed. */
#define MVT_SH   6
#define MVT_MASK ((1u << MVT_SH) - 1)

static void free_multiplied_variable_table(
    ht_t *ht
    )
{
    if (ht->mvt != NULL) {
        for (hl_t i = 0; i < ht->mvtn; ++i) {
            free(ht->mvt[i]);
        }
        free(ht->mvt);
        ht->mvt   = NULL;
        ht->mvtn  = 0;
    }
}

/* the table is made for ht, NEOGB_MVT=0 turns it off */
static void start_multiplied_variable_table(
    ht_t *ht
    )
{
    static int v = -1;
    if (v < 0) {
        const char *e = getenv("NEOGB_MVT");
        v = e != NULL ? atoi(e) : 1;
    }
    if (v == 0 || ht->mvt != NULL || ht->ebl != 0 || ht->boolean
            || ht->evl < 2) {
        return;
    }
    ht->mvtn  = (ht->esz >> MVT_SH) + 1;
    ht->mvt   = (hi_t **)calloc((uint64_t)ht->mvtn, sizeof(hi_t *));
}

/* the variable v if the multiplier with exponents em is x_v, else 0 */
static inline len_t multiplier_variable(
    const exp_t * const em,
    const ht_t * const ht
    )
{
    if (ht->mvt == NULL || em[0] != 1) {
        return 0;
    }
    for (len_t v = 1; v < ht->evl; ++v) {
        if (em[v] != 0) {
            return v;
        }
    }
    return 0;
}

/* the index of x_v * t if it is known, else 0 */
static inline hi_t mvt_lookup(
    const ht_t * const ht,
    const hi_t t,
    const len_t v
    )
{
    const hi_t *b = __atomic_load_n(ht->mvt + (t >> MVT_SH), __ATOMIC_ACQUIRE);
    if (b == NULL) {
        return 0;
    }
    return __atomic_load_n(b + (uint64_t)(t & MVT_MASK) * (ht->evl - 1) + v - 1,
            __ATOMIC_RELAXED);
}

/* records that x_v * t has the index m, several threads may do so at once */
static inline void mvt_store(
    ht_t *ht,
    const hi_t t,
    const len_t v,
    const hi_t m
    )
{
    hi_t **bp = ht->mvt + (t >> MVT_SH);
    hi_t *b   = __atomic_load_n(bp, __ATOMIC_ACQUIRE);
    if (b == NULL) {
        hi_t *n = (hi_t *)calloc((uint64_t)(MVT_MASK + 1) * (ht->evl - 1),
                sizeof(hi_t));
        if (__sync_bool_compare_and_swap(bp, NULL, n)) {
            b = n;
        } else {
            free(n);
            b = __atomic_load_n(bp, __ATOMIC_ACQUIRE);
        }
    }
    __atomic_store_n(b + (uint64_t)(t & MVT_MASK) * (ht->evl - 1) + v - 1, m,
            __ATOMIC_RELAXED);
}

static void free_local_hash_table_data(
    ht_t *ht
    )
{
    if (ht->hmap) {
        free(ht->hmap);
        ht->hmap = NULL;
    }
    if (ht->hd) {
        free(ht->hd);
        ht->hd  = NULL;
    }
    if (ht->ev) {
        /* note: memory is allocated as one big block,
            *       so freeing ev[0] is enough */
        free(ht->ev[0]);
        free(ht->ev);
        ht->ev  = NULL;
    }
    free(ht->bvm);
    ht->bvm = NULL;
    free(ht->cl);
    ht->cl   = NULL;
    ht->cld  = 0;
    ht->clsz = 0;
    free_multiplied_variable_table(ht);
}

/* frees the copies of ht kept for reuse */
static void free_spare_copies(
    ht_t *ht
    )
{
    while (ht->spare != NULL) {
        ht_t *c   = ht->spare;
        ht->spare = c->next;
        free_spare_copies(c);
        free_local_hash_table_data(c);
        free(c);
    }
}

ht_t *copy_hash_table(
    ht_t *bht
    )
{
    hl_t j;

    ht_t *ht  = NULL;

    /* reuse a freed copy: over the rationals a copy is made and freed
     * for each prime, allocating it anew each time is expensive for
     * large hash tables */
#pragma omp critical (hash_table_copies)
    {
        ht = bht->spare;
        if (ht != NULL) {
            bht->spare = ht->next;
            ht->next   = NULL;
        }
    }
    if (ht != NULL) {
        if (ht->hsz == bht->hsz && ht->esz == bht->esz
                && ht->evl == bht->evl) {
            memcpy(ht->hmap, bht->hmap, (unsigned long)ht->hsz * sizeof(hi_t));
            /* the entries beyond eld have to be zero as for a new copy */
            if (ht->eld > bht->eld) {
                memset(ht->hd+bht->eld, 0,
                        (unsigned long)(ht->eld - bht->eld) * sizeof(hd_t));
            }
            memcpy(ht->hd, bht->hd, (unsigned long)bht->eld * sizeof(hd_t));
            memcpy(ht->ev[0], bht->ev[0],
                    (unsigned long)ht->evl * bht->eld * sizeof(exp_t));
            ht->eld = bht->eld;
            ht->nv      = bht->nv;
            ht->mo      = bht->mo;
            ht->boolean = bht->boolean;
            ht->ebl     = bht->ebl;
            ht->ndv     = bht->ndv;
            ht->bpv     = bht->bpv;
            ht->dm      = bht->dm;
            ht->rn      = bht->rn;
            ht->dv      = bht->dv;
            ht->bvl     = 0;
            ht->bvsz    = 0;
            free(ht->cl);
            ht->cl      = NULL;
            ht->cld     = 0;
            ht->clsz    = 0;
            free_multiplied_variable_table(ht);
            return ht;
        }
        /* bht has been enlarged since */
        free_local_hash_table_data(ht);
        free(ht);
    }

    ht  = (ht_t *)calloc(1, sizeof(ht_t));

    ht->nv    = bht->nv;
    ht->mo    = bht->mo;
    ht->boolean = bht->boolean;
    ht->bvm   = NULL;
    ht->bvl   = 0;
    ht->bvsz  = 0;
    ht->evl   = bht->evl;
    ht->ebl   = bht->ebl;
    ht->hsz   = bht->hsz;
    ht->esz   = bht->esz;

    ht->hmap  = calloc(ht->hsz, sizeof(hi_t));
    memcpy(ht->hmap, bht->hmap, (unsigned long)ht->hsz * sizeof(hi_t));

    ht->ndv = bht->ndv;
    ht->bpv = bht->bpv;
    ht->dm  = bht->dm;
    ht->rn  = bht->rn;
    ht->dv  = bht->dv;

    /* generate exponent vector */
    /* keep first entry empty for faster divisibility checks */
    ht->hd  = (hd_t *)calloc(ht->esz, sizeof(hd_t));

    /* only the first eld entries are in use: copying the whole allocated
     * size would touch (and thus make resident) memory which is never
     * read before being overwritten by an insertion */
    memcpy(ht->hd, bht->hd, (unsigned long)bht->eld * sizeof(hd_t));
    ht->ev  = (exp_t **)malloc(ht->esz * sizeof(exp_t *));
    if (ht->ev == NULL) {
        fprintf(ERRSTREAM, "Computation needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "could not initialize exponent vector for hash table,\n");
        fprintf(ERRSTREAM, "esz = %lu, segmentation fault will follow.\n", (unsigned long)ht->esz);
    }
    exp_t *tmp  = (exp_t *)malloc(
            (unsigned long)ht->evl * ht->esz * sizeof(exp_t));
    if (tmp == NULL) {
        fprintf(ERRSTREAM, "Exponent storage needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "initialization failed, esz = %lu,\n", (unsigned long)ht->esz);
        fprintf(ERRSTREAM, "segmentation fault will follow.\n");
    }
    memcpy(tmp, bht->ev[0], (unsigned long)ht->evl * bht->eld * sizeof(exp_t));
    ht->eld = bht->eld;
    const hl_t esz  = ht->esz;
    for (j = 0; j < esz; ++j) {
        ht->ev[j]  = tmp + (j*ht->evl);
    }
    ht->orig  = bht;
    ht->spare = NULL;
    ht->next  = NULL;
    return ht;
}


ht_t *initialize_secondary_hash_table(
    const ht_t * const bht,
    const md_t * const md
    )
{
    hl_t j;

    ht_t *ht  = (ht_t *)calloc(1, sizeof(ht_t));
    ht->nv    = bht->nv;
    ht->mo    = bht->mo;
    ht->boolean = bht->boolean;
    ht->bvm   = NULL;
    ht->bvl   = 0;
    ht->bvsz  = 0;
    ht->evl   = bht->evl;
    ht->ebl   = bht->ebl;

    /* generate map */
    int32_t min = 3 > md->init_hts-5 ? 3 : md->init_hts-5;
    ht->hsz   = (hl_t)pow(2, min);
    ht->esz   = ht->hsz / 2;
    ht->hmap  = calloc(ht->hsz, sizeof(hi_t));

    /* divisor mask and random number seeds from basis hash table */
    ht->ndv = bht->ndv;
    ht->bpv = bht->bpv;
    ht->dm  = bht->dm;
    ht->rn  = bht->rn;
    ht->dv  = bht->dv;

    /* generate exponent vector */
    /* keep first entry empty for faster divisibility checks */
    ht->eld = 1;
    ht->hd  = (hd_t *)calloc(ht->esz, sizeof(hd_t));
    ht->ev  = (exp_t **)malloc(ht->esz * sizeof(exp_t *));
    if (ht->ev == NULL) {
        fprintf(ERRSTREAM, "Computation needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "could not initialize exponent vector for hash table,\n");
        fprintf(ERRSTREAM, "esz = %lu, segmentation fault will follow.\n", (unsigned long)ht->esz);
    }
    exp_t *tmp  = (exp_t *)malloc(
            (unsigned long)ht->evl * ht->esz * sizeof(exp_t));
    if (tmp == NULL) {
        fprintf(ERRSTREAM, "Exponent storage needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "initialization failed, esz = %lu,\n", (unsigned long)ht->esz);
        fprintf(ERRSTREAM, "segmentation fault will follow.\n");
    }
    const hl_t esz  = ht->esz;
    for (j = 0; j < esz; ++j) {
        ht->ev[j]  = tmp + (j*ht->evl);
    }
    ht->orig  = NULL;
    ht->spare = NULL;
    ht->next  = NULL;
    return ht;
}

void free_shared_hash_data(
    ht_t *ht
    )
{
    if (ht != NULL) {
        if (ht->rn) {
            free(ht->rn);
            ht->rn = NULL;
        }
        if (ht->dv) {
            free(ht->dv);
            ht->dv = NULL;
        }
        if (ht->dm) {
            free(ht->dm);
            ht->dm = NULL;
        }
    }
}

void free_hash_table(
    ht_t **htp
    )
{
    ht_t *ht  = *htp;
    free_spare_copies(ht);
    if (ht->orig != NULL && ht->bvm == NULL) {
        /* keep the copy for the next copy of ht->orig */
#pragma omp critical (hash_table_copies)
        {
            ht->next        = ht->orig->spare;
            ht->orig->spare = ht;
        }
    } else {
        free_local_hash_table_data(ht);
        free(ht);
    }
    *htp  = NULL;
}

void full_free_hash_table(
                     ht_t **htp
                     )
{
  ht_t *ht  = *htp;
  free_spare_copies(ht);
  free_local_hash_table_data(ht);
  free_shared_hash_data(ht);
  free(ht);
  *htp  = NULL;
}

/* we just double the hash table size */
static void enlarge_hash_table(
    ht_t *ht
    )
{
    hl_t i, j;
    val_t h, k;

    ht->esz = 2 * ht->esz;
    const hl_t esz  = ht->esz;
    const hi_t eld  = ht->eld;

    if (ht->mvt != NULL) {
        const hl_t nn = (esz >> MVT_SH) + 1;
        ht->mvt = realloc(ht->mvt, (uint64_t)nn * sizeof(hi_t *));
        memset(ht->mvt + ht->mvtn, 0, (uint64_t)(nn - ht->mvtn) * sizeof(hi_t *));
        ht->mvtn  = nn;
    }

    ht->hd    = realloc(ht->hd, esz * sizeof(hd_t));
    memset(ht->hd+eld, 0, (esz-eld) * sizeof(hd_t));
    ht->ev    = realloc(ht->ev, esz * sizeof(exp_t *));
    if (ht->ev == NULL) {
        fprintf(ERRSTREAM, "Enlarging hash table failed for esz = %lu,\n", (unsigned long)esz);
        fprintf(ERRSTREAM, "segmentation fault will follow.\n");
    }
    /* note: memory is allocated as one big block, so reallocating
     *       memory from ev[0] is enough    */
    ht->ev[0] = realloc(ht->ev[0],
            esz * (unsigned long)ht->evl * sizeof(exp_t));
    if (ht->ev[0] == NULL) {
        fprintf(ERRSTREAM, "Enlarging exponent vector for hash table failed\n");
        fprintf(ERRSTREAM, "for esz = %lu, segmentation fault will follow.\n", (unsigned long)esz);
    }
    /* due to realloc we have to reset ALL ev entries,
     * memory might have been moved */
    for (i = 1; i < esz; ++i) {
        ht->ev[i] = ht->ev[0] + (i*ht->evl);
    }

    /* The hash table should be double the size of the exponent space in
     * order to never get a fill in over 50%. If the exponent size is now
     * enlarge to 2^31 elements that's the limit we can go. Thus we cannot
     * enlarge the hash table size any further and have to live with more
     * than 50% fill in. */
    if (ht->hsz < (hl_t)pow(2,32)) {
        ht->hsz = 2 * ht->hsz;
        const hl_t hsz  = ht->hsz;
        ht->hmap  = realloc(ht->hmap, hsz * sizeof(hi_t));
        if (ht->hmap == NULL) {
            fprintf(ERRSTREAM, "Enlarging hash table failed for hsz = %lu,\n", (unsigned long)hsz);
            fprintf(ERRSTREAM, "segmentation fault will follow.\n");
        }
        memset(ht->hmap, 0, hsz * sizeof(hi_t));
        const hi_t mod =  (hi_t )(hsz-1);

        /* reinsert known elements */
        for (i = 1; i < eld; ++i) {
            h = ht->hd[i].val;

            /* probing */
            k = h;
            for (j = 0; j < hsz; ++j) {
                k = (k+j) & mod;
                if (ht->hmap[k]) {
                    continue;
                }
                ht->hmap[k] = (h & ~mod) | i;
                break;
            }
        }
    } else {
        if (ht->hsz == (hl_t)pow(2,32)) {
          fprintf(ERRSTREAM, "Exponent space is now 2^32 elements wide, we cannot\n");
          fprintf(ERRSTREAM, "enlarge the hash table any further, thus fill in gets\n");
          fprintf(ERRSTREAM, "over 50%% and performance of hashing may get worse.\n");
        } else {
          fprintf(ERRSTREAM, "Hash table is full, we can no longer enlarge\n");
          fprintf(ERRSTREAM, "Segmentation fault will follow.\n");
          free(ht->hmap);
          ht->hmap  = NULL;
        }
    }
}

/* mask of the variables of the monomial with exponents e, the variable of
 * index i, i.e. exponent e[i], gives bit (i-1) mod 64, the exponent at ebl
 * is not a variable */
static inline uint64_t exp_variable_mask(
        const exp_t * const e,
        const len_t evl,
        const len_t ebl
        )
{
    len_t i;
    uint64_t m = 0;
#if defined(__AVX512BW__) && !defined(EXP32)
    for (i = 1; i < evl; i += 32) {
        const len_t n = evl - i < 32 ? evl - i : 32;
        __mmask32 lm  = n == 32 ? 0xFFFFFFFFu : ((1u << n) - 1);
        if (ebl >= i && ebl < i + 32) {
            lm &= ~(1u << (ebl - i));
        }
        const __mmask32 nz = _mm512_mask_test_epi16_mask(lm,
                _mm512_maskz_loadu_epi16(lm, e + i),
                _mm512_maskz_loadu_epi16(lm, e + i));
        m |= (uint64_t)nz << ((i - 1) & 63);
    }
#else
    i = 1;
#if defined(__AVX2__) && !defined(EXP32)
    /* eight exponents at a time: the lanes which are zero, packed to bytes */
    const __m128i zv = _mm_setzero_si128();
    for (; i + 8 <= evl; i += 8) {
        const __m128i v = _mm_loadu_si128((const __m128i *)(e + i));
        uint32_t bits = ~(uint32_t)_mm_movemask_epi8(_mm_packs_epi16(
                    _mm_cmpeq_epi16(v, zv), zv)) & 0xFFu;
        if (ebl >= i && ebl < i + 8) {
            bits &= ~(1u << (ebl - i));
        }
        m |= (uint64_t)bits << ((i - 1) & 63);
    }
#elif defined(__aarch64__) && !defined(EXP32)
    /* eight exponents at a time, the bit of each lane by the weights */
    static const uint16_t wt[8] = {1, 2, 4, 8, 16, 32, 64, 128};
    const uint16x8_t w = vld1q_u16(wt);
    for (; i + 8 <= evl; i += 8) {
        const uint16x8_t v = vld1q_u16(e + i);
        uint32_t bits = vaddvq_u16(vandq_u16(vtstq_u16(v, v), w));
        if (ebl >= i && ebl < i + 8) {
            bits &= ~(1u << (ebl - i));
        }
        m |= (uint64_t)bits << ((i - 1) & 63);
    }
#endif
    for (; i < evl; ++i) {
        if (e[i] != 0 && i != ebl) {
            m |= (uint64_t)1 << ((i - 1) & 63);
        }
    }
#endif
    return m;
}

/* 1 if e[k] >= f[k] for all 0 <= k < evl */
static inline int exp_is_multiple(
        const exp_t * const e,
        const exp_t * const f,
        const len_t evl
        )
{
    len_t k = 0;
#if defined(__AVX512BW__) && !defined(EXP32)
    for (; k + 32 <= evl; k += 32) {
        if (_mm512_cmplt_epu16_mask(_mm512_loadu_si512((const void *)(e + k)),
                    _mm512_loadu_si512((const void *)(f + k))) != 0) {
            return 0;
        }
    }
    if (k < evl) {
        const __mmask32 lm = (1u << (evl - k)) - 1;
        if (_mm512_mask_cmplt_epu16_mask(lm,
                    _mm512_maskz_loadu_epi16(lm, e + k),
                    _mm512_maskz_loadu_epi16(lm, f + k)) != 0) {
            return 0;
        }
    }
    return 1;
#else
#if defined(__AVX2__) && !defined(EXP32)
    /* e[k] >= f[k] where the minimum of the two is f[k] */
    for (; k + 16 <= evl; k += 16) {
        const __m256i fv = _mm256_loadu_si256((const __m256i *)(f + k));
        const __m256i mn = _mm256_min_epu16(
                _mm256_loadu_si256((const __m256i *)(e + k)), fv);
        if (_mm256_movemask_epi8(_mm256_cmpeq_epi16(mn, fv)) != -1) {
            return 0;
        }
    }
#elif defined(__aarch64__) && !defined(EXP32)
    for (; k + 8 <= evl; k += 8) {
        if (vmaxvq_u16(vcltq_u16(vld1q_u16(e + k), vld1q_u16(f + k))) != 0) {
            return 0;
        }
    }
#endif
    for (; k < evl; ++k) {
        if (e[k] < f[k]) {
            return 0;
        }
    }
    return 1;
#endif
}

static inline sdm_t generate_short_divmask(
    const exp_t * const a,
    const ht_t *ht
    )
{
  len_t i, j;
  int32_t res = 0;
  int32_t ctr = 0;
  const len_t ndv         = ht->ndv;
  const len_t * const dv  = ht->dv;
  const len_t bpv         = ht->bpv;

  if (ndv > CHAR_BIT * sizeof(sdm_t)) {
#if defined(__AVX512BW__) && defined(__AVX512VL__) && !defined(EXP32)
    if (ht->ebl == 0) {
      /* the variables are the exponents a[1], ..., a[ndv] */
      for (i = 0; i < ndv; i += 16) {
        const len_t n   = ndv - i < 16 ? ndv - i : 16;
        const __mmask16 lm  = (__mmask16)((1u << n) - 1);
        const __m512i av  = _mm512_cvtepu16_epi32(
                _mm256_maskz_loadu_epi16(lm, a + 1 + i));
        const __m512i dmv = _mm512_maskz_loadu_epi32(lm, ht->dm + i);
        res |= (int32_t)((uint32_t)_mm512_mask_cmpge_epu32_mask(lm, av, dmv)
                << (i & 31));
      }
      return res;
    }
#endif
    i = 0;
#if defined(__AVX2__) && !defined(EXP32)
    if (ht->ebl == 0) {
      /* the variables are the exponents a[1], ..., a[ndv]: eight at a
       * time, 8 divides 32 */
      for (; i + 8 <= ndv; i += 8) {
        const __m256i av = _mm256_cvtepu16_epi32(
                _mm_loadu_si128((const __m128i *)(a + 1 + i)));
        const __m256i dv8 = _mm256_loadu_si256((const __m256i *)(ht->dm + i));
        const __m256i ge = _mm256_cmpeq_epi32(_mm256_max_epu32(av, dv8), av);
        res |= (int32_t)((uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(ge))
                << (i & 31));
      }
    }
#elif defined(__aarch64__) && !defined(EXP32)
    if (ht->ebl == 0) {
      /* the variables are the exponents a[1], ..., a[ndv]: four at a
       * time, the bits of the lanes by the weights, 4 divides 32 */
      static const uint32_t wt[4] = {1, 2, 4, 8};
      const uint32x4_t w = vld1q_u32(wt);
      for (; i + 4 <= ndv; i += 4) {
        const uint32x4_t av = vmovl_u16(vld1_u16(a + 1 + i));
        const uint32x4_t c  = vcgeq_u32(av, vld1q_u32(ht->dm + i));
        res |= (int32_t)(vaddvq_u32(vandq_u32(c, w)) << (i & 31));
      }
    }
#endif
    for (; i < ndv; ++i) {
      if ((sdm_t)a[dv[i]] >= ht->dm[i]) {
        res |= (uint32_t)(1u) << (i % (CHAR_BIT * sizeof(sdm_t)));
      }
    }
    return res;
  }
  for (i = 0; i < ndv; ++i) {
    for (j = 0; j < bpv; ++j) {
      if ((sdm_t)a[dv[i]] >= ht->dm[ctr]) {
        res |= (uint32_t)(1u) << ctr;
      }
      ctr++;
    }
  }

  return res;
}

/* note: we calculate the divmask after reading in the input generators. thoseV
 * are first stored in the local hash table. thus we use the local exponents to
 * generate the divmask */
void calculate_divmask(
    ht_t *ht
    )
{
  hi_t i;
  hl_t k;
  len_t j, steps;
  int32_t ctr = 0;
  const len_t * const dv  = ht->dv;
  exp_t **ev  = ht->ev;

  deg_t *max_exp  = (deg_t *)malloc((unsigned long)ht->ndv * sizeof(deg_t));
  deg_t *min_exp  = (deg_t *)malloc((unsigned long)ht->ndv * sizeof(deg_t));

  exp_t *e  = ev[1];

  /* get initial values from first hash table entry */
  for (i = 0; i < ht->ndv; ++i) {
    max_exp[i]  = min_exp[i]  = e[dv[i]];
  }

  /* get maximal and minimal exponent element entries in hash table */
  for (i = 2; i < ht->eld; ++i) {
    e = ev[i];
    for (j = 0; j < ht->ndv; ++j) {
      if (e[dv[j]] > max_exp[j]) {
        max_exp[j]  = e[dv[j]];
        continue;
      }
      if (e[dv[j]] < min_exp[j]) {
        min_exp[j]  = e[dv[j]];
      }
    }
  }

  /* calculate average values for generating divmasks, with one bit
   * per variable the bit tells if the variable appears */
  for (i = 0; i < ht->ndv; ++i) {
    if (ht->bpv == 1) {
      ht->dm[ctr++] = 1;
      continue;
    }
    steps = (max_exp[i] - min_exp[i]) / ht->bpv;
    if (steps == 0)
      steps++;
    for (j = 0; j < ht->bpv; ++j) {
      ht->dm[ctr++] = (sdm_t)steps++;
    }
  }

  /* initialize divmasks for elements already added to hash table */
  for (k = 1; k < ht->eld; k++) {
    ht->hd[k].sdm = generate_short_divmask(ev[k], ht);
  }

  free(max_exp);
  free(min_exp);
}

/* returns zero if a is not divisible by b, else 1 is returned */
static inline hi_t check_monomial_division(
    const hi_t a,
    const hi_t b,
    const ht_t *ht
    )
{
  len_t i;

  /* short divisor mask check */
  if (ht->hd[b].sdm & ~ht->hd[a].sdm) {
    return 0;
  }

  const len_t evl = ht->evl;

  const exp_t *const ea = ht->ev[a];
  const exp_t *const eb = ht->ev[b];

  /* printf("! no sdm decision !\n"); */
  /* exponent check */
  for (i = 0; i < evl-1; i += 2) {
    if (ea[i] < eb[i] || ea[i+1] < eb[i+1]) {
      return 0;
    }
  }
  if (ea[evl-1] < eb[evl-1]) {
    return 0;
  }
  return 1;
}

static inline void check_monomial_division_in_update(
    hi_t *a,
    const len_t start,
    const len_t end,
    const hi_t b,
    const ht_t *ht
    )
{
    len_t i, j;
    const len_t evl = ht->evl;

    const sdm_t sb        = ht->hd[b].sdm;
    const exp_t *const eb = ht->ev[b];
    /* pairs are sorted, we only have to search entries
     * above the starting point */
        j = start+1;
restart:
    for (; j < end; ++j) {
        if (a[j] == 0) {
            continue;
        }
        /* short divisor mask check */
        if (~ht->hd[a[j]].sdm & sb) {
            continue;
        }
        const exp_t *const ea = ht->ev[a[j]];
        /* exponent check */
        for (i = 0; i < evl-1; i += 2) {
            if (ea[i] < eb[i] || ea[i+1] < eb[i+1]) {
                j++;
                goto restart;
            }
        }
        if (ea[evl-1] < eb[evl-1]) {
            continue;
        }
        a[j]  = 0;
    }
}

static inline hi_t check_lm_divisibility_and_insert_in_hash_table(
    const exp_t *a,
    ht_t *ht,
    const bs_t * const bs
    )
{
    hl_t i;
    hi_t k, pos;
    len_t j;
    exp_t *e;
    hd_t *d;
    const len_t lml   = bs->lml;

    const sdm_t * const lms = bs->lm;
    const bl_t * const lmps = bs->lmps;

    const sdm_t nsdm  = ~generate_short_divmask(a, ht);

    val_t h = 0;
    const len_t evl = ht->evl;
    const hl_t hsz  = ht->hsz;
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod = (hi_t)(ht->hsz - 1);

    /* check divisibility w.r.t. current lead monomials */
    i = 0;
start:
    while (i < lml && lms[i] & nsdm) {
        i++;
    }
    if (i < lml) {
        e = ht->ev[bs->hm[lmps[i]][OFFSET]];
        for (j = 0; j < evl; ++j) {
            if (e[j] > a[j]) {
                i++;
                goto start;
            }
        }
        /* divisible by lm */
        return 0;
    }
    /* if we are here then a is not divisible by a current
     * lead monomial and we can add it to the hash table */

    /* generate hash value */
    for (j = 0; j < evl; ++j) {
        h +=  ht->rn[j] * a[j];
    }
    /* probing */
    k = h;
    i = 0;
restart:
    for (; i < hsz; ++i) {
        k = (hi_t)((k+i) & mod);
        const hi_t hs = ht->hmap[k];
        if (!hs) {
            break;
        }
        if ((hs ^ h) & ~mod) {
            continue;
        }
        const hi_t hm = hs & mod;
        const exp_t * const ehm = ht->ev[hm];
        for (j = 0; j < evl-1; j += 2) {
            if (a[j] != ehm[j] || a[j+1] != ehm[j+1]) {
                i++;
                goto restart;
            }
        }
        if (a[evl-1] != ehm[evl-1]) {
            i++;
            goto restart;
        }
        return hm;
    }

    /* add element to hash table */
    pos = (hi_t)ht->eld;
    ht->hmap[k]  = (h & ~mod) | pos;
    e   = ht->ev[pos];
    d   = ht->hd + pos;
    memcpy(e, a, (unsigned long)evl * sizeof(exp_t));
    d->sdm  =   generate_short_divmask(e, ht);
    d->deg  =   e[0];
    d->deg  +=  ht->ebl > 0 ? e[ht->ebl] : 0;
    d->val  =   h;

    ht->eld++;

    return pos;
}

static inline hi_t insert_multiplied_signature_in_hash_table(
    const hm_t h1,
    const hm_t h2,
    ht_t *ht
    )
{
    hl_t i;
    hi_t k, pos;
    len_t j;
    exp_t *e;
    exp_t *a = ht->ev[0];
    hd_t *d;
    val_t h = 0;
    const len_t evl = ht->evl;
    const hl_t hsz = ht->hsz;
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod = (hi_t)(ht->hsz - 1);

    h   =   h1 + h2;

    /* generate exponent vector */
    for (j = 0; j < evl; ++j) {
        a[j] = ht->ev[h1][j] + ht->ev[h2][j];
    }
    /* probing */
    k = h;
    i = 0;
restart:
    for (; i < hsz; ++i) {
        k = (hi_t)((k+i) & mod);
        const hi_t hs = ht->hmap[k];
        if (!hs) {
            break;
        }
        if ((hs ^ h) & ~mod) {
            continue;
        }
        const hi_t hm = hs & mod;
        const exp_t * const ehm = ht->ev[hm];
        for (j = 0; j < evl-1; j += 2) {
            if (a[j] != ehm[j] || a[j+1] != ehm[j+1]) {
                i++;
                goto restart;
            }
        }
        if (a[evl-1] != ehm[evl-1]) {
            i++;
            goto restart;
        }
        return hm;
    }

    /* add element to hash table */
    pos = (hi_t)ht->eld;
    ht->hmap[k]  = (h & ~mod) | pos;
    e   = ht->ev[pos];
    d   = ht->hd + pos;
    memcpy(e, a, (unsigned long)evl * sizeof(exp_t));
    d->sdm  =   generate_short_divmask(e, ht);
    d->deg  =   e[0];
    d->deg  +=  ht->ebl > 0 ? e[ht->ebl] : 0;
    d->val  =   h;

    ht->eld++;

    return pos;
}

/* If the exponent vector is not contained in the hash table
 * we return 0 and hp is a pointer to the hash value and kp is
 * a pointer to the index of hmap where to store the exponent.
 * If the exponent vector is contained in the hash table we
 * return 1 and kp is the pointer of the index where the
 * exponent vector is stored in the exponents array of the
 * hash table. */
static inline int32_t is_contained_in_hash_table(
        const exp_t *a,
        const ht_t * const ht,
        const val_t h,
        hi_t *kp
        )
{
    hl_t i;
    hi_t k;
    len_t j;
    /* const len_t evl = ht->evl;
     * const hl_t hsz = ht->hsz; */
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod = (hi_t)(ht->hsz - 1);

    /* probing */
    k = h;
    i = 0;
restart:
    for (; i < ht->hsz; ++i) {
        k = (hi_t)((k+i) & mod);
        const hi_t hs = ht->hmap[k];
        if (!hs) {
            *kp = k;
            return 0;
        }
        if ((hs ^ h) & ~mod) {
            continue;
        }
        const hi_t hm = hs & mod;
        const exp_t * const ehm = ht->ev[hm];
        for (j = 0; j < ht->evl-1; j += 2) {
            if (a[j] != ehm[j] || a[j+1] != ehm[j+1]) {
                i++;
                goto restart;
            }
        }
        if (a[ht->evl-1] != ehm[ht->evl-1]) {
            i++;
            goto restart;
        }
        *kp = hm;
        return 1;
    }
    return -1;
}

/* This function assumes that is_contained_in_hash_table() was
 * called beforehand such that the values for h and k are already
 * precomputed. */
static inline len_t add_to_hash_table(
    const exp_t * const a,
    const val_t h,
    const hi_t k,
    ht_t *ht
    )
{
    /* add element to hash table */
    hi_t pos;
    pos = (hi_t)ht->eld;
    ht->hmap[k] = (h & ~(hi_t)(ht->hsz - 1)) | pos;
    exp_t *e    = ht->ev[pos];
    hd_t *d     = ht->hd + pos;
    memcpy(e, a, (unsigned long)ht->evl * sizeof(exp_t));
    d->sdm  =   generate_short_divmask(e, ht);
    d->deg  =   e[0];
    d->deg  +=  ht->ebl > 0 ? e[ht->ebl] : 0;
    d->val  =   h;

    ht->eld++;

    return pos;
}

static inline len_t check_insert_in_hash_table(
        const exp_t *a,
        val_t h,
        ht_t *ht
        )
{
    if (h == 0) {
        /* generate hash value */
        for (len_t j = 0; j < ht->evl; ++j) {
            h +=  ht->rn[j] * a[j];
        }
    }

    hi_t k  = 0;

#if 1
    len_t ld = 0;
    while (1) {
        ld = ht->eld;
        if (is_contained_in_hash_table(a, ht, h, &k)) {
            return k;
        } else {
            if (ht->eld == ld) {
#pragma omp critical
                ld = add_to_hash_table(a, h, k, ht);
                return ld;
            }
        }
    }
#else
    return is_contained_in_hash_table(a, ht, h, &k) ?
        k : add_to_hash_table(a, h, k, ht);
#endif
}

static inline hi_t insert_in_hash_table(
    const exp_t *a,
    ht_t *ht
    )
{
    hl_t i;
    hi_t k, pos;
    len_t j;
    exp_t *e;
    hd_t *d;
    val_t h = 0;
    const len_t evl = ht->evl;
    const hl_t hsz = ht->hsz;
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod = (hi_t)(ht->hsz - 1);

    /* generate hash value */
    for (j = 0; j < evl; ++j) {
        h +=  ht->rn[j] * a[j];
    }
    /* probing */
    k = h;
    i = 0;
restart:
    for (; i < hsz; ++i) {
        k = (hi_t)((k+i) & mod);
        const hi_t hs = ht->hmap[k];
        if (!hs) {
            break;
        }
        if ((hs ^ h) & ~mod) {
            continue;
        }
        const hi_t hm = hs & mod;
        const exp_t * const ehm = ht->ev[hm];
        for (j = 0; j < evl-1; j += 2) {
            if (a[j] != ehm[j] || a[j+1] != ehm[j+1]) {
                i++;
                goto restart;
            }
        }
        if (a[evl-1] != ehm[evl-1]) {
            i++;
            goto restart;
        }
        return hm;
    }

    /* add element to hash table */
    pos = (hi_t)ht->eld;
    ht->hmap[k]  = (h & ~mod) | pos;
    e   = ht->ev[pos];
    d   = ht->hd + pos;
    memcpy(e, a, (unsigned long)evl * sizeof(exp_t));
    d->sdm  =   generate_short_divmask(e, ht);
    d->deg  =   e[0];
    d->deg  +=  ht->ebl > 0 ? e[ht->ebl] : 0;
    d->val  =   h;

    ht->eld++;

    return pos;
}

static inline void reinitialize_hash_table(
    ht_t *ht,
    const hl_t size
    )
{
    hl_t i;
    /* is there still enough space in the local table? */
    if (size >= (ht->esz)) {
        while (size >= ht->esz) {
            ht->esz = 2 * ht->esz;
            ht->hsz = 2 * ht->hsz;
        }
        const hl_t esz  = ht->esz;
        const hl_t hsz  = ht->hsz;
        const len_t evl = ht->evl;
        ht->hd  = realloc(ht->hd, esz * sizeof(hd_t));
        ht->ev  = realloc(ht->ev, esz * sizeof(exp_t *));
        if (ht->ev == NULL) {
            fprintf(ERRSTREAM, "Computation needs too much memory on this machine,\n");
            fprintf(ERRSTREAM, "could not reinitialize exponent vector for hash table,\n");
            fprintf(ERRSTREAM, "esz = %lu, segmentation fault will follow.\n", (unsigned long)esz);
        }
        /* note: memory is allocated as one big block, so reallocating
         *       memory from evl[0] is enough    */
        ht->ev[0]  = realloc(ht->ev[0],
                esz * (unsigned long)evl * sizeof(exp_t));
        if (ht->ev[0] == NULL) {
            fprintf(ERRSTREAM, "Exponent storage needs too much memory on this machine,\n");
            fprintf(ERRSTREAM, "reinitialization failed, esz = %lu\n", (unsigned long)esz);
            fprintf(ERRSTREAM, "segmentation fault will follow.\n");
        }
        /* due to realloc we have to reset ALL evl entries, memory might be moved */
        for (i = 1; i < esz; ++i) {
            ht->ev[i] = ht->ev[0] + (i*evl);
        }
        ht->hmap  = realloc(ht->hmap, hsz * sizeof(hi_t));
    }
    memset(ht->hd, 0, ht->esz * sizeof(hd_t));
    memset(ht->hmap, 0, ht->hsz * sizeof(hi_t));

    ht->eld  = 1;
    ht->bvl  = 0;
}

static inline void clean_hash_table(
        ht_t *ht
    )
{
    const hl_t eld = ht->eld < ht->esz ? ht->eld : ht->esz;
    /* few entries: clear their slots in the map one by one, found as in the
     * lookups, instead of the whole map, the last one first as it may have
     * been placed behind an earlier one. Where an entry is not found the
     * map is cleared at all */
    int all = 128 * eld >= ht->hsz;
    if (!all) {
        const hi_t mod = (hi_t)(ht->hsz - 1);
        for (hl_t i = eld; i-- > 1 && !all; ) {
            hi_t k = (hi_t)ht->hd[i].val;
            hl_t j;
            for (j = 0; j < ht->hsz; ++j) {
                k = (hi_t)((k + j) & mod);
                const hi_t hs = ht->hmap[k];
                if (hs == 0) {
                    all = 1;
                    break;
                }
                if ((hs & mod) == i) {
                    ht->hmap[k] = 0;
                    break;
                }
            }
            all = all || j == ht->hsz;
        }
    }
    if (all) {
        memset(ht->hmap, 0, ht->hsz * sizeof(hi_t));
    }
    memset(ht->hd, 0, eld * sizeof(hd_t));

    ht->eld  = 1;
    ht->bvl  = 0;
}

static inline int prime_monomials(
    const hi_t a,
    const hi_t b,
    const ht_t *ht
    )
{
    len_t i;

    const exp_t * const ea = ht->ev[a];
    const exp_t * const eb = ht->ev[b];

    const len_t evl = ht->evl;
    const len_t ebl = ht->ebl;

    for (i = 1; i < ebl; ++i) {
        if (ea[i] != 0 && eb[i] != 0) {
            return 0;
        }
    }
    for (i = ebl+1; i < evl; ++i) {
        if (ea[i] != 0 && eb[i] != 0) {
            return 0;
        }
    }
    return 1;
}

static inline void insert_plcms_in_basis_hash_table(
    ps_t *psl,
    spair_t *pp,
    ht_t *bht,
    const ht_t *uht,
    const bs_t * const bs,
    const hi_t * const lcms,
    const len_t start,
    const len_t end
    )
{
    hl_t i;
    hi_t k, pos;
    len_t j, l, m;
    hd_t *d;

    spair_t *ps     = psl->p;
    const len_t evl = bht->evl;
    const hl_t hsz  = bht->hsz;
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod = (hi_t)(hsz - 1);
    hm_t * const * const hm = bs->hm;
    m = start;
    l = 0;
letsgo:
    for (; l < end; ++l) {
        if (lcms[l] == 0) {
            continue;
        }
        if (prime_monomials(
                    hm[pp[l].gen1][OFFSET], hm[pp[0].gen2][OFFSET], bht)) {
            continue;
        }
        ps[m] = pp[l];
        const val_t h = uht->hd[lcms[l]].val;
        memcpy(bht->ev[bht->eld], uht->ev[lcms[l]],
                (unsigned long)evl * sizeof(exp_t));
        const exp_t * const n = bht->ev[bht->eld];
        k = h;
        i = 0;
restart:
        for (; i < hsz; ++i) {
            k = (hi_t)(k+i) & mod;
            const hi_t hs = bht->hmap[k];
            if (!hs) {
                break;
            }
            if ((hs ^ h) & ~mod) {
                continue;
            }
            const hi_t hm = hs & mod;
            const exp_t * const ehm = bht->ev[hm];
            for (j = 0; j < evl-1; j += 2) {
                if (n[j] != ehm[j] || n[j+1] != ehm[j+1]) {
                    i++;
                    goto restart;
                }
            }
            if (n[evl-1] != ehm[evl-1]) {
                i++;
                goto restart;
            }
            ps[m++].lcm = hm;
            l++;
            goto letsgo;
        }

        /* add element to hash table */
        pos = (hi_t)bht->eld;
        bht->hmap[k] = (h & ~mod) | pos;
        d = bht->hd + bht->eld;
        d->sdm  = uht->hd[lcms[l]].sdm;
        d->deg  = uht->hd[lcms[l]].deg;
        d->val  = h;

        bht->eld++;
        ps[m++].lcm =  pos;
    }
    psl->ld = m;
}

/* Inserts the pairwise different exponent vectors evs[0],...,evs[n-1]
 * into ht and stores their positions in pos. The missing exponent
 * vectors get consecutive positions in the given order, so ht has the
 * same entries as after inserting them one after the other with
 * insert_in_hash_table(), only the slots in ht->hmap may differ. ht must
 * have space for n further entries. */
static void insert_in_hash_table_parallel(
    hi_t *pos,
    const exp_t * const *evs,
    const len_t n,
    ht_t *ht,
    const int32_t nthrds
    )
{
    len_t i, j;

    if (nthrds == 1 || n < 1024) {
        for (i = 0; i < n; ++i) {
            pos[i] = insert_in_hash_table(evs[i], ht);
        }
        return;
    }

    const len_t evl = ht->evl;
    const hi_t mod  = (hi_t)(ht->hsz - 1);
    val_t *hv       = (val_t *)malloc((unsigned long)n * sizeof(val_t));

    /* look up the exponent vectors, the hash table is not changed */
#pragma omp parallel for num_threads(nthrds) private(i, j)
    for (i = 0; i < n; ++i) {
        hi_t k;
        val_t h = 0;
        for (j = 0; j < evl; ++j) {
            h +=  ht->rn[j] * evs[i][j];
        }
        hv[i]   = h;
        pos[i]  = is_contained_in_hash_table(evs[i], ht, h, &k) == 1 ? k : 0;
    }
    /* positions of the missing exponent vectors */
    hl_t eld = ht->eld;
    for (i = 0; i < n; ++i) {
        if (pos[i] == 0) {
            pos[i]  = (hi_t)eld++;
        }
    }
    /* add the missing exponent vectors, they are pairwise different,
     * so we only have to find a free slot in hmap for each of them */
#pragma omp parallel for num_threads(nthrds) private(i, j)
    for (i = 0; i < n; ++i) {
        const hi_t p = pos[i];
        if (p < ht->eld) {
            continue;
        }
        const val_t h = hv[i];
        exp_t *e      = ht->ev[p];
        hd_t *d       = ht->hd + p;
        memcpy(e, evs[i], (unsigned long)evl * sizeof(exp_t));
        d->sdm  =   generate_short_divmask(e, ht);
        d->deg  =   e[0];
        d->deg  +=  ht->ebl > 0 ? e[ht->ebl] : 0;
        d->val  =   h;
        hi_t k  = h;
        for (j = 0; ; ++j) {
            k = (hi_t)((k+j) & mod);
            if (ht->hmap[k] == 0
                    && __sync_bool_compare_and_swap(ht->hmap+k, 0, (h & ~mod) | p)) {
                break;
            }
        }
    }
    ht->eld = eld;
    free(hv);
}

/* maps the columns of the new rows to the basis hash table; these are the
 * right columns, over the integers also the left ones (all != 0) since a
 * gcd step may give a new row whose lead column has a known pivot */
static inline void switch_hcm_data_to_basis_hash_table(
    hi_t *hcm,
    ht_t *bht,
    const mat_t *mat,
    const ht_t * const sht,
    const int32_t nthrds,
    const int all
    )
{
    const len_t start = all != 0 ? 0 : mat->ncl;
    const len_t end   = mat->nc;
    const len_t n     = end - start;

    while (bht->esz - bht->eld < n) {
        enlarge_hash_table(bht);
    }

    const exp_t **evs = (const exp_t **)malloc(
            (unsigned long)n * sizeof(exp_t *));
    for (len_t i = start; i < end; ++i) {
        evs[i-start] = sht->ev[hcm[i]];
    }
    insert_in_hash_table_parallel(hcm+start, evs, n, bht, nthrds);
    free(evs);
}

static inline void insert_in_basis_hash_table_pivots(
    hm_t *row,
    ht_t *bht,
    const ht_t * const sht,
    const hi_t * const hcm,
    const md_t * const st
    )
{
    len_t l;

    /* while (bht->esz - bht->eld < row[LENGTH]) {
        enlarge_hash_table(bht);
    } */

    const len_t len = row[LENGTH]+OFFSET;
    const len_t evl = bht->evl;

    /* const hd_t * const hds    = sht->hd; */
    exp_t * const * const evs = sht->ev;

    exp_t *evt  = (exp_t *)malloc((unsigned long)evl * sizeof(exp_t));
    for (l = OFFSET; l < len; ++l) {
        memcpy(evt, evs[hcm[row[l]]],
                (unsigned long)evl * sizeof(exp_t));
        row[l] = insert_in_hash_table(evt, bht);
    }
    free(evt);
}

static inline void insert_poly_in_hash_table(
    hm_t *row,
    const hm_t * const b,
    const ht_t * const ht1,
    ht_t *ht2
    )
{
    len_t l;

    const len_t len = b[LENGTH]+OFFSET;

    l = OFFSET;

    for (; l < len; ++l) {
#if PARALLEL_HASHING
        row[l] = check_insert_in_hash_table(ht1->ev[b[l]], ht1->hd[b[l]].val, ht2);
#else
        row[l] = insert_in_hash_table(ht1->ev[b[l]], ht2);
#endif
    }
}

/* The hash function is linear and all hash tables share their random
 * values, so the hash value of the product of two monomials a and b is
 * the sum of their hash values h. The following two functions probe with
 * h and compare a + b on the fly, so the exponent vector of the product
 * is only written when it has to be inserted. */

/* checks whether c is the product of a and b, i.e. whether
 * c[j] == a[j] + b[j] (modulo the width of exp_t) for all j < evl.
 * exponent vectors with at least EXP_LANES entries are compared in chunks
 * of 128 bits, the last chunk overlapping the previous one, so that no
 * entry beyond evl is read. */
#if defined __SSE2__
static inline int is_product_of_8(
    const exp_t * const a,
    const exp_t * const b,
    const exp_t * const c
    )
{
#ifdef EXP32
    const __m128i s = _mm_add_epi32(_mm_loadu_si128((const __m128i *)a),
            _mm_loadu_si128((const __m128i *)b));
    return _mm_movemask_epi8(_mm_cmpeq_epi32(s,
                _mm_loadu_si128((const __m128i *)c))) == 0xFFFF;
#else
    const __m128i s = _mm_add_epi16(_mm_loadu_si128((const __m128i *)a),
            _mm_loadu_si128((const __m128i *)b));
    return _mm_movemask_epi8(_mm_cmpeq_epi16(s,
                _mm_loadu_si128((const __m128i *)c))) == 0xFFFF;
#endif
}
#elif defined __aarch64__
static inline int is_product_of_8(
    const exp_t * const a,
    const exp_t * const b,
    const exp_t * const c
    )
{
#ifdef EXP32
    return vminvq_u32(vceqq_u32(vaddq_u32(vld1q_u32(a), vld1q_u32(b)),
                vld1q_u32(c))) != 0;
#else
    return vminvq_u16(vceqq_u16(vaddq_u16(vld1q_u16(a), vld1q_u16(b)),
                vld1q_u16(c))) != 0;
#endif
}
#endif

static inline int is_product_of(
    const exp_t * const a,
    const exp_t * const b,
    const exp_t * const c,
    const len_t evl
    )
{
    len_t j;

#if defined __SSE2__ || defined __aarch64__
    if (evl >= EXP_LANES) {
        const len_t t = evl - EXP_LANES;
        for (j = 0; j < t; j += EXP_LANES) {
            if (!is_product_of_8(a + j, b + j, c + j)) {
                return 0;
            }
        }
        return is_product_of_8(a + t, b + t, c + t);
    }
#endif
    /* shorter exponent vectors are compared in words of 64 bits, the
     * last word overlapping the previous one: the entries of products
     * do not exceed EXP_MAX, see check_product_degree(), so the sums of
     * the words do not carry from one entry into the next one */
    const len_t wl = (len_t)(sizeof(uint64_t) / sizeof(exp_t));
    if (evl >= wl) {
        uint64_t x, y, z;
        const len_t t = evl - wl;
        for (j = 0; j < t; j += wl) {
            memcpy(&x, a + j, sizeof(uint64_t));
            memcpy(&y, b + j, sizeof(uint64_t));
            memcpy(&z, c + j, sizeof(uint64_t));
            if (x + y != z) {
                return 0;
            }
        }
        memcpy(&x, a + t, sizeof(uint64_t));
        memcpy(&y, b + t, sizeof(uint64_t));
        memcpy(&z, c + t, sizeof(uint64_t));
        return x + y == z;
    }
    for (j = 0; j < evl; ++j) {
        if ((exp_t)(a[j] + b[j]) != c[j]) {
            return 0;
        }
    }
    return 1;
}

/* returns the index of the product of a and b in ht if it is already
 * stored there, 0 otherwise; does not change ht */
/* a degree, and thus an exponent, of a monomial cannot exceed EXP_MAX */
static void exponent_overflow(
    void
    )
{
    fprintf(ERRSTREAM, "A degree exceeds %lu, the largest one the exponent\n",
            (unsigned long)EXP_MAX);
    fprintf(ERRSTREAM, "type of this build can hold, exit...\n");
    exit(1);
}

/* each exponent is bounded by its block degree, so it suffices to check
 * the degrees of the product of a and b */
static inline void check_product_degree(
    const exp_t * const ea,
    const exp_t * const eb,
    const ht_t * const ht
    )
{
    if ((uint64_t)ea[0] + eb[0] > EXP_MAX
            || (uint64_t)ea[ht->ebl] + eb[ht->ebl] > EXP_MAX) {
        exponent_overflow();
    }
}

/* checks the product of a monomial of degree dm, exponents ea, with the
 * term t of degree dt, exponents eb: the total degrees, which are at hand
 * in the loops over the terms, bound the block degrees, these are only
 * checked where the total degree exceeds EXP_MAX */
static inline void check_product_total(
    const deg_t dm,
    const deg_t dt,
    const exp_t * const ea,
    const exp_t * const eb,
    const ht_t * const ht
    )
{
    if ((uint64_t)dm + (uint64_t)dt > EXP_MAX) {
        check_product_degree(ea, eb, ht);
    }
}

static inline hi_t find_multiplied_in_hash_table(
    const val_t h,
    const exp_t * const ea,
    const exp_t * const eb,
    const ht_t * const ht
    )
{
    hl_t i;
    hi_t k;

    const len_t evl = ht->evl;
    const hl_t hsz  = ht->hsz;
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod  = (hi_t)(hsz - 1);

    k = h;
    for (i = 0; i < hsz; ++i) {
        k = (hi_t)((k+i) & mod);
        const hi_t hs = ht->hmap[k];
        if (!hs) {
            return 0;
        }
        if ((hs ^ h) & ~mod) {
            continue;
        }
        const hi_t hm = hs & mod;
        if (!is_product_of(ea, eb, ht->ev[0] + (uint64_t)hm * evl, evl)) {
            continue;
        }
        return hm;
    }
    return 0;
}

/* returns the index of the product of a and b in ht, inserting it if
 * needed; the caller has to ensure that ht has enough space. It is in the
 * innermost loop of the generation of the matrix rows, so it is always
 * inlined. */
static inline __attribute__((always_inline)) hi_t insert_multiplied_in_hash_table(
    const val_t h,
    const exp_t * const ea,
    const exp_t * const eb,
    ht_t *ht
    )
{
    hl_t i;
    hi_t k;
    len_t j;

    const len_t evl = ht->evl;
    const hl_t hsz  = ht->hsz;
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod  = (hi_t)(hsz - 1);

    k = h;
    for (i = 0; i < hsz; ++i) {
        k = (hi_t)((k+i) & mod);
        const hi_t hs = ht->hmap[k];
        if (!hs) {
            break;
        }
        if ((hs ^ h) & ~mod) {
            continue;
        }
        const hi_t hm = hs & mod;
        if (!is_product_of(ea, eb, ht->ev[0] + (uint64_t)hm * evl, evl)) {
            continue;
        }
        return hm;
    }

    /* add element to hash table */
    const hi_t pos  = (hi_t)ht->eld;
    ht->hmap[k]     = (h & ~mod) | pos;
    exp_t *n        = ht->ev[pos];
    for (j = 0; j < evl; ++j) {
        n[j]  = (exp_t)(ea[j] + eb[j]);
    }
    hd_t *d = ht->hd + pos;
    d->sdm  =   generate_short_divmask(n, ht);
    d->deg  =   n[0];
    d->deg  +=  ht->ebl > 0 ? n[ht->ebl] : 0;
    d->val  =   h;
    ht->eld++;

    return pos;
}

/* distance in terms for prefetching when looking up the multiplied
 * terms of a polynomial in a hash table: the basis data of term l + 3d,
 * the hash map slot of term l + 2d and the exponent vector of the first
 * probed entry of term l + d are prefetched while
 * handling term l, so that the loads of each stage hit the cache */
#define MUL_PF_DIST 4

/* number of multiplied terms whose hashes are computed before the terms are
 * looked up or inserted: the loads of the hash map slots of a chunk are
 * then independent and the lookups find the slots in the cache, instead of
 * one dependent load chain per term */
#define MUL_TERM_CHUNK 16

static inline void prefetch_multiplied_terms(
    const val_t h1,
    const hm_t * const b,
    const len_t l,
    const len_t len,
    const hd_t * const hd1,
    const ht_t * const ht
    )
{
    const hi_t mod = (hi_t)(ht->hsz - 1);
    if (l + 3*MUL_PF_DIST < len) {
        __builtin_prefetch(hd1 + b[l + 3*MUL_PF_DIST]);
    }
    if (l + 2*MUL_PF_DIST < len) {
        __builtin_prefetch(ht->hmap
                + ((h1 + hd1[b[l + 2*MUL_PF_DIST]].val) & mod));
    }
    if (l + MUL_PF_DIST < len) {
        const hi_t hm = ht->hmap[(h1 + hd1[b[l + MUL_PF_DIST]].val) & mod] & mod;
        __builtin_prefetch(ht->ev[0] + (uint64_t)hm * ht->evl);
    }
}

static inline void insert_multiplied_poly_in_hash_table(
    hm_t *row,
    const val_t h1,
    const exp_t * const ea,
    const hm_t * const b,
    const ht_t * const ht1,
    ht_t *ht2
    )
{
    len_t l;

    const len_t len = b[LENGTH]+OFFSET;

    exp_t * const *ev1      = ht1->ev;
    const hd_t * const hd1  = ht1->hd;

    l = OFFSET;

#if PARALLEL_HASHING
    len_t j;
    exp_t *n;
    const len_t evl = ht1->evl;
    exp_t **ev2     = ht2->ev;
    for (; l < len; ++l) {
        const exp_t * const eb = ev1[b[l]];

        check_product_degree(ea, eb, ht1);
        n = ev2[ht2->eld];
        for (j = 0; j < evl; ++j) {
            n[j]  = (exp_t)(ea[j] + eb[j]);
        }

        const val_t h   = h1 + hd1[b[l]].val;
        row[l] = check_insert_in_hash_table(n, h, ht2);
    }
#else
    /* the exponent vectors are stored in one block */
    const exp_t * const eb  = ev1[0];
    const len_t evl1        = ht1->evl;
    const deg_t dm          = ea[0] + (ht1->ebl > 0 ? ea[ht1->ebl] : 0);
    const hi_t mod2         = (hi_t)(ht2->hsz - 1);
    val_t hbuf[MUL_TERM_CHUNK];
    len_t base;
    for (base = l; base < len; base += MUL_TERM_CHUNK) {
        const len_t end = base + MUL_TERM_CHUNK < len
            ? base + MUL_TERM_CHUNK : len;
        for (l = base; l < end; ++l) {
            hbuf[l - base]  = h1 + hd1[b[l]].val;
            __builtin_prefetch(ht2->hmap + (hbuf[l - base] & mod2));
        }
        for (l = base; l < end; ++l) {
            check_product_total(dm, hd1[b[l]].deg, ea,
                    eb + (uint64_t)b[l] * evl1, ht1);
            row[l] = insert_multiplied_in_hash_table(hbuf[l - base], ea,
                    eb + (uint64_t)b[l] * evl1, ht2);
        }
    }
#endif
}

/* as insert_multiplied_poly_in_hash_table(), the terms are added to the
 * columns of the current matrix in ht2->cl */
static void insert_multiplied_poly_in_hash_table_columns(
    hm_t *row,
    const val_t h1,
    const exp_t * const ea,
    const hm_t * const b,
    const ht_t * const ht1,
    ht_t *ht2
    )
{
    len_t l;

    const len_t len         = b[LENGTH]+OFFSET;
    const hd_t * const hd1  = ht1->hd;
    /* the exponent vectors are stored in one block */
    const exp_t * const eb  = ht1->ev[0];
    const len_t evl1        = ht1->evl;
    const deg_t dm          = ea[0] + (ht1->ebl > 0 ? ea[ht1->ebl] : 0);

    while (ht2->clsz - ht2->cld < b[LENGTH]) {
        ht2->clsz *= 2;
        ht2->cl = realloc(ht2->cl, (unsigned long)ht2->clsz * sizeof(hi_t));
    }
    hl_t cld = ht2->cld;
    const hi_t mod2 = (hi_t)(ht2->hsz - 1);
    const len_t mv  = ht1 == ht2 ? multiplier_variable(ea, ht2) : 0;
    val_t hbuf[MUL_TERM_CHUNK];
    len_t base;
    for (base = OFFSET; base < len; base += MUL_TERM_CHUNK) {
        const len_t end = base + MUL_TERM_CHUNK < len
            ? base + MUL_TERM_CHUNK : len;
        for (l = base; l < end; ++l) {
            hbuf[l - base]  = h1 + hd1[b[l]].val;
            __builtin_prefetch(ht2->hmap + (hbuf[l - base] & mod2));
        }
        for (l = base; l < end; ++l) {
            hi_t m = mv > 0 ? mvt_lookup(ht2, b[l], mv) : 0;
            if (m == 0) {
                check_product_total(dm, hd1[b[l]].deg, ea,
                        eb + (uint64_t)b[l] * evl1, ht1);
                m = insert_multiplied_in_hash_table(hbuf[l - base],
                        ea, eb + (uint64_t)b[l] * evl1, ht2);
                if (mv > 0) {
                    mvt_store(ht2, b[l], mv, m);
                }
            }
            row[l] = m;
            if (ht2->hd[m].idx == 0) {
                ht2->hd[m].idx  = 1;
                ht2->cl[cld++]  = m;
            }
        }
    }
    ht2->cld = cld;
}

static inline void reinsert_in_hash_table(
    hm_t *row,
    exp_t * const *oev,
    ht_t *ht
    )
{
    hl_t i;
    hi_t k, pos;
    len_t j, l;
    exp_t *e;
    hd_t *d;
    val_t h;

    const len_t len = row[LENGTH]+OFFSET;
    const len_t evl = ht->evl;
    const hi_t hsz  = ht->hsz;
    /* ht->hsz <= 2^32 => mod is always uint32_t */
    const hi_t mod  = (hi_t)(hsz - 1);
    l = OFFSET;
letsgo:
    for (; l < len; ++l) {
        const exp_t * const n = oev[row[l]];
        /* generate hash value */
        h = 0;
        for (j = 0; j < evl; ++j) {
            h +=  ht->rn[j] * n[j];
        }
        k = h;
        i = 0;
restart:
        for (; i < hsz; ++i) {
            k = (hi_t)(k+i) & mod;
            const hi_t hs  = ht->hmap[k];
            if (!hs) {
                break;
            }
            if ((hs ^ h) & ~mod) {
                continue;
            }
            const hi_t hm = hs & mod;
            const exp_t * const ehm = ht->ev[hm];
            for (j = 0; j < evl-1; j += 2) {
                if (n[j] != ehm[j] || n[j+1] != ehm[j+1]) {
                    i++;
                    goto restart;
                }
            }
            if (n[evl-1] != ehm[evl-1]) {
                i++;
                goto restart;
            }
            row[l] = hm;
            l++;
            goto letsgo;
        }

        /* add element to hash table */
        pos = (hi_t)ht->eld;
        ht->hmap[k] = (h & ~mod) | pos;
        e = ht->ev[ht->eld];
        d = ht->hd + ht->eld;
        memcpy(e, n, (unsigned long)evl * sizeof(exp_t));
        d->sdm  =   generate_short_divmask(e, ht);
        d->deg  =   e[0];
        d->deg  +=  ht->ebl > 0 ? e[ht->ebl] : 0;
        d->val  =   h;

        ht->eld++;
        row[l] =  pos;
    }
}

void reset_hash_table_indices(
        ht_t *ht,
        const hi_t * const hcm,
        const len_t len
        )
{
    for (len_t i = 0; i < len; ++i) {
        ht->hd[hcm[i]].idx = 0;
    }
}

static void reset_hash_table(
    ht_t *ht,
    bs_t *bs,
    ps_t *psl,
    md_t *st
    )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    len_t i;
    hi_t k;
    exp_t *e;

    spair_t *ps = psl->p;
    exp_t **oev  = ht->ev;

    const len_t evl = ht->evl;
    const hl_t esz  = ht->esz;
    const bl_t bld  = bs->ld;
    const len_t pld = psl->ld;

    ht->ev  = calloc(esz, sizeof(exp_t *));
    if (ht->ev == NULL) {
        fprintf(ERRSTREAM, "Computation needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "cannot reset ht->ev, esz = %lu\n", (unsigned long)esz);
        fprintf(ERRSTREAM, "segmentation fault will follow.\n");
    }
    exp_t *tmp  = (exp_t *)malloc(
            (unsigned long)evl * esz * sizeof(exp_t));
    if (tmp == NULL) {
        fprintf(ERRSTREAM, "Computation needs too much memory on this machine,\n");
        fprintf(ERRSTREAM, "resetting table failed, esz = %lu\n", (unsigned long)esz);
        fprintf(ERRSTREAM, "segmentation fault will follow.\n");
    }
    for (k = 0; k < esz; ++k) {
        ht->ev[k]  = tmp + k*evl;
    }
    ht->eld = 1;
    ht->bvl = 0;
    memset(ht->hmap, 0, ht->hsz * sizeof(hi_t));
    memset(ht->hd, 0, esz * sizeof(hd_t));

    /* reinsert known elements */
    for (i = 0; i < bld; ++i) {
      if (bs->red[i] < 2) {
        reinsert_in_hash_table(bs->hm[i], oev, ht);
      }
    }
    for (i = 0; i < pld; ++i) {
        if (ps[i].lcm == 0) {
            continue;
        }
        e = oev[ps[i].lcm];
#if PARALLEL_HASHING
        ps[i].lcm = check_insert_in_hash_table(e, 0, ht);
#else
        ps[i].lcm = insert_in_hash_table(e, ht);
#endif
    }
    /* note: all memory is allocated as a big block, so it is
     *       enough to free oev[0].       */
    free(oev[0]);
    free(oev);

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->rht_ctime  +=  ct1 - ct0;
    st->rht_rtime  +=  rt1 - rt0;
}

/* computes lcm of a and b from ht1 and inserts it in ht2 */
static inline hi_t get_lcm(
    const hi_t a,
    const hi_t b,
    const ht_t *ht1,
    ht_t *ht2
    )
{
    len_t i;

    /* exponents of basis elements, thus from basis hash table */
    const exp_t * const ea = ht1->ev[a];
    const exp_t * const eb = ht1->ev[b];
    exp_t etmp[ht1->evl];
    const len_t evl = ht1->evl;
    const len_t ebl = ht1->ebl;

    /* set degree(s), if ebl == 0, i.e. we do not have an elimination block
     * order then the second for loop is just not executed and the third one
     * computes correctly the full degree of the lcm. */
    for (i = 1; i < evl; ++i) {
        etmp[i]  = ea[i] < eb[i] ? eb[i] : ea[i];
    }
    /* reset degree entries */
    etmp[0]   = 0;
    etmp[ebl] = 0;
    for (i = 1; i < ebl; ++i) {
        etmp[0]  += etmp[i];
    }
    for (i = ebl+1; i < evl; ++i) {
        etmp[ebl] += etmp[i];
    }
    /* printf("lcm -> ");
     * for (int ii = 0; ii < evl; ++ii) {
     *     printf("%d ", etmp[ii]);
     * }
     * printf("\n"); */
#if PARALLEL_HASHING
    return check_insert_in_hash_table(etmp, 0, ht2);
#else
    return insert_in_hash_table(etmp, ht2);
#endif
}

static inline hm_t *poly_to_matrix_row(
    ht_t *sht,
    const ht_t *bht,
    const hm_t *poly
    )
{
  hm_t *row = (hm_t *)malloc((unsigned long)(poly[LENGTH]+OFFSET) * sizeof(hm_t));
  row[COEFFS]   = poly[COEFFS];
  row[PRELOOP]  = poly[PRELOOP];
  row[LENGTH]   = poly[LENGTH];
  /* hash table product insertions appear only here:
   * we check for hash table enlargements first and then do the insertions
   * without further elargment checks there */
  while (sht->eld+poly[LENGTH] >= sht->esz) {
    enlarge_hash_table(sht);
  }
  insert_poly_in_hash_table(row, poly, bht, sht);

  return row;
}
/* Boolean ring: e is the exponent vector of the product of the
 * squarefree monomials with exponents em and eb having a common
 * variable, using x^2 = x for all variables x */
static inline void boolean_product(
    exp_t *e,
    const exp_t * const em,
    const exp_t * const eb,
    const ht_t * const ht
    )
{
    len_t j;
    const len_t evl = ht->evl;
    const len_t ebl = ht->ebl;

    for (j = 0; j < evl; ++j) {
        e[j] = em[j] | eb[j];
    }
    e[0] = 0;
    for (j = 1; j < ebl; ++j) {
        e[0] += e[j];
    }
    if (ebl > 0) {
        e[ebl] = 0;
        for (j = ebl+1; j < evl; ++j) {
            e[ebl] += e[j];
        }
    } else {
        for (j = 1; j < evl; ++j) {
            e[0] += e[j];
        }
    }
}

/* data of the terms of a Boolean row, see boolean_multiplied_row() */
typedef struct {
    exp_t *vm;      /* all ones for the variables, 0 for the degree entries */
    val_t *h;       /* hash values of the terms */
    len_t *rep;     /* first appearance of equal terms */
    uint64_t *tab;  /* hash table for finding equal terms, an entry is
                     * stamp << 32 | (index + 1), entries with another
                     * stamp are empty, so tab need not be cleared */
    uint64_t *key;  /* keys of the terms if the masks of bht are used */
    uint32_t stamp; /* stamp of the current row in tab, nonzero */
    int8_t *ov;     /* has the term a common variable with the multiplier */
    exp_t *me;      /* exponent vectors of the terms missing in sht */
    val_t *mh;      /* hash values of the terms missing in sht */
    len_t tsz;      /* size of tab, a power of two */
} boolean_row_t;

/* Boolean ring: the product of the multiplier em with a squarefree
 * monomial b consists of the variables of em and those of b that are not
 * in em, the key of b. Thus two products are equal iff the keys are. The
 * following functions check whether the monomials a and b have the same
 * key, vm being all ones for the variables and 0 for the degree entries;
 * the chunks are handled as in is_product_of(). */
#if defined __SSE2__
static inline int boolean_same_key_8(
    const exp_t * const a,
    const exp_t * const b,
    const exp_t * const em,
    const exp_t * const vm
    )
{
    const __m128i m = _mm_loadu_si128((const __m128i *)em);
    const __m128i d = _mm_and_si128(_mm_xor_si128(
                _mm_andnot_si128(m, _mm_loadu_si128((const __m128i *)a)),
                _mm_andnot_si128(m, _mm_loadu_si128((const __m128i *)b))),
            _mm_loadu_si128((const __m128i *)vm));
    /* the bits of all lanes are 0 iff all bytes are */
    return _mm_movemask_epi8(_mm_cmpeq_epi8(d, _mm_setzero_si128())) == 0xFFFF;
}
#elif defined __aarch64__
static inline int boolean_same_key_8(
    const exp_t * const a,
    const exp_t * const b,
    const exp_t * const em,
    const exp_t * const vm
    )
{
#ifdef EXP32
    const uint32x4_t m = vld1q_u32(em);
    return vmaxvq_u32(vandq_u32(veorq_u32(vbicq_u32(vld1q_u32(a), m),
                    vbicq_u32(vld1q_u32(b), m)), vld1q_u32(vm))) == 0;
#else
    const uint16x8_t m = vld1q_u16(em);
    return vmaxvq_u16(vandq_u16(veorq_u16(vbicq_u16(vld1q_u16(a), m),
                    vbicq_u16(vld1q_u16(b), m)), vld1q_u16(vm))) == 0;
#endif
}
#endif

static inline int boolean_same_key(
    const exp_t * const a,
    const exp_t * const b,
    const exp_t * const em,
    const exp_t * const vm,
    const len_t evl
    )
{
    len_t j;

#if defined __SSE2__ || defined __aarch64__
    if (evl >= EXP_LANES) {
        const len_t t = evl - EXP_LANES;
        for (j = 0; j < t; j += EXP_LANES) {
            if (!boolean_same_key_8(a + j, b + j, em + j, vm + j)) {
                return 0;
            }
        }
        return boolean_same_key_8(a + t, b + t, em + t, vm + t);
    }
#endif
    for (j = 0; j < evl; ++j) {
        if (((a[j] & ~em[j]) ^ (b[j] & ~em[j])) & vm[j]) {
            return 0;
        }
    }
    return 1;
}

/* writes the exponent vector of term i of the product of em and poly to
 * e, see boolean_multiplied_row() */
static inline void boolean_term_exponents(
    exp_t *e,
    const len_t i,
    const int8_t ov,
    const exp_t * const em,
    const hm_t * const poly,
    const ht_t * const bht
    )
{
    len_t j;
    const len_t evl = bht->evl;
    const exp_t * const eb  = bht->ev[0] + (uint64_t)poly[OFFSET+i] * evl;
    if (ov) {
        boolean_product(e, em, eb, bht);
    } else {
        for (j = 0; j < evl; ++j) {
            e[j] = (exp_t)(em[j] + eb[j]);
        }
    }
}

/* Boolean ring: fills the variable masks of the monomials of ht which
 * are not handled yet, if the exponent vectors have at most 64 entries.
 * The masks only cache data of the exponent vectors, thus ht is changed
 * only there. */
static void update_boolean_masks(
    const ht_t * const cht
    )
{
    hl_t k;
    len_t j;
    ht_t *ht        = (ht_t *)cht;
    const len_t evl = ht->evl;
    const len_t ebl = ht->ebl;

    if (evl > 64) {
        return;
    }
    if (ht->bvsz < ht->esz) {
        ht->bvm   = (uint64_t *)realloc(ht->bvm,
                (uint64_t)ht->esz * sizeof(uint64_t));
        ht->bvsz  = ht->esz;
    }
    for (k = ht->bvl; k < ht->eld; ++k) {
        const exp_t * const e = ht->ev[0] + (uint64_t)k * evl;
        uint64_t m  = 0;
        for (j = 1; j < evl; ++j) {
            if (j != ebl && e[j] != 0) {
                m |= (uint64_t)1 << j;
            }
        }
        ht->bvm[k]  = m;
    }
    ht->bvl = ht->eld;
}

/* Boolean ring: writes the terms of the product of the monomial with
 * exponents em and hash value hm with poly to row, using x^2 = x for all
 * variables x. Equal terms cancel in pairs, the order of the remaining
 * terms is kept, so the lead term stays the first one if it does not
 * cancel. Terms already stored in sht are given by their index, the other
 * ones by 0, their exponent vectors and hash values are stored in br->me
 * and br->mh, their number in nm. Returns the length of the row.
 * The multiplier has only a few variables. A term without any of them
 * has the usual product, which is looked up as in
 * find_multiplied_in_hash_table(). For the other terms the hash value of
 * the product is the sum of the hash values of the factors minus the
 * hash values of the common variables, their exponent vectors are only
 * computed when needed. Two terms with the usual product are different,
 * so only the other terms are stored in a hash table for finding equal
 * terms. If bht has variable masks, the terms are squarefree, so two
 * products are equal iff the masks of the factors without the variables
 * of the multiplier, their keys, are equal. */
static len_t boolean_multiplied_row(
    hm_t *row,
    len_t *nm,
    boolean_row_t *br,
    const val_t hm,
    const exp_t * const em,
    const hm_t * const poly,
    const ht_t * const bht,
    const ht_t * const sht
    )
{
    len_t i, j, k, m, q;
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    const len_t len = poly[LENGTH];
    const exp_t * const evb = bht->ev[0];
    const hd_t * const hdb  = bht->hd;

    /* the variables of the multiplier and the hash values of the
     * variables of degree one */
    len_t tv[evl];
    val_t cr[evl];
    len_t nt  = 0;
    /* mask of the multiplier if bht has variable masks */
    const uint64_t * const bvm  = evl <= 64 ? bht->bvm : NULL;
    uint64_t mm = 0;
    for (j = 1; j < evl; ++j) {
        if (j != ebl && em[j] != 0) {
            tv[nt]  = j;
            cr[nt]  = bht->rn[j] + bht->rn[(ebl > 0 && j > ebl) ? ebl : 0];
            nt++;
            if (bvm != NULL) {
                mm  |=  (uint64_t)1 << j;
            }
        }
    }
    len_t nov = 0;
    for (i = 0; i < len; ++i) {
        /* prefetching as in prefetch_multiplied_terms() */
        if (i + MUL_PF_DIST < len) {
            __builtin_prefetch(hdb + poly[OFFSET+i+MUL_PF_DIST]);
            if (bvm != NULL) {
                __builtin_prefetch(bvm + poly[OFFSET+i+MUL_PF_DIST]);
            } else {
                __builtin_prefetch(evb + (uint64_t)poly[OFFSET+i+MUL_PF_DIST] * evl);
            }
        }
        /* the common variables are found without branches, they depend
         * on the terms and are hard to predict */
        val_t c = 0;
        int8_t o;
        if (bvm != NULL) {
            const uint64_t tm = bvm[poly[OFFSET+i]];
            for (q = 0; q < nt; ++q) {
                c += cr[q] & (val_t)-(val_t)((tm >> tv[q]) & 1);
            }
            o           = (tm & mm) != 0;
            br->key[i]  = tm & ~mm;
        } else {
            const exp_t * const eb  = evb + (uint64_t)poly[OFFSET+i] * evl;
            val_t b = 0;
            for (q = 0; q < nt; ++q) {
                const val_t v = eb[tv[q]] != 0;
                c += cr[q] & (val_t)-v;
                b |= v;
            }
            o = (int8_t)b;
        }
        br->h[i]  = hm + hdb[poly[OFFSET+i]].val - c;
        br->ov[i] = o;
        nov       += o;
    }
    /* rep[k] is the index of the k-th remaining term */
    len_t *rep  = br->rep;
    len_t n     = len;
    if (nov > 0) {
        /* tab stores the first appearance + 1 of the terms with a common
         * variable with the multiplier; rep[i] is the first appearance
         * of the terms equal to term i, the number of these terms modulo
         * 2 is stored in the highest bit of rep of the first appearance,
         * a term remains if this number is odd, then its first appearance
         * is kept */
        const len_t odd = (len_t)1 << 31;
        const len_t msk = br->tsz - 1;
        uint64_t *tab   = br->tab;
        const uint32_t stamp  = br->stamp;
        const uint64_t sb     = (uint64_t)stamp << 32;
#define BOOLEAN_EQUAL_TERMS(t, i) (bvm != NULL ? br->key[t] == br->key[i] \
        : (br->h[t] == br->h[i] && boolean_same_key( \
                evb + (uint64_t)poly[OFFSET+(t)] * evl, \
                evb + (uint64_t)poly[OFFSET+(i)] * evl, em, br->vm, evl)))
        for (i = 0; i < len; ++i) {
            rep[i]  = i | odd;
        }
        for (i = 0; i < len; ++i) {
            if (!br->ov[i]) {
                continue;
            }
            for (k = (len_t)br->h[i] & msk; ; k = (k+1) & msk) {
                if ((uint32_t)(tab[k] >> 32) != stamp) {
                    tab[k]  = sb | (i + 1);
                    break;
                }
                const len_t t = (len_t)tab[k] - 1;
                if (BOOLEAN_EQUAL_TERMS(t, i)) {
                    rep[t] ^= odd;
                    rep[i]  = t;
                    break;
                }
            }
        }
        /* the terms with the usual product, the first appearance of
         * equal terms is the smallest one */
        for (i = 0; i < len; ++i) {
            if (br->ov[i]) {
                continue;
            }
            for (k = (len_t)br->h[i] & msk; (uint32_t)(tab[k] >> 32) == stamp;
                    k = (k+1) & msk) {
                const len_t t = (len_t)tab[k] - 1;
                if (BOOLEAN_EQUAL_TERMS(t, i)) {
                    const len_t p = rep[t] & ~odd;
                    rep[p] ^= odd;
                    if (i < p) {
                        /* term i becomes the first appearance */
                        rep[i]  = (rep[p] & odd) | i;
                        rep[p]  = i;
                        tab[k]  = sb | (i + 1);
                    } else {
                        rep[i]  = p;
                    }
                    break;
                }
            }
        }
#undef BOOLEAN_EQUAL_TERMS
        /* a new stamp empties tab, it is cleared only if the stamps
         * wrap around */
        br->stamp++;
        if (br->stamp == 0) {
            memset(tab, 0, (uint64_t)br->tsz * sizeof(uint64_t));
            br->stamp = 1;
        }
        /* rep[i] is read before rep[n] with n <= i is written, the
         * remaining terms depend on the cancellations and are hard to
         * predict, so there are no branches */
        for (i = 0, n = 0; i < len; ++i) {
            const len_t r = rep[i];
            rep[n]  = i;
            n       += r == (i | odd);
        }
    } else {
        for (i = 0; i < len; ++i) {
            rep[i] = i;
        }
    }
    const hi_t mod  = (hi_t)(sht->hsz - 1);
    for (k = 0, m = 0; k < n; ++k) {
        if (k + 2*MUL_PF_DIST < n) {
            __builtin_prefetch(sht->hmap + (br->h[rep[k+2*MUL_PF_DIST]] & mod));
        }
        if (k + MUL_PF_DIST < n) {
            const hi_t hm = sht->hmap[br->h[rep[k+MUL_PF_DIST]] & mod] & mod;
            __builtin_prefetch(sht->ev[0] + (uint64_t)hm * evl);
        }
        i = rep[k];
        hi_t p  = 0;
        if (br->ov[i]) {
            exp_t *ei = br->me + (uint64_t)m * evl;
            boolean_term_exponents(ei, i, 1, em, poly, bht);
            if (!is_contained_in_hash_table(ei, sht, br->h[i], &p)) {
                p = 0;
            }
        } else {
            const exp_t * const eb  = evb + (uint64_t)poly[OFFSET+i] * evl;
            p = find_multiplied_in_hash_table(br->h[i], em, eb, sht);
            if (p == 0) {
                boolean_term_exponents(br->me + (uint64_t)m * evl, i, 0,
                        em, poly, bht);
            }
        }
        row[OFFSET+k] = p;
        if (p == 0) {
            br->mh[m++] = br->h[i];
        }
    }
    row[LENGTH]   = n;
    row[PRELOOP]  = n % UNROLL;
    *nm           = m;
    return n;
}

/* Boolean ring: generates the matrix rows rows[i] = em[i] * polys[i] for
 * 0 <= i < nr as multiplied_polys_to_matrix_rows() does, using x^2 = x
 * for all variables x, equal terms cancel in pairs. The terms of the rows
 * are computed and looked up in sht in parallel, the missing ones are
 * then inserted in the order of the rows and their terms, so sht and the
 * rows are the same as when handling one row after the other. */
static void boolean_multiplied_polys_to_matrix_rows(
    hm_t **rows,
    const len_t nr,
    const val_t * const hs,
    const exp_t * const ems,
    hm_t * const * const polys,
    ht_t *sht,
    const ht_t * const bht,
    const int32_t nthrds
    )
{
    len_t i, l;

    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;

    update_boolean_masks(bht);

    exp_t vm[evl];
    for (l = 0; l < evl; ++l) {
        vm[l] = (l != 0 && l != ebl) ? (exp_t)~(exp_t)0 : 0;
    }

    len_t mlen  = 0;
    for (i = 0; i < nr; ++i) {
        const hm_t *poly  = polys[i];
        rows[i] = (hm_t *)malloc((uint64_t)(poly[LENGTH]+OFFSET) * sizeof(hm_t));
        rows[i][COEFFS]   = poly[COEFFS];
        mlen  = mlen > poly[LENGTH] ? mlen : poly[LENGTH];
    }
    len_t tsz = 1;
    while (tsz < 2 * mlen) {
        tsz *= 2;
    }
    /* exponent vectors and hash values of the terms missing in sht */
    exp_t **mev = (exp_t **)calloc((uint64_t)nr, sizeof(exp_t *));
    val_t **mh  = (val_t **)calloc((uint64_t)nr, sizeof(val_t *));
    len_t *nmiss  = (len_t *)calloc((uint64_t)nr, sizeof(len_t));

    /* sht might be (nearly) empty, so we handle the rows in chunks of
     * increasing size, see multiplied_polys_to_matrix_rows() */
    len_t lo  = 0;
    len_t csz = 4;
    while (lo < nr) {
        const len_t hi  = nr - lo > csz ? lo + csz : nr;
#pragma omp parallel num_threads(nthrds) private(i) if (hi - lo > 8)
        {
        boolean_row_t br;
        br.h    = (val_t *)malloc((uint64_t)mlen * sizeof(val_t));
        br.rep  = (len_t *)malloc((uint64_t)mlen * sizeof(len_t));
        br.tab  = (uint64_t *)calloc((uint64_t)tsz, sizeof(uint64_t));
        br.key  = (uint64_t *)malloc((uint64_t)mlen * sizeof(uint64_t));
        br.stamp  = 1;
        br.ov   = (int8_t *)malloc((uint64_t)mlen * sizeof(int8_t));
        br.me   = (exp_t *)malloc((uint64_t)mlen * evl * sizeof(exp_t));
        br.mh   = (val_t *)malloc((uint64_t)mlen * sizeof(val_t));
        br.tsz  = tsz;
        br.vm   = vm;
#pragma omp for schedule(dynamic, 4)
        for (i = lo; i < hi; ++i) {
            len_t m = 0;
            boolean_multiplied_row(rows[i], &m, &br, hs[i],
                    ems + (uint64_t)i * evl, polys[i], bht, sht);
            nmiss[i]  = m;
            if (m > 0) {
                mev[i]  = (exp_t *)malloc((uint64_t)m * evl * sizeof(exp_t));
                mh[i]   = (val_t *)malloc((uint64_t)m * sizeof(val_t));
                memcpy(mev[i], br.me, (uint64_t)m * evl * sizeof(exp_t));
                memcpy(mh[i], br.mh, (uint64_t)m * sizeof(val_t));
            }
        }
        free(br.h);
        free(br.rep);
        free(br.tab);
        free(br.key);
        free(br.ov);
        free(br.me);
        free(br.mh);
        }
        uint64_t nm = 0;
        for (i = lo; i < hi; ++i) {
            nm  +=  nmiss[i];
        }
        while (sht->eld + nm >= sht->esz) {
            enlarge_hash_table(sht);
        }
        for (i = lo; i < hi; ++i) {
            if (nmiss[i] == 0) {
                continue;
            }
            hm_t *row       = rows[i];
            const len_t len = row[LENGTH] + OFFSET;
            len_t m         = 0;
            for (l = OFFSET; l < len; ++l) {
                if (row[l] == 0) {
                    const exp_t * const em = mev[i] + (uint64_t)m * evl;
                    hi_t k  = 0;
                    row[l]  = is_contained_in_hash_table(em, sht, mh[i][m], &k) ?
                        k : (hm_t)add_to_hash_table(em, mh[i][m], k, sht);
                    m++;
                }
            }
            free(mev[i]);
            free(mh[i]);
        }
        lo  = hi;
        csz = 2 * csz;
    }
    free(mev);
    free(mh);
    free(nmiss);
}

/* the hash table the rows of the matrix of a round of F4 are inserted in:
 * the basis hash table if it collects the columns, else md->ht */
static inline ht_t *round_hash_table(
    const bs_t * const bs,
    const md_t * const md
    )
{
    return bs->ht->cl != NULL ? bs->ht : md->ht;
}

/* the matrices of the rounds of F4 get their columns from ht: the terms of
 * their rows are inserted in ht and kept there for later rounds, the
 * columns of the current matrix are collected in ht->cl */
static void start_matrix_columns(
    ht_t *ht
    )
{
    ht->clsz  = 1024;
    ht->cl    = (hi_t *)malloc((unsigned long)ht->clsz * sizeof(hi_t));
    ht->cld   = 0;
}

static void reset_matrix_columns(
    ht_t *ht
    );

static void stop_matrix_columns(
    ht_t *ht
    )
{
    /* a round may stop early, e.g. for a bad prime */
    reset_matrix_columns(ht);
    free(ht->cl);
    ht->cl    = NULL;
    ht->cld   = 0;
    ht->clsz  = 0;
}

/* resets the idx of the columns of the current matrix, ht has no columns
 * afterwards */
static void reset_matrix_columns(
    ht_t *ht
    )
{
    hl_t i;
    for (i = 0; i < ht->cld; ++i) {
        ht->hd[ht->cl[i]].idx = 0;
    }
    ht->cld = 0;
}

/* adds the terms of rows[0], ..., rows[nr-1] that are no columns of the
 * current matrix yet to ht->cl and sets their idx to 1 */
static void add_matrix_columns(
    ht_t *ht,
    hm_t * const * const rows,
    const len_t nr,
    const int32_t nthrds
    )
{
    len_t i, l;

    if (ht->cl == NULL) {
        return;
    }
    hd_t *hd  = ht->hd;
    hl_t cld  = ht->cld;
    uint64_t nt = 0;
    for (i = 0; i < nr; ++i) {
        nt += rows[i][LENGTH];
    }
    /* many terms: the threads mark the new columns, each one collects
     * its own, the columns are sorted later */
    if (nthrds > 1 && nt >= ((uint64_t)1 << 24)) {
        hi_t **tc   = (hi_t **)calloc((uint64_t)nthrds, sizeof(hi_t *));
        hl_t *tn    = (hl_t *)calloc((uint64_t)nthrds, sizeof(hl_t));
#pragma omp parallel num_threads(nthrds) private(i, l)
        {
        const int tid = omp_get_thread_num();
        hl_t sz = 1024, n = 0;
        hi_t *c = (hi_t *)malloc((uint64_t)sz * sizeof(hi_t));
#pragma omp for schedule(dynamic, 16)
        for (i = 0; i < nr; ++i) {
            const hm_t * const row  = rows[i];
            const len_t len         = row[LENGTH] + OFFSET;
            for (l = OFFSET; l < len; ++l) {
                const hi_t m = row[l];
                if (__atomic_load_n(&hd[m].idx, __ATOMIC_RELAXED) == 0
                        && __sync_bool_compare_and_swap(&hd[m].idx, 0, 1)) {
                    if (n == sz) {
                        sz *= 2;
                        c = realloc(c, (uint64_t)sz * sizeof(hi_t));
                    }
                    c[n++] = m;
                }
            }
        }
        tc[tid] = c;
        tn[tid] = n;
        }
        hl_t add = 0;
        for (i = 0; i < (len_t)nthrds; ++i) {
            add += tn[i];
        }
        while (ht->clsz - cld < add) {
            ht->clsz *= 2;
        }
        ht->cl  = realloc(ht->cl, (unsigned long)ht->clsz * sizeof(hi_t));
        for (i = 0; i < (len_t)nthrds; ++i) {
            memcpy(ht->cl + cld, tc[i], (uint64_t)tn[i] * sizeof(hi_t));
            cld += tn[i];
            free(tc[i]);
        }
        free(tc);
        free(tn);
        ht->cld = cld;
        return;
    }
    for (i = 0; i < nr; ++i) {
        const hm_t * const row  = rows[i];
        const len_t len         = row[LENGTH] + OFFSET;
        if (ht->clsz - cld < row[LENGTH]) {
            while (ht->clsz - cld < row[LENGTH]) {
                ht->clsz *= 2;
            }
            ht->cl  = realloc(ht->cl, (unsigned long)ht->clsz * sizeof(hi_t));
        }
        for (l = OFFSET; l < len; ++l) {
            const hi_t m = row[l];
            if (hd[m].idx == 0) {
                hd[m].idx     = 1;
                ht->cl[cld++] = m;
            }
        }
    }
    ht->cld = cld;
}

static inline hm_t *multiplied_poly_to_matrix_row(
    ht_t *sht,
    const ht_t *bht,
    const val_t hm,
    const exp_t * const em,
    const hm_t *poly
    )
{
  if (bht->boolean) {
    hm_t *row = NULL;
    hm_t *p   = (hm_t *)poly;
    boolean_multiplied_polys_to_matrix_rows(&row, 1, &hm, em, &p, sht, bht, 1);
    return row;
  }
  hm_t *row = (hm_t *)malloc((uint64_t)(poly[LENGTH]+OFFSET) * sizeof(hm_t));
  row[COEFFS]   = poly[COEFFS];
  row[PRELOOP]  = poly[PRELOOP];
  row[LENGTH]   = poly[LENGTH];
  /* hash table product insertions appear only here:
   * we check for hash table enlargements first and then do the insertions
   * without further elargment checks there */
  while (sht->eld+poly[LENGTH] >= sht->esz) {
    enlarge_hash_table(sht);
  }
  if (sht->cl != NULL) {
      insert_multiplied_poly_in_hash_table_columns(row, hm, em, poly, bht, sht);
  } else {
      insert_multiplied_poly_in_hash_table(row, hm, em, poly, bht, sht);
  }

  return row;
}

/* Generates the matrix rows rows[i] = em[i] * polys[i] for 0 <= i < nr,
 * where em[i] is stored at ems + i * evl and has hash value hs[i]. The
 * terms of polys[i] are given w.r.t. bht, the terms of the rows are
 * inserted in sht.
 * Nearly all terms of the rows are already stored in sht, so we first
 * look them up in parallel without changing sht. Afterwards we insert
 * the missing terms sequentially, in the order of the rows and their
 * terms. Thus sht and the rows are exactly the same as if we had
 * inserted the rows one after the other. */
/* Inserts the terms of the multiplied rows which are not yet in sht
 * (marked by 0 in rows, nmiss[i] of them in row i, nm in total) in
 * parallel. The same monomial may be missing in several rows, so we
 * first determine for each missing term its first occurrence (in the
 * order of the rows and their terms) via a temporary concurrent hash
 * table. The first occurrences then get consecutive positions in sht,
 * so sht has the same entries as after inserting the terms one after
 * the other, only the slots in sht->hmap may differ. sht must have
 * space for nm further entries. */
static void insert_missing_multiplied_terms(
    hm_t **rows,
    const len_t nr,
    const val_t * const hs,
    const exp_t * const ems,
    hm_t * const * const polys,
    const len_t * const nmiss,
    const uint64_t nm,
    ht_t *sht,
    const ht_t * const bht,
    const int32_t nthrds
    )
{
    len_t i, l, j;

    const len_t evl = bht->evl;
    const hd_t * const hdb    = bht->hd;
    exp_t * const * const evb = bht->ev;

    /* start of the missing terms of each row */
    uint64_t *off = (uint64_t *)malloc((uint64_t)(nr+1) * sizeof(uint64_t));
    off[0] = 0;
    for (i = 0; i < nr; ++i) {
        off[i+1] = off[i] + nmiss[i];
    }
    exp_t *tev    = (exp_t *)malloc(nm * evl * sizeof(exp_t));
    val_t *th     = (val_t *)malloc(nm * sizeof(val_t));
    uint64_t *rep = (uint64_t *)malloc(nm * sizeof(uint64_t));
    hi_t *pos     = (hi_t *)malloc(nm * sizeof(hi_t));
    uint64_t tsz  = 1;
    while (tsz < 2*nm) {
        tsz *= 2;
    }
    const uint64_t tmod = tsz - 1;
    /* slots store the first occurrence + 1 of a monomial, 0 if empty */
    uint64_t *tab = (uint64_t *)calloc(tsz, sizeof(uint64_t));

#pragma omp parallel for num_threads(nthrds) private(i, l, j) \
    schedule(dynamic, 4)
    for (i = 0; i < nr; ++i) {
        const hm_t * const poly   = polys[i];
        const hm_t * const row    = rows[i];
        const exp_t * const em    = ems + (uint64_t)i * evl;
        const len_t len           = poly[LENGTH] + OFFSET;
        uint64_t q                = off[i];
        for (l = OFFSET; l < len; ++l) {
            if (row[l] != 0) {
                continue;
            }
            exp_t *e  = tev + q * evl;
            const exp_t * const eb = evb[poly[l]];
            for (j = 0; j < evl; ++j) {
                e[j] = (exp_t)(em[j] + eb[j]);
            }
            const val_t h = hs[i] + hdb[poly[l]].val;
            th[q]         = h;
            uint64_t k    = h & tmod;
            while (1) {
                uint64_t t = __atomic_load_n(tab+k, __ATOMIC_ACQUIRE);
                if (t == 0) {
                    if (__sync_bool_compare_and_swap(tab+k, 0, q+1)) {
                        break;
                    }
                    continue;
                }
                if (th[t-1] == h && memcmp(tev + (t-1) * evl, e,
                            (unsigned long)evl * sizeof(exp_t)) == 0) {
                    /* keep the first occurrence */
                    while (t > q+1
                            && !__sync_bool_compare_and_swap(tab+k, t, q+1)) {
                        t = __atomic_load_n(tab+k, __ATOMIC_ACQUIRE);
                    }
                    break;
                }
                k = (k+1) & tmod;
            }
            q++;
        }
    }
    /* find the first occurrence of each missing term */
#pragma omp parallel for num_threads(nthrds) private(j)
    for (uint64_t q = 0; q < nm; ++q) {
        const exp_t * const e = tev + q * evl;
        uint64_t k            = th[q] & tmod;
        while (1) {
            const uint64_t t = tab[k];
            if (th[t-1] == th[q] && memcmp(tev + (t-1) * evl, e,
                        (unsigned long)evl * sizeof(exp_t)) == 0) {
                rep[q] = t-1;
                break;
            }
            k = (k+1) & tmod;
        }
    }
    hl_t eld = sht->eld;
    for (uint64_t q = 0; q < nm; ++q) {
        if (rep[q] == q) {
            pos[q] = (hi_t)eld++;
        }
    }
    /* add the new monomials to sht and write the rows */
    const hi_t mod = (hi_t)(sht->hsz - 1);
#pragma omp parallel for num_threads(nthrds) private(i, l, j) \
    schedule(dynamic, 4)
    for (i = 0; i < nr; ++i) {
        hm_t *row       = rows[i];
        const len_t len = row[LENGTH] + OFFSET;
        uint64_t q      = off[i];
        for (l = OFFSET; l < len; ++l) {
            if (row[l] != 0) {
                continue;
            }
            if (rep[q] == q) {
                const hi_t p  = pos[q];
                const val_t h = th[q];
                exp_t *e      = sht->ev[p];
                hd_t *d       = sht->hd + p;
                memcpy(e, tev + q * evl, (unsigned long)evl * sizeof(exp_t));
                d->sdm  =   generate_short_divmask(e, sht);
                d->deg  =   e[0];
                d->deg  +=  sht->ebl > 0 ? e[sht->ebl] : 0;
                d->val  =   h;
                hi_t k  = h;
                for (j = 0; ; ++j) {
                    k = (hi_t)((k+j) & mod);
                    if (sht->hmap[k] == 0
                            && __sync_bool_compare_and_swap(sht->hmap+k, 0, (h & ~mod) | p)) {
                        break;
                    }
                }
            }
            row[l] = pos[rep[q]];
            q++;
        }
    }
    sht->eld = eld;
    free(tab);
    free(pos);
    free(rep);
    free(th);
    free(tev);
    free(off);
}

static void multiplied_polys_to_matrix_rows(
    hm_t **rows,
    const len_t nr,
    const val_t * const hs,
    const exp_t * const ems,
    hm_t * const * const polys,
    ht_t *sht,
    const ht_t * const bht,
    const int32_t nthrds
    )
{
    len_t i, l;

    if (bht->boolean) {
        boolean_multiplied_polys_to_matrix_rows(rows, nr, hs, ems, polys,
                sht, bht, nthrds);
        return;
    }

    const len_t evl = bht->evl;
    /* sht may be bht, then enlarging sht moves the data of bht */
    const hd_t *hdb   = bht->hd;
    /* the exponent vectors are stored in one block */
    const exp_t *evb  = bht->ev[0];

    for (i = 0; i < nr; ++i) {
        const hm_t *poly  = polys[i];
        rows[i] = (hm_t *)malloc((uint64_t)(poly[LENGTH]+OFFSET) * sizeof(hm_t));
        rows[i][COEFFS]   = poly[COEFFS];
        rows[i][PRELOOP]  = poly[PRELOOP];
        rows[i][LENGTH]   = poly[LENGTH];
    }

    if (nthrds == 1) {
        for (i = 0; i < nr; ++i) {
            while (sht->eld + polys[i][LENGTH] >= sht->esz) {
                enlarge_hash_table(sht);
            }
            if (sht->cl != NULL) {
                insert_multiplied_poly_in_hash_table_columns(rows[i], hs[i],
                        ems + (uint64_t)i * evl, polys[i], bht, sht);
            } else {
                insert_multiplied_poly_in_hash_table(rows[i], hs[i],
                        ems + (uint64_t)i * evl, polys[i], bht, sht);
            }
        }
        return;
    }

    len_t *nmiss  = (len_t *)calloc((uint64_t)nr, sizeof(len_t));

    /* sht might be (nearly) empty, e.g. at the beginning of the pair
     * selection, then the lookups would fail. so we handle the rows in
     * chunks of increasing size: the first rows insert most of the terms
     * the later rows need. */
    len_t lo  = 0;
    len_t csz = 4;
    while (lo < nr) {
        const len_t hi  = nr - lo > csz ? lo + csz : nr;
#pragma omp parallel for num_threads(nthrds) \
        private(i, l) schedule(dynamic, 4) if (hi - lo > 8)
        for (i = lo; i < hi; ++i) {
            const hm_t * const poly   = polys[i];
            hm_t *row                 = rows[i];
            const exp_t * const em    = ems + (uint64_t)i * evl;
            const val_t h             = hs[i];
            const len_t len           = poly[LENGTH] + OFFSET;
            const deg_t dm            = em[0] + (bht->ebl > 0 ? em[bht->ebl] : 0);
            len_t ctr                 = 0;
            const hi_t mod2           = (hi_t)(sht->hsz - 1);
            val_t hbuf[MUL_TERM_CHUNK];
            len_t base;
            const len_t mv  = sht == bht ? multiplier_variable(em, sht) : 0;
            if (mv > 0) {
                for (l = OFFSET; l < len; ++l) {
                    const hi_t t  = poly[l];
                    hi_t r        = mvt_lookup(sht, t, mv);
                    if (r == 0) {
                        check_product_total(dm, hdb[t].deg, em,
                                evb + (uint64_t)t * evl, bht);
                        r = find_multiplied_in_hash_table(h + hdb[t].val,
                                em, evb + (uint64_t)t * evl, sht);
                        if (r != 0) {
                            mvt_store(sht, t, mv, r);
                        }
                    }
                    row[l]  = r;
                    ctr += (r == 0);
                }
                nmiss[i]  = ctr;
                continue;
            }
            for (base = OFFSET; base < len; base += MUL_TERM_CHUNK) {
                const len_t end = base + MUL_TERM_CHUNK < len
                    ? base + MUL_TERM_CHUNK : len;
                for (l = base; l < end; ++l) {
                    hbuf[l - base]  = h + hdb[poly[l]].val;
                    __builtin_prefetch(sht->hmap + (hbuf[l - base] & mod2));
                }
                for (l = base; l < end; ++l) {
                    check_product_total(dm, hdb[poly[l]].deg, em,
                            evb + (uint64_t)poly[l] * evl, bht);
                    row[l]  = find_multiplied_in_hash_table(hbuf[l - base],
                            em, evb + (uint64_t)poly[l] * evl, sht);
                    ctr += (row[l] == 0);
                }
            }
            nmiss[i]  = ctr;
        }

        uint64_t nm = 0;
        for (i = lo; i < hi; ++i) {
            nm  +=  nmiss[i];
        }
        while (sht->eld + nm >= sht->esz) {
            enlarge_hash_table(sht);
        }
        hdb = bht->hd;
        evb = bht->ev[0];
        if (nm > 4096) {
            insert_missing_multiplied_terms(rows+lo, hi-lo, hs+lo,
                    ems + (uint64_t)lo * evl, polys+lo, nmiss+lo, nm,
                    sht, bht, nthrds);
            lo  = hi;
            csz = 2 * csz;
            continue;
        }
        for (i = lo; i < hi; ++i) {
            if (nmiss[i] == 0) {
                continue;
            }
            const hm_t * const poly   = polys[i];
            hm_t *row                 = rows[i];
            const exp_t * const em    = ems + (uint64_t)i * evl;
            const val_t h             = hs[i];
            const len_t len           = poly[LENGTH] + OFFSET;
            for (l = OFFSET; l < len; ++l) {
                if (row[l] == 0) {
                    row[l]  = insert_multiplied_in_hash_table(
                            h + hdb[poly[l]].val, em,
                            evb + (uint64_t)poly[l] * evl, sht);
                }
            }
        }
        lo  = hi;
        csz = 2 * csz;
    }
    free(nmiss);
    add_matrix_columns(sht, rows, nr, nthrds);
}

/* The terms of the row to be reduced with the header row[], as in
 * multiplied_polys_to_matrix_rows(), but as columns: the product terms
 * are in the hash table of the columns, which only needs lookups. */
static hm_t *lazy_tbr_row(
    const mat_t * const mat,
    const hm_t * const head
    )
{
    const ht_t * const sht  = mat->lz_sht;
    const ht_t * const bht  = mat->lz_bht;
    const len_t evl         = bht->evl;
    const hd_t * const hdb  = bht->hd;
    const exp_t * const evb = bht->ev[0];
    const len_t k           = head[MULT];
    const hm_t * const poly = mat->lz_poly[k];
    const exp_t * const em  = mat->lz_em + (uint64_t)k * evl;
    const val_t h           = mat->lz_h[k];
    const len_t len         = poly[LENGTH] + OFFSET;
    hm_t *row = (hm_t *)malloc((uint64_t)len * sizeof(hm_t));
    memcpy(row, head, OFFSET * sizeof(hm_t));
    for (len_t l = OFFSET; l < len; ++l) {
        prefetch_multiplied_terms(h, poly, l, len, hdb, sht);
        row[l] = find_multiplied_in_hash_table(h + hdb[poly[l]].val,
                em, evb + (uint64_t)poly[l] * evl, sht);
    }
    const hd_t * const hds = sht->hd;
    for (len_t l = OFFSET; l < len; ++l) {
        if (l + 8 < len) {
            __builtin_prefetch(hds + row[l + 8]);
        }
        row[l] = hds[row[l]].idx;
    }
    return row;
}
