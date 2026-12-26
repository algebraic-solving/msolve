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


#include "data.h"

#include "../msolve/streams.h"

#ifdef HAVE_AVX2
#include <immintrin.h>
#endif

/* select_all_pairs() is unused at the moment */
#if 0
static void select_all_spairs(
        mat_t *mat,
        const bs_t * const bs,
        ps_t *psl,
        md_t *st,
        ht_t *sht,
        ht_t *bht,
        ht_t *tht
        )
{
    len_t i, j, k, l, nps, npd, nrr = 0, ntr = 0;
    hm_t *b;
    len_t load  = 0;
    hi_t lcm;
    len_t *gens;
    exp_t *elcm, *eb;
    exp_t etmp[bht->evl];

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    spair_t *ps     = psl->p;
    const len_t nv  = bht->nv;

    /* sort pair set */
    sort_r(ps, (unsigned long)psl->ld, sizeof(spair_t), spair_degree_cmp, bht);

    /* select pairs of this degree respecting maximal selection size mnsel */
    npd  = psl->ld;
    sort_r(ps, (unsigned long)npd, sizeof(spair_t), spair_cmp, bht);
    /* now do maximal selection if it applies */

    nps = psl->ld;

    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%3d  %6d %7d", 0, nps, psl->ld);
        fflush(VERBSTREAM);
    }
    /* statistics */
    st->num_pairsred  +=  nps;
    /* list for generators */
    gens  = (len_t *)malloc(2 * (unsigned long)nps * sizeof(len_t));
    /* preset matrix meta data */
    mat->rr       = (hm_t **)malloc(2 * (unsigned long)nps * sizeof(hm_t *));
    hm_t **rrows  = mat->rr;
    mat->tr       = (hm_t **)malloc(2 * (unsigned long)nps * sizeof(hm_t *));
    hm_t **trows  = mat->tr;
    mat->sz = 2 * nps;
    mat->nc = mat->ncl = mat->ncr = 0;
    mat->nr = 0;

    int ctr = 0;


    i = 0;

    while (i < nps) {
        /* ncols initially counts number of different lcms */
        mat->nc++;
        load  = 0;
        lcm   = ps[i].lcm;
        j = i;

        while (j < nps && ps[j].lcm == lcm) {
            gens[load++] = ps[j].gen1;
            gens[load++] = ps[j].gen2;
            ++j;
        }
        /* sort gens set */
        qsort(gens, (unsigned long)load, sizeof(len_t), gens_cmp);

        len_t prev  = -1;

        /* first element with given lcm goes into reducer part of matrix,
         * all remaining ones go to to be reduced part */
        prev  = gens[0];
        /* printf("prev %u / %u\n", prev, bs->ld); */
        /* ev might change when enlarging the hash table during insertion of a new
            * row in the matrix, thus we have to reset elcm inside the for loop */
        elcm  = bht->ev[lcm];
        b     = bs->hm[prev];
        eb    = bht->ev[b[OFFSET]];
        for (l = 0; l <= nv; ++l) {
            etmp[l]   =   (exp_t)(elcm[l] - eb[l]);
        }
        const hi_t h    = bht->hd[lcm].val - bht->hd[b[OFFSET]].val;
        /* note that we use index mat->nc and not mat->nr since for each new
         * lcm we add exactly one row to mat->rr */
        rrows[nrr]  = multiplied_poly_to_matrix_row(sht, bht, h, etmp, b);
        /* track trace information ? */
        if (tht != NULL) {
           rrows[nrr][BINDEX]  = prev;
            if (tht->eld >= tht->esz-1) {
                enlarge_hash_table(tht);
            }
            rrows[nrr][MULT]    = insert_in_hash_table(etmp, tht);
        }

        /* mark lcm column as lead term column */
        sht->hd[rrows[nrr++][OFFSET]].idx = 2;
        /* still we have to increase the number of rows */
        mat->nr++;
        for (k = 1; k < load; ++k) {
            /* check sorted list for doubles */
            if (gens[k] ==  prev) {
                continue;
            }
            prev  = gens[k];
            /* ev might change when enlarging the hash table during insertion of a new
             * row in the matrix, thus we have to reset elcm inside the for loop */
            elcm  = bht->ev[lcm];
            if (elcm[0] > 0) {
                /* printf("pair with lcm ");
                 * for (int ii = 0; ii < nv; ++ii) {
                 *     printf("%u ", elcm[ii]);
                 * }
                 * printf("\n"); */
            }
            b     = bs->hm[prev];
            eb    = bht->ev[b[OFFSET]];
            for (l = 0; l <= nv; ++l) {
                etmp[l]   =   (exp_t)(elcm[l] - eb[l]);
            }
            const hi_t h  = bht->hd[lcm].val - bht->hd[b[OFFSET]].val;
            trows[ntr] = multiplied_poly_to_matrix_row(sht, bht, h, etmp, b);
            /* track trace information ? */
            if (tht != NULL) {
                trows[ntr][BINDEX]  = prev;
                if (tht->eld >= tht->esz-1) {
                    enlarge_hash_table(tht);
                }
                trows[ntr][MULT]    = insert_in_hash_table(etmp, tht);
            }
            /* mark lcm column as lead term column */
            sht->hd[trows[ntr++][OFFSET]].idx = 2;
            mat->nr++;
        }
        ctr++;
        i = j;
    }
    /* printf("nc %u | nr %u || %u\n", mat->nc, mat->nr, sht->eld); */
    /* printf("%u pairs in degree %u\n", ctr, md); */
    /* fix rows to be reduced */
    mat->tr = realloc(mat->tr, (unsigned long)(mat->nr - mat->nc) * sizeof(hm_t *));

    st->num_rowsred +=  mat->nr - mat->nc;
    st->current_deg =   etmp[DEG];

    free(gens);

    /* remove selected spairs from pairset */
    memmove(ps, ps+nps, (unsigned long)(psl->ld-nps) * sizeof(spair_t));
    psl->ld -=  nps;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->select_ctime  +=  ct1 - ct0;
    st->select_rtime  +=  rt1 - rt0;
}
#endif

static int hash_cmp(
        const void *a,
        const void *b
        )
{
    const hm_t x = *(const hm_t *)a;
    const hm_t y = *(const hm_t *)b;
    return (x > y) - (x < y);
}

/* Updates which lead terms of the known Groebner basis md->gref are
 * divisible by the lead term of an element of bs. Returns 1 if all of
 * them of degree at most d are, then each element of the ideal with a
 * lead term of degree at most d reduces to zero by bs. *all is set to 1
 * if all of them are, then bs is a Groebner basis. */
static int guide_covered(
        const bs_t * const bs,
        md_t *md,
        const deg_t d,
        int *all
        )
{
    len_t i, k;
    const ht_t * const bht = bs->ht;
    int cov = 1;
    *all = 1;
    for (i = 0; i < md->ngref; ++i) {
        if (md->gcov[i] == 0) {
            for (k = md->gchk; k < bs->ld; ++k) {
                if (check_monomial_division(md->gref[i],
                            bs->hm[k][OFFSET], bht)) {
                    md->gcov[i] = 1;
                    break;
                }
            }
        }
        if (md->gcov[i] == 0) {
            *all = 0;
            if (bht->hd[md->gref[i]].deg <= d) {
                cov = 0;
            }
        }
    }
    md->gchk = bs->ld;
    return cov;
}

/* Over the integers: the selected pairs ps[i], ..., ps[j-1] have the same
 * lcm t. Let h be one of their generators with a smallest lead
 * coefficient c, up to sign. A pair (f, g) of them with f, g != h is not
 * needed if c divides a = lc(f) and b = lc(g) and for both f and g the
 * pair with h is one of them or has an lcm properly dividing t: with
 * L = lcm(a, b), u * a + v * b = gcd(a, b), f' = t/lm(f) * f and
 * S(g, h) the S-polynomial of g and h at t, a multiple of the one at
 * lcm(lm(g), lm(h)),
 *   S(f, g) = L/a * S(f, h) - L/b * S(g, h),
 *   G(f, g) = u * S(f, h) + v * S(g, h) + gcd(a, b)/c * t/lm(h) * h,
 * where S(f, h) = f' - a/c * t/lm(h) * h. The pairs with h are reduced in
 * this matrix, the ones with a smaller lcm in an earlier one or removed
 * by a criterion: all pairs of lower degree are done. The chain criterion
 * of the update misses these pairs, it needs both lcms with h to differ
 * from t. Removed pairs get degree -1; returns their number. */
static len_t zz_equal_lcm_criterion(
        spair_t *ps,
        const len_t i,
        const len_t j,
        const bs_t * const bs,
        const ht_t * const bht
        )
{
    len_t k, l;
    bl_t h = ps[i].gen1;

    for (k = i; k < j; ++k) {
        const bl_t g[2] = {ps[k].gen1, ps[k].gen2};
        for (l = 0; l < 2; ++l) {
            const int c = mpz_cmpabs(bs->cf_qq[bs->hm[g[l]][COEFFS]][0],
                    bs->cf_qq[bs->hm[h][COEFFS]][0]);
            if (c < 0 || (c == 0 && g[l] < h)) {
                h = g[l];
            }
        }
    }
    const mpz_t * const ah = &(bs->cf_qq[bs->hm[h][COEFFS]][0]);
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    const exp_t * const et = bht->ev[ps[i].lcm];
    const exp_t * const eh = bht->ev[bs->hm[h][OFFSET]];
    len_t nrm = 0;
    for (k = i; k < j; ++k) {
        if (ps[k].gen1 == h || ps[k].gen2 == h) {
            continue;
        }
        const bl_t g[2] = {ps[k].gen1, ps[k].gen2};
        if (mpz_divisible_p(bs->cf_qq[bs->hm[g[0]][COEFFS]][0], *ah) == 0
                || mpz_divisible_p(bs->cf_qq[bs->hm[g[1]][COEFFS]][0], *ah) == 0) {
            continue;
        }
        for (l = 0; l < 2; ++l) {
            /* is the lcm of lm(g[l]) and lm(h) equal to t? */
            const exp_t * const eg = bht->ev[bs->hm[g[l]][OFFSET]];
            len_t v;
            for (v = 1; v < evl; ++v) {
                if (v != ebl && (eg[v] > eh[v] ? eg[v] : eh[v]) != et[v]) {
                    break;
                }
            }
            if (v < evl) {
                continue;
            }
            /* then the pair (g[l], h) must be one of the selected ones */
            len_t m;
            for (m = i; m < j; ++m) {
                if ((ps[m].gen1 == h && ps[m].gen2 == g[l])
                        || (ps[m].gen2 == h && ps[m].gen1 == g[l])) {
                    break;
                }
            }
            if (m == j) {
                break;
            }
        }
        if (l == 2) {
            ps[k].deg = -1;
            nrm++;
        }
    }
    return nrm;
}

/* the splitting of a degree over GF(2) */
#define GF2_SPLIT_LEAST 4096
#define GF2_SPLIT_TAKE  512
#define GFP_SPLIT_LEAST 2048

/* sorts the pairs by the comparison cmp: the chunks are sorted by the
 * threads and merged pairwise, the merges of a level in parallel */
static void sort_pairs_parallel(
        spair_t *ps,
        const len_t n,
        int (*cmp)(const void *, const void *, void *),
        ht_t *bht,
        const int nthrds
        )
{
    if (nthrds < 2 || n < 8192) {
        sort_r(ps, (unsigned long)n, sizeof(spair_t), cmp, bht);
        return;
    }
    len_t nch = 1;
    while (nch < (len_t)nthrds && nch < 64) {
        nch <<= 1;
    }
    len_t bnd[65];
    for (len_t c = 0; c <= nch; ++c) {
        bnd[c] = (len_t)((uint64_t)n * c / nch);
    }
#pragma omp parallel for num_threads(nthrds) schedule(dynamic, 1)
    for (len_t c = 0; c < nch; ++c) {
        sort_r(ps + bnd[c], (unsigned long)(bnd[c+1] - bnd[c]),
                sizeof(spair_t), cmp, bht);
    }
    spair_t *tmp  = (spair_t *)malloc((unsigned long)n * sizeof(spair_t));
    spair_t *src  = ps, *dst = tmp;
    for (len_t w = 1; w < nch; w <<= 1) {
        const len_t nm = nch / (2 * w);
#pragma omp parallel for num_threads(nthrds) schedule(dynamic, 1)
        for (len_t m = 0; m < nm; ++m) {
            const len_t lo = bnd[2*w*m], mi = bnd[2*w*m+w], hi = bnd[2*w*m+2*w];
            len_t a = lo, b = mi, o = lo;
            while (a < mi && b < hi) {
                if (cmp(src + b, src + a, bht) < 0) {
                    dst[o++] = src[b++];
                } else {
                    dst[o++] = src[a++];
                }
            }
            while (a < mi) {
                dst[o++] = src[a++];
            }
            while (b < hi) {
                dst[o++] = src[b++];
            }
        }
        spair_t *t = src;
        src = dst;
        dst = t;
    }
    if (src != ps) {
        memcpy(ps, src, (unsigned long)n * sizeof(spair_t));
    }
    free(tmp);
}

/* order of the pairs of one degree for the partial selection: by lcm, the
 * pairs of equal lcms by their generators */
static int spair_cmp_select(
        const void *a,
        const void *b,
        void *htp
        )
{
    const spair_t *pa = (const spair_t *)a;
    const spair_t *pb = (const spair_t *)b;
    if (pa->lcm == pb->lcm) {
        if (pa->gen2 != pb->gen2) {
            return pa->gen2 < pb->gen2 ? -1 : 1;
        }
        return pa->gen1 < pb->gen1 ? -1 : pa->gen1 > pb->gen1;
    }
    return spair_cmp(a, b, htp);
}

/* moves the k-th least of the n pairs ps by spair_cmp_select() to the
 * position k, the lesser ones in front of it and the greater ones behind */
static void select_least_pairs(
        spair_t *ps,
        const len_t n,
        const len_t k,
        ht_t *bht
        )
{
    len_t lo = 0, hi = n - 1;
    while (lo < hi) {
        const len_t mid = lo + (hi - lo) / 2;
        spair_t a = ps[lo], b = ps[mid], c = ps[hi], pv;
        if (spair_cmp_select(&a, &b, bht) < 0) {
            pv = spair_cmp_select(&b, &c, bht) < 0 ? b
                : (spair_cmp_select(&a, &c, bht) < 0 ? c : a);
        } else {
            pv = spair_cmp_select(&a, &c, bht) < 0 ? a
                : (spair_cmp_select(&b, &c, bht) < 0 ? c : b);
        }
        len_t i = lo, j = hi;
        while (i <= j) {
            while (spair_cmp_select(ps + i, &pv, bht) < 0) {
                i++;
            }
            while (spair_cmp_select(ps + j, &pv, bht) > 0) {
                j--;
            }
            if (i <= j) {
                spair_t t = ps[i];
                ps[i]     = ps[j];
                ps[j]     = t;
                i++;
                if (j == 0) {
                    break;
                }
                j--;
            }
        }
        if (k <= j) {
            hi = j;
        } else if (k >= i) {
            lo = i;
        } else {
            break;
        }
    }
}

/* NEOGB_LAZY_TBR=n: the rows to be reduced of a matrix with at least n
 * terms in them (default 2^30, 0: never) are not kept as rows: the header remains, and the linear algebra
 * of the probabilistic echelon (-l 44) makes the terms of the rows of a
 * block when it reduces the block, from the hash table of the matrix
 * columns, see lazy_tbr_row() */
static inline int lazy_tbr_wanted(
        const md_t *md,
        const ht_t *bht,
        const ht_t *sht,
        const int64_t nnz
        )
{
    static int64_t v = -1;
    (void)sht;
    if (v < 0) {
        const char *e = getenv("NEOGB_LAZY_TBR");
        v = e != NULL ? atoll(e) : ((int64_t)1 << 30);
    }
    return v > 0 && nnz >= v && md->laopt == 44 && md->zz == 0
        && md->trace_level == NO_TRACER && (md->ff_bits == 16
                || md->ff_bits == 32) && (md->fc & (md->fc - 1)) != 0
        && !bht->boolean && md->nf == 0;
}

/* After a round of a degree without new elements the next round takes all
 * pairs of the degree, not only those of the next least degree in the
 * other variables: fewer, larger matrices of the zero rounds, faster but
 * with more memory. NEOGB_BWIDEN=1 always does it, 0 never; by default
 * (auto) it is done if the terms of the polynomials of the pairs (an
 * estimate of the terms of the matrix) are at most NEOGB_BWIDEN_NNZ
 * (default 2^28), which bounds the memory that it adds. */
static inline int bilin_widen(
        const bs_t * const bs,
        const spair_t * const ps,
        const len_t np
        )
{
    static int v = -1;
    static int64_t cap = 0;
    if (v < 0) {
        const char *e = getenv("NEOGB_BWIDEN");
        v = e != NULL ? atoi(e) : 2;
        const char *c = getenv("NEOGB_BWIDEN_NNZ");
        cap = c != NULL ? atoll(c) : ((int64_t)1 << 28);
    }
    if (v != 2) {
        return v;
    }
    int64_t nnz = 0;
    for (len_t i = 0; i < np; ++i) {
        nnz += bs->hm[ps[i].gen2][LENGTH];
        if (nnz > cap) {
            return 0;
        }
    }
    return 1;
}

/* selection of spairs, at the moment only selection
by minial degree of the spairs is supported

NOTE: The pair list is already sorted! */
static int32_t select_spairs_by_minimal_degree(
        mat_t *mat,
        bs_t *bs,
        md_t *md
        )
{
    len_t i, j, k, l, mdeg, nps, npd, nrr = 0, ntr = 0;
    hm_t *b;
    len_t load = 0;
    len_t bsel = 0;
    hi_t lcm;
    len_t *gens;
    exp_t *elcm, *eb;
    ht_t *bht   = bs->ht;
    ps_t *psl   = md->ps;
    ht_t *sht   = round_hash_table(bs, md);

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    spair_t *ps     = psl->p;
    const len_t evl = bht->evl;

    /* get minimal degree */
    mdeg  = ps[0].deg;
    for (i = 1; i < psl->ld; ++i) {
        if (ps[i].deg < mdeg) {
            mdeg  = ps[i].deg;
        }
    }
    /* only pairs of minimal degree are selected, so we move them to the
     * front and sort only those, the degree is the first criterion of
     * all spair orders */
    for (i = 0, j = 0; i < psl->ld; ++i) {
        if (ps[i].deg == mdeg) {
            spair_t tmp = ps[i];
            ps[i]       = ps[j];
            ps[j++]     = tmp;
        }
    }
    /* the pairs are kept without their lcm in the hash table, it is made
     * for the pairs selected */
    for (i = 0, k = 0; i < j; ++i) {
        k += ps[i].lcm == 0;
    }
    while (bht->esz - bht->eld < k) {
        enlarge_hash_table(bht);
    }
    for (i = 0; i < j; ++i) {
        if (ps[i].lcm == 0) {
            ps[i].lcm = get_lcm(bs->hm[ps[i].gen1][OFFSET],
                    bs->hm[ps[i].gen2][OFFSET], bht, bht);
        }
    }
    /* bilinear systems: the first neogb_bilin_block variables are the
     * ones of the first block. Of the pairs of minimal degree only those
     * of least degree in the other variables, i.e. of highest degree in
     * the first block, are selected; the other ones stay in the pair set
     * and are often removed by the elements of this matrix */
    if (neogb_bilin_block > 0 && j > 1 && md->glcm == NULL
            && !(md->np == 0 && md->current_deg == mdeg
                && bilin_widen(bs, ps, j))) {
        const len_t bk = (len_t)neogb_bilin_block < evl - 1
            ? (len_t)neogb_bilin_block : evl - 1;
        int32_t best = -1;
        int32_t *key = (int32_t *)malloc((unsigned long)j * sizeof(int32_t));
        for (i = 0; i < j; ++i) {
            const exp_t *el = bht->ev[ps[i].lcm];
            int32_t kk = 0;
            for (len_t v = 1; v <= bk; ++v) {
                kk += el[v];
            }
            key[i] = kk;
            if (kk > best) {
                best = kk;
            }
        }
        len_t q = 0;
        for (i = 0; i < j; ++i) {
            if (key[i] == best) {
                spair_t tmp = ps[i];
                ps[i]       = ps[q];
                ps[q]       = tmp;
                key[i]      = key[q];
                key[q++]    = best;
            }
        }
        free(key);
        bsel  = q;
        j     = q;
    }
    /* with a guide the pairs are sorted now, else where the selection is
     * smaller than the pairs of the degree only the least ones are */
    if (md->glcm != NULL) {
        sort_pairs_parallel(ps, j, spair_cmp, bht, md->nthrds);
    }

    /* compute a truncated GB? Check maximal degree. */
    if (md->max_gb_degree < mdeg) {
        return 1;
    }

    /* select pairs of this degree respecting maximal selection size mnsel */
#if 0
    printf("pair set sorted for symbolic preprocessing\n");
    int pctr = 0;
    deg_t degtest = 0;
    for (i = 0; i < psl->ld; ++i) {
        if (degtest != ps[i].deg) {
            printf("%d elements\n", pctr);
            printf("-- degree %d --\n", ps[i].deg);
            degtest = ps[i].deg;
            pctr = 0;
        }
        printf("%d --> deg %d --> [%u,%u]", i, ps[i].deg, ps[i].gen1, ps[i].gen2);
        for (int jj = 0; jj < evl; ++jj) {
            printf("%d ", bht->ev[ps[i].lcm][jj]);
        }
        pctr++;
        printf("\n");
    }
    printf("\n");
#endif
    for (i = 0; i < psl->ld; ++i) {
        if (ps[i].deg > mdeg) {
            break;
        }
    }
    npd  = i;
    if (bsel > 0) {
        npd = bsel;
    }
    if (md->glcm != NULL) {
        int all = 0;
        const int cov = guide_covered(bs, md, mdeg, &all);
        if (all) {
            /* the basis is a Groebner basis */
            psl->ld = 0;
            return 1;
        }
        /* the pairs with the lcms of the guide first, the other ones stay
         * in the pair set for later rounds */
        spair_t *tmp = (spair_t *)malloc((unsigned long)npd * sizeof(spair_t));
        len_t nt = 0;
        for (i = 0, j = 0; i < npd; ++i) {
            if (bsearch(&(ps[i].lcm), md->glcm, (unsigned long)md->nglcm,
                        sizeof(hm_t), hash_cmp) != NULL) {
                ps[j++] = ps[i];
            } else {
                tmp[nt++] = ps[i];
            }
        }
        memcpy(ps+j, tmp, (unsigned long)nt * sizeof(spair_t));
        free(tmp);
        if (j > 0) {
            npd = j;
        } else if (cov) {
            /* all elements of the ideal with lead terms of degree up to
             * mdeg reduce to zero by the basis, so do the S-pairs */
            memmove(ps, ps+npd, (unsigned long)(psl->ld-npd) * sizeof(spair_t));
            psl->ld -= npd;
            if (psl->ld == 0) {
                return 1;
            }
            return select_spairs_by_minimal_degree(mat, bs, md);
        }
    }
    /* printf("npd %d\n", npd); */
    /* sort_r(ps, (unsigned long)npd, sizeof(spair_t), spair_cmp, bht); */
    /* now do maximal selection if it applies */

    /* if we stopped due to maximal selection size we still get the following
     * pairs of the same lcm in this matrix */
    len_t msel = (len_t)md->mnsel;
    const int odd = (md->fc & (md->fc - 1)) != 0;
    if (md->mnsel == 2147483647 && (md->fc == 2 || (odd
            && md->trace_level == NO_TRACER && md->zz == 0
            && md->ff_bits >= 8 && md->ff_bits <= 32)) && md->nev == 0
            && bs->ht->mo == 0 && !bs->ht->boolean) {
        const len_t least = odd ? GFP_SPLIT_LEAST : GF2_SPLIT_LEAST;
        /* Over GF(2) a degree with more than GF2_SPLIT_LEAST pairs is
         * reduced in pieces of the GF2_SPLIT_TAKE pairs of least lcms, the
         * other pairs stay in the pair set, where the new elements may
         * remove them before a later round takes them. The next piece is
         * taken while the degree holds more than GF2_SPLIT_TAKE pairs and
         * at least half of the pair set, and the last piece made new
         * elements from less than half of its pairs (most rows of the
         * degree would reduce to zero) or an element of lower degree (the
         * pairs of its degree will remove most of the rest). Otherwise the
         * rest is taken whole, and the degree is not split again. Only
         * degrees of many pairs are split: where most pairs make new
         * elements (more than 80% of the 3000 pairs of a round of
         * bivium-114 do), the pieces lose the criteria between the new
         * elements of one matrix and the pair set grows by a factor of 30. */
        /* the new elements of the last piece, which the rounds of other
         * degrees in between may have followed */
        if (md->split_pend) {
            int fell = 0;
            const bl_t nn = md->np;
            for (bl_t q = bs->ld - nn; q < bs->ld; ++q) {
                if (bht->hd[bs->hm[q][OFFSET]].deg < md->split_deg) {
                    fell = 1;
                    break;
                }
            }
            md->split_cont = (2 * (int32_t)nn < md->split_sel || fell)
                && !odd;
            md->split_pend = 0;
        }
        /* no pair of the degree split before is left */
        if (md->split_deg != 0 && mdeg > md->split_deg) {
            md->split_deg = 0;
        }
        int split = 0;
        if (md->split_closed != mdeg) {
            if (md->split_deg == mdeg) {
                /* the degree is being split */
                if (npd > GF2_SPLIT_TAKE && 2 * npd >= psl->ld
                        && md->split_cont) {
                    split = 1;
                } else {
                    md->split_closed = mdeg;
                    md->split_deg    = 0;
                }
            } else if (md->split_deg == 0 && npd > least) {
                split = 1;
            }
        }
        if (split) {
            msel           = GF2_SPLIT_TAKE;
            md->split_deg  = mdeg;
            md->split_pend = 1;
        }
    }
    if (npd > msel) {
        if (md->glcm == NULL) {
            select_least_pairs(ps, npd, msel, bht);
            /* the pairs of the lcm of the last one come next */
            len_t t = msel + 1;
            for (i = msel + 1; i < npd; ++i) {
                if (ps[i].lcm == ps[msel].lcm) {
                    spair_t tmp = ps[t];
                    ps[t++]     = ps[i];
                    ps[i]       = tmp;
                }
            }
        }
        nps = msel;
        lcm = ps[nps].lcm;
        while (nps < npd && ps[nps+1].lcm == lcm) {
            nps++;
        }
        if (md->glcm == NULL) {
            sort_pairs_parallel(ps, nps, spair_cmp_select, bht, md->nthrds);
        }
    } else {
        nps = npd;
        if (md->glcm == NULL) {
            sort_pairs_parallel(ps, npd, spair_cmp, bht, md->nthrds);
        }
    }
    md->split_sel = (int32_t)nps;
    if (md->info_level > 1) {
        fprintf(VERBSTREAM, "%3d  %6d %7d", mdeg, nps, psl->ld);
        fflush(VERBSTREAM);
    }
    /* statistics */
    md->num_pairsred  +=  nps;
    /* list for generators */
    gens  = (len_t *)malloc(2 * (unsigned long)nps * sizeof(len_t));
    /* preset matrix meta data */
    mat->rr       = (hm_t **)malloc(2 * (unsigned long)nps * sizeof(hm_t *));
    hm_t **rrows  = mat->rr;
    mat->tr       = (hm_t **)malloc(2 * (unsigned long)nps * sizeof(hm_t *));
    hm_t **trows  = mat->tr;
    mat->sz = 2 * nps;
    mat->nc = mat->ncl = mat->ncr = 0;
    mat->nr = 0;

    /* we first collect all rows, i.e. the generators and their multipliers,
     * and then generate all rows at once, see
     * multiplied_polys_to_matrix_rows() */
    const len_t mnr = 2 * nps;
    hm_t **rows   = (hm_t **)malloc((unsigned long)mnr * sizeof(hm_t *));
    hm_t **polys  = (hm_t **)malloc((unsigned long)mnr * sizeof(hm_t *));
    val_t *hs     = (val_t *)malloc((unsigned long)mnr * sizeof(val_t));
    exp_t *ems    = (exp_t *)malloc((unsigned long)mnr * evl * sizeof(exp_t));
    len_t *bis    = (len_t *)malloc((unsigned long)mnr * sizeof(len_t));
    hi_t *mhs     = (hi_t *)malloc((unsigned long)mnr * sizeof(hi_t));
    /* is the row the first one of its lcm, i.e. a reducer row? 2 marks
     * the rows of field pairs */
    int8_t *isrr  = (int8_t *)malloc((unsigned long)mnr * sizeof(int8_t));
    len_t nr      = 0;

    i = 0;

    while (i < nps) {
        /* the pairs with an lcm are all field pairs or none of them */
        const int fp  = ps[i].type == FIELD_PAIR;
        load  = 0;
        lcm   = ps[i].lcm;
        j = i;

        while (j < nps && ps[j].lcm == lcm) {
            ++j;
        }
        if (md->zz != 0) {
            const len_t nrm = zz_equal_lcm_criterion(ps, i, j, bs, bht);
            md->num_gb_crit  += nrm;
            md->num_pairsred -= nrm;
        }
        for (k = i; k < j; ++k) {
            if (ps[k].deg < 0) {
                continue;
            }
            gens[load++] = ps[k].gen1;
            gens[load++] = ps[k].gen2;
        }
        /* sort gens set */
        qsort(gens, (unsigned long)load, sizeof(len_t), gens_cmp);

        /* first element with given lcm goes into reducer part of matrix,
         * all remaining ones go to to be reduced part. Over the integers
         * this is the first one with lead coefficient +-1, which is the
         * best reducer. Without one the reducer of the lcm is chosen in
         * the symbolic preprocessing, by its lead coefficient, and all
         * rows of the pairs are reduced. ncols initially counts the number
         * of reducers of the lcms, the rows of field pairs are only rows
         * to be reduced, their lead terms are not known. */
        len_t ur = 0;
        if (md->zz != 0) {
            for (ur = 0; ur < load; ++ur) {
                if (mpz_cmpabs_ui(bs->cf_qq[bs->hm[gens[ur]][COEFFS]][0], 1) == 0) {
                    break;
                }
            }
        }
        if (!fp && ur < load) {
            mat->nc++;
        }
        for (k = 0; k < load; ++k) {
            /* check sorted list for doubles */
            if (k > 0 && gens[k] == gens[k-1]) {
                continue;
            }
            /* ev might change when enlarging the hash table during
             * insertion of the multiplier when tracing */
            elcm  = bht->ev[lcm];
            b     = bs->hm[gens[k]];
            eb    = bht->ev[b[OFFSET]];
            exp_t *em = ems + (unsigned long)nr * evl;
            for (l = 0; l < evl; ++l) {
                em[l]   =   (exp_t)(elcm[l] - eb[l]);
            }
            hs[nr]    = bht->hd[lcm].val - bht->hd[b[OFFSET]].val;
            polys[nr] = b;
            bis[nr]   = gens[k];
            isrr[nr]  = fp ? 2 : k == ur;
            /* track trace information ? */
            if (md->trace_level == LEARN_TRACER) {
                if (bs->ht->eld >= bs->ht->esz-1) {
                    enlarge_hash_table(bs->ht);
                }
#if PARALLEL_HASHING
                mhs[nr] = check_insert_in_hash_table(em, hs[nr], bs->ht);
#else
                mhs[nr] = insert_in_hash_table(em, bs->ht);
#endif
            }
            nr++;
        }
        i = j;
    }

    int64_t tnnz = 0;
    for (k = 0; k < nr; ++k) {
        if (!isrr[k]) {
            tnnz += polys[k][LENGTH];
        }
    }
    const int lazy = lazy_tbr_wanted(md, bht, sht, tnnz);
    const len_t csz = lazy ? 16384 : (nr > 0 ? nr : 1);
    len_t clo;
    for (clo = 0; clo < nr; clo += csz) {
    const len_t chi = nr - clo > csz ? clo + csz : nr;
    multiplied_polys_to_matrix_rows(rows + clo, chi - clo, hs + clo,
            ems + (uint64_t)clo * evl, polys + clo, sht, bht, md->nthrds);

    for (k = clo; k < chi; ++k) {
        if (md->trace_level == LEARN_TRACER || md->zz != 0) {
            rows[k][BINDEX] = bis[k];
        }
        if (md->trace_level == LEARN_TRACER) {
            rows[k][MULT]   = mhs[k];
        }
        if (isrr[k] == 2) {
            /* the row of a field pair x * f in the Boolean ring, its
             * terms may cancel, its lead term need not be the first one,
             * see convert_hashes_to_columns() */
            if (rows[k][LENGTH] == 0) {
                free(rows[k]);
                continue;
            }
            trows[ntr++]  = rows[k];
            mat->nr++;
            continue;
        }
        /* mark lcm column as lead term column, over the integers only if
         * it has a reducer */
        if (md->zz == 0 || isrr[k]) {
            sht->hd[rows[k][OFFSET]].idx = 2;
        }
        if (isrr[k]) {
            rrows[nrr++]  = rows[k];
        } else if (lazy) {
            /* only the header stays, the terms are made again in the
             * linear algebra, see lazy_tbr_row() */
            hm_t *stub  = (hm_t *)malloc(OFFSET * sizeof(hm_t));
            memcpy(stub, rows[k], OFFSET * sizeof(hm_t));
            stub[MULT]  = k;
            free(rows[k]);
            trows[ntr++]  = stub;
        } else {
            trows[ntr++]  = rows[k];
        }
        mat->nr++;
    }
    }
    free(rows);
    if (lazy) {
        mat->lz_poly  = polys;
        mat->lz_h     = hs;
        mat->lz_em    = ems;
        mat->lz_n     = nr;
        mat->lz_sht   = sht;
        mat->lz_bht   = bht;
    } else {
        free(polys);
        free(hs);
        free(ems);
    }
    free(bis);
    free(mhs);
    free(isrr);
    /* printf("%u pairs in degree %u\n", ctr, mdeg); */
    /* fix rows to be reduced */
    mat->tr = realloc(mat->tr, (unsigned long)(mat->nr - mat->nc) * sizeof(hm_t *));

    md->num_rowsred +=  mat->nr - mat->nc;
    md->current_deg =   mdeg;
    mat->cd         =   mdeg;

    free(gens);

    /* remove selected spairs from pairset */
    memmove(ps, ps+nps, (unsigned long)(psl->ld-nps) * sizeof(spair_t));
    psl->ld -=  nps;

    /* in the Boolean ring all selected pairs may be field pairs whose
     * rows vanish, then we continue with the next pairs */
    if (mat->nr == 0 && psl->ld > 0) {
        free(mat->rr);
        free(mat->tr);
        mat->rr = mat->tr = NULL;
        if (md->info_level > 1) {
            fprintf(VERBSTREAM, "    all rows vanish\n");
        }
        return select_spairs_by_minimal_degree(mat, bs, md);
    }

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    md->select_ctime  +=  ct1 - ct0;
    md->select_rtime  +=  rt1 - rt0;

    return 0;
}

/* write elements straight to sat, not to a matrix */
static void select_saturation(
        bs_t *sat,
        mat_t *mat,
        md_t *st,
        ht_t *sht,
        ht_t *bht
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();


    /* preset matrix meta data */
    mat->rr = (hm_t **)malloc(100 * sizeof(hm_t *));
    mat->tr = NULL;

    mat->sz = 100;
    mat->nc = mat->ncl = mat->ncr = 0;
    mat->nr = 0;

    /* for (i=0; i < sat->hm[0][LENGTH]; ++i) {
     *     printf("%u | ", sat->cf_32[sat->hm[0][COEFFS]][i]);
     *     for (len_t j = 0; j < bht->nv; ++j) {
     *         printf("%u ", bht->ev[sat->hm[0][OFFSET+i]][j]);
     *     }
     *     printf(" ||| ");
     * }
     * printf("\n"); */
    /* move hashes of sat data from bht to sht for linear algebra */
    /* for (i = 0; i < sat->ld; ++i) {
     *     for (j = OFFSET; j < sat->hm[i][LENGTH]+OFFSET; ++j) {
     *         sat->hm[i][j] = insert_in_hash_table(
     *                 bht->ev[sat->hm[i][j]], sht);
     *     }
     * } */

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->select_ctime  +=  ct1 - ct0;
    st->select_rtime  +=  rt1 - rt0;
}


static void select_tbr(
        const bs_t * const tbr,
        const exp_t * const mul,
        const len_t start,
        mat_t *mat,
        md_t *st,
        ht_t *sht,
        ht_t *bht,
        ht_t *tht
        )
{
    len_t i;

    len_t ntr = 0;

    /* preset matrix meta data */
    mat->rr       = (hm_t **)malloc(100 * sizeof(hm_t *));
    mat->tr       = (hm_t **)malloc((unsigned long)tbr->ld * sizeof(hm_t *));
    hm_t **trows  = mat->tr;

    mat->sz = 100;
    mat->nc = mat->ncl = mat->ncr = 0;
    mat->nr = 0;

    /* always take all elements in tbr and
     * multiply them by the given multiple */
    for (i = start; i < tbr->ld; ++i) {
        const hm_t *b   = tbr->hm[i];
        /* remove the multiplier business for the moment, no need
         * and it corrupts a bit the sht size for efficient matrix
         * generation */
        /* const hi_t mulh = insert_in_hash_table(mul, sht);
         * const hi_t h    = sht->hd[mulh].val;
         * const deg_t d   = sht->hd[mulh].deg; */
        val_t h = 0;
        for (len_t j = 0; j < bht->evl; ++j) {
            h +=  bht->rn[j] * mul[j];
        }
        trows[ntr++]    = multiplied_poly_to_matrix_row(
                sht, bht, h, mul, b);
        mat->nr++;
    }
}


/* The index for finding reducers over fields: a scan of the lead
 * monomials filtered by their masks, see fr_find_reducer(). Over the
 * integers the trie below is used, which orders the reducers by their
 * lead coefficients. */
/* Index for finding reducers: the lead monomials of the basis sorted by
 * increasing length of their elements and, for equal lengths, from the
 * newest element to the oldest one. Among all divisors of a monomial we
 * choose one of shortest length: this leads to sparser matrices. In the
 * order of the index the divisors of shortest length come first, see
 * fr_find_reducer() for the choice among them. The lead monomials are
 * filtered by their short divisor masks and by the masks of their
 * variables in blocks before their exponents are compared. */
typedef struct
{
    sdm_t *sdm;         /* short divisor masks */
    uint64_t *vm;       /* masks of the variables, folded to 64 bits */
    len_t *pos;         /* positions of the lead monomials in bs->lm */
    len_t *rend;        /* the end of the run of the entries of the same
                         * length as the one of the entry */
    exp_t *ev;          /* exponent vectors of the lead monomials */
    len_t n;
    len_t evl;
    len_t ebl;
} fr_red_idx_t;

#define fr_reducer_variable_mask exp_variable_mask

typedef struct
{
    len_t len;
    bl_t idx;
    len_t pos;
} fr_red_key_t;

static int fr_red_key_cmp(
        const void *a,
        const void *b
        )
{
    const fr_red_key_t *x = (const fr_red_key_t *)a;
    const fr_red_key_t *y = (const fr_red_key_t *)b;
    if (x->len != y->len) {
        return x->len < y->len ? -1 : 1;
    }
    return x->idx > y->idx ? -1 : (x->idx < y->idx);
}

static void fr_initialize_reducer_index(
        fr_red_idx_t *ri,
        const bs_t * const bs
        )
{
    len_t i;

    const len_t n   = bs->lml;
    const len_t evl = bs->ht->evl;
    ri->n   = n;
    ri->evl = evl;
    ri->ebl = bs->ht->ebl;
    ri->sdm = (sdm_t *)malloc((unsigned long)(n + 1) * sizeof(sdm_t));
    ri->vm  = (uint64_t *)malloc((unsigned long)(n + 1) * sizeof(uint64_t));
    ri->pos = (len_t *)malloc((unsigned long)(n + 1) * sizeof(len_t));
    ri->rend = (len_t *)malloc((unsigned long)(n + 1) * sizeof(len_t));
    ri->ev  = (exp_t *)malloc((unsigned long)(n + 1) * evl * sizeof(exp_t));
    fr_red_key_t *k = (fr_red_key_t *)malloc((unsigned long)(n + 1) * sizeof(fr_red_key_t));
    for (i = 0; i < n; ++i) {
        const hm_t *b = bs->hm[bs->lmps[i]];
        k[i].len = b[LENGTH];
        k[i].idx = bs->lmps[i];
        k[i].pos = i;
    }
    qsort(k, (unsigned long)n, sizeof(fr_red_key_t), fr_red_key_cmp);
    for (i = n; i > 0; --i) {
        ri->rend[i-1] = i == n || k[i].len != k[i-1].len ? i : ri->rend[i];
    }
    for (i = 0; i < n; ++i) {
        const exp_t * const e = bs->ht->ev[bs->hm[k[i].idx][OFFSET]];
        ri->pos[i] = k[i].pos;
        ri->sdm[i] = bs->lm[k[i].pos];
        ri->vm[i]  = fr_reducer_variable_mask(e, evl, ri->ebl);
        memcpy(ri->ev + (unsigned long)i * evl, e,
                (unsigned long)evl * sizeof(exp_t));
    }
    free(k);
}

static void fr_free_reducer_index(
        fr_red_idx_t *ri
        )
{
    free(ri->sdm);
    free(ri->vm);
    free(ri->pos);
    free(ri->rend);
    free(ri->ev);
    ri->sdm = NULL;
    ri->vm  = NULL;
    ri->pos = NULL;
    ri->rend = NULL;
    ri->ev  = NULL;
    ri->n   = 0;
}

/* bit l - l0 is set for each l = l0, ..., l1-1, l1 - l0 <= 64, where the
 * masks of the l-th lead monomial have no bit outside of the complements
 * ns and nv of the masks of the monomial */
static inline uint64_t fr_reducer_candidates(
        const fr_red_idx_t * const ri,
        const len_t l0,
        const len_t l1,
        const sdm_t ns,
        const uint64_t nv
        )
{
    len_t l = l0;
    uint64_t bits = 0;
#if defined(__AVX512F__) && defined(__AVX512VL__)
    const __m512i vv = _mm512_set1_epi64((long long)nv);
    const __m256i vs = _mm256_set1_epi32((int)ns);
    for (; l + 8 <= l1; l += 8) {
        const __mmask8 a = _mm512_testn_epi64_mask(
                _mm512_loadu_si512((const void *)(ri->vm + l)), vv);
        const __mmask8 c = _mm256_testn_epi32_mask(
                _mm256_loadu_si256((const __m256i *)(ri->sdm + l)), vs);
        bits |= (uint64_t)(a & c) << (l - l0);
    }
#elif defined(__AVX2__)
    /* eight entries at a time: the masks of the variables in two halves of
     * four 64-bit lanes, the divisor masks in 32-bit lanes */
    const __m256i vv = _mm256_set1_epi64x((long long)nv);
    const __m256i vs = _mm256_set1_epi32((int)ns);
    const __m256i z  = _mm256_setzero_si256();
    for (; l + 8 <= l1; l += 8) {
        const uint32_t a0 = (uint32_t)_mm256_movemask_pd(_mm256_castsi256_pd(
                    _mm256_cmpeq_epi64(_mm256_and_si256(_mm256_loadu_si256(
                                (const __m256i *)(ri->vm + l)), vv), z)));
        const uint32_t a1 = (uint32_t)_mm256_movemask_pd(_mm256_castsi256_pd(
                    _mm256_cmpeq_epi64(_mm256_and_si256(_mm256_loadu_si256(
                                (const __m256i *)(ri->vm + l + 4)), vv), z)));
        const uint32_t c = (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(
                    _mm256_cmpeq_epi32(_mm256_and_si256(_mm256_loadu_si256(
                                (const __m256i *)(ri->sdm + l)), vs), z)));
        bits |= (uint64_t)((a0 | (a1 << 4)) & c) << (l - l0);
    }
#elif defined(__aarch64__)
    const uint64x2_t vv = vdupq_n_u64(nv);
    const uint32x4_t vs = vdupq_n_u32(ns);
    const uint64x2_t z2 = vdupq_n_u64(0);
    const uint32x4_t z4 = vdupq_n_u32(0);
    static const uint32_t wt[4] = {1, 2, 4, 8};
    const uint32x4_t w  = vld1q_u32(wt);
    for (; l + 4 <= l1; l += 4) {
        const uint32x4_t a = vcombine_u32(
                vmovn_u64(vceqq_u64(vandq_u64(vld1q_u64(ri->vm + l), vv), z2)),
                vmovn_u64(vceqq_u64(vandq_u64(vld1q_u64(ri->vm + l + 2), vv), z2)));
        const uint32x4_t c = vceqq_u32(
                vandq_u32(vld1q_u32(ri->sdm + l), vs), z4);
        bits |= (uint64_t)vaddvq_u32(vandq_u32(vandq_u32(a, c), w)) << (l - l0);
    }
#endif
    for (; l < l1; ++l) {
        bits |= (uint64_t)(((ri->vm[l] & nv) | (ri->sdm[l] & ns)) == 0)
            << (l - l0);
    }
    return bits;
}

/* returns the position of the reducer of the monomial with exponents e
 * and short divisor mask ms in bs->lm plus one, 0 if it is not divisible
 * by any lead monomial of bs. Does not change any data, so it can be
 * called in parallel. */
static len_t fr_search_reducer(
        const fr_red_idx_t * const ri,
        const sdm_t ms,
        const exp_t * const e
        )
{
    len_t l0;

    const len_t n     = ri->n;
    const len_t evl   = ri->evl;
    const sdm_t ns    = ~ms;
    const uint64_t nv = ~fr_reducer_variable_mask(e, evl, ri->ebl);

    for (l0 = 0; l0 < n; l0 += 64) {
        uint64_t bits = fr_reducer_candidates(ri, l0,
                n - l0 < 64 ? n : l0 + 64, ns, nv);
        while (bits != 0) {
            const len_t l = l0 + (len_t)__builtin_ctzll(bits);
            bits &= bits - 1;
            const exp_t * const f = ri->ev + (unsigned long)l * evl;
            if (exp_is_multiple(e, f, evl)) {
                return ri->pos[l] + 1;
            }
        }
    }
    return 0;
}

/* the terms of a reducer, the highest ones, looked up in sht to compare
 * it with the other reducers of the same length, see fr_find_reducer() */
#define RED_TERMS 32

/* number of the first RED_TERMS terms of the multiple of b with lead
 * monomial m which are not in sht, counting stops at bound */
static len_t fr_new_terms_of_multiple(
        const hm_t *b,
        const hm_t m,
        const ht_t * const sht,
        const ht_t * const bht,
        exp_t *em,
        const len_t bound
        )
{
    len_t k, n = 0;
    const len_t evl = bht->evl;
    const exp_t *e  = sht->ev[m];
    const exp_t *f  = bht->ev[b[OFFSET]];
    for (k = 0; k < evl; ++k) {
        em[k] = (exp_t)(e[k] - f[k]);
    }
    const val_t h  = sht->hd[m].val - bht->hd[b[OFFSET]].val;
    const len_t len = b[LENGTH] < RED_TERMS ? b[LENGTH] + OFFSET
        : RED_TERMS + OFFSET;
    for (k = OFFSET + 1; k < len && n < bound; ++k) {
        const hi_t c = find_multiplied_in_hash_table(h + bht->hd[b[k]].val, em,
                bht->ev[b[k]], sht);
        /* if sht keeps its terms over the rounds, the terms which are no
         * columns of the matrix yet are new, too */
        if (c == 0 || (sht->cl != NULL && sht->hd[c].idx == 0)) {
            n++;
        }
    }
    return n;
}

/* the most divisors of the shortest length compared for a column, see
 * fr_find_reducer() */
#define FR_TIES 8

static inline len_t fr_find_reducer(
        const bs_t * const bs,
        const fr_red_idx_t * const ri,
        const hm_t m,
        const ht_t * const sht
        )
{
    /* the divisors of the shortest length, up to FR_TIES of them; of
     * these the one whose multiple adds the fewest monomials new to the
     * matrix, ties to the newest one. Which of equally short reducers is
     * best differs from system to system (the newest one, the oldest
     * one), the number of new monomials decides it for each column. */
    len_t l0, k;
    const len_t n     = ri->n;
    const len_t evl   = ri->evl;
    const sdm_t ns    = ~sht->hd[m].sdm;
    const exp_t *e    = sht->ev[m];
    const uint64_t nv = ~fr_reducer_variable_mask(e, evl, ri->ebl);
    len_t cand[FR_TIES];
    len_t nc = 0, clen = 0;
    /* the entries are sorted by the length of their elements: past the
     * run of the length of the first divisor there is no tie */
    len_t lim = n;
    for (l0 = 0; l0 < lim && nc < FR_TIES; l0 += 64) {
        uint64_t bits = fr_reducer_candidates(ri, l0,
                lim - l0 < 64 ? lim : l0 + 64, ns, nv);
        while (bits != 0 && nc < FR_TIES) {
            const len_t l = l0 + (len_t)__builtin_ctzll(bits);
            bits &= bits - 1;
            const exp_t * const f = ri->ev + (unsigned long)l * evl;
            if (exp_is_multiple(e, f, evl)) {
                const len_t len = bs->hm[bs->lmps[ri->pos[l]]][LENGTH];
                if (nc > 0 && len != clen) {
                    l0 = lim;
                    break;
                }
                if (nc == 0) {
                    lim = ri->rend[l];
                }
                clen = len;
                cand[nc++] = ri->pos[l];
            }
        }
    }
    if (nc <= 1) {
        return nc == 0 ? 0 : cand[0] + 1;
    }
    exp_t em[evl];
    len_t best = cand[0], bn = (len_t)-1;
    for (k = 0; k < nc; ++k) {
        const len_t c = fr_new_terms_of_multiple(bs->hm[bs->lmps[cand[k]]],
                m, sht, bs->ht, em, bn);
        if (c < bn) {
            bn   = c;
            best = cand[k];
        }
    }
    return best + 1;
}

/* Index for finding reducers: the positions of the lead monomials of
 * the basis sorted by their short divisor masks, together with a binary
 * trie on the sorted masks. Each node of the trie stores the bits which
 * all masks of its range have in common, so the lead monomials whose
 * masks are contained in the mask of a given monomial can be found
 * without checking all lead monomials. */
typedef struct
{
    sdm_t cm;     /* bits all masks in this node have in common */
    len_t lo;     /* range of sorted masks of this node */
    len_t hi;
    len_t c0;     /* children, 0 for leaves */
    len_t c1;
} red_node_t;

typedef struct
{
    sdm_t *sdm;         /* sorted masks */
    len_t *pos;         /* positions of the lead monomials in bs->lm */
    len_t *len;         /* lengths of the corresponding basis elements */
    exp_t *ev;          /* exponent vectors of the lead monomials */
    mpz_t **lc;         /* lead coefficients over the integers, else NULL */
    red_node_t *nd;     /* nodes of the trie, nd[0] is the root */
    len_t nnd;
    len_t snd;
} red_idx_t;

#define RED_IDX_LEAF 32

static int cmp_uint64(
        const void *a,
        const void *b
        )
{
    const uint64_t x = *((const uint64_t *)a);
    const uint64_t y = *((const uint64_t *)b);
    return x < y ? -1 : (x > y);
}

/* adds the node for the range lo,...,hi-1 of sorted masks and its
 * subtree, returns the index of the node */
static len_t add_reducer_index_node(
        red_idx_t *ri,
        const len_t lo,
        const len_t hi
        )
{
    len_t i;

    if (ri->nnd == ri->snd) {
        ri->snd = 2 * ri->snd;
        ri->nd  = realloc(ri->nd, (unsigned long)ri->snd * sizeof(red_node_t));
    }
    const len_t n = ri->nnd++;
    sdm_t cm = ri->sdm[lo];
    for (i = lo+1; i < hi; ++i) {
        cm &= ri->sdm[i];
    }
    ri->nd[n].cm  = cm;
    ri->nd[n].lo  = lo;
    ri->nd[n].hi  = hi;
    ri->nd[n].c0  = 0;
    ri->nd[n].c1  = 0;
    /* the masks are sorted, so the first and the last mask differ in
     * the highest bit in which any two masks of the range differ */
    const sdm_t d = ri->sdm[lo] ^ ri->sdm[hi-1];
    if (hi - lo <= RED_IDX_LEAF || d == 0) {
        return n;
    }
    const sdm_t b = (sdm_t)1 << (8*sizeof(sdm_t) - 1 - __builtin_clz(d));
    len_t m = lo;
    while (!(ri->sdm[m] & b)) {
        m++;
    }
    const len_t c0  = add_reducer_index_node(ri, lo, m);
    const len_t c1  = add_reducer_index_node(ri, m, hi);
    ri->nd[n].c0    = c0;
    ri->nd[n].c1    = c1;
    return n;
}

static void initialize_reducer_index(
        red_idx_t *ri,
        const bs_t * const bs,
        const int zz
        )
{
    len_t i;

    const len_t n = bs->lml;
    ri->sdm = (sdm_t *)malloc((unsigned long)n * sizeof(sdm_t));
    ri->pos = (len_t *)malloc((unsigned long)n * sizeof(len_t));
    ri->len = NULL;
    ri->ev  = NULL;
    ri->lc  = NULL;
    ri->nnd = 0;
    ri->snd = 64;
    ri->nd  = (red_node_t *)malloc((unsigned long)ri->snd * sizeof(red_node_t));
    if (n == 0) {
        return;
    }
    uint64_t *tmp = (uint64_t *)malloc((unsigned long)n * sizeof(uint64_t));
    for (i = 0; i < n; ++i) {
        tmp[i] = ((uint64_t)bs->lm[i] << 32) | i;
    }
    qsort(tmp, (unsigned long)n, sizeof(uint64_t), cmp_uint64);
    const len_t evl = bs->ht->evl;
    ri->len = (len_t *)malloc((unsigned long)n * sizeof(len_t));
    ri->ev  = (exp_t *)malloc((unsigned long)n * evl * sizeof(exp_t));
    if (zz != 0) {
        ri->lc  = (mpz_t **)malloc((unsigned long)n * sizeof(mpz_t *));
    }
    for (i = 0; i < n; ++i) {
        ri->sdm[i]      = (sdm_t)(tmp[i] >> 32);
        ri->pos[i]      = (len_t)(tmp[i] & 0xFFFFFFFF);
        const hm_t *b   = bs->hm[bs->lmps[ri->pos[i]]];
        ri->len[i]      = b[LENGTH];
        if (zz != 0) {
            ri->lc[i]   = &(bs->cf_qq[b[COEFFS]][0]);
        }
        memcpy(ri->ev + (unsigned long)i * evl, bs->ht->ev[b[OFFSET]],
                (unsigned long)evl * sizeof(exp_t));
    }
    free(tmp);
    add_reducer_index_node(ri, 0, n);
}

static void free_reducer_index(
        red_idx_t *ri
        )
{
    free(ri->sdm);
    free(ri->pos);
    free(ri->nd);
    free(ri->len);
    free(ri->ev);
    free(ri->lc);
    ri->lc  = NULL;
    ri->len = NULL;
    ri->ev  = NULL;
    ri->sdm = NULL;
    ri->pos = NULL;
    ri->nd  = NULL;
    ri->nnd = ri->snd = 0;
}

/* Among all reducers of the monomial e with short divisor mask ms we
 * choose the shortest one and among those the newest one, i.e. the
 * result does not depend on the order in which the lead monomials are
 * checked. Over the integers the lead coefficient with the smallest
 * absolute value comes first: it divides those of the other reducers
 * in a strong Groebner basis. Returns the position of the reducer in
 * bs->lm + 1, 0 if there is no reducer. */
static len_t search_reducer(
        const red_idx_t * const ri,
        const sdm_t ms,
        const exp_t * const e,
        const bs_t * const bs
        )
{
    len_t i, k, l;
    len_t st[64];

    const bl_t * const lmps   = bs->lmps;
    const len_t evl           = bs->ht->evl;
    const sdm_t ns            = ~ms;
    const red_node_t * const nd = ri->nd;

    len_t bi    = 0;
    len_t bli   = 0;
    len_t blen  = 0;
    len_t ns_   = 0;
    if (ri->nnd > 0) {
        st[ns_++] = 0;
    }
    while (ns_ > 0) {
        const red_node_t * const n = nd + st[--ns_];
        if (n->cm & ns) {
            continue;
        }
        if (n->c0 != 0) {
            st[ns_++] = n->c1;
            st[ns_++] = n->c0;
            continue;
        }
        for (l = n->lo; l < n->hi; ++l) {
            if (ri->sdm[l] & ns) {
                continue;
            }
            const len_t bl = ri->len[l];
            int lcc = 0;
            if (blen != 0 && ri->lc != NULL) {
                lcc = mpz_cmpabs(*(ri->lc[l]), *(ri->lc[bli]));
                if (lcc > 0) {
                    continue;
                }
            }
            if (blen != 0 && lcc == 0 && bl > blen) {
                continue;
            }
            const exp_t * const f = ri->ev + (unsigned long)l * evl;
            for (k = 0; k < evl; ++k) {
                if (e[k] < f[k]) {
                    break;
                }
            }
            i = ri->pos[l];
            if (k == evl && (blen == 0 || lcc < 0 || bl < blen
                        || lmps[i] > lmps[bi])) {
                bi    = i;
                bli   = l;
                blen  = bl;
            }
        }
    }
    return blen > 0 ? bi + 1 : 0;
}

static inline len_t find_reducer(
        const bs_t * const bs,
        const red_idx_t * const ri,
        const hm_t m,
        const ht_t * const sht
        )
{
    return search_reducer(ri, sht->hd[m].sdm, sht->ev[m], bs);
}


/* Existence test for a divisor among the lead monomials, independent of
 * the order of the leads: each lead is stored in the bucket of its rarest
 * variable, a lead can only divide a monomial that contains that variable,
 * so only the buckets of the variables of the monomial are scanned (the
 * masks in blocks of 64 as in fr_find_reducer()). */
typedef struct
{
    fr_red_idx_t v;     /* the leads bucket by bucket, sdm, vm and ev only */
    len_t *bs;          /* bucket k is v[bs[k], bs[k+1]) */
    len_t *vk;          /* the exponent positions of the variables */
    len_t nvk;
    int unit;           /* a lead monomial without variables */
} fr_ex_t;

static void fr_ex_initialize(
        fr_ex_t *ex,
        const bs_t * const bs
        )
{
    len_t i, k;
    const len_t n   = bs->lml;
    const len_t evl = bs->ht->evl;
    const len_t ebl = bs->ht->ebl;
    ex->nvk = 0;
    ex->vk  = (len_t *)malloc((unsigned long)evl * sizeof(len_t));
    for (k = 1; k < evl; ++k) {
        if (k != ebl) {
            ex->vk[ex->nvk++] = k;
        }
    }
    len_t *cnt = (len_t *)calloc((unsigned long)evl + 1, sizeof(len_t));
    for (i = 0; i < n; ++i) {
        const exp_t * const e = bs->ht->ev[bs->hm[bs->lmps[i]][OFFSET]];
        for (k = 0; k < ex->nvk; ++k) {
            cnt[ex->vk[k]] += e[ex->vk[k]] != 0;
        }
    }
    len_t *bk = (len_t *)malloc((unsigned long)(n + 1) * sizeof(len_t));
    ex->unit = 0;
    ex->bs   = (len_t *)calloc((unsigned long)evl + 2, sizeof(len_t));
    for (i = 0; i < n; ++i) {
        const exp_t * const e = bs->ht->ev[bs->hm[bs->lmps[i]][OFFSET]];
        len_t best = 0;
        for (k = 0; k < ex->nvk; ++k) {
            const len_t v = ex->vk[k];
            if (e[v] != 0 && (best == 0 || cnt[v] < cnt[best])) {
                best = v;
            }
        }
        bk[i] = best;
        ex->unit |= best == 0 && n > 0;
        ex->bs[best+1]++;
    }
    for (k = 0; k <= evl; ++k) {
        ex->bs[k+1] += ex->bs[k];
    }
    fr_red_idx_t *v = &ex->v;
    v->n    = n;
    v->evl  = evl;
    v->ebl  = ebl;
    v->sdm  = (sdm_t *)malloc((unsigned long)(n + 1) * sizeof(sdm_t));
    v->vm   = (uint64_t *)malloc((unsigned long)(n + 1) * sizeof(uint64_t));
    v->ev   = (exp_t *)malloc((unsigned long)(n + 1) * evl * sizeof(exp_t));
    v->pos  = NULL;
    v->rend = NULL;
    len_t *fill = (len_t *)malloc((unsigned long)(evl + 1) * sizeof(len_t));
    memcpy(fill, ex->bs, (unsigned long)(evl + 1) * sizeof(len_t));
    for (i = 0; i < n; ++i) {
        const len_t q = fill[bk[i]]++;
        const exp_t * const e = bs->ht->ev[bs->hm[bs->lmps[i]][OFFSET]];
        v->sdm[q] = bs->lm[i];
        v->vm[q]  = fr_reducer_variable_mask(e, evl, ebl);
        memcpy(v->ev + (unsigned long)q * evl, e, (unsigned long)evl * sizeof(exp_t));
    }
    free(fill);
    free(bk);
    free(cnt);
}

static void fr_ex_free(
        fr_ex_t *ex
        )
{
    free(ex->v.sdm);
    free(ex->v.vm);
    free(ex->v.ev);
    free(ex->bs);
    free(ex->vk);
}

static inline int fr_ex_has_divisor(
        const fr_ex_t * const ex,
        const sdm_t ms,
        const exp_t * const e
        )
{
    if (ex->unit) {
        return 1;
    }
    const len_t evl   = ex->v.evl;
    const sdm_t ns    = ~ms;
    const uint64_t nv = ~fr_reducer_variable_mask(e, evl, ex->v.ebl);
    for (len_t j = 0; j < ex->nvk; ++j) {
        const len_t k = ex->vk[j];
        if (e[k] == 0) {
            continue;
        }
        const len_t hi = ex->bs[k+1];
        for (len_t l0 = ex->bs[k]; l0 < hi; l0 += 64) {
            uint64_t bits = fr_reducer_candidates(&ex->v, l0,
                    hi - l0 < 64 ? hi : l0 + 64, ns, nv);
            while (bits != 0) {
                const len_t l = l0 + (len_t)__builtin_ctzll(bits);
                bits &= bits - 1;
                if (exp_is_multiple(e, ex->v.ev + (unsigned long)l * evl, evl)) {
                    return 1;
                }
            }
        }
    }
    return 0;
}

/* the rows of the multiples of basis elements are the same in many
 * rounds of F4. If the terms of the rows are kept in the hash table of the
 * basis, rows already made are copied from a cache instead of looking up
 * their terms in the hash table. */
#define RC_MAX_BYTES (1ULL << 29)

static inline uint64_t rc_key(
        const len_t bi,
        const exp_t * const em,
        const len_t evl
        )
{
    uint64_t h = 0x9E3779B97F4A7C15ULL * ((uint64_t)bi + 1);
    for (len_t k = 0; k < evl; ++k) {
        h = (h ^ em[k]) * 0x100000001B3ULL;
        h ^= h >> 29;
    }
    return h;
}

/* returns the entry of the row of em * bs->hm[bi] or -1 */
static inline int64_t rc_find(
        const rc_t * const rc,
        const uint64_t key,
        const len_t bi,
        const exp_t * const em,
        const len_t evl
        )
{
    uint64_t p = key & rc->smask;
    while (rc->slot[p] != 0) {
        const uint64_t e = rc->slot[p] - 1;
        if (rc->key[e] == key && rc->bi[e] == bi
                && memcmp(rc->em + e * evl, em, evl * sizeof(exp_t)) == 0) {
            return (int64_t)e;
        }
        p = (p + 1) & rc->smask;
    }
    return -1;
}

static void rc_insert(
        rc_t *rc,
        const uint64_t key,
        const len_t bi,
        const exp_t * const em,
        const len_t evl,
        const hm_t * const row
        )
{
    if (rc->bytes > RC_MAX_BYTES) {
        return;
    }
    if (rc->nr == rc->esz) {
        rc->esz *= 2;
        rc->key = realloc(rc->key, rc->esz * sizeof(uint64_t));
        rc->ids = realloc(rc->ids, rc->esz * sizeof(hm_t *));
        rc->bi  = realloc(rc->bi, rc->esz * sizeof(len_t));
        rc->em  = realloc(rc->em, rc->esz * evl * sizeof(exp_t));
    }
    if (2 * (rc->nr + 1) > rc->smask) {
        const uint64_t ns = 2 * (rc->smask + 1);
        free(rc->slot);
        rc->slot  = calloc(ns, sizeof(uint32_t));
        rc->smask = ns - 1;
        for (uint64_t e = 0; e < rc->nr; ++e) {
            uint64_t p = rc->key[e] & rc->smask;
            while (rc->slot[p] != 0) {
                p = (p + 1) & rc->smask;
            }
            rc->slot[p] = (uint32_t)(e + 1);
        }
    }
    const uint64_t e = rc->nr++;
    const len_t len  = row[LENGTH];
    hm_t *ids = (hm_t *)malloc((unsigned long)len * sizeof(hm_t));
    memcpy(ids, row + OFFSET, (unsigned long)len * sizeof(hm_t));
    rc->bytes += (uint64_t)len * sizeof(hm_t);
    rc->key[e] = key;
    rc->ids[e] = ids;
    rc->bi[e]  = bi;
    memcpy(rc->em + e * evl, em, evl * sizeof(exp_t));
    uint64_t p = key & rc->smask;
    while (rc->slot[p] != 0) {
        p = (p + 1) & rc->smask;
    }
    rc->slot[p] = (uint32_t)(e + 1);
}

/* as multiplied_polys_to_matrix_rows() for the multiples of the basis
 * elements bi[i] if sht keeps its terms over the rounds */
static void cached_multiplied_polys_to_matrix_rows(
        md_t *md,
        hm_t **rows,
        const len_t nr,
        const len_t * const bi,
        val_t *hs,
        exp_t *ems,
        hm_t **polys,
        ht_t *sht,
        const ht_t * const bht
        )
{
    len_t i, nm = 0;
    const len_t evl = bht->evl;
    if (md->rc == NULL) {
        rc_t *rc  = (rc_t *)calloc(1, sizeof(rc_t));
        rc->esz   = 1024;
        rc->smask = 4095;
        rc->slot  = (uint32_t *)calloc(rc->smask + 1, sizeof(uint32_t));
        rc->key   = (uint64_t *)malloc(rc->esz * sizeof(uint64_t));
        rc->ids   = (hm_t **)malloc(rc->esz * sizeof(hm_t *));
        rc->bi    = (len_t *)malloc(rc->esz * sizeof(len_t));
        rc->em    = (exp_t *)malloc(rc->esz * evl * sizeof(exp_t));
        md->rc    = rc;
    }
    rc_t *rc = md->rc;
    uint64_t *keys  = (uint64_t *)malloc((unsigned long)nr * sizeof(uint64_t));
    len_t *miss     = (len_t *)malloc((unsigned long)nr * sizeof(len_t));
    hm_t **hrows    = (hm_t **)malloc((unsigned long)nr * sizeof(hm_t *));
    len_t nh = 0;
    for (i = 0; i < nr; ++i) {
        keys[i] = rc_key(bi[i], ems + (unsigned long)i * evl, evl);
        const int64_t e = rc_find(rc, keys[i], bi[i],
                ems + (unsigned long)i * evl, evl);
        rc->tries++;
        if (e < 0) {
            miss[nm++] = i;
            continue;
        }
        rc->hits++;
        const hm_t *poly = polys[i];
        hm_t *row = (hm_t *)malloc((unsigned long)(poly[LENGTH] + OFFSET)
                * sizeof(hm_t));
        row[COEFFS]  = poly[COEFFS];
        row[PRELOOP] = poly[PRELOOP];
        row[LENGTH]  = poly[LENGTH];
        memcpy(row + OFFSET, rc->ids[e], (unsigned long)poly[LENGTH]
                * sizeof(hm_t));
        rows[i]      = row;
        hrows[nh++]  = row;
    }
    add_matrix_columns(sht, hrows, nh, md->nthrds);
    free(hrows);
    if (nm > 0) {
        hm_t **mrows  = (hm_t **)malloc((unsigned long)nm * sizeof(hm_t *));
        val_t *mhs    = (val_t *)malloc((unsigned long)nm * sizeof(val_t));
        exp_t *mems   = (exp_t *)malloc((unsigned long)nm * evl * sizeof(exp_t));
        hm_t **mpolys = (hm_t **)malloc((unsigned long)nm * sizeof(hm_t *));
        for (i = 0; i < nm; ++i) {
            mhs[i] = hs[miss[i]];
            memcpy(mems + (unsigned long)i * evl,
                    ems + (unsigned long)miss[i] * evl, evl * sizeof(exp_t));
            mpolys[i] = polys[miss[i]];
        }
        multiplied_polys_to_matrix_rows(mrows, nm, mhs, mems, mpolys, sht,
                bht, md->nthrds);
        for (i = 0; i < nm; ++i) {
            rows[miss[i]] = mrows[i];
            rc_insert(rc, keys[miss[i]], bi[miss[i]],
                    ems + (unsigned long)miss[i] * evl, evl, mrows[i]);
        }
        free(mrows);
        free(mhs);
        free(mems);
        free(mpolys);
    }
    free(keys);
    free(miss);
}

/* rows shorter than this are not kept, see sig_cached_multiplied_polys() */
#define RC_SIG_MIN_LEN 64

/* as multiplied_polys_to_matrix_rows() for the signature-based rounds.
 * Their symbolic hash table sht is emptied after each round, so the rows are
 * kept with the terms in cht, a hash table which keeps its terms over the
 * rounds. map[c] is the position in sht of the term c of cht in this round,
 * 0 if it is not in sht yet, so a row of the cache is copied through map
 * without looking up its terms in sht. map has to be zeroed in each round, it
 * grows with cht */
static void sig_cached_multiplied_polys(
        md_t *md,
        hm_t **rows,
        const len_t nr,
        const len_t * const bi,
        val_t *hs,
        exp_t *ems,
        hm_t **polys,
        ht_t *sht,
        const ht_t * const bht,
        ht_t *cht,
        hi_t **map,
        hl_t *msz
        )
{
    len_t i;
    const len_t evl = bht->evl;
    if (md->rc == NULL) {
        rc_t *rc  = (rc_t *)calloc(1, sizeof(rc_t));
        rc->esz   = 1024;
        rc->smask = 4095;
        rc->slot  = (uint32_t *)calloc(rc->smask + 1, sizeof(uint32_t));
        rc->key   = (uint64_t *)malloc(rc->esz * sizeof(uint64_t));
        rc->ids   = (hm_t **)malloc(rc->esz * sizeof(hm_t *));
        rc->bi    = (len_t *)malloc(rc->esz * sizeof(len_t));
        rc->em    = (exp_t *)malloc(rc->esz * evl * sizeof(exp_t));
        md->rc    = rc;
    }
    rc_t *rc = md->rc;
    /* the rows made in the last 1000 tries are hit less than 4 of 10 times:
     * the terms are not kept any more, looking them up in cht and copying
     * them costs more than it saves */
    if (rc->tries - rc->wtries >= 1000) {
        rc->off = rc->off || (rc->tries >= 3000
                && 10 * (rc->hits - rc->whits) < 4 * (rc->tries - rc->wtries));
        rc->wtries = rc->tries;
        rc->whits  = rc->hits;
    }
    /* rows made in cht (miss) or in sht directly */
    len_t *miss     = (len_t *)malloc((unsigned long)nr * sizeof(len_t));
    len_t *direct   = (len_t *)malloc((unsigned long)nr * sizeof(len_t));
    uint64_t *keys  = (uint64_t *)malloc((unsigned long)nr * sizeof(uint64_t));
    /* the terms in cht of the rows made, NULL for the direct ones */
    const hm_t **src = (const hm_t **)calloc((unsigned long)nr, sizeof(hm_t *));
    len_t nm = 0, nd = 0;
    for (i = 0; i < nr; ++i) {
        const exp_t * const em = ems + (unsigned long)i * evl;
        if (polys[i][LENGTH] < RC_SIG_MIN_LEN || rc->bytes > RC_MAX_BYTES
                || rc->off) {
            direct[nd++] = i;
            continue;
        }
        keys[i] = rc_key(bi[i], em, evl);
        const int64_t e = rc_find(rc, keys[i], bi[i], em, evl);
        rc->tries++;
        if (e < 0) {
            miss[nm++] = i;
        } else {
            rc->hits++;
            src[i] = rc->ids[e];
        }
    }
    hm_t **mrows = NULL;
    if (nm > 0) {
        mrows         = (hm_t **)malloc((unsigned long)nm * sizeof(hm_t *));
        val_t *mhs    = (val_t *)malloc((unsigned long)nm * sizeof(val_t));
        exp_t *mems   = (exp_t *)malloc((unsigned long)nm * evl * sizeof(exp_t));
        hm_t **mpolys = (hm_t **)malloc((unsigned long)nm * sizeof(hm_t *));
        for (i = 0; i < nm; ++i) {
            mhs[i] = hs[miss[i]];
            memcpy(mems + (unsigned long)i * evl,
                    ems + (unsigned long)miss[i] * evl, evl * sizeof(exp_t));
            mpolys[i] = polys[miss[i]];
        }
        multiplied_polys_to_matrix_rows(mrows, nm, mhs, mems, mpolys, cht,
                bht, md->nthrds);
        for (i = 0; i < nm; ++i) {
            const uint64_t nr0 = rc->nr;
            rc_insert(rc, keys[miss[i]], bi[miss[i]],
                    ems + (unsigned long)miss[i] * evl, evl, mrows[i]);
            /* the cache may be full, then the row made is used and freed */
            src[miss[i]] = rc->nr > nr0 ? rc->ids[nr0] : mrows[i] + OFFSET;
        }
        free(mhs);
        free(mems);
        free(mpolys);
    }
    if (*msz < cht->eld) {
        const hl_t nsz = 2 * cht->eld;
        *map = (hi_t *)realloc(*map, (unsigned long)nsz * sizeof(hi_t));
        memset(*map + *msz, 0, (unsigned long)(nsz - *msz) * sizeof(hi_t));
        *msz = nsz;
    }
    hi_t *mp = *map;
    for (i = 0; i < nr; ++i) {
        if (src[i] == NULL) {
            continue;
        }
        const hm_t *poly = polys[i];
        const len_t len  = poly[LENGTH];
        hm_t *row = (hm_t *)malloc((unsigned long)(len + OFFSET)
                * sizeof(hm_t));
        row[COEFFS]  = poly[COEFFS];
        row[PRELOOP] = poly[PRELOOP];
        row[LENGTH]  = len;
        const hm_t * const ids = src[i];
        for (len_t l = 0; l < len; ++l) {
            hi_t c = mp[ids[l]];
            if (c == 0) {
                if (sht->eld >= sht->esz) {
                    enlarge_hash_table(sht);
                }
                c = insert_in_hash_table(cht->ev[ids[l]], sht);
                mp[ids[l]] = c;
            }
            row[OFFSET + l] = c;
        }
        rows[i] = row;
    }
    for (i = 0; i < nm; ++i) {
        free(mrows[i]);
    }
    free(mrows);
    free(keys);
    free(src);
    free(miss);
    if (nd > 0) {
        hm_t **drows  = (hm_t **)malloc((unsigned long)nd * sizeof(hm_t *));
        val_t *dhs    = (val_t *)malloc((unsigned long)nd * sizeof(val_t));
        exp_t *dems   = (exp_t *)malloc((unsigned long)nd * evl * sizeof(exp_t));
        hm_t **dpolys = (hm_t **)malloc((unsigned long)nd * sizeof(hm_t *));
        for (i = 0; i < nd; ++i) {
            dhs[i] = hs[direct[i]];
            memcpy(dems + (unsigned long)i * evl,
                    ems + (unsigned long)direct[i] * evl, evl * sizeof(exp_t));
            dpolys[i] = polys[direct[i]];
        }
        multiplied_polys_to_matrix_rows(drows, nd, dhs, dems, dpolys, sht, bht,
                md->nthrds);
        for (i = 0; i < nd; ++i) {
            rows[direct[i]] = drows[i];
        }
        free(drows);
        free(dhs);
        free(dems);
        free(dpolys);
    }
    free(direct);
}


/* The reducer of a monomial found in an earlier round, if the hash table of
 * the basis keeps the monomials over the rounds (sht == bht): it stays
 * the one of the search unless its element is redundant by now or an
 * element made since divides the monomial and is not longer, the elements
 * made since are the last ones in bs->lmps. Returns the position of the
 * reducer in bs->lm plus 1, 0 if there is none, and -1 if the search has
 * to be done again. posof[e] is that position plus 1 of the element e. */
static inline int64_t rdc_lookup(
        const bs_t * const bs,
        const md_t * const md,
        const hm_t m,
        const ht_t * const sht,
        const len_t * const posof
        )
{
    if (m >= md->rdc_sz || md->rdc_stamp[m] == 0) {
        return -1;
    }
    const len_t stamp = md->rdc_stamp[m] - 1;
    const len_t ent   = md->rdc_red[m];
    len_t clen        = (len_t)-1;
    int64_t ret       = 0;
    if (ent != 0) {
        if (posof[ent-1] == 0) {
            return -1;
        }
        ret  = posof[ent-1];
        clen = bs->hm[ent-1][LENGTH];
    }
    /* the first of the elements made since */
    len_t lo = 0, hi = bs->lml;
    while (lo < hi) {
        const len_t mid = lo + (hi - lo) / 2;
        if (bs->lmps[mid] < stamp) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if (lo == bs->lml) {
        return ret;
    }
    const sdm_t ns = ~sht->hd[m].sdm;
    const exp_t * const e = sht->ev[m];
    const len_t evl = bs->ht->evl;
    for (len_t i = lo; i < bs->lml; ++i) {
        if (bs->lm[i] & ns) {
            continue;
        }
        const hm_t * const b = bs->hm[bs->lmps[i]];
        if (b[LENGTH] <= clen
                && exp_is_multiple(e, bs->ht->ev[b[OFFSET]], evl)) {
            return -1;
        }
    }
    return ret;
}

static void symbolic_preprocessing(
        mat_t *mat,
        bs_t *bs,
        md_t *md
        )
{
    hl_t i;
    len_t j, k;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* at the moment we have as many reducers as we have different lcms */
    len_t nrr = mat->nc;

    ht_t *sht = round_hash_table(bs, md);
    ht_t *bht = bs->ht;

    const len_t evl   = bht->evl;
    const len_t onrr  = mat->nc;
    /* the columns are the entries of sht or, if sht collects the columns
     * of the matrix, those in sht->cl */
    const int ncl     = sht->cl != NULL;
    /* for the columns already present we have to check whether they are
     * already handled (e.g. lcms of the selected pairs), the columns added
     * here are always new */
    const hl_t oesld  = ncl ? sht->cld : sht->eld;
    while (mat->sz <= nrr + oesld) {
        mat->sz *=  2;
        mat->rr =   realloc(mat->rr, (unsigned long)mat->sz * sizeof(hm_t *));
        if (mat->rr == NULL) {
            fprintf(ERRSTREAM, "Allocating memory for matrix failed,\n");
            fprintf(ERRSTREAM, "segmentation fault will follow.\n");
        }
    }

    /* note that we have already counted the different lcms, i.e.
     * ncols until this step. moreover, we have also already marked
     * the corresponding hash indices to represent lead terms. so
     * we only have to do the bookkeeping for newly added reducers
     * in the following.
     *
     * we handle the columns in waves: all columns not yet handled are
     * collected, their reducers are searched in parallel, then the
     * reducer rows are generated, adding new columns for the next wave.
     * the rows and new columns are generated in the same order as when
     * handling one column after the other. */
    len_t sz    = 0;
    hm_t *cols  = NULL;
    len_t *red  = NULL;
    hm_t **polys  = NULL;
    val_t *hs     = NULL;
    exp_t *ems    = NULL;

    red_idx_t ri;
    fr_ex_t exi;
    fr_red_idx_t fri;
    if (md->zz != 0) {
        initialize_reducer_index(&ri, bs, md->zz);
    } else {
        fr_initialize_reducer_index(&fri, bs);
        fr_ex_initialize(&exi, bs);
    }

    /* the reducers of the monomials found in earlier rounds */
    const int use_rdc = md->zz == 0 && sht == bht && sht->cl != NULL
        && md->trace_level == NO_TRACER && !md->in_final_reduction_step;
    len_t *posof = NULL;
    if (use_rdc) {
        if (md->rdc_sz < sht->esz + 1) {
            const hl_t ns = sht->esz + 1;
            md->rdc_stamp = (uint32_t *)realloc(md->rdc_stamp, (unsigned long)ns * sizeof(uint32_t));
            md->rdc_red   = (len_t *)realloc(md->rdc_red, (unsigned long)ns * sizeof(len_t));
            memset(md->rdc_stamp + md->rdc_sz, 0, (unsigned long)(ns - md->rdc_sz) * sizeof(uint32_t));
            memset(md->rdc_red + md->rdc_sz, 0, (unsigned long)(ns - md->rdc_sz) * sizeof(len_t));
            md->rdc_sz = ns;
        }
        posof = (len_t *)calloc((unsigned long)bs->ld + 1, sizeof(len_t));
        for (len_t q = 0; q < bs->lml; ++q) {
            posof[bs->lmps[q]] = q + 1;
        }
    }

    hl_t lo = ncl ? 0 : 1;
    while (lo < (ncl ? sht->cld : sht->eld)) {
        const hl_t hi = ncl ? sht->cld : sht->eld;
        if (sz < hi - lo) {
            sz    = hi - lo;
            cols  = realloc(cols, (unsigned long)sz * sizeof(hm_t));
            red   = realloc(red, (unsigned long)sz * sizeof(len_t));
            polys = realloc(polys, (unsigned long)sz * sizeof(hm_t *));
            hs    = realloc(hs, (unsigned long)sz * sizeof(val_t));
            ems   = realloc(ems, (unsigned long)sz * evl * sizeof(exp_t));
        }
        len_t nc = 0;
        if (ncl) {
            /* the columns of the lcms have idx 2 */
            for (i = lo; i < hi; ++i) {
                const hi_t m = sht->cl[i];
                if (sht->hd[m].idx == 1) {
                    mat->nc++;
                    cols[nc++] = m;
                }
            }
        } else {
            for (i = lo; i < hi; ++i) {
                if (i >= oesld || !sht->hd[i].idx) {
                    sht->hd[i].idx = 1;
                    mat->nc++;
                    cols[nc++] = i;
                }
            }
        }
        if (md->run_deadline != 0 && cputime() > md->run_deadline) {
            md->deadline_hit = 1;
            break;
        }
        int hit = 0;
#pragma omp parallel for num_threads(md->nthrds) \
        private(j) schedule(dynamic, 32) if (md->nthrds > 1 && nc > 64)
        for (j = 0; j < nc; ++j) {
            if (md->run_deadline != 0) {
                /* the run is given up past its deadline */
                if (__atomic_load_n(&hit, __ATOMIC_RELAXED)) {
                    red[j] = 0;
                    continue;
                }
                if ((j & 255) == 0 && cputime() > md->run_deadline) {
                    __atomic_store_n(&hit, 1, __ATOMIC_RELAXED);
                    red[j] = 0;
                    continue;
                }
            }
            if (use_rdc) {
                const int64_t r = rdc_lookup(bs, md, cols[j], sht, posof);
                if (r >= 0) {
                    red[j] = (len_t)r;
                    continue;
                }
            }
            if (md->zz != 0) {
                red[j] = find_reducer(bs, &ri, cols[j], sht);
            } else if (!fr_ex_has_divisor(&exi, sht->hd[cols[j]].sdm,
                        sht->ev[cols[j]])) {
                red[j] = 0;
            } else {
                red[j] = fr_find_reducer(bs, &fri, cols[j], sht);
            }
        }
        if (use_rdc && !hit) {
            /* the reducers are checked against all elements made so far */
            for (j = 0; j < nc; ++j) {
                if (cols[j] < md->rdc_sz) {
                    md->rdc_stamp[cols[j]] = (uint32_t)bs->ld + 1;
                    md->rdc_red[cols[j]]   = red[j] == 0 ? 0 : bs->lmps[red[j]-1] + 1;
                }
            }
        }
        if (hit) {
            md->deadline_hit = 1;
            break;
        }
        len_t nr = 0;
        for (j = 0; j < nc; ++j) {
            if (red[j] == 0) {
                continue;
            }
            const hm_t m        = cols[j];
            const bl_t bi       = bs->lmps[red[j]-1];
            const hm_t *b       = bs->hm[bi];
            const exp_t *e      = sht->ev[m];
            const exp_t *f      = bht->ev[b[OFFSET]];
            exp_t *em           = ems + (unsigned long)nr * evl;
            for (k = 0; k < evl; ++k) {
                em[k] = (exp_t)(e[k]-f[k]);
            }
            hs[nr]    = sht->hd[m].val - bht->hd[b[OFFSET]].val;
            polys[nr] = (hm_t *)b;
            /* we need the basis index for tracing */
            red[nr]   = bi;
            sht->hd[m].idx  = 2;
            nr++;
        }
        while (mat->sz <= nrr + nr) {
            mat->sz *=  2;
            mat->rr =   realloc(mat->rr, (unsigned long)mat->sz * sizeof(hm_t *));
            if (mat->rr == NULL) {
                fprintf(ERRSTREAM, "Allocating memory for matrix failed,\n");
                fprintf(ERRSTREAM, "segmentation fault will follow.\n");
            }
        }
        /* track trace information ? */
        hi_t *mhs = NULL;
        if (md->trace_level == LEARN_TRACER) {
            mhs = (hi_t *)malloc((unsigned long)nr * sizeof(hi_t));
            for (j = 0; j < nr; ++j) {
                if (bht->eld >= bht->esz-1) {
                    enlarge_hash_table(bht);
                }
#if PARALLEL_HASHING
                mhs[j]  = check_insert_in_hash_table(
                        ems + (unsigned long)j * evl, hs[j], bht);
#else
                mhs[j]  = insert_in_hash_table(
                        ems + (unsigned long)j * evl, bht);
#endif
            }
        }
        if (md->run_deadline != 0 && cputime() > md->run_deadline) {
            /* the wave is not built */
            md->deadline_hit = 1;
            break;
        }
        if (sht->cl != NULL && md->zz == 0 && !md->in_final_reduction_step
                && md->trace_level == NO_TRACER && !bht->boolean
                && (bht->mvt == NULL || md->nthrds == 1)) {
            /* with the products by a variable in bht->mvt and several
             * threads making the rows again is cheaper than keeping them */
            cached_multiplied_polys_to_matrix_rows(md, mat->rr + nrr, nr, red,
                    hs, ems, polys, sht, bht);
        } else {
            multiplied_polys_to_matrix_rows(mat->rr + nrr, nr, hs, ems, polys,
                    sht, bht, md->nthrds);
        }
        if (md->zz != 0) {
            for (j = 0; j < nr; ++j) {
                mat->rr[nrr+j][BINDEX]  = red[j];
            }
        }
        if (md->run_deadline != 0 && cputime() > md->run_deadline) {
            md->deadline_hit = 1;
            nrr += nr;
            break;
        }
        if (md->trace_level == LEARN_TRACER) {
            for (j = 0; j < nr; ++j) {
                mat->rr[nrr+j][BINDEX]  = red[j];
                mat->rr[nrr+j][MULT]    = mhs[j];
            }
            free(mhs);
        }
        nrr +=  nr;
        lo  =   hi;
    }
    if (md->zz != 0) {
        free_reducer_index(&ri);
    } else {
        fr_free_reducer_index(&fri);
        fr_ex_free(&exi);
    }
    free(posof);
    free(cols);
    free(red);
    free(polys);
    free(hs);
    free(ems);
    /* realloc to real size */
    mat->rr   =   realloc(mat->rr, (unsigned long)nrr * sizeof(hm_t *));
    mat->nr   +=  nrr - onrr;
    mat->nrl  =   mat->nr - nrr;
    mat->nru  =   nrr;
    mat->sz   =   mat->nr;

    /* initialize memory for reducer bit arrays for tracing information */
    mat->rbal = 0;
    mat->rba  = NULL;
    if (md->trace_level == LEARN_TRACER) {
        allocate_reducer_bit_arrays(mat);
    }

    /* statistics */
    md->max_sht_size  = md->max_sht_size > sht->esz ?
        md->max_sht_size : sht->esz;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    md->symbol_ctime  +=  ct1 - ct0;
    md->symbol_rtime  +=  rt1 - rt0;
}

/* allocates the data for storing the matrices of the trace when the
 * learning phase is done */
static void initialize_trace_cache(
        trace_t *tr,
        const md_t * const md
        )
{
    len_t i;

    tr->tc  = (tc_t **)calloc((unsigned long)(tr->ltd + tr->fin), sizeof(tc_t *));
    /* the basis grows by the new leading monomials of each round; the
     * final reduction may use more elements, e.g. those of the trace of a
     * signature-based run, which has no rounds of F4 */
    tr->bsz = md->ngens;
    for (i = 0; i < tr->ltd; ++i) {
        tr->bsz += tr->td[i].nlm;
    }
    if (tr->fin) {
        const td_t * const td = tr->td + tr->ltd;
        for (i = 0; i < td->rld; i += 2) {
            tr->bsz = td->rri[i] >= tr->bsz ? td->rri[i] + 1 : tr->bsz;
        }
        for (i = 0; i < td->tld; i += 2) {
            tr->bsz = td->tri[i] >= tr->bsz ? td->tri[i] + 1 : tr->bsz;
        }
    }
    tr->bsp   = (hm_t **)calloc((unsigned long)tr->bsz, sizeof(hm_t *));
    tr->tceld = 0;
}

/* prepares the use of the matrices stored in the trace when applying
 * the trace for a new prime */
static void start_trace_cache(
        md_t *md,
        const bs_t * const bs
        )
{
    trace_t *tr = md->tr;

    md->tc_state  = 0;
    md->tcoff     = 1;
    md->tcok      = NULL;
    if (tr->tc == NULL) {
        return;
    }
    /* the stored data refers to the basis hash table at the start of the
     * application, it is not valid if this table has changed, unless the
     * applications share the table or a copy of it: its entries are only
     * added, never moved */
    hl_t eld = __sync_val_compare_and_swap(&(tr->tceld), 0, bs->ht->eld);
    if (!bs->ght && !bs->hcp && eld != 0 && eld != bs->ht->eld) {
        return;
    }
    md->tcoff = 0;
    md->tcok  = (int8_t *)calloc((unsigned long)tr->bsz, sizeof(int8_t));
}

/* Checks if the basis elements of the rows ri[0], ri[2], ... have the
 * same supports as the reference supports stored in the trace, missing
 * reference supports are taken from bs. */
static int basis_supports_agree_with_trace(
        md_t *md,
        const len_t * const ri,
        const len_t ld,
        const bs_t * const bs
        )
{
    len_t i;

    trace_t *tr = md->tr;
    int8_t *ok  = md->tcok;

    for (i = 0; i < ld; i += 2) {
        const len_t bi = ri[i];
        if (ok[bi] == 0) {
            const hm_t * const b = bs->hm[bi];
            const len_t len      = b[LENGTH];
            hm_t *r              = __atomic_load_n(tr->bsp + bi,
                    __ATOMIC_ACQUIRE);
            if (r == NULL) {
                r = (hm_t *)malloc((unsigned long)(len+2) * sizeof(hm_t));
                r[0] = len;
                r[1] = b[COEFFS];
                memcpy(r+2, b+OFFSET, (unsigned long)len * sizeof(hm_t));
                if (__sync_bool_compare_and_swap(&(tr->bsp[bi]), NULL, r)) {
                    ok[bi] = 1;
                    continue;
                }
                /* another prime was faster */
                free(r);
                r = __atomic_load_n(tr->bsp + bi, __ATOMIC_ACQUIRE);
            }
            ok[bi] = (r[0] == len && r[1] == b[COEFFS]
                    && memcmp(r+2, b+OFFSET,
                        (unsigned long)len * sizeof(hm_t)) == 0) ? 1 : 2;
        }
        if (ok[bi] == 2) {
            return 0;
        }
    }
    return 1;
}

/* The matrices stored in the trace are compressed: all row entries are
 * written as varints, column indices as zigzag encoded differences to
 * the previous column index of the row. In the header LENGTH comes
 * first, so the length of a row can be read without decoding it. */
static inline uint8_t *write_varint(
        uint8_t *p,
        uint32_t v
        )
{
    while (v >= 0x80) {
        *p++ = (uint8_t)(v | 0x80);
        v >>= 7;
    }
    *p++ = (uint8_t)v;
    return p;
}

static inline const uint8_t *read_varint(
        const uint8_t *p,
        uint32_t *v
        )
{
    uint32_t r = *p & 0x7f;
    int s      = 7;
    while (*p++ & 0x80) {
        r |= (uint32_t)(*p & 0x7f) << s;
        s += 7;
    }
    *v = r;
    return p;
}

static inline unsigned long varint_size(
        uint32_t v
        )
{
    unsigned long n = 1;
    while (v >= 0x80) {
        v >>= 7;
        ++n;
    }
    return n;
}

/* column indices are smaller than 2^31, so their differences fit into
 * an int32_t */
static inline uint32_t zigzag(
        const hm_t c,
        const hm_t prev
        )
{
    const int32_t d = (int32_t)(c - prev);
    return ((uint32_t)d << 1) ^ (uint32_t)(d >> 31);
}

static unsigned long compressed_row_size(
        const hm_t * const row
        )
{
    len_t j;
    hm_t prev        = 0;
    const len_t len  = row[LENGTH]+OFFSET;
    unsigned long sz = 0;

    for (j = 0; j < OFFSET; ++j) {
        sz += varint_size(row[j]);
    }
    for (j = OFFSET; j < len; ++j) {
        sz    += varint_size(zigzag(row[j], prev));
        prev  =  row[j];
    }
    return sz;
}

static uint8_t *compress_row(
        uint8_t *p,
        const hm_t * const row
        )
{
    len_t j;
    hm_t prev       = 0;
    const len_t len = row[LENGTH]+OFFSET;

    p = write_varint(p, row[LENGTH]);
    for (j = 0; j < LENGTH; ++j) {
        p = write_varint(p, row[j]);
    }
    for (j = OFFSET; j < len; ++j) {
        p     = write_varint(p, zigzag(row[j], prev));
        prev  = row[j];
    }
    return p;
}

/* bytes of the rows of the matrices stored uncompressed in the trace
 * cache: decompressing the rows takes up to a tenth of the time of the
 * application of the trace, the first matrices are therefore stored as
 * they are, this bounds the additional memory usage */
#define TC_RAW_MAX ((unsigned long)64 << 20)

/* TC_RAW_MAX, or the number of bytes given by the environment variable
 * NEOGB_TC_RAW_MAX, which the tests set to store all matrices compressed */
static unsigned long tc_raw_max(
        void
        )
{
    static unsigned long m = 0;
    static int set = 0;
    if (!__atomic_load_n(&set, __ATOMIC_ACQUIRE)) {
        const char *e = getenv("NEOGB_TC_RAW_MAX");
        m = e != NULL ? strtoul(e, NULL, 10) : TC_RAW_MAX;
        __atomic_store_n(&set, 1, __ATOMIC_RELEASE);
    }
    return m;
}

/* the length of the row of index i of the cached matrix tc */
static inline len_t cached_row_length(
        const tc_t * const tc,
        const len_t i
        )
{
    uint32_t len;
    if (tc->raw) {
        return ((const hm_t *)(tc->rows + tc->ro[i]))[LENGTH];
    }
    read_varint(tc->rows + tc->ro[i], &len);
    return len;
}

static void decompress_row(
        hm_t *row,
        const uint8_t *p
        )
{
    len_t j;
    uint32_t v;
    hm_t prev = 0;

    p = read_varint(p, &v);
    row[LENGTH] = v;
    for (j = 0; j < LENGTH; ++j) {
        p = read_varint(p, row+j);
    }
    const len_t len = row[LENGTH]+OFFSET;
    for (j = OFFSET; j < len; ++j) {
        /* most differences fit into one byte */
        v = *p;
        if (v < 0x80) {
            ++p;
        } else {
            p = read_varint(p, &v);
        }
        prev    += (v >> 1) ^ (0 - (v & 1));
        row[j]  =  prev;
    }
}

/* generates the matrix of the current round from the matrix stored
 * in the trace */
static void matrix_from_trace_cache(
        mat_t *mat,
        const tc_t * const tc,
        const td_t * const td,
        const int32_t nthrds
        )
{
    len_t i;
    uint32_t len;
    unsigned long sz = 0;

    const len_t nru = tc->nru;
    const len_t nr  = tc->nru + tc->nrl;

    mat->rr   = (hm_t **)malloc((unsigned long)nru * sizeof(hm_t *));
    mat->tr   = (hm_t **)malloc((unsigned long)tc->nrl * sizeof(hm_t *));
    mat->rba  = (rba_t **)malloc((unsigned long)tc->nrl * sizeof(rba_t *));
    /* the linear algebra reads the reducer rows stored uncompressed with
     * the positions of their coefficients in place, see tc_t, otherwise
     * they are handed over to it in one block */
    mat->rcf  = tc->rcf;
    mat->rin  = tc->rcf != NULL && tc->raw;
    if (mat->rin) {
        for (i = 0; i < nru; ++i) {
            mat->rr[i] = (hm_t *)(tc->rows + tc->ro[i]);
        }
    } else {
        for (i = 0; i < nru; ++i) {
            sz += cached_row_length(tc, i)+OFFSET;
        }
        mat->rrb  = (hm_t *)malloc(sz * sizeof(hm_t));
        sz = 0;
        for (i = 0; i < nru; ++i) {
            mat->rr[i] = mat->rrb + sz;
            sz += cached_row_length(tc, i)+OFFSET;
        }
    }
    for (i = 0; i < tc->nrl; ++i) {
        len = cached_row_length(tc, nru+i);
        mat->tr[i]  = (hm_t *)malloc((unsigned long)(len+OFFSET) * sizeof(hm_t));
        mat->rba[i] = td->rba[i];
    }
    const len_t i0 = mat->rin ? nru : 0;
#pragma omp parallel for num_threads(nthrds) private(i) schedule(dynamic, 64)
    for (i = i0; i < nr; ++i) {
        if (tc->raw) {
            memcpy(i < nru ? mat->rr[i] : mat->tr[i-nru],
                    tc->rows + tc->ro[i], tc->ro[i+1] - tc->ro[i]);
        } else {
            decompress_row(i < nru ? mat->rr[i] : mat->tr[i-nru],
                    tc->rows + tc->ro[i]);
        }
    }
    mat->nru  = tc->nru;
    mat->nrl  = tc->nrl;
    mat->nr   = mat->sz = mat->nru + mat->nrl;
    mat->ncl  = tc->ncl;
    mat->ncr  = tc->ncr;
    mat->nc   = mat->ncl + mat->ncr;
}

/* stores the matrix of the current round, already converted to column
 * indices, in the trace */
static void store_matrix_in_trace_cache(
        trace_t *tr,
        const len_t idx,
        const mat_t * const mat,
        const ht_t * const sht,
        const hi_t * const hcm,
        const bs_t * const bs,
        const md_t * const md
        )
{
    len_t i;

    const len_t nru = mat->nru;
    const len_t nr  = mat->nru + mat->nrl;

    tc_t *tc  = (tc_t *)malloc(sizeof(tc_t));
    tc->ro    = (unsigned long *)malloc((unsigned long)(nr+1)
            * sizeof(unsigned long));
    unsigned long rsz = 0;
    for (i = 0; i < nr; ++i) {
        rsz += (unsigned long)((i < nru ? mat->rr[i] : mat->tr[i-nru])[LENGTH]
                + OFFSET) * sizeof(hm_t);
    }
    tc->raw   = __atomic_add_fetch(&(tr->tcraw), rsz, __ATOMIC_RELAXED)
        <= tc_raw_max();
    /* with the exact sparse linear algebra the reducer rows are stored
     * with the positions of their coefficients in the matrix, see tc_t;
     * the sizes of the compressed rows depend on them */
    tc->rcf   = NULL;
    if (md->laopt == 2) {
        tc->rcf = (hm_t *)malloc((unsigned long)(nru + 1) * sizeof(hm_t));
    }
    tc->ro[0] = 0;
    for (i = 0; i < nr; ++i) {
        hm_t * const row = i < nru ? mat->rr[i] : mat->tr[i-nru];
        const hm_t cf    = row[COEFFS];
        if (tc->rcf != NULL && i < nru) {
            row[COEFFS] = mat->nrl + i;
        }
        tc->ro[i+1] = tc->ro[i] + (tc->raw ?
                (unsigned long)(row[LENGTH]+OFFSET) * sizeof(hm_t)
                : compressed_row_size(row));
        row[COEFFS] = cf;
    }
    tc->rows  = (uint8_t *)malloc(tc->ro[nr]);
    for (i = 0; i < nr; ++i) {
        hm_t * const row = i < nru ? mat->rr[i] : mat->tr[i-nru];
        const hm_t cf    = row[COEFFS];
        if (tc->rcf != NULL && i < nru) {
            tc->rcf[i]  = cf;
            row[COEFFS] = mat->nrl + i;
        }
        if (tc->raw) {
            memcpy(tc->rows + tc->ro[i], row, tc->ro[i+1] - tc->ro[i]);
        } else {
            compress_row(tc->rows + tc->ro[i], row);
        }
        row[COEFFS] = cf;
    }
    const len_t evl = sht->evl;
    tc->ev  = (exp_t *)malloc((unsigned long)mat->ncr * evl * sizeof(exp_t));
    for (i = 0; i < mat->ncr; ++i) {
        memcpy(tc->ev + (unsigned long)i * evl, sht->ev[hcm[mat->ncl+i]],
                (unsigned long)evl * sizeof(exp_t));
    }
    /* the columns are in the hash table the applications share */
    tc->hc  = NULL;
    if (sht == bs->ht && bs->ght) {
        tc->hc = (hi_t *)malloc((unsigned long)mat->ncr * sizeof(hi_t));
        memcpy(tc->hc, hcm + mat->ncl, (unsigned long)mat->ncr * sizeof(hi_t));
    }
    tc->nru = mat->nru;
    tc->nrl = mat->nrl;
    tc->ncl = mat->ncl;
    tc->ncr = mat->ncr;
    if (!__sync_bool_compare_and_swap(&(tr->tc[idx]), NULL, tc)) {
        /* another prime was faster */
        free(tc->rows);
        free(tc->ro);
        free(tc->ev);
        free(tc->hc);
        free(tc->rcf);
        free(tc);
    }
}

static void generate_matrix_from_trace(
        mat_t *mat,
        const bs_t * const bs,
        md_t *md
        )
{
    /* timings */
    double ct, rt;
    ct = cputime();
    rt = realtime();

    len_t i, nr;
    hm_t *b;
    exp_t *emul;
    hi_t h;

    const len_t idx = md->trace_rd;

    td_t td     = md->tr->td[idx];
    ht_t *bht   = bs->ht;
    ht_t *sht   = round_hash_table(bs, md);
    trace_t *tr = md->tr;

    /* Can we take the matrix stored in the trace (only if the application
     * of the trace has been prepared by start_trace_cache)? Once the basis
     * elements of a round do not agree with the stored ones, the basis
     * hash table may differ from the one when the matrices were stored,
     * so we do not use them for the remaining rounds. */
    md->tc_state = 0;
    if (md->tcok != NULL && md->tcoff == 0 && idx < tr->ltd + tr->fin) {
        if (basis_supports_agree_with_trace(md, td.rri, td.rld, bs)
                && basis_supports_agree_with_trace(md, td.tri, td.tld, bs)) {
            const tc_t * const tc = __atomic_load_n(tr->tc + idx,
                    __ATOMIC_ACQUIRE);
            if (tc != NULL) {
                matrix_from_trace_cache(mat, tc, &td, md->nthrds);
                md->tc_state = 1;
                md->tracer_ctime += cputime() - ct;
                md->tracer_rtime += realtime() - rt;
                return;
            }
            md->tc_state = 2;
        } else {
            md->tcoff = 1;
        }
    }

    mat->rr       = (hm_t **)malloc((unsigned long)td.rld * sizeof(hm_t *));
    hm_t **rrows  = mat->rr;
    mat->tr       = (hm_t **)malloc((unsigned long)td.tld * sizeof(hm_t *));
    hm_t **trows  = mat->tr;
    mat->rba      = (rba_t **)malloc((unsigned long)td.tld * sizeof(rba_t *));
    rba_t **rba   = mat->rba;

    /* the multipliers are copied: if sht is bht, inserting the rows may
     * enlarge bht and move its exponent vectors */
    emul  = (exp_t *)malloc((unsigned long)bht->evl * sizeof(exp_t));

    /* reducer rows, i.e. AB part */
    i   = 0;
    nr  = 0;
    while (i < td.rld) {
        b     = bs->hm[td.rri[i++]];
        memcpy(emul, bht->ev[td.rri[i]], (unsigned long)bht->evl * sizeof(exp_t));
        h     = bht->hd[td.rri[i++]].val;


        rrows[nr] = multiplied_poly_to_matrix_row(sht, bht, h, emul, b);
        sht->hd[rrows[nr][OFFSET]].idx = 2;
        ++nr;

    }
    /* to be reduced rows, i.e. CD part */
    i   = 0;
    nr  = 0;
    while (i < td.tld) {
        b     = bs->hm[td.tri[i++]];
        memcpy(emul, bht->ev[td.tri[i]], (unsigned long)bht->evl * sizeof(exp_t));
        h     = bht->hd[td.tri[i]].val;
        trows[nr] = multiplied_poly_to_matrix_row(sht, bht, h, emul, b);
        /* At the moment rba is unused */
        rba[nr]   = td.rba[i/2];
        i++;
        nr++;
    }
    free(emul);
    /* meta data for matrix */
    mat->nru  = td.rld/2;
    mat->nrl  = td.tld/2;
    mat->nr   = mat->sz = mat->nru + mat->nrl;
    mat->nc   = sht->cl != NULL ? sht->cld : sht->eld-1;

    /* statistics */
    md->max_sht_size  = md->max_sht_size > sht->esz ?
        md->max_sht_size : sht->esz;

    /* timings */
    md->tracer_ctime += cputime() - ct;
    md->tracer_rtime += realtime() - rt;

    print_current_trace_meta_data(md);
}

static void generate_saturation_reducer_rows_from_trace(
        mat_t *mat,
        const trace_t * const trace,
        const len_t idx,
        const bs_t * const bs,
        md_t *st,
        ht_t *sht,
        const ht_t * const bht
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    len_t i, nr;
    hm_t *b;
    exp_t *emul;
    hi_t h;

    ts_t ts       = trace->ts[idx];
    mat->rr       = (hm_t **)malloc((unsigned long)ts.rld * sizeof(hm_t *));
    hm_t **rrows  = mat->rr;

    /* reducer rows, i.e. AB part */
    i   = 0;
    nr  = 0;
    while (i < ts.rld) {
        b     = bs->hm[ts.rri[i++]];
        emul  = bht->ev[ts.rri[i]];
        h     = bht->hd[ts.rri[i++]].val;

        rrows[nr] = multiplied_poly_to_matrix_row(sht, bht, h, emul, b);
        sht->hd[rrows[nr][OFFSET]].idx = 2;
        ++nr;

    }
    /* meta data for matrix */
    mat->nru  = ts.rld/2;
    mat->nr   = mat->sz = mat->nru + mat->nrl;
    mat->nc   = sht->eld-1;

    /* statistics */
    st->max_sht_size  = st->max_sht_size > sht->esz ?
        st->max_sht_size : sht->esz;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->symbol_ctime  +=  ct1 - ct0;
    st->symbol_rtime  +=  rt1 - rt0;
}

static int preprocessing(
        mat_t *mat,
        bs_t *bs,
        md_t *md
        )
{
    if (md->trace_level != APPLY_TRACER) {
        if (select_spairs_by_minimal_degree(mat, bs, md)) {
            return 1;
        }
        symbolic_preprocessing(mat, bs, md);
    } else {
        /* td[ltd] may hold the final reduction, see trace_t */
        if (md->trace_rd >= md->tr->ltd) {
            return 1;
        }
        generate_matrix_from_trace(mat, bs, md);
    }
    if (mat->nc == 0) {
        return 1;
    } else {
        return 0;
    }
}
