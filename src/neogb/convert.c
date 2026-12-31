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

/* after calling this procedure we have column indices instead of exponent
 * hashes in the polynomials resp. rows. moreover, we have sorted each row
 * by pivots / non-pivots. thus we get already an A|B splicing of the
 * initial matrix. this is a first step for receiving a full GBLA matrix. */
static void convert_multipliers_to_columns(
        hi_t **hcmp,
        bs_t *sat,
        md_t *st,
        ht_t *ht
        )
{
    hl_t i;

    hi_t *hcm = *hcmp;
    /* clear ht-ev[0] */
    memset(ht->ev[0], 0, (uint64_t)ht->nv * sizeof(exp_t));

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* all elements in the sht hash table represent
     * exactly one column of the matrix */
    hcm = realloc(hcm, (uint64_t)sat->ld * sizeof(hi_t));
    for (i = 0; i < sat->ld; ++i) {
        hcm[i]  = sat->hm[i][MULT];
    }
    sort_r(hcm, (uint64_t)sat->ld, sizeof(hi_t), hcm_cmp, ht);

    /* printf("hcmm\n");
     * for (int ii=0; ii<sat->ld; ++ii) {
     *     printf("hcmm[%d] = %d | idx %u | ", ii, ht->hd[hcm[ii]].idx, hcm[ii]);
     *     for (int jj = 0; jj < ht->nv; ++jj) {
     *         printf("%d ", ht->ev[hcm[ii]][jj]);
     *     }
     *     printf("\n");
     * } */

    /* store the other direction (hash -> column) */
    for (i = 0; i < sat->ld; ++i) {
        ht->hd[hcm[i]].idx  = (hi_t)i;
    }

    /* map column positions to mul entries*/
    for (i = 0; i < sat->ld; ++i) {
        sat->hm[i][MULT]  =  ht->hd[sat->hm[i][MULT]].idx;
    }
    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->convert_ctime +=  ct1 - ct0;
    st->convert_rtime +=  rt1 - rt0;
    *hcmp = hcm;
}

static void convert_hashes_to_columns_sat(
        mat_t *mat,
        bs_t *sat,
        md_t *st,
        ht_t *sht
        )
{
    hl_t i;
    hi_t j, k;
    hm_t *row;
    int64_t nterms = 0;

    hi_t *hcm = st->hcm;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    len_t hi;

    const len_t mnr = mat->nr;
    const hl_t esld = sht->eld;
    hd_t *hds       = sht->hd;
    hm_t **rrows    = mat->rr;

    /* all elements in the sht hash table represent
     * exactly one column of the matrix */
    hcm = realloc(hcm, (uint64_t)(esld-1) * sizeof(hi_t));
    for (k = 0, j = 0, i = 1; i < esld; ++i) {
        hi  = hds[i].idx;

        hcm[j++]  = i;
        if (hi == 2) {
            k++;
        }
    }
    sort_r(hcm, (uint64_t)j, sizeof(hi_t), hcm_cmp, sht);

    /* printf("hcm\n");
     * for (int ii=0; ii<j; ++ii) {
     *     printf("hcm[%d] = %d | idx %u | deg %u |", ii, hcm[ii], hds[hcm[ii]].idx, sht->ev[hcm[ii]][DEG]+sht->ev[hcm[ii]][sht->ebl]);
     *     for (int jj = 0; jj < sht->evl; ++jj) {
     *         printf("%d ", sht->ev[hcm[ii]][jj]);
     *     }
     *     printf("\n");
     * } */

    mat->ncl  = k;
    mat->ncr  = (len_t)esld - 1 - mat->ncl;

    st->num_rowsred +=  sat->ld;

    /* store the other direction (hash -> column) */
    const hi_t ld = (hi_t)(esld - 1);
    for (k = 0; k < ld; ++k) {
        hds[hcm[k]].idx  = (hi_t)k;
    }

    /* map column positions to reducer matrix */
#pragma omp parallel for num_threads(st->nthrds) private(k, j, row)
    for (k = 0; k < mat->nru; ++k) {
        const len_t os  = rrows[k][PRELOOP];
        const len_t len = rrows[k][LENGTH];
        row = rrows[k] + OFFSET;
        for (j = 0; j < os; ++j) {
            row[j]  = hds[row[j]].idx;
        }
        for (; j < len; j += UNROLL) {
            row[j]    = hds[row[j]].idx;
            row[j+1]  = hds[row[j+1]].idx;
            row[j+2]  = hds[row[j+2]].idx;
            row[j+3]  = hds[row[j+3]].idx;
        }
    }
    for (k = 0; k < mat->nru; ++k) {
        nterms  +=  rrows[k][LENGTH];
    }
    /* map column positions to saturation elements */
#pragma omp parallel for num_threads(st->nthrds) private(k, j, row)
    for (k = 0; k < sat->ld; ++k) {
        const len_t os  = sat->hm[k][PRELOOP];
        const len_t len = sat->hm[k][LENGTH];
        row = sat->hm[k] + OFFSET;
        for (j = 0; j < os; ++j) {
            row[j]  = hds[row[j]].idx;
        }
        for (; j < len; j += UNROLL) {
            row[j]    = hds[row[j]].idx;
            row[j+1]  = hds[row[j+1]].idx;
            row[j+2]  = hds[row[j+2]].idx;
            row[j+3]  = hds[row[j+3]].idx;
        }
    }
    for (k = 0; k < mat->nrl; ++k) {
        nterms  +=  sat->hm[k][LENGTH];
    }

    /* next we sort each row by the new colum order due
     * to known / unkown pivots */

    /* NOTE: As strange as it may sound, we do not need to sort the rows.
     * When reducing, we copy them to dense rows, there we copy the coefficients
     * at the right place and reduce then. For the reducers itself it is not
     * important in which order the terms are represented as long as the first
     * term is the lead term, which is always true. Once a row is finally reduced
     * it is copied back to a sparse representation, now in the correct term
     * order since it is coming from the correctly sorted dense row. So all newly
     * added elements have all their terms sorted correctly w.r.t. the given
     * monomial order. */

    /* compute density of matrix */
    nterms  *=  100; /* for percentage */
    double density = (double)nterms / (double)mnr / (double)mat->nc;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->convert_ctime +=  ct1 - ct0;
    st->convert_rtime +=  rt1 - rt0;
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, " %7d x %-7d %8.2f%%", mat->nr + sat->ld, mat->nc, density);
        fflush(VERBSTREAM);
    }
    st->hcm = hcm;
}


static void sba_convert_hashes_to_columns(
        hi_t **hcmp,
        smat_t *smat,
        md_t *st,
        ht_t *ht
        )
{
    len_t i, j, k;

    hm_t *row;
    int64_t nterms = 0;

    hi_t *hcm = *hcmp;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    const len_t nr = smat->cld;
    const hl_t eld = ht->eld;
    hd_t *hd       = ht->hd;
    hm_t **cr      = smat->cr;

    hcm = realloc(hcm, (uint64_t)eld * sizeof(hi_t));
    k = 0;
    for (i = 0; i < nr; ++i) {
        const len_t len = SM_OFFSET + cr[i][SM_LEN];
        for (j = SM_OFFSET; j < len; ++j) {
            if (hd[cr[i][j]].idx == 0) {
                hd[cr[i][j]].idx = 1;
                hcm[k++] = cr[i][j];
            }
        }
    }

    hcm = realloc(hcm, (uint64_t)k * sizeof(hi_t));
    sort_r(hcm, (uint64_t)k, sizeof(hi_t), hcm_cmp, ht);

    smat->nc = k;

    /* printf("hcm\n");
     * for (int ii=0; ii<j; ++ii) {
     *     printf("hcm[%d] = %d | idx %u | deg %u |", ii, hcm[ii], hds[hcm[ii]].idx, sht->ev[hcm[ii]][DEG]+sht->ev[hcm[ii]][sht->ebl]);
     *     for (int jj = 0; jj < sht->evl; ++jj) {
     *         printf("%d ", sht->ev[hcm[ii]][jj]);
     *     }
     *     printf("\n");
     * } */

    /* store the other direction (hash -> column) */
    const hi_t ld = k;
    for (i = 0; i < ld; ++i) {
        hd[hcm[i]].idx = (hi_t)i;
    }

    /* map column positions to matrix rows */
#pragma omp parallel for num_threads(st->nthrds) private(k, j, row)
    for (i = 0; i < nr; ++i) {
        const len_t os  = cr[i][SM_PRE];
        const len_t len = cr[i][SM_LEN];
        row = cr[i] + SM_OFFSET;
        for (j = 0; j < os; ++j) {
            row[j]  = hd[row[j]].idx;
        }
        for (; j < len; j += UNROLL) {
            row[j]    = hd[row[j]].idx;
            row[j+1]  = hd[row[j+1]].idx;
            row[j+2]  = hd[row[j+2]].idx;
            row[j+3]  = hd[row[j+3]].idx;
        }
        nterms += len;
    }

    /* compute density of matrix */
    nterms  *=  100; /* for percentage */
    double density = (double)nterms / (double)nr / (double)smat->nc;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->convert_ctime +=  ct1 - ct0;
    st->convert_rtime +=  rt1 - rt0;
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%4d    %7d x %-7d %8.2f%%", smat->cd, smat->cld, smat->nc, density);
        fflush(VERBSTREAM);
    }
    *hcmp = hcm;
}


/* sorts the columns hcm[0],...,hcm[n-1] w.r.t. hcm_cmp: blocks of hcm
 * are sorted in parallel and then merged. hcm_cmp is a total order on
 * the columns, so the result is the same as for a serial sort. */
/* The keys of sort_columns_by_keys(): the column index in the low 32 bits,
 * and the order of the column in the KEY_BITS bits above. Without u128_t,
 * the keys have 64 bits, more columns are then sorted by cmp. */
#if HAVE_U128
typedef u128_t col_key_t;
#define KEY_BITS 96
#else
typedef uint64_t col_key_t;
#define KEY_BITS 32
#endif

/* DRL: sorts the columns by integer keys built once per column, in the
 * order of cmp: the known pivots first if split, then by decreasing
 * degree, then by increasing exponents from the last variable on. Each
 * field takes the bits the largest value in the columns needs; the keys
 * are sorted by a radix sort on 16 bits at a time. Columns whose keys
 * agree because not all variables fit into KEY_BITS bits are sorted by
 * cmp. */
static void sort_columns_by_keys(
        hi_t *hcm,
        const len_t n,
        ht_t *sht,
        const int split,
        int (*cmp)(const void *, const void *, void *)
        )
{
    len_t i, j;
    const len_t evl = sht->evl;
    exp_t mx[evl];
    unsigned w[evl];
    memset(w, 0, (unsigned long)evl * sizeof(unsigned));
    memset(mx, 0, (unsigned long)evl * sizeof(exp_t));
    for (i = 0; i < n; ++i) {
        const exp_t * const e = sht->ev[hcm[i]];
        for (j = 0; j < evl; ++j) {
            mx[j] = e[j] > mx[j] ? e[j] : mx[j];
        }
    }
    for (j = 0; j < evl; ++j) {
        w[j] = mx[j] == 0 ? 0 : 64 - (unsigned)__builtin_clzll((uint64_t)mx[j]);
    }
    unsigned bits = 1 + w[0];
    len_t last    = 0;
    for (j = evl - 1; j > 0; --j) {
        if (bits + w[j] > KEY_BITS) {
            last = j;
            break;
        }
        bits += w[j];
    }
    col_key_t *k = (col_key_t *)malloc(
            (unsigned long)n * sizeof(col_key_t));
    col_key_t *t = (col_key_t *)malloc(
            (unsigned long)n * sizeof(col_key_t));
    for (i = 0; i < n; ++i) {
        const exp_t * const e = sht->ev[hcm[i]];
        col_key_t x = split && sht->hd[hcm[i]].idx != 2;
        x = (x << w[0]) | (col_key_t)(mx[0] - e[0]);
        for (j = evl - 1; j > last; --j) {
            x = (x << w[j]) | (col_key_t)e[j];
        }
        k[i] = (x << 32) | hcm[i];
    }
    /* LSD radix sort on the key bits 32, ..., 32+bits-1 */
    len_t *cnt = (len_t *)malloc(65537 * sizeof(len_t));
    unsigned sh;
    for (sh = 32; sh < 32 + bits; sh += 16) {
        memset(cnt, 0, 65537 * sizeof(len_t));
        for (i = 0; i < n; ++i) {
            cnt[((uint64_t)(k[i] >> sh) & 0xFFFF) + 1]++;
        }
        for (j = 0; j < 65536; ++j) {
            cnt[j+1] += cnt[j];
        }
        for (i = 0; i < n; ++i) {
            t[cnt[(uint64_t)(k[i] >> sh) & 0xFFFF]++] = k[i];
        }
        col_key_t *x = k;
        k = t;
        t = x;
    }
    free(cnt);
    for (i = 0; i < n; ++i) {
        hcm[i] = (hi_t)k[i];
    }
    if (last > 0) {
        for (i = 0; i < n; i = j) {
            for (j = i + 1; j < n && (k[j] >> 32) == (k[i] >> 32); ++j) {
            }
            if (j - i > 1) {
                sort_r(hcm + i, (uint64_t)(j - i), sizeof(hi_t), cmp, sht);
            }
        }
    }
    free(k);
    free(t);
}

/* The words of the keys of sort_columns_by_wide_keys() */
#define SK_MAXW 4

/* DRL: sorts the columns by keys of up to SK_MAXW words of 64 bits, in the
 * order of hcm_cmp with the known pivots first if split: the key of a column
 * has a bit for the pivot, then its degree complemented, then the exponents
 * from the last variable on, each in as many bits as the largest one needs.
 * The fields do not cross the words, a word of the key is the sum of its
 * fields, shifted, which is computed for all its variables at once. The keys
 * hold the whole order of the columns, so the sort is a radix sort on them
 * with digits of 16 bits for many columns, else of 8, where the passes with
 * the same digit in all columns are skipped. Returns 0 if the columns are
 * sorted, 1 if the keys need more than SK_MAXW words, then hcm is as it
 * was. */
static int sort_columns_by_wide_keys(
        hi_t *hcm,
        const len_t n,
        ht_t *sht,
        const int split,
        const int32_t nthrds
        )
{
    len_t i, j, t;
    const len_t evl = sht->evl;
    exp_t orx[evl];
    exp_t mxd = 0;
    /* many columns: the scan, the keys and the radix sort run in parallel */
    const int par = nthrds > 1 && n >= 16384;
    memset(orx, 0, (unsigned long)evl * sizeof(exp_t));
#pragma omp parallel num_threads(nthrds) private(i, j) if (par)
    {
        exp_t lor[evl];
        exp_t lmx = 0;
        memset(lor, 0, (unsigned long)evl * sizeof(exp_t));
#pragma omp for nowait schedule(static)
        for (i = 0; i < n; ++i) {
            const exp_t * const e = sht->ev[hcm[i]];
#pragma omp simd
            for (j = 0; j < evl; ++j) {
                lor[j] |= e[j];
            }
            lmx = e[0] > lmx ? e[0] : lmx;
        }
#pragma omp critical
        {
            for (j = 0; j < evl; ++j) {
                orx[j] |= lor[j];
            }
            mxd = lmx > mxd ? lmx : mxd;
        }
    }
    /* the bits of the fields: the largest exponent and the or of the
     * exponents need the same number of bits */
    unsigned w[evl];
    for (j = 1; j < evl; ++j) {
        w[j] = orx[j] == 0 ? 0 : 64 - (unsigned)__builtin_clzll((uint64_t)orx[j]);
    }
    const unsigned wd = mxd == 0 ? 0 : 64 - (unsigned)__builtin_clzll((uint64_t)mxd);
    /* the fields from the most significant one: pivot, degree, variables
     * evl-1, ..., 1, in the words from the first one on */
    unsigned sh[evl];
    len_t jlo[SK_MAXW], jhi[SK_MAXW];
    unsigned used[SK_MAXW];
    unsigned shp = 0, shd = 0;
    memset(used, 0, sizeof(used));
    for (t = 0; t < SK_MAXW; ++t) {
        jlo[t] = 1;
        jhi[t] = 0;
    }
    len_t nw = 0;
    /* the pivot bit and the degree are in the first word */
    used[0] = 1 + wd;
    shp = 64 - 1;
    shd = 64 - 1 - wd;
    for (j = 1; j < evl; ++j) {
        sh[j] = 0;
    }
    for (j = evl - 1; j > 0; --j) {
        if (w[j] == 0) {
            continue;
        }
        if (used[nw] + w[j] > 64) {
            ++nw;
            if (nw == SK_MAXW) {
                return 1;
            }
        }
        sh[j] = 64 - used[nw] - w[j];
        used[nw] += w[j];
        if (jhi[nw] < jlo[nw]) {
            jhi[nw] = jlo[nw] = j;
        } else {
            jlo[nw] = j;
        }
    }
    ++nw;
    const len_t sz = nw + 1;
    uint64_t *k = (uint64_t *)malloc((unsigned long)n * sz * sizeof(uint64_t));
    uint64_t *u = (uint64_t *)malloc((unsigned long)n * sz * sizeof(uint64_t));
#pragma omp parallel for num_threads(nthrds) private(j, t) schedule(static) if (par)
    for (i = 0; i < n; ++i) {
        const exp_t * const e = sht->ev[hcm[i]];
        uint64_t * const r    = k + (unsigned long)i * sz;
        for (t = 0; t < nw; ++t) {
            uint64_t acc = 0;
#pragma omp simd reduction(|:acc)
            for (j = jlo[t]; j <= jhi[t]; ++j) {
                acc |= (uint64_t)e[j] << sh[j];
            }
            r[t] = acc;
        }
        r[0] |= ((uint64_t)(split && sht->hd[hcm[i]].idx != 2) << shp)
            | ((uint64_t)(mxd - e[0]) << shd);
        r[nw] = hcm[i];
    }
    /* LSD radix sort, the least significant word and digit first */
    const unsigned db = par ? (n >= 262144 ? 16 : 11) : (n >= 4096 ? 16 : 8);
    const uint64_t dm = ((uint64_t)1 << db) - 1;
    len_t *cnt = (len_t *)malloc(((unsigned long)1 << db) * sizeof(len_t) + sizeof(len_t));
    /* the histograms of the threads of the parallel passes */
    len_t *hist = par ? (len_t *)malloc((unsigned long)nthrds
            * ((unsigned long)1 << db) * sizeof(len_t)) : NULL;
    const unsigned long dsz = (unsigned long)1 << db;
    for (t = nw; t-- > 0; ) {
        unsigned sb;
        for (sb = 64 - used[t]; sb < 64; sb += db) {
            if (par) {
                int same = 0;
                const uint64_t * const kk = k;
                uint64_t * const uu       = u;
#pragma omp parallel num_threads(nthrds) shared(same)
                {
                    const len_t nt  = (len_t)omp_get_num_threads();
                    const len_t tid = (len_t)omp_get_thread_num();
                    const len_t lo  = (len_t)((uint64_t)n * tid / nt);
                    const len_t hi  = (len_t)((uint64_t)n * (tid + 1) / nt);
                    len_t *h = hist + (unsigned long)tid * dsz;
                    memset(h, 0, dsz * sizeof(len_t));
                    for (len_t a = lo; a < hi; ++a) {
                        h[(kk[(unsigned long)a * sz + t] >> sb) & dm]++;
                    }
#pragma omp barrier
#pragma omp single
                    {
                        len_t run = 0;
                        for (uint64_t d = 0; d <= dm; ++d) {
                            len_t tot = 0;
                            for (len_t q = 0; q < nt; ++q) {
                                len_t * const hq = hist + (unsigned long)q * dsz;
                                const len_t c = hq[d];
                                hq[d] = run + tot;
                                tot  += c;
                            }
                            same |= tot == n;
                            run += tot;
                        }
                    }
                    if (!same) {
                        for (len_t a = lo; a < hi; ++a) {
                            const uint64_t * const r = kk + (unsigned long)a * sz;
                            memcpy(uu + (unsigned long)h[(r[t] >> sb) & dm]++ * sz,
                                    r, (unsigned long)sz * sizeof(uint64_t));
                        }
                    }
                }
                if (!same) {
                    uint64_t *x = k;
                    k = u;
                    u = x;
                }
                continue;
            }
            memset(cnt, 0, (((unsigned long)1 << db) + 1) * sizeof(len_t));
            for (i = 0; i < n; ++i) {
                cnt[((k[(unsigned long)i * sz + t] >> sb) & dm) + 1]++;
            }
            int same = 0;
            for (j = 0; j <= dm; ++j) {
                if (cnt[j+1] == n) {
                    same = 1;
                    break;
                }
            }
            if (same) {
                continue;
            }
            for (j = 0; j < dm; ++j) {
                cnt[j+1] += cnt[j];
            }
            for (i = 0; i < n; ++i) {
                const uint64_t * const r = k + (unsigned long)i * sz;
                memcpy(u + (unsigned long)cnt[(r[t] >> sb) & dm]++ * sz, r,
                        (unsigned long)sz * sizeof(uint64_t));
            }
            uint64_t *x = k;
            k = u;
            u = x;
        }
    }
    free(cnt);
    free(hist);
    for (i = 0; i < n; ++i) {
        hcm[i] = (hi_t)k[(unsigned long)i * sz + nw];
    }
    free(k);
    free(u);
    return 0;
}

static void sort_columns(
        hi_t *hcm,
        const len_t n,
        ht_t *sht,
        const int32_t nthrds
        )
{
    len_t i;

    if (sht->ebl == 0 && sht->mo == 0 && !sht->boolean && n >= 128) {
        if (sort_columns_by_wide_keys(hcm, n, sht, 1, nthrds) == 0) {
            return;
        }
        if (n >= 4096 && (nthrds == 1 || n < 8192)) {
            sort_columns_by_keys(hcm, n, sht, 1, hcm_cmp);
            return;
        }
    }
    if (nthrds == 1 || n < 8192) {
        sort_r(hcm, (uint64_t)n, sizeof(hi_t), hcm_cmp, sht);
        return;
    }
    len_t nb = 1;
    while (nb < (len_t)nthrds) {
        nb *= 2;
    }
    len_t *b = (len_t *)malloc((unsigned long)(nb+1) * sizeof(len_t));
    for (i = 0; i <= nb; ++i) {
        b[i] = (len_t)((uint64_t)n * i / nb);
    }
#pragma omp parallel for num_threads(nthrds) private(i)
    for (i = 0; i < nb; ++i) {
        sort_r(hcm+b[i], (uint64_t)(b[i+1]-b[i]), sizeof(hi_t), hcm_cmp, sht);
    }
    hi_t *src = hcm;
    hi_t *dst = (hi_t *)malloc((unsigned long)n * sizeof(hi_t));
    for (len_t w = 1; w < nb; w *= 2) {
#pragma omp parallel for num_threads(nthrds) private(i)
        for (i = 0; i < nb; i += 2*w) {
            len_t l       = b[i];
            len_t r       = b[i+w];
            const len_t m = b[i+w];
            const len_t e = b[i+2*w];
            len_t k       = b[i];
            while (l < m && r < e) {
                dst[k++] = hcm_cmp(src+l, src+r, sht) <= 0 ? src[l++] : src[r++];
            }
            while (l < m) {
                dst[k++] = src[l++];
            }
            while (r < e) {
                dst[k++] = src[r++];
            }
        }
        hi_t *tmp = src;
        src       = dst;
        dst       = tmp;
    }
    if (src != hcm) {
        memcpy(hcm, src, (unsigned long)n * sizeof(hi_t));
        free(src);
    } else {
        free(dst);
    }
    free(b);
}

static void convert_hashes_to_columns(
        mat_t *mat,
        md_t *st,
        ht_t *sht
        )
{
    hl_t i;
    hi_t j, k;
    hm_t *row;
    int64_t nterms = 0;

    hi_t *hcm = st->hcm;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    len_t hi;

    const len_t mnr = mat->nr;
    const hl_t esld = sht->eld;
    hd_t *hds       = sht->hd;
    hm_t **rrows    = mat->rr;
    hm_t **trows    = mat->tr;

    /* all elements in the sht hash table represent exactly one column of
     * the matrix, unless sht collects the columns in sht->cl */
    const hl_t ncols = sht->cl != NULL ? sht->cld : esld - 1;
    hcm = realloc(hcm, (uint64_t)ncols * sizeof(hi_t));
    if (hcm == NULL) {
        fprintf(ERRSTREAM, "Allocating memory for hash-column lookup table failed,\n");
        fprintf(ERRSTREAM, "segmentation fault will follow.\n");
    }
    for (k = 0, j = 0; j < ncols; ++j) {
        i   = sht->cl != NULL ? sht->cl[j] : j + 1;
        hi  = hds[i].idx;

        hcm[j]  = i;
        if (hi == 2) {
            k++;
        }
        /* over the integers new rows keep reduced entries in the columns
         * of known pivots, so the first nonzero column of a row has to be
         * its lead term: all columns are sorted by the monomial order */
        if (st->zz != 0) {
            hds[i].idx = 1;
        }
    }
    sort_columns(hcm, (len_t)j, sht, st->nthrds);

    /* printf("hcm\n");
    for (int ii=0; ii<j; ++ii) {
        printf("hcm[%d] = %d | idx %u | deg %u |", ii, hcm[ii], hds[hcm[ii]].idx, sht->ev[hcm[ii]][DEG]+sht->ev[hcm[ii]][sht->ebl]);
        for (int jj = 0; jj < sht->evl; ++jj) {
            printf("%d ", sht->ev[hcm[ii]][jj]);
        }
        printf("\n");
    } */

    mat->ncl  = k;
    mat->ncr  = (len_t)ncols - mat->ncl;
    mat->nc   = mat->ncl + mat->ncr;

    st->num_rowsred +=  mat->nrl;

    /* store the other direction (hash -> column) */
    const hi_t ld = (hi_t)ncols;
    for (k = 0; k < ld; ++k) {
        hds[hcm[k]].idx  = (hi_t)k;
    }


    /* map column positions to matrix rows */
#pragma omp parallel for num_threads(st->nthrds) private(k, j, row)
    for (k = 0; k < mat->nru; ++k) {
        const len_t os  = rrows[k][PRELOOP];
        const len_t len = rrows[k][LENGTH];
        row = rrows[k] + OFFSET;
        for (j = 0; j < os; ++j) {
            row[j]  = hds[row[j]].idx;
        }
        for (; j < len; j += UNROLL) {
            row[j]    = hds[row[j]].idx;
            row[j+1]  = hds[row[j+1]].idx;
            row[j+2]  = hds[row[j+2]].idx;
            row[j+3]  = hds[row[j+3]].idx;
        }
    }
    for (k = 0; k < mat->nru; ++k) {
        nterms  +=  rrows[k][LENGTH];
    }
#pragma omp parallel for num_threads(st->nthrds) private(k, j, row)
    for (k = 0; k < (mat->lz_n > 0 ? 0 : mat->nrl); ++k) {
        const len_t os  = trows[k][PRELOOP];
        const len_t len = trows[k][LENGTH];
        row = trows[k] + OFFSET;
        for (j = 0; j < os; ++j) {
            row[j]  = hds[row[j]].idx;
        }
        for (; j < len; j += UNROLL) {
            row[j]    = hds[row[j]].idx;
            row[j+1]  = hds[row[j+1]].idx;
            row[j+2]  = hds[row[j+2]].idx;
            row[j+3]  = hds[row[j+3]].idx;
        }
    }
    for (k = 0; k < mat->nrl; ++k) {
        nterms  +=  trows[k][LENGTH];
    }
    /* in the Boolean ring the rows of field pairs may have their lead term
     * anywhere and further terms in the columns of the known pivots, the
     * linear algebra starts the reduction of a row at its first column,
     * so we move the smallest column to the front */
    if (sht->boolean) {
#pragma omp parallel for num_threads(st->nthrds) private(k, j, row)
        for (k = 0; k < mat->nrl; ++k) {
            row = trows[k] + OFFSET;
            const len_t len = trows[k][LENGTH];
            len_t m = 0;
            for (j = 1; j < len; ++j) {
                if (row[j] < row[m]) {
                    m = j;
                }
            }
            const hm_t t  = row[m];
            row[m]  = row[0];
            row[0]  = t;
        }
    }

    /* next we sort each row by the new colum order due
     * to known / unkown pivots */

    /* NOTE: As strange as it may sound, we do not need to sort the rows.
     * When reducing, we copy them to dense rows, there we copy the coefficients
     * at the right place and reduce then. For the reducers itself it is not
     * important in which order the terms are represented as long as the first
     * term is the lead term, which is always true. Once a row is finally reduced
     * it is copied back to a sparse representation, now in the correct term
     * order since it is coming from the correctly sorted dense row. So all newly
     * added elements have all their terms sorted correctly w.r.t. the given
     * monomial order. */

    st->mat_nterms  +=  nterms;
    st->max_mat_nterms = st->max_mat_nterms > nterms ?
        st->max_mat_nterms : nterms;

    /* compute density of matrix */
    nterms  *=  100; /* for percentage */
    double density = (double)nterms / (double)mnr / (double)ld;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->convert_ctime +=  ct1 - ct0;
    st->convert_rtime +=  rt1 - rt0;
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, " %7d x %-7d %8.2f%%", mat->nr, mat->nc, density);
        fflush(VERBSTREAM);
    }
    if ((int64_t)mat->nr * mat->nc > st->mat_max_nrows * st->mat_max_ncols) {
        st->mat_max_nrows = mat->nr;
        st->mat_max_ncols = mat->nc;
        st->mat_max_density = density;
    }
    st->hcm = hcm;
}

static void sba_convert_columns_to_hashes(
        smat_t *smat,
        const hi_t * const hcm
        )
{
    len_t i, j;

    for (i = 0; i < smat->cld; ++i) {
        const len_t len = smat->cr[i][SM_LEN] + SM_OFFSET;
        for (j = SM_OFFSET; j < len; ++j) {
            smat->cr[i][j] = hcm[smat->cr[i][j]];
        }
    }
}

static void convert_columns_to_hashes(
        bs_t *bs,
        const md_t *md,
        const hi_t * const hcmm
        )
{
    len_t i, j;

    const hi_t *hcm = md->hcm;

    for (i = 0; i < bs->ld; ++i) {
        if (bs->hm[i] != NULL) {
            for (j = OFFSET; j < bs->hm[i][LENGTH]+OFFSET; ++j) {
                bs->hm[i][j]  = hcm[bs->hm[i][j]];
            }
            bs->hm[i][MULT] = hcmm[bs->hm[i][MULT]];
        }
    }
}

/* add_kernel_elements_to_basis() is unused at the moment */
#if 0
static void add_kernel_elements_to_basis(
        bs_t *sat,
        bs_t *bs,
        bs_t *kernel,
        const ht_t * const ht,
        const hi_t * const hcm,
        md_t *st
        )
{
    len_t *terms  = (len_t *)calloc((uint64_t)sat->ld, sizeof(len_t));
    len_t nterms  = 0;
    len_t i, j, k;

    len_t ctr       = 0;
    const len_t bld = bs->ld;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* fix size of basis for entering new elements directly */
    check_enlarge_basis(bs, kernel->ld);

    /* we need to sort the kernel elements first (in order to track
     * redundancy correctly) */
    hm_t **rows = (hm_t **)calloc((uint64_t)kernel->ld, sizeof(hm_t *));
    k = 0;
    for (i = 0; i < kernel->ld; ++i) {
        /* printf("kernel[%u] = %p\n", i, kernel->hm[i]); */
        rows[k++]     = kernel->hm[i];
        kernel->hm[i] = NULL;
    }
    sort_matrix_rows_increasing(rows, k);
    /* only for 32 bit at the moment */
    for (i = 0; i < kernel->ld; ++i) {
        bs->cf_32[bld+ctr]              = kernel->cf_32[rows[i][COEFFS]];
        kernel->cf_32[rows[i][COEFFS]]  = NULL;
        bs->hm[bld+ctr]                 = rows[i];
        bs->hm[bld+ctr][COEFFS]         = bld+ctr;
        j = OFFSET;
next_j:
        for (; j < bs->hm[bld+ctr][LENGTH]+OFFSET; ++j) {
            bs->hm[bld+ctr][j] = hcm[bs->hm[bld+ctr][j]];
            if (nterms != 0) {
                for (int kk = 0; kk < nterms; ++kk) {
                    if (terms[kk] == bs->hm[bld+ctr][j]) {
                        j++;
                        goto next_j;
                    }
                }
            }
            terms[nterms] = bs->hm[bld+ctr][j];
            nterms++;
        }
        if (ht->ev[bs->hm[bld+ctr][OFFSET]][DEG] == 0) {
            bs->constant  = 1;
        }
        /* printf("new element from kernel (%u): length %u | ", bld+ctr, bs->hm[bld+ctr][LENGTH]);
         * for (int kk=0; kk<bs->hm[bld+ctr][LENGTH]; ++kk) {
         *     printf("%u | ", bs->cf_32[bld+ctr][kk]);
         *     printf("%u | ", ht->ev[bs->hm[bld+ctr][OFFSET+kk]][DEG]);
         *     for (int jj=0; jj < ht->nv; ++jj) {
         *         printf("%u ", ht->ev[bs->hm[bld+ctr][OFFSET+kk]][jj]);
         *     }
         *     printf(" || ");
         * }
         * printf("\n"); */
        ctr++;
    }
    /* printf("%u of %u terms are used for kernel elements, %.2f\n", nterms, sat->ld, (float)nterms / (float)sat->ld); */
    free(terms);
    free(rows);
    rows  = NULL;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->convert_ctime +=  ct1 - ct0;
    st->convert_rtime +=  rt1 - rt0;
}
#endif

static void return_normal_forms_to_basis(
        mat_t *mat,
        bs_t *bs,
        ht_t *bht,
        const ht_t * const sht,
        const hi_t * const hcm,
        md_t *st
        )
{
    len_t i;

    const len_t np  = mat->np;

    /* timings */

    double ct = cputime();
    double rt = realtime();

    free_basis_elements(bs);

    /* fix size of basis for entering new elements directly */
    check_enlarge_basis(bs, mat->np, st);

    hm_t **rows = mat->tr;

    /* only for 32 bit at the moment */
    for (i = 0; i < np; ++i) {
        if (rows[i] != NULL) {
            insert_in_basis_hash_table_pivots(rows[i], bht, sht, hcm, st);
            switch (st->ff_bits) {
                case 0:
                    bs->cf_qq[bs->ld] = mat->cf_qq[rows[i][COEFFS]];
                    break;
                case 8:
                    bs->cf_8[bs->ld]  = mat->cf_8[rows[i][COEFFS]];
                    break;
                case 16:
                    bs->cf_16[bs->ld] = mat->cf_16[rows[i][COEFFS]];
                    break;
                case 32:
                    bs->cf_32[bs->ld] = mat->cf_32[rows[i][COEFFS]];
                    break;
                case 64:
                    bs->cf_64[bs->ld] = mat->cf_64[rows[i][COEFFS]];
                    break;
                default:
                    bs->cf_32[bs->ld] = mat->cf_32[rows[i][COEFFS]];
                    break;
            }
            rows[i][COEFFS]   = bs->ld;
            bs->hm[bs->ld]    = rows[i];
        } else {
            switch (st->ff_bits) {
                case 0:
                    bs->cf_qq[bs->ld] = NULL;
                    break;
                case 8:
                    bs->cf_8[bs->ld]  = NULL;
                    break;
                case 16:
                    bs->cf_16[bs->ld] = NULL;
                    break;
                case 32:
                    bs->cf_32[bs->ld] = NULL;
                    break;
                case 64:
                    bs->cf_64[bs->ld] = NULL;
                    break;
                default:
                    bs->cf_32[bs->ld] = NULL;
                    break;
            }
            bs->hm[bs->ld]    = NULL;
        }
        bs->lmps[bs->ld]  = bs->ld;
        bs->lml++;
        bs->ld++;
    }

    /* timings */
    st->convert_ctime +=  cputime() - ct;
    st->convert_rtime +=  realtime() - rt;
}

/* rows by increasing column of their lead term */
static int compare_rows_by_lead_column(
        const void *a,
        const void *b
        )
{
    const hm_t x = (*(hm_t * const *)a)[OFFSET];
    const hm_t y = (*(hm_t * const *)b)[OFFSET];
    return (x > y) - (x < y);
}

static void convert_sparse_matrix_rows_to_basis_elements(
        const int sort,
        mat_t *mat,
        bs_t *bs,
        ht_t *bht,
        const ht_t * const sht,
        md_t *st
        )
{
    len_t i, j, k;

    const len_t bl = bs->ld;
    const len_t np = mat->np;
    hi_t *hcm      = st->hcm;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* fix size of basis for entering new elements directly */
    check_enlarge_basis(bs, mat->np, st);

    hm_t **rows = mat->tr;
    if (sort == -1 && st->fc == 2) {
        /* Over GF(2) the new elements are entered by increasing lead
         * monomial: an element is redundant once the lead monomial of a
         * later one divides its own, then it forms no pairs, and most new
         * elements of a large round are made redundant by others. Over the
         * other fields the order below removes more pairs. */
        qsort(rows, np, sizeof(hm_t *), compare_rows_by_lead_column);
    }
    deg_t pairs_deg = 0;
    if (st->tc_state == 1) {
        /* the matrix is taken from the trace, the exponent vectors
         * of its columns are stored there, and their positions in bht
         * if the applications of the trace share bht */
        const tc_t * const tc = __atomic_load_n(st->tr->tc + st->trace_rd,
                __ATOMIC_ACQUIRE);
        hcm = realloc(hcm, (unsigned long)mat->nc * sizeof(hi_t));
        if (tc->hc != NULL && bs->ght) {
            memcpy(hcm + mat->ncl, tc->hc,
                    (unsigned long)mat->ncr * sizeof(hi_t));
        } else {
            while (bht->esz - bht->eld < mat->ncr) {
                enlarge_hash_table(bht);
            }
            const exp_t **evs = (const exp_t **)malloc(
                    (unsigned long)mat->ncr * sizeof(exp_t *));
            for (i = 0; i < mat->ncr; ++i) {
                evs[i] = tc->ev + (unsigned long)i * bht->evl;
            }
            insert_in_hash_table_parallel(hcm+mat->ncl, evs, mat->ncr,
                    bht, st->nthrds);
            free(evs);
            /* the applications share bht: the positions of the columns
             * are kept for the next ones */
            if (bs->ght) {
                hi_t *hc = (hi_t *)malloc((unsigned long)mat->ncr * sizeof(hi_t));
                memcpy(hc, hcm + mat->ncl, (unsigned long)mat->ncr * sizeof(hi_t));
                if (!__sync_bool_compare_and_swap(&(((tc_t *)tc)->hc), NULL, hc)) {
                    free(hc);
                }
            }
        }
        st->hcm = hcm;
    } else {
        pairs_deg = sht->hd[hcm[0]].deg;
        /* if the columns are in bht, hcm already maps to bht */
        if (sht != bht) {
            switch_hcm_data_to_basis_hash_table(hcm, bht, mat, sht, st->nthrds,
                    st->zz);
        }
    }
#pragma omp parallel for num_threads(st->nthrds) \
    private(i, j, k)
    for (k = 0; k < np; ++k) {
        /* We first insert the highest leading monomial element to the basis
         * for a better Gebauer-Moeller application when updating the pair
         * set later on. */
        if (sort == -1) {
            i   =   np - 1 - k;
        } else {
            i = k;
        }
        const len_t len = rows[i][LENGTH]+OFFSET;
        for (j = OFFSET; j < len; ++j) {
            rows[i][j] = hcm[rows[i][j]];
        }
        deg_t deg = bht->hd[rows[i][OFFSET]].deg;
        if (st->nev > 0) {
            if (st->round_deg && !st->in_final_reduction_step) {
                /* for elimination orders the tails may have a much
                 * higher degree than the leading term, so the maximal
                 * degree of the terms would delay the pairs of this
                 * element, take the degree of the round instead. This
                 * may even be lower than the degree of the leading term
                 * if the reduction made a tail term the leading one;
                 * the degree is only used for the pair selection and
                 * the criteria stay correct. */
                deg = mat->cd;
            } else {
                const len_t len = rows[i][LENGTH]+OFFSET;
                for (j = OFFSET+1; j < len; ++j) {
                    if (deg < bht->hd[rows[i][j]].deg) {
                        deg = bht->hd[rows[i][j]].deg;
                    }
                }
            }
        }
        switch (st->ff_bits) {
            case 0:
                bs->cf_qq[bl+k] = mat->cf_qq[rows[i][COEFFS]];
                break;
            case 8:
                bs->cf_8[bl+k]  = mat->cf_8[rows[i][COEFFS]];
                break;
            case 16:
                bs->cf_16[bl+k] = mat->cf_16[rows[i][COEFFS]];
                break;
            case 32:
                bs->cf_32[bl+k] = mat->cf_32[rows[i][COEFFS]];
                break;
            case 64:
                bs->cf_64[bl+k] = mat->cf_64[rows[i][COEFFS]];
                break;
            default:
                bs->cf_32[bl+k] = mat->cf_32[rows[i][COEFFS]];
                break;
        }
        rows[i][COEFFS]   = bl+k;
        bs->hm[bl+k]      = rows[i];
        bs->hm[bl+k][DEG] = deg;
        /* over the integers only 1 generates the whole ring */
        if (bht->hd[rows[i][OFFSET]].deg == 0 && (st->zz == 0
                    || mpz_cmp_ui(bs->cf_qq[bl+k][0], 1) == 0)) {
            bs->constant  = 1;
        }
#if 0
        if (st->ff_bits == 32) {
            printf("new element (%u): length %u | degree %d | ", bl+k, bs->hm[bl+k][LENGTH], bs->hm[bl+k][DEG]);
            int kk = 0;
            for (int kk=0; kk<bs->hm[bl+k][LENGTH]; ++kk) {
            printf("%u | ", bs->cf_32[bl+k][kk]);
            for (int jj=0; jj < bht->evl; ++jj) {
                printf("%u ", bht->ev[bs->hm[bl+k][OFFSET+kk]][jj]);
            }
            printf(" || ");
            }
            printf("\n");
        }
        if (st->ff_bits == 16) {
            printf("new element (%u): length %u | degree %d (difference %d) | ", bl+k, bs->hm[bl+k][LENGTH], bs->hm[bl+k][DEG],
                    bs->hm[bl+k][DEG] - bht->hd[bs->hm[bl+k][OFFSET]].deg);
            int kk = 0;
            for (int kk=0; kk<bs->hm[bl+k][LENGTH]; ++kk) {
            printf("%u | ", bs->cf_16[bl+k][kk]);
            for (int jj=0; jj < bht->evl; ++jj) {
                printf("%u ", bht->ev[bs->hm[bl+k][OFFSET+kk]][jj]);
            }
            printf(" || ");
            }
            printf("\n");
        }
        if (st->ff_bits == 8) {
            printf("new element (%u): length %u | degree %d (difference %d) | ", bl+k, bs->hm[bl+k][LENGTH], bs->hm[bl+k][DEG],
                    bs->hm[bl+k][DEG] - bht->hd[bs->hm[bl+k][OFFSET]].deg);
            int kk = 0;
            for (int kk=0; kk<bs->hm[bl+k][LENGTH]; ++kk) {
            printf("%u | ", bs->cf_8[bl+k][kk]);
            for (int jj=0; jj < bht->evl; ++jj) {
                printf("%u ", bht->ev[bs->hm[bl+k][OFFSET+kk]][jj]);
            }
            printf(" || ");
            }
            printf("\n");
        }
#endif
    }

    /* last element has smallest leading monomial, i.e. also the smallest
    possible degree, so check with this for a degree fall */
    if (
            np > 0
            && st->trace_level != APPLY_TRACER
            && st->in_final_reduction_step != 1
            && st->homogeneous == 0
            && st->min_deg_in_first_deg_fall == INT32_MAX
            && bs->hm[bl+np-1][DEG] < pairs_deg
        ) {
            st->min_deg_in_first_deg_fall = bs->hm[bl+np-1][DEG];
    }

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->convert_ctime +=  ct1 - ct0;
    st->convert_rtime +=  rt1 - rt0;
}

static void convert_sparse_matrix_rows_to_basis_elements_use_sht(
        const int sort,
        mat_t *mat,
        bs_t *bs,
        const ht_t * const sht,
        md_t *st
        )
{
    len_t i, j, k;
    deg_t deg;
    hm_t *row;

    const len_t bl  = bs->ld;
    const len_t np  = mat->np;
    const hi_t * const hcm = st->hcm;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* fix size of basis for entering new elements directly */
    check_enlarge_basis(bs, mat->np, st);

    hm_t **rows = mat->tr;

    for (k = 0; k < np; ++k) {
        /* We first insert the highest leading monomial element to the basis
         * for a better Gebauer-Moeller application when updating the pair
         * set later on. */
        if (sort == -1) {
            i   =   np - 1 - k;
        } else {
            i = k;
        }
        row = rows[i];
        deg = sht->hd[hcm[rows[i][OFFSET]]].deg;
        const len_t len = rows[i][LENGTH]+OFFSET;
        if (st->nev ==  0) {
            for (j = OFFSET; j < len; ++j) {
                row[j]  = hcm[row[j]];
            }
        } else {
            for (j = OFFSET; j < len; ++j) {
                row[j]  = hcm[row[j]];
                if (deg < sht->hd[row[j]].deg) {
                    deg = sht->hd[row[j]].deg;
                }
            }
        }
        switch (st->ff_bits) {
            case 0:
                bs->cf_qq[bl+k] = mat->cf_qq[rows[i][COEFFS]];
                break;
            case 8:
                bs->cf_8[bl+k]  = mat->cf_8[rows[i][COEFFS]];
                break;
            case 16:
                bs->cf_16[bl+k] = mat->cf_16[rows[i][COEFFS]];
                break;
            case 32:
                bs->cf_32[bl+k] = mat->cf_32[rows[i][COEFFS]];
                break;
            case 64:
                bs->cf_64[bl+k] = mat->cf_64[rows[i][COEFFS]];
                break;
            default:
                bs->cf_32[bl+k] = mat->cf_32[rows[i][COEFFS]];
                break;
        }
        rows[i][COEFFS]   = bl+k;
        bs->hm[bl+k]      = rows[i];
        bs->hm[bl+k][DEG] = deg;
        /* over the integers only 1 generates the whole ring */
        if (deg == 0 && (st->zz == 0
                    || mpz_cmp_ui(bs->cf_qq[bl+k][0], 1) == 0)) {
            bs->constant  = 1;
        }
#if 0
        if (st->ff_bits == 32) {
            printf("new element (%u): length %u | degree %d | ", bl+k, bs->hm[bl+k][LENGTH], bs->hm[bl+k][DEG]);
            int kk = 0;
            /* for (int kk=0; kk<bs->hm[bl+k][LENGTH]; ++kk) { */
            printf("%u | ", bs->cf_32[bl+k][kk]);
            for (int jj=0; jj < sht->evl; ++jj) {
                printf("%u ", sht->ev[bs->hm[bl+k][OFFSET+kk]][jj]);
            }
            /* printf(" || ");
             * } */
            printf("\n");
        }
#endif
    }

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->convert_ctime +=  ct1 - ct0;
    st->convert_rtime +=  rt1 - rt0;
}
