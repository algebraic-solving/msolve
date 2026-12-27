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


#include "f4.h"
#include "gmp_u64.h"
#include "../msolve/streams.h"

static void final_remove_redundant_elements(
        bs_t *bs,
        md_t *md,
        const ht_t * const ht
        )
{
    len_t i, j;
    for (i = 0; i < bs->lml; ++i) {
        hm_t nch = bs->hm[bs->lmps[i]][OFFSET];
        for (j = 0; j < i; ++j) {
            if (bs->red[bs->lmps[j]] == 0
                    && check_monomial_division(nch, bs->hm[bs->lmps[j]][OFFSET], ht)
                    ) {
                bs->red[bs->lmps[i]]  =   1;
                md->num_redundant++;
                break;
            }
        }
        for (j = i+1; j < bs->lml; ++j) {
            if (bs->red[bs->lmps[j]] == 0
                    && check_monomial_division(nch, bs->hm[bs->lmps[j]][OFFSET], ht)
                    ) {
                bs->red[bs->lmps[i]]  =   1;
                md->num_redundant++;
                break;
            }
        }
    }
    j = 0;
    for (i = 0; i < bs->lml; ++i) {
        if (bs->red[bs->lmps[i]] == 0) {
            bs->lm[j]   = bs->lm[i];
            bs->lmps[j] = bs->lmps[i];
            ++j;
        }
    }
    bs->lml = j;
}

/* The parameters themselves are handled by julia, thus we only
 * free what they are pointing to, julia's garbage collector then
 * takes care of everything leftover. */
void free_f4_julia_result_data(
        void (*freep) (void *),
        int32_t **blen, /* length of each poly in basis */
        int32_t **bexp, /* basis exponent vectors */
        void **bcf,      /* coefficients of basis elements */
        const int64_t ngens,
        const int64_t field_char
        )
{
    /* lengths resp. nterms */
    int32_t *lens  = *blen;

    int64_t i;
    int64_t len = 0;
    for (i = 0; i < ngens; ++i) {
        len += (int64_t)lens[i];
    }

    (*freep)(lens);
    lens  = NULL;
    *blen = lens;

    /* exponent vectors */
    int32_t *exps = *bexp;
    (*freep)(exps);
    exps  = NULL;
    *bexp = exps;

    /* coefficients */
    if (field_char == 0) {
        mpz_t **cfs = (mpz_t **)bcf;
        for (i = 0; i < len; ++i) {
            mpz_clear((*cfs)[i]);
        }
        (*freep)(*cfs);
        *cfs = NULL;
    } else {
        if (field_char > 0) {
            int32_t *cfs  = *((int32_t **)bcf);
            (*freep)(cfs);
            cfs = NULL;
        }
    }
    *bcf  = NULL;
}

static void clear_matrix(
        mat_t *mat
        )
{
    /* the bit arrays lie in mat->rbb, see allocate_reducer_bit_arrays() */
    free(mat->rbb);
    mat->rbb  = NULL;
    mat->rbal = 0;
    free(mat->rba);
    mat->rba  = NULL;
    free(mat->rr);
    mat->rr = NULL;
    free(mat->rrb);
    mat->rrb = NULL;
    mat->rcf = NULL;
    mat->rin = 0;
    free(mat->tr);
    mat->tr  = NULL;
    free(mat->cf_8);
    mat->cf_8 = NULL;
    free(mat->cf_16);
    mat->cf_16  = NULL;
    free(mat->cf_32);
    mat->cf_32  = NULL;
    free(mat->cf_64);
    mat->cf_64  = NULL;
    free(mat->cf_qq);
    mat->cf_qq  = NULL;
    free(mat->cf_ab_qq);
    mat->cf_ab_qq  = NULL;
}

#if 0
static void intermediate_reduce_basis(
        bs_t *bs,
        mat_t *mat,
        hi_t **hcmp,
        ht_t **bhtp,
        ht_t **shtp,
        md_t *st
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    len_t i, j;

    ht_t *bht   = *bhtp;
    ht_t *sht   = *shtp;
    hi_t *hcm   = *hcmp;
    exp_t etmp[bht->evl];
    memset(etmp, 0, (unsigned long)(bht->evl) * sizeof(exp_t));

    mat->rr = (hm_t **)malloc((unsigned long)bs->lml * 2 * sizeof(hm_t *));
    mat->nr = 0;
    mat->sz = 2 * bs->lml;

    /* add all non-redundant basis elements as matrix rows */
    for (i = 0; i < bs->lml; ++i) {
        mat->rr[mat->nr] = multiplied_poly_to_matrix_row(
                sht, bht, 0, etmp, bs->hm[bs->lmps[i]]);
        sht->hd[mat->rr[mat->nr][OFFSET]].idx  = 1;
        mat->nr++;
    }
    mat->nc = mat->nr; /* needed for correct counting in symbol */
    symbolic_preprocessing(mat, bs, st, sht, bht);
    /* no known pivots, we need mat->ncl = 0, so set all indices to 1 */
    for (i = 0; i < sht->eld; ++i) {
        sht->hd[i].idx = 1;
    }

    /* generate hash <-> column mapping */
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "reduce intermediate basis ");
        fflush(VERBSTREAM);
    }
    convert_hashes_to_columns(mat, st, sht);
    mat->nc = mat->ncl + mat->ncr;
    /* sort rows */
    sort_matrix_rows_decreasing(mat->rr, mat->nru);
    /* do the linear algebra reduction, do NOT free basis data */
    interreduce_matrix_rows(mat, bs, st, 0);
    /* remap rows to basis elements (keeping their position in bs) */
    convert_sparse_matrix_rows_to_basis_elements(mat, bs, bht, sht, st);

    clear_matrix(mat);
    clean_hash_table(sht);

    /* printf("bs->lml %u | bs->ld %u | mat->np %u\n", bs->lml, bs->ld, mat->np); */
    /* we may have added some multiples of reduced basis polynomials
     * from the matrix, so we get rid of them. */
    i = 0;
    for (i = 0; i < bs->ld; ++i) {
        for (j = 0; j < mat->np; ++j) {
            if (bs->hm[i][OFFSET] == bs->hm[bs->ld+j][OFFSET]) {
                free(bs->hm[i]);
                bs->hm[i] = bs->hm[bs->ld+j];
                bs->hm[i][COEFFS] = i;
                switch(st->ff_bits) {
                    case 8:
                        free(bs->cf_8[i]);
                        bs->cf_8[i] = bs->cf_8[bs->ld+j];
                        break;
                    case 16:
                        free(bs->cf_16[i]);
                        bs->cf_16[i] = bs->cf_16[bs->ld+j];
                        break;
                    case 32:
                        free(bs->cf_32[i]);
                        bs->cf_32[i] = bs->cf_32[bs->ld+j];
                        break;
                    case 64:
                        free(bs->cf_64[i]);
                        bs->cf_64[i] = bs->cf_64[bs->ld+j];
                        break;
                }
            }
        }
    }
    for (i = bs->ld; i < bs->ld+mat->np; ++i) {
        bs->hm[i] = NULL;
        switch(st->ff_bits) {
            case 8:
                bs->cf_8[i] = NULL;
                break;
            case 16:
                bs->cf_16[i] = NULL;
                break;
            case 32:
                bs->cf_32[i] = NULL;
                break;
            case 64:
                bs->cf_64[i] = NULL;
                break;
        }
    }
    *hcmp = hcm;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->reduce_gb_ctime = ct1 - ct0;
    st->reduce_gb_rtime = rt1 - rt0;
    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "%13.2f sec\n", rt1-rt0);
    }

    if (st->info_level > 1) {
        fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
    }
}
#endif

static void reduce_basis(
        bs_t *bs,
        mat_t *mat,
        md_t *md
        )
{
    /* timings */
    double ct, rt;
    ct = cputime();
    rt = realtime();

    len_t i, j, k;

    ht_t *bht   = bs->ht;
    ht_t *sht   = md->ht;
    exp_t etmp[bht->evl];
    memset(etmp, 0, (unsigned long)(bht->evl) * sizeof(exp_t));

    md->in_final_reduction_step = 1;

    mat->rr = (hm_t **)malloc((unsigned long)bs->lml * 2 * sizeof(hm_t *));
    mat->nr = 0;
    mat->sz = 2 * bs->lml;

    /* add all non-redundant basis elements as matrix rows */
    for (i = 0; i < bs->lml; ++i) {
        mat->rr[mat->nr] = multiplied_poly_to_matrix_row(
                sht, bht, 0, etmp, bs->hm[bs->lmps[i]]);
        sht->hd[mat->rr[mat->nr][OFFSET]].idx  = 1;
        mat->nr++;
    }
    mat->nc = mat->nr; /* needed for correct counting in symbol */
    symbolic_preprocessing(mat, bs, md);
    /* no known pivots, we need mat->ncl = 0, so set all indices to 1 */
    for (i = 0; i < sht->eld; ++i) {
        sht->hd[i].idx = 1;
    }

    /* generate hash <-> column mapping */
    if (md->info_level > 1) {
        fprintf(VERBSTREAM, "reduce final basis ");
        fflush(VERBSTREAM);
    }
    convert_hashes_to_columns(mat, md, sht);
    mat->nc = mat->ncl + mat->ncr;
    /* sort rows */
    sort_matrix_rows_decreasing(mat->rr, mat->nru);
    /* do the linear algebra reduction and free basis data afterwards */
    interreduce_matrix_rows(mat, bs, md, 1);

    convert_sparse_matrix_rows_to_basis_elements(
            1, mat, bs, bht, sht, md);

    /* set sht = NULL, otherwise we might run in a double-free
     * of sht and bht at the end */
    /* sht     = NULL;
    md->ht  = sht; */

    bs->ld  = mat->np;

    /* clean_hash_table(sht); */
    clear_matrix(mat);

    /* we may have added some multiples of reduced basis polynomials
     * from the matrix, so we get rid of them. */
    k = 0;
    i = 0;
start:
    for (; i < bs->ld; ++i) {
        for (j = 0; j < k; ++j) {
            if (check_monomial_division(
                        bs->hm[bs->ld-1-i][OFFSET],
                        bs->hm[bs->lmps[j]][OFFSET], bht)) {
                ++i;
                goto start;
            }
        }
        bs->lmps[k] = bs->ld-1-i;
        bs->lm[k++] = bht->hd[bs->hm[bs->ld-1-i][OFFSET]].sdm;
    }
    bs->lml = k;

    md->in_final_reduction_step = 0;

    print_round_timings(VERBSTREAM, md, rt, ct);
    print_round_information_footer(VERBSTREAM, md);
}

/* Puts the input generators bs->hm[0], ..., bs->hm[ngens-1] in reduced row
 * echelon form: one matrix holds the generators alone, without reducers,
 * and its new pivots replace them. The new generators span the same vector
 * space, so the ideal is unchanged; generators depending on the others
 * vanish. The signature-based F4 reduces a row only by rows of smaller
 * signature, so without this step the tails of the generators may keep
 * lead terms of other generators, which blows up the first matrices. */
static int32_t echelonize_input_generators(
        mat_t *mat,
        bs_t *bs,
        md_t *md
        )
{
    len_t i, j, k;

    ht_t *bht      = bs->ht;
    ht_t *sht      = md->ht;
    const len_t ng = (len_t)md->ngens;

    if (ng < 2 || bht->boolean || md->ff_bits == 0) {
        return 0;
    }

    exp_t etmp[bht->evl];
    memset(etmp, 0, (unsigned long)(bht->evl) * sizeof(exp_t));

    mat->tr = (hm_t **)malloc((unsigned long)ng * sizeof(hm_t *));
    mat->rr = NULL;
    mat->sz = mat->nr = mat->nrl = ng;
    mat->nru = mat->nc = 0;
    for (i = 0; i < ng; ++i) {
        mat->tr[i]         = multiplied_poly_to_matrix_row(
                sht, bht, 0, etmp, bs->hm[i]);
        mat->tr[i][MULT]   = 0;
        mat->tr[i][BINDEX] = i;
    }
    /* the generators' monomials are in the basis hash table already,
     * so the new rows are mapped back without inserting into it */
    hi_t *s2b = (hi_t *)malloc((unsigned long)sht->eld * sizeof(hi_t));
    for (i = 0; i < ng; ++i) {
        const hm_t * const r = mat->tr[i];
        const hm_t * const b = bs->hm[i];
        for (j = OFFSET; j < r[LENGTH]+OFFSET; ++j) {
            s2b[r[j]] = b[j];
        }
    }
    /* no known pivots: all columns are right columns */
    for (i = 1; i < sht->eld; ++i) {
        sht->hd[i].idx = 1;
    }
    if (md->info_level > 1) {
        fprintf(VERBSTREAM, "input in echelon form ");
    }
    convert_hashes_to_columns(mat, md, sht);
    mat->nc = mat->ncl + mat->ncr;

    /* the echelon form is not part of the trace, each prime computes it,
     * the lead terms are compared below. Its rows are taken in the order
     * of the generators whose rows won their pivots, which depends on the
     * order of the reductions in parallel, so it is computed with one
     * thread: the order must be the same at all primes. */
    const tl_t tl   = md->trace_level;
    const int32_t nt = md->nthrds;
    md->trace_level = NO_TRACER;
    md->nthrds      = 1;
    linear_algebra(mat, bs, bs, md);
    md->trace_level = tl;
    md->nthrds      = nt;
    if (md->info_level > 1) {
        fprintf(VERBSTREAM, "\n");
    }

    const len_t np  = mat->np;
    const hi_t *hcm = md->hcm;
    hm_t **rows     = mat->tr;

    /* the old generators are not needed anymore */
    for (i = 0; i < ng; ++i) {
        const len_t ci = bs->hm[i][COEFFS];
        switch (md->ff_bits) {
            case 8:
                free(bs->cf_8[ci]);
                bs->cf_8[ci] = NULL;
                break;
            case 16:
                free(bs->cf_16[ci]);
                bs->cf_16[ci] = NULL;
                break;
            case 32:
                free(bs->cf_32[ci]);
                bs->cf_32[ci] = NULL;
                break;
            case 64:
                free(bs->cf_64[ci]);
                bs->cf_64[ci] = NULL;
                break;
            default:
                break;
        }
        free(bs->hm[i]);
        bs->hm[i] = NULL;
    }
    /* the rows stand at the position of the generator whose row won its
     * pivot; the basis takes them in the generators' order, which fixes
     * the order of the indices of the signatures (gebauer-1988 §4.6:
     * with the inputs ordered by decreasing head term, an element is
     * redundant exactly when a later one's head term divides its own) */
    hm_t **gold = (hm_t **)calloc((unsigned long)ng, sizeof(hm_t *));
    len_t ngs = 0; /* rows that kept the index of their generator */
    for (k = 0; k < np; ++k) {
        const len_t b = (len_t)rows[k][BINDEX];
        if (b < ng && gold[b] == NULL) {
            gold[b] = rows[k];
            ngs++;
        }
    }
    if (ngs != np) {
        /* the linear algebra combined rows, so the indices of the
         * generators are lost (probabilistic variants); take the rows in
         * the echelon's pivot order, largest lead term first */
        memset(gold, 0, (unsigned long)ng * sizeof(hm_t *));
        for (k = 0; k < np; ++k) {
            gold[k] = rows[np-1-k];
        }
    }
    /* compact the surviving rows in generator order */
    {
        len_t kk = 0;
        for (k = 0; k < ng; ++k) {
            if (gold[k] != NULL) {
                gold[kk++] = gold[k];
            }
        }
    }
    for (k = 0; k < np; ++k) {
        hm_t *r         = gold[k];
        const len_t len = r[LENGTH]+OFFSET;
        for (j = OFFSET; j < len; ++j) {
            r[j] = s2b[hcm[r[j]]];
        }
        deg_t deg = bht->hd[r[OFFSET]].deg;
        if (md->nev > 0) {
            for (j = OFFSET+1; j < len; ++j) {
                if (deg < bht->hd[r[j]].deg) {
                    deg = bht->hd[r[j]].deg;
                }
            }
        }
        switch (md->ff_bits) {
            case 8:
                bs->cf_8[k]  = mat->cf_8[r[COEFFS]];
                break;
            case 16:
                bs->cf_16[k] = mat->cf_16[r[COEFFS]];
                break;
            case 32:
                bs->cf_32[k] = mat->cf_32[r[COEFFS]];
                break;
            case 64:
                bs->cf_64[k] = mat->cf_64[r[COEFFS]];
                break;
            default:
                break;
        }
        r[COEFFS] = k;
        r[DEG]    = deg;
        bs->hm[k] = r;
        if (deg == 0) {
            bs->constant = 1;
        }
    }
    free(gold);
    free(s2b);
    clean_hash_table(sht);
    clear_matrix(mat);

    /* when learning a trace the lead terms are recorded, when applying it
     * they must agree, otherwise the prime is bad */
    int32_t bad = 0;
    if (md->trace_level == LEARN_TRACER) {
        md->tr->ech  = 1;
        md->tr->gnlm = np;
        md->tr->glm  = (hm_t *)malloc((unsigned long)(np + 1) * sizeof(hm_t));
        for (k = 0; k < np; ++k) {
            md->tr->glm[k] = bs->hm[k][OFFSET];
        }
    } else if (md->trace_level == APPLY_TRACER) {
        bad = np != md->tr->gnlm;
        for (k = 0; k < np && bad == 0; ++k) {
            bad = bs->hm[k][OFFSET] != md->tr->glm[k];
        }
    }
    md->ngens = np;
    return bad;
}

/* copies resp. restores the input generators bs->hm[0], ..., bs->hm[n-1]
 * with their coefficients */
static void copy_generators(
        hm_t ***hp,
        void ***cp,
        const bs_t * const bs,
        const len_t n,
        const md_t * const md
        )
{
    len_t i;
    hm_t **h = (hm_t **)malloc((unsigned long)(n + 1) * sizeof(hm_t *));
    void **c = (void **)malloc((unsigned long)(n + 1) * sizeof(void *));
    for (i = 0; i < n; ++i) {
        const hm_t *b    = bs->hm[i];
        const len_t len  = b[LENGTH];
        const len_t ci   = b[COEFFS];
        h[i] = (hm_t *)malloc((unsigned long)(len + OFFSET) * sizeof(hm_t));
        memcpy(h[i], b, (unsigned long)(len + OFFSET) * sizeof(hm_t));
        const void *src  = md->ff_bits == 8 ? (const void *)bs->cf_8[ci]
            : md->ff_bits == 16 ? (const void *)bs->cf_16[ci]
            : md->ff_bits == 64 ? (const void *)bs->cf_64[ci]
            : (const void *)bs->cf_32[ci];
        const size_t sz  = md->ff_bits == 8 ? 1 : (md->ff_bits == 16 ? 2
                : (md->ff_bits == 64 ? 8 : 4));
        c[i] = malloc((unsigned long)len * sz);
        memcpy(c[i], src, (unsigned long)len * sz);
    }
    *hp = h;
    *cp = c;
}

static void restore_generators(
        hm_t **h,
        void **c,
        bs_t *bs,
        const len_t n,
        md_t *md
        )
{
    len_t i;
    /* the current generators go */
    for (i = 0; i < (len_t)md->ngens; ++i) {
        const len_t ci = bs->hm[i][COEFFS];
        switch (md->ff_bits) {
            case 8:
                free(bs->cf_8[ci]);
                bs->cf_8[ci] = NULL;
                break;
            case 16:
                free(bs->cf_16[ci]);
                bs->cf_16[ci] = NULL;
                break;
            case 64:
                free(bs->cf_64[ci]);
                bs->cf_64[ci] = NULL;
                break;
            default:
                free(bs->cf_32[ci]);
                bs->cf_32[ci] = NULL;
                break;
        }
        free(bs->hm[i]);
        bs->hm[i] = NULL;
    }
    for (i = 0; i < n; ++i) {
        h[i][COEFFS] = i;
        bs->hm[i]    = h[i];
        switch (md->ff_bits) {
            case 8:
                bs->cf_8[i] = (cf8_t *)c[i];
                break;
            case 16:
                bs->cf_16[i] = (cf16_t *)c[i];
                break;
            case 64:
                bs->cf_64[i] = (cf64_t *)c[i];
                break;
            default:
                bs->cf_32[i] = (cf32_t *)c[i];
                break;
        }
    }
    free(h);
    free(c);
    md->ngens = n;
}

/* decreasing lead monomials, ties by increasing position */
static int gens_lead_cmp(
        const void *a,
        const void *b,
        void *htp
        )
{
    /* pointers to the positions of the generators in bs->hm */
    hm_t * const * const x = *(hm_t * const * const *)a;
    hm_t * const * const y = *(hm_t * const * const *)b;
    const int c = monomial_cmp((*y)[OFFSET], (*x)[OFFSET], (const ht_t *)htp);
    if (c != 0) {
        return c;
    }
    return (x > y) - (x < y);
}

/* puts the input generators in the order perm: the i-th one is the
 * perm[i]-th one before */
static void permute_input_generators(
        bs_t *bs,
        const len_t * const perm,
        const len_t n
        )
{
    len_t i;

    hm_t **h = (hm_t **)malloc((unsigned long)n * sizeof(hm_t *));
    for (i = 0; i < n; ++i) {
        h[i] = bs->hm[perm[i]];
    }
    memcpy(bs->hm, h, (unsigned long)n * sizeof(hm_t *));
    free(h);
}

/* Sorts the input generators by decreasing lead monomials, ties keep
 * their order, and returns the permutation, see
 * permute_input_generators(). The update enters them in this order, then
 * the Gebauer-Moeller criteria remove more pairs, as for the new elements
 * of a round, which are entered with the largest lead monomial first. */
static len_t *sort_input_generators(
        bs_t *bs,
        const md_t * const md
        )
{
    len_t i;
    const len_t n = (len_t)md->ngens;

    hm_t ***p = (hm_t ***)malloc((unsigned long)n * sizeof(hm_t **));
    for (i = 0; i < n; ++i) {
        p[i] = bs->hm + i;
    }
    sort_r(p, (unsigned long)n, sizeof(hm_t **), gens_lead_cmp, bs->ht);
    len_t *perm = (len_t *)malloc((unsigned long)n * sizeof(len_t));
    for (i = 0; i < n; ++i) {
        perm[i] = (len_t)(p[i] - bs->hm);
    }
    free(p);
    permute_input_generators(bs, perm, n);
    return perm;
}

static void reduce_tails_by_linear_elements_p(
        bs_t *bs,
        md_t *md,
        const len_t nold
        );

static void substitute_linear_generators_p(
        bs_t *bs,
        md_t *md
        );

static int32_t initialize_f4(
        bs_t **lbsp,
        md_t **lmdp,
        mat_t **matp,
        md_t *gmd,
        bs_t *gbs,
        uint64_t fc,
        int32_t *errp
        )
{
    bs_t *bs     = *lbsp;
    mat_t *mat   = *matp;
    int32_t done = 0;
    md_t *md     = *lmdp;

    md      = copy_meta_data(gmd, fc);
    md->fc  = fc;
    md->hcm = (hi_t *)malloc(sizeof(hi_t));
    md->mat_nterms = 0;
    md->max_mat_nterms = 0;

    if (gmd->fc != fc) {
        if (gmd->f4_qq_round != 2) {
            reset_function_pointers(fc, md->laopt);
        }
        bs = copy_basis_mod_p(gbs, md);
        /* no tracer with the sparse-dense (-l 1) and the probabilistic
         * (-l 42, 44) linear algebra: they do not record a trace */
        if (md->laopt > 1 && md->laopt < 40) {
            if (md->trace_level != APPLY_TRACER) {
                md->trace_level = LEARN_TRACER;
            }
        }
    } else {
        bs = gbs;
        md->trace_level = NO_TRACER;
    }
    normalize_initial_basis(bs, fc);
    md->ht = initialize_secondary_hash_table(bs->ht, md);

    /* matrix holding sparse information generated
       during symbolic preprocessing */
    mat = (mat_t *)calloc(1, sizeof(mat_t));

    if (md->trace_level != APPLY_TRACER) {
        /* pair set */
        md->ps = initialize_pairset();

        /* reset bs->ld for first update process */
        bs->ld  = 0;
    } else {
        bs->ld = md->ngens;
        start_trace_cache(md, bs);
    }

    /* TODO: make this a command line argument */
    md->max_gb_degree = INT32_MAX;

    /* link tracer into basis */
    if (md->trace_level == LEARN_TRACER) {
        md->tr = initialize_trace(bs, md);
        md->min_deg_in_first_deg_fall = INT32_MAX;
    }

    /* the linear input generators give values to variables, which are
     * substituted in the other generators before any computation */
    if (md->trace_level == NO_TRACER && md->nev == 0
            && (md->fc & (md->fc - 1)) != 0 && md->zz == 0 && md->ff_bits >= 8
            && md->ff_bits <= 32 && bs->ht->mo == 0 && !bs->ht->boolean) {
        substitute_linear_generators_p(bs, md);
    }

    /* the signature-based F4 computes the basis or hands over to F4,
     * which then starts from the input generators in echelon form */
    md->sig_f4 = neogb_sig_f4;
    *lbsp  = bs;
    *matp  = mat;
    *lmdp  = md;
    if (md->trace_level == APPLY_TRACER) {
        /* as when the trace was learned */
        if (md->tr->ech) {
            bs->ld = 0;
            if (echelonize_input_generators(mat, bs, md)) {
                *errp = 1;
                return 1;
            }
            bs->ld = md->ngens;
        }
        if (md->tr->gperm != NULL) {
            permute_input_generators(bs, md->tr->gperm, (len_t)md->ngens);
        }
        if (md->tr->sgr != NULL) {
            if (!sig_f4_replay(bs, md, (sg_rec_t *)md->tr->sgr)) {
                if (md->info_level > 0) {
                    fprintf(ERRSTREAM, "Signature-based trace does not apply, bad prime.");
                }
                *errp = 1;
            }
            return 1;
        }
    } else if (sig_f4_applicable(bs, md)) {
        bs->ld = 0;
        /* F4 starts from the input generators as read where the signature
         * based F4 hands over */
        const len_t ng0 = (len_t)md->ngens;
        hm_t **gh0 = NULL;
        void **gc0 = NULL;
        copy_generators(&gh0, &gc0, bs, ng0, md);
        echelonize_input_generators(mat, bs, md);
        sg_rec_t *rec = NULL;
        if (md->trace_level == LEARN_TRACER) {
            rec = (sg_rec_t *)calloc(1, sizeof(sg_rec_t));
        }
        const int sr = sig_f4(bs, md, rec);
        if (sr == 2) {
            /* F4 goes on from the elements of the signature-based run */
            for (len_t i = 0; i < ng0; ++i) {
                free(gh0[i]);
                free(gc0[i]);
            }
            free(gh0);
            free(gc0);
            md->ngens = (int32_t)bs->ld;
            bs->ld  = 0;
            bs->lo  = 0;
            bs->lml = 0;
            bs->constant = 0;
        } else if (sr) {
            if (rec != NULL) {
                md->tr->sgr = rec;
            }
            for (len_t i = 0; i < ng0; ++i) {
                free(gh0[i]);
                free(gc0[i]);
            }
            free(gh0);
            free(gc0);
            return 1;
        } else {
        sg_rec_free(rec);
        restore_generators(gh0, gc0, bs, ng0, md);
        if (md->trace_level == LEARN_TRACER) {
            md->tr->ech = 0;
            free(md->tr->glm);
            md->tr->glm  = NULL;
            md->tr->gnlm = 0;
        }
        bs->ld = 0;
        }
    }

    /* move input generators to basis and generate first spairs.
       always check redundancy since input generators may be redundant
       even so they are homogeneous. */
    if (md->trace_level != APPLY_TRACER) {
        len_t *perm = sort_input_generators(bs, md);
        if (md->trace_level == LEARN_TRACER) {
            md->tr->gperm = perm;
        }
        md->np = md->ngens;
        done   = update(bs, md);
        if (md->sg_keep != NULL) {
            /* the S-pairs of the elements of a signature-based run which
             * were removed by its criteria or reduced in its rounds are
             * not reduced again */
            spair_t *ps = md->ps->p;
            len_t k = 0;
            for (len_t i = 0; i < md->ps->ld; ++i) {
                int keep = 1;
                if (ps[i].gen1 < (len_t)md->ngens && ps[i].gen2 < (len_t)md->ngens) {
                    len_t x = perm[ps[i].gen1];
                    len_t y = perm[ps[i].gen2];
                    if (x < y) {
                        const len_t t = x;
                        x = y;
                        y = t;
                    }
                    keep = x >= md->sg_nkeep
                        || (md->sg_keep[x][y / 64] >> (y % 64)) & 1;
                }
                if (keep) {
                    ps[k++] = ps[i];
                }
            }
            md->ps->ld = k;
        }
        if (md->trace_level != LEARN_TRACER) {
            free(perm);
        }
        /* the generators may hold linear elements, e.g. the elements of a
         * signature-based run F4 goes on from */
        if (!done && md->trace_level == NO_TRACER && md->nev == 0
                && (md->fc & (md->fc - 1)) != 0 && md->zz == 0 && md->ff_bits >= 8
                && md->ff_bits <= 32 && bs->ht->mo == 0
                && !bs->ht->boolean) {
            reduce_tails_by_linear_elements_p(bs, md, 0);
        }
    }
    /* when applying a trace, the rounds insert the terms of their
     * matrices in the basis hash table, which the applications share, so
     * that the next applications find them there, and the new basis
     * elements need not be inserted, see round_hash_table(). Otherwise a
     * hash table per round, which holds only its columns, is faster. */
    if ((md->trace_level == APPLY_TRACER && bs->ght && !bs->ht->boolean) || (md->trace_level == NO_TRACER && !bs->ht->boolean && md->zz == 0 && md->fc != 2)) {
        start_matrix_columns(bs->ht);
    }

    *lbsp  = bs;
    *matp  = mat;
    *lmdp  = md;

    return done;
}

/* frees the mat->np new rows of mat->tr and their coefficient arrays
 * (used when they are not moved to the basis) */
static void free_new_matrix_rows(
    mat_t *mat,
    const md_t * const md
    )
{
    len_t i;
    if (mat->tr == NULL) {
        return;
    }
    for (i = 0; i < mat->np; ++i) {
        hm_t *row = mat->tr[i];
        if (row == NULL) {
            continue;
        }
        switch (md->ff_bits) {
            case 8:
                free(mat->cf_8[row[COEFFS]]);
                mat->cf_8[row[COEFFS]] = NULL;
                break;
            case 16:
                free(mat->cf_16[row[COEFFS]]);
                mat->cf_16[row[COEFFS]] = NULL;
                break;
            case 32:
                free(mat->cf_32[row[COEFFS]]);
                mat->cf_32[row[COEFFS]] = NULL;
                break;
            case 64:
                free(mat->cf_64[row[COEFFS]]);
                mat->cf_64[row[COEFFS]] = NULL;
                break;
            default:
                break;
        }
        free(row);
        mat->tr[i] = NULL;
    }
    mat->np = 0;
}

/* Over the integers the rows of a matrix generate a lattice which the
 * linear algebra keeps, see la_zz.c. Returns the lead columns and basis
 * indices of the rows of mat, sorted, as (column << 32) | index. */
static uint64_t *zz_matrix_rows(
    const mat_t * const mat,
    len_t *nrp
    )
{
    len_t i;

    const len_t nr = mat->nru + mat->nrl;
    uint64_t *r = (uint64_t *)malloc((unsigned long)(nr+1) * sizeof(uint64_t));
    for (i = 0; i < mat->nru; ++i) {
        r[i] = ((uint64_t)mat->rr[i][OFFSET] << 32) | mat->rr[i][BINDEX];
    }
    for (i = 0; i < mat->nrl; ++i) {
        r[mat->nru+i] = ((uint64_t)mat->tr[i][OFFSET] << 32) | mat->tr[i][BINDEX];
    }
    qsort(r, (unsigned long)nr, sizeof(uint64_t), cmp_uint64);
    *nrp = nr;
    return r;
}

/* stores in md->zz_roff and md->zz_rbi for each new pivot of mat the basis
 * indices of the rows r of the matrix with its lead column; the new
 * elements become basis elements in the order of decreasing positions in
 * mat->tr, see convert_sparse_matrix_rows_to_basis_elements */
static void zz_rows_of_new_elements(
    md_t *md,
    const mat_t * const mat,
    const uint64_t * const r,
    const len_t nr
    )
{
    len_t i, k;

    const len_t np = mat->np;
    md->zz_roff = (len_t *)malloc((unsigned long)(np+1) * sizeof(len_t));
    len_t *lo = (len_t *)malloc((unsigned long)(np+1) * sizeof(len_t));
    md->zz_roff[0] = 0;
    for (k = 0; k < np; ++k) {
        const uint64_t c = (uint64_t)mat->tr[np-1-k][OFFSET];
        /* first row with column c */
        len_t a = 0, b = nr;
        while (a < b) {
            const len_t m = a + (b - a) / 2;
            if ((r[m] >> 32) < c) {
                a = m + 1;
            } else {
                b = m;
            }
        }
        lo[k] = a;
        for (i = a; i < nr && (r[i] >> 32) == c; ++i);
        md->zz_roff[k+1] = md->zz_roff[k] + (i - a);
    }
    md->zz_rbi = (bl_t *)malloc((unsigned long)(md->zz_roff[np]+1) * sizeof(bl_t));
    for (k = 0; k < np; ++k) {
        for (i = 0; i < md->zz_roff[k+1] - md->zz_roff[k]; ++i) {
            md->zz_rbi[md->zz_roff[k]+i] = (bl_t)(r[lo[k]+i] & 0xFFFFFFFF);
        }
    }
    free(lo);
}

static int relearn_cmp_u64(
        const void *a,
        const void *b
        )
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

/* When the trace is applied at the prime of its learning for its
 * relearning, see rl_t: the remainders md->rl->dm of the rows of the round
 * by the known pivots, recorded by the linear algebra in the order of the
 * rows of the trace, are stored in the coordinates of the new elements,
 * i.e. on the lead columns of the new pivots mat->tr[0], ...,
 * mat->tr[np-1] in increasing order, the i-th new pivot being the new
 * element np-1-i of the round, see
 * convert_sparse_matrix_rows_to_basis_elements(). */
static void record_round(
        md_t *md,
        const mat_t * const mat,
        const bs_t * const bs
        )
{
    len_t i, j;

    rl_t * const rl = md->rl;
    uint32_t * const d = rl->dm;
    rl->dm = NULL;
    const len_t r = md->trace_rd;
    const td_t * const td = md->tr->td + r;
    const len_t np = mat->np;
    if (d == NULL || np == 0 || np != td->nlm || np != td->tld / 2
            || bs->ld != td->ld0) {
        free(d);
        return;
    }
    const len_t ncl = mat->ncl;
    const len_t ncr = mat->ncr;
    uint64_t *ci = (uint64_t *)malloc((unsigned long)np * sizeof(uint64_t));
    for (i = 0; i < np; ++i) {
        ci[i] = ((uint64_t)mat->tr[i][OFFSET] << 32) | i;
    }
    qsort(ci, (unsigned long)np, sizeof(uint64_t), relearn_cmp_u64);
    uint32_t *a = (uint32_t *)malloc((unsigned long)np * np * sizeof(uint32_t));
    len_t *c    = (len_t *)malloc((unsigned long)np * sizeof(len_t));
    for (i = 0; i < np; ++i) {
        c[i] = np - 1 - (len_t)(ci[i] & 0xffffffffu);
    }
    for (j = 0; j < np; ++j) {
        const uint32_t * const x = d + (uint64_t)j * ncr;
        for (i = 0; i < np; ++i) {
            a[(uint64_t)j * np + i] = x[(ci[i] >> 32) - ncl];
        }
    }
    free(ci);
    free(d);
    rl->ta[r]   = a;
    rl->tcel[r] = c;
}

/* When the trace is learned again, see rl_t: the lead terms of the new
 * elements bs->hm[bs->ld], ... of the round are looked up in the ones of
 * the first trace. rl->fnew is set at the first one which is none of
 * them, from where on F4 no longer follows the first trace; before, the
 * rounds of the first trace giving lead terms which are not expected are
 * marked in rl->badr. */
static void relearn_check_lead_terms(
        md_t *md,
        const bs_t * const bs
        )
{
    len_t i;

    rl_t * const rl = md->rl;
    for (i = 0; i < md->np; ++i) {
        const uint64_t h = bs->hm[bs->ld + i][OFFSET];
        len_t lo = 0, hi = rl->nlms;
        while (lo < hi) {
            const len_t m = lo + (hi - lo) / 2;
            if ((rl->lms[m] >> 32) < h) {
                lo = m + 1;
            } else {
                hi = m;
            }
        }
        if (lo == rl->nlms || (rl->lms[lo] >> 32) != h) {
            if (rl->fnew < 0) {
                rl->fnew = ((int64_t)md->tr->ltd << 1) | (rl->ndrop == 0);
            }
            continue;
        }
        rl->seen[lo] = 1;
        if ((rl->lms[lo] & 1) == 0 && rl->fnew < 0) {
            rl->badr[(rl->lms[lo] & 0xffffffffu) >> 1] = 1;
        }
    }
}

#ifdef NEOGB_FLINT_DENSE_LA
static int cmp_hm(
        const void *a,
        const void *b
        )
{
    const hm_t x = *(const hm_t *)a;
    const hm_t y = *(const hm_t *)b;
    return (x > y) - (x < y);
}

/* the columns of the mat->np new pivots of a round whose matrix is stored
 * in the trace, by increasing column, if they are not known yet (see
 * tc_t): NULL otherwise */
static hm_t *new_pivot_columns(
        const trace_t * const tr,
        const md_t * const md,
        const mat_t * const mat
        )
{
    len_t i;

    if (md->trace_level != APPLY_TRACER || mat->np == 0
            || (md->tc_state != 1 && md->tc_state != 2)) {
        return NULL;
    }
    const tc_t * const tc = __atomic_load_n(tr->tc + md->trace_rd,
            __ATOMIC_ACQUIRE);
    if (tc == NULL || __atomic_load_n(&(tc->npc), __ATOMIC_ACQUIRE) != NULL) {
        return NULL;
    }
    hm_t *npc = (hm_t *)malloc((unsigned long)(mat->np + 1) * sizeof(hm_t));
    for (i = 0; i < mat->np; ++i) {
        npc[i] = mat->tr[i][OFFSET];
    }
    qsort(npc, (unsigned long)mat->np, sizeof(hm_t), cmp_hm);
    return npc;
}

/* stores the columns npc of the np new pivots of the round in its matrix
 * in the trace if the new elements bs->hm[bl], ..., bs->hm[bl+np-1] have
 * the lead terms of the trace: the later applications of the trace then
 * know the pivot columns of the dense block of the rows to be reduced, see
 * LA_FF(known_pivots_dense_rref). The matrix of this application is the
 * one in the trace, or it was stored there and has the same columns as
 * the one stored by another application at the same time: both come from
 * basis elements with the supports of the trace. npc is freed if it is
 * not taken. */
static void record_new_pivot_columns(
        trace_t *tr,
        const len_t rd,
        hm_t *npc,
        const bs_t * const bs,
        const len_t bl,
        const len_t np
        )
{
    len_t i;

    const td_t * const td = tr->td + rd;
    tc_t *tc = __atomic_load_n(tr->tc + rd, __ATOMIC_ACQUIRE);
    int ok = tc != NULL && np == td->nlm;
    if (ok) {
        hm_t *a = (hm_t *)malloc((unsigned long)(2 * np + 1) * sizeof(hm_t));
        hm_t *b = a + np;
        for (i = 0; i < np; ++i) {
            a[i] = bs->hm[bl+i][OFFSET];
            b[i] = td->nlms[i];
        }
        qsort(a, (unsigned long)np, sizeof(hm_t), cmp_hm);
        qsort(b, (unsigned long)np, sizeof(hm_t), cmp_hm);
        ok = memcmp(a, b, (unsigned long)np * sizeof(hm_t)) == 0;
        free(a);
    }
    if (!ok || !__sync_bool_compare_and_swap(&(tc->npc), NULL, npc)) {
        free(npc);
    }
}
#endif

static int32_t compute_new_elements(
    mat_t *mat,
    bs_t *bs,
    md_t *md,
    int32_t *errp
    )
{
    len_t i;

    ht_t *ht  = bs->ht;
    ht_t *sht = round_hash_table(bs, md);

    if (md->tc_state != 1) {
        convert_hashes_to_columns(mat, md, sht);
        sort_matrix_rows_decreasing(mat->rr, mat->nru);
        if (md->tc_state == 2) {
            store_matrix_in_trace_cache(md->tr, md->trace_rd,
                    mat, sht, md->hcm, bs, md);
        }
    }
    /* the rows of the matrix with the lead monomials of the new elements,
     * see update_basis_zz */
    uint64_t *zr = NULL;
    len_t nzr    = 0;
    free(md->zz_roff);
    free(md->zz_rbi);
    md->zz_roff = NULL;
    md->zz_rbi  = NULL;
    if (md->zz != 0 && md->tc_state != 1) {
        zr = zz_matrix_rows(mat, &nzr);
    }
    mat->deadline  = md->run_deadline;
    mat->work_stop = 0;
    linear_algebra(mat, bs, bs, md);
    if (mat->work_stop) {
        /* the run is given up, the rows made so far are not used */
        free_new_matrix_rows(mat, md);
        clear_matrix(mat);
        md->tc_state = 0;
        if (sht == ht) {
            reset_matrix_columns(sht);
        } else {
            clean_hash_table(sht);
        }
        free(zr);
        *errp = 5;
        return 1;
    }
    if (zr != NULL) {
        zz_rows_of_new_elements(md, mat, zr, nzr);
        free(zr);
    }

    /* a lead coefficient other than +-1 ends a computation which has to be
     * the image of an integer computation, see md->zz_unit */
    if (md->zz_unit != 0 && md->zz_nonunit != 0) {
        /* the linear algebra has stored this round in the trace, it is
         * freed with the trace */
        if (md->trace_level == LEARN_TRACER) {
            md->tr->ltd++;
        }
        free_new_matrix_rows(mat, md);
        clear_matrix(mat);
        md->tc_state = 0;
        *errp = 3;
        return 1;
    }

    /* check for bad prime */
    if (md->trace_level == APPLY_TRACER) {
        if (mat->np != md->tr->td[md->trace_rd].nlm) {
            if (md->info_level > 0) {
                fprintf(ERRSTREAM, "Wrong number of new elements, bad prime.");
            }
            /* new rows (and their coefficient arrays) are owned by the
             * matrix at this point, release them before bailing out */
            free_new_matrix_rows(mat, md);
            clear_matrix(mat);
            md->tc_state = 0;
            *errp = 1;
            return 1;
        }
    }
    if (md->rl != NULL && md->rl->rec != NULL
            && md->trace_level == APPLY_TRACER) {
        record_round(md, mat, bs);
    }
#ifdef NEOGB_FLINT_DENSE_LA
    /* the columns of the new pivots, before they are mapped back */
    hm_t *npc = new_pivot_columns(md->tr, md, mat);
#endif
    /* columns indices are mapped back to exponent hashes */
    if (mat->np > 0) {
        convert_sparse_matrix_rows_to_basis_elements(
                -1, mat, bs, ht, sht, md);
    }
#ifdef NEOGB_FLINT_DENSE_LA
    if (npc != NULL) {
        record_new_pivot_columns(md->tr, md->trace_rd, npc, bs, bs->ld,
                mat->np);
    }
#endif
    md->tc_state = 0;
    if (sht == ht) {
        reset_matrix_columns(sht);
    } else {
        clean_hash_table(sht);
    }
    /* all rows in mat are now polynomials in the basis,
     * so we do not need the rows anymore */
    clear_matrix(mat);

    /* check for bad prime */
    if (md->trace_level == APPLY_TRACER) {
        for (i = 0; i < md->np; ++i) {
            if (bs->hm[bs->ld+i][OFFSET] != md->tr->td[md->trace_rd].nlms[i]) {
                if (md->info_level > 0) {
                fprintf(ERRSTREAM, "Wrong leading term for new element %u/%u, bad prime.",
                        i, mat->np);
                }
                *errp = 2;
                return 1;
            }
        }
    }
    if (md->trace_level == LEARN_TRACER && md->np > 0) {
        md->tr->td[md->tr->ltd].ld0 = bs->ld;
        if (md->rl != NULL && md->rl->lms != NULL) {
            relearn_check_lead_terms(md, bs);
        }
        add_lms_to_trace(md->tr, bs, md->np);
        md->tr->ltd++;
    }
    if (md->trace_level == APPLY_TRACER) {
        bs->ld += md->np;
        md->trace_rd++;
        if (md->trace_rd >= md->tr->ltd) {
            return 1;
        }
    }

    return 0;
}

static void process_redundant_elements(
        bs_t *bs,
        md_t *md
        )
{
    len_t i, j;

    ht_t *ht = bs->ht;

    if (md->trace_level != APPLY_TRACER) {
        const len_t lml = bs->lml;
        for (i = 0; i < lml; ++i) {
            const hm_t nch    = bs->hm[bs->lmps[i]][OFFSET];
            const sdm_t ns    = ~bs->lm[i];
            len_t j0;
            /* the lead monomials which have no bit outside of the divisor
             * mask of the lead monomial i are the ones which may divide it,
             * these are checked in the order of the basis */
            for (j0 = 0; j0 < lml && bs->red[bs->lmps[i]] == 0; j0 += 64) {
                const len_t j1 = lml - j0 < 64 ? lml : j0 + 64;
                uint64_t bits = 0;
                j = j0;
#if defined(__AVX512F__)
                const __m512i vn = _mm512_set1_epi32((int)ns);
                for (; j + 16 <= j1; j += 16) {
                    bits |= (uint64_t)_mm512_testn_epi32_mask(
                            _mm512_loadu_si512((const void *)(bs->lm + j)), vn)
                        << (j - j0);
                }
#endif
#if defined(__AVX2__) && !defined(__AVX512F__)
                const __m256i vn2 = _mm256_set1_epi32((int)ns);
                const __m256i z2  = _mm256_setzero_si256();
                for (; j + 8 <= j1; j += 8) {
                    bits |= (uint64_t)(uint32_t)_mm256_movemask_ps(
                            _mm256_castsi256_ps(_mm256_cmpeq_epi32(
                                    _mm256_and_si256(_mm256_loadu_si256(
                                            (const __m256i *)(bs->lm + j)),
                                        vn2), z2))) << (j - j0);
                }
#elif defined(__aarch64__)
                const uint32x4_t vn = vdupq_n_u32(ns);
                const uint32x4_t z4 = vdupq_n_u32(0);
                static const uint32_t wt[4] = {1, 2, 4, 8};
                const uint32x4_t w  = vld1q_u32(wt);
                for (; j + 4 <= j1; j += 4) {
                    const uint32x4_t c = vceqq_u32(
                            vandq_u32(vld1q_u32(bs->lm + j), vn), z4);
                    bits |= (uint64_t)vaddvq_u32(vandq_u32(c, w)) << (j - j0);
                }
#endif
                for (; j < j1; ++j) {
                    bits |= (uint64_t)((bs->lm[j] & ns) == 0) << (j - j0);
                }
                while (bits != 0) {
                    j     = j0 + (len_t)__builtin_ctzll(bits);
                    bits  &= bits - 1;
                    if (j != i && bs->red[bs->lmps[j]] == 0
                            && check_monomial_division(nch,
                                bs->hm[bs->lmps[j]][OFFSET], ht)
                            && (md->zz == 0
                                || zz_lt_divides(bs, bs->lmps[j],
                                    bs->lmps[i], ht))) {
                        bs->red[bs->lmps[i]]  =   1;
                        md->num_redundant++;
                        break;
                    }
                }
            }
        }
        j = 0;
        for (i = 0; i < bs->lml; ++i) {
            if (bs->red[bs->lmps[i]] == 0) {
                bs->lm[j]   = bs->lm[i];
                bs->lmps[j] = bs->lmps[i];
                ++j;
            }
        }
        bs->lml = j;

        /* At the moment we do not directly remove the eliminated polynomials from
         * the resulting basis. */
#if 0
        if (md->nev > 0) {
            j = 0;
            for (i = 0; i < bs->lml; ++i) {
                if (ht->ev[bs->hm[bs->lmps[i]][OFFSET]][0] == 0) {
                    bs->lm[j]   = bs->lm[i];
                    bs->lmps[j] = bs->lmps[i];
                    ++j;
                }
            }
            bs->lml = j;
        }
#endif
    }
    if (md->trace_level == APPLY_TRACER) {
        /* apply non-redundant basis data from trace to basis
         * before interreduction */
        bs->lml  = md->tr->lml;
        free(bs->lmps);
        bs->lmps = (bl_t *)calloc((unsigned long)bs->lml,
                sizeof(bl_t));
        memcpy(bs->lmps, md->tr->lmps,
                (unsigned long)bs->lml * sizeof(bl_t));
        free(bs->lm);
        bs->lm   = (sdm_t *)calloc((unsigned long)bs->lml,
                sizeof(sdm_t));
        memcpy(bs->lm, md->tr->lm,
                (unsigned long)bs->lml * sizeof(sdm_t));
    }

    if (md->trace_level == LEARN_TRACER) {
        /* store information in trace */
        md->tr->lml  = bs->lml;
        md->tr->lmps = (bl_t *)calloc((unsigned long)md->tr->lml,
                sizeof(bl_t));
        memcpy(md->tr->lmps, bs->lmps,
                (unsigned long)md->tr->lml * sizeof(bl_t));
        md->tr->lm   = (sdm_t *)calloc((unsigned long)md->tr->lml,
                sizeof(sdm_t));
        memcpy(md->tr->lm, bs->lm,
                (unsigned long)md->tr->lml * sizeof(sdm_t));
        /* do not track the final reduction step */
    }
}

/* records the matrix of the final reduction in the trace as the round
 * td[ltd], see trace_t: the reducer rows found by the symbolic
 * preprocessing and the rows to be reduced, the minimal basis elements
 * multiplied by 1 */
static void record_final_reduction(
        const mat_t * const mat,
        const bs_t * const bs,
        md_t *md
        )
{
    len_t i;

    trace_t *tr = md->tr;
    ht_t *bht   = bs->ht;
    if (tr->ltd == tr->std) {
        tr->std *= 2;
        tr->td   = realloc(tr->td, (unsigned long)tr->std * sizeof(td_t));
        memset(tr->td + tr->std/2, 0, (unsigned long)tr->std/2 * sizeof(td_t));
    }
    exp_t *z = (exp_t *)calloc((unsigned long)bht->evl, sizeof(exp_t));
    if (bht->eld == bht->esz-1) {
        enlarge_hash_table(bht);
    }
    const hm_t one = insert_in_hash_table(z, bht);
    free(z);

    td_t *td = tr->td + tr->ltd;
    td->rld  = 2 * mat->nru;
    td->rri  = (len_t *)malloc((unsigned long)(td->rld + 1) * sizeof(len_t));
    for (i = 0; i < mat->nru; ++i) {
        td->rri[2*i]   = mat->rr[i][BINDEX];
        td->rri[2*i+1] = mat->rr[i][MULT];
    }
    td->tld  = 2 * mat->nrl;
    td->tri  = (len_t *)malloc((unsigned long)(td->tld + 1) * sizeof(len_t));
    for (i = 0; i < mat->nrl; ++i) {
        td->tri[2*i]   = bs->lmps[i];
        td->tri[2*i+1] = one;
    }
    td->rba  = (rba_t **)calloc((unsigned long)mat->nrl + 1, sizeof(rba_t *));
    td->nlms = NULL;
    td->nlm  = 0;
    td->deg  = 0;
    tr->fin  = 1;
}

/* increasing lead monomials */
static int final_lead_cmp(
        const void *a,
        const void *b,
        void *htp
        )
{
    const hm_t * const x = *(hm_t * const *)a;
    const hm_t * const y = *(hm_t * const *)b;
    return monomial_cmp(x[OFFSET], y[OFFSET], (const ht_t *)htp);
}

/* 1 if the final reduction of an application of the trace has nothing to
 * reduce: its matrix has no reducer rows and no term of a minimal basis
 * element but its lead term is the lead term of another one. Then the
 * reduced basis is the minimal basis made monic, see
 * skip_final_reduction(). The check is made for each prime: the supports
 * of the basis elements may differ from those when the trace was
 * learned. As long as the matrix of the final reduction has to be stored
 * in the trace for the applications at several primes at once, see
 * generate_matrix_from_trace(), it is not skipped. */
static int final_reduction_is_trivial(
        const bs_t * const bs,
        const md_t * const md
        )
{
    len_t i, j;

    const trace_t * const tr = md->tr;
    const td_t * const td    = tr->td + tr->ltd;
    const ht_t * const bht   = bs->ht;

    if (md->ff_bits == 0 || md->zz != 0 || bs->cf_qq != NULL
            || td->rld != 0) {
        return 0;
    }
    if (md->tcok != NULL && md->tcoff == 0 && __atomic_load_n(
                tr->tc + tr->ltd, __ATOMIC_ACQUIRE) == NULL) {
        return 0;
    }
    const len_t nr = td->tld / 2;
    for (i = 0; i < nr; ++i) {
        if (bht->hd[td->tri[2*i+1]].deg != 0) {
            return 0;
        }
    }
    /* the lead terms, by their positions in bht */
    uint64_t *lead = (uint64_t *)calloc((unsigned long)bht->eld / 64 + 1,
            sizeof(uint64_t));
    for (i = 0; i < nr; ++i) {
        const hm_t h = bs->hm[td->tri[2*i]][OFFSET];
        lead[h / 64] |= (uint64_t)1 << (h % 64);
    }
    int triv = 1;
    for (i = 0; i < nr && triv; ++i) {
        const hm_t * const b = bs->hm[td->tri[2*i]] + OFFSET;
        const len_t len      = bs->hm[td->tri[2*i]][LENGTH];
        for (j = 1; j < len; ++j) {
            if (lead[b[j] / 64] >> (b[j] % 64) & 1) {
                triv = 0;
                break;
            }
        }
    }
    free(lead);
    return triv;
}

/* the reduced basis when the final reduction is trivial, see
 * final_reduction_is_trivial(): the minimal basis elements made monic, by
 * increasing lead monomials as the linear algebra leaves them, and the
 * other elements are freed */
static void skip_final_reduction(
        bs_t *bs,
        md_t *md
        )
{
    len_t i, j;

    const td_t * const td = md->tr->td + md->tr->ltd;
    ht_t *bht             = bs->ht;
    const len_t nr        = td->tld / 2;

    hm_t **rows = (hm_t **)malloc((unsigned long)(nr + 1) * sizeof(hm_t *));
    void **cfs  = (void **)malloc((unsigned long)(nr + 1) * sizeof(void *));
    for (i = 0; i < nr; ++i) {
        rows[i] = bs->hm[td->tri[2*i]];
        bs->hm[td->tri[2*i]] = NULL;
    }
    sort_r(rows, (unsigned long)nr, sizeof(hm_t *), final_lead_cmp, bht);
    /* the coefficients are taken over, the elements left are freed */
    for (i = 0; i < nr; ++i) {
        const len_t ci = rows[i][COEFFS];
        switch (md->ff_bits) {
            case 8:
                cfs[i] = bs->cf_8[ci];
                bs->cf_8[ci] = NULL;
                break;
            case 16:
                cfs[i] = bs->cf_16[ci];
                bs->cf_16[ci] = NULL;
                break;
            case 64:
                cfs[i] = bs->cf_64[ci];
                bs->cf_64[ci] = NULL;
                break;
            default:
                cfs[i] = bs->cf_32[ci];
                bs->cf_32[ci] = NULL;
                break;
        }
    }
    free_basis_elements(bs);

    for (i = 0; i < nr; ++i) {
        hm_t *row       = rows[i];
        const len_t os  = row[PRELOOP];
        const len_t len = row[LENGTH];
        switch (md->ff_bits) {
            case 8:
                if (((cf8_t *)cfs[i])[0] != 1) {
                    normalize_sparse_matrix_row_ff_8(cfs[i], os, len, md->fc);
                }
                bs->cf_8[i] = cfs[i];
                break;
            case 16:
                if (((cf16_t *)cfs[i])[0] != 1) {
                    normalize_sparse_matrix_row_ff_16(cfs[i], os, len, md->fc);
                }
                bs->cf_16[i] = cfs[i];
                break;
            case 64:
                if (((cf64_t *)cfs[i])[0] != 1) {
                    normalize_sparse_matrix_row_ff_64(cfs[i], os, len, md->fc);
                }
                bs->cf_64[i] = cfs[i];
                break;
            default:
                if (((cf32_t *)cfs[i])[0] != 1) {
                    normalize_sparse_matrix_row_ff_32(cfs[i], os, len, md->fc);
                }
                bs->cf_32[i] = cfs[i];
                break;
        }
        /* the degree as convert_sparse_matrix_rows_to_basis_elements()
         * sets it in the final reduction */
        deg_t deg = bht->hd[row[OFFSET]].deg;
        if (md->nev > 0) {
            for (j = 1; j < len; ++j) {
                if (deg < bht->hd[row[OFFSET+j]].deg) {
                    deg = bht->hd[row[OFFSET+j]].deg;
                }
            }
        }
        if (bht->hd[row[OFFSET]].deg == 0) {
            bs->constant = 1;
        }
        row[COEFFS] = i;
        row[DEG]    = deg;
        bs->hm[i]   = row;
        bs->lmps[i] = i;
        bs->lm[i]   = bht->hd[row[OFFSET]].sdm;
    }
    bs->ld = bs->lml = nr;
    md->np = nr;
    free(rows);
    free(cfs);
}

static void reduce_final_basis(
        bs_t *bs,
        mat_t *mat,
        md_t *md
        )
{
    if (md->reduce_gb) {
        md->in_final_reduction_step = 1;

        /* timings */
        double ct, rt;
        ct = cputime();
        rt = realtime();

        len_t i;

        ht_t *bht   = bs->ht;
        /* when applying a trace the columns are those of bht, see
         * round_hash_table() */
        ht_t *sht   = round_hash_table(bs, md);

        /* when applying a trace whose final reduction is recorded, see
         * below, its matrix is generated from the trace as in any other
         * round, without symbolic preprocessing, or taken from the
         * matrices stored in the trace */
        const int traced = md->trace_level == APPLY_TRACER
            && md->tr->fin && md->trace_rd == md->tr->ltd;
        md->tc_state = 0;
        if (traced && final_reduction_is_trivial(bs, md)) {
            if (md->info_level > 1) {
                fprintf(VERBSTREAM, "reduce final basis (nothing to reduce)");
                fflush(VERBSTREAM);
            }
            skip_final_reduction(bs, md);
            md->in_final_reduction_step = 0;
            print_round_timings(VERBSTREAM, md, rt, ct);
            print_round_information_footer(VERBSTREAM, md);
            return;
        }
        if (traced) {
            generate_matrix_from_trace(mat, bs, md);
        } else {
            /* add all non-redundant basis elements as matrix rows, their
             * terms are inserted into sht in parallel (multiplied by 1) */
            const len_t lml = bs->lml;
            mat->tr = (hm_t **)malloc((unsigned long)lml * sizeof(hm_t *));
            hm_t **polys  = (hm_t **)malloc((unsigned long)lml * sizeof(hm_t *));
            val_t *hs     = (val_t *)calloc((unsigned long)lml, sizeof(val_t));
            exp_t *ems    = (exp_t *)calloc(
                    (unsigned long)lml * bht->evl, sizeof(exp_t));
            for (i = 0; i < lml; ++i) {
                polys[i] = bs->hm[bs->lmps[i]];
            }
            multiplied_polys_to_matrix_rows(mat->tr, lml, hs, ems, polys,
                    sht, bht, md->nthrds);
            for (i = 0; i < lml; ++i) {
                /* the lead terms need no reducer; if the columns are kept
                 * in ht, idx 1 asks for one, 2 marks a reducer and 3 a
                 * column without reducer */
                sht->hd[mat->tr[i][OFFSET]].idx  = sht->cl != NULL ? 3 : 1;
            }
            free(polys);
            free(hs);
            free(ems);
            mat->nr = mat->nrl = mat->sz = bs->lml;
            mat->nc = 0;

            symbolic_preprocessing(mat, bs, md);
            if (sht->cl != NULL) {
                /* the columns without reducer are right columns */
                for (i = 0; i < sht->cld; ++i) {
                    if (sht->hd[sht->cl[i]].idx == 3) {
                        sht->hd[sht->cl[i]].idx = 1;
                    }
                }
            }
            if (md->trace_level == LEARN_TRACER) {
                record_final_reduction(mat, bs, md);
            }
        }
        /* over finite fields the reducers are the known pivots on the
         * left side of the matrix as in any other round, the basis
         * elements are the rows to be reduced. They are reduced by the
         * known pivots in parallel, afterwards the interreduction of the
         * new pivots reduces them by each other. The rational linear
         * algebra needs mat->ncl = 0, so we set all indices to 1. The
         * integer linear algebra uses the known pivots as well. */
        if (md->ff_bits == 0 && md->zz == 0) {
            for (i = 0; i < sht->eld; ++i) {
                sht->hd[i].idx = 1;
            }
        }

        /* generate hash <-> column mapping */
        if (md->info_level > 1) {
            fprintf(VERBSTREAM, "reduce final basis ");
            fflush(VERBSTREAM);
        }
        if (md->tc_state != 1) {
            convert_hashes_to_columns(mat, md, sht);
            mat->nc = mat->ncl + mat->ncr;

            sort_matrix_rows_decreasing(mat->rr, mat->nru);
            sort_matrix_rows_increasing(mat->tr, mat->nrl);
            if (md->tc_state == 2) {
                store_matrix_in_trace_cache(md->tr, md->trace_rd,
                        mat, sht, md->hcm, bs, md);
            }
        }

        exact_linear_algebra(mat, bs, bs, md);

        /* the basis keeps the order of the rows before the reduction */
        sort_matrix_rows_increasing(mat->tr, mat->np);

        free_basis_elements(bs);

        convert_sparse_matrix_rows_to_basis_elements(
            0, mat, bs, bht, sht, md);
        md->tc_state = 0;
        if (sht == bht) {
            reset_matrix_columns(sht);
        }

        bs->ld = bs->lml = mat->np;
        clear_matrix(mat);

        for (i = 0; i < bs->ld; ++i) {
            bs->lmps[i] = i;
            bs->lm[i]   = bht->hd[bs->hm[i][OFFSET]].sdm;
        }

        md->in_final_reduction_step = 0;

        /* timings */
        print_round_timings(VERBSTREAM, md, rt, ct);
        print_round_information_footer(VERBSTREAM, md);
    }
}

/* monomials in decreasing order, graded reverse lexicographical order: the
 * exponent vectors are compared from the last variable on in words of 8
 * entries */
static int tail_cmp_monomial(
        const void *a,
        const void *b,
        void *ctx
        )
{
    const ht_t * const ht = (const ht_t *)ctx;
    const hi_t x = *(const hi_t *)a;
    const hi_t y = *(const hi_t *)b;
    if (x == y) {
        return 0;
    }
    const exp_t * const ea = ht->ev[x];
    const exp_t * const eb = ht->ev[y];
    if (ea[DEG] != eb[DEG]) {
        return ea[DEG] < eb[DEG] ? 1 : -1;
    }
    len_t i = ht->evl;
    /* entries evl-1, ..., 1 */
    while (i > 8) {
        uint64_t wa, wb;
        memcpy(&wa, ea + i - 8, 8);
        memcpy(&wb, eb + i - 8, 8);
        if (wa != wb) {
            len_t j = i - 1;
            while (ea[j] == eb[j]) {
                --j;
            }
            return (int)eb[j] - (int)ea[j];
        }
        i -= 8;
    }
    while (i > 1) {
        --i;
        if (ea[i] != eb[i]) {
            return (int)eb[i] - (int)ea[i];
        }
    }
    return 0;
}

/* Linear elements, i.e. elements with a lead monomial of degree 1, express
 * a variable by the others. Once one of them is in the basis, the terms of
 * the other elements which its lead variable divides can be replaced
 * (Buchberger, 1985): this makes the elements shorter, so the following
 * matrices are smaller and sparser. The elements bs->hm[nold], ...,
 * bs->hm[bs->ld-1] are the new ones, the other elements are reduced by the
 * new linear ones among them: each term but the lead one which a lead
 * variable of a new linear element divides is replaced by the terms of the
 * tail of this element, until there are none, equal terms cancel. The
 * tails of the new linear elements do not contain lead variables of linear
 * elements, as they are reduced by the elements of the basis. The lead
 * monomials of the elements stay. Elements whose lead monomial a lead
 * variable of a linear element divides are not minimal, they are left as
 * they are. The products are looked up with the hashes of their factors, the
 * terms cancel in an array of their parities. Over GF(2) in graded orders. */
static void reduce_tails_by_linear_elements(
        bs_t *bs,
        md_t *md,
        const len_t nold
        )
{
    len_t i, j, k;
    ht_t *bht   = bs->ht;
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    const len_t lml = bs->lml;

    /* the new linear elements, their lead variables */
    len_t *nv   = (len_t *)malloc((unsigned long)(bs->ld - nold + 1) * sizeof(len_t));
    len_t *nel  = (len_t *)malloc((unsigned long)(bs->ld - nold + 1) * sizeof(len_t));
    len_t nnv = 0;
    sdm_t mor = 0;
    for (i = nold; i < bs->ld; ++i) {
        const hm_t lm = bs->hm[i][OFFSET];
        if (bs->red[i] == 0 && bht->hd[lm].deg == 1) {
            for (k = 1; k < evl; ++k) {
                if (k != ebl && bht->ev[lm][k] == 1) {
                    nv[nnv]    = k;
                    nel[nnv++] = i;
                    mor |= bht->hd[lm].sdm;
                    break;
                }
            }
        }
    }
    if (nnv == 0) {
        free(nv);
        free(nel);
        return;
    }
    /* the lead variables of all linear elements */
    len_t *av = (len_t *)malloc((unsigned long)(lml + 1) * sizeof(len_t));
    len_t nav = 0;
    sdm_t amor = 0;
    for (i = 0; i < lml; ++i) {
        const hm_t lm = bs->hm[bs->lmps[i]][OFFSET];
        if (bht->hd[lm].deg == 1) {
            for (k = 1; k < evl; ++k) {
                if (k != ebl && bht->ev[lm][k] == 1) {
                    av[nav++] = k;
                    amor |= bht->hd[lm].sdm;
                    break;
                }
            }
        }
    }

    const double rt = realtime();

    exp_t *buf  = (exp_t *)malloc((unsigned long)(evl + 2) * sizeof(exp_t));
    hl_t wsz    = 1024;
    hi_t *stack = (hi_t *)malloc((unsigned long)wsz * sizeof(hi_t));
    hl_t tsz    = 1024;
    hi_t *touch = (hi_t *)malloc((unsigned long)tsz * sizeof(hi_t));
    hl_t ksz    = 1024;
    hi_t *kept  = (hi_t *)malloc((unsigned long)ksz * sizeof(hi_t));
    /* bit 0: the parity of the term, bit 1: the term is in touch */
    hl_t psz    = bht->esz;
    uint8_t *par = (uint8_t *)calloc((unsigned long)psz, 1);

    for (i = 0; i < lml; ++i) {
        const len_t idx = bs->lmps[i];
        const hm_t * const b = bs->hm[idx];
        const len_t len = b[LENGTH] + OFFSET;
        /* not minimal */
        if (bht->hd[b[OFFSET]].deg > 1 && (bht->hd[b[OFFSET]].sdm & amor)) {
            const exp_t * const el = bht->ev[b[OFFSET]];
            int skip = 0;
            for (k = 0; k < nav; ++k) {
                if (el[av[k]] > 0) {
                    skip = 1;
                    break;
                }
            }
            if (skip) {
                continue;
            }
        }
        int hit = 0;
        for (j = OFFSET + 1; j < len && !hit; ++j) {
            if (!(bht->hd[b[j]].sdm & mor)) {
                continue;
            }
            const exp_t * const e = bht->ev[b[j]];
            for (k = 0; k < nnv; ++k) {
                if (e[nv[k]] > 0) {
                    hit = 1;
                    break;
                }
            }
        }
        if (!hit) {
            continue;
        }
        /* substitute: the terms no lead variable divides stay in their
         * order, the others are replaced */
        hl_t ns = 0, nt = 0, nk = 0;
        if (nk + len > ksz) {
            ksz = 2 * (nk + len);
            kept = (hi_t *)realloc(kept, (unsigned long)ksz * sizeof(hi_t));
        }
        for (j = OFFSET + 1; j < len; ++j) {
            const hi_t h = b[j];
            int div = 0;
            if (bht->hd[h].sdm & mor) {
                const exp_t * const e = bht->ev[h];
                for (k = 0; k < nnv; ++k) {
                    if (e[nv[k]] > 0) {
                        div = 1;
                        break;
                    }
                }
            }
            if (div) {
                if (ns == wsz) {
                    wsz *= 2;
                    stack = (hi_t *)realloc(stack, (unsigned long)wsz * sizeof(hi_t));
                }
                stack[ns++] = h;
            } else {
                kept[nk++] = h;
                par[h] = 5;
            }
        }
        while (ns > 0) {
            const hi_t h = stack[--ns];
            k = nnv;
            if (bht->hd[h].sdm & mor) {
                const exp_t * const e = bht->ev[h];
                for (k = 0; k < nnv; ++k) {
                    if (e[nv[k]] > 0) {
                        break;
                    }
                }
            }
            if (k == nnv) {
                /* the term stays: it cancels with an equal one */
                if (h >= psz) {
                    const hl_t onsz = psz;
                    psz = bht->esz;
                    par = (uint8_t *)realloc(par, (unsigned long)psz);
                    memset(par + onsz, 0, (unsigned long)(psz - onsz));
                }
                par[h] ^= 1;
                if (!(par[h] & 2)) {
                    par[h] |= 2;
                    if (nt == tsz) {
                        tsz *= 2;
                        touch = (hi_t *)realloc(touch, (unsigned long)tsz * sizeof(hi_t));
                    }
                    touch[nt++] = h;
                }
                continue;
            }
            /* h = x * u, x = lead variable of the linear element nel[k] */
            const hm_t * const lb = bs->hm[nel[k]];
            const len_t ll = lb[LENGTH] + OFFSET;
            const val_t hu = bht->hd[h].val - bht->hd[lb[OFFSET]].val;
            {
                const exp_t * const e = bht->ev[h];
                const exp_t * const x = bht->ev[lb[OFFSET]];
                for (len_t q = 0; q < evl; ++q) {
                    buf[q] = (exp_t)(e[q] - x[q]);
                }
            }
            while (bht->esz - bht->eld < ll) {
                enlarge_hash_table(bht);
            }
            if (ns + ll > wsz) {
                wsz = 2 * (ns + ll);
                stack = (hi_t *)realloc(stack, (unsigned long)wsz * sizeof(hi_t));
            }
            for (len_t t = OFFSET + 1; t < ll; ++t) {
                stack[ns++] = insert_multiplied_in_hash_table(
                        hu + bht->hd[lb[t]].val, buf, bht->ev[lb[t]], bht);
            }
        }
        /* the new terms which stay, in decreasing order */
        hl_t nr = 0;
        for (hl_t q = 0; q < nt; ++q) {
            const hi_t h = touch[q];
            if (par[h] & 4) {
                /* a term of the element, the next loop reads its parity */
                continue;
            }
            if (par[h] & 1) {
                touch[nr++] = h;
            }
            par[h] = 0;
        }
        sort_r(touch, (unsigned long)nr, sizeof(hi_t), tail_cmp_monomial, bht);
        /* the terms which stay, if they did not cancel */
        hl_t nkk = 0;
        for (hl_t q = 0; q < nk; ++q) {
            const hi_t h = kept[q];
            if (par[h] & 1) {
                kept[nkk++] = h;
            }
            par[h] = 0;
        }
        /* the new element: the merge of both */
        const len_t nl = (len_t)(nr + nkk) + 1;
        hm_t *row = (hm_t *)malloc((unsigned long)(nl + OFFSET) * sizeof(hm_t));
        memcpy(row, b, (unsigned long)OFFSET * sizeof(hm_t));
        row[LENGTH]  = nl;
        row[PRELOOP] = nl % UNROLL;
        row[OFFSET]  = b[OFFSET];
        {
            hl_t qa = 0, qb = 0, qo = OFFSET + 1;
            while (qa < nr && qb < nkk) {
                if (tail_cmp_monomial(touch + qa, kept + qb, bht) < 0) {
                    row[qo++] = touch[qa++];
                } else {
                    row[qo++] = kept[qb++];
                }
            }
            while (qa < nr) {
                row[qo++] = touch[qa++];
            }
            while (qb < nkk) {
                row[qo++] = kept[qb++];
            }
        }
        const len_t ci = b[COEFFS];
        cf8_t *cf = (cf8_t *)malloc((unsigned long)nl * sizeof(cf8_t));
        memset(cf, 1, (unsigned long)nl * sizeof(cf8_t));
        free(bs->cf_8[ci]);
        bs->cf_8[ci] = cf;
        free(bs->hm[idx]);
        bs->hm[idx] = row;
    }
    free(buf);
    free(stack);
    free(touch);
    free(kept);
    free(par);
    free(nv);
    free(nel);
    free(av);

    md->update_rtime += realtime() - rt;
}

/* the coefficient j of the polynomial with coefficients index ci of bs over
 * a field with 8, 16 or 32 bit coefficients */
static inline uint64_t bs_coefficient(
        const bs_t * const bs,
        const int bits,
        const len_t ci,
        const len_t j
        )
{
    return bits == 8 ? bs->cf_8[ci][j]
        : (bits == 16 ? bs->cf_16[ci][j] : bs->cf_32[ci][j]);
}

/* as reduce_tails_by_linear_elements() over GF(p), p < 2^32, the terms
 * which cancel are the ones whose coefficients add up to zero, the sums are
 * kept in an array indexed by the terms. A linear element with lead
 * coefficient other than 1 is not used. The rows kept in md->rc are no longer
 * those of the elements changed, so they are dropped if there is one. */
static void reduce_tails_by_linear_elements_p(
        bs_t *bs,
        md_t *md,
        const len_t nold
        )
{
    len_t i, j, k;
    ht_t *bht   = bs->ht;
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    const len_t lml = bs->lml;
    const int bits  = md->ff_bits;
    const uint64_t p = md->fc;

    /* the new linear elements, their lead variables */
    len_t *nv   = (len_t *)malloc((unsigned long)(bs->ld - nold + 1) * sizeof(len_t));
    len_t *nel  = (len_t *)malloc((unsigned long)(bs->ld - nold + 1) * sizeof(len_t));
    len_t nnv = 0;
    sdm_t mor = 0;
    for (i = nold; i < bs->ld; ++i) {
        const hm_t lm = bs->hm[i][OFFSET];
        if (bs->red[i] == 0 && bht->hd[lm].deg == 1
                && bs_coefficient(bs, bits, bs->hm[i][COEFFS], 0) == 1) {
            for (k = 1; k < evl; ++k) {
                if (k != ebl && bht->ev[lm][k] == 1) {
                    nv[nnv]    = k;
                    nel[nnv++] = i;
                    mor |= bht->hd[lm].sdm;
                    break;
                }
            }
        }
    }
    if (nnv == 0) {
        free(nv);
        free(nel);
        return;
    }
    /* the lead variables of all linear elements */
    len_t *av = (len_t *)malloc((unsigned long)(lml + 1) * sizeof(len_t));
    len_t nav = 0;
    sdm_t amor = 0;
    for (i = 0; i < lml; ++i) {
        const hm_t lm = bs->hm[bs->lmps[i]][OFFSET];
        if (bht->hd[lm].deg == 1) {
            for (k = 1; k < evl; ++k) {
                if (k != ebl && bht->ev[lm][k] == 1) {
                    av[nav++] = k;
                    amor |= bht->hd[lm].sdm;
                    break;
                }
            }
        }
    }

    const double rt = realtime();

    exp_t *buf  = (exp_t *)malloc((unsigned long)(evl + 2) * sizeof(exp_t));
    hl_t wsz    = 1024;
    hi_t *stack = (hi_t *)malloc((unsigned long)wsz * sizeof(hi_t));
    uint32_t *scf = (uint32_t *)malloc((unsigned long)wsz * sizeof(uint32_t));
    hl_t tsz    = 1024;
    hi_t *touch = (hi_t *)malloc((unsigned long)tsz * sizeof(hi_t));
    hl_t ksz    = 1024;
    hi_t *kept  = (hi_t *)malloc((unsigned long)ksz * sizeof(hi_t));
    /* bit 1: the term is in touch, bit 2: the term is a term of the
     * element, acc[h] is the sum of the coefficients of the term h */
    hl_t psz    = bht->esz;
    uint8_t *par = (uint8_t *)calloc((unsigned long)psz, 1);
    uint32_t *acc = (uint32_t *)calloc((unsigned long)psz, sizeof(uint32_t));
    int changed = 0;

    for (i = 0; i < lml; ++i) {
        const len_t idx = bs->lmps[i];
        const hm_t * const b = bs->hm[idx];
        const len_t len = b[LENGTH] + OFFSET;
        /* not minimal */
        if (bht->hd[b[OFFSET]].deg > 1 && (bht->hd[b[OFFSET]].sdm & amor)) {
            const exp_t * const el = bht->ev[b[OFFSET]];
            int skip = 0;
            for (k = 0; k < nav; ++k) {
                if (el[av[k]] > 0) {
                    skip = 1;
                    break;
                }
            }
            if (skip) {
                continue;
            }
        }
        int hit = 0;
        for (j = OFFSET + 1; j < len && !hit; ++j) {
            if (!(bht->hd[b[j]].sdm & mor)) {
                continue;
            }
            const exp_t * const e = bht->ev[b[j]];
            for (k = 0; k < nnv; ++k) {
                if (e[nv[k]] > 0) {
                    hit = 1;
                    break;
                }
            }
        }
        if (!hit) {
            continue;
        }
        /* substitute: the terms no lead variable divides stay in their
         * order, the others are replaced */
        hl_t ns = 0, nt = 0, nk = 0;
        if (nk + len > ksz) {
            ksz = 2 * (nk + len);
            kept = (hi_t *)realloc(kept, (unsigned long)ksz * sizeof(hi_t));
        }
        for (j = OFFSET + 1; j < len; ++j) {
            const hi_t h = b[j];
            const uint32_t c = (uint32_t)bs_coefficient(bs, bits, b[COEFFS],
                    j - OFFSET);
            int div = 0;
            if (bht->hd[h].sdm & mor) {
                const exp_t * const e = bht->ev[h];
                for (k = 0; k < nnv; ++k) {
                    if (e[nv[k]] > 0) {
                        div = 1;
                        break;
                    }
                }
            }
            if (div) {
                if (ns == wsz) {
                    wsz *= 2;
                    stack = (hi_t *)realloc(stack, (unsigned long)wsz * sizeof(hi_t));
                    scf = (uint32_t *)realloc(scf, (unsigned long)wsz * sizeof(uint32_t));
                }
                stack[ns]   = h;
                scf[ns++]   = c;
            } else {
                kept[nk++] = h;
                par[h]     = 4;
                acc[h]     = c;
            }
        }
        while (ns > 0) {
            --ns;
            const hi_t h = stack[ns];
            const uint32_t c = scf[ns];
            k = nnv;
            if (bht->hd[h].sdm & mor) {
                const exp_t * const e = bht->ev[h];
                for (k = 0; k < nnv; ++k) {
                    if (e[nv[k]] > 0) {
                        break;
                    }
                }
            }
            if (k == nnv) {
                /* the term stays: it adds to an equal one */
                if (h >= psz) {
                    const hl_t onsz = psz;
                    psz = bht->esz;
                    par = (uint8_t *)realloc(par, (unsigned long)psz);
                    acc = (uint32_t *)realloc(acc, (unsigned long)psz * sizeof(uint32_t));
                    memset(par + onsz, 0, (unsigned long)(psz - onsz));
                    memset(acc + onsz, 0, (unsigned long)(psz - onsz) * sizeof(uint32_t));
                }
                acc[h] = (uint32_t)(((uint64_t)acc[h] + c) % p);
                if (!(par[h] & 6)) {
                    par[h] |= 2;
                    if (nt == tsz) {
                        tsz *= 2;
                        touch = (hi_t *)realloc(touch, (unsigned long)tsz * sizeof(hi_t));
                    }
                    touch[nt++] = h;
                }
                continue;
            }
            /* h = x * u, x = lead variable of the linear element nel[k] */
            const hm_t * const lb = bs->hm[nel[k]];
            const len_t ll = lb[LENGTH] + OFFSET;
            const val_t hu = bht->hd[h].val - bht->hd[lb[OFFSET]].val;
            {
                const exp_t * const e = bht->ev[h];
                const exp_t * const x = bht->ev[lb[OFFSET]];
                for (len_t q = 0; q < evl; ++q) {
                    buf[q] = (exp_t)(e[q] - x[q]);
                }
            }
            while (bht->esz - bht->eld < ll) {
                enlarge_hash_table(bht);
            }
            if (ns + ll > wsz) {
                wsz = 2 * (ns + ll);
                stack = (hi_t *)realloc(stack, (unsigned long)wsz * sizeof(hi_t));
                scf = (uint32_t *)realloc(scf, (unsigned long)wsz * sizeof(uint32_t));
            }
            for (len_t t = OFFSET + 1; t < ll; ++t) {
                stack[ns] = insert_multiplied_in_hash_table(
                        hu + bht->hd[lb[t]].val, buf, bht->ev[lb[t]], bht);
                /* x * u = - (the tail of the element) * u */
                const uint64_t l = bs_coefficient(bs, bits, lb[COEFFS],
                        t - OFFSET);
                scf[ns++] = (uint32_t)((uint64_t)c * (p - l) % p);
            }
        }
        /* the new terms which stay, in decreasing order */
        hl_t nr = 0;
        for (hl_t q = 0; q < nt; ++q) {
            const hi_t h = touch[q];
            if (par[h] & 4) {
                /* a term of the element, the next loop reads its sum */
                continue;
            }
            if (acc[h] != 0) {
                touch[nr++] = h;
            }
            par[h] = 0;
            /* acc[h] is read in the merge below */
        }
        sort_r(touch, (unsigned long)nr, sizeof(hi_t), tail_cmp_monomial, bht);
        /* the terms which stay, if they did not cancel */
        hl_t nkk = 0;
        for (hl_t q = 0; q < nk; ++q) {
            const hi_t h = kept[q];
            if (acc[h] != 0) {
                kept[nkk++] = h;
            }
            par[h] = 0;
        }
        /* the new element: the merge of both */
        const len_t nl = (len_t)(nr + nkk) + 1;
        hm_t *row = (hm_t *)malloc((unsigned long)(nl + OFFSET) * sizeof(hm_t));
        memcpy(row, b, (unsigned long)OFFSET * sizeof(hm_t));
        row[LENGTH]  = nl;
        row[PRELOOP] = nl % UNROLL;
        row[OFFSET]  = b[OFFSET];
        const len_t ci = b[COEFFS];
        const uint64_t lc = bs_coefficient(bs, bits, ci, 0);
        void *cfn = bits == 8 ? (void *)malloc((unsigned long)nl * sizeof(cf8_t))
            : (bits == 16 ? (void *)malloc((unsigned long)nl * sizeof(cf16_t))
                    : (void *)malloc((unsigned long)nl * sizeof(cf32_t)));
        #define SET_CF(q, v)                                                \
            do {                                                            \
                if (bits == 8) {                                            \
                    ((cf8_t *)cfn)[q] = (cf8_t)(v);                         \
                } else if (bits == 16) {                                    \
                    ((cf16_t *)cfn)[q] = (cf16_t)(v);                       \
                } else {                                                    \
                    ((cf32_t *)cfn)[q] = (cf32_t)(v);                       \
                }                                                           \
            } while (0)
        SET_CF(0, lc);
        {
            hl_t qa = 0, qb = 0, qo = OFFSET + 1;
            while (qa < nr || qb < nkk) {
                hi_t h;
                if (qb == nkk || (qa < nr && tail_cmp_monomial(touch + qa,
                                kept + qb, bht) < 0)) {
                    h = touch[qa++];
                } else {
                    h = kept[qb++];
                }
                row[qo] = h;
                SET_CF(qo - OFFSET, acc[h]);
                qo++;
            }
        }
        #undef SET_CF
        /* the sums are read, clear them */
        for (hl_t q = 0; q < nr; ++q) {
            acc[touch[q]] = 0;
        }
        for (hl_t q = 0; q < nkk; ++q) {
            acc[kept[q]] = 0;
        }
        /* the terms which cancelled left their sums too */
        for (j = OFFSET + 1; j < len; ++j) {
            acc[b[j]] = 0;
        }
        if (bits == 8) {
            free(bs->cf_8[ci]);
            bs->cf_8[ci] = (cf8_t *)cfn;
        } else if (bits == 16) {
            free(bs->cf_16[ci]);
            bs->cf_16[ci] = (cf16_t *)cfn;
        } else {
            free(bs->cf_32[ci]);
            bs->cf_32[ci] = (cf32_t *)cfn;
        }
        free(bs->hm[idx]);
        bs->hm[idx] = row;
        changed = 1;
    }
    if (changed) {
        free_row_cache(md);
    }
    free(buf);
    free(stack);
    free(scf);
    free(touch);
    free(kept);
    free(par);
    free(acc);
    free(nv);
    free(nel);
    free(av);

    md->update_rtime += realtime() - rt;
}

/* decreasing order of the monomials */
static int gen_cmp_monomial(
        const void *a,
        const void *b,
        void *ctx
        )
{
    return monomial_cmp(*(const hi_t *)b, *(const hi_t *)a, (const ht_t *)ctx);
}

/* modular power for the inverses of the linear algebra on the linear
 * generators, p < 2^32 */
static uint64_t gen_powmod(uint64_t b, uint64_t e, const uint64_t p)
{
    uint64_t r = 1;
    b %= p;
    while (e > 0) {
        if (e & 1) {
            r = r * b % p;
        }
        b = b * b % p;
        e >>= 1;
    }
    return r;
}

/* The input generators of degree 1 give values to some of the variables:
 * in reduced row echelon form over the variables, a row x + L says x = -L.
 * Every other generator in which one of these variables occurs is replaced
 * by the generator with the variables replaced by their values, if that has
 * fewer terms. The linear generators stay, no variable is removed from the
 * ring, and the leading monomial of a generator may change. It runs once
 * before the generators enter the pair set. */
static void substitute_linear_generators_p(
        bs_t *bs,
        md_t *md
        )
{
    len_t i, j, k;
    ht_t *bht   = bs->ht;
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    const int bits  = md->ff_bits;
    const uint64_t p = md->fc;
    const len_t ng  = (len_t)md->ngens;

    /* the linear generators: variable index (column of the dense matrix)
     * of their terms, 0 is the constant term */
    len_t nl = 0;
    len_t *lin = (len_t *)malloc((unsigned long)(ng + 1) * sizeof(len_t));
    char *islin = (char *)calloc((unsigned long)(ng + 1), 1);
    len_t *colvar = (len_t *)calloc((unsigned long)evl, sizeof(len_t));
    hi_t *hvar  = (hi_t *)calloc((unsigned long)evl, sizeof(hi_t));
    int *has    = (int *)calloc((unsigned long)evl, sizeof(int));
    for (i = 0; i < ng; ++i) {
        const hm_t * const b = bs->hm[i];
        const len_t len = b[LENGTH] + OFFSET;
        int ok = bht->hd[b[OFFSET]].deg == 1;
        for (j = OFFSET; j < len && ok; ++j) {
            ok = bht->hd[b[j]].deg <= 1;
        }
        if (ok) {
            islin[i]    = 1;
            lin[nl++]   = i;
            for (j = OFFSET; j < len; ++j) {
                if (bht->hd[b[j]].deg == 1) {
                    for (k = 1; k < evl; ++k) {
                        if (k != ebl && bht->ev[b[j]][k] == 1) {
                            hvar[k] = b[j];
                            has[k]  = 1;
                            break;
                        }
                    }
                }
            }
        }
    }
    if (nl == 0) {
        free(lin);
        free(islin);
        free(colvar);
        free(hvar);
        free(has);
        return;
    }
    /* the dense matrix of the linear generators, columns in the order of
     * the variables, the last one is the constant term */
    len_t nc = 0;
    for (k = 1; k < evl; ++k) {
        if (k != ebl && has[k]) {
            colvar[nc++] = k;
        }
    }
    len_t *colof = (len_t *)calloc((unsigned long)evl, sizeof(len_t));
    for (k = 0; k < nc; ++k) {
        colof[colvar[k]] = k;
    }
    hi_t hconst = 0;
    int hasconst = 0;
    const len_t W = nc + 1;
    uint64_t *M = (uint64_t *)calloc((unsigned long)nl * W, sizeof(uint64_t));
    for (i = 0; i < nl; ++i) {
        const hm_t * const b = bs->hm[lin[i]];
        const len_t len = b[LENGTH] + OFFSET;
        for (j = OFFSET; j < len; ++j) {
            const uint64_t c = bs_coefficient(bs, bits, b[COEFFS], j - OFFSET);
            if (bht->hd[b[j]].deg == 0) {
                M[(unsigned long)i * W + nc] = c;
                hconst  = b[j];
                hasconst = 1;
            } else {
                for (k = 1; k < evl; ++k) {
                    if (k != ebl && bht->ev[b[j]][k] == 1) {
                        M[(unsigned long)i * W + colof[k]] = c;
                        break;
                    }
                }
            }
        }
    }
    /* reduced row echelon form */
    len_t rk = 0;
    len_t *pivcol = (len_t *)malloc((unsigned long)(nl + 1) * sizeof(len_t));
    for (k = 0; k < nc && rk < nl; ++k) {
        len_t r;
        for (r = rk; r < nl; ++r) {
            if (M[(unsigned long)r * W + k] != 0) {
                break;
            }
        }
        if (r == nl) {
            continue;
        }
        if (r != rk) {
            for (j = 0; j < W; ++j) {
                const uint64_t t = M[(unsigned long)r * W + j];
                M[(unsigned long)r * W + j]  = M[(unsigned long)rk * W + j];
                M[(unsigned long)rk * W + j] = t;
            }
        }
        const uint64_t inv = gen_powmod(M[(unsigned long)rk * W + k], p - 2, p);
        for (j = 0; j < W; ++j) {
            M[(unsigned long)rk * W + j] = M[(unsigned long)rk * W + j] * inv % p;
        }
        for (r = 0; r < nl; ++r) {
            const uint64_t f = M[(unsigned long)r * W + k];
            if (r == rk || f == 0) {
                continue;
            }
            for (j = 0; j < W; ++j) {
                M[(unsigned long)r * W + j] = (M[(unsigned long)r * W + j]
                        + (p - f) * M[(unsigned long)rk * W + j]) % p;
            }
        }
        pivcol[rk++] = k;
    }
    /* a row of the constant term alone: 1 is in the ideal, leave it to
     * the computation */
    int inconsistent = 0;
    for (i = rk; i < nl; ++i) {
        if (M[(unsigned long)i * W + nc] != 0) {
            inconsistent = 1;
        }
    }
    /* the variables with a value: pv[], their exponent index, and the terms
     * of the value of pv[t] as hash index and coefficient of the term in
     * vh/vc, from the offset vo[t] on, vn[t] of them */
    len_t *pv = (len_t *)malloc((unsigned long)(rk + 1) * sizeof(len_t));
    len_t *vo = (len_t *)malloc((unsigned long)(rk + 1) * sizeof(len_t));
    len_t *vn = (len_t *)malloc((unsigned long)(rk + 1) * sizeof(len_t));
    hi_t *vh  = (hi_t *)malloc((unsigned long)(rk * W + 1) * sizeof(hi_t));
    uint64_t *vc = (uint64_t *)malloc((unsigned long)(rk * W + 1) * sizeof(uint64_t));
    len_t nvt = 0;
    sdm_t mor = 0;
    for (i = 0; i < rk && !inconsistent; ++i) {
        pv[i]   = colvar[pivcol[i]];
        vo[i]   = nvt;
        vn[i]   = 0;
        mor    |= bht->hd[hvar[pv[i]]].sdm;
        for (k = 0; k < nc; ++k) {
            const uint64_t c = M[(unsigned long)i * W + k];
            if (k != pivcol[i] && c != 0) {
                vh[nvt]   = hvar[colvar[k]];
                vc[nvt++] = (p - c) % p;
                vn[i]++;
            }
        }
        const uint64_t c = M[(unsigned long)i * W + nc];
        if (c != 0 && hasconst) {
            vh[nvt]   = hconst;
            vc[nvt++] = (p - c) % p;
            vn[i]++;
        }
    }
    if (inconsistent) {
        rk = 0;
    }
    if (rk > 0) {
        const double rt = realtime();
        exp_t *buf  = (exp_t *)malloc((unsigned long)(evl + 2) * sizeof(exp_t));
        hl_t tsz    = 1024;
        hi_t *touch = (hi_t *)malloc((unsigned long)tsz * sizeof(hi_t));
        hl_t psz    = bht->esz;
        uint8_t *par = (uint8_t *)calloc((unsigned long)psz, 1);
        uint64_t *acc = (uint64_t *)calloc((unsigned long)psz, sizeof(uint64_t));
        char *done = (char *)malloc((unsigned long)rk + 1);

        for (i = 0; i < ng; ++i) {
            if (islin[i]) {
                continue;
            }
            const hm_t * const b = bs->hm[i];
            const len_t len = b[LENGTH] + OFFSET;
            int hit = 0;
            for (j = OFFSET; j < len && !hit; ++j) {
                if (!(bht->hd[b[j]].sdm & mor)) {
                    continue;
                }
                for (k = 0; k < rk; ++k) {
                    if (bht->ev[b[j]][pv[k]] > 0) {
                        hit = 1;
                        break;
                    }
                }
            }
            if (!hit) {
                continue;
            }
            /* Horner's rule over the variables with a value: the terms
             * are written x^e * m for the variable x of the value L, and
             * the result is ((g_d L + g_(d-1)) L + ...) L + g_0 with equal
             * monomials added after each step */
            hl_t n = (hl_t)(len - OFFSET);
            hl_t cap = 2 * n + 16;
            hi_t *ch = (hi_t *)malloc((unsigned long)cap * sizeof(hi_t));
            uint64_t *cc = (uint64_t *)malloc((unsigned long)cap * sizeof(uint64_t));
            for (j = OFFSET; j < len; ++j) {
                ch[j - OFFSET] = b[j];
                cc[j - OFFSET] = bs_coefficient(bs, bits, b[COEFFS], j - OFFSET);
            }
            int giveup = 0;
            const hl_t rmax = 64 * (hl_t)(len - OFFSET) + 4096;
            memset(done, 0, (unsigned long)rk);
            for (len_t kk = 0; kk < rk && !giveup; ++kk) {
                /* the variable of least degree in the terms first: the
                 * polynomials stay smaller */
                exp_t dmax = 0;
                k = rk;
                for (len_t q = 0; q < rk; ++q) {
                    if (done[q]) {
                        continue;
                    }
                    exp_t dq = 0;
                    for (hl_t t = 0; t < n; ++t) {
                        if (bht->ev[ch[t]][pv[q]] > dq) {
                            dq = bht->ev[ch[t]][pv[q]];
                        }
                    }
                    if (dq == 0) {
                        done[q] = 1;
                    } else if (k == rk || dq < dmax) {
                        k = q;
                        dmax = dq;
                    }
                }
                if (k == rk) {
                    break;
                }
                done[k] = 1;
                /* the terms by decreasing exponent of x, x^e removed */
                hl_t *cnt = (hl_t *)calloc((unsigned long)dmax + 2, sizeof(hl_t));
                for (hl_t t = 0; t < n; ++t) {
                    cnt[dmax - bht->ev[ch[t]][pv[k]] + 1]++;
                }
                for (exp_t e = 0; e <= dmax; ++e) {
                    cnt[e + 1] += cnt[e];
                }
                hi_t *gh = (hi_t *)malloc((unsigned long)(n + 1) * sizeof(hi_t));
                uint64_t *gc = (uint64_t *)malloc((unsigned long)(n + 1) * sizeof(uint64_t));
                hl_t *pos = (hl_t *)malloc((unsigned long)(dmax + 2) * sizeof(hl_t));
                memcpy(pos, cnt, (unsigned long)(dmax + 2) * sizeof(hl_t));
                for (hl_t t = 0; t < n; ++t) {
                    const exp_t e = bht->ev[ch[t]][pv[k]];
                    while (bht->esz - bht->eld <= 1) {
                        enlarge_hash_table(bht);
                    }
                    const exp_t * const ev = bht->ev[ch[t]];
                    const exp_t * const x  = bht->ev[hvar[pv[k]]];
                    for (len_t q = 0; q < evl; ++q) {
                        buf[q] = (exp_t)(ev[q] - e * x[q]);
                    }
                    const hl_t at = pos[dmax - e]++;
                    gh[at] = insert_in_hash_table(buf, bht);
                    gc[at] = cc[t];
                }
                free(pos);
                hl_t rn = 0;
                hi_t *rh = (hi_t *)malloc((unsigned long)cap * sizeof(hi_t));
                uint64_t *rc = (uint64_t *)malloc((unsigned long)cap * sizeof(uint64_t));
                hl_t rcap = cap;
                for (exp_t e = dmax + 1; e-- > 0 && !giveup; ) {
                    hl_t nt0 = 0;
                    /* R * L into the sums */
                    if (e < dmax) {
                        for (hl_t t = 0; t < rn && !giveup; ++t) {
                            for (len_t u = vo[k]; u < vo[k] + vn[k]; ++u) {
                                while (bht->esz - bht->eld <= 1) {
                                    enlarge_hash_table(bht);
                                }
                                const hi_t h = insert_multiplied_in_hash_table(
                                        bht->hd[rh[t]].val + bht->hd[vh[u]].val,
                                        bht->ev[rh[t]], bht->ev[vh[u]], bht);
                                if (h >= psz) {
                                    const hl_t onsz = psz;
                                    psz = bht->esz;
                                    par = (uint8_t *)realloc(par, (unsigned long)psz);
                                    acc = (uint64_t *)realloc(acc, (unsigned long)psz * sizeof(uint64_t));
                                    memset(par + onsz, 0, (unsigned long)(psz - onsz));
                                    memset(acc + onsz, 0, (unsigned long)(psz - onsz) * sizeof(uint64_t));
                                }
                                acc[h] = (acc[h] + rc[t] * vc[u]) % p;
                                if (!par[h]) {
                                    par[h] = 1;
                                    if (nt0 == tsz) {
                                        tsz *= 2;
                                        touch = (hi_t *)realloc(touch, (unsigned long)tsz * sizeof(hi_t));
                                    }
                                    touch[nt0++] = h;
                                }
                            }
                        }
                    }
                    /* + g_e */
                    for (hl_t t = cnt[dmax - e]; t < cnt[dmax - e + 1]; ++t) {
                        const hi_t h = gh[t];
                        if (h >= psz) {
                            const hl_t onsz = psz;
                            psz = bht->esz;
                            par = (uint8_t *)realloc(par, (unsigned long)psz);
                            acc = (uint64_t *)realloc(acc, (unsigned long)psz * sizeof(uint64_t));
                            memset(par + onsz, 0, (unsigned long)(psz - onsz));
                            memset(acc + onsz, 0, (unsigned long)(psz - onsz) * sizeof(uint64_t));
                        }
                        acc[h] = (acc[h] + gc[t]) % p;
                        if (!par[h]) {
                            par[h] = 1;
                            if (nt0 == tsz) {
                                tsz *= 2;
                                touch = (hi_t *)realloc(touch, (unsigned long)tsz * sizeof(hi_t));
                            }
                            touch[nt0++] = h;
                        }
                    }
                    /* the new R */
                    rn = 0;
                    for (hl_t t = 0; t < nt0; ++t) {
                        const hi_t h = touch[t];
                        par[h] = 0;
                        if (acc[h] != 0) {
                            if (rn == rcap) {
                                rcap *= 2;
                                rh = (hi_t *)realloc(rh, (unsigned long)rcap * sizeof(hi_t));
                                rc = (uint64_t *)realloc(rc, (unsigned long)rcap * sizeof(uint64_t));
                            }
                            rh[rn]   = h;
                            rc[rn++] = acc[h];
                            acc[h]   = 0;
                        }
                    }
                    if (rn > rmax) {
                        giveup = 1;
                    }
                }
                free(cnt);
                free(gh);
                free(gc);
                if (!giveup) {
                    n = rn;
                    if (n + 1 > cap) {
                        cap = 2 * n + 16;
                        ch = (hi_t *)realloc(ch, (unsigned long)cap * sizeof(hi_t));
                        cc = (uint64_t *)realloc(cc, (unsigned long)cap * sizeof(uint64_t));
                    }
                    memcpy(ch, rh, (unsigned long)n * sizeof(hi_t));
                    memcpy(cc, rc, (unsigned long)n * sizeof(uint64_t));
                }
                free(rh);
                free(rc);
            }
            /* the result in touch and acc */
            hl_t nr = 0;
            if (!giveup) {
                if (n > tsz) {
                    tsz = 2 * n;
                    touch = (hi_t *)realloc(touch, (unsigned long)tsz * sizeof(hi_t));
                }
                for (hl_t t = 0; t < n; ++t) {
                    if (ch[t] >= psz) {
                        const hl_t onsz = psz;
                        psz = bht->esz;
                        par = (uint8_t *)realloc(par, (unsigned long)psz);
                        acc = (uint64_t *)realloc(acc, (unsigned long)psz * sizeof(uint64_t));
                        memset(par + onsz, 0, (unsigned long)(psz - onsz));
                        memset(acc + onsz, 0, (unsigned long)(psz - onsz) * sizeof(uint64_t));
                    }
                    touch[nr++] = ch[t];
                    acc[ch[t]]  = cc[t];
                }
            }
            free(ch);
            free(cc);
            if (giveup || nr == 0 || nr >= (hl_t)(len - OFFSET)) {
                for (hl_t q = 0; q < nr; ++q) {
                    acc[touch[q]] = 0;
                }
                continue;
            }
            sort_r(touch, (unsigned long)nr, sizeof(hi_t), gen_cmp_monomial, bht);
            const len_t nln = (len_t)nr;
            hm_t *row = (hm_t *)malloc((unsigned long)(nln + OFFSET) * sizeof(hm_t));
            memcpy(row, b, (unsigned long)OFFSET * sizeof(hm_t));
            row[LENGTH]  = nln;
            row[PRELOOP] = nln % UNROLL;
            const len_t ci = b[COEFFS];
            const uint64_t inv = gen_powmod(acc[touch[0]], p - 2, p);
            void *cfn = bits == 8 ? (void *)malloc((unsigned long)nln * sizeof(cf8_t))
                : (bits == 16 ? (void *)malloc((unsigned long)nln * sizeof(cf16_t))
                        : (void *)malloc((unsigned long)nln * sizeof(cf32_t)));
            for (hl_t q = 0; q < nr; ++q) {
                const hi_t h = touch[q];
                row[OFFSET + q] = h;
                const uint64_t v = acc[h] * inv % p;
                if (bits == 8) {
                    ((cf8_t *)cfn)[q] = (cf8_t)v;
                } else if (bits == 16) {
                    ((cf16_t *)cfn)[q] = (cf16_t)v;
                } else {
                    ((cf32_t *)cfn)[q] = (cf32_t)v;
                }
                acc[h] = 0;
            }
            row[DEG] = bht->hd[row[OFFSET]].deg;
            if (bits == 8) {
                free(bs->cf_8[ci]);
                bs->cf_8[ci] = (cf8_t *)cfn;
            } else if (bits == 16) {
                free(bs->cf_16[ci]);
                bs->cf_16[ci] = (cf16_t *)cfn;
            } else {
                free(bs->cf_32[ci]);
                bs->cf_32[ci] = (cf32_t *)cfn;
            }
            free(bs->hm[i]);
            bs->hm[i] = row;
        }
        free(buf);
        free(touch);
        free(par);
        free(acc);
        free(done);
        md->update_rtime += realtime() - rt;
    }
    free(lin);
    free(islin);
    free(colvar);
    free(colof);
    free(hvar);
    free(has);
    free(M);
    free(pivcol);
    free(pv);
    free(vo);
    free(vn);
    free(vh);
    free(vc);
}

static void free_local_data(
        mat_t **matp,
        md_t **mdp
        )
{
    free_meta_data(mdp);

    free(*matp);
    *matp = NULL;
}

static void finalize_f4(
        md_t *gmd,
        bs_t *gbs,
        bs_t **bsp,
        md_t **lmdp,
        mat_t **matp,
        int32_t err
        )
{
    if (err > 0) {
        free_basis_and_only_local_hash_table_data(bsp);
    }

    if ((*lmdp)->trace_level == LEARN_TRACER) {
        gmd->tr = (*lmdp)->tr;
        gmd->trace_level = APPLY_TRACER;
        initialize_trace_cache(gmd->tr, *lmdp);
    }
    /* not changed when applying the trace, which may be done for several
     * primes in parallel */
    if ((*lmdp)->trace_level != APPLY_TRACER) {
        gmd->min_deg_in_first_deg_fall = (*lmdp)->min_deg_in_first_deg_fall;
        gmd->mat_nterms = (*lmdp)->mat_nterms;
        gmd->max_mat_nterms = gmd->max_mat_nterms > (*lmdp)->max_mat_nterms ?
            gmd->max_mat_nterms : (*lmdp)->max_mat_nterms;
    }
    free_local_data(matp, lmdp);
}

/* Proves that the reduced basis bs computed with probabilistic linear
 * algebra is a Groebner basis of the ideal of the input generators gens:
 * all rows of the computation, also the random combinations, are linear
 * combinations of elements of the ideal, so bs lies in the ideal. It
 * generates the ideal if each generator reduces to zero modulo bs, and it
 * is a Groebner basis if all S-pairs of its elements which are not removed
 * by the criteria of Buchberger and of Gebauer and Moeller reduce to zero
 * (gebauer-1988). Both is checked with exact linear algebra. Returns 1 if
 * bs is proven to be the reduced Groebner basis, 0 otherwise. */
static int verify_basis(
        bs_t *bs,
        mat_t *mat,
        md_t *md,
        bs_t *gens
        )
{
    len_t i;
    int ok = 1;
    ht_t *bht = bs->ht;
    ht_t *sht = md->ht;
    const int32_t il = md->info_level;
    const double rt = realtime();
    md->info_level = 0;

    /* the generators reduce to zero modulo bs */
    clean_hash_table(sht);
    exp_t *mul = (exp_t *)calloc((unsigned long)bht->evl, sizeof(exp_t));
    md->nf = 1;
    select_tbr(gens, mul, 0, mat, md, sht, bht, NULL);
    free(mul);
    symbolic_preprocessing(mat, bs, md);
    convert_hashes_to_columns(mat, md, sht);
    sort_matrix_rows_decreasing(mat->rr, mat->nru);
    exact_linear_algebra(mat, gens, bs, md);
    for (i = 0; i < mat->np; ++i) {
        if (mat->tr[i] != NULL) {
            ok = 0;
        }
    }
    free_new_matrix_rows(mat, md);
    md->nf = 0;
    clean_hash_table(sht);
    clear_matrix(mat);

    /* the S-pairs of the elements of bs reduce to zero: the elements are
     * added to an empty basis as new elements of a round, which applies
     * the criteria, and the pairs are reduced degree by degree; any new
     * pivot disproves the basis */
    if (ok) {
        const len_t n = bs->ld;
        memset(bs->red, 0, (unsigned long)n * sizeof(int8_t));
        bs->ld      = 0;
        bs->lo      = 0;
        bs->lml     = 0;
        bs->mltdeg  = 0;
        md->ps->ld  = 0;
        md->np      = n;
        update(bs, md);
        while (ok && md->ps->ld > 0) {
            if (select_spairs_by_minimal_degree(mat, bs, md)) {
                break;
            }
            symbolic_preprocessing(mat, bs, md);
            if (mat->nc > 0) {
                convert_hashes_to_columns(mat, md, sht);
                sort_matrix_rows_decreasing(mat->rr, mat->nru);
                exact_linear_algebra(mat, bs, bs, md);
                ok = mat->np == 0;
                free_new_matrix_rows(mat, md);
            }
            clean_hash_table(sht);
            clear_matrix(mat);
        }
    }
    md->info_level = il;
    if (md->info_level > 1) {
        fprintf(VERBSTREAM, "verification of the basis %s %.2f sec\n",
                ok ? "passed" : "failed", realtime() - rt);
    }
    return ok;
}

/* the input generators of gbs as a basis of their own with the same hash
 * table, for verify_basis() and for computing the basis again */
static bs_t *copy_input_generators(
        const bs_t * const gbs,
        md_t *md
        )
{
    len_t i;
    const len_t ng = (len_t)md->ngens;
    hm_t **h;
    void **c;
    copy_generators(&h, &c, gbs, ng, md);
    bs_t *gens = initialize_basis(md, gbs->ht);
    check_enlarge_basis(gens, ng, md);
    for (i = 0; i < ng; ++i) {
        h[i][COEFFS]  = i;
        gens->hm[i]   = h[i];
        switch (md->ff_bits) {
            case 8:
                gens->cf_8[i] = (cf8_t *)c[i];
                break;
            case 16:
                gens->cf_16[i] = (cf16_t *)c[i];
                break;
            default:
                gens->cf_32[i] = (cf32_t *)c[i];
                break;
        }
    }
    gens->ld = ng;
    free(h);
    free(c);
    return gens;
}

static bs_t *run_f4(
        bs_t *gbs,
        md_t *gmd,
        int32_t *errp,
        const uint64_t fc
        )
{
    double ct = cputime();
    double rt = realtime();

    bs_t *bs   = NULL;
    md_t *md   = NULL;
    mat_t *mat = NULL;

    /* marker for end of computation */
    int32_t done = 0;

    /* timings for one round */
    double rrt, crt;

    /* reset error */
    *errp = 0;

    /* with linear algebra option 45 the basis computed with probabilistic
     * linear algebra over a prime field is proven, the input generators
     * are kept for this; where the proof is not available, the basis is
     * computed with exact linear algebra */
    bs_t *gens = NULL;
    if (gmd->laopt == 45) {
        if (gmd->fc == fc && gmd->trace_level == NO_TRACER && gmd->nev == 0
                && gmd->mo == 0 && gmd->reduce_gb == 1
                && (gmd->ff_bits == 16 || gmd->ff_bits == 32)
                && !gbs->ht->boolean) {
            gens = copy_input_generators(gbs, gmd);
        } else {
            gmd->laopt = 2;
        }
    }

    done = initialize_f4(&bs, &md, &mat, gmd, gbs, fc, errp);


    /* let's start the f4 rounds, we are done when no more spairs
       are left in the pairset or if we found a constant in the basis. */
    if (md->sig_legend == 0) {
        print_round_information_header(VERBSTREAM, md);
    }

    /* number of rounds done, see md->zz_max_rd; the error of
     * initialize_f4(), e.g. of a signature-based trace which does not
     * apply at a bad prime, must stay */
    int32_t rd = 0;
    while (!done) {
        rrt = realtime();
        crt = cputime();
        if (md->trace_level == APPLY_TRACER && md->deadline != NULL
                && md->deadline[0] > 0) {
            /* the share of the rows of the rounds done so far */
            uint64_t wd = 0, wa = 0;
            len_t r;
            for (r = 0; r < md->tr->ltd; ++r) {
                const uint64_t w = md->tr->td[r].rld / 2 + md->tr->td[r].tld / 2;
                wa += w;
                wd += r < md->trace_rd ? w : 0;
            }
            if (apply_given_up(md, rrt, rt,
                        wa > 0 ? (double)wd / (double)wa : 0)) {
                /* the application is given up, see md_t->deadline */
                *errp = 4;
                break;
            }
        }
        md->max_bht_size = md->max_bht_size > bs->ht->esz ?
            md->max_bht_size : bs->ht->esz;

        if (md->round_base > 0) {
            /* a round which takes much longer than the run so far ends the
             * run */
            const double now = cputime();
            const double el  = now - ct;
            md->run_deadline = now + (2 * el > md->round_base ? 2 * el
                    : md->round_base);
        }
        done = preprocessing(mat, bs, md);
        /* no pair is left: there is no round to print the times of */
        const int no_round = done;
        if (md->deadline_hit) {
            /* the matrix grows past the bound on the row work: the run is
             * given up, its rows are not used */
            ht_t *sht = round_hash_table(bs, md);
            len_t q;
            for (q = 0; q < mat->nru; ++q) {
                free(mat->rr[q]);
            }
            for (q = 0; q < mat->nrl; ++q) {
                free(mat->tr[q]);
            }
            clear_matrix(mat);
            md->tc_state = 0;
            if (sht == bs->ht) {
                reset_matrix_columns(sht);
            } else {
                clean_hash_table(sht);
            }
            *errp = 5;
            break;
        }

        if (!done) {
            done = compute_new_elements(mat, bs, md, errp);
        }
        if (!done && md->trace_level != APPLY_TRACER) {
            done = update(bs, md);
            rd++;
            /* the rows kept over the rounds do not pay if few are found
             * again, then the rounds go back to a table of their own */
            if (md->rc != NULL && bs->ht->cl != NULL
                    && md->trace_level == NO_TRACER) {
                rc_t *rc = md->rc;
                /* the rows of the first round are all new, the hit rate is
                 * taken from then on */
                /* the hit rate of the windows of RC_WINDOW tries decides:
                 * the rows kept pay off from about 45 percent of hits,
                 * the first tries of an instance may all be new (the hit
                 * rate of the whole run is not known before), so the
                 * cache is left only after several windows in a row below
                 * the limit */
                if (rd == 1) {
                    rc->wtries = rc->tries;
                    rc->whits  = rc->hits;
                    rc->nbad   = 0;
                } else if (rc->tries - rc->wtries >= RC_WINDOW) {
                    const uint64_t dt = rc->tries - rc->wtries;
                    const uint64_t dh = rc->hits - rc->whits;
                    rc->wtries = rc->tries;
                    rc->whits  = rc->hits;
                    rc->nbad   = 100 * dh < RC_MIN_PERCENT * dt ? rc->nbad + 1 : 0;
                    if (rc->nbad >= RC_BAD_WINDOWS) {
                        stop_matrix_columns(bs->ht);
                        free_row_cache(md);
                    }
                }
            }
            if (md->zz_max_rd > 0 && rd >= md->zz_max_rd) {
                done = 1;
            }
            if (!done && md->trace_level == NO_TRACER && md->nev == 0
                    && md->fc == 2 && bs->ht->mo == 0
                    && !bs->ht->boolean) {
                reduce_tails_by_linear_elements(bs, md, bs->ld - (len_t)md->np);
            }
            if (!done && md->trace_level == NO_TRACER && md->nev == 0
                    && (md->fc & (md->fc - 1)) != 0 && md->zz == 0 && md->ff_bits >= 8
                    && md->ff_bits <= 32 && bs->ht->mo == 0
                    && !bs->ht->boolean) {
                reduce_tails_by_linear_elements_p(bs, md,
                        bs->ld - (len_t)md->np);
            }
        }

        if (!no_round) {
            print_round_timings(VERBSTREAM, md, rrt, crt);
        }
    }
    if (md->zz_nonunit != 0) {
        /* rd is not counted when the trace is applied: the trace keeps
         * only the rounds with new elements, so that the number of its
         * rounds applied is at most the number of F4 rounds done before
         * the lead coefficient other than +-1 occurred */
        if (md->trace_level == APPLY_TRACER) {
            /* several primes may apply the trace at the same time with
             * the same gmd (see core_groebner_qq, which sets gmd->zz_rd
             * to INT32_MAX before): the smallest number of rounds is
             * kept, independently of the order of the threads */
            const int32_t r = (int32_t)md->trace_rd;
            int32_t cur = __atomic_load_n(&gmd->zz_rd, __ATOMIC_RELAXED);
            while (r < cur && !__atomic_compare_exchange_n(&gmd->zz_rd,
                        &cur, r, 0, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
            }
            __atomic_store_n(&gmd->zz_nonunit, 1, __ATOMIC_RELEASE);
        } else {
            gmd->zz_nonunit = 1;
            gmd->zz_rd      = rd;
        }
    }
    if (*errp > 0) {
        if (bs->ht->cl != NULL) {
            stop_matrix_columns(bs->ht);
        }
        /* when learning the trace the basis shares the hash table of the
         * global basis, see copy_basis_mod_p */
        if (bs->ht == gbs->ht) {
            free_basis_without_hash_table(&bs);
        } else {
            free_basis_and_only_local_hash_table_data(&bs);
        }
        /* a trace learnt so far is not used */
        if (md->trace_level == LEARN_TRACER) {
            free_trace(&md->tr);
        }
        /* also release the local meta data (symbolic hash table, pair
         * set, ...) and the matrix: finalize_f4 is not called here */
        free_local_data(&mat, &md);
    } else {
        print_round_information_footer(VERBSTREAM, md);

        /* the deadline of the first turn over GF(2), see core_f4(), bounds
         * the rounds only: past it, the final reduction would stop building
         * its matrix and leave its rows unreduced, which drops elements of
         * the basis */
        md->run_deadline = 0;
        mat->deadline    = 0;
        mat->work_stop   = 0;

        /* remove possible redudant elements */
        process_redundant_elements(bs, md);

        /* reduce final basis? */
        reduce_final_basis(bs, mat, md);
        if (bs->ht->cl != NULL) {
            stop_matrix_columns(bs->ht);
        }

        if (gens != NULL) {
            if (!bs->constant && !verify_basis(bs, mat, md, gens)) {
                /* compute the basis again with exact linear algebra */
                if (md->info_level > 0) {
                    fprintf(VERBSTREAM, "computing the basis again with exact linear algebra\n");
                }
                free_basis_without_hash_table(&bs);
                finalize_f4(gmd, gbs, &bs, &md, &mat, 0);
                gmd->laopt = 2;
                return core_f4(gens, gmd, errp, fc);
            }
            free_basis_without_hash_table(&gens);
        }

        md->f4_rtime = realtime() - rt;
        md->f4_ctime = cputime() - ct;

        get_and_print_final_statistics(VERBSTREAM, md, bs);

        finalize_f4(gmd, gbs, &bs, &md, &mat, *errp);
    }
    return bs;
}

/* The exponent vectors w.r.t. an elimination order with nev eliminated
 * variables are [deg_1, x_1, ..., x_nev, deg_2, x_nev+1, ..., x_nv],
 * w.r.t. DRL they are [deg, x_1, ..., x_nv], see data.h. */
static inline void block_to_drl_exponents(
        exp_t *f,
        const exp_t * const e,
        const len_t nev,
        const len_t nv
        )
{
    len_t i;

    f[0] = e[0] + e[nev+1];
    for (i = 1; i <= nev; ++i) {
        f[i] = e[i];
    }
    for (i = nev+1; i <= nv; ++i) {
        f[i] = e[i+1];
    }
}

static inline void drl_to_block_exponents(
        exp_t *e,
        const exp_t * const f,
        const len_t nev,
        const len_t nv
        )
{
    len_t i;

    e[0]     = 0;
    e[nev+1] = 0;
    for (i = 1; i <= nev; ++i) {
        e[i]  = f[i];
        e[0] += f[i];
    }
    for (i = nev+1; i <= nv; ++i) {
        e[i+1]    = f[i];
        e[nev+1] += f[i];
    }
}

/* index of the monomial a in ht, 0 if it is not contained in ht */
static inline hi_t find_in_hash_table(
        const exp_t * const a,
        const ht_t * const ht
        )
{
    len_t j;
    hi_t k;
    val_t h = 0;

    for (j = 0; j < ht->evl; ++j) {
        h +=  ht->rn[j] * a[j];
    }
    return is_contained_in_hash_table(a, ht, h, &k) == 1 ? k : 0;
}

/* Copies the elements src->hm[idx[0]], ..., src->hm[idx[n-1]] to the
 * empty basis dst whose hash table may use another monomial order,
 * nev is the number of eliminated variables of the elimination order
 * of src resp. dst. The terms are sorted w.r.t. the order of dst, the
 * coefficients are not normalized. If lookup is set the hash table of
 * dst is not changed: the terms are only looked up, if one of them is
 * missing 0 is returned and dst holds the elements copied so far
 * (without coefficients). Otherwise 1 is returned. */
static int copy_basis_to_other_order(
        bs_t *dst,
        const bs_t * const src,
        const bl_t * const idx,
        const len_t n,
        const len_t nev,
        const md_t * const md,
        const int lookup
        )
{
    len_t i, j;

    const ht_t * const sht = src->ht;
    ht_t *dht              = dst->ht;
    const len_t nv         = dht->nv;
    const int to_drl       = dht->ebl == 0;

    exp_t *e = (exp_t *)malloc((unsigned long)dht->evl * sizeof(exp_t));

    check_enlarge_basis(dst, n, md);

    for (i = 0; i < n; ++i) {
        const hm_t * const s = src->hm[idx[i]];
        const len_t len      = s[LENGTH];
        while (!lookup && len >= dht->esz - dht->eld) {
            enlarge_hash_table(dht);
        }
        hm_t *d     = (hm_t *)malloc(((unsigned long)len+OFFSET) * sizeof(hm_t));
        d[COEFFS]   = i;
        d[PRELOOP]  = len % UNROLL;
        d[LENGTH]   = len;
        for (j = 0; j < len; ++j) {
            if (to_drl) {
                block_to_drl_exponents(e, sht->ev[s[OFFSET+j]], nev, nv);
            } else {
                drl_to_block_exponents(e, sht->ev[s[OFFSET+j]], nev, nv);
            }
            if (!lookup) {
                d[OFFSET+j] = insert_in_hash_table(e, dht);
            } else if ((d[OFFSET+j] = find_in_hash_table(e, dht)) == 0) {
                free(d);
                dst->ld = i;
                free(e);
                return 0;
            }
        }
        dst->hm[i]  = d;
        dst->red[i] = 0;

        switch (md->ff_bits) {
            case 0:
                /* the source may also be a basis over a prime field */
                dst->cf_qq[i] = (mpz_t *)malloc((unsigned long)len * sizeof(mpz_t));
                for (j = 0; j < len; ++j) {
                    if (src->cf_qq != NULL) {
                        mpz_init_set(dst->cf_qq[i][j], src->cf_qq[s[COEFFS]][j]);
                    } else if (src->cf_32 != NULL) {
                        mpz_init_set_ui(dst->cf_qq[i][j], src->cf_32[s[COEFFS]][j]);
                    } else if (src->cf_16 != NULL) {
                        mpz_init_set_ui(dst->cf_qq[i][j], src->cf_16[s[COEFFS]][j]);
                    } else if (src->cf_8 != NULL) {
                        mpz_init_set_ui(dst->cf_qq[i][j], src->cf_8[s[COEFFS]][j]);
                    } else {
                        mpz_init_set_u64(dst->cf_qq[i][j], src->cf_64[s[COEFFS]][j]);
                    }
                }
                sort_terms_qq(&(dst->cf_qq[i]), &(dst->hm[i]), dht);
                break;
            case 8:
                dst->cf_8[i] = (cf8_t *)malloc((unsigned long)len * sizeof(cf8_t));
                memcpy(dst->cf_8[i], src->cf_8[s[COEFFS]],
                        (unsigned long)len * sizeof(cf8_t));
                sort_terms_ff_8(&(dst->cf_8[i]), &(dst->hm[i]), dht);
                break;
            case 16:
                dst->cf_16[i] = (cf16_t *)malloc((unsigned long)len * sizeof(cf16_t));
                memcpy(dst->cf_16[i], src->cf_16[s[COEFFS]],
                        (unsigned long)len * sizeof(cf16_t));
                sort_terms_ff_16(&(dst->cf_16[i]), &(dst->hm[i]), dht);
                break;
            case 32:
                dst->cf_32[i] = (cf32_t *)malloc((unsigned long)len * sizeof(cf32_t));
                memcpy(dst->cf_32[i], src->cf_32[s[COEFFS]],
                        (unsigned long)len * sizeof(cf32_t));
                sort_terms_ff_32(&(dst->cf_32[i]), &(dst->hm[i]), dht);
                break;
            case 64:
                dst->cf_64[i] = (cf64_t *)malloc((unsigned long)len * sizeof(cf64_t));
                memcpy(dst->cf_64[i], src->cf_64[s[COEFFS]],
                        (unsigned long)len * sizeof(cf64_t));
                sort_terms_ff_64(&(dst->cf_64[i]), &(dst->hm[i]), dht);
                break;
            default:
                exit(1);
        }
        /* degree as set when importing input data, see import_input_data */
        hm_t *h = dst->hm[i];
        deg_t deg = dht->hd[h[OFFSET]].deg;
        if (!to_drl) {
            for (j = OFFSET+1; j < len+OFFSET; ++j) {
                if (deg < dht->hd[h[j]].deg) {
                    deg = dht->hd[h[j]].deg;
                }
            }
        }
        h[DEG] = deg;
    }
    dst->ld = n;

    free(e);
    return 1;
}

/* Do we compute a DRL Groebner basis first and the Groebner basis w.r.t.
 * the elimination order from it? For an elimination order F4 tends to
 * reach very high degrees: the tails of the polynomials have a much
 * higher degree than their leading terms, and F4 runs through long
 * chains of S-pairs, e.g. m*x^k, m*x^(k-1), ..., m for a variable x of the
 * second block. Starting from the DRL Groebner basis avoids most of
 * them. This pays off for 0-dimensional ideals, for positive-dimensional
 * ones the DRL Groebner basis is often as expensive as the elimination.
 * By Krull's principal ideal theorem the ideal is positive-dimensional
 * if there are less generators than variables. If only one variable is
 * eliminated the elimination order is close to DRL and the direct
 * computation is usually faster. */
static int use_drl_for_elimination(
        const md_t * const md
        )
{
    if (md->nev == 0 || md->elim_drl == 0 || md->boolean
            || md->use_signatures > 0) {
        return 0;
    }
    if (md->elim_drl == 1) {
        return 1;
    }
    return md->nev > 1 && md->ngens >= md->nvars;
}

/* meta data for the DRL Groebner basis computation from the global meta
 * data gmd of the elimination order */
static md_t *initialize_drl_meta_data(
        const md_t * const gmd
        )
{
    md_t *md = (md_t *)malloc(sizeof(md_t));
    memcpy(md, gmd, sizeof(md_t));

    md->nev         = 0;
    md->elim_drl    = 0;
    md->round_deg   = 0;
    md->reduce_gb   = 1;
    md->drl_md      = NULL;
    md->drl_bs      = NULL;
    md->tr          = NULL;
    md->trace_level = NO_TRACER;
    md->trace_rd    = 0;
    md->tc_state    = 0;
    md->tcoff       = 0;
    md->tcok        = NULL;
    md->ht          = NULL;
    md->hcm         = NULL;
    md->ps          = NULL;
    md->elim_md     = NULL;
    md->elim_bs     = NULL;

    return md;
}

/* A basis hash table for the terms of the elements bs->hm[idx[0]], ...,
 * bs->hm[idx[n-1]], at most of the initial size given by md. Over the
 * rationals it is copied for each prime, so it should not be much larger
 * than needed, it is enlarged during the computation if necessary. */
static ht_t *initialize_small_basis_hash_table(
        md_t *md,
        const bs_t * const bs,
        const bl_t * const idx,
        const len_t n
        )
{
    len_t i;
    int64_t nterms = 0;

    for (i = 0; i < n; ++i) {
        nterms += bs->hm[idx[i]][LENGTH];
    }
    const int32_t hts = md->init_hts;
    int32_t sz = 10;
    while (sz < hts && ((int64_t)1 << sz) < 8 * nterms) {
        sz++;
    }
    md->init_hts = sz < hts ? sz : hts;
    ht_t *ht = initialize_basis_hash_table(md);
    md->init_hts = hts;

    return ht;
}

/* the input generators gbs w.r.t. DRL, using the new hash table of
 * the basis */
static bs_t *initialize_drl_basis(
        const bs_t * const gbs,
        md_t *md,
        const len_t nev
        )
{
    len_t i;

    bl_t *idx = (bl_t *)malloc((unsigned long)gbs->ld * sizeof(bl_t));
    for (i = 0; i < gbs->ld; ++i) {
        idx[i] = i;
    }
    bs_t *bs = initialize_basis(md,
            initialize_small_basis_hash_table(md, gbs, idx, gbs->ld));
    copy_basis_to_other_order(bs, gbs, idx, gbs->ld, nev, md, 0);
    free(idx);

    calculate_divmask(bs->ht);
    sort_r(bs->hm, (unsigned long)bs->ld, sizeof(hm_t *),
            initial_input_cmp, bs->ht);

    return bs;
}

void free_elim_drl_data(
        md_t *md
        )
{
    if (md->drl_bs != NULL) {
        free_basis(&(md->drl_bs));
    }
    if (md->drl_md != NULL) {
        if (md->drl_md->tr != NULL) {
            free_trace(&(md->drl_md->tr));
        }
        free(md->drl_md);
        md->drl_md = NULL;
    }
    if (md->elim_bs != NULL) {
        /* its hash table is the one of the input */
        free_basis_without_hash_table(&(md->elim_bs));
    }
    if (md->elim_md != NULL) {
        if (md->elim_md->tr != NULL) {
            free_trace(&(md->elim_md->tr));
        }
        free(md->elim_md);
        md->elim_md = NULL;
    }
}

/* do the elements of a and b have the same terms? */
static int same_supports(
        const bs_t * const a,
        const bs_t * const b
        )
{
    len_t i;

    if (a->ld != b->ld) {
        return 0;
    }
    for (i = 0; i < a->ld; ++i) {
        const len_t len = a->hm[i][LENGTH];
        if (len != b->hm[i][LENGTH]
                || memcmp(a->hm[i]+OFFSET, b->hm[i]+OFFSET,
                    (unsigned long)len * sizeof(hm_t)) != 0) {
            return 0;
        }
    }
    return 1;
}

/* Computes the Groebner basis of gbs w.r.t. the elimination order of
 * gmd via the DRL Groebner basis. Over the rationals each prime fc
 * computes the DRL Groebner basis using the tracer learnt with the first
 * prime, the DRL meta data and the input generators w.r.t. DRL are kept
 * in gmd for the next primes, see free_elim_drl_data. */
static bs_t *core_f4_elim_via_drl(
        bs_t *gbs,
        md_t *gmd,
        int32_t *errp,
        const uint64_t fc
        )
{
    len_t i;

    const int modular = gmd->fc != fc;

    if (gmd->drl_md == NULL) {
        gmd->drl_md = initialize_drl_meta_data(gmd);
        gmd->drl_bs = initialize_drl_basis(gbs, gmd->drl_md, gmd->nev);
    }
    /* Once the tracers are learnt, the meta data kept in gmd are only
     * read, as for run_f4, so that the tracers can be applied for
     * several primes at the same time: the fields below are then set on
     * copies. */
    md_t dmdc, emdc;
    md_t *dmd = gmd->drl_md;
    if (dmd->trace_level == APPLY_TRACER) {
        dmdc = *dmd;
        dmd  = &dmdc;
    }
    /* these may be changed by the multi-modular computation */
    dmd->f4_qq_round = gmd->f4_qq_round;
    dmd->info_level  = gmd->info_level;
    dmd->nthrds      = gmd->nthrds;
    dmd->share_ht    = gmd->share_ht;
    dmd->deadline    = gmd->deadline;

    if (gmd->info_level > 0) {
        fprintf(VERBSTREAM, "\nGroebner basis w.r.t. DRL first, ");
        fprintf(VERBSTREAM, "elimination order from it.\n");
    }
    /* DRL Groebner basis */
    bs_t *dbs = run_f4(gmd->drl_bs, dmd, errp, fc);
    if (!modular) {
        /* run_f4 has computed in place */
        gmd->drl_bs = NULL;
    }
    if (dbs == NULL || *errp > 0) {
        return NULL;
    }

    /* its elements are the input w.r.t. the elimination order */
    md_t *emd = NULL;
    if (modular) {
        /* over the rationals the elimination step is traced with the
         * first prime and the tracer is applied for the next ones, so
         * the input is given with integer coefficients */
        if (gmd->elim_md == NULL) {
            gmd->elim_md = initialize_drl_meta_data(gmd);
            gmd->elim_md->nev       = gmd->nev;
            gmd->elim_md->round_deg = 1;
            gmd->elim_md->reduce_gb = gmd->reduce_gb;
        }
        emd = gmd->elim_md;
        if (emd->trace_level == APPLY_TRACER) {
            emdc = *emd;
            emd  = &emdc;
        }
        emd->f4_qq_round = gmd->f4_qq_round;
        emd->info_level  = gmd->info_level;
        emd->nthrds      = gmd->nthrds;
        emd->share_ht    = gmd->share_ht;
        emd->deadline    = gmd->deadline;
    } else {
        emd = initialize_drl_meta_data(gmd);
        emd->nev       = gmd->nev;
        emd->round_deg = 1;
        emd->reduce_gb = gmd->reduce_gb;
        emd->fc        = fc;
        set_ff_bits(emd, fc);
    }

    /* over the rationals the terms are already in the hash table of
     * gbs after the first prime if the prime is good, they are only
     * looked up, so this hash table is not changed when applying the
     * tracer. It cannot be replaced by a smaller one: the hash table of
     * the basis of the first prime is used by the caller. */
    const int lookup = modular && gmd->elim_bs != NULL;
    bs_t *ebs = initialize_basis(emd, gbs->ht);
    int ok = copy_basis_to_other_order(ebs, dbs, dbs->lmps, dbs->lml,
            gmd->nev, emd, lookup);
    if (ok) {
        sort_r(ebs->hm, (unsigned long)ebs->ld, sizeof(hm_t *),
                initial_input_cmp, ebs->ht);
        for (i = 0; i < ebs->ld; ++i) {
            ebs->lmps[i] = i;
        }
    }

    if (!modular) {
        free_basis(&dbs);
        free_elim_drl_data(gmd);
    } else {
        if (gmd->f4_qq_round != 1) {
            free_basis_and_only_local_hash_table_data(&dbs);
        } else {
            free_basis_without_hash_table(&dbs);
        }
    }

    if (!modular) {
        emd->ngens = ebs->ld;
        /* Groebner basis w.r.t. the elimination order */
        bs_t *bs = run_f4(ebs, emd, errp, fc);
        free(emd);

        if (bs != NULL) {
            /* as run_f4 the basis is returned instead of the input */
            free_basis_without_hash_table(&gbs);
        }
        return bs;
    }

    if (gmd->elim_bs == NULL) {
        emd->ngens = ebs->ld;
    } else if (!ok || !same_supports(ebs, gmd->elim_bs)) {
        /* the DRL Groebner basis differs from the one of the first
         * prime, so the tracer cannot be applied: bad prime */
        free_basis_without_hash_table(&ebs);
        *errp = 1;
        return NULL;
    }

    /* Groebner basis w.r.t. the elimination order, ebs uses the hash
     * table of gbs */
    bs_t *bs = run_f4(ebs, emd, errp, fc);

    if (gmd->elim_bs == NULL) {
        gmd->elim_bs = ebs;
    } else {
        free_basis_without_hash_table(&ebs);
    }
    return bs;
}

/* the CPU time of the first turn of F4 over GF(2) in seconds, see core_f4() */
#define GF2_TIME_FIRST 0.15

bs_t *core_f4(
        bs_t *gbs,
        md_t *gmd,
        int32_t *errp,
        const uint64_t fc
        )
{
    if (use_drl_for_elimination(gmd)) {
        return core_f4_elim_via_drl(gbs, gmd, errp, fc);
    }
    if (gmd->fc == 2 && gmd->round_base == 0 && gmd->trace_level == NO_TRACER
            && gmd->nev == 0 && gmd->mo == 0 && gmd->ff_bits == 8
            && !gbs->ht->boolean) {
        /* Over GF(2) the update of the pairs also takes an element as
         * redundant if the lead monomial of an earlier new element divides
         * its own. This takes much fewer pairs on most inputs, but where it
         * makes the matrices much larger the run without it ends first. So
         * the run starts with it under a bound on its row work, the entries
         * of its matrices and its searches of the reducers, and starts
         * again from the input without it where it passes the bound. */
        const double limit = GF2_TIME_FIRST;
        bs_t *bs = NULL;
        for (int turn = 0; turn < 2; ++turn) {
            /* a run changes the basis it starts from: it takes a copy of
             * the input generators, the result replaces them in the end */
            bs_t *in = copy_input_generators(gbs, gmd);
            gmd->crit_early = turn == 0;
            gmd->round_base   = turn == 0 ? limit : 0;
            bs = run_f4(in, gmd, errp, fc);
            if (*errp != 5) {
                if (bs != NULL) {
                    bs_t tmp = *gbs;
                    *gbs     = *bs;
                    *bs      = tmp;
                    free_basis_without_hash_table(&bs);
                    bs = gbs;
                }
                break;
            }
            *errp = 0;
            if (gmd->info_level > 1) {
                fprintf(VERBSTREAM, "\n%.2f seconds passed, F4 starts again "
                        "without the redundancy by earlier elements\n", limit);
            }
        }
        gmd->crit_early = 0;
        gmd->round_base = 0;
        return bs;
    }
    return run_f4(gbs, gmd, errp, fc);
}

int64_t export_results_from_f4(
    /* return values */
    int32_t *bld,   /* basis load */
    int32_t **blen, /* length of each poly in basis */
    int32_t **bexp, /* basis exponent vectors */
    void **bcf,     /* coefficients of basis elements */
    void *(*mallocp) (size_t),
    bs_t **bsp,
    ht_t **bhtp,
    md_t **stp
    )
{

    bs_t *bs  = *bsp;
    ht_t *bht = *bhtp;
    md_t *st  = *stp;

    st->nterms_basis  = export_data(
        bld, blen, bexp, bcf, mallocp, bs, bht, st);
    st->size_basis    = *bld;

    return st->nterms_basis;
}

/* we get from julia the generators as three arrays:
 * 0.  a pointer to an int32_t array for returning the basis to julia
 * 1.  an array of the lengths of each generator
 * 2.  an array of all coefficients of all generators in the order:
 *     first all coefficients of generator 1, then all of generator 2, ...
 *     For primes < 2^31 the coefficients are int32_t, for primes
 *     2^31 <= p < 2^52 they are int64_t, also for the returned basis.
 * 3.  an array of all exponents of all generators in the order:
 *     first all exponents of generator 1, then all of generator 2, ...
 *
 *  RETURNs the length of the jl_basis array */
int64_t export_f4_64(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *bld,   /* basis load */
        int32_t **blen, /* length of each poly in basis */
        int32_t **bexp, /* basis exponent vectors */
        void **bcf,     /* coefficients of basis elements */
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const void *cfs,
        const uint64_t field_char,
        const int32_t mon_order,
        const int32_t elim_block_len,
        const int32_t nr_vars,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t reset_ht,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t pbm_file,
        const int32_t info_level
        )
{
    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* data structures for basis, hash table and statistics */
    bs_t *bs  = NULL;
    ht_t *bht = NULL;
    md_t *md  = NULL;

    int success = 0;

    /* as the command line: the probabilistic linear algebra is not used
     * for characteristics < 2^15, including GF(16) and GF(256) */
    int32_t la = la_option;
    if (field_char > 0 && field_char < ((uint64_t)1 << 15) && la > 2) {
        if (info_level) {
            fprintf(ERRSTREAM, "Warning: characteristic is too low for choosing \nprobabilistic linear algebra\n");
            fprintf(ERRSTREAM, "\t linear algebra option set to 2\n");
        }
        la = 2;
    }

    const int32_t use_signatures    =   0;
    success = initialize_gba_input_data(&bs, &bht, &md,
            lens, exps, cfs, field_char, mon_order, elim_block_len,
            nr_vars, nr_gens, 0 /* # normal forms */, ht_size,
            nr_threads, max_nr_pairs, reset_ht, la, use_signatures,
            reduce_gb, pbm_file, 0 /*truncate_lifting*/, info_level);

    /* all input generators are invalid */
    if (success == -1) {
        return_zero(bld, blen, bexp, bcf, nr_vars, field_char, mallocp);
        return 1;
    }
    if (success == 0) {
        fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
        exit(1);
    }

    int err = 0;
    bs = core_f4(bs, md, &err, field_char);

    if (err) {
        fprintf(ERRSTREAM,"Problem with F4, stopped computation.\n");
        exit(1);
    }

    int64_t nterms  = export_results_from_f4(bld, blen, bexp,
            bcf, mallocp, &bs, &bht, &md);

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    md->f4_ctime = ct1 - ct0;
    md->f4_rtime = rt1 - rt0;

    get_and_print_final_statistics(ERRSTREAM, md, bs);

    /* free and clean up */
    free_shared_hash_data(bht);
    if (bs != NULL) {
        free_basis(&bs);
    }

    free(md);
    md    = NULL;

    return nterms;
}

/* same as export_f4_64(), but with a 32 bit field characteristic and
 * int32_t coefficients, thus only for primes < 2^31, this is the
 * interface used by AlgebraicSolving.jl */
int64_t export_f4(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *bld,   /* basis load */
        int32_t **blen, /* length of each poly in basis */
        int32_t **bexp, /* basis exponent vectors */
        void **bcf,     /* coefficients of basis elements */
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const void *cfs,
        const uint32_t field_char,
        const int32_t mon_order,
        const int32_t elim_block_len,
        const int32_t nr_vars,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t reset_ht,
        const int32_t la_option,
        const int32_t reduce_gb,
        const int32_t pbm_file,
        const int32_t info_level
        )
{
    if (field_char > INT32_MAX) {
        fprintf(ERRSTREAM, "Field characteristic must be 0 or < 2^31.\n");
        exit(1);
    }
    return export_f4_64(mallocp, bld, blen, bexp, bcf, lens, exps, cfs,
            (uint64_t)field_char, mon_order, elim_block_len, nr_vars,
            nr_gens, ht_size, nr_threads, max_nr_pairs, reset_ht,
            la_option, reduce_gb, pbm_file, info_level);
}

#ifdef HAVE_FLINT_NMOD_H
#include <flint/nmod.h>
#endif
#include <flint/nmod_vec.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_mat.h>

/* Which rows of a round of a trace can be dropped while the span of the
 * others still has the needed new elements. A is the n x n matrix of the
 * rows of the round in the coordinates of its new elements, by increasing
 * lead column (see rl_t), nc[q] != 0 if the element of the coordinate q
 * is needed, wt[j] the work of the reduction of the row j by the known
 * pivots. With T = A^-1, the rows of T are the new elements b_k = sum_j
 * T[k][j] a_j in the rows a_j, b_k of lead coordinate k. Dropping the row
 * i takes the lead coordinate k* = max{k : T[k][i] != 0} away and no
 * other one: b_k -= T[k][i] / T[k*][i] b_k* for the other k with T[k][i]
 * != 0 (k < k*, the lead coordinates stay) and b_k* is removed. So the
 * row i can be dropped if T[k][i] = 0 for all needed k: the needed b_k
 * stay. That k* is not needed does not suffice: the needed b_k with
 * T[k][i] != 0 keep their lead terms but not their other terms, so the
 * rows of the later rounds which F4 builds from them are not those of
 * the trace (on akt-1, learned with 8 threads, a kept row of a later round
 * then reduces to zero). The rows are dropped one by one, the one of most
 * work first; as the needed b_k stay, all rows which can be dropped are.
 * Sets rk[j] to 1 for the rows kept and alive[q] to 1 for the lead
 * coordinates of their span; returns the number of rows dropped, -1 if A
 * is singular (all rows kept). */
static int64_t greedy_drop_rows(
        const uint32_t * const A,
        const len_t n,
        const uint8_t * const nc,
        const uint64_t * const wt,
        const uint64_t p,
        uint8_t *rk,
        uint8_t *alive
        )
{
    len_t i, j, k;

    for (i = 0; i < n; ++i) {
        rk[i]    = 1;
        alive[i] = 1;
    }
    nmod_mat_t M, T;
    nmod_mat_init(M, n, n, p);
    nmod_mat_init(T, n, n, p);
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            nmod_mat_entry(M, i, j) = A[(uint64_t)i * n + j] % p;
        }
    }
    /* one thread, as for the linear algebra of the trace; T = M^-1 by the
     * LU decomposition of M in place, P M = L U, as nmod_mat_inv() does
     * but without its three other n x n matrices */
    const int fthrds = flint_get_num_threads();
    flint_set_num_threads(1);
    slong *P = (slong *)malloc((unsigned long)n * sizeof(slong));
    const int ok = nmod_mat_lu(P, M, 1) == (slong)n;
    if (ok) {
        for (i = 0; i < n; ++i) {
            nmod_mat_entry(T, i, P[i]) = 1;
        }
        nmod_mat_solve_tril(T, M, T, 1);
        nmod_mat_solve_triu(T, M, T, 0);
    }
    free(P);
    flint_set_num_threads(fthrds);
    nmod_mat_clear(M);
    if (!ok) {
        nmod_mat_clear(T);
        return -1;
    }
    const nmod_t mod = T->mod;
    int64_t nd = 0;
    while (1) {
        /* the row of most work which can be dropped */
        len_t best = UINT32_MAX, bk = 0;
        for (i = 0; i < n; ++i) {
            if (!rk[i]) {
                continue;
            }
            /* k* of the row i, none if a needed b_k uses it */
            len_t ks = UINT32_MAX;
            for (k = n; k > 0; --k) {
                if (alive[k-1] && nmod_mat_entry(T, k-1, i) != 0) {
                    if (nc[k-1]) {
                        break;
                    }
                    if (ks == UINT32_MAX) {
                        ks = k - 1;
                    }
                }
            }
            if (ks == UINT32_MAX || k > 0) {
                continue;
            }
            if (best == UINT32_MAX || wt[i] > wt[best]
                    || (wt[i] == wt[best] && i > best)) {
                best = i;
                bk   = ks;
            }
        }
        if (best == UINT32_MAX) {
            break;
        }
        const ulong ti = n_invmod(nmod_mat_entry(T, bk, best), p);
        const ulong * const rb = nmod_mat_entry_ptr(T, bk, 0);
        for (k = 0; k < bk; ++k) {
            if (!alive[k] || nmod_mat_entry(T, k, best) == 0) {
                continue;
            }
            ulong * const r = nmod_mat_entry_ptr(T, k, 0);
            const ulong f = nmod_neg(nmod_mul(r[best], ti, mod), mod);
            for (j = 0; j < n; ++j) {
                if (rk[j] && rb[j] != 0) {
                    r[j] = nmod_add(r[j], nmod_mul(f, rb[j], mod), mod);
                }
            }
        }
        alive[bk] = 0;
        rk[best]  = 0;
        nd++;
    }
    nmod_mat_clear(T);
    return nd;
}

static int cmp_u64_decreasing(
        const void *a,
        const void *b
        )
{
    const uint64_t x = *(const uint64_t *)a;
    const uint64_t y = *(const uint64_t *)b;
    return (x < y) - (x > y);
}

/* The elements computed by the trace tr which are needed: those of the
 * minimal basis and the ones the final reduction uses, and backwards over
 * the rounds the generators of the rows to be reduced which are kept and
 * the known pivots these rows use. The other elements ("dead") are never
 * used after their round, but the rows giving them are coupled with the
 * ones giving needed elements: in a round whose rows are recorded in rl,
 * see rl_t, the rows which can be dropped are found by
 * greedy_drop_rows(), unless whole[r] != 0; in the other rounds all rows
 * are kept. If rl is NULL, the rows are dropped in no round, and *gainp is
 * only an estimate: in each round of at most RL_MAX_ROUND new elements as
 * many rows as dead elements are dropped, those of most work.
 *
 * *gainp is the share of the work of an application the dropped rows
 * take, of the reduction by the known pivots or of the interreduction of
 * the rows of their rounds (about quadratic in the rows), the larger one;
 * *ndrp the number of rows dropped. If wp is not NULL, the sorted keys of
 * the rows kept (see relearn_row_key()) are written to *wp, their number
 * to *nwp, and to *lp the lead terms of the new elements, their round and
 * whether they are the lead terms of the span of the rows kept, see rl_t,
 * their number to *nlp. Returns the number of dead elements, -1 if the
 * trace does not have the data needed. */
int64_t trace_dead_rows(
        const trace_t * const tr,
        const rl_t * const rl,
        const uint64_t fc,
        const uint8_t * const whole,
        uint64_t **wp,
        len_t *nwp,
        uint64_t **lp,
        len_t *nlp,
        double *gainp,
        uint64_t *ndrp
        )
{
    len_t r, j;

    const len_t R = tr->ltd;
    *gainp = 0;
    *ndrp  = 0;
    if (R == 0 || tr->lts > 0 || fc == 0) {
        return -1;
    }
    for (r = 0; r < R; ++r) {
        if (tr->td[r].trw == NULL || tr->td[r].nlm == 0) {
            return -1;
        }
    }
    const len_t nin = tr->td[0].ld0;
    const len_t ne  = tr->td[R-1].ld0 + tr->td[R-1].nlm;
    hm_t *elm = (hm_t *)calloc((unsigned long)ne + 1, sizeof(hm_t));
    uint8_t *need = (uint8_t *)calloc((unsigned long)ne + 1, sizeof(uint8_t));
    uint64_t nrows = 0;
    for (r = 0; r < R; ++r) {
        const td_t * const td = tr->td + r;
        for (j = 0; j < td->nlm; ++j) {
            elm[td->ld0 + j] = td->nlms[j];
        }
        nrows += td->tld / 2;
    }
    for (j = 0; j < tr->lml; ++j) {
        need[tr->lmps[j]] = 1;
    }
    if (tr->fin) {
        const td_t * const f = tr->td + R;
        for (j = 0; j < f->tld / 2; ++j) {
            need[f->tri[2*j]] = 1;
        }
        for (j = 0; j < f->rld / 2; ++j) {
            need[f->rri[2*j]] = 1;
        }
    }
    uint64_t *w = NULL;
    uint64_t nw = 0;
    if (wp != NULL) {
        w = (uint64_t *)malloc((unsigned long)(nrows + 1) * sizeof(uint64_t));
    }
    uint64_t wtot = 0, wdead = 0, rtot = 0, rdead = 0, ndr = 0;
    for (r = R; r > 0; --r) {
        const td_t * const td = tr->td + r - 1;
        const len_t nr = td->tld / 2;
        const len_t n  = td->nlm;
        uint8_t *rk    = (uint8_t *)malloc((unsigned long)nr + 1);
        uint8_t *alive = (uint8_t *)malloc((unsigned long)n + 1);
        for (j = 0; j < nr; ++j) {
            rk[j] = 1;
        }
        for (j = 0; j < n; ++j) {
            alive[j] = 1;
        }
        len_t ndel = 0;
        for (j = 0; j < n; ++j) {
            ndel += (need[td->ld0 + j] & 1) == 0;
        }
        len_t dr = 0;
        if (ndel > 0 && (whole == NULL || whole[r-1] == 0)) {
            if (rl != NULL && rl->ta[r-1] != NULL && nr == n) {
                const len_t * const c = rl->tcel[r-1];
                uint8_t *nc = (uint8_t *)malloc((unsigned long)n + 1);
                for (j = 0; j < n; ++j) {
                    nc[j] = (need[td->ld0 + c[j]] & 1) != 0;
                }
                const int64_t k = greedy_drop_rows(rl->ta[r-1], n, nc,
                        td->trw, fc, rk, alive);
                free(nc);
                if (k > 0) {
                    /* alive is indexed by the lead coordinates */
                    uint8_t *ae = (uint8_t *)calloc((unsigned long)n + 1, 1);
                    for (j = 0; j < n; ++j) {
                        ae[c[j]] = alive[j];
                    }
                    memcpy(alive, ae, (unsigned long)n);
                    free(ae);
                    dr = (len_t)k;
                } else {
                    for (j = 0; j < n; ++j) {
                        rk[j]    = 1;
                        alive[j] = 1;
                    }
                }
            } else if (rl == NULL && n <= RL_MAX_ROUND) {
                /* the estimate */
                uint64_t *x = (uint64_t *)malloc((unsigned long)nr * sizeof(uint64_t));
                memcpy(x, td->trw, (unsigned long)nr * sizeof(uint64_t));
                qsort(x, (unsigned long)nr, sizeof(uint64_t), cmp_u64_decreasing);
                const len_t d = ndel < nr ? ndel : nr;
                for (j = 0; j < d; ++j) {
                    wdead += x[j];
                }
                free(x);
                rdead += (uint64_t)nr * nr - (uint64_t)(nr - d) * (nr - d);
                ndr   += d;
            }
        }
        for (j = 0; j < n; ++j) {
            if (alive[j]) {
                need[td->ld0 + j] |= 2;
            }
        }
        const len_t nred = td->rld / 2;
        const len_t lr   = nred / 32 + ((nred % 32) != 0);
        for (j = 0; j < nr; ++j) {
            wtot += td->trw[j];
            rtot += nr;
            if (!rk[j]) {
                wdead += td->trw[j];
                continue;
            }
            const len_t g = td->tri[2*j];
            need[g] |= 1;
            if (w != NULL) {
                w[nw++] = relearn_row_key(g, elm[g], nin, td->tri[2*j+1]);
            }
            for (len_t b = 0; b < lr; ++b) {
                rba_t x = td->rba[j][b];
                while (x != 0) {
                    need[td->rri[2*(32*b + __builtin_ctz(x))]] |= 1;
                    x &= x - 1;
                }
            }
        }
        if (dr > 0) {
            ndr   += dr;
            rdead += (uint64_t)nr * nr - (uint64_t)(nr - dr) * (nr - dr);
        }
        free(rk);
        free(alive);
    }
    int64_t ndead = 0;
    for (j = nin; j < ne; ++j) {
        ndead += (need[j] & 1) == 0;
    }
    if (lp != NULL) {
        uint64_t *l = (uint64_t *)malloc((unsigned long)(ne - nin + 1) * sizeof(uint64_t));
        len_t nl = 0;
        for (r = 0; r < R; ++r) {
            const td_t * const td = tr->td + r;
            for (j = 0; j < td->nlm; ++j) {
                l[nl++] = ((uint64_t)td->nlms[j] << 32)
                    | ((uint64_t)r << 1) | ((need[td->ld0 + j] & 2) != 0);
            }
        }
        qsort(l, (unsigned long)nl, sizeof(uint64_t), relearn_cmp_u64);
        *lp  = l;
        *nlp = nl;
    }
    if (wp != NULL) {
        qsort(w, (unsigned long)nw, sizeof(uint64_t), relearn_cmp_u64);
        uint64_t k = 0;
        for (uint64_t i = 0; i < nw; ++i) {
            if (k == 0 || w[i] != w[k-1]) {
                w[k++] = w[i];
            }
        }
        *wp  = w;
        *nwp = (len_t)k;
    }
    const double ga = (double)wdead / (wtot > 0 ? wtot : 1);
    const double gr = (double)rdead / (rtot > 0 ? rtot : 1);
    *gainp = ga > gr ? ga : gr;
    *ndrp  = ndr;
    free(elm);
    free(need);
    return ndead;
}
