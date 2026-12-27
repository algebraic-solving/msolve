/* This file is part of msolve.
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


#include "tools.h"

/* timespec_get (C11) is not available on older Android and macOS targets.
   For those targets, we fall back to gettimeofday. */
#if defined(__ANDROID__) && defined(__ANDROID_API__) && __ANDROID_API__ < 29
#define HAVE_TIMESPEC_GET 0
#elif defined(__APPLE__) && defined(__ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__) && \
    __ENVIRONMENT_MAC_OS_X_VERSION_MIN_REQUIRED__ < 101500
#define HAVE_TIMESPEC_GET 0
#else
#define HAVE_TIMESPEC_GET 1
#endif

#if !HAVE_TIMESPEC_GET
#include <sys/time.h>
#endif

/* cpu time */
double cputime(void)
{
	double t;
	t =   CLOCKS_PER_SEC / 100000.;
	t +=  (double)clock();
	return t / CLOCKS_PER_SEC;
}

/* wall time */
double realtime(void)
{
#if !HAVE_TIMESPEC_GET
	struct timeval t;
	gettimeofday(&t, NULL);
	t.tv_sec -= (2017 - 1970)*3600*24*365;
	return (1. + (double)t.tv_usec + ((double)t.tv_sec*1000000.)) / 1000000.;
#else
	struct timespec t;
	timespec_get(&t, TIME_UTC);
	t.tv_sec -= (2017 - 1970)*3600*24*365;
	return (1. + (double)t.tv_nsec + ((double)t.tv_sec*1000000000.)) / 1000000000.;
#endif
}

/* binary min heap of column indices */
static inline void push_column_to_heap(
        hm_t *heap,
        len_t *nh,
        const hm_t c
        )
{
    len_t i = (*nh)++;
    while (i > 0) {
        const len_t p = (i-1) / 2;
        if (heap[p] <= c) {
            break;
        }
        heap[i] = heap[p];
        i       = p;
    }
    heap[i] = c;
}

static inline hm_t pop_column_from_heap(
        hm_t *heap,
        len_t *nh
        )
{
    const hm_t min  = heap[0];
    const hm_t last = heap[--(*nh)];
    const len_t n   = *nh;
    len_t i = 0;
    while (2*i+1 < n) {
        len_t c = 2*i+1;
        if (c+1 < n && heap[c+1] < heap[c]) {
            c++;
        }
        if (heap[c] >= last) {
            break;
        }
        heap[i] = heap[c];
        i       = c;
    }
    heap[i] = last;
    return min;
}

/* copies the rows into one consecutively allocated block in their
 * given order, frees the original rows and lets rows point to the
 * copies; the returned block has to be freed instead of the rows */
static hm_t *copy_rows_to_block(
        hm_t **rows,
        const len_t nr
        )
{
    len_t i;
    uint64_t sz = 0;

    for (i = 0; i < nr; ++i) {
        sz += (uint64_t)rows[i][LENGTH] + OFFSET;
    }
    hm_t *block = (hm_t *)malloc(sz * sizeof(hm_t));
    sz = 0;
    for (i = 0; i < nr; ++i) {
        const uint64_t len = (uint64_t)rows[i][LENGTH] + OFFSET;
        memcpy(block + sz, rows[i], len * sizeof(hm_t));
        free(rows[i]);
        rows[i] = block + sz;
        sz += len;
    }
    return block;
}

/* number of hm_t of a chunk of reducer rows, see copy_rows_to_chunks() */
#define RR_CHUNK_SIZE   (1UL << 16)

/* like copy_rows_to_block(), but the rows are copied into several
 * consecutive blocks of about RR_CHUNK_SIZE entries (a longer row gets its
 * own), and the original rows of a chunk are freed before the next chunk
 * is allocated. The order of the rows keeps its locality while the copy only
 * needs the memory of one more chunk, not of all rows. The returned array
 * of blocks is NULL terminated, free it with free_row_chunks(). */
static hm_t **copy_rows_to_chunks(
        hm_t **rows,
        const len_t nr
        )
{
    len_t i, j;
    uint64_t tot = 0;

    for (i = 0; i < nr; ++i) {
        tot += (uint64_t)rows[i][LENGTH] + OFFSET;
    }
    hm_t **chunks = (hm_t **)calloc(tot / RR_CHUNK_SIZE + 3, sizeof(hm_t *));
    len_t nc = 0;
    i = 0;
    while (i < nr) {
        uint64_t sz = 0;
        j = i;
        while (j < nr && sz < RR_CHUNK_SIZE) {
            sz += (uint64_t)rows[j][LENGTH] + OFFSET;
            ++j;
        }
        hm_t *block = (hm_t *)malloc(sz * sizeof(hm_t));
        sz = 0;
        for (; i < j; ++i) {
            const uint64_t len = (uint64_t)rows[i][LENGTH] + OFFSET;
            memcpy(block + sz, rows[i], len * sizeof(hm_t));
            free(rows[i]);
            rows[i] = block + sz;
            sz += len;
        }
        chunks[nc++] = block;
    }
    return chunks;
}

static void free_row_chunks(
        hm_t **chunks
        )
{
    if (chunks != NULL) {
        for (len_t i = 0; chunks[i] != NULL; ++i) {
            free(chunks[i]);
        }
        free(chunks);
    }
}

/* returns the smallest column index of the row. Usually this is the
 * column of its lead term, but when reducing the final basis the lead
 * terms of the rows are no known pivots while terms of their tails may
 * be, these are left of the lead term in the matrix. */
static inline hm_t first_column(
        const hm_t * const row
        )
{
    const hm_t * const ds = row + OFFSET;
    hm_t c = ds[0];
    for (len_t i = 1; i < row[LENGTH]; ++i) {
        if (ds[i] < c) {
            c = ds[i];
        }
    }
    return c;
}

/* returns one block holding all reducer rows of mat, afterwards mat->rr
 * points to the rows in this block. With copy == 0 the rows are not copied
 * and NULL is returned (the caller frees them one by one): the copy needs
 * the memory of all reducer rows a second time while it is made, for
 * the large matrices of the sparse echelon form this is a considerable part
 * of the peak memory. */
static hm_t *reducer_rows_to_block_opt(
        mat_t *mat,
        const int copy
        )
{
    hm_t *block = mat->rrb;
    if (block != NULL) {
        mat->rrb = NULL;
        return block;
    }
    if (mat->rin) {
        /* the rows lie in the trace, see matrix_from_trace_cache() */
        return NULL;
    }
    if (!copy) {
        return NULL;
    }
    return copy_rows_to_block(mat->rr, mat->nru);
}

static hm_t *reducer_rows_to_block(
        mat_t *mat
        )
{
    return reducer_rows_to_block_opt(mat, 1);
}

/* allocates for each row to be reduced the array of bits marking the
 * reducer rows used in its reduction; only needed when learning a
 * trace. The arrays lie in one block, mat->rbb: zeroed memory of this
 * size comes in pages which are only touched where bits are set, so the
 * cost follows the reducer rows used, not the size of the matrix. */
static void allocate_reducer_bit_arrays(
        mat_t *mat
        )
{
    len_t i;

    const uint64_t len = mat->nru / 32 + ((mat->nru % 32) != 0);
    mat->rbal = mat->nrl;
    mat->rba  = (rba_t **)malloc((uint64_t)mat->rbal * sizeof(rba_t *));
    mat->rbb  = (rba_t *)calloc((uint64_t)mat->rbal * len + 1, sizeof(rba_t));
    if (mat->rba == NULL || mat->rbb == NULL) {
        fprintf(ERRSTREAM, "Not enough memory for the bit arrays of the reducers "
                "used when learning the trace: %u rows to be reduced, %u "
                "reducer rows, %llu bytes\n", (unsigned)mat->nrl,
                (unsigned)mat->nru,
                (unsigned long long)(((uint64_t)mat->rbal * len + 1) * sizeof(rba_t)));
        exit(1);
    }
    for (i = 0; i < mat->rbal; ++i) {
        mat->rba[i] = mat->rbb + (uint64_t)i * len;
    }
}

static void construct_trace(
        trace_t *trace,
        mat_t *mat,
        const bs_t * const bs
        )
{
    len_t i, j;
    len_t ctr = 0;

    const len_t ld  = trace->ltd;
    const len_t nru = mat->nru;
    const len_t nrl = mat->nrl;
    rba_t **rba     = mat->rba;

    /* check if there are any non zero new elements, otherwise we
     * do not need to do this matrix at all in the application steps. */
    i = 0;
    while (i < nrl && mat->tr[i] == NULL) {
        ++i;
    }
    if (i == nrl) {
        return;
    }

    /* non zero new elements exist */
    if (trace->ltd == trace->std) {
        trace->std  *=  2;
        trace->td   =   realloc(trace->td,
                (unsigned long)trace->std * sizeof(td_t));
        memset(trace->td+trace->std/2, 0,
                (unsigned long)trace->std/2 * sizeof(td_t));
    }

    const unsigned long lrba = nru / 32 + ((nru % 32) != 0);

    rba_t *reds = (rba_t *)calloc(lrba, sizeof(rba_t));

    for (i = 0; i < nrl; ++i) {
        if (mat->tr[i] != NULL) {
            rba[ctr]  = rba[i];
            ctr++;
        } else {
            /* the arrays lie in mat->rbb */
            rba[i]  = NULL;
        }
    }
    mat->rbal = ctr;
    mat->rba  = rba = realloc(rba, (unsigned long)mat->rbal * sizeof(rba_t *));

    const len_t ntr = ctr;

    /* construct rows to be reduced */
    trace->td[ld].tri  = realloc(trace->td[ld].tri,
            (unsigned long)ntr * 2 * sizeof(len_t));
    trace->td[ld].tld = 2 * ntr;

    ctr = 0;
    for (i = 0; i < nrl; ++i) {
        if (mat->tr[i] != NULL) {
            trace->td[ld].tri[ctr++]  = mat->tr[i][BINDEX];
            trace->td[ld].tri[ctr++]  = mat->tr[i][MULT];
            /* the row is a multiple of this basis element */
            trace->nterms += bs->hm[mat->tr[i][BINDEX]][LENGTH];
        }
    }
    /* get all needed reducers, the reduction of a row by a known pivot
     * costs one multiply-add per term of the pivot, the known pivot of
     * column i being mat->rr[i] */
    trace->td[ld].trw = realloc(trace->td[ld].trw,
            (unsigned long)(ntr + 1) * sizeof(uint64_t));
    for (i = 0; i < ntr; ++i) {
        uint64_t rw = 0;
        for (j = 0; j < lrba; ++j) {
            reds[j] |= rba[i][j];
            rba_t w = rba[i][j];
            while (w != 0) {
                rw += mat->rr[32*j + __builtin_ctz(w)][LENGTH];
                w &= w - 1;
            }
        }
        trace->td[ld].trw[i] = rw;
        trace->nmadd += rw;
    }

    /* construct rows to reduce with */
    trace->td[ld].rri  = realloc(trace->td[ld].rri,
            (unsigned long)nru * 2 * sizeof(len_t));
    trace->td[ld].rld = 2 * nru;

    ctr = 0;
    for (i = 0; i < nru; ++i) {
        if (reds[i/32] >> (i%32) & 1U) {
            trace->td[ld].rri[ctr++]  = mat->rr[i][BINDEX];
            trace->td[ld].rri[ctr++]  = mat->rr[i][MULT];
            trace->nterms += mat->rr[i][LENGTH];
        }
    }
    trace->td[ld].rri = realloc(trace->td[ld].rri,
            (unsigned long)ctr * sizeof(len_t));
    trace->td[ld].rld = ctr;
    const len_t nrr   = ctr;

    /* new length of rbas, useless reducers removed,
     * we only need nrr/2 since we do not store the
     * multipliers in rba */
    const unsigned long nlrba = nrr / 2 / 32 + (((nrr / 2) % 32) != 0);

    /* construct rba information */
    trace->td[ld].rba = realloc(trace->td[ld].rba,
            (unsigned long)ntr * sizeof(rba_t *));
    /* allocate memory     */
    for (i = 0; i < ntr; ++i) {
        trace->td[ld].rba[i]  = calloc(nlrba, sizeof(rba_t));
    }

    ctr = 0;
    /* write new rbas for tracer with useless reducers removed */
    for (i = 0; i < nru; ++i) {
        if (reds[i/32] >> (i%32) & 1U) {
            for (j = 0; j < ntr; ++j) {
                trace->td[ld].rba[j][ctr/32] |=
                    ((rba[j][i/32] >> i%32) & 1U) << ctr%32;
            }
            ctr++;
        }
    }
    free(reds);

    trace->td[ld].deg = mat->cd;
}

/* Only trace reducer rows for saturation steps to keep
 * multiplication of saturated elements more flexible. */
static void construct_saturation_trace(
        trace_t *trace,
        len_t pos,
        mat_t *mat
        )
{
    len_t i;
    len_t ctr = 0;

    const len_t ld  = pos;
    const len_t nru = mat->nru;


    /* construct rows to reduce with */
    trace->ts[ld].rri  = realloc(trace->ts[ld].rri,
            (unsigned long)nru * 2 * sizeof(len_t));
    trace->ts[ld].rld = 2 * nru;

    ctr = 0;
    for (i = 0; i < nru; ++i) {
        trace->ts[ld].rri[ctr++]  = mat->rr[i][BINDEX];
        trace->ts[ld].rri[ctr++]  = mat->rr[i][MULT];
    }
    trace->ts[ld].rld  = ctr;
}

static void add_lms_to_trace(
        trace_t *trace,
        const bs_t * const bs,
        const len_t np
        )
{
    len_t i;

    const len_t ld      = trace->ltd;
    trace->td[ld].nlms  = realloc(trace->td[ld].nlms,
            (unsigned long)np * sizeof(hm_t));

    uint64_t len = 0;
    for (i = 0; i < np; ++i) {
        trace->td[ld].nlms[i]  = bs->hm[bs->ld + i][OFFSET];
        len += bs->hm[bs->ld + i][LENGTH];
    }
    trace->td[ld].nlm = np;
    trace->nmadd_new += (uint64_t)np * len;
}

#if 0
static void add_minimal_lmh_to_trace(
        trace_t *trace,
        const bs_t * const bs
        )
{
    len_t i;

    const len_t ld    = trace->lts;
    const len_t lml   = bs->lml;
    /* trace->ts[ld].lmh = realloc(trace->ts[ld].lmh,
            (unsigned long)lml * sizeof(hm_t));

    for (i = 0; i < lml; ++i) {
        trace->ts[ld].lmh[i]  = bs->hm[bs->lmps[i]][OFFSET];
    } */
    trace->ts[ld].lml = lml;
}
#endif

/* 
 * static inline val_t compare_and_swap(
 *         long *ptr,
 *         long old,
 *         long new
 *         )
 * {
 *     val_t prev;
 *
 * #if 0
 *     __asm__ __volatile__(
 *             "lock; cmpxchgl %2, %1" : "=a"(prev),
 *             "+m"(*ptr) : "r"(new), "0"(old) : "memory");
 *     [> on which systems do we need "cmpxchgq" instead of "cmpxchgl" ? <]
 * #else
 *     __asm__ __volatile__(
 *             "lock; cmpxchgq %2, %1" : "=a"(prev),
 *             "+m"(*ptr) : "r"(new), "0"(old) : "memory");
 * #endif
 *     return prev;
 * } */
