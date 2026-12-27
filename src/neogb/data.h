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


#ifndef GB_DATA_H
#define GB_DATA_H

#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <gmp.h>
#include <string.h> /* for memset et al. */
#include <limits.h>
#include <math.h>
#include <flint/flint.h>

/* From FLINT 3.7 on, FLINT's dense linear algebra modulo word-size primes
 * (nmod_mat_inv, nmod_mat_mul) is faster than msolve's own on the dense
 * blocks of the matrices of an applied trace, whose pivot columns are
 * known, see LA_FF(known_pivots_dense_rref) in la_ff_common.c. With an
 * older FLINT, msolve keeps its own dense linear algebra there. */
#if __FLINT_RELEASE >= 30700
#define NEOGB_FLINT_DENSE_LA
#endif

/* check if OpenMP is available */
#ifdef _OPENMP
#include <omp.h>
#else
typedef int omp_int_t;
static inline omp_int_t omp_get_thread_num(void) { return 0;}
static inline omp_int_t omp_get_max_threads(void) { return 1;}
static inline omp_int_t omp_get_num_threads(void) { return 1;}
#endif

#define PARALLEL_HASHING 0
#define ORDER_COLUMNS 1
/* loop unrolling in sparse linear algebra:
 * we store the offset of the first elements not unrolled
 * in the second entry of the sparse row resp. sparse polynomial.
 * NOTE: if one changes UNROLL then also code needs to be changed:
 * the unrolled loops are hardcoded to 4 at the moment */
#define UNROLL  4
/* we store some more information in the row arrays,
 * real data starts at index OFFSET */
#define OFFSET  6           /* real data starts at OFFSET */
#define LENGTH  (OFFSET-1)  /* length of the row */
#define PRELOOP (OFFSET-2)  /* length of not unrolled loop part */
#define COEFFS  (OFFSET-3)  /* index of corresponding coefficient vector */
#define MULT    (OFFSET-4)  /* hash of multiplier (for tracing and saturation) */
#define BINDEX  (OFFSET-5)  /* basis index of element (for tracing) */
#define DEG     (OFFSET-6)  /* the first entry in each exponent vector
                             * stores the total degree of the polynomial */

/* there is a different prelude with meta data for signature based matrices */
#define SM_OFFSET  5            /* real data starts at SIGOFFSET for signature
                                 * based comptutations */
#define SM_LEN   (SM_OFFSET-1)  /* signature meta data length of polynomial */
#define SM_PRE   (SM_OFFSET-2)  /* signature meta data preloop of polynomial */
#define SM_CFS   (SM_OFFSET-3)  /* index of corresponding coefficient array */
#define SM_SIDX  (SM_OFFSET-4)  /* index of signautre */
#define SM_SMON  (SM_OFFSET-5)  /* hash value of signature monomial */

/* computational data */
typedef uint8_t cf8_t;   /* coefficient type finite field (8 bit) */
typedef uint16_t cf16_t; /* coefficient type finite field (16 bit) */
typedef uint32_t cf32_t; /* coefficient type finite field (32 bit) */
typedef uint64_t cf64_t; /* coefficient type finite field (64 bit, primes
                          * < 2^52) */
typedef uint32_t val_t;  /* core values like hashes */
typedef val_t hi_t;      /* index of hash table entries*/
typedef hi_t hm_t;       /* hashed monomials for polynomial entries */
typedef hm_t sm_t;       /* hashed monomial of signature */
typedef uint16_t si_t;   /* index of signature */
typedef uint64_t hl_t;   /* hash table length (maybe >= 2^32) */
/* like exponent hashes, etc. */
typedef uint32_t rba_t;  /* reducer binary array */
typedef uint32_t ind_t;  /* index in hash table structure */
typedef uint32_t sdm_t;  /* short divmask for faster divisibility checks */
typedef uint32_t len_t;  /* length type for different structures */
/* exponent type: 16 bits, or 32 bits if EXP32 is defined; EXP_LANES
 * exponents fill 128 bits */
#ifdef EXP32
typedef uint32_t exp_t;
#define EXP_LANES 4
#define EXP_MAX   INT32_MAX   /* degrees are also stored as deg_t */
#else
typedef uint16_t exp_t;
#define EXP_LANES 8
#define EXP_MAX   UINT16_MAX
#endif
typedef int32_t deg_t;   /* (total) degree of polynomial */
typedef len_t bi_t;      /* basis index of element */
typedef len_t bl_t;      /* basis load */
typedef len_t pl_t;      /* pair set load */

/* hash data structure */
typedef struct hd_t hd_t;
struct hd_t
{
    val_t val;
    sdm_t sdm;
    ind_t idx;
    deg_t deg;
};

/* 
 * Exponent vectors look the following for n variables:
 *
 * 1. If we use a non-block monomial order like DRL
 * [deg, exp_v1, ..., exp_vn]
 * -> length is n+1
 *
 * 2. If we use a block elimination order with two blocks
 * of k variables and n-k variables
 * [deg_b1, exp_v1, ..., exp_vk, deg_b2, exp_vk+1, ..., exp_vn]
 * -> length is n+2
 *
 *  In any of the above situations nv will be n.
 *  evl will be nv + 1 + (ebl != 0) where ebl is the number
 *  of variables in the first variable block + 1 (for the degree of
 *  this block) if we use an elimination block order, 0 otherwise.
 *  */

/* hash table data structure */
typedef struct ht_t ht_t;
struct ht_t
{
    exp_t **ev;   /* exponent vector */
    hd_t *hd;     /* hash data */
    hi_t *hmap;   /* hash map: an index of an entry is less than hsz, its
                   * slot holds the bits of its hash value above those of
                   * hsz-1 and the index, so that most other entries can
                   * be told apart without reading their hash data */
    len_t elo;    /* load of exponent vector before current step */
    hl_t eld;     /* load of exponent vector */
    hl_t esz;     /* size of exponent vector */
    hl_t hsz;     /* size of hash map, might be 2^32 */
    len_t ebl;    /* elimination block length:
                   * degree + #elimination variables,
                   * 0 if no elimination order */
    int32_t mo;   /* monomial ordering: 0=DRL, 1=LEX */
    int32_t boolean; /* 1 if the monomials are those of the Boolean ring,
                      * i.e. squarefree with x^2 = x, 0 otherwise */
    len_t nv;     /* number of variables */
    len_t evl;    /* real length of exponent vector,
                   * includes degree (or two degrees
                   * if an elimination order is used) */
    sdm_t *dm;    /* divisor map for divisibility checks */
    len_t *dv;    /* variables for divmask */
    len_t ndv;    /* number of variables for divmask */
    len_t bpv;    /* bits per variable in divmask */
    val_t *rn;    /* random numbers for hash generation */
    uint32_t rsd; /* seed for random number generator */
    uint64_t *bvm; /* Boolean ring: bit j of bvm[k] is set iff entry j of
                    * the exponent vector of monomial k is a nonzero
                    * variable entry, a cache of the monomials 0, ...,
                    * bvl-1, see update_boolean_masks() */
    hl_t bvl;     /* number of valid entries of bvm */
    hl_t bvsz;    /* size of bvm */
    ht_t *orig;   /* for a copy: the hash table it is a copy of, the copy
                   * is kept in orig->spare for reuse when it is freed */
    ht_t *spare;  /* list of freed copies of this hash table which are
                   * reused by copy_hash_table, linked via next */
    ht_t *next;   /* next copy in the list orig->spare */
    hi_t *cl;     /* if not NULL, the terms of the matrix rows generated
                   * in this table are its columns, cl holds the cld
                   * entries of the current matrix in the order they are
                   * met, their idx is nonzero, see add_matrix_columns() */
    hl_t cld;     /* load of cl */
    hl_t clsz;    /* size of cl */
};

/* S-pair types */
/* S-pair types, FIELD_PAIR is the pair of gen1 = gen2 with the field
 * equation x^2 + x of a variable x of its lead monomial in the Boolean
 * ring, its lcm is x times the lead monomial */
typedef enum {S_PAIR, GCD_PAIR, GEN_PAIR, FIELD_PAIR} spt_t;
typedef struct spair_t spair_t;
struct spair_t
{
    hi_t lcm;
    bi_t gen1;
    bi_t gen2;
    deg_t deg;
    spt_t type;
};

typedef struct ps_t ps_t;
struct ps_t
{
    len_t ld;
    len_t sz;
    spair_t *p;
};

/* signature criteria structure,
 * at the moment we only store the lead terms (i e. signatures) */
typedef struct crit_t crit_t;
struct crit_t
{
    sdm_t *sdm; // array of shot divisor mask of signature monomial
    hm_t *hm;   // array of hash value of the of the signature monomial
    len_t ld;   // load of the corresponding arrays
    len_t sz;   // allocated memory / size of the corresponding arrays
};

/* basis stuff */
typedef struct bs_t bs_t;
struct bs_t
{
    bl_t ld;        /* load of basis */
    bl_t sz;        /* size allocated for basis */
    bl_t lo;        /* load before current update */
    bl_t constant;  /* 1 if constant is found in basis */
    deg_t mltdeg;   /* maximal appearing degree in lead term in basis */
    bl_t *lmps;     /* position of non-redundant lead monomials in basis */
    sdm_t *lm;      /* non-redundant lead monomials as short divmask */
    bl_t lml;       /* number of lead monomials of non redundant
                       elements in basis */
    ht_t *ht;       /* hash table for basis elements */
    int8_t *red;    /* tracks redundancy of basis elements */
    int8_t ght;     /* 1 if ht is the hash table of the basis this one is
                       copied from, see copy_basis_mod_p() */
    int8_t hcp;     /* 1 if ht is a copy of that hash table: the entries
                       it had keep their positions */
    hm_t **hm;      /* hashed monomials representing exponents */
    sm_t *sm;       /* signatures for F5-style computations */
    si_t *si;       /* signatures index for F5-style computations */
    cf8_t **cf_8;   /* coefficients for finite fields (8 bit) */
    cf16_t **cf_16; /* coefficients for finite fields (16 bit) */
    cf32_t **cf_32; /* coefficients for finite fields (32 bit) */
    cf64_t **cf_64; /* coefficients for finite fields (64 bit) */
    mpz_t **cf_qq;  /* coefficients for rationals (always multiplied such that
                       the denominator is 1) */
};

/* matrix stuff */
typedef struct mat_t mat_t;
struct mat_t
{
    hm_t **tr;          /* rows to be reduced of the matrix, only column */
                        /* entries, coefficients are handled via linking */
                        /* to coefficient arrays */
    rba_t **rba;        /* bit array for each row to be reduced storing */
    rba_t *rbb;         /* the memory of the bit arrays in rba when learning,
                         * see allocate_reducer_bit_arrays() */
                        /* if a reducer row is used during reduction. */
                        /* Thus we can reconstruct the trace for the */
                        /* rows not reduced to zero easily by bitwise */
                        /* AND operations on these bit arrays. */
    hm_t **rr;          /* reducer rows of the matrix, only column */
                        /* entries, coefficients are handled via linking */
                        /* to coefficient arrays. */
    hm_t *rrb;          /* if not NULL, all reducer rows are stored in */
                        /* this one block */
    const hm_t *rcf;    /* if not NULL, the reducer rows are those of a
                         * matrix stored in the trace, they are not
                         * changed: rcf[i] is the coefficient index of the
                         * basis element of rr[i], see tc_t */
    int8_t rin;         /* 1 if the reducer rows lie in the trace, the
                         * matrix does not own them */
    cf8_t **cf_8;       /* coefficients for finite fields (8 bit) */
    cf16_t **cf_16;     /* coefficients for finite fields (16 bit) */
    cf16_t **dnp;       /* dense copies of new pivots, indexed as cf_16, only
                         * during the probabilistic reduction */
    cf32_t **cf_32;     /* coefficients for finite fields (32 bit) */
    cf64_t **cf_64;     /* coefficients for finite fields (64 bit) */
    mpz_t **cf_qq;      /* coefficients for rationals */
    mpz_t **cf_ab_qq;   /* coefficients for rationals */
    len_t sz;           /* number of rows allocated resp. size */
    len_t np;           /* number of new pivots */
    len_t nr;           /* number of rows set */
    len_t nc;           /* number of columns */
    len_t nru;          /* number of upper rows (in ABCD splicing) */
    len_t nrl;          /* number of lower rows (in ABCD splicing) */
    len_t ncl;          /* number of left columns (in ABCD splicing) */
    len_t ncr;          /* number of right columns (in ABCD splicing) */
    len_t rbal;         /* length of reducer binary array */
    deg_t cd;           /* current degree */
    double deadline;    /* the CPU time after which the linear algebra stops,
                         * 0 for none */
    int32_t work_stop;  /* 1 if the deadline is passed */
};

/* signature matrix stuff, stores information from previous and current step */
typedef struct smat_t smat_t;
struct smat_t
{
    hm_t **cr;     /* current matrix rows, hashes resp. columns */
    hm_t **pr;     /* previous matrix rows, hashes resp. columns */
    cf32_t **cc32; /* current matrix coefficients */
    cf32_t **pc32; /* previous matrix coefficients */
    deg_t cd;      /* current degree */
    len_t nlm;     /* number of new leading monomials for basis from */
                   /* current matrix */
    len_t csz;     /* number of rows memory is allocated */
                   /* for in current matrix */
    len_t cld;     /* number of rows stored in current matrix */
    len_t pld;     /* number of rows stored in previous matrix */
    len_t nc;      /* number of columns in current matrix */
    len_t nz;      /* number of zero reductions during linear algebra */
                   /* on current matrix */
};

/* tracer stuff */
typedef struct primes_t primes_t;
struct primes_t
{
    uint32_t *p;  /* array of primes */
    len_t old;    /* old load of array */
    len_t ld;     /* current load of array */
};

/* represents the trace data for one saturation step */
typedef struct ts_t ts_t;
struct ts_t
{
    len_t *rri;   /* reducer rows information in the format
                   * basis index1, multiplier1,
                   * basis index2, multiplier2,... */
    len_t *tri;   /* to be reduced rows information in the format */
                  /* basis index1, multiplier1,
                   * basis index2, multiplier2,... */
    len_t lml;    /* number of non-redundant elements in basis */
    deg_t deg;    /* minimal degree to start saturation process */
    len_t f4rd;   /* round of f4 */
    hm_t *nlms;   /* hashes of new leading monomials represented
                   * in basis hash table */
    len_t rld;    /* load of reducer rows information*/
    len_t tld;    /* load of to be reduced rows information*/
    len_t nlm;    /* number of new leading monomials in this step */
};

typedef struct td_t td_t;
struct td_t
{
    len_t *rri;   /* reducer rows information in the format */
                  /* basis index1, multiplier1,
                   * basis index2, multiplier2,... */
    len_t *tri;   /* to be reduced rows information in the format */
                  /* basis index1, multiplier1,
                   * basis index2, multiplier2,... */
    hm_t *nlms;   /* hashes of new leading monomials represented
                   * in basis hash table */
    rba_t **rba;  /* reducer binary array for each to be reduced row */
    uint64_t *trw; /* multiply-adds of the reduction of each row to be
                    * reduced by its known pivots, see construct_trace() */
    len_t ld0;    /* basis index of the first new element of the round */
    deg_t deg;    /* degree of elements in trace */
    len_t rld;    /* load of reducer rows information*/
    len_t tld;    /* load of to be reduced rows information*/
    len_t nlm;    /* number of new leading monomials in this step */
};

/* matrix of one round of the trace in column representation, stored
 * when the trace is applied for the first time. It can be reused for
 * all primes for which the basis elements used in this round have the
 * same supports, then generating the rows from the trace and converting
 * their hashes to columns is skipped. */
typedef struct tc_t tc_t;
struct tc_t
{
    uint8_t *rows;      /* rows, first the nru reducer rows, then the nrl
                         * to be reduced rows. If raw is 0 they are
                         * compressed: the header entries (LENGTH first)
                         * as varints, then the differences of consecutive
                         * column indices as zigzag encoded varints. If
                         * raw is 1 they are stored as they are. */
    unsigned long *ro;  /* start of each row in rows */
    int raw;            /* 1 if the rows are not compressed */
    hm_t *rcf;          /* if not NULL, the reducer rows are stored with
                         * the positions nrl + i of their coefficients in
                         * the matrix, as the linear algebra sets them,
                         * and rcf[i] holds the coefficient index of the
                         * basis element of the i-th one, so that the
                         * linear algebra reads them in place */
    exp_t *ev;    /* exponent vectors of the columns ncl,...,nc-1 */
    hi_t *hc;     /* if not NULL, the positions of the columns ncl,...,nc-1
                   * in the hash table of the input basis, which the
                   * applications of the trace share */
    hm_t *npc;    /* if not NULL, the columns of the new pivots of the
                   * round by increasing column, set by the first
                   * application of the trace with this matrix whose new
                   * elements have the lead terms of the trace, see
                   * record_new_pivot_columns(); always NULL without
                   * NEOGB_FLINT_DENSE_LA */
    len_t nru;    /* number of reducer rows */
    len_t nrl;    /* number of to be reduced rows */
    len_t ncl;    /* number of known pivot columns */
    len_t ncr;    /* number of other columns */
    uint32_t mlt[2]; /* the least times of the applications of the round
                      * in the passes of multi.c, in multiples of 1e-7 s,
                      * with the rows reduced one after the other (mlt[0])
                      * and by the dense elimination with the known pivots
                      * (mlt[1]), 0 if not measured yet, see
                      * ml_dense_choice(); updated atomically */
    uint8_t mlno;    /* 1 if the passes eliminate the round row by row
                      * only: its dense elimination would take too much
                      * room, see mld_too_large(); set atomically */
    uint32_t slt[2]; /* the least times of the eliminations of the dense
                      * block of the round in the applications at single
                      * primes, as mlt: by msolve's dense linear algebra
                      * (slt[0]) and by FLINT with the known pivots npc
                      * (slt[1]), see LA_FF(flint_dense_choice) */
};

/* possible trace levels */
typedef enum {NO_TRACER, LEARN_TRACER, APPLY_TRACER} tl_t;
typedef struct trace_t trace_t;
struct trace_t
{
    td_t *td;     /* array of trace data for each round of F4 */
    ts_t *ts;     /* array of trace data for each saturation step */
    len_t ltd;    /* load of trace data td */
    int8_t fin;   /* 1 if td[ltd] holds the final reduction of the basis,
                   * its rows to be reduced are the minimal basis
                   * elements, see reduce_final_basis() */
    len_t lts;    /* load of trace data ts */
    len_t std;    /* size allocated for trace data td */
    len_t sts;    /* size allocated for trace data ts */
    sdm_t *lm;    /* final minimal leading ideal represented as
                     short divisor masks */
    bl_t *lmps;   /* minimal basis geneator positions */
    hm_t *lmh;    /* minimal basis leading monomial hashes represented
                     in basis hash table */
    bl_t lml;     /* final number of lead monomials of non redundant
                     elements in basis */
    len_t *rd;    /* rounds in which saturation steps lead to
                   * non-trivial kernels */
    len_t rld;    /* load of rounds stored, i.e. how often do saturate */
    len_t rsz;    /* size of rounds stored */
    /* The following data is allocated when the learning phase is done,
     * the entries are set when applying the trace and are never changed
     * afterwards. The trace may be applied for several primes in
     * parallel, so the entries are published atomically. */
    tc_t **tc;    /* matrices of the rounds in column representation */
    unsigned long tcraw; /* bytes of the rows of the matrices of tc stored
                          * uncompressed */
    hm_t **bsp;   /* reference supports of basis elements used for tc in
                   * the format length, coefficient index, hashes */
    len_t bsz;    /* number of basis elements, i.e. size of bsp */
    hl_t tceld;   /* load of the basis hash table at the start of the
                   * application of the trace when tc was stored */
    len_t *mlf;   /* if not NULL, the basis elements whose coefficients
                   * the passes of multi.c free after each round of tc,
                   * see ml_last_uses(); set once all of tc is stored */
    /* work of one application of the trace, the same for all primes,
     * summed over its rounds when it is learned: the multiply-adds of the
     * reductions of the rows by the known pivots, the terms of the rows
     * of the matrices (rows to be reduced and reducers used), and an
     * estimate of the multiply-adds of the reductions of the new rows by
     * each other: the number of new elements of a round times their
     * total length */
    uint64_t nmadd;
    uint64_t nterms;
    uint64_t nmadd_new;
    int8_t ech;   /* 1 if the input generators are put in reduced row
                   * echelon form first */
    hm_t *glm;    /* their lead terms then, in the basis hash table */
    len_t gnlm;   /* their number */
    len_t *gperm; /* if not NULL, the input generators were sorted by
                   * decreasing lead terms when the trace was learned:
                   * the i-th one was the gperm[i]-th one before, see
                   * sort_input_generators() */
    void *sgr;    /* the record of a signature-based run, see sigf4.c */
};


/* meta data stuff */
/* rows kept between the rounds of F4: the row of the multiple of the basis
 * element bi by the monomial em, its terms are positions in the hash table
 * of the basis, which keeps them over the rounds, see symbolic_preprocessing() */
typedef struct
{
    uint32_t *slot;     /* hash map, entry index + 1 or 0 */
    uint64_t smask;     /* size of slot - 1 */
    uint64_t *key;
    hm_t **ids;         /* terms of the rows */
    len_t *bi;
    exp_t *em;          /* evl entries per row */
    uint64_t nr;        /* number of rows */
    uint64_t esz;       /* allocated rows */
    uint64_t bytes;     /* memory used by the terms */
    uint64_t hits;
    uint64_t tries;
    uint64_t wtries;    /* tries and hits at the last check of the hit rate */
    uint64_t whits;
    int off;            /* the hit rate is too low to keep rows */
    int nbad;           /* the windows of tries in a row with a low hit rate */
} rc_t;

/* The rows kept between the rounds of F4 pay off from about this
 * percentage of hits on: the hit rate is judged in windows of RC_WINDOW
 * tries, and the rows are given up after RC_BAD_WINDOWS windows in a row
 * below it. The tries of the first windows may all be new rows, while
 * the later rounds use most of them again. */
#define RC_WINDOW       100000
#define RC_MIN_PERCENT  45
#define RC_BAD_WINDOWS  2

/* The data of the relearning of a trace without the rows to be reduced
 * of the elements it does not need, see relearn_trace() in lifting-gb.c.
 * When the trace is applied at the prime of its learning, rec[r] != 0 for
 * the rounds r whose rows are recorded in the coordinates of their new
 * elements, see record_round(): ta[r] holds them by increasing lead
 * column, tcel[r][q] being the new element (offset in the round) of the
 * q-th lead column. When the trace is learned again, only the rows to be
 * reduced whose keys (see relearn_row_key()) are in keep are kept, and
 * the lead terms of the new elements are looked up in lms, see
 * relearn_check_lead_terms(). */
/* the most new elements of a round whose rows are recorded, see rl_t:
 * its matrix is inverted, see greedy_drop_rows() in f4.c */
#define RL_MAX_ROUND 6000
typedef struct rl_t rl_t;
struct rl_t
{
    const uint8_t *rec;
    uint32_t **ta;
    len_t **tcel;
    uint32_t *dm;         /* the rows of the current round reduced by the
                           * known pivots, ncr entries each, see
                           * record_round() */
    const uint64_t *keep; /* sorted keys of the rows to be reduced kept */
    len_t nkeep;
    len_t nin;            /* number of input elements */
    const uint64_t *lms;  /* lead terms of the elements of the first trace
                           * with their round and whether they are expected,
                           * sorted, see trace_dead_rows() */
    len_t nlms;
    uint8_t *seen;        /* seen[i] if the lead term lms[i] was given */
    uint8_t *badr;        /* rounds of the first trace whose unexpected lead
                           * terms were given */
    int64_t fnew;         /* the first round giving a lead term of no
                           * element of the first trace, times 2, plus 1 if
                           * no row was dropped before; -1 if none */
    uint64_t ndrop;       /* rows to be reduced dropped */
};

/* the key of the row m * g of a trace, g the basis element of index bi and
 * lead term lm: the index if g is one of the nin input elements, else the
 * lead term, which does not depend on the elements of the run before it,
 * see rl_t */
static inline uint64_t relearn_row_key(
        const len_t bi,
        const hm_t lm,
        const len_t nin,
        const hm_t m
        )
{
    const uint64_t g = bi < nin ? bi : (0x80000000u | (uint32_t)lm);
    return (g << 32) | (uint32_t)m;
}

typedef struct md_t md_t;
struct md_t
{
    /* trace data */
    trace_t *tr;
    tl_t trace_level;
    int32_t trace_rd;
    int32_t tc_state;   /* matrix of this round: 0 not related to tc,
                         * 1 taken from tc, 2 to be stored in tc */
    int32_t tcoff;      /* do not use tr->tc any more for this prime */
    int8_t *tcok;       /* agrees the support of a basis element with
                         * tr->bsp for this prime? 0: unknown, 1: yes,
                         * 2: no */

    /* hash table data */
    ht_t *ht;

    len_t np; /* new pivots */

    hi_t *hcm;
    ps_t *ps;
    /* over the integers: for the k-th new element of a round, the basis
     * indices of the rows of its matrix with its lead monomial are
     * zz_rbi[zz_roff[k]], ..., zz_rbi[zz_roff[k+1]-1] */
    len_t *zz_roff;
    bl_t *zz_rbi;

    double round_ctime;
    double select_ctime;
    double symbol_ctime;
    double la_ctime;
    double update_ctime;
    double convert_ctime;
    double f4_ctime;
    double reduce_gb_ctime;
    double tracer_ctime;
    double rht_ctime;
    double nf_ctime;
    double fglm_ctime;

    double round_rtime;
    double select_rtime;
    double symbol_rtime;
    double la_rtime;
    double update_rtime;
    double convert_rtime;
    double f4_rtime;
    double sig_f4_rtime;
    double reduce_gb_rtime;
    double tracer_rtime;
    double rht_rtime;
    double nf_rtime;
    double fglm_rtime;
    double learning_rtime;

    int64_t num_pairsred;
    int64_t num_gb_crit;
    int64_t num_syz_crit;
    int64_t num_rew_crit;
    int64_t num_redundant_old;
    int64_t num_redundant;
    int64_t num_rht;
    int64_t num_rowsred;
    int64_t num_zerored;
    int64_t num_gcdred; /* gcd steps in the linear algebra over ZZ */
    int64_t mat_max_nrows;
    int64_t mat_max_ncols;
    double  mat_max_density;

    int32_t ngens_input;
    int32_t ngens_invalid;
    int32_t ngens;
    int32_t init_bs_sz;
    int32_t nvars;
    int32_t mnsel;
    int32_t homogeneous;
    uint32_t gfc; /* global field characteristic */
    uint64_t fc;
    int32_t nev; /* number of elimination variables */
    int32_t elim_drl; /* for nev > 0, compute a DRL Groebner basis first and
                       * the elimination basis from it:
                       * 0 = never, 1 = always,
                       * 2 = if there are at least as many generators as
                       *     variables, i.e. the ideal may be 0-dimensional,
                       *     and more than one variable is eliminated */
    int32_t round_deg; /* 1: new basis elements get the degree of the
                        * F4 round (sugar degree) instead of the maximal
                        * degree of their terms, used when starting from a
                        * DRL Groebner basis for an elimination order */
    md_t *drl_md; /* meta data of the DRL Groebner basis computation */
    bs_t *drl_bs; /* input generators w.r.t. DRL for elim_drl */
    md_t *elim_md; /* meta data of the elimination Groebner basis
                    * computation from the DRL one, holds its tracer */
    bs_t *elim_bs; /* its input learnt with the first prime, for
                    * checking the input of the next primes */
    int32_t boolean; /* computation in the Boolean ring over GF(2) */
    int32_t mo; /* monomial ordering: 0=DRL, 1=LEX*/
    int32_t laopt;
    int32_t sig_f4;   /* 1 if the signature-based F4 is tried first */
    int32_t sig_legend; /* 1 if the legend of the rounds is printed already */
    /* splitting of a degree with many pairs over GF(2), see
     * select_spairs_by_minimal_degree(): the degree of the last split piece
     * (0 if there is none), the number of its pairs, and the degree closed
     * for further splitting */
    int32_t split_deg;
    int32_t split_sel;
    int32_t split_closed;
    int32_t split_pend;   /* the last round was a piece, its new elements
                           * are not read yet */
    int32_t split_cont;   /* the last piece asks for another one */
    uint64_t **sg_keep;   /* the S-pairs of the elements a signature-based
                           * run hands over which F4 still has to reduce:
                           * bit b of row a, b < a, see sg_keep_pairs() */
    len_t sg_nkeep;       /* number of rows of sg_keep */
    rl_t *rl;             /* NULL unless a trace is relearned, see rl_t */
    /* the CPU time after which the run stops with the error 5, 0 for none,
     * see core_f4() */
    double run_deadline;
    double round_base;    /* if > 0 a round may take at most this many
                           * seconds of CPU time or the double of the time of
                           * the run so far, see run_f4() */
    int32_t deadline_hit;
    /* over GF(2): an element is also redundant if the lead monomial of an
     * earlier new element divides its own, see insert_and_update_spairs() */
    int32_t crit_early;
    rc_t *rc;             /* rows kept between rounds, NULL if none */
    uint32_t *rdc_stamp;  /* per monomial of the basis hash table, the number of
                           * basis elements when its reducer was found, plus
                           * one, 0 if not found yet, see rdc_lookup() */
    len_t *rdc_red;       /* the basis element of the reducer plus one, 0 if the
                           * monomial has none */
    hl_t rdc_sz;          /* size of the two */
    /* variable masks of the lead monomials of the first vmn basis elements,
     * see insert_and_update_spairs() */
    uint64_t *vm;
    len_t vmn;
    /* the exponents of the variables of the same lead monomials in bytes,
     * padded to a multiple of 64 bytes, and their total degrees; NULL if
     * lev8_off: an exponent is too large or the order is not graded */
    uint8_t *lev8;
    deg_t *ltd;
    int lev8_off;
    /* if not NULL, F4 is guided by a known reduced Groebner basis: its
     * ngref lead terms are in gref, gcov marks the ones divisible by the
     * lead term of an element of the basis of F4 among the first gchk
     * ones, the S-pairs with the lcms in glcm (nglcm hashes, sorted) are
     * selected first, see select_spairs_by_minimal_degree() */
    hm_t *glcm;
    len_t nglcm;
    hm_t *gref;
    len_t ngref;
    int8_t *gcov;
    len_t gchk;
    int32_t init_hts;
    int32_t nthrds;
    int32_t reset_ht;
    int32_t current_rd;
    int32_t current_deg;
    deg_t max_gb_degree;
    uint64_t max_bht_size;
    uint64_t max_sht_size;
    uint64_t max_uht_size;
    int64_t nterms_basis;
    int64_t mat_nterms; /* nonzero terms of all F4 matrices */
    int64_t max_mat_nterms; /* nonzero terms of the largest F4 matrix */
    int32_t size_basis;
    int32_t ff_bits;
    int32_t nf;
    int32_t f4_qq_round;
    int32_t share_ht; /* 1 if the applications of a trace work on the hash
                       * table of the input basis, one after the other */
    volatile double *deadline; /* if not NULL and deadline[0] > 0, an
                                * application of a trace stops with an
                                * error before a round after the time
                                * deadline[0], see realtime(), unless
                                * its remaining time is estimated below
                                * deadline[1], see apply_given_up() */
    int32_t zz; /* 1 for strong Groebner bases over the integers */
    int32_t zz_unit; /* 1 if the computation modulo a prime has to be the image
                        of an integer computation, i.e. all new pivots must
                        have lead coefficients +-1 */
    int32_t zz_nonunit; /* set if a lead coefficient other than +-1 occurred */
    int32_t zz_rd; /* number of F4 rounds done before zz_nonunit was set */
    int32_t zz_max_rd; /* if > 0, F4 stops after this number of rounds */
    int32_t use_signatures; /* module monomial ordering:
                               0 = off,
                               1=SCHREYER,
                               2=POT,
                               3=DPOT */
    int32_t reduce_gb;
    int32_t in_final_reduction_step;
    deg_t min_deg_in_first_deg_fall;

    uint32_t prime_start;
    int32_t nprimes;

    int32_t info_level;
    int32_t gen_pbm_file;

    double trace_nr_mult;
    double trace_nr_add;
    uint64_t  trace_nr_red;
    double application_nr_mult;
    double application_nr_add;
    uint64_t application_nr_red;

    int32_t print_gb;
    int32_t truncate_lifting;
    /* over QQ with an elimination order: if nonzero, the full basis is
     * lifted, otherwise only the basis of the elimination ideal */
    int32_t elim_full_basis;

    /* for f4sat */
    uint32_t new_multipliers;
    uint32_t nr_kernel_elts;
};

/* functions */
/* extern bs_t *initialize_basis(
 *         const int32_t ngens
 *         ); */
/* 1 if the signature-based F4 is tried first, see sigf4.c */
/* the default of neogb_sig_f4, see data.c */
#define SIG_F4_DEFAULT -2
extern int32_t neogb_sig_f4;

extern void normalize_initial_basis(
        bs_t *bs,
        const uint64_t fc
        );

extern int initial_input_cmp(
        const void *a,
        const void *b,
        void *ht
        );

extern int initial_gens_cmp(
        const void *a,
        const void *b,
        void *ht
        );

extern int monomial_cmp(
        const hi_t a,
        const hi_t b,
        const ht_t *ht
        );

extern int spair_cmp(
        const void *a,
        const void *b,
        void *htp
        );

extern int hcm_cmp(
        const void *a,
        const void *b,
        void *htp
        );

/* linear algebra routines */
extern void sba_linear_algebra(
        smat_t *smat,
        crit_t *syz,
        md_t *st,
        const ht_t * const ht
        );

extern void exact_linear_algebra(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        );

extern void linear_algebra(
        mat_t *mat,
        const bs_t * const tbr,
        const bs_t * const bs,
        md_t *st
        );

extern int application_linear_algebra(
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        );

extern void trace_linear_algebra(
        trace_t *trace,
        mat_t *mat,
        const bs_t * const bs,
        md_t *st
        );

extern void  interreduce_matrix_rows(
        mat_t *mat,
        bs_t *bs,
        md_t *st,
        int free_basis
        );

extern hm_t *sba_reduce_dense_row_by_known_pivots_sparse_ff_32(
        int64_t *dr,
        smat_t *smat,
        hm_t *const *pivs,
        const hi_t dpiv,    /* pivot of dense row at the beginning */
        const hm_t sm,      /* signature monomial of row reduced */
        const len_t si,     /* signature index of row reduced */
        const len_t ri,     /* index of row in matrix */
        md_t *st
        );

extern hm_t *reduce_dense_row_by_known_pivots_sparse_ff_32(
        int64_t *dr,
        mat_t *mat,
        const bs_t * const bs,
        hm_t *const *pivs,
        const hi_t dpiv,
        const hm_t tmp_pos,
        const len_t mh,     /* multiplier hash for tracing */
        const len_t bi,     /* basis index of generating element */
        const len_t tr,     /* trace data? */
        md_t *st
        );

extern hm_t *trace_reduce_dense_row_by_known_pivots_sparse_ff_32(
        rba_t *rba,
        int64_t *dr,
        mat_t *mat,
        const bs_t * const bs,
        hm_t *const *pivs,
        const hi_t dpiv,
        const hm_t tmp_pos,
        const len_t mh,
        const len_t bi,
        md_t *st
        );

extern cf32_t *reduce_dense_row_by_all_pivots_ff_32(
        int64_t *dr,
        mat_t *mat,
        const bs_t * const bs,
        len_t *pc,
        hm_t *const *pivs,
        cf32_t *const *dpivs,
        const uint32_t fc
        );

extern cf32_t *reduce_dense_row_by_dense_new_pivots_ff_32(
        int64_t *dr,
        len_t *pc,
        cf32_t * const * const pivs,
        const len_t ncr,
        const uint32_t fc
        );

/* the field characteristic fc = 16 resp. 256 stands for the binary
 * extension fields GF(16) resp. GF(256), see gf2_ext.c */
static inline int is_gf2_ext(
        const uint64_t fc
        )
{
    return fc == 16 || fc == 256;
}

#endif
