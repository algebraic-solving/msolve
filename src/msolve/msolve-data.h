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
 * Vincent Neiger
 * Mohab Safey El Din */

#ifndef MSOLVE_DATA_H
#define MSOLVE_DATA_H

#include "../neogb/data.h"
#include<flint/fmpz.h>
#include<flint/fmpq.h>
#include <string.h>
#include <inttypes.h>
#include <getopt.h>
#include <ctype.h>
#include "../neogb/libneogb.h"

#include <flint/nmod_poly.h>
#define MODP(a,b)                               \
	(a) % (b)

/* the images modulo primes are combined by CRT with the arithmetic of
   FLINT, which takes primes of at most FLINT_BITS bits: primes of more
   than 31 bits (the wide primes of lifting-gb-sig.c, the primes of 52
   bits of lifting-gb.c) are only used with 64-bit limbs */
#define MSOLVE_WIDE_PRIMES (FLINT_BITS == 64)


#ifdef __cplusplus
extern "C" {
#endif

typedef struct
{
  mpz_t numer;
  long k;
  unsigned int isexact;
  int sign_left;
} interval;

/* statistics of real_roots */
typedef struct {
  double isolation, refinement; /* elapsed times */
  double descartes, shifts;     /* elapsed times of the isolation in Descartes'
                                   rule of signs and in Taylor shifts */
  unsigned long nodes, transl, half_splits, skipped;
} usolve_stats_t;

typedef len_t nelts_t;
typedef int32_t nvars_t;
typedef int64_t bits_t;



/* states of the search for a separating element, see data_gens_ff_t */
#define SEP_NONE 0
#define SEP_FAILED 1
#define SEP_VAR 2
#define SEP_FORM 3
#define SEP_APPLIED 4

typedef struct{
  deg_t length;
  deg_t alloc;
  mpz_t *coeffs;
} mpz_upoly_struct;

typedef mpz_upoly_struct mpz_upoly_t[1];

typedef struct{
  nvars_t nvars;
  deg_t nsols;
  len_t dquot;
  deg_t dim;
  mpz_upoly_t elim;
  mpz_upoly_t denom;
  mpz_upoly_t *coords;
  mpz_t *cfs;
} mpz_param_struct;
typedef mpz_param_struct mpz_param_t[1];

typedef struct{
  len_t nb;
  mpz_param_t *params;
} mpz_param_array_struct;
typedef mpz_param_array_struct mpz_param_array_t[1];

typedef struct{
  nvars_t nvars;
  /* number of eliminated variables which are dropped from the output
   * (characteristic 0 only) */
  nvars_t elim;
  /* over QQ with an elimination order: if nonzero, the full basis is
   * computed, otherwise only the basis of the elimination ideal */
  int32_t elim_full_basis;
  int32_t ngens;
  int32_t nterms;
  int64_t field_char;
  /* counts change of variable orders:
   * x1 <-> xn
   * x1 <-> xn-1
   * ...
   * for situation when staircase is not generic enough */
  int32_t change_var_order;
  /* base coefficient for linear form
   * sum(i^k*x[k]) k = 1, ..., nvars
   * It is zero if no linear form is active, otherwise != zero. */
  int32_t linear_form_base_coef;
  /* set to 1 if a linear form is chosen randomly */
  int32_t rand_linear;
  /* set to 1 for strong Groebner bases over the integers */
  int32_t zz;
  int32_t *random_linear_form;
  /* separating element found from the multiplication matrices modulo
   * a prime, see separating.c: SEP_NONE (not searched yet), SEP_FAILED,
   * SEP_VAR (variable sep_var), SEP_FORM (linear form with coefficients
   * sep_form) or SEP_APPLIED */
  int32_t sep_status;
  int32_t sep_var;
  int32_t *sep_form;
  /* nonzero terms of all F4 matrices modulo the first prime, with the
   * separating linear form and for the original system */
  int64_t sep_matnterms;
  int64_t sep_matnterms_ori;
  /* number of distinct solutions modulo the prime of the search: degree of
   * the squarefree part of the minimal polynomial of a random linear form */
  int32_t sep_nsols;
  /* parametrizations of the components of the solution set lifted
   * separately (see splitting.c), and whether the parametrization of the
   * whole solution set is built from them */
  mpz_param_array_struct split_params;
  int32_t split_global;
  /* search for a separating element on the Groebner basis when the last
   * variable is not separating (1, default) or not (0); route of the
   * multi-modular steps with a separating linear form (see
   * SEP_DENSE_RATIO in msolve.c): 0 chosen, 1 never through the
   * multiplication matrix of the original system, 2 always; splitting of
   * the solutions along equalities of coordinates (see splitting.c): 0
   * chosen, 1 never, 2 whenever there are several components */
  int32_t sep_search;
  int32_t sep_dense;
  int32_t split_mode;
  /* lifting of the parametrization over the rationals: 0 chooses between
   * the p-adic lifting (see hensel.c) and the multi-modular one, 1 enforces
   * the multi-modular lifting and 2 the p-adic lifting */
  int32_t lifting;
  /* options of the p-adic lifting: precision p^N per prime (0: chosen by
   * the cost model), factor on the cost of a modular run in the cost model
   * (1 by default) and memory limit in megabytes (0: computed) */
  int32_t hensel_prec;
  double hensel_cost_scale;
  double hensel_memory;
  /* bitsize of the primes of the multi-modular computation of Groebner
   * bases over the rationals (-g 2): 31 or 52, 0 for the default of the
   * build (see GB_PRIME_BITS_DEFAULT in lifting-gb.c) */
  int32_t gb_prime_bits;
  /* number of threads applying the tracer to each prime in the
   * multi-modular computation of Groebner bases over the rationals
   * (-g 2), the -t threads being shared by -t / gb_local_threads primes
   * computed in parallel (0 or 1: one thread per prime) */
  int32_t gb_local_threads;
  char **vnames;
  int32_t *lens;
  int32_t *exps;
  int32_t *cfs;    /* int32_t coeffs */
  mpz_t **mpz_cfs; /* mpz_t coeffs */
  int64_t *cfs_64; /* int64_t coeffs for field characteristics >= 2^31 */
  int32_t boolean; /* 1 for the Boolean ring over GF(2), i.e. x^2 = x */
  int32_t boolean_zeros; /* 1 for computing the Groebner basis in the
                          * Boolean ring via the common zeros, see
                          * boolean-zeros.c */
  int32_t lex;     /* 1 for LEX instead of DRL, only with boolean_zeros */
  /* if not NULL, the lex Gb (-x) is stored there instead of being
   * printed, see export_lex_groebner */
  struct lexgb_res_s *lexgb_res;
  int32_t elim_drl; /* DRL Groebner basis first for elimination orders,
                     * see md_t in neogb/data.h */
  /* number of generators at the end of the input file which come after
   * the last generator left out because all its coefficients vanish
   * modulo the field characteristic, all generators if none was left
   * out, see get_coeffs_and_exponents_ff32() in iofiles.c */
  int32_t ngens_last_kept;
} data_gens_ff_t;

typedef uint32_t szmat_t;

typedef uint32_t CF_t;
typedef uint64_t CF_l_t;
typedef uint32_t mod_t;
typedef int32_t nvars_t;
/* typedef __uint128_t CF_L_t; */

/**

M:=Matrix([[0, 1, 0, 0, 0],[ 0, 0, 0, 1, 0],[1, 2, 4, 5, 6],[0, 0, 0, 0, 1],[7, 8, 1, 9, 4]]);

   Une matrice de la forme

   0 1 0 0 0
   0 0 0 1 0
   1 2 4 5 6
   0 0 0 0 1
   7 8 1 9 4

   est code de la forme
   ncols  = 5
   nrows = 2
   dense_mat -> 1 2 4 5 6 7 8 1 9
   triv_idx -> 0 1 3 (lgr donnee par ncols-nrows)
   triv_pos -> 1 3 4
   dense_idx -> 2 4 (lgr donnee par nrows)
 **/

typedef struct{
  CF_t charac;
  szmat_t ncols; //dimension du quotient
  szmat_t nrows; //nbre de lignes non triviales
  szmat_t nnfs; //number of required normal forms
  CF_t *dense_mat; // matrice nrows lignes et ncols colonnes (elements donnes par lignes)
  szmat_t *triv_idx; //tableau d'indices des lignes ne contenant que des 0 et un 1
  szmat_t *triv_pos; //position des 1
  szmat_t *dense_idx; //position des lignes non triviales (qui constituent donc
                      //dense_mat)
  szmat_t *dst; //pour la gestion des lignes "denses" mais avec un bloc de zero a la fin
  double totaldensity;
  double freepartdensity;
  double nonfreepartdensity;
} sp_matfglm_t;

/**
   Multiplication matrices for all the variables sharing one dense array

   Let B = (b_0, ..., b_{D-1}) be the staircase (lmb, increasing DRL order), and
   let N be the nnfs x D matrix whose row r is NF(m_r), where the m_r range
   over the border monomials {x_i b_k}

   The matrix T_i (whose row k contains the coordinates of NF(x_i b_k) in B)
   is a row selection from the stacked matrix [Id_D ; N]:
   rowsel[i*D + k] = s, where
   s < D : trivial row, NF(x_i b_k) = b_s;
   s >= D : dense row number s - D in dense_mat.
   A given border monomial reached by several (i, k) pairs is stored only once.

   is_lm[r] indicates whether m_r is a leading monomial of the basis (in which
   case the row is read directly from the basis
   or whether its normal form was computed by core_nf
 **/
typedef struct{
  CF_t charac;
  int32_t nvars;
  szmat_t ncols;      // dimension of the quotient
  szmat_t nnfs;       // number of rows in dense_mat
  szmat_t nlms;       // number of which are read from the Gb
  szmat_t one;        // index of 1 in the basis, should be 0
  CF_t *dense_mat;    // nnfs * ncols, allocated with posix_memalign
  szmat_t *rowsel;    // nvars * ncols
  int32_t *border;    // nnfs * nvars monomials on the border
  char *is_lm;        // nnfs
  int nthreads;       // number of threads for FGLM, for the future over QQ
  char *have_row;     // nnfs: computed dense rows (NULL: all of them)
  double nf_rtime;    // elapsed time in the normal forms (mm_compute_nf_rows)
  CF_t *tn_t;         // dense rows of T_n transposed, D x tn_nd (NULL: unused)
  szmat_t tn_nd;      // number of dense rows of T_n
  szmat_t *tn_rows;   // tn_nd: the indices k of the dense rows of T_n
} sp_multimatfglm_t;

/* Reduced lex Gb by FGLM (monic polynomials)
   in decreasing leading monomials */
typedef struct{
  CF_t charac;
  int32_t nvars;
  int32_t ngens;
  int32_t nterms;     // sum of lens
  int32_t *lens;      // ngens
  int32_t *exps;      // (sum of lens) * nvars
  CF_t *cfs;
} fglm_gb_t;

/* Lex Gb kept for export_lex_groebner: dim is -2 (nothing stored), 0 (gb
 * set, the unit ideal included) or 1 (positive dimension, gb NULL); over Q
 * the integer coefficients are in cfs_qq (gb->nterms of them) */
typedef struct lexgb_res_s{
  int32_t dim;
  fglm_gb_t *gb;
  mpz_t *cfs_qq;
} lexgb_res_t;

/* Result of the greedy phase of FGLM (fglm_classic_learn): the staircase
   S = (s_0 < ... < s_{D-1}) of the lex Gb and its leading monomials
   g_0 < g_1 < ...; the tail of the j-th polynomial lives in
   s_0, ..., s_{g_ntail[j]-1} (all the elements of S smaller than g_j) */
typedef struct{
  int32_t nvars;
  szmat_t D;          // dimension of the quotient
  int32_t *S;         // D * nvars
  int32_t ngens;
  int32_t *g_lm;      // ngens * nvars
  szmat_t *g_ntail;   // ngens
  uint64_t ncoeffs;   // sum of the g_ntail
  uint64_t nterms;    // number of nonzero coefficients
  uint64_t *npols;
} fglm_lex_staircase_t;

/* Trace of FGLM over Q, recorded on a first prime and replayed on the next
   ones.
   Matrices: structure of the border; lm_of[r] is the index in the Gb of the
   element whose lm is the border monomial r, the other border monomials
   (exps_nf) are reduced by core_nf into the rows row_nf.
   FGLM: staircase and leading monomials, each described by its parent:
   s_t = x_{s_var[t]} s_{s_parent[t]}, with s_parent[0] = UINT32_MAX (s_0 = 1),
   and g_j = x_{g_var[j]} s_{g_parent[j]} */
typedef struct{
  int32_t nvars;
  szmat_t D;
  szmat_t nnfs;       // number of border monomials
  szmat_t *rowsel;    // nvars * D
  char *is_lm;        // nnfs
  long *lm_of;        // nnfs
  int32_t nnf;        // number of normal forms computed by core_nf
  int32_t *exps_nf;   // nnf * nvars
  szmat_t *row_nf;    // nnf
  char *have_row;     // nnfs: dense rows computed on the first prime
  fglm_lex_staircase_t lex;
  szmat_t *s_parent;  // D
  int32_t *s_var;     // D
  szmat_t *g_parent;  // lex.ngens
  int32_t *g_var;     // lex.ngens
} fglm_trace_t;

#ifndef ALIGNED32
#define ALIGNED32 __attribute__((aligned(32)))
#endif
typedef struct{
  CF_t *vecinit ALIGNED32; /* init vector used in Wiedemann's implementation */
  CF_t *vecmult ALIGNED32; /* vector used to store the multiplication of the
                            * dense part of the multiplication matrix with a
                            * vector in Wiedemann */
  CF_t *vvec ALIGNED32; /* stores the result of matrix vector product in Wiedemann */
  CF_t *res ALIGNED32; /* array storing the term sequences needed after Wiedemann */
  mp_limb_t *pts;
} fglm_data_t;


typedef struct{
  nmod_berlekamp_massey_t BMS;
  nmod_poly_t Z1;
  nmod_poly_t Z2;
  nmod_poly_t rZ1;
  nmod_poly_t rZ2;
  nmod_poly_t A;
  nmod_poly_t B;
  nmod_poly_t V;
  nmod_poly_t param;
  nmod_poly_factor_t sqf;
} fglm_bms_data_t;

typedef struct{
  CF_t charac;
  szmat_t ncols; //dimension du sev du quotient
  szmat_t nrows; //nbre de lignes non triviales
  szmat_t nzero; //nbre de lignes nulles
  CF_t *dense_mat; // matrice nrows lignes et ncols colonnes (elements donnes par lignes)
  szmat_t *triv_idx; //tableau d'indices des lignes ne contenant que des 0 et un 1
  szmat_t *triv_pos; //position des 1
  szmat_t *dense_idx; //position des lignes non triviales (qui constituent donc
                      //dense_mat)
  szmat_t *zero_idx; //tableau d'indices des lignes ne contenant que des 0
  szmat_t *dst; //pour la gestion des lignes "denses" mais avec un bloc de zero a la fin
} sp_matfglmcol_t;

typedef struct{
  mp_limb_t charac;
  nvars_t nvars;
  nmod_poly_t elim;
  nmod_poly_t denom;
  nmod_poly_t *coords;
  szmat_t degelimpol;
  szmat_t degsqfrelimpol;
} param_t;


typedef struct{
  mpz_t r0;
  mpz_t r1;
  mpz_t t0;
  mpz_t t1;
  mpz_t q;
  mpz_t tmp;
  mpz_t N;
  mpz_t D;
} rrec_data_struct_t;

typedef rrec_data_struct_t rrec_data_t[1];




typedef struct{
  uint32_t trace_idx;
  uint32_t det_idx;
  mpz_t trace_crt;
  mpz_t det_crt;
  mpz_t trace_num;
  mpz_t trace_den;
  mpz_t det_num;
  mpz_t det_den;
  mpz_t tmp;
  int16_t done_trace;
  int16_t done_det;
  int16_t check_trace;
  int16_t check_det;

  int lift_matrix;
  uint32_t nlins; /*number of linear forms to lift */
  int32_t nv; /* number of variables for linear forms */
  uint32_t lin_lifted; /* tells if linear forms are lifted */
  mpz_t *mpq_linear_forms;
  mpz_t *crt_linear_forms;
  mpz_t *mpz_linear_forms;

  uint32_t nrows; /* number of non trivial rows in matrix multiplication */
  uint32_t ncols; /* number of non trivial columns in matrix multiplication */
  szmat_t *triv_idx;
  szmat_t *triv_pos;
  szmat_t *dense_idx;

  uint32_t nlifted; /* number of rows whose witness coefficients could be lifted */
  uint32_t w_checked; /* number of rows whose witness coefficients is checked */
  uint64_t *matmul_indices; /* indices per row of matrix multiplication used
                              for lifting (witness coefficient); given index is the one of
                              the dense matrix format */
  mpz_t *matmul_wcrt; /* crt for witness coefficients */
  mpz_t *matmul_wqq; /* stores reconstruction */
  int32_t mat_alloc; /* number of matrices that can be stored */
  int32_t *modular_matrices; /*array to modular matrices */
  int16_t *done_coeffs; /* indicates coefficients which have been lifted */
  int16_t *check_coeffs; /* indicates coefficients which have been checked */
  int32_t num_mat; /*number of modular matrices stored */

  mp_limb_t *primes;
  int32_t num_primes;
  mp_limb_t *residues;
  fmpz_comb_t comb;
  fmpz_comb_temp_t comb_temp;
  int32_t mat_lifted; /* -1: lifting given up (see check_lifted_data) */
  int32_t f4_batch; /* current primes ran F4 */

  mpz_t *mat_denoms;
  mpz_t *dense_mat;

} trace_det_fglm_mat_struct;
typedef trace_det_fglm_mat_struct trace_det_fglm_mat_t[1];

typedef struct{
  mpz_t val_up;
  mpz_t val_do;
  deg_t k_up;
  deg_t k_do;
  unsigned int isexact;
} coord_struct;
typedef coord_struct coord_t[1];

typedef struct{
  nvars_t nvars;
  coord_t *coords;
} real_point_struct;
typedef real_point_struct real_point_t[1];

typedef struct{
  char *in_file;
  char *out_file;
  char *verb_file;
  /* elapsed and cpu time spent writing the output (solutions, Groebner
   * bases, normal forms), see output_timer_stop() */
  double output_rtime;
  double output_ctime;
} files_gb;

/* data structure for tracing algorithms */
typedef struct{
  primes_t *lp; /* array of lucky primes, usually of size st->nthrds */
  int *bad_primes;
  trace_t **btrace;

  int32_t *num_gb; /* array storing lengths of computed GBs */
  int32_t **leadmons_ori; /* original leading monomials (from learning) */
  int32_t **leadmons_current; /* leading monomials (from tracing) */

  int32_t *mgb; /* array which stores one monomial */

  mpz_t mod_p;
  mpz_t prod_p;
} msolvetrace_data_struct;
typedef msolvetrace_data_struct mstrace_t[1];

typedef struct{
  int dim;
  int64_t dquot;
  int32_t ht_size; /* initial_hts */
  int32_t nr_threads;
  int32_t max_nr_pairs;
  int32_t elim_block_len;
  int32_t reset_ht;
  int32_t la_option;
  int32_t use_signatures;
  int32_t info_level;
  int32_t print_gb;
  int32_t truncate_lifting;
  int32_t pbm_file;
  int32_t lift_matrix; /* -L: -g 3 over Q also lifts the multiplication
                          matrices (then no F4 on the next primes) */
  files_gb *files;
} msolveflags_struct;
typedef msolveflags_struct msflags_t[1];
#ifdef __cplusplus
}
#endif

#endif
