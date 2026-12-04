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

#if HAVE_CONFIG_H
#include "config.h"
#endif
/* fglm has no x86-64-v4-ifma variant, see ../msolve/simd_dispatch.h */
#define MSOLVE_SIMD_NO_V4IFMA_VARIANT
#include "../msolve/simd_dispatch.h"

#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include<stdint.h>
#include<time.h>
/* for timing functions */
#include "../neogb/tools.h"
#include "../msolve/streams.h"

#ifdef _OPENMP
#include<omp.h>
#elif defined MSOLVE_SIMD_VARIANT
/* defined by the baseline translation unit */
double omp_get_wtime(void);
#else
double omp_get_wtime(void) { return realtime();}
#endif

#define MIN(x, y) ((x) > (y) ? (y) : (x))

#define DEBUGFGLM 0
//#define BLOCKWIED 0

#include <flint/fmpz.h>
#include <flint/nmod_poly.h>

#include "../msolve/msolve-data.h"
#include "libfglm.h"
#include "data_fglm.c"
#include "linalg-fglm.c"
#include "matrix-mult.c"
#include "berlekamp_massey.c"

#ifdef BLOCKWIED
#include <flint/nmod_mat.h>
#include <flint/nmod_poly_mat.h>
#include <flint/fmpz_mat.h>
#include "../upolmat/nmod_mat_extra.h"
#include "../upolmat/nmod_mat_left_nullspace.c"
#include "../upolmat/nmod_mat_permute_rows.c"
#include "../upolmat/nmod_mat_poly.h"
#include "../upolmat/nmod_mat_poly_mem.c"
#include "../upolmat/nmod_mat_poly_set_from.c"
#include "../upolmat/nmod_mat_poly_arith.c"
#include "../upolmat/nmod_mat_poly_mbasis.c"
#include "../upolmat/nmod_mat_poly_shift.c"
#include "../upolmat/nmod_poly_mat_utils.h"
#include "../upolmat/nmod_poly_mat_utils.c"
#include "../upolmat/nmod_poly_mat_pmbasis.h"
#include "../upolmat/nmod_poly_mat_pmbasis.c"
#endif

#include "aligned_alloc.h"

void print_fglm_data(
        FILE *file,
        const md_t * const st,
        sp_matfglm_t *matrix,
        param_t *param,
        const int print_degsqfr,
        const uint64_t ngens,
        const uint64_t nterms
                     )
{
  if (st->info_level > 0) {
    fprintf(file, "\n---------------- TIMINGS ----------------\n");
    fprintf(file, "overall(elapsed) %11.2f sec\n", st->fglm_rtime);
    fprintf(file, "overall(cpu) %15.2f sec\n", st->fglm_ctime);
    fprintf(file, "-----------------------------------------\n");
    fprintf(file, "\n---------- COMPUTATIONAL DATA -----------\n");
    fprintf(file, "degree of ideal    %16lu\n", (unsigned long)matrix->ncols);
    fprintf(file, "#dense rows        %16lu\n", (unsigned long)matrix->nrows);
    fprintf(file, "#normal forms      %16lu\n", (unsigned long)matrix->nnfs);
    fprintf(file, "total density                   %5.1f%%\n", 100*matrix->totaldensity);
    fprintf(file, "density of the free part        %5.1f%%\n", 100*matrix->freepartdensity);
    if(matrix->nnfs){
      fprintf(file, "density of the nonfree part     %5.1f%%\n", 100*matrix->nonfreepartdensity);
    }
    fprintf(file, "deg. elim. pol.    %16lu\n", (unsigned long)param->degelimpol);
    if(print_degsqfr) {
      fprintf(file, "deg. sqfr. elim. pol. %13lu\n", (unsigned long)param->degsqfrelimpol);
    }
    if(ngens) {
      fprintf(file, "size of basis      %16lu\n", (unsigned long)ngens);
      fprintf(file, "#terms in basis    %16lu\n", (unsigned long)nterms);
    }
    fprintf(file, "-----------------------------------------\n\n");
  }
}



void display_nmod_poly(FILE *file, nmod_poly_t pol){
  fprintf(file, "[%ld,\n", pol->length-1);
  if(pol->length != 0){
    fprintf(file, "[");
    for(long i = 0; i < pol->length - 1 ; i++){
      fprintf(file, "%lu, ", pol->coeffs[i]);
    }
    fprintf(file, "%lu]", pol->coeffs[pol->length - 1]);
  }
  else{
    fprintf(file, "[0]");
  }
  fprintf(file, "]");
}


void display_fglm_param(FILE * file, param_t *param){
  fprintf(file, "%ld,\n", param->charac);
  fprintf(file, "%d,\n", param->nvars);

  display_nmod_poly(file, param->elim);
  fprintf(file, ",\n");
  display_nmod_poly(file, param->denom);
  fprintf(file, ",\n");
  fprintf(file, "[");
  for(int c = param->nvars-2; c >= 0; c--){
    display_nmod_poly(file, param->coords[c]);
    fprintf(file, "\n");
  }
  fprintf(file, "]");
}

void display_fglm_param_maple(FILE * file, param_t *param){
  fprintf(file, "[%ld, \n", param->charac);
  fprintf(file, "%d, \n", param->nvars);

  display_nmod_poly(file, param->elim);
  fprintf(file, ", \n");
  display_nmod_poly(file, param->denom);
  fprintf(file, ", \n");

  for(int c = param->nvars-2; c > 0; c--){
    display_nmod_poly(file, param->coords[c]);
    fprintf(file, ", \n");
  }
  display_nmod_poly(file, param->coords[0]);
  fprintf(file, "]:\n");
}

/* Points of B are u_0, .., u_l */
/* They become u_l, ..., u_0 */

static inline void mirror_points(nmod_berlekamp_massey_t B, szmat_t length){
  CF_t tmp;
  szmat_t mid = length / 2;
  for(szmat_t i = 0; i < mid; i++){
    tmp = B->points->coeffs[i];
    B->points->coeffs[i] = B->points->coeffs[length - i - 1];
    B->points->coeffs[length - i - 1] = tmp;
  }
}

static inline void mirror_poly_solve(nmod_poly_t out, nmod_poly_t in, szmat_t length){

  long i;
  long m = MIN(in->length, length);
  if(out->alloc < length){
    nmod_poly_fit_length(out, length);
  }
  out->length=length;
  for(i = 0; i < m; i++){
    out->coeffs[length - 1 - i] = in->coeffs[i];
  }
  for(;i<length; i++){
    out->coeffs[length-1-i] = 0;
  }
}



static inline void mirror_poly_inplace(nmod_poly_t in){
  CF_t tmp;
  szmat_t mid = in->length / 2;
  for(long i = 0; i < mid; i++){
    tmp = in->coeffs[i];
    in->coeffs[i] = in->coeffs[in->length - i - 1];
    in->coeffs[in->length - i - 1] = tmp;
  }
}

/*

  U is a Hankel matrix of size dim

  returns 0 when U is not invertible else it returns 1, or 2 when Z1 and Z2
  are the generators of the bordered matrix of size dim + 1 built from
  (u_{2 dim - 1}, ..., u_0, c) with c = 1 or -1 (see solve_hankel).
 */
static int invert_hankel_matrix(fglm_bms_data_t *data_bms, szmat_t dim){

    nmod_poly_one(data_bms->BMS->R0);
    nmod_poly_zero(data_bms->BMS->R1);
    nmod_poly_zero(data_bms->BMS->V0);
    nmod_poly_one(data_bms->BMS->V1);
    data_bms->BMS->npoints = 0;

    data_bms->BMS->points->length = 2 * dim - 1;

    mirror_points(data_bms->BMS, data_bms->BMS->points->length);

    nmod_em_gcd(data_bms->BMS);
    if(data_bms->BMS->R1->length-1 < dim-1 && dim > 1){
        fprintf(ERRSTREAM, "Singular matrix\n");
        return 0;
    }

    if(data_bms->BMS->V1->coeffs[0]!=0){
        //Compute Z1 = LC(R1)^{-1} * V1
        mp_limb_t inv = n_invmod(data_bms->BMS->R1->coeffs[data_bms->BMS->R1->length-1],
                                 (data_bms->BMS->R1->mod).n);
        nmod_poly_scalar_mul_nmod(data_bms->Z1, data_bms->BMS->V1, inv);

        mirror_points(data_bms->BMS, data_bms->BMS->points->length);
        nmod_poly_one(data_bms->BMS->R0); //x^(2dim -1)
        nmod_poly_zero(data_bms->BMS->R1);
        nmod_poly_zero(data_bms->BMS->V0);
        nmod_poly_one(data_bms->BMS->V1);
        data_bms->BMS->npoints = 0;

        //(R_i, R_{i+1}, V_i, V_{i+1}) = EMGCD(R_0, R_1)
        nmod_em_gcd(data_bms->BMS);
        //Z2 = LC(R_{i+1})^{-1} x (V_{i+1})
        inv = n_invmod(data_bms->BMS->R1->coeffs[data_bms->BMS->R1->length-1],
                       (data_bms->BMS->R1->mod).n);
        nmod_poly_scalar_mul_nmod(data_bms->Z2, data_bms->BMS->V1, inv);

    }
    else{//V1(0) = 0
        fprintf(ERRSTREAM, "Warning: this part of the code has not been ");
        fprintf(ERRSTREAM, "tested intensively\n");
        /* undo the mirroring performed above */
        mirror_points(data_bms->BMS, data_bms->BMS->points->length);
        nmod_poly_one(data_bms->BMS->R0);
        nmod_poly_zero(data_bms->BMS->R1);
        nmod_poly_zero(data_bms->BMS->V0);
        nmod_poly_one(data_bms->BMS->V1);
        data_bms->BMS->npoints = 0;

        data_bms->BMS->points->length = 2 * dim + 1;

        nmod_poly_zero(data_bms->BMS->rt);
        nmod_poly_set_coeff_ui(data_bms->BMS->rt, 0, 1);
        for (long i = 0; i < 2*dim; i++){
            nmod_poly_set_coeff_ui(data_bms->BMS->rt, 2*dim - (i+1),
                                 data_bms->BMS->points->coeffs[i]);
        }
        nmod_poly_set_coeff_ui(data_bms->BMS->rt, 2*dim, 1);

        nmod_em_gcd_preinstantiated(data_bms->BMS, 0);//B->rt is pre-instantied

        if(data_bms->BMS->R1->length-1 == dim){
            mp_limb_t inv = n_invmod(data_bms->BMS->R1->coeffs[data_bms->BMS->R1->length-1],
                                     (data_bms->BMS->R1->mod).n);
            nmod_poly_scalar_mul_nmod(data_bms->Z1, data_bms->BMS->V1, inv);


            /* rt has been used as scratch space by nmod_em_gcd_preinstantiated */
            nmod_poly_zero(data_bms->BMS->rt);
            nmod_poly_set_coeff_ui(data_bms->BMS->rt, 0, 1);
            for (long i = 0; i < 2*dim; i++){
                nmod_poly_set_coeff_ui(data_bms->BMS->rt, i+1,
                                       data_bms->BMS->points->coeffs[i]);
            }

            nmod_poly_one(data_bms->BMS->R0); //x^(2dim +1)
            nmod_poly_zero(data_bms->BMS->R1);
            nmod_poly_zero(data_bms->BMS->V0);
            nmod_poly_one(data_bms->BMS->V1);
            data_bms->BMS->npoints = 0;

            //(R_i, R_{i+1}, V_i, V_{i+1}) = EMGCD(R_0, R_1)
            nmod_em_gcd_preinstantiated(data_bms->BMS, 0);
            //Z2 = LC(R_{i+1})^{-1} x (V_{i+1})
            inv = n_invmod(data_bms->BMS->R1->coeffs[data_bms->BMS->R1->length-1],
                           (data_bms->BMS->R1->mod).n);
            nmod_poly_scalar_mul_nmod(data_bms->Z2, data_bms->BMS->V1, inv);
            /* fprintf(ERRSTREAM, "Something should be checked\n"); */
            return 2;
        }
        else{
            fprintf(ERRSTREAM, "Warning: this part of the code has not been ");
            fprintf(ERRSTREAM, "tested intensively at all\n");
            nmod_poly_one(data_bms->BMS->R0);
            nmod_poly_zero(data_bms->BMS->R1);
            nmod_poly_zero(data_bms->BMS->V0);
            nmod_poly_one(data_bms->BMS->V1);
            data_bms->BMS->npoints = 0;

            data_bms->BMS->points->length = 2 * dim + 1;

            nmod_poly_zero(data_bms->BMS->rt);
            nmod_poly_set_coeff_ui(data_bms->BMS->rt, 0, 1);
            for (long i = 0; i < 2*dim; i++){
                nmod_poly_set_coeff_ui(data_bms->BMS->rt, 2*dim - (i+1),
                                       data_bms->BMS->points->coeffs[i]);
            }
            nmod_poly_set_coeff_ui(data_bms->BMS->rt, 2*dim,
                                   (data_bms->BMS->R1->mod).n-1);
            nmod_poly_print_pretty (data_bms->BMS->rt,"x");
            fprintf(ERRSTREAM, "\n");

            nmod_em_gcd_preinstantiated(data_bms->BMS, 0);//B->rt is pre-instantied

            if(data_bms->BMS->R1->length-1 == dim){
                mp_limb_t inv = n_invmod(data_bms->BMS->R1->coeffs[data_bms->BMS->R1->length-1],
                                         (data_bms->BMS->R1->mod).n);
                nmod_poly_scalar_mul_nmod(data_bms->Z1, data_bms->BMS->V1, inv);

                nmod_poly_zero(data_bms->BMS->rt);
                for (long i = 0; i < 2*dim; i++){
                    nmod_poly_set_coeff_ui(data_bms->BMS->rt, i+1,
                                           data_bms->BMS->points->coeffs[i]);
                }
                nmod_poly_set_coeff_ui(data_bms->BMS->rt, 0,
                                       (data_bms->BMS->R1->mod).n - 1);

                nmod_poly_one(data_bms->BMS->R0); //x^(2dim +1)
                nmod_poly_zero(data_bms->BMS->R1);
                nmod_poly_zero(data_bms->BMS->V0);
                nmod_poly_one(data_bms->BMS->V1);
                data_bms->BMS->npoints = 0;

                //(R_i, R_{i+1}, V_i, V_{i+1}) = EMGCD(R_0, R_1)
                nmod_em_gcd_preinstantiated(data_bms->BMS, 0);
                //Z2 = LC(R_{i+1})^{-1} x (V_{i+1})
                inv = n_invmod(data_bms->BMS->R1->coeffs[data_bms->BMS->R1->length-1],
                               (data_bms->BMS->R1->mod).n);
                nmod_poly_scalar_mul_nmod(data_bms->Z2, data_bms->BMS->V1, inv);
                /* fprintf(ERRSTREAM, "Something should be checked\n"); */
                return 2;
            }
            else{
                fprintf(ERRSTREAM, "There should be a bug here (invert_hankel)\n");
                return 0;
            }
        }
    }
    return 1;
}


/*
 Z1 and Z2 must be arrays of length d + 1
 Mirroring them will give an array of length d + 1

 When bordered is nonzero, Z1 and Z2 are the generators of the bordered
 matrix Hb of size dim + 1 computed by invert_hankel_matrix. Rows 1..dim and
 columns 0..dim-1 of Hb form J H J (J being the reversal matrix), hence with
 w = J y, Hb (w, 0) = (alpha, J v) for some alpha, so that
   (w, 0) = Hb^{-1} (0, J v) + alpha Hb^{-1} e_0
 where alpha is determined by the last entry being 0. The mirror of Z1 is
 Hb^{-1} e_0 and its last entry Z1(0) is nonzero.
 */

static inline void solve_hankel(fglm_bms_data_t *data_bms,
                                szmat_t dim,
                                szmat_t block_size,
                                CF_t *res,
                                int ncoord,
                                int bordered){
  if(bordered){
    /* right hand side (0, J v) */
    dim++;
    data_bms->V->length = dim;
    data_bms->V->coeffs[0] = 0;
    for(szmat_t i = 1; i < dim; i++){
      data_bms->V->coeffs[i] = res[ncoord-1+(dim-1-i)*(block_size)];
    }
  }
  else{
    data_bms->V->length = dim;

    for(szmat_t i = 0; i < dim; i++){
      data_bms->V->coeffs[i] = res[ncoord-1+i*(block_size)];
    }
  }

  #if DEBUGFGLM > 0
  fprintf(VERBSTREAM, "\n ncoord = %d\n", ncoord);
  fprintf(VERBSTREAM, "V = ");
  nmod_poly_fprint_pretty(VERBSTREAM, data_bms->V, "x");
  fprintf(VERBSTREAM, "\n");
  #endif

  mirror_poly_inplace(data_bms->V);
  mirror_poly_solve(data_bms->rZ1, data_bms->Z1, dim + 1);
  mirror_poly_solve(data_bms->rZ2, data_bms->Z2, dim + 1);

  nmod_poly_mullow(data_bms->A, data_bms->rZ1, data_bms->V, dim); // mod t^dim
  nmod_poly_mullow(data_bms->B, data_bms->Z2, data_bms->V, dim); // mod t^dim

  mirror_poly_solve(data_bms->rZ1, data_bms->B, dim);

  for(szmat_t i = 0; i < dim ; i++){
    data_bms->B->coeffs[i] = data_bms->rZ1->coeffs[i];
  }
  data_bms->B->length = data_bms->rZ1->length;
  mirror_poly_solve(data_bms->rZ1, data_bms->A, dim);
  for(szmat_t i = 0; i < dim ; i++){
    data_bms->A->coeffs[i] = data_bms->rZ1->coeffs[i];
  }
  data_bms->A->length = data_bms->rZ1->length;

  nmod_poly_mullow(data_bms->rZ1, data_bms->Z1, data_bms->B, dim);
  nmod_poly_mullow(data_bms->rZ2, data_bms->rZ2, data_bms->A, dim);

  nmod_poly_neg(data_bms->rZ2, data_bms->rZ2);

  nmod_poly_add(data_bms->param, data_bms->rZ1, data_bms->rZ2);

  mp_limb_t inv = n_invmod(data_bms->Z1->coeffs[0], (data_bms->Z1->mod).n);

  nmod_poly_scalar_mul_nmod(data_bms->param, data_bms->param, inv);

  if(bordered){
    /* the mirror of (w, 0) is param + alpha Z1 with alpha = -param(0)/Z1(0),
       y = J w is obtained by shifting it by one */
    mp_limb_t alpha = nmod_mul(nmod_poly_get_coeff_ui(data_bms->param, 0),
                               inv, data_bms->Z1->mod);
    alpha = nmod_neg(alpha, data_bms->Z1->mod);
    nmod_poly_scalar_mul_nmod(data_bms->A, data_bms->Z1, alpha);
    nmod_poly_add(data_bms->param, data_bms->param, data_bms->A);
    nmod_poly_shift_right(data_bms->B, data_bms->param, 1);
    nmod_poly_reverse(data_bms->param, data_bms->B, dim - 1);
  }
}



/*

Matrix vector product.
Result is stored in res.
vres will contain the product of the dense part.

 */
static inline void sparse_mat_fglm_mult_vec(CF_t *res, sp_matfglm_t *mat,
                                            CF_t *vec,
                                            CF_t *vres,
                                            const mod_t prime,
                                            md_t *st){

  szmat_t ncols = mat->ncols;
  szmat_t nrows = mat->nrows;
  szmat_t ntriv = ncols - nrows;
  for(szmat_t i = 0; i < ntriv; i++){
    res[mat->triv_idx[i]] = vec[mat->triv_pos[i]];
  }
#if defined(HAVE_AVX512_F)
  nmod_t mod;
  uint64_t pow2_precomp;
  nmod_init(&mod, (uint64_t)prime);
  NMOD_RED(pow2_precomp, (UINT64_C(1) << __DOT_SPLIT_BITS), mod);

  _avx512_matrix_vector_product(vres, mat->dense_mat, vec, mat->dst,
                              ncols, nrows, mod, pow2_precomp, st);
#elif defined(HAVE_AVX2)
  nmod_t mod;
  uint64_t pow2_precomp;
  nmod_init(&mod, (uint64_t)prime);
  NMOD_RED(pow2_precomp, (UINT64_C(1) << __DOT_SPLIT_BITS), mod);

  _avx2_matrix_vector_product(vres, mat->dense_mat, vec, mat->dst,
                              ncols, nrows, mod, pow2_precomp, st);
#else
  non_avx_matrix_vector_product(vres, mat->dense_mat, vec,
				ncols, nrows, prime);
#endif

    for(szmat_t i = 0; i < nrows; i++){
      res[mat->dense_idx[i]] = vres[i];
    }
}

/*

Matrix vector product.
Result is stored in res.
vres will contain the product of the dense part.

 */
static inline void sparse_mat_fglm_colon_mult_vec(CF_t *res, sp_matfglmcol_t *mat,
						  CF_t *vec,
						  CF_t *vres,
						  const mod_t prime,
						  md_t *st){

  szmat_t ncols = mat->ncols;
  szmat_t nrows = mat->nrows;
  szmat_t nzero = mat->nzero;
  szmat_t ntriv = ncols - nrows - nzero;
  // ADD zero rows
  /* printf ("ncols: %d\nnrows: %d\nnzero: %d\nntriv: %d\n",ncols,nrows,nzero,ntriv); */
  /* printf ("start\n"); */
  for(szmat_t i = 0; i < ntriv; i++){
    res[mat->triv_idx[i]] = vec[mat->triv_pos[i]];
  }
  /* printf ("triv\n"); */
  for(szmat_t i= 0; i < nzero; i++){
    res[mat->zero_idx[i]] = 0;
  }
  /* printf ("zero\n"); */
  /* printf("ncols %u\n", ncols); */
#if defined(HAVE_AVX512_F)
  nmod_t mod;
  uint64_t pow2_precomp;
  nmod_init(&mod, (uint64_t)prime);
  NMOD_RED(pow2_precomp, (UINT64_C(1) << __DOT_SPLIT_BITS), mod);

  _avx512_matrix_vector_product(vres, mat->dense_mat, vec, mat->dst,
                              ncols, nrows, mod, pow2_precomp, st);
#elif defined(HAVE_AVX2)
  nmod_t mod;
  uint64_t pow2_precomp;
  nmod_init(&mod, (uint64_t)prime);
  NMOD_RED(pow2_precomp, (UINT64_C(1) << __DOT_SPLIT_BITS), mod);

  _avx2_matrix_vector_product(vres, mat->dense_mat, vec, mat->dst,
                              ncols, nrows, mod, pow2_precomp, st);
#else
  non_avx_matrix_vector_product(vres, mat->dense_mat, vec,
				ncols, nrows, prime);
#endif
  for(szmat_t i = 0; i < nrows; i++){
      res[mat->dense_idx[i]] = vres[i];
  }
}



/**

   FGLM mod prime.
   All needed intermediate data are allocated inside the function.
   Useful only for first call.

 **/


#if DEBUGFGLM
static inline void print_vec(FILE *file, CF_t *vec, szmat_t len){
  fprintf(file, "[");
  for(szmat_t i = 0; i < len-1; ++i){
    fprintf(file, "%u, ", vec[i]);
  }
  fprintf(file, "%u]\n",vec[len-1]);
}

static inline void mynmod_berlekamp_massey_print(const nmod_berlekamp_massey_t B)
{
  slong i;
  nmod_poly_fprint_pretty(ERRSTREAM, B->V1, "x");
  fprintf(ERRSTREAM, ", ");
  for (i = 0; i < B->points->length; i++)
    {
      fprintf(ERRSTREAM, " %lu", B->points->coeffs[i]);
    }
}

static inline void mynmod_berlekamp_massey_print_poly(FILE *file,
                                               const nmod_berlekamp_massey_t B)
{
  slong i;
  fprintf(file, "%lu\n", B->V1->mod.n);
  for(i = 0; i < B->V1->length; ++i ){
    fprintf(file, "%lu ", (B->V1->coeffs)[i]);
  }
}
#endif

#ifdef BLOCKWIED
static void generate_matrix_sequence(sp_matfglm_t *matxn, fglm_data_t *data,
                                     szmat_t block_size, long dimquot,
                                     nvars_t* squvars,
                                     nvars_t* linvars,
                                     long nvars,
                                     mod_t prime,
                                     md_t *st){
  uint32_t RED_32 = ((uint64_t)2<<31) % prime;
  uint32_t RED_64 = ((uint64_t)1<<63) % prime;
  RED_64 = (RED_64*2) % prime;

  const uint32_t preinv = 2^(62) / prime;

  const szmat_t ncols = matxn->ncols;
  const szmat_t nrows = matxn->nrows;

  int BL = 0;
  if(nvars < 16){
      BL = 16;
  }
  else{
      BL = 32;
  }

  /* allocates random matrix */
  CF_t *Rmat ALIGNED32;
  if(posix_memalign((void **)&Rmat, 32, BL*ncols*sizeof(CF_t))){
    fprintf(ERRSTREAM, "posix_memalign failed\n");
    exit(1);
  }
  memset(Rmat, 0, (ncols)*sizeof(CF_t));
  for(szmat_t i = 0; i < BL*ncols; i++){
    Rmat[i] = 0;
  }
  for(szmat_t i = 0; i < matxn->ncols; i++){
    Rmat[i] = (CF_t)rand() % prime;
    Rmat[i] += (CF_t)rand() % prime;
  }

  /* allocates result matrix (matxn * Rmat) */
  CF_t *res ALIGNED32;
  if(posix_memalign((void **)&res, 32, BL*ncols*sizeof(CF_t))){
    fprintf(ERRSTREAM, "posix_memalign failed\n");
    exit(1);
  }
  memset(res, 0, BL*ncols*sizeof(CF_t));

  /* allocates temporary matrix */
  CF_t *tres ALIGNED32;
  if(posix_memalign((void **)&tres, 32, nrows*ncols*sizeof(CF_t))){
    fprintf(ERRSTREAM, "posix_memalign failed\n");
    exit(1);
  }
  memset(tres, 0, nrows*ncols*sizeof(CF_t));

  szmat_t nb = 2 * matxn->ncols / BL;
  for(szmat_t i = 0; i < nb; i++){
#ifdef HAVE_AVX2
    sparse_matfglm_mul(res, matxn, Rmat,
                       tres,
                       BL,
                       prime, preinv,
                       RED_32,
                       RED_64);
#else
    fprintf(ERRSTREAM, "Not implemented yet\n");
    exit(1);
#endif
  }
  posix_memalign_free(Rmat);
  posix_memalign_free(res);
  posix_memalign_free(tres);

}
#endif

/* Early termination of Berlekamp-Massey on the scalar sequence. */
typedef struct {
  nmod_berlekamp_massey_struct *B; /* receives the points */
  szmat_t next;                    /* number of points of the next check */
  szmat_t margin;                  /* points predicted beyond 2 L */
  int timed;                       /* 1 if rt_bm and ct_bm are measured */
  double rt_bm, ct_bm;             /* time in Berlekamp-Massey (real|cpu) */
} fglm_et_t;

/* Margin without fallback. If the full sequence has linear complexity > L,
 * its first N <= deg minpoly terms are uniform in F_p^N (v is uniform), and
 * a uniform sequence of length N has linear complexity <= L < N / 2 with
 * probability p^(2L - N). So a check with N >= 2 L + m stops wrongly with
 * probability about p^-m (own reasoning, heuristic when N > deg minpoly).
 * With at most 2^10 checks and p >= 2, total probability <= 2^-118
 * (cost: m products). */
#define FGLM_ET_MARGIN 128

/* Adds s_i to et->B (npts = i + 1 points); when npts reaches et->next,
 * returns 1 if the linear complexity L of the points is < D and
 * npts >= 2 L + margin, i.e. the minimal generator predicts the last margin
 * points: very likely, the minimal polynomial has degree L < D. The next
 * check is max(16, npts / 64) points later: O(log D) calls to the half-gcd
 * of FLINT (quasi-linear), at most 1/64 more points than needed. Since L
 * does not decrease when points are added, no check can stop the sequence
 * before 2 L + margin points, and none at all once L >= D or 2 L + margin
 * > 2 D (the number of points of the sequence): these checks are skipped,
 * and the first one is made after margin points. */
static inline int fglm_seq_early_stop(fglm_et_t *et, const CF_t s,
                                      const szmat_t npts, const szmat_t D){
  nmod_berlekamp_massey_add_point(et->B, s);
  if(npts < et->next){
    return 0;
  }
  if(et->timed){
    const double rt = realtime(), ct = cputime();
    nmod_berlekamp_massey_reduce(et->B);
    et->rt_bm += realtime() - rt;
    et->ct_bm += cputime() - ct;
  }
  else{
    nmod_berlekamp_massey_reduce(et->B);
  }
  const slong L = nmod_berlekamp_massey_V_poly(et->B)->length - 1;
  const slong lim = 2 * L + (slong)et->margin;
  if(L < (slong)D && (slong)npts >= lim){
    return 1;
  }
  if(L >= (slong)D || lim > 2 * (slong)D){
    et->next = 2 * D + 1;
  }
  else{
    const slong nx = npts + (npts / 64 > 16 ? npts / 64 : 16);
    et->next = nx > lim ? nx : lim;
  }
  return 0;
}

/* If et != NULL, the scalar sequence is also added to et->B, and the
 * computation stops (returns 0) on early termination (fglm_seq_early_stop).
 * Returns 1 if the whole sequence is computed. */
static int generate_sequence_verif(sp_matfglm_t *matrix, fglm_data_t * data,
                                    szmat_t block_size, szmat_t dimquot,
                                    nvars_t* squvars,
                                    nvars_t* linvars,
                                    nvars_t nvars,
                                    mod_t prime,
                                    md_t *st,
                                    fglm_et_t *et)
{
  if(et != NULL && fglm_seq_early_stop(et, data->res[0], 1, dimquot)){
    return 0;
  }
  int dec= 0;
  for(szmat_t j = 1; j < block_size; j++){
    while (nvars-1-j-dec > 0 && linvars[nvars-1-j-dec] != 0) {
      dec++;
    }
    data->res[j+matrix->ncols*block_size]
      = data->vecinit[squvars[nvars-1-j-dec]];
  }
  for(szmat_t i = 1; i < matrix->ncols; i++){
    sparse_mat_fglm_mult_vec(data->vvec, matrix,
                             data->vecinit, data->vecmult,
                             prime, st);
#if DEBUGFGLM > 1
    print_vec(ERRSTREAM, data->vvec, matrix->ncols);
#endif


    CF_t *tmp = data->vecinit;
    data->vecinit = data->vvec;
    data->vvec = tmp;
    data->res[i*block_size] = data->vecinit[0];
    if(et != NULL
       && fglm_seq_early_stop(et, data->res[i*block_size], i + 1, dimquot)){
      return 0;
    }

    dec = 0;
    for(szmat_t j = 1; j < block_size; j++){
      data->res[j+i*block_size] = data->vecinit[j+1];
      while (linvars[nvars-1-j-dec] != 0) {
        dec++;
      }
      data->res[j+(i+matrix->ncols)*block_size]
        = data->vecinit[squvars[nvars-1-j-dec]];
    }

#if DEBUGFGLM > 1
    print_vec(VERBSTREAM, data->res, 2*block_size * matrix->ncols);
#endif

#if DEBUGFGLM > 2
    fprintf(ERRSTREAM, "res = ");
    print_vec(VERBSTREAM, data->res+i*matrix->ncols, matrix->ncols);
#endif
  }
  for(szmat_t i = matrix->ncols; i < 2*matrix->ncols; i++){
    sparse_mat_fglm_mult_vec(data->vvec, matrix,
                             data->vecinit, data->vecmult,
                             prime, st);
#if DEBUGFGLM > 1
    print_vec(ERRSTREAM, data->vvec, matrix->ncols);
#endif


    CF_t *tmp = data->vecinit;
    data->vecinit = data->vvec;
    data->vvec = tmp;
    data->res[i*block_size] = data->vecinit[0];
    if(et != NULL
       && fglm_seq_early_stop(et, data->res[i*block_size], i + 1, dimquot)){
      return 0;
    }

#if DEBUGFGLM > 1
    print_vec(VERBSTREAM, data->res, 2*block_size * matrix->ncols);
#endif

#if DEBUGFGLM > 2
    fprintf(ERRSTREAM, "res = ");
    print_vec(VERBSTREAM, data->res+i*matrix->ncols, matrix->ncols);
#endif
  }

  /* now res contains our generating sequence; its points are also in
     et->B when et != NULL, data->pts is only used by the colon ideals
     (guess_sequence_colon) */
  return 1;
}



/* monic minimal polynomial (in data_bms->BMS->V1) of the points added to
 * data_bms->BMS */
static inline void reduce_elim_poly(fglm_bms_data_t *data_bms){
    nmod_berlekamp_massey_reduce(data_bms->BMS);
    nmod_poly_make_monic(data_bms->BMS->V1, data_bms->BMS->V1);
}

static inline void compute_elim_poly(fglm_data_t *data,
                                     fglm_bms_data_t *data_bms,
                                     long dimquot){
    nmod_berlekamp_massey_add_points(data_bms->BMS, data->pts, 2*dimquot);
    reduce_elim_poly(data_bms);
}


static inline void make_square_free_elim_poly(param_t *param,
                                              fglm_bms_data_t *data_bms,
                                              long dimquot
                                              )
{
  long dim = data_bms->BMS->V1->length - 1;
  param->degelimpol = dim;
  int boo = nmod_poly_is_squarefree(data_bms->BMS->V1);

  if(boo && dim == dimquot){
    nmod_poly_set(param->elim, data_bms->BMS->V1);
    nmod_poly_one(param->denom);
    param->degsqfrelimpol = dim;
  }
  else{
    nmod_poly_factor_squarefree(data_bms->sqf, data_bms->BMS->V1);
    nmod_poly_one(param->elim);
    nmod_poly_one(param->denom);
    for(slong i = 0; i < data_bms->sqf->num; i++){
      nmod_poly_mul(param->elim, param->elim, data_bms->sqf->p+i);
    }
    param->degsqfrelimpol = param->elim->length-1;
  }

  data_bms->sqf->num=0;
}

static inline long make_square_free_elim_poly_colon(param_t *param,
						    fglm_bms_data_t *data_bms)
{
  int boo = nmod_poly_is_squarefree(data_bms->BMS->V1);

  if(boo){
    nmod_poly_set(param->elim, data_bms->BMS->V1);
  }
  else{
    nmod_poly_factor_squarefree(data_bms->sqf, data_bms->BMS->V1);
    nmod_poly_one(param->elim);
    for(slong i = 0; i < data_bms->sqf->num; i++){
      nmod_poly_mul(param->elim, param->elim, data_bms->sqf->p+i);
    }
  }

  data_bms->sqf->num=0;
  return param->elim->length - 1;
}


/* Minimal polynomial from the points added to data_bms->BMS by
 * generate_sequence_verif (early termination), then its square-free part */
static inline void compute_minpoly_et(param_t *param,
                                      fglm_bms_data_t *data_bms,
                                      long dimquot)
{
  reduce_elim_poly(data_bms);
  make_square_free_elim_poly(param, data_bms, dimquot);
}

/* Univariate case: the minimal polynomial of the multiplication matrix by x
 * is the polynomial f = x^D - NF(x^D) of the Gb itself, NF(x^D) being the
 * only dense row (the one of x^(D-1)): no scalar sequence, no
 * Berlekamp-Massey. f is put where Berlekamp-Massey puts the minimal
 * polynomial, then the square-free part is computed as usual. */
static inline void univariate_elim_poly(param_t *param,
                                        const sp_matfglm_t *matrix,
                                        fglm_bms_data_t *data_bms,
                                        const long dimquot)
{
  const szmat_t D = matrix->ncols;
  const mp_limb_t p = param->charac;
  nmod_poly_struct *f = data_bms->BMS->V1;
  nmod_poly_fit_length(f, D + 1);
  for(szmat_t k = 0; k < D; k++){
    f->coeffs[k] = 0;
  }
  for(szmat_t r = 0; r < matrix->nrows; r++){
    if(matrix->dense_idx[r] != D - 1) continue;
    const CF_t *row = matrix->dense_mat + (uint64_t)r * D;
    for(szmat_t k = 0; k < D; k++){
      f->coeffs[k] = row[k] ? p - row[k] : 0;
    }
  }
  f->coeffs[D] = 1;
  _nmod_poly_set_length(f, D + 1);
  _nmod_poly_normalise(f);
  make_square_free_elim_poly(param, data_bms, dimquot);
}

static void set_param_linear_vars(param_t *param,
                                  szmat_t nlins,
                                  nvars_t *linvars,
                                  uint32_t *lineqs,
                                  nvars_t nvars){

  int cnt = 1;
  const uint32_t fc = param->charac;

  int nr = 0;
  if(nlins==(unsigned int)nvars){
    nr = nvars - 1;
    param->elim->length = 2;
    param->elim->coeffs[1] = 1;
    param->elim->coeffs[0] = lineqs[nlins*(nvars + 1) - 1];
  }
  else{
    nr = nlins;
  }
  for(nvars_t nc = nvars - 2; nc >= 0; nc--){

    int ind = nc;

    if(linvars[nc] != 0){
      nmod_poly_fit_length(param->coords[ind], param->elim->length);
      param->coords[ind]->coeffs[param->coords[ind]->length-1] = 0;
      param->coords[ind]->length = param->elim->length;
      for(szmat_t i = 0; i < param->coords[ind]->length; i++){
        param->coords[ind]->coeffs[i] = 0;
      }

      for(nvars_t k = 1; k < nvars - 1 ; k++){
        uint64_t c = lineqs[k+(nvars+1)*(nr-(cnt-1)-1)];
        if(c){
          /* one multiplies param->coords[k] by fc -c */
          /* and adds this to param->coords[ind] */

          uint32_t cc = (fc - c);
          for(int i = 0; i < param->coords[k]->length; i++){
            uint64_t tmp = cc * (uint64_t)param->coords[k]->coeffs[i];
            tmp = tmp % fc;
            tmp += param->coords[ind]->coeffs[i];
            tmp = tmp % fc;
            param->coords[ind]->coeffs[i] = tmp;
          }

        }
      }

      uint64_t c1 = lineqs[nvars - 1 +(nvars+1)*(nr-(cnt-1)-1)];
      param->coords[ind]->coeffs[1] = ((uint64_t)(param->coords[ind]->coeffs[1] + c1)) % fc;


      uint64_t c0 = lineqs[nvars +(nvars+1)*(nr-(cnt-1)-1)];
      param->coords[ind]->coeffs[0] = ((uint64_t)(param->coords[ind]->coeffs[0] + c0)) % fc;

      for(deg_t k = param->coords[ind]->length - 1; k >= 0; k--){
        if(param->coords[ind]->coeffs[k] == 0){
          param->coords[ind]->length--;
        }
        else{
          break;
        }
      }

      nmod_poly_rem(param->coords[ind], param->coords[ind],
                    param->elim);

      for(deg_t k = param->coords[ind]->length - 1; k >= 0; k--){
        if(param->coords[ind]->coeffs[k] == 0){
          param->coords[ind]->length--;
        }
        else{
          break;
        }
      }

      cnt++;
    }
  }

#if DEBUGFGLM >0
  display_fglm_param(ERRSTREAM, param);
#endif
}

static int compute_parametrizations(param_t *param,
                                    fglm_data_t *data,
                                    fglm_bms_data_t *data_bms,
                                    szmat_t dim,
                                    szmat_t block_size,
                                    szmat_t nlins,
                                    nvars_t *linvars,
                                    uint32_t *lineqs,
                                    szmat_t nvars){

  nmod_poly_one(param->denom);

  int b = 1;
  if(nlins != nvars){
    b = invert_hankel_matrix(data_bms, dim);
#if DEBUGFGLM > 0
    fprintf(VERBSTREAM, "Z1 = "); nmod_poly_fprint_pretty(VERBSTREAM, data_bms->Z1, "x");fprintf(VERBSTREAM, "\n");
    fprintf(VERBSTREAM, "Z2 = "); nmod_poly_fprint_pretty(VERBSTREAM, data_bms->Z2, "x");fprintf(VERBSTREAM, "\n");
#endif
  }

  if(b){

    szmat_t dec = 0;

    for(nvars_t nc = 0; nc < (int)nvars - 1 ; nc++){

      if(linvars[nvars - 2- nc] == 0){
        solve_hankel(data_bms, dim, block_size, data->res,
                     nc + 2 - dec, b == 2);

        nmod_poly_neg(data_bms->param, data_bms->param);
        nmod_poly_reverse(param->coords[nvars-2-nc], data_bms->param, dim);
        nmod_poly_rem(param->coords[nvars-2-nc], param->coords[nvars-2-nc],
                      param->elim);

#if DEBUGFGLM > 0
        nmod_poly_fprint_pretty(VERBSTREAM, param->coords[nvars-2-nc], "X");
        fprintf(VERBSTREAM, "\n");
#endif

      }
      else{
        if(param->coords[nvars-2-nc]->alloc <  param->elim->alloc - 1){
          nmod_poly_fit_length(param->coords[nvars-2-nc],
                               param->elim->length-1 );
        }

        param->coords[nvars-2-nc]->length = param->elim->length-1 ;

        for(deg_t i = 0; i < param->elim->length-1 ; i++){
          param->coords[nvars-2-nc]->coeffs[i] = 0;
        }
        dec++;
      }
    }

    set_param_linear_vars(param, nlins, linvars, lineqs, nvars);

#if DEBUGFGLM > 0
    fprintf(ERRSTREAM, "PARAM = ");
    display_fglm_param_maple(ERRSTREAM, param);
    fprintf(ERRSTREAM, "\n");
#endif
    return 1;
  }
  else{
    return 0;
  }
}

static inline int invert_table_polynomial (param_t *param,
					   fglm_data_t *data,
					   fglm_bms_data_t *data_bms,
					   szmat_t block_size,
					   mod_t prime,
					   int ncoord,
					   uint64_t lambda) {

  szmat_t length= data_bms->BMS->V1->length-1;
  nmod_poly_zero(data_bms->BMS->R0);
  nmod_poly_zero(data_bms->Z1);
  nmod_poly_zero(data_bms->Z2);
  nmod_poly_fit_length(data_bms->BMS->R0, length);
  nmod_poly_fit_length(data_bms->BMS->R0, length);

  for (long i = 0; i < length; i++){

    if (lambda == 0) {
      nmod_poly_set_coeff_ui (data_bms->BMS->R0,i,
			      data->res[(length-i-1)*block_size+ncoord]);
    }
    else {
      uint64_t coeff= (lambda*data->res[(length-i-1)*block_size]) % prime;
      coeff= (data->res[(length-i-1)*block_size+ncoord] + coeff) % prime;
      nmod_poly_set_coeff_ui (data_bms->BMS->R0,i,
			      coeff);
    }

  }

  nmod_poly_zero(data_bms->BMS->R1);

  nmod_poly_mul (data_bms->Z1,data_bms->BMS->R0,data_bms->BMS->V1);
  nmod_poly_shift_right (data_bms->Z1,data_bms->Z1,length);
  nmod_poly_xgcd (data_bms->BMS->R0,data_bms->BMS->R1,data_bms->Z2,param->elim,
		  data_bms->Z1);

  return (nmod_poly_degree (data_bms->BMS->R0) == 0);
}


static inline void divide_table_polynomials (param_t *param,
					     fglm_data_t *data,
					     fglm_bms_data_t *data_bms,
					     ulong dimquot,
					     szmat_t block_size,
					     mod_t prime,
					     int ncoord,
					     uint64_t lambda) {

  szmat_t length= data_bms->BMS->V1->length-1;
  nmod_poly_zero (data_bms->BMS->R0);
  nmod_poly_fit_length(data_bms->BMS->R0, length);
  nmod_poly_zero(data_bms->BMS->R1);

  for (long i = 0; i < length; i++){
    if (lambda == 0) {
      nmod_poly_set_coeff_ui (data_bms->BMS->R0,i,
			      data->res[(length-i-1)*block_size+ncoord]);

    }
    else {
      uint64_t coeff= (lambda*data->res[(length-i-1)*block_size+ncoord]) % prime;
      coeff= (data->res[(dimquot+length-i-1)*block_size+ncoord] + coeff) % prime;
      nmod_poly_set_coeff_ui (data_bms->BMS->R0,i,
			      coeff);
    }
  }

  nmod_poly_mul (data_bms->BMS->R1,data_bms->BMS->R0,data_bms->BMS->V1);
  nmod_poly_shift_right (data_bms->BMS->R1,data_bms->BMS->R1,length);
  nmod_poly_mul (data_bms->BMS->R1,data_bms->BMS->R1,data_bms->Z2);
  nmod_poly_rem (data_bms->BMS->R1,data_bms->BMS->R1,param->elim);

}

static inline void divide_table_polynomials_colon (param_t *param,
						   fglm_data_t *data,
						   fglm_bms_data_t *data_bms,
						   szmat_t block_size,
						   mod_t prime,
						   int ncoord,
						   const long nvars,
						   uint64_t lambda) {

  szmat_t length= data_bms->BMS->V1->length-1;
  nmod_poly_zero (data_bms->BMS->R0);
  nmod_poly_fit_length(data_bms->BMS->R0, length);

  for (long i = 0; i < length; i++){
    if (lambda == 0) {
      nmod_poly_set_coeff_ui (data_bms->BMS->R0,i,
			      data->res[(length-i-1)*block_size+ncoord]);

    }
    else {
      uint64_t coeff= (lambda*data->res[(length-i-1)*block_size+ncoord]) % prime;
      coeff= (data->res[(length-i-1)*block_size+(nvars-1)+ncoord] + coeff) % prime;
      nmod_poly_set_coeff_ui (data_bms->BMS->R0,i,
			      coeff);
    }
  }

  nmod_poly_mul (data_bms->BMS->R1,data_bms->BMS->R0,data_bms->BMS->V1);
  nmod_poly_shift_right (data_bms->BMS->R1,data_bms->BMS->R1,length);
  nmod_poly_mul (data_bms->BMS->R1,data_bms->BMS->R1,data_bms->Z2);
  nmod_poly_rem (data_bms->BMS->R1,data_bms->BMS->R1,param->elim);

}




static
int compute_parametrizations_non_shape_position_case(param_t *param,
                                                     fglm_data_t *data,
                                                     fglm_bms_data_t *data_bms,
                                                     ulong dimquot,
                                                     szmat_t block_size,
                                                     nvars_t nlins,
                                                     nvars_t *linvars,
                                                     uint32_t *lineqs,
                                                     nvars_t *squvars,
                                                     long nvars,
                                                     mod_t prime,
                                                     int verif){
  int nr_fail_param=-1;
  if (invert_table_polynomial (param, data, data_bms, block_size,
                               prime, 0, 0)) {
#if DEBUGFGLM > 0
    fprintf(VERBSTREAM,"C1=");
    nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z1, "x"); fprintf(VERBSTREAM,"\n");
    fprintf(VERBSTREAM, "invC1=");
    nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z2, "x"); fprintf(VERBSTREAM,"\n");
#endif

    long dec = 0;

    for(long nc = 0; nc < nvars - 1 ; nc++){

      if(linvars[nvars - 2 - nc] == 0){
        divide_table_polynomials(param,data,data_bms, dimquot, block_size, prime,
                                 nc + 1-dec,0);
        if(data_bms->BMS->R1->length>0){
          nmod_poly_neg(param->coords[nvars-2-nc], data_bms->BMS->R1);
        }
        else{
          nmod_poly_fit_length(param->coords[nvars-2-nc],
                               FLINT_MAX(2, param->elim->length-1) );
          param->coords[nvars-2-nc]->length = data_bms->BMS->R1->length ;
          param->coords[nvars-2-nc]->coeffs[0] = 0;
          param->coords[nvars-2-nc]->coeffs[1] = 0;

        }

#if DEBUGFGLM > 0
        nmod_poly_fprint_pretty(VERBSTREAM, param->coords[nvars-2-nc], "X");
        fprintf(VERBSTREAM, "\n");
#endif
      }
      else{
        dec++;
        if(param->coords[nvars-2-nc]->alloc <  param->elim->alloc - 1){
          nmod_poly_fit_length(param->coords[nvars-2-nc],
                               param->elim->length-1 );
        }

        param->coords[nvars-2-nc]->length = param->elim->length-1 ;

        for(long i = 0; i < param->elim->length-1 ; i++){
          param->coords[nvars-2-nc]->coeffs[i] = 0;
        }

      }
    }

    /* parametrizations verification */
    if (verif) {
      dec = 0;
      for(long nc = 0; nc < nvars - 1 ; nc++){

        if(linvars[nvars - 2 - nc] == 0
           && squvars[nvars - 2 - nc] != 0){

          uint64_t lambda= 1 + ((uint64_t) rand() % (prime-1));
          /* needed for verification */

          invert_table_polynomial (param, data, data_bms, block_size,
                                   prime, nc+1-dec, lambda);
#if DEBUGFGLM > 1
          fprintf(VERBSTREAM,"C2=");
          nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z1, "x"); fprintf(VERBSTREAM,"\n");
          fprintf(VERBSTREAM, "invC2=");
          nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z2, "x"); fprintf(VERBSTREAM,"\n");
#endif

          divide_table_polynomials(param,data,data_bms, dimquot, block_size,
                                   prime, nc+1-dec,lambda);
          nmod_poly_neg(data_bms->BMS->R1, data_bms->BMS->R1);

#if DEBUGFGLM > 1
          nmod_poly_fprint_pretty(VERBSTREAM, data_bms->BMS->R1, "X");
          fprintf(VERBSTREAM, "\n");
#endif

          if (! nmod_poly_equal (param->coords[nvars-2-nc],data_bms->BMS->R1)) {
            if (nr_fail_param == -1) {
              nr_fail_param= nvars-2-nc;
            }
          }

        }
        else{
          /* might happen that the ideal is non radical and still some squared
             variables are not in the quotient.
             In that case, a random linear form has been introduced.
          */
          if(linvars[nvars - 2 - nc] != 0){

            if(param->coords[nvars-2-nc]->alloc <  param->elim->alloc ){
              nmod_poly_fit_length(param->coords[nvars-2-nc],
                                   param->elim->alloc  );
            }
            param->coords[nvars-2-nc]->length = param->elim->length ;
            for(long i = 0; i < param->elim->length ; i++){
              param->coords[nvars-2-nc]->coeffs[i] = 0;
            }
          }
        }
        if(linvars[nvars - 2 - nc] != 0){
          dec++;
        }
      }
    }

    set_param_linear_vars(param, nlins, linvars, lineqs, nvars);

#if DEBUGFGLM>0
    display_fglm_param_maple(ERRSTREAM, param);
#endif

    return nvars-1-nr_fail_param;
  } else {
    return 0;
  }
}

static int compute_parametrizations_colon(param_t *param,
					  fglm_data_t *data,
					  fglm_bms_data_t *data_bms,
					  szmat_t block_size,
					  nvars_t nlins,
					  nvars_t *linvars,
					  uint32_t *lineqs,
					  nvars_t *squvars,
					  long nvars,
					  mod_t prime,
					  int verif){

  int nr_fail_param=-1;
  if (invert_table_polynomial (param, data, data_bms, block_size,
                               prime, 0, 0)) {
#if DEBUGFGLM > 0
    fprintf(VERBSTREAM,"C1=");
    nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z1, "x"); fprintf(VERBSTREAM,"\n");
    fprintf(VERBSTREAM, "invC1=");
    nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z2, "x"); fprintf(VERBSTREAM,"\n");
#endif
    long dec = 0;
    for(long nc = 0; nc < nvars - 1 ; nc++){
      if(linvars[nvars - 2 - nc] == 0){
        divide_table_polynomials_colon(param,data,data_bms, block_size, prime,
				       nc + 1-dec,nvars,0);
        nmod_poly_neg(param->coords[nvars-2-nc], data_bms->BMS->R1);
#if DEBUGFGLM > 0
        nmod_poly_fprint_pretty(VERBSTREAM, param->coords[nvars-2-nc], "X");
        fprintf(VERBSTREAM, "\n");
#endif
      }
      else{
        dec++;
      }
    }

    /* parametrizations verification */
    if (verif) {
      dec = 0;
      for(long nc = 0; nc < nvars - 1 ; nc++){
        if(linvars[nvars - 2 - nc] == 0
           && squvars[nvars - 2 - nc] != 0){

          uint64_t lambda= 1 + ((uint64_t) rand() % (prime-1));
          /* needed for verification */

          invert_table_polynomial (param, data, data_bms, block_size,
                                   prime, nc+1-dec, lambda);
#if DEBUGFGLM > 1
          fprintf(VERBSTREAM,"C2=");
          nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z1, "x"); fprintf(VERBSTREAM,"\n");
          fprintf(VERBSTREAM, "invC2=");
          nmod_poly_fprint_pretty (VERBSTREAM, data_bms->Z2, "x"); fprintf(VERBSTREAM,"\n");
#endif

          divide_table_polynomials_colon(param,data,data_bms, block_size,
					 prime, nc+1-dec,nvars,lambda);
          nmod_poly_neg(data_bms->BMS->R1, data_bms->BMS->R1);

#if DEBUGFGLM > 1
          nmod_poly_fprint_pretty(VERBSTREAM, data_bms->BMS->R1, "X");
          fprintf(VERBSTREAM, "\n");
#endif
          if (! nmod_poly_equal (param->coords[nvars-2-nc],data_bms->BMS->R1)) {
            if (nr_fail_param == -1) {
              nr_fail_param= nvars-2-nc;
            }
          }
        }
        else{
          if(linvars[nvars -2 - nc] != 0){
            if(param->coords[nvars-2-nc]->alloc <  param->elim->alloc - 1){
              nmod_poly_fit_length(param->coords[nvars-2-nc],
                                   param->elim->alloc );
            }
            param->coords[nvars-2-nc]->length = param->elim->length-1 ;
            for(long i = 0; i < param->elim->length-1 ; i++){
              param->coords[nvars-2-nc]->coeffs[i] = 0;
            }
          }
        }
        if(linvars[nvars - 2 - nc] != 0){
          dec++;
        }
      }
    }

    set_param_linear_vars(param, nlins, linvars, lineqs, nvars);

#if DEBUGFGLM>0
    display_fglm_param_maple(ERRSTREAM, param);
#endif

    return nvars-1-nr_fail_param;
  } else {
    return 0;
  }
}

static inline long initialize_fglm_data(sp_matfglm_t *matrix,
                                        fglm_data_t *data,
                                        const mod_t prime,
                                        const szmat_t sz,
                                        const szmat_t block_size){
  szmat_t nb = 0;
  for(szmat_t i = 0; i < sz; i++){
    if(matrix->dense_mat[i]==0)
      nb++;
  }
  data->vecinit[0] = 1 + ((CF_t) rand() % (prime-1)); /* random, nonzero */
  for(szmat_t i = 1; i < matrix->ncols; i++){
    data->vecinit[i] = (CF_t)rand() % prime;
  }
  data->res[0] = data->vecinit[0];
  for(szmat_t i = 1; i < block_size; i++){
    data->res[i] = data->vecinit[i+1];
  }
  return nb;
}

static inline long initialize_fglm_colon_data(sp_matfglmcol_t *matrix,
					      fglm_data_t *data,
					      const mod_t prime,
					      const szmat_t sz,
					      const szmat_t block_size){
  szmat_t nb = 0;
  for(szmat_t i = 0; i < sz; i++){
    if(matrix->dense_mat[i]==0)
      nb++;
  }
  for(szmat_t i = 0; i < matrix->ncols; i++){
    data->vecinit[i] = (CF_t)rand() % prime;
    data->vecinit[i] += (CF_t)rand() % prime;
    /* data->vecinit[i] = (CF_t)(i+1) % prime; */
  }
  data->res[0] = data->vecinit[0];
  for(szmat_t i = 1; i < block_size; i++){
    data->res[i] = data->vecinit[i+1];
  }

  return nb;
}



param_t *nmod_fglm_compute_trace_data(sp_matfglm_t *matrix, mod_t prime,
                                      szmat_t nvars,
                                      szmat_t block_size, //taille de bloc dans data->res
                                      szmat_t nlins,
                                      nvars_t *linvars,
                                      uint32_t *lineqs,
                                      nvars_t *squvars,
                                      szmat_t dmin,
                                      int info_level,
                                      fglm_data_t **bdata,
                                      fglm_bms_data_t **bdata_bms,
                                      int *success,
                                      md_t *st){
  MSOLVE_SIMD_DISPATCH(nmod_fglm_compute_trace_data, (matrix, prime, nvars,
                       block_size, nlins, linvars, lineqs, squvars, dmin,
                       info_level, bdata, bdata_bms, success, st));
#if DEBUGFGLM > 0
  fprintf(ERRSTREAM, "prime = %u\n", prime);
#endif

#if DEBUGFGLM >= 1
  FILE *fmat = fopen("/tmp/matrix.fglm", "wb");
  display_fglm_matrix(fmat, matrix);
  fclose(fmat);
#endif

  /* 1147878294 */
  if(prime >= FGLM_SPARSE_MAX_PRIME){
    fprintf(ERRSTREAM, "Prime %u is too large.\n", prime);
    fprintf(ERRSTREAM, "One needs to use updated linear algebra fglm functions\n");
    return NULL;
  }

  /* to store the terms we need */
  *bdata = allocate_fglm_data(matrix->nrows, matrix->ncols, nvars);

  param_t *param = allocate_fglm_param(prime, nvars);

  if(nvars == 1){
    /* univariate: the elimination polynomial is the polynomial itself */
    double st_univ = realtime(), cst_univ = cputime();
    if (info_level > 1) {
      fprintf(VERBSTREAM, "elimination polynomial");
      fprintf(VERBSTREAM, "                                 ");
    }
    *bdata_bms = allocate_fglm_bms_data(matrix->ncols, prime);
    univariate_elim_poly(param, matrix, *bdata_bms, matrix->ncols);
    if (info_level > 1){
      fprintf(VERBSTREAM, "1 new           ");
      fprintf(VERBSTREAM, "%15.2f | %-13.2f\n", realtime() - st_univ,
              cputime() - cst_univ);
      fprintf(VERBSTREAM,
              "-------------------------------------------------\
-----------------------------------------------------\n");
    }
    st->fglm_rtime = realtime() - st->fglm_rtime;
    st->fglm_ctime = cputime() - st->fglm_ctime;
    print_fglm_data (VERBSTREAM, st, matrix, param, 1, 0, 0);
    return param;
  }

  szmat_t sz = matrix->ncols * matrix->nrows;
  /* x_n^dmin is a DRL leading monomial, so 1, ..., x_n^(dmin-1) are standard
   * and the elimination polynomial has degree >= dmin: a smaller degree means
   * an unlucky random vector */
  int nrestart = 0;

 restart:
  initialize_fglm_data(matrix, *bdata, prime, sz, block_size);

  /* if(info_level){ */
  /*   fprintf(ERRSTREAM, "[%u, %u], Dense / Total = %.2f%%\n", */
  /*           matrix->ncols, matrix->nrows, */
  /*           100*((double)matrix->nrows / (double)matrix->ncols)); */
  /*   fprintf(ERRSTREAM, "Density of non-trivial part %.2f%%\n", */
  /*           100-100*(float)nb/(float)sz); */
  /* } */

  szmat_t dimquot = (matrix->ncols);

  double st_fglm = realtime();
  double cst_fglm = cputime();
  double rt_bm = 0.0, ct_bm = 0.0; /* Berlekamp-Massey during the sequence */

#if BLOCKWIED > 0
  fprintf(ERRSTREAM, "Starts computation of matrix sequence\n");
  double st0 = omp_get_wtime();
  generate_matrix_sequence(matrix, *bdata, block_size, dimquot,
                           squvars, linvars, nvars, prime, st);
  double et0 = omp_get_wtime() - st0;
  fprintf(ERRSTREAM, "Matrix sequence computed\n");
  fprintf(ERRSTREAM, "Elapsed time : %.2f\n", et0);
  fprintf(ERRSTREAM, "Implementation to be completed\n");
  exit(1);
#else
  if (info_level > 1) {
    fprintf(VERBSTREAM, "scalar sequence       ");
    fprintf(VERBSTREAM, "                                                 ");
    fflush(VERBSTREAM);
  }
  /* Berlekamp-Massey data, also used for the early termination */
  *bdata_bms = allocate_fglm_bms_data(dimquot, prime);
  fglm_et_t et = {(*bdata_bms)->BMS, FGLM_ET_MARGIN, FGLM_ET_MARGIN, 1, 0.0, 0.0};
  generate_sequence_verif(matrix, *bdata, block_size, dimquot,
                          squvars, linvars, nvars, prime, st, &et);
  rt_bm = et.rt_bm;
  ct_bm = et.ct_bm;
#endif

  /* Berlekamp-Massey during the sequence counts as elimination polynomial */
  if(info_level > 1){
    double rt_fglm = realtime()-st_fglm-rt_bm;
    double crt_fglm = cputime()-cst_fglm-ct_bm;
    /* fprintf(ERRSTREAM, "Time spent to generate sequence (elapsed): %.2f sec (%.2f Gops/sec)\n", rt_fglm, nops / rt_fglm); */
    fprintf(VERBSTREAM, "%15.2f | %-13.2f\n",rt_fglm,crt_fglm);
  }

  st_fglm = realtime()-rt_bm;
  cst_fglm = cputime()-ct_bm;
  if (info_level > 1) {
    fprintf(VERBSTREAM, "elimination polynomial");
    fprintf(VERBSTREAM, "                                 ");
    fflush(VERBSTREAM);
  }

  compute_minpoly_et(param, *bdata_bms, dimquot);

  if(info_level > 1){
    /* fprintf(ERRSTREAM, "Time spent to compute eliminating polynomial (elapsed): %.2f sec\n", */
    /*         realtime()-st_fglm); */
    double rt_fglm = realtime()-st_fglm;
    double crt_fglm = cputime()-cst_fglm;
    fprintf(VERBSTREAM, "1 new           ");
    fprintf(VERBSTREAM, "%15.2f | %-13.2f\n",rt_fglm,crt_fglm);
  }
  if (param->degelimpol < (long)dmin) {
      if (nrestart < 10) {
          if (info_level > 1) {
              fprintf(VERBSTREAM, "elimination polynomial of degree %ld < %u, "
                      "new random vector\n", (long)param->degelimpol, dmin);
          }
          nrestart++;
          free_fglm_bms_data(*bdata_bms);
          *bdata_bms = NULL;
          goto restart;
      }
      /* the result would be wrong: reject the prime */
      if (info_level) {
          fprintf(VERBSTREAM, "elimination polynomial of degree %ld < %u "
                  "after %d random vectors, prime rejected\n",
                  (long)param->degelimpol, dmin, nrestart + 1);
      }
      *success = 0;
      free_fglm_param(param);
      return NULL;
  }
  if (dimquot == param->degelimpol) {

    st_fglm = realtime();
    cst_fglm = cputime();
    if (info_level > 1){
      fprintf(VERBSTREAM, "parametrizations");
      fprintf(VERBSTREAM, "                        ");
      fflush(VERBSTREAM);
    }

    if(compute_parametrizations(param, *bdata, *bdata_bms,
                                dimquot, block_size,
                                nlins, linvars, lineqs,
                                nvars) == 0){

      fprintf(ERRSTREAM, "Matrix is not invertible (there should be a bug)\n");
      free_fglm_param(param);
      return NULL;

    }
    if (info_level > 1){
      double rt_fglm = realtime()-st_fglm;
      double crt_fglm = cputime()-cst_fglm;
      fprintf(VERBSTREAM, "%16lu new           ",(unsigned long) (nvars-1));
      fprintf(VERBSTREAM, "%15.2f | %-13.2f\n",rt_fglm,crt_fglm);
    }
  }
  else {
    /* computes the param of the radical */
    /* if(info_level){ */
    /*   fprintf(ERRSTREAM, "Elimination polynomial is not squarefree.\n"); */
    /* } */

    st_fglm = realtime();
    if (info_level > 1){
      fprintf(VERBSTREAM, "parametrizations");
      fprintf(VERBSTREAM, "                        ");
    }
    int right_param= compute_parametrizations_non_shape_position_case(param,
                                                                      *bdata,
                                                                      *bdata_bms,
                                                                      dimquot,
                                                                      block_size,
                                                                      nlins, linvars,
                                                                      lineqs,
                                                                      squvars,
                                                                      nvars, prime,
                                                                      1); /* verif */

    if (info_level > 1){
      double rt_fglm = realtime()-st_fglm;
      double crt_fglm = cputime()-cst_fglm;
      fprintf(VERBSTREAM, "%16lu new           ",(unsigned long) (nvars-1));
      fprintf(VERBSTREAM, "%15.2f | %-13.2f\n",rt_fglm,crt_fglm);
      /* fprintf(VERBSTREAM, "%.2f\n",rt_fglm); */
    }
    if (right_param == 0) {
      if(info_level){
        fprintf(ERRSTREAM, "Matrix is not invertible (there should be a bug)\n");
      }
      *success = 0;
      free_fglm_param(param);
      return NULL;
    }
    if (right_param == 1) {
        if(info_level){
            fprintf(VERBSTREAM,
                    "Ideal not in generic position, parametrizations are not correct\n");
        }
        *success = 0;
    } else {
        if (right_param < (int)nvars) {
            if(info_level){
                fprintf(VERBSTREAM, "Only the first %d parametrizations of ",right_param-1);
                fprintf(VERBSTREAM, "the radical ideal are correct\n");
            }
            *success = 0;
        }

    }
  }
  if (info_level > 1){
      fprintf(VERBSTREAM,
              "-------------------------------------------------\
-----------------------------------------------------\n");
  }
  st->fglm_rtime = realtime() - st->fglm_rtime;
  st->fglm_ctime = cputime() - st->fglm_ctime;
  print_fglm_data (VERBSTREAM, st, matrix, param, 1, 0, 0);
  return param;
}

/* Lex Gb in shape position (option -x). If the elimination polynomial f, the
 * minimal polynomial of the multiplication by x_n, has degree D, then
 * 1, x_n, ..., x_n^(D-1) is a basis of the quotient and the lex Gb is
 * {f(x_n), x_i - R_i(x_n)}, f not necessarily square-free. Sparse-FGLM with
 * early termination of Berlekamp-Massey: returns NULL as soon as deg f < D is
 * very likely, or if the prime is too large; classical FGLM is used then.
 * Otherwise, param->elim = f (monic, degree D), param->denom = 1 and
 * x_i = -param->coords[i] mod f; the coords are not computed if lead_only.
 * The caller prints the data (print_fglm_data) with the size of the lex Gb. */
param_t *nmod_fglm_shape(sp_matfglm_t *matrix, mod_t prime,
                         szmat_t nvars, szmat_t block_size, szmat_t nlins,
                         nvars_t *linvars, uint32_t *lineqs, nvars_t *squvars,
                         int lead_only, int info_level, md_t *st){
  MSOLVE_SIMD_DISPATCH(nmod_fglm_shape, (matrix, prime, nvars, block_size,
                       nlins, linvars, lineqs, squvars, lead_only, info_level,
                       st));
  const szmat_t D = matrix->ncols;
  /* initialize_fglm_data reads vecinit[block_size]: block_size >= D only if
   * x_n is linear, then not in shape position */
  if(prime >= FGLM_SPARSE_MAX_PRIME || nvars < 2 || D < 2 || block_size >= D){
    return NULL;
  }
  fglm_data_t *data = allocate_fglm_data(matrix->nrows, D, nvars);
  fglm_bms_data_t *bms = allocate_fglm_bms_data(D, prime);
  param_t *param = NULL;
  initialize_fglm_data(matrix, data, prime, D * matrix->nrows, block_size);

  double rt = realtime(), ct = cputime();
  if(info_level > 1){
    /* fprintf(VERBSTREAM, "scalar sequence (shape position test)"); */
    /* fprintf(VERBSTREAM, "                                  "); */
    fprintf(VERBSTREAM, "scalar sequence       ");
    fprintf(VERBSTREAM, "                                                 ");
    fflush(VERBSTREAM);
  }
  /* margin 32: classical FGLM is the fallback */
  fglm_et_t et = {bms->BMS, 32, 32, 0, 0.0, 0.0};
  const int full = generate_sequence_verif(matrix, data, block_size, D,
                                           squvars, linvars, nvars, prime,
                                           st, &et);
  if (info_level > 1) {
    fprintf(VERBSTREAM, "%15.2f | %-13.2f\n", realtime() - rt, cputime() - ct);
  }

  /* not in shape position: classical FGLM prints its own lines from the
   * elimination polynomial on */
  rt = realtime();
  ct = cputime();
  if(full){
    nmod_berlekamp_massey_reduce(bms->BMS);
  }
  const slong deg = nmod_berlekamp_massey_V_poly(bms->BMS)->length - 1;
  if(!full || deg < (slong)D){
    goto end;
  }
  param = allocate_fglm_param(prime, nvars);
  nmod_poly_make_monic(param->elim, bms->BMS->V1);
  nmod_poly_one(param->denom);
  param->degelimpol = D;
  param->degsqfrelimpol = D; /* not printed anyway by the call below */
  if (info_level > 1) {
    fprintf(VERBSTREAM, "elimination polynomial");
    fprintf(VERBSTREAM, "                                 ");
    fprintf(VERBSTREAM, "1 new           ");
    fprintf(VERBSTREAM, "%15.2f | %-13.2f\n", realtime() - rt, cputime() - ct);
  }
  rt = realtime();
  ct = cputime();
  if(info_level > 1){
      fprintf(VERBSTREAM, "parametrizations");
      fprintf(VERBSTREAM, "                        ");
      fflush(VERBSTREAM);
  }
  if(!lead_only){
    /* f has degree D, so the Hankel matrix of size D is invertible */
    if(compute_parametrizations(param, data, bms, D, block_size, nlins,
                                linvars, lineqs, nvars) == 0){
      free_fglm_param(param);
      param = NULL;
      goto end;
    }
  }
  if(info_level > 1){
      fprintf(VERBSTREAM, "%16lu new           ", (unsigned long)(nvars - 1));
      fprintf(VERBSTREAM, "%15.2f | %-13.2f\n", realtime() - rt,
              cputime() - ct);
      fprintf(VERBSTREAM, "-------------------------------------------------"
              "-----------------------------------------------------\n");
  }
  st->fglm_rtime = realtime() - st->fglm_rtime;
  st->fglm_ctime = cputime() - st->fglm_ctime;
 end:
  free_fglm_data(data);
  free_fglm_bms_data(bms);
  return param;
}

/*

  Fonction qui applique sparse FGLM apres le premier round dans
  un process multi-mod.

  Renvoie 0 si le calcul est correct ; si non on renvoie 1

 */
int nmod_fglm_compute_apply_trace_data(sp_matfglm_t *matrix,
                                       const mod_t prime,
                                       param_t *param,
                                       const long nvars,
                                       const long bsz,
                                       const long nlins,
                                       nvars_t *linvars,
                                       uint32_t *lineqs,
                                       nvars_t *squvars,
                                       fglm_data_t *data_fglm,
                                       fglm_bms_data_t *data_bms,
                                       const long deg_init,
                                       const long degelim,
                                       const int info_level,
				       md_t *st){
  MSOLVE_SIMD_DISPATCH(nmod_fglm_compute_apply_trace_data, (matrix, prime,
                       param, nvars, bsz, nlins, linvars, lineqs, squvars,
                       data_fglm, data_bms, deg_init, degelim, info_level, st));
#if DEBUGFGLM > 0
  fprintf(ERRSTREAM, "prime = %u\n", prime);
#endif

#if DEBUGFGLM >= 1
  FILE *fmat = fopen("/tmp/matrix.fglm", "wb");
  display_fglm_matrix(fmat, matrix);
  fclose(fmat);
#endif

  if(prime >= FGLM_SPARSE_MAX_PRIME){
    fprintf(ERRSTREAM, "Prime %u is too large.\n", prime);
    fprintf(ERRSTREAM, "One needs to use update linear algebra fglm functions\n");
    exit(1);
  }

  /* block-size in  data->res */
  /* to store the terms we need */
  const szmat_t block_size = bsz;


  fglm_param_set_prime(param, prime);

  if(nvars == 1){
    /* univariate: the elimination polynomial is the polynomial itself */
    fglm_bms_data_set_prime(data_bms, prime);
    univariate_elim_poly(param, matrix, data_bms, matrix->ncols);
    return (param->elim->length - 1 != deg_init);
  }

  const long sz = matrix->ncols * matrix->nrows;
  const long nb = initialize_fglm_data(matrix, data_fglm, prime, sz, block_size);

  if(info_level){
    fprintf(VERBSTREAM, "[%u, %u], Dense / Total = %.2f%%\n",
            matrix->ncols, matrix->nrows,
            100*((double)matrix->nrows / (double)matrix->ncols));
    fprintf(VERBSTREAM, "Density of non-trivial part %.2f%%\n",
            100-100*(float)nb/(float)sz);
  }

  const ulong dimquot = (matrix->ncols);

#if DEBUGFGLM > 0
  print_vec(ERRSTREAM, data_fglm->vecinit, matrix->ncols);
  print_vec(ERRSTREAM, data_fglm->res, 2 * block_size * matrix->ncols);
  fprintf(ERRSTREAM, "\n");
#endif

  double st_fglm = realtime();

  //////////////////////////////////////////////////////////////////

  /* early termination: first check after 2 degelim + margin points,
   * degelim being the degree of the minimal polynomial on the first prime;
   * if the degree differs here, the usual checks follow (none if
   * degelim = D, as 2 D + margin points are never reached) */
  fglm_bms_data_set_prime(data_bms, prime);
  const szmat_t margin = FGLM_ET_MARGIN;
  fglm_et_t et = {data_bms->BMS, margin, margin, 0, 0.0, 0.0};
  if(degelim > 0){
    et.next = 2 * degelim + margin;
  }
  generate_sequence_verif(matrix, data_fglm, block_size, dimquot,
                          squvars, linvars, nvars, prime, st, &et);
  //////////////////////////////////////////////////////////////////

  if(info_level){
    double nops = 2 * (matrix->nrows/ 1000.0) * (matrix->ncols / 1000.0)  * (matrix->ncols / 1000.0);
    double rt_fglm = realtime()-st_fglm;
    fprintf(VERBSTREAM, "Time spent to generate sequence (elapsed): %.2f sec (%.2f Gops/sec)\n", rt_fglm, nops / rt_fglm);
  }

  st_fglm = realtime();

  compute_minpoly_et(param, data_bms, dimquot);

  if(info_level){
    fprintf(VERBSTREAM, "Time spent to compute eliminating polynomial (elapsed): %.2f sec\n",
            realtime()-st_fglm);
  }
  if(param->elim->length-1 != deg_init){
    if(info_level){
      fprintf(VERBSTREAM, "Warning: Degree of elim poly = %ld\n", param->elim->length-1);
    }
    return 1;
  }

  if (dimquot == (long unsigned int)(param->degelimpol)) {

    if(compute_parametrizations(param, data_fglm, data_bms,
				dimquot, block_size,
				nlins, linvars, lineqs,
				nvars) == 0){

      fprintf(ERRSTREAM, "Matrix is not invertible (there should be a bug)\n");
      exit(1);
    }

  } else {
    /* parametrization of the radical */
    compute_parametrizations_non_shape_position_case(param,
                                                     data_fglm,
                                                     data_bms,
                                                     dimquot,
                                                     block_size,
                                                     nlins, linvars,
                                                     lineqs,
                                                     squvars,
                                                     nvars, prime,
                                                     1);
  }
  return 0;
}

static inline void guess_minpoly_colon(param_t *param,
				       fglm_data_t *data,
				       fglm_bms_data_t *data_bms,
				       long dimquot,
				       long tentative_degree,
				       uint32_t *lineqs,
				       long nvars,
				       long *dim)
{
  compute_elim_poly(data, data_bms, tentative_degree);
  if(dimquot > 1){
    *dim = make_square_free_elim_poly_colon(param, data_bms);
  }
  else{
    nmod_poly_fit_length(param->elim, 2);
    param->elim->length = 2;
    param->elim->coeffs[1] = 1;
    param->elim->coeffs[0] = lineqs[nvars*(nvars+1)-1];
    *dim = 1;
  }
}

static inline void
guess_sequence_colon(sp_matfglmcol_t *matrix, fglm_data_t * data,
		     CF_t * leftvec, CF_t ** leftvecparam,
		     szmat_t block_size, long dimquot, mod_t prime,
		     param_t * param, fglm_bms_data_t * data_bms,
             uint32_t *lineqs, const long nvars,
		     long *dim_ptr, md_t *st)
{
  uint64_t * data_backup = (uint64_t *) malloc (2 * matrix->ncols * sizeof(uint64_t));

  uint64_t acc = 0;
  uint64_t * accparam = (uint64_t *) calloc (2 * (nvars-1),sizeof(uint64_t));
  for(szmat_t j = 0; j < matrix->ncols; j++){
    acc = (acc + (((uint64_t)leftvec[j]) * data->vecinit[j])) % prime;
    for (szmat_t k = 1; k < block_size /*2*(nvars-1)*/; k++) {
      accparam[k-1] = (accparam[k-1] + (((uint64_t)leftvecparam[k-1][j]) * data->vecinit[j])) % prime;
    }
  }
  data->res[0] = acc;
  for (szmat_t k = 1; k < block_size; k++) {
    data->res[k] = accparam[k-1];
  }
  data->pts[0] = acc;
  data_backup[0] = acc;

  szmat_t i = 1;
  szmat_t tentative_degree =  MIN (4,matrix->ncols);
  /* printf ("tentative degree = %d\n",tentative_degree); */
  while (i <= 2*tentative_degree-1) {
    sparse_mat_fglm_colon_mult_vec(data->vvec, matrix,
				   data->vecinit, data->vecmult,
				   prime, st);
    /* printf ("sparse_mat\n"); */
#if DEBUGFGLM > 1
    print_vec(ERRSTREAM, data->vvec, matrix->ncols);
#endif

    CF_t *tmp = data->vecinit;
    data->vecinit = data->vvec;
    data->vvec = tmp;
    /* data->res[i*block_size] = data->vecinit[0]; */
    acc = 0;
    for (long k = 1; k < block_size/*2*(nvars-1)*/; k++) {
      accparam[k-1] = 0;
    }
    for(szmat_t j = 0; j < matrix->ncols; j++){
      acc = (acc + (((uint64_t)leftvec[j]) * data->vecinit[j])) % prime;
      for (long k = 1; k < block_size /*2*(nvars-1)*/; k++) {
	accparam[k-1] = (accparam[k-1] + (((uint64_t)leftvecparam[k-1][j]) * data->vecinit[j])) % prime;
      }
    }
    data->res[i*block_size]= acc;
    for (szmat_t k = 1; k < block_size; k++) {
      data->res[i*block_size + k] = accparam[k-1];
    }
    data->pts[i] = acc;
    data_backup[i] = acc;

#if DEBUGFGLM > 1
    print_vec(VERBSTREAM, data->res, 2*block_size * matrix->ncols);
#endif

#if DEBUGFGLM > 2
    fprintf(ERRSTREAM, "res = ");
    print_vec(VERBSTREAM, data->res+i*matrix->ncols, matrix->ncols);
#endif
    if (i == 2*tentative_degree-1) {
      /* printf ("guessing min poly\n"); */
      guess_minpoly_colon(param, data, data_bms, dimquot, tentative_degree,
                          lineqs, nvars, dim_ptr);
      if (*dim_ptr < tentative_degree) {
	/* printf ("degree ok!\n"); */
	free (data_backup);
	break;
      } else {
	nmod_berlekamp_massey_set_prime (data_bms->BMS,prime);
	memcpy (data->pts,data_backup,i * sizeof(CF_t));
	tentative_degree = MIN (3 * (*dim_ptr),matrix->ncols);
	/* printf ("tentative degree = %d\n",tentative_degree); */
      }
    }
    i++;
  }
}

param_t *nmod_fglm_guess_colon(sp_matfglmcol_t *matrix,
			       const mod_t prime,
			       CF_t *leftvec,
			       CF_t **leftvecparam,
			       const nvars_t nvars,
			       const nvars_t nlins,
			       nvars_t *linvars,
			       uint32_t *lineqs,
			       nvars_t *squvars,
			       const int info_level,
			       md_t *st){
  MSOLVE_SIMD_DISPATCH(nmod_fglm_guess_colon, (matrix, prime, leftvec,
                       leftvecparam, nvars, nlins, linvars, lineqs, squvars,
                       info_level, st));
#if DEBUGFGLM > 0
  fprintf(ERRSTREAM, "prime = %u\n", prime);
#endif

#if DEBUGFGLM >= 1
  FILE *fmat = fopen("/tmp/matrix.fglm", "wb");
  display_fglm_colon_matrix(fmat, matrix);
  fclose(fmat);
#endif
  /* 1147878294 */
  if(prime >= FGLM_SPARSE_MAX_PRIME){
    fprintf(ERRSTREAM, "Prime %u is too large.\n", prime);
    fprintf(ERRSTREAM, "One needs to use update linear algebra fglm functions\n");
    return NULL;
  }



  /* szmat_t block_size = nvars-nlins; //taille de bloc dans data->res */
  szmat_t block_size = 2*nvars-1; //taille de bloc dans data->res
  /* for storing sequences terms we need to keep */
  fglm_data_t *data = allocate_fglm_data(matrix->nrows, matrix->ncols, 2*nvars-1);

  param_t *param = allocate_fglm_param(prime, nvars);


  long sz = matrix->ncols * matrix->nrows;
  long nb = initialize_fglm_colon_data(matrix, data, prime, sz, block_size);

  if(info_level){
    fprintf(VERBSTREAM, "[%u, %u], Dense / Total = %.2f%%\n",
            matrix->ncols, matrix->nrows,
            100*((double)matrix->nrows / (double)matrix->ncols));
    fprintf(VERBSTREAM, "Density of non-trivial part %.2f%%\n",
            100-100*(float)nb/(float)sz);
  }
  ulong dimquot = (matrix->ncols);
  //Berlekamp-Massey data
  fglm_bms_data_t *data_bms = allocate_fglm_bms_data(dimquot, prime);
#if DEBUGFGLM > 1
  print_vec(ERRSTREAM, data->vecinit, matrix->ncols);
  print_vec(ERRSTREAM, data->res, 2 * block_size * matrix->ncols);
  fprintf(ERRSTREAM, "\n");
#endif
  long dim=0;
  double st0 = omp_get_wtime();

  //////////////////////////////////////////////////////////////////
  /* generate_sequence(matrix, data, block_size, dimquot, prime, st); */
  /* generate_sequence_verif(matrix, data, block_size, dimquot, */
  /* 			  squvars, linvars, nvars, prime, st); */
  /* printf ("guess\n"); */
  guess_sequence_colon(matrix, data, leftvec, leftvecparam, block_size, dimquot,
                       prime, param, data_bms, lineqs, nvars, &dim, st);
  /* printf ("guessed\n"); */
  //////////////////////////////////////////////////////////////////

  if(info_level){
    fprintf(VERBSTREAM,"Time spent to generate sequence\n");
    fprintf(VERBSTREAM,"and compute eliminating polynomial (elapsed): %.2f sec\n",
            omp_get_wtime()-st0);
    fprintf(VERBSTREAM, "Elimination done.\n");
  }

  /* nmod_poly_fprint_pretty(ERRSTREAM, param->elim, "x"); fprintf(VERBSTREAM,"\n"); */

  //////////////////////////////////////////////////////////////////

  // Now we compute the parametrizations of the radical
  int right_param= compute_parametrizations_colon(param,
						  data,
						  data_bms,
						  block_size,
						  nlins, linvars,
						  lineqs, squvars,
						  nvars, prime,
						  1);
  if (right_param == 0) {
    fprintf(ERRSTREAM, "Matrix is not invertible (there should be a bug)\n");
    free_fglm_bms_data(data_bms);
    free_fglm_data(data);
    return NULL;
  } else {
    if (right_param == 1) {
      if(info_level){
	fprintf(VERBSTREAM,
		"Colon ideal not in generic position, parametrizations are not correct\n");
      }
    }
    else {
      if (right_param < nvars) {
	if (info_level){
	  fprintf(VERBSTREAM, "Only the first %d parametrizations of ",right_param-1);
	  fprintf(VERBSTREAM, "the colon ideal are correct\n");
	}
      }
    }
  }
  if(info_level){
    fprintf(VERBSTREAM, "Time spent to compute parametrizations (elapsed): %.2f sec\n",
            omp_get_wtime()-st0);
    fprintf(VERBSTREAM, "Parametrizations done.\n");
  }
  free_fglm_bms_data(data_bms);
  free_fglm_data(data);
  /* printf ("free fglm\n"); */
  return param;
}

