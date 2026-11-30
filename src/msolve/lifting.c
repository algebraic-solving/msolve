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

#include "streams.h"

#ifndef MAX
#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#endif
#include "msolve-data.h"
#include<flint/fmpz.h>
#include<flint/fmpq.h>
#include<flint/fmpz_mat.h>
#include<flint/fmpz_lll.h>

/* rational reconstruction of u mod m with bounds N, D through FLINT
   (half-gcd based) instead of the quadratic Euclidean algorithm;
   u is assumed to be reduced modulo m */
static int flint_rrec(mpz_t n, mpz_t d, const mpz_t u, const mpz_t m,
                      const mpz_t N, const mpz_t D){
  fmpz_t fu, fm, fN, fD;
  fmpq_t q;
  fmpz_init(fu); fmpz_init(fm); fmpz_init(fN); fmpz_init(fD);
  fmpq_init(q);
  fmpz_set_mpz(fu, u);
  fmpz_set_mpz(fm, m);
  fmpz_set_mpz(fN, N);
  fmpz_set_mpz(fD, D);
  int b = fmpq_reconstruct_fmpz_2(q, fu, fm, fN, fD);
  if(b){
    fmpz_get_mpz(n, fmpq_numref(q));
    fmpz_get_mpz(d, fmpq_denref(q));
  }
  fmpq_clear(q);
  fmpz_clear(fu); fmpz_clear(fm); fmpz_clear(fN); fmpz_clear(fD);
  return b;
}

/* FLINT requires 2ND < m */
static int flint_rrec_bounds_ok(const mpz_t m, rrec_data_t rd){
  mpz_mul(rd->tmp, rd->N, rd->D);
  mpz_mul_2exp(rd->tmp, rd->tmp, 1);
  return mpz_cmp(rd->tmp, m) < 0;
}

/* same as ratrecon, through FLINT when the bounds allow it */
static int lift_ratrecon(mpz_t n, mpz_t d, mpz_t u, const mpz_t mod,
                         rrec_data_t rd){
  if(!flint_rrec_bounds_ok(mod, rd)){
    return ratrecon(n, d, u, mod, rd);
  }
  mpz_mod(u, u, mod);
  return flint_rrec(n, d, u, mod, rd->N, rd->D);
}

/* same as ratreconwden, through FLINT when the bounds allow it */
static int lift_ratreconwden(mpz_t n, mpz_t d, mpz_t u, const mpz_t mod,
                             const mpz_t gden, rrec_data_t rd){
  if(!flint_rrec_bounds_ok(mod, rd)){
    return ratreconwden(n, d, u, mod, gden, rd);
  }
  mpz_mod(u, u, mod);
  mpz_mul(rd->r1, u, gden);
  mpz_mod(rd->r1, rd->r1, mod);
  return flint_rrec(n, d, rd->r1, mod, rd->N, rd->D);
}

static inline void copy_modular_matrix(trace_det_fglm_mat_t trace_det,
        sp_matfglm_t **mod_mat, uint32_t newalloc, mp_limb_t prime){
    deg_t nrows = (*mod_mat)->nrows;
    deg_t ncols = (*mod_mat)->ncols;
    size_t sz = nrows * ncols;
    if(trace_det->num_mat == trace_det->mat_alloc ){
        int32_t old_alloc = trace_det->mat_alloc;
        trace_det->mat_alloc += newalloc;
        size_t sz2 = sz * trace_det->mat_alloc;

        int32_t *tmp = (int32_t *)realloc(trace_det->modular_matrices,
                sz2 * sizeof(int32_t));
        if(tmp == NULL){
            fprintf(ERRSTREAM, "Problem when allocating modular matrices (amount = %zu)\n", trace_det->mat_alloc * sz);
            exit(1);
        }
        for(int64_t i = sz*old_alloc; i < sz2; i++){
            tmp[i] = 0;
        }
        trace_det->modular_matrices = tmp;
        trace_det->primes = flint_realloc(trace_det->primes,
                trace_det->mat_alloc * sizeof(mp_limb_t));
    }

    for(int64_t i = 0; i < sz; i++){
        trace_det->modular_matrices[(trace_det->num_mat) * sz + i] = (*mod_mat)->dense_mat[i];
    }
    trace_det->num_mat++;
    trace_det->primes[trace_det->num_primes] = prime;
    trace_det->num_primes++;
}


static inline void trace_det_initset(trace_det_fglm_mat_t trace_det,
                                     uint32_t trace_mod, uint32_t det_mod,
                                     uint32_t tridx, uint32_t detidx,
                                     sp_matfglm_t **mod_mat,
                                     int lift_matrix,
                                     int nlins,
                                     int32_t nv,
                                     uint32_t **lineqs_ptr,
                                     uint32_t newalloc,
                                     mp_limb_t prime) {
  mpz_init_set_ui(trace_det->trace_crt, trace_mod);
  mpz_init_set_ui(trace_det->det_crt, det_mod);
  mpz_init_set_ui(trace_det->trace_num, 0);
  mpz_init_set_ui(trace_det->trace_den, 1);
  mpz_init_set_ui(trace_det->det_num, 0);
  mpz_init_set_ui(trace_det->det_den, 1);
  mpz_init(trace_det->tmp);
  trace_det->check_trace = 0;
  trace_det->check_det = 0;
  trace_det->done_trace = 0;
  trace_det->done_det = 0;
  trace_det->trace_idx = tridx;
  trace_det->det_idx = detidx;

  trace_det->lift_matrix = lift_matrix;
  trace_det->nlins = nlins;
  trace_det->nv = nv;
  if(nlins && lift_matrix){
     trace_det->lin_lifted = 0;
  }
  else{
     trace_det->lin_lifted = 2;
  }
  trace_det->crt_linear_forms = allocate_crt_linear_forms(nlins, nv, lineqs_ptr);
  trace_det->mpq_linear_forms = allocate_mpq_linear_forms(nlins, nv);
  trace_det->mpz_linear_forms = mpz_linear_forms_allocate(nlins, nv);

  uint32_t nrows = (*mod_mat)->nrows;
  uint32_t ncols = (*mod_mat)->ncols;

  if(lift_matrix){
      trace_det->triv_idx = (szmat_t*)malloc((ncols - nrows) * sizeof(szmat_t));
      for(szmat_t i = 0; i < ncols - nrows; i++){
          trace_det->triv_idx[i] = (*mod_mat)->triv_idx[i];
      }
      trace_det->triv_pos = (szmat_t*)malloc((ncols - nrows) * sizeof(szmat_t));
      for(szmat_t i = 0; i < ncols - nrows; i++){
          trace_det->triv_pos[i] = (*mod_mat)->triv_pos[i];
      }
      trace_det->dense_idx = (szmat_t*)malloc(nrows * sizeof(szmat_t));
      for(szmat_t i = 0; i < nrows; i++){
          trace_det->dense_idx[i] = (*mod_mat)->dense_idx[i];
      }
      trace_det->dst = (szmat_t*)malloc(nrows * sizeof(szmat_t));
      for(szmat_t i = 0; i < nrows; i++){
          trace_det->dst[i] = (*mod_mat)->dst[i];
      }
  }
  else{
      trace_det->triv_idx = NULL;
      trace_det->dense_idx = NULL;
      trace_det->triv_pos = NULL;
      trace_det->dst = NULL;
  }
  trace_det->nrows = nrows;
  trace_det->ncols = ncols;
  trace_det->nlifted = 0;
  trace_det->w_checked = 0;
  trace_det->matmul_indices = (uint64_t *)malloc(nrows * sizeof(uint64_t));
  for(uint32_t i = 0; i < nrows; i++){
      trace_det->matmul_indices[i] = 0;
      uint64_t tmp = i*((*mod_mat)->ncols);
      for(uint32_t j = 0; j < (*mod_mat)->ncols; j++){
          if((*mod_mat)->dense_mat[tmp+j] != 0){
              trace_det->matmul_indices[i] = tmp + j;
              break;
          }
      }
  }
  trace_det->matmul_wcrt = (mpz_t *)malloc(nrows * sizeof(mpz_t));
  for(uint32_t i = 0; i < nrows; i++){
      mpz_init_set_ui(trace_det->matmul_wcrt[i], (*mod_mat)->dense_mat[trace_det->matmul_indices[i]]);
  }
  trace_det->matmul_wqq = (mpz_t *)malloc(2 * nrows * sizeof(mpz_t));
  for(uint32_t i = 0; i < 2 * nrows; i++){
      mpz_init(trace_det->matmul_wqq[i]);
  }
  trace_det->done_coeffs = (int16_t *)calloc(nrows, sizeof(int16_t));
  trace_det->check_coeffs = (int16_t *)calloc(nrows, sizeof(int16_t));
  if(!lift_matrix){
      trace_det->mat_alloc = 0;
      trace_det->num_mat = 0;
      trace_det->modular_matrices = NULL;
      trace_det->primes = NULL;
      trace_det->num_primes = 0;
      trace_det->residues = NULL;
  }
  else{
      trace_det->mat_alloc = 4;
      trace_det->num_mat = 0;
      trace_det->modular_matrices = (int32_t *)malloc(trace_det->mat_alloc * nrows * ncols * sizeof(int32_t) );
      trace_det->primes = flint_malloc(trace_det->mat_alloc * sizeof(mp_limb_t));
      trace_det->num_primes = 0;
      trace_det->residues = NULL;
      copy_modular_matrix(trace_det, mod_mat, newalloc, prime);
  }
  trace_det->mat_lifted = 0;
  trace_det->f4_batch = 1;
  if(lift_matrix){
      trace_det->mat_denoms = (mpz_t *)malloc(nrows * sizeof(mpz_t));
      for(int32_t i = 0; i < nrows; i++){
          mpz_init(trace_det->mat_denoms[i]);
      }
      trace_det->dense_mat = malloc(nrows * ncols * sizeof(mpz_t));
      for(int32_t i = 0; i < nrows; i++){
          int32_t sz = i*ncols;
          for(int32_t j = 0; j < ncols; j++){
              mpz_init(trace_det->dense_mat[sz + j]);
          }
      }
  }
  else{
      trace_det->mat_denoms = NULL;
      trace_det->dense_mat = NULL;
  }
}

/* gives up -L (see check_lifted_data): the lifted matrix, the modular
 * matrices kept to lift it and the data of its sparse structure are
 * freed, and the rest of the computation goes on as without -L
 * (lift_matrix = 0); mat_lifted = -1 keeps every prime running F4 */
static inline void trace_det_give_up_lifting(trace_det_fglm_mat_t trace_det) {
  if(!trace_det->lift_matrix){
    return;
  }
  free(trace_det->triv_idx);
  free(trace_det->dense_idx);
  free(trace_det->triv_pos);
  free(trace_det->dst);
  trace_det->triv_idx = NULL;
  trace_det->dense_idx = NULL;
  trace_det->triv_pos = NULL;
  trace_det->dst = NULL;
  free(trace_det->modular_matrices);
  trace_det->modular_matrices = NULL;
  const int32_t nrows = trace_det->nrows;
  const int64_t ncols = trace_det->ncols;
  for(int32_t i = 0; i < nrows; i++){
    mpz_clear(trace_det->mat_denoms[i]);
  }
  free(trace_det->mat_denoms);
  trace_det->mat_denoms = NULL;
  for(int64_t i = 0; i < (int64_t)nrows * ncols; i++){
    mpz_clear(trace_det->dense_mat[i]);
  }
  free(trace_det->dense_mat);
  trace_det->dense_mat = NULL;
  trace_det->mat_lifted = -1;
  trace_det->lift_matrix = 0;
}

static inline void trace_det_clear(trace_det_fglm_mat_t trace_det) {
  int lift_matrix = trace_det->lift_matrix;
  mpz_clear(trace_det->trace_crt);
  mpz_clear(trace_det->det_crt);
  mpz_clear(trace_det->trace_num);
  mpz_clear(trace_det->trace_den);
  mpz_clear(trace_det->det_num);
  mpz_clear(trace_det->det_den);
  mpz_clear(trace_det->tmp);

  int32_t nlins = trace_det->nlins;
  int32_t nv = trace_det->nv;

  if(lift_matrix){
      free(trace_det->triv_idx);
      free(trace_det->dense_idx);
      free(trace_det->triv_pos);
      free(trace_det->dst);
  }
  mpz_linear_forms_clear(trace_det->mpz_linear_forms, nlins, nv);
  crt_linear_forms_clear(trace_det->crt_linear_forms, nlins, nv);
  mpq_linear_forms_clear(trace_det->mpq_linear_forms, nlins, nv);

  uint32_t nrows = trace_det->nrows;
  for(uint32_t i = 0; i < nrows; i++){
      mpz_clear(trace_det->matmul_wcrt[i]);
      mpz_clear(trace_det->matmul_wqq[2 * i]);
      mpz_clear(trace_det->matmul_wqq[2 * i + 1]);
  }
  free(trace_det->matmul_wcrt);
  free(trace_det->matmul_wqq);
  free(trace_det->matmul_indices);
  free(trace_det->done_coeffs);
  free(trace_det->check_coeffs);
  free(trace_det->modular_matrices);
  flint_free(trace_det->primes);
  if(lift_matrix){
      int32_t nrows = trace_det->nrows;
      int32_t ncols = trace_det->ncols;
      for(int32_t i = 0; i < nrows; i++){
          mpz_clear(trace_det->mat_denoms[i]);
      }
      free(trace_det->mat_denoms);
      for(int32_t i = 0; i < nrows; i++){
          int32_t sz = i*ncols;
          for(int32_t j = 0; j < ncols; j++){
              mpz_clear(trace_det->dense_mat[sz + j]);
          }
      }
      free(trace_det->dense_mat);
  }
}

static inline void crt_lift_dense_rows(mpz_t *rows, uint32_t *mod_rows,
                                       const uint64_t start, const uint64_t end,
                                       mpz_t modulus, mpz_t prod, int32_t prime,
                                       mpz_t tmp, const int nthrds) {
  len_t i;
  for (i = start; i < end; i++) {
    mpz_CRT_ui(rows[i], rows[i], modulus, mod_rows[i], prime, prod, tmp, 0);
  }
}

static inline void crt_lift_trace_det(trace_det_fglm_mat_t trace_det,
                                      uint32_t trace_mod, uint32_t det_mod,
                                      sp_matfglm_t *mod_mat,
                                      uint32_t *lineqs,
                                      param_t *nmod_param,
                                      mpz_t modulus, mpz_t prod,
                                      uint32_t prime,
                                      int nthrds
                                      ) {
  mpz_CRT_ui(trace_det->trace_crt, trace_det->trace_crt, modulus, trace_mod,
             prime, prod, trace_det->tmp, 0);
  mpz_CRT_ui(trace_det->det_crt, trace_det->det_crt, modulus, det_mod, prime,
             prod, trace_det->tmp, 0);

  int32_t nlins = trace_det->nlins;
  int32_t lin_lifted = trace_det->lin_lifted;

  if (nlins && (lin_lifted) < 2) {
      for (int32_t i = 0; i < nlins; i++) {
          crt_lift_dense_rows(trace_det->crt_linear_forms + i * (nmod_param->nvars + 1),
                          lineqs + i * (nmod_param->nvars + 1), 0,
                          nmod_param->nvars + 1, modulus, prod, prime,
                          trace_det->tmp, nthrds);
      }
  }

  for(uint32_t i = trace_det->w_checked; i < mod_mat->nrows; i++){
      mpz_CRT_ui(trace_det->matmul_wcrt[i], trace_det->matmul_wcrt[i], modulus,
                 mod_mat->dense_mat[trace_det->matmul_indices[i]], prime, prod,
                 trace_det->tmp, 0);
  }
}

static inline void build_linear_forms(mpz_t *mpz_linear_forms,
                                      mpz_t *mpq_linear_forms, uint32_t sz,
                                      int nlins) {
  mpz_t lcm;
  mpz_init(lcm);
  for (int i = 0; i < nlins; i++) {
    mpz_set_ui(lcm, 1);
    int32_t nc = i * sz;
    int32_t nc2 = i * (sz + 1);
    for (int32_t j = 0; j < sz; j++) {
      mpz_lcm(lcm, lcm, mpq_linear_forms[2 * nc + 2 * j + 1]);
    }
    for (int32_t j = 0; j < sz; j++) {
      mpz_mul(mpz_linear_forms[nc2 + j], mpq_linear_forms[2 * nc + 2 * j], lcm);
      mpz_divexact(mpz_linear_forms[nc2 + j], mpz_linear_forms[nc2 + j],
                   mpq_linear_forms[2 * nc + 2 * j + 1]);
    }
    mpz_set(mpz_linear_forms[nc2 + sz], lcm);
  }
#ifdef DEBUGLIFTMAT
  for (int i = 0; i < nlins; i++) {
    int32_t nc = i * sz;
    int32_t nc2 = i * (sz + 1);
    fprintf(ERRSTREAM, " ===> (%d, %d) ", nc, sz);
    mpz_out_str(ERRSTREAM, 10, mpz_linear_forms[nc2 + sz]);
    fprintf(ERRSTREAM, "\n");
    for (int j = 0; j < sz; j++) {
      mpz_out_str(ERRSTREAM, 10, mpz_linear_forms[nc2 + j]);
      fprintf(ERRSTREAM, " / ");
      mpz_out_str(ERRSTREAM, 10, mpz_linear_forms[nc2 + sz]);
      fprintf(ERRSTREAM, ", ");
    }
    fprintf(ERRSTREAM, "\n");
  }
#endif
  mpz_clear(lcm);
}


static inline int rat_recon_array(mpz_t *res, mpz_t *crt, int32_t sz,
                                  mpz_t modulus, rrec_data_t rdata) {
  for (int i = 0; i < sz; i++) {
    int b = lift_ratrecon(res[2 * i], res[2 * i + 1], crt[i], modulus, rdata);
    if (b == 0)
      return 0;
  }
  return 1;
}

static inline int rat_recon_trace_det(trace_det_fglm_mat_t trace_det,
                                      rrec_data_t recdata, mpz_t modulus,
                                      mpz_t rnum, mpz_t rden, mpz_t gden) {

    if(trace_det->done_det > 1 && trace_det->done_trace > 1){
        return 1;
    }

    /* rational reconstruction of linear forms */
    mpz_t *mpq_linear_forms = trace_det->mpq_linear_forms;
    mpz_t *crt_linear_forms = trace_det->crt_linear_forms;
    mpz_t *mpz_linear_forms = trace_det->mpz_linear_forms;
    int32_t nv = trace_det->nv;
    if (trace_det->nlins && trace_det->lin_lifted < 2) {
        int boo = 0;
        for (int i = 0; i < trace_det->nlins; i++) {
            boo = rat_recon_array(mpq_linear_forms + (2 * i * (nv + 1)),
                        crt_linear_forms + (i * (nv + 1)),
                        nv + 1, modulus, recdata);
            if (boo == 0)
                break;
        }
        if (boo) {
            build_linear_forms(mpz_linear_forms, mpq_linear_forms,
                       nv + 1, trace_det->nlins);
            trace_det->lin_lifted = 1;
        }
    }
    if(trace_det->nlins && trace_det->lin_lifted < 2){
        return 0;
    }

    /* rational reconstruction of witness coefficients for mul mat */
    /* not applied once the multiplication matrix is lifted */
    mpz_t gcd;
    mpz_init(gcd);
    int nlifted = trace_det->w_checked;
    for(int32_t i = trace_det->w_checked; i < trace_det->nrows; i++){
        int b = lift_ratreconwden(rnum, rden, trace_det->matmul_wcrt[i], modulus, gden, recdata);
        if(b == 1){
            mpz_set(trace_det->matmul_wqq[2*i], rnum);
            mpz_set(trace_det->matmul_wqq[2*i + 1], rden);
            mpz_mul(trace_det->matmul_wqq[2*i + 1], trace_det->matmul_wqq[2*i + 1],
                    gden);
            mpz_gcd(gcd, trace_det->matmul_wqq[2*i], trace_det->matmul_wqq[2*i + 1]);
            mpz_divexact(trace_det->matmul_wqq[2*i + 1],
                    trace_det->matmul_wqq[2*i + 1], gcd);
            mpz_divexact(trace_det->matmul_wqq[2*i],
                    trace_det->matmul_wqq[2*i], gcd);
            nlifted++;
        }
        else{
            break;
        }
    }
    trace_det->nlifted = nlifted;

    /* rational reconstruction of witness coefficients in eliminating polynomial
     * */
    int trace_rec = 0;
    if(trace_det->done_trace < 2){
    int b =
        lift_ratreconwden(rnum, rden, trace_det->trace_crt, modulus, gden, recdata);
    if (b == 1) {
      mpz_set(trace_det->trace_num, rnum);
      mpz_set(trace_det->trace_den, rden);

      mpz_mul(trace_det->trace_den, trace_det->trace_den, gden);
      mpz_gcd(gcd, trace_det->trace_num, trace_det->trace_den);
      mpz_divexact(trace_det->trace_num, trace_det->trace_num, gcd);
      mpz_divexact(trace_det->trace_den, trace_det->trace_den, gcd);
      trace_det->done_trace = 1;
      trace_rec = 1;
    } else {
        trace_det->done_trace = 0;
        mpz_clear(gcd);
        return 0;
    }
    }

    if(trace_det->done_det < 2 && trace_det->done_trace){
        if(trace_rec){
        }
        int b = lift_ratreconwden(rnum, rden, trace_det->det_crt, modulus, gden, recdata);

        if (b == 1) {
          mpz_set(trace_det->det_num, rnum);
          mpz_set(trace_det->det_den, rden);
          mpz_mul(trace_det->det_den, trace_det->det_den, gden);
          mpz_gcd(gcd, trace_det->det_num, trace_det->det_den);
          mpz_divexact(trace_det->det_num, trace_det->det_num, gcd);
          mpz_divexact(trace_det->det_den, trace_det->det_den, gcd);
          trace_det->done_det = 1;
        } else {
          mpz_set_ui(gden, 1);
          trace_det->done_det = 0;
          mpz_clear(gcd);
          return 0;
         }
    }
    mpz_clear(gcd);
    return 1;
}

static inline int check_trace(trace_det_fglm_mat_t trace_det,
                              uint32_t trace_mod, uint32_t prime) {

  uint32_t lc = mpz_fdiv_ui(trace_det->trace_den, prime);
  lc = mod_p_inverse_32(lc, prime);

  uint64_t c = mpz_fdiv_ui(trace_det->trace_num, prime);
  c *= lc;
  c = c % prime;

  return (c == trace_mod);
}

static inline int check_det(trace_det_fglm_mat_t trace_det, uint32_t det_mod,
                            uint32_t prime) {

  uint32_t lc = mpz_fdiv_ui(trace_det->det_den, prime);
  lc = mod_p_inverse_32(lc, prime);

  uint64_t c = mpz_fdiv_ui(trace_det->det_num, prime);
  c *= lc;
  c = c % prime;

  return (c == det_mod);
}

static inline int check_lifted_coeff(mpz_t num, mpz_t den,
        uint32_t mod, uint32_t prime){
  uint32_t lc = mpz_fdiv_ui(den, prime);
  lc = mod_p_inverse_32(lc, prime);

  uint64_t c = mpz_fdiv_ui(num, prime);
  c *= lc;
  c = c % prime;

  return (c == mod);
}

/* 1 if the n lifted coefficients num[0], ..., num[n-1] with denominator
 * den agree with mod[0], ..., mod[n-1] modulo prime, 0 if not, -1 if den
 * vanishes modulo prime (they cannot be checked); the inverse of den is
 * computed once */
static inline int check_lifted_row(mpz_t *num, mpz_t den, const uint32_t *mod,
        const int64_t n, const uint32_t prime){
  const uint32_t d = mpz_fdiv_ui(den, prime);
  if(d == 0){
    return -1;
  }
  const uint64_t inv = mod_p_inverse_32(d, prime);
  for(int64_t j = 0; j < n; j++){
    const uint64_t c = mpz_fdiv_ui(num[j], prime);
    if((c * inv) % prime != mod[j]){
      return 0;
    }
  }
  return 1;
}

static inline int check_trace_det_data(trace_det_fglm_mat_t trace_det,
        deg_t *maxrec,
        uint32_t trace_mod,
        uint32_t det_mod,
        uint32_t *modular_linear_forms,
        sp_matfglm_t *mod_mat,
        int32_t prime,
        int lift_matrix){
  //checks if trace is lifted
  if (trace_det->done_trace && trace_det->done_trace < 2) {
    if (check_trace(trace_det, trace_mod, prime)) {
        trace_det->done_trace++;
        *maxrec = trace_det->trace_idx;
    }
    else{
        trace_det->done_trace = 0;
    }
  }
  //checks if det is lifted
  if (trace_det->done_det && trace_det->done_det < 2) {
    if (check_det(trace_det, det_mod, prime)) {
        trace_det->done_det++;
        *maxrec = trace_det->det_idx;
    }
    else{
        trace_det->done_det = 0;
    }
  }
  if(lift_matrix && trace_det->nlins && trace_det->lin_lifted < 2){
      if(trace_det->lin_lifted < 2){
          nvars_t sz = trace_det->nv + 1;
          for(int i = 0; i < trace_det->nlins; i++){
              mpz_t *lf = trace_det->mpz_linear_forms + (int64_t)i * (sz + 1);
              if(check_lifted_row(lf, lf[sz],
                                  modular_linear_forms + (int64_t)i * sz,
                                  sz, prime) != 1){
                  trace_det->lin_lifted = 0;
                  return 0;
              }
          }
          trace_det->lin_lifted = 2;
      }
  }
  if(lift_matrix && trace_det->w_checked < trace_det->nlifted){
      int64_t sz = trace_det->nrows * trace_det->ncols * (trace_det->num_mat - 1);
      int32_t nr = trace_det->w_checked;
      for(deg_t i = trace_det->w_checked; i < trace_det->nlifted; i++){
          if(check_lifted_coeff(trace_det->matmul_wqq[2*i],
                  trace_det->matmul_wqq[2*i+1],
                  trace_det->modular_matrices[sz + trace_det->matmul_indices[i]], prime)){
              trace_det->done_coeffs[i]++;
              if(trace_det->done_coeffs[i] > 0){
                 nr++;
              }
          }
          else{
             trace_det->done_coeffs[i] = 0;
             break;
          }
      }
      return nr;
  }
  return 0;
}

/* 1 if the lifted linear forms and matrix (those with state 2) agree with
 * the ones given by F4 modulo prime; 0 also when the denominator of a
 * lifted row or linear form vanishes modulo prime, since its coefficients
 * cannot be checked: a wrong lifted matrix would otherwise pass the check
 * when it is only wrong in such rows */
static inline int check_lifted_data(trace_det_fglm_mat_t trace_det,
        sp_matfglm_t *mod_mat, uint32_t *modular_linear_forms,
        uint32_t prime){
  if(trace_det->nlins && trace_det->lin_lifted == 2){
    nvars_t sz = trace_det->nv + 1;
    for(int i = 0; i < trace_det->nlins; i++){
      mpz_t *lf = trace_det->mpz_linear_forms + (int64_t)i * (sz + 1);
      if(check_lifted_row(lf, lf[sz], modular_linear_forms + (int64_t)i * sz,
                          sz, prime) != 1){
        return 0;
      }
    }
  }
  if(trace_det->mat_lifted == 2){
    int32_t nrows = trace_det->nrows;
    int32_t ncols = trace_det->ncols;
    for(int32_t row = 0; row < nrows; row++){
      const int64_t sz = (int64_t)row * ncols;
      if(check_lifted_row(trace_det->dense_mat + sz, trace_det->mat_denoms[row],
                          mod_mat->dense_mat + sz, ncols, prime) != 1){
        return 0;
      }
    }
  }
  return 1;
}

static inline void check_matrix(trace_det_fglm_mat_t trace_det,
        sp_matfglm_t *mod_mat,
        int32_t prime){
    int32_t nrows = trace_det->nrows;
    int32_t ncols = trace_det->ncols;
    for(int32_t row = 0; row < nrows; row++){
        const int64_t sz = (int64_t)row * ncols;
        if(check_lifted_row(trace_det->dense_mat + sz,
                            trace_det->mat_denoms[row],
                            mod_mat->dense_mat + sz, ncols, prime) != 1){
            trace_det->mat_lifted = 0;
            return;
        }
    }
    trace_det->mat_lifted = 2;
}


static inline void mulmat_reconstruct(trace_det_fglm_mat_t trace_det,
        mpz_t modulus){
    int32_t num_primes = trace_det->num_primes;
    fmpz_comb_init(trace_det->comb, trace_det->primes, num_primes);
    fmpz_comb_temp_init(trace_det->comb_temp, trace_det->comb);

    trace_det->residues = flint_malloc(num_primes * sizeof(mp_limb_t));
    int32_t nrows = trace_det->nrows;
    int32_t ncols = trace_det->ncols;
    int32_t sz = nrows * ncols;

    fmpz_t y;
    fmpz_init(y);
    fmpz_t fmodulus;
    fmpz_init(fmodulus);
    fmpq_t res;
    fmpq_init(res);

    fmpz_set_mpz(fmodulus, modulus);
    mpz_t lcm;
    mpz_init(lcm);
    mpz_set_ui(lcm, 1);

    mpq_t rr;
    mpq_init(rr);
    int32_t row = 0;
    int32_t col = 0;
    mpz_t *rowdenoms = (mpz_t *)malloc(ncols * sizeof(mpz_t));
    for(int32_t i = 0; i < ncols; i++){
        mpz_init(rowdenoms[i]);
    }
    int boo = 0;
    for(int32_t elt = 0 ; elt < sz; elt++){
        for(int32_t i = 0; i < num_primes; i++){
            trace_det->residues[i] = (mp_limb_t)trace_det->modular_matrices[i*sz + elt];
        }
        fmpz_multi_CRT_ui(y, trace_det->residues,
                trace_det->comb, trace_det->comb_temp, 0);
        boo = fmpq_reconstruct_fmpz(res, y, fmodulus);
        if(boo == 0) {
            break;
        }
        fmpq_get_mpq(rr, res);
        mpz_lcm(lcm, lcm, mpq_denref(rr));
        mpz_set(trace_det->dense_mat[elt], mpq_numref(rr));
        mpz_set(rowdenoms[col], mpq_denref(rr));
        col++;
        if(col == ncols){
            mpz_set(trace_det->mat_denoms[row], lcm);
            mpz_set_ui(lcm, 1);
            for(int32_t nc = 0; nc < ncols; nc++){
                mpz_divexact(rowdenoms[nc], trace_det->mat_denoms[row],
                        rowdenoms[nc]);
                mpz_mul(trace_det->dense_mat[row*ncols + nc],
                        trace_det->dense_mat[row*ncols + nc],
                        rowdenoms[nc]);
            }
            row++;
            col = 0;
        }
    }

    for(int32_t i = 0; i < ncols; i++){
        mpz_clear(rowdenoms[i]);
    }
    free(rowdenoms);
    fmpz_comb_temp_clear(trace_det->comb_temp);
    fmpz_comb_clear(trace_det->comb);
    flint_free(trace_det->residues);
    fmpz_clear(y);
    fmpq_clear(res);
    fmpz_clear(fmodulus);
    mpz_clear(lcm);
    mpq_clear(rr);
    if(boo){
        trace_det->mat_lifted = 1;
    }
}

void initialize_rrec_data(rrec_data_t recdata) {
  mpz_init(recdata->r0);
  mpz_set_ui(recdata->r0, 0);
  mpz_init(recdata->r1);
  mpz_set_ui(recdata->r1, 0);
  mpz_init(recdata->t0);
  mpz_set_ui(recdata->t0, 0);
  mpz_init(recdata->t1);
  mpz_set_ui(recdata->t1, 0);
  mpz_init(recdata->q);
  mpz_set_ui(recdata->q, 0);
  mpz_init(recdata->tmp);
  mpz_set_ui(recdata->tmp, 0);
  mpz_init(recdata->N);
  mpz_set_ui(recdata->N, 0);
  mpz_init(recdata->D);
  mpz_set_ui(recdata->D, 0);
}

void free_rrec_data(rrec_data_t recdata) {
  mpz_clear(recdata->r0);
  mpz_clear(recdata->r1);
  mpz_clear(recdata->t0);
  mpz_clear(recdata->t1);
  mpz_clear(recdata->q);
  mpz_clear(recdata->tmp);
  mpz_clear(recdata->N);
  mpz_clear(recdata->D);
}
