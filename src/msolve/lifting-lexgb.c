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

/* Reduced lex Gb of a zero-dimensional ideal over Q by multi-modular FGLM:
 *  - learning on a first prime p0: F4, multiplication matrices and FGLM,
 *    recording their trace (fglm_trace_t);
 *  - application on the next primes: traced F4, matrices rebuilt from the
 *    trace (one call to core_nf), FGLM reduced to a linear system;
 *  - lifting: CRT and rational reconstruction with the machinery of
 *    lifting-gb.c (ratrecon_gb), checked on extra primes.
 * Included by msolve.c, after lifting-gb.c. */

#include <flint/fmpz.h>

#define LEXGB_MAX_ATTEMPTS  5   // full restarts (unlucky p0)
#define LEXGB_MAX_BAD      10   // consecutive bad primes before a restart

/* Lex Gb kept for export_lex_groebner instead of printed (gens->lexgb_res):
 * the previous one, if any, is replaced. G and cfs_qq are taken over. */
static void lexgb_res_set(lexgb_res_t *R, fglm_gb_t *G, mpz_t *cfs_qq,
                          const int32_t dim){
  if(R->cfs_qq != NULL){
    for(int32_t i = 0; i < R->gb->nterms; i++){
      mpz_clear(R->cfs_qq[i]);
    }
    free(R->cfs_qq);
  }
  free_fglm_gb(R->gb);
  R->gb = G;
  R->cfs_qq = cfs_qq;
  R->dim = dim;
}

/* the lex Gb [1] */
static fglm_gb_t *lexgb_unit(const int32_t nv, const CF_t fc){
  fglm_gb_t *one = malloc(sizeof(fglm_gb_t));
  one->charac = fc;
  one->nvars = nv;
  one->ngens = 1;
  one->nterms = 1;
  one->lens = malloc(sizeof(int32_t));
  one->exps = calloc(nv, sizeof(int32_t));
  one->cfs  = malloc(sizeof(CF_t));
  one->lens[0] = 1;
  one->cfs[0] = 1;
  return one;
}

/* Lex Gb over Q from its staircase and its lifted coefficients (modgbs is
 * NULL for the leading ideal only), in the order of lexgb_print */
static void lexgb_res_set_qq(lexgb_res_t *R, const fglm_lex_staircase_t *lex,
                             const gb_modpoly_t modgbs){
  const int32_t nv = lex->nvars;
  fglm_gb_t *G = calloc(1, sizeof(fglm_gb_t));
  G->nvars = nv;
  G->ngens = lex->ngens;
  G->lens = malloc((uint64_t)lex->ngens * sizeof(int32_t));
  uint64_t nt = 0;
  for(int32_t j = 0; j < lex->ngens; j++){
    G->lens[j] = 1;
    if(modgbs != NULL){
      for(szmat_t k = 0; k < lex->g_ntail[j]; k++){
        if(mpz_sgn(modgbs->modpolys[j]->cf_qq[k])) G->lens[j]++;
      }
    }
    nt += G->lens[j];
  }
  G->nterms = (int32_t)nt;
  G->exps = malloc(nt * nv * sizeof(int32_t));
  mpz_t *cf = malloc(nt * sizeof(mpz_t));
  uint64_t pos = 0;
  for(int32_t j = 0; j < lex->ngens; j++){
    memcpy(G->exps + pos * nv, lex->g_lm + (uint64_t)j * nv,
           nv * sizeof(int32_t));
    if(modgbs != NULL){
      mpz_init_set(cf[pos++], modgbs->modpolys[j]->lm);
      for(szmat_t k = lex->g_ntail[j]; k-- > 0; ){
        const modpolys_struct *P = modgbs->modpolys[j];
        if(mpz_sgn(P->cf_qq[k]) == 0) continue;
        memcpy(G->exps + pos * nv, lex->S + (uint64_t)k * nv,
               nv * sizeof(int32_t));
        mpz_init_set(cf[pos++], P->cf_qq[k]);
      }
    } else {
      mpz_init_set_ui(cf[pos++], 1);
    }
  }
  lexgb_res_set(R, G, cf, 0);
}

/* Storage of the lex Gb modulo the primes in the structures of lifting-gb.c,
 * so that its lifting (ratrecon_gb) can be reused: polynomial j has
 * g_ntail[j] coefficients, the one of index k being the coefficient of s_k
 * (index 0 is the smallest monomial, as in modpgbs_set). The fields which
 * describe a DRL basis (hash table, hashed monomials) are not used. */
static void lexgb_modpoly_init(gb_modpoly_t modgbs,
                               const fglm_lex_staircase_t *lex,
                               uint32_t alloc){
  const uint32_t ld = lex->ngens;
  const int nv = lex->nvars;
  modgbs->alloc = alloc;
  modgbs->nprimes = 0;
  modgbs->primes = calloc(alloc, sizeof(mp_limb_t));
  modgbs->pinvs = calloc(alloc, sizeof(mp_limb_t));
  /* the primes have 31 bits: the images are stored in cf_32, by rows
   * allocated in blocks of primes (see gb_modpoly_init) */
  modgbs->wide = 0;
  modgbs->blk = malloc(sizeof(uint32_t));
  modgbs->blk[0] = 0;
  modgbs->nblk = 1;
  modgbs->cf_64 = calloc(alloc, sizeof(mp_limb_t));
  modgbs->ld = ld;
  modgbs->nv = nv;
  modgbs->modpolys = malloc(sizeof(modpolys_t) * ld);
  modgbs->ldm = malloc((uint64_t)nv * ld * sizeof(int32_t));
  memcpy(modgbs->ldm, lex->g_lm, (uint64_t)nv * ld * sizeof(int32_t));
  modgbs->bht = NULL;
  modgbs->hm = calloc(ld, sizeof(hm_t *));
  modgbs->lmps = calloc(ld, sizeof(bl_t));
  for(uint32_t i = 0; i < ld; i++){
    const uint32_t len = lex->g_ntail[i];
    modgbs->modpolys[i]->len = len;
    modgbs->modpolys[i]->cf_32 = NULL;
    modgbs->modpolys[i]->cf_u64 = NULL;
    if(len > 0){
      modpoly_alloc_rows(modgbs->modpolys[i], 0, alloc, alloc, 0);
    }
    modgbs->modpolys[i]->cf_qq = malloc(sizeof(mpz_t) * (len + 1));
    for(uint32_t j = 0; j < len; j++) mpz_init(modgbs->modpolys[i]->cf_qq[j]);
    mpz_init_set_ui(modgbs->modpolys[i]->lm, 1);
  }
}

/* Coefficients of the lex Gb modulo p (as given by fglm_classic_learn or
 * fglm_classic_apply) */
static void lexgb_modpoly_add(gb_modpoly_t modgbs, const fglm_lex_staircase_t *lex,
                              const CF_t *coeffs, uint32_t p){
  const uint32_t np = modgbs->nprimes;
  if(modgbs->alloc <= np + 2){
    gb_modpoly_realloc(modgbs, MAX(4, np / 16));
  }
  modgbs->primes[np] = p;
  modgbs->pinvs[np] = n_preinvert_limb(p);
  uint64_t off = 0;
  for(int32_t i = 0; i < lex->ngens; i++){
    const uint32_t len = lex->g_ntail[i];
    modpolys_struct *pol = modgbs->modpolys[i];
    if(pol->cf_32 != NULL){
      for(uint32_t k = 0; k < len; k++){
        pol->cf_32[np][k] = coeffs[off + k];
      }
    }
    off += len;
  }
  modgbs->nprimes++;
}

/* Staircase of a lex Gb in shape position: 1 < x_n < ... < x_n^(D-1),
 * leading monomials x_n^D < x_{n-1} < ... < x_1, tails of length D (order of
 * the coefficients given by lexgb_shape_mod) */
static void lexgb_shape_staircase(fglm_lex_staircase_t *lex, const int nv,
                                  const szmat_t D){
  memset(lex, 0, sizeof(fglm_lex_staircase_t));
  lex->nvars = nv;
  lex->D = D;
  lex->S = calloc((uint64_t)D * nv, sizeof(int32_t));
  for(szmat_t k = 0; k < D; k++){
    lex->S[(uint64_t)k * nv + nv - 1] = k;
  }
  lex->ngens = nv;
  lex->g_lm = calloc((uint64_t)nv * nv, sizeof(int32_t));
  lex->g_ntail = malloc(nv * sizeof(szmat_t));
  lex->g_lm[nv - 1] = D;
  for(int j = 0; j < nv; j++){
    lex->g_ntail[j] = D;
    if(j > 0){
      lex->g_lm[(uint64_t)j * nv + nv - 1 - j] = 1;
    }
  }
  lex->ncoeffs = (uint64_t)nv * D;
  lex->nterms = lex->ncoeffs;
}

/* x_i = NF(x_i) for the variables which are leading monomials of linear
 * polynomials of the DRL Gb (not in the staircase lmb): NF(x_i), row of T_i
 * at 1, involves 1 and variables of the staircase, whose coordinates are
 * known (x_k = -coords_k). Returns 0 if a row is missing or not linear. */
static int lexgb_shape_linear(param_t *par, const sp_multimatfglm_t *M,
                              const int32_t *lmb){
  const int nv = M->nvars;
  const szmat_t D = M->ncols;
  const uint32_t p = par->charac;
  nmod_poly_t X;
  nmod_poly_init(X, p);
  int ok = 1;
  for (int i = 0; i < nv - 1 && ok; i++) {
    const szmat_t s = M->rowsel[(uint64_t)i * D + M->one];
    if (s < D) {
      continue;
    }
    if (M->have_row != NULL && !M->have_row[s - D]) {
      ok = 0;
      break;
    }
    const CF_t *row = M->dense_mat + (uint64_t)(s - D) * D;
    nmod_poly_zero(X);
    for (szmat_t j = 0; j < D && ok; j++) {
      if (row[j] == 0) {
        continue;
      }
      const int32_t *e = lmb + (uint64_t)j * nv;
      int deg = 0, k = -1;
      for (int v = 0; v < nv; v++) {
        deg += e[v];
        if (e[v]) {
          k = v;
        }
      }
      if (deg == 0) {
        nmod_poly_set_coeff_ui(X, 0, nmod_add(nmod_poly_get_coeff_ui(X, 0),
                                              row[j], X->mod));
      } else if (deg == 1 && k == nv - 1) {
        nmod_poly_set_coeff_ui(X, 1, nmod_add(nmod_poly_get_coeff_ui(X, 1),
                                              row[j], X->mod));
      } else if (deg == 1) {
        nmod_poly_scalar_addmul_nmod(X, par->coords[k],
                                     nmod_neg(row[j], X->mod));
      } else {
        ok = 0;
      }
    }
    if (ok) {
      nmod_poly_rem(X, X, par->elim);
      nmod_poly_neg(par->coords[i], X);
    }
  }
  nmod_poly_clear(X);
  return ok;
}

/* Lex Gb modulo p in shape position by sparse-FGLM (as shape_lexgb), over Q:
 * the tails of f(x_n), then of x_i + coords_i(x_n) for i = n-2, ..., 0, D
 * coefficients each, in res (not set if lead_only). Returns 0 if not in
 * shape position. The variables not in the staircase are set apart
 * (linvars), as in shape_lexgb; their coordinates are computed by
 * lexgb_shape_linear (lineqs is not used). No check of the radical:
 * squvars is zero. md is copied: several primes may be handled at once. */
static int lexgb_shape_mod(CF_t *res, const sp_multimatfglm_t *M,
                           const int32_t *lmb, const md_t *md,
                           const uint32_t p, const int lead_only){
  const int nv = M->nvars;
  const szmat_t D = M->ncols;
  /* x_n linear: its minimal polynomial has degree 1 < D */
  if (M->rowsel[(uint64_t)(nv - 1) * D + M->one] >= D) {
    return 0;
  }
  md_t *lmd = malloc(sizeof(md_t));
  memcpy(lmd, md, sizeof(md_t));
  nvars_t *linvars = calloc(nv, sizeof(nvars_t));
  nvars_t *squvars = calloc(nv, sizeof(nvars_t));
  nvars_t nlins = 0;
  for (int i = 0; i < nv - 1; i++) {
    if (M->rowsel[(uint64_t)i * D + M->one] >= D) {
      linvars[i] = 1;
      nlins++;
    }
  }
  uint32_t *lineqs = calloc((uint64_t)nlins * (nv + 1) + 1, sizeof(uint32_t));
  sp_matfglm_t *mat = matrixn_from_multimat(M);
  param_t *par = nmod_fglm_shape(mat, p, nv, nv - nlins, nlins, linvars,
                                 lineqs, squvars, lead_only,
                                 lmd->info_level, lmd);
  const int ok = (par != NULL)
    && (lead_only || lexgb_shape_linear(par, M, lmb));
  if (ok && lmd->info_level > 0) {
    /* size of the lex Gb modulo p, as in shape_lexgb_from_param */
    uint64_t nterms = nv;
    for (slong k = 0; !lead_only && k < par->elim->length - 1; k++) {
      nterms += (par->elim->coeffs[k] != 0);
    }
    for (int i = 0; !lead_only && i < nv - 1; i++) {
      for (slong k = 0; k < par->coords[i]->length; k++) {
        nterms += (par->coords[i]->coeffs[k] != 0);
      }
    }
    print_fglm_data(VERBSTREAM, lmd, mat, par, 0, nv, nterms);
  }
  if (ok && !lead_only) {
    for (szmat_t k = 0; k < D; k++) {
      res[k] = nmod_poly_get_coeff_ui(par->elim, k);
    }
    for (int j = 1; j < nv; j++) {
      const nmod_poly_struct *c = par->coords[nv - 1 - j];
      for (szmat_t k = 0; k < D; k++) {
        res[(uint64_t)j * D + k] = nmod_poly_get_coeff_ui(c, k);
      }
    }
  }
  if (par != NULL) {
    free_fglm_param(par);
  }
  free_sp_mat_fglm(mat);
  free(linvars);
  free(squvars);
  free(lineqs);
  free(lmd);
  return ok;
}

/* lex Gb modulo p from the matrices Mq: sparse-FGLM in shape position, else
 * the trace of classical FGLM. Returns nonzero if p is bad. */
static int lexgb_apply(CF_t *res, sp_multimatfglm_t *Mq, fglm_trace_t *tr,
                       const int32_t *lmb, const int shape, const md_t *md,
                       const uint32_t p){
  if(shape){
    return !lexgb_shape_mod(res, Mq, lmb, md, p, 0);
  }
  return fglm_classic_apply(res, Mq, tr);
}

/* -L: lifting of the multiplication matrices. All the T_i share dense_mat
 * and rowsel, which does not depend on the prime: the rows of dense_mat
 * computed on the first prime (tails of the DRL Gb, normal forms) are lifted
 * over Q, each one seen as the monic polynomial m_r - NF(m_r) with D
 * coefficients, with the machinery used for the lex Gb. Once lifted, the
 * matrices modulo a new prime are obtained by reduction: neither F4 nor
 * core_nf is needed any more. */
#define LEXGB_MATB 32           // primes per batch once the matrices are lifted
#define LEXGB_MATBUF (1 << 24)  // max. coefficients of these batches

typedef struct {
  int lifted;
  szmat_t D, nnfs;    // columns, rows of the full dense_mat
  szmat_t nrows;      // lifted rows
  szmat_t *rows;      // their indices in dense_mat
  gb_modpoly_t mod;   // residues and lifting (ratrecon_gb)
  data_lift_t dl;
  rrec_data_t rd1, rd2;
  mpz_t mod_p, prod_p;
  double st_crt, st_rrec, st_wit;
  double pcost;       // cost of a prime bounding LLL (see ratrecon_gb)
  uint32_t nprimes;   // primes used to lift them
  fmpz *num;          // once lifted: nrows * D numerators
  fmpz *den;          // and one denominator per row
} lexgb_matlift_t;

static void lexgb_matlift_init(lexgb_matlift_t *ML, const fglm_trace_t *tr){
  memset(ML, 0, sizeof(*ML));
  ML->D = tr->D;
  ML->nnfs = tr->nnfs;
  ML->rows = malloc(((uint64_t)tr->nnfs + 1) * sizeof(szmat_t));
  for(szmat_t r = 0; r < tr->nnfs; r++){
    if(tr->have_row == NULL || tr->have_row[r]) ML->rows[ML->nrows++] = r;
  }
  gb_modpoly_array_struct *m = ML->mod;
  const uint32_t ld = ML->nrows, alloc = 2;
  m->alloc = alloc;
  m->nprimes = 0;
  m->primes = calloc(alloc, sizeof(mp_limb_t));
  m->pinvs = calloc(alloc, sizeof(mp_limb_t));
  m->wide = 0;
  m->blk = malloc(sizeof(uint32_t));
  m->blk[0] = 0;
  m->nblk = 1;
  m->cf_64 = calloc(alloc, sizeof(mp_limb_t));
  m->ld = ld;
  m->nv = tr->nvars;
  m->modpolys = malloc(sizeof(modpolys_t) * (ld + 1));
  m->ldm = calloc((uint64_t)tr->nvars * ld + 1, sizeof(int32_t));
  m->bht = NULL;
  m->hm = calloc(ld + 1, sizeof(hm_t *));
  m->lmps = calloc(ld + 1, sizeof(bl_t));
  for(uint32_t i = 0; i < ld; i++){
    m->modpolys[i]->len = ML->D;
    m->modpolys[i]->cf_32 = NULL;
    m->modpolys[i]->cf_u64 = NULL;
    if(ML->D > 0){
      modpoly_alloc_rows(m->modpolys[i], 0, alloc, alloc, 0);
    }
    m->modpolys[i]->cf_qq = malloc(sizeof(mpz_t) * (ML->D + 1));
    for(szmat_t j = 0; j < ML->D; j++) mpz_init(m->modpolys[i]->cf_qq[j]);
    mpz_init_set_ui(m->modpolys[i]->lm, 1);
  }
  int32_t step = ld;
  data_lift_init(ML->dl, ld, &step, 1);
  initialize_rrec_data(ML->rd1);
  initialize_rrec_data(ML->rd2);
  mpz_init_set_ui(ML->mod_p, 1);
  mpz_init(ML->prod_p);
}

static void lexgb_matlift_clear(lexgb_matlift_t *ML){
  if(ML->num != NULL){
    _fmpz_vec_clear(ML->num, (slong)ML->nrows * ML->D + 1);
    _fmpz_vec_clear(ML->den, (slong)ML->nrows + 1);
  }
  data_lift_clear(ML->dl);
  gb_modpoly_without_hash_table_clear(ML->mod);
  free_rrec_data(ML->rd1);
  free_rrec_data(ML->rd2);
  mpz_clear(ML->mod_p);
  mpz_clear(ML->prod_p);
  free(ML->rows);
}

/* Lifted rows: row r of dense_mat is num[r] / den[r] (den[r] = lm) */
static void lexgb_matlift_finalize(lexgb_matlift_t *ML){
  const szmat_t D = ML->D;
  ML->num = _fmpz_vec_init((slong)ML->nrows * D + 1);
  ML->den = _fmpz_vec_init((slong)ML->nrows + 1);
  for(szmat_t i = 0; i < ML->nrows; i++){
    const modpolys_struct *P = ML->mod->modpolys[i];
    fmpz_set_mpz(ML->den + i, P->lm);
    for(szmat_t k = 0; k < D; k++){
      fmpz_set_mpz(ML->num + (uint64_t)i * D + k, P->cf_qq[k]);
    }
  }
  ML->nprimes = ML->mod->nprimes;
  ML->lifted = 1;
}

/* 1 if the rows of dm (full dense_mat modulo p) agree with the lifted rows
 * (those whose residues are freed); rows whose denominator vanishes modulo
 * p are not checked */
static int lexgb_matlift_check(const lexgb_matlift_t *ML, const CF_t *dm,
                               uint32_t p){
  for(szmat_t i = 0; i < ML->nrows; i++){
    const modpolys_struct *P = ML->mod->modpolys[i];
    if(P->cf_32 != NULL) continue;
    const uint64_t d = mpz_fdiv_ui(P->lm, p);
    if(d == 0) continue;
    const uint64_t inv = n_invmod(d, p);
    const CF_t *row = dm + (uint64_t)ML->rows[i] * ML->D;
    for(szmat_t k = 0; k < ML->D; k++){
      if((mpz_fdiv_ui(P->cf_qq[k], p) * inv) % p != row[k]) return 0;
    }
  }
  return 1;
}

/* Rows of dm (full dense_mat modulo p, given by F4) for the lifting; returns
 * 1 once the rows are lifted and checked (as for the lex Gb: NBCHECK
 * primes), -1 if dm disagrees with rows already lifted (then these are
 * wrong, e.g. all their primes divide some coefficient of the input) */
static int lexgb_matlift_add(lexgb_matlift_t *ML, const CF_t *dm, uint32_t p){
  if(!lexgb_matlift_check(ML, dm, p)) return -1;
  if(ML->lifted) return 1;
  gb_modpoly_array_struct *m = ML->mod;
  const uint32_t np = m->nprimes;
  if(m->alloc <= np + 2){
    gb_modpoly_realloc(m, MAX(4, np / 16));
  }
  m->primes[np] = p;
  m->pinvs[np] = n_preinvert_limb(p);
  for(szmat_t i = 0; i < ML->nrows; i++){
    /* residues freed by ratrecon_gb once the row is lifted and checked */
    modpolys_struct *pol = m->modpolys[i];
    if(pol->cf_32 == NULL) continue;
    const CF_t *row = dm + (uint64_t)ML->rows[i] * ML->D;
    for(szmat_t k = 0; k < ML->D; k++){
      pol->cf_32[np][k] = row[k];
    }
  }
  m->nprimes++;
  if(np == 0){
    choose_coef_to_lift(m, ML->dl);
    return 0;
  }
  ratrecon_gb(m, ML->dl, ML->mod_p, ML->prod_p, ML->rd1, ML->rd2, 1,
              &ML->st_crt, &ML->st_rrec, &ML->st_wit, ML->pcost);
  int32_t rr = 1;
  while(2 * rr <= (int32_t)m->nprimes / RR_PERIOD_DIV){
    rr *= 2;
  }
  ML->dl->rr = rr;
  for(szmat_t j = 0; j < ML->nrows; j++){
    if(ML->dl->check2[j] < NBCHECK) return 0;
  }
  lexgb_matlift_finalize(ML);
  return 1;
}

/* Lifted rows modulo primes[0..K): row ML->rows[r] of the dense_mat of
 * prime k is written in out + k * stride (stride = nnfs * D + 1, the other
 * rows are not written); bad[k] = 1 if primes[k] divides a denominator. */
static void lexgb_matlift_residues(CF_t *out, const uint64_t stride, int *bad,
                                   const lexgb_matlift_t *ML,
                                   const mp_limb_t *primes, const slong K,
                                   const int nthr){
  const szmat_t D = ML->D, nr = ML->nrows;
  fmpz_comb_t comb;
  fmpz_comb_init(comb, primes, K);
  mp_limb_t *inv = malloc(((uint64_t)nr * K + 1) * sizeof(mp_limb_t));
  for(slong k = 0; k < K; k++) bad[k] = 0;
  fmpz_comb_temp_t temp0;
  fmpz_comb_temp_init(temp0, comb);
  fmpz_t a0;
  fmpz_init(a0);
  for(szmat_t r = 0; r < nr; r++){
    mp_limb_t *iv = inv + (uint64_t)r * K;
    /* residues of |x|, then sign (as for the numerators below) */
    fmpz_abs(a0, ML->den + r);
    fmpz_multi_mod_ui(iv, a0, comb, temp0);
    const int neg = fmpz_sgn(ML->den + r) < 0;
    for(slong k = 0; k < K; k++){
      if(iv[k] == 0){
        bad[k] = 1;
      } else {
        iv[k] = n_invmod(neg ? primes[k] - iv[k] : iv[k], primes[k]);
      }
    }
  }
  fmpz_clear(a0);
  fmpz_comb_temp_clear(temp0);
#pragma omp parallel num_threads(nthr)
  {
    fmpz_comb_temp_t temp;
    fmpz_comb_temp_init(temp, comb);
    mp_limb_t *res = malloc((K + 1) * sizeof(mp_limb_t));
    fmpz_t a;
    fmpz_init(a);
#pragma omp for schedule(dynamic)
    for(slong r = 0; r < (slong)nr; r++){
      const mp_limb_t *iv = inv + (uint64_t)r * K;
      const uint64_t pos = (uint64_t)ML->rows[r] * D;
      for(szmat_t l = 0; l < D; l++){
        const fmpz *x = ML->num + (uint64_t)r * D + l;
        if(fmpz_is_zero(x)){
          for(slong k = 0; k < K; k++) out[k * stride + pos + l] = 0;
          continue;
        }
        fmpz_abs(a, x);
        fmpz_multi_mod_ui(res, a, comb, temp);
        const int neg = fmpz_sgn(x) < 0;
        for(slong k = 0; k < K; k++){
          const mp_limb_t v = (neg && res[k]) ? primes[k] - res[k] : res[k];
          out[k * stride + pos + l] =
              bad[k] ? 0 : (CF_t)(((uint64_t)v * iv[k]) % primes[k]);
        }
      }
    }
    fmpz_clear(a);
    free(res);
    fmpz_comb_temp_clear(temp);
  }
  free(inv);
  fmpz_comb_clear(comb);
}

/* Matrices modulo p with the dense array dm (not copied: the caller sets
 * dense_mat to NULL before free_sp_multimat_fglm) */
static sp_multimatfglm_t *lexgb_matrices_view(const fglm_trace_t *tr, CF_t *dm,
                                              const uint32_t p){
  const szmat_t D = tr->D;
  sp_multimatfglm_t *M = calloc(1, sizeof(sp_multimatfglm_t));
  M->charac = p;
  M->nvars = tr->nvars;
  M->ncols = D;
  M->nnfs = tr->nnfs;
  M->nlms = tr->nnfs - tr->nnf;
  M->one = 0;
  M->dense_mat = dm;
  M->rowsel = malloc((uint64_t)tr->nvars * D * sizeof(szmat_t));
  memcpy(M->rowsel, tr->rowsel, (uint64_t)tr->nvars * D * sizeof(szmat_t));
  M->is_lm = malloc(tr->nnfs + 1);
  memcpy(M->is_lm, tr->is_lm, tr->nnfs + 1);
  if(tr->have_row != NULL){
    M->have_row = malloc(tr->nnfs + 1);
    memcpy(M->have_row, tr->have_row, tr->nnfs + 1);
  }
  return M;
}

/* Output in the format of print_lex_basis, with integer coefficients
 * (denominators cleared polynomial by polynomial) */
static void lexgb_print_term(strbuf_t *b, const mpz_t c, const int32_t *e,
                             const int nv, char **vnames, const int first){
  int one = 1;
  for(int i = 0; i < nv; i++) {
      if(e[i]) {
          one = 0;
      }
  }
  if(mpz_sgn(c) > 0 && !first) {
      strbuf_put(b, "+", 1);
  }
  int star = 0;
  if(one || mpz_cmpabs_ui(c, 1) != 0){
    strbuf_coef(b, c);
    star = 1;
  } else if(mpz_sgn(c) < 0) {
    strbuf_put(b, "-", 1);
  }
  if(!one){
    for(int i = 0; i < nv; i++){
      if(!e[i]) continue;
      if(star) strbuf_put(b, "*", 1);
      strbuf_puts(b, vnames[i]);
      if(e[i] != 1){
        char x[16];
        strbuf_put(b, x, snprintf(x, sizeof(x), "^%d", e[i]));
      }
      star = 1;
    }
  }
}

/* terms s_hi, .., s_lo of the j-th polynomial (lm * LM + sum cf_qq[k] s_k) */
static void lexgb_format_terms(strbuf_t *b, const fglm_lex_staircase_t *lex,
                               gb_modpoly_t modgbs, const int32_t j,
                               char **vnames, const int64_t hi,
                               const int64_t lo){
  const int nv = lex->nvars;
  const modpolys_struct *P = modgbs->modpolys[j];
  for(int64_t k = hi; k >= lo; k--){
    if(mpz_sgn(P->cf_qq[k]) == 0) continue;
    lexgb_print_term(b, P->cf_qq[k], lex->S + (uint64_t)k * nv, nv,
                     vnames, 0);
  }
}

static void lexgb_write_leading_term(FILE *file,
                                     const fglm_lex_staircase_t *lex,
                                     gb_modpoly_t modgbs, const int32_t j,
                                     char **vnames){
  const int nv = lex->nvars;
  strbuf_t b = {NULL, 0, 0};
  lexgb_print_term(&b, modgbs->modpolys[j]->lm,
                   lex->g_lm + (uint64_t)j * nv, nv, vnames, 1);
  fwrite(b.s, 1, b.len, file);
  free(b.s);
}

/* Lex Gb over Q; if lead_ideal_only, only its leading ideal is printed
 * (-x 1, modgbs may be NULL), in the format of -g 1 over Q */
static void lexgb_print(FILE *file, const fglm_lex_staircase_t *lex,
                        gb_modpoly_t modgbs, data_gens_ff_t *gens,
                        const int lead_ideal_only, const int nthreads){
  char **vnames = gens->vnames;
  const int nv = lex->nvars;
  if (lead_ideal_only) {
      fprintf(file, "#Leading ideal data\n");
  } else {
      fprintf(file, "#Reduced Groebner basis data\n");
  }
  fprintf(file, "#---\n");
  fprintf(file, "#field characteristic: 0\n");
  fprintf(file, "#variable order:       ");
  for(int i = 0; i < nv - 1; i++) {
      fprintf(file, "%s, ", vnames[i]);
  }
  fprintf(file, "%s\n", vnames[nv - 1]);
  fprintf(file, "#monomial order:       lexicographical\n");
  if(lex->ngens == 1){
    fprintf(file, "#length of basis:      1 element\n");
  } else {
    fprintf(file, "#length of basis:      %d elements ",
            lex->ngens);
    fprintf(file, "sorted by increasing leading monomials\n");
  }
  fprintf(file, "#---\n");
  if(lead_ideal_only){
    fprintf(file, "[");
    for(int32_t j = 0; j < lex->ngens; j++){
      const int32_t *e = lex->g_lm + (uint64_t)j * nv;
      int first = 1;
      for(int i = 0; i < nv; i++){
        if(!e[i]) continue;
        if(!first) fprintf(file, "*");
        if(e[i] == 1) fprintf(file, "%s", vnames[i]);
        else fprintf(file, "%s^%d", vnames[i], e[i]);
        first = 0;
      }
      if(first) {
          fprintf(file, "1");
      }
      if (j < lex->ngens - 1) {
          fprintf(file, ", \n");
      }
    }
    fprintf(file, "]:\n");
    return;
  }
  fprintf(file, "[");
  display_modpolys_by_chunks(file, modgbs, lex->ngens, nthreads, gens, lex,
                             ",\n");
}

/* the time spent between open and close is counted as output time */
static FILE *lexgb_open_output(const files_gb *files, output_timer_t *t){
  output_timer_start(t);
  if(files->out_file != NULL) return fopen(files->out_file, "wb+");
  return OUTSTREAM;
}
static void lexgb_close_output(FILE *f, files_gb *files,
                               const output_timer_t *t){
  if(files->out_file != NULL) fclose(f);
  output_timer_stop(files, t);
}

static uint32_t lexgb_next_prime(uint32_t prime, const bs_t *bs, uint32_t avoid){
  const uint32_t lprime = 1303905299;
  do{
    prime = next_prime(prime);
    if(prime >= lprime) prime = next_prime(1 << 30);
  } while(is_lucky_prime_ui(prime, bs) || prime == avoid);
  return prime;
}

/* Entry point for -g 3 in characteristic 0.
 * Returns 0 if the basis was printed, -1 otherwise. */
static int print_msolve_lexgb_qq(data_gens_ff_t *gens, msflags_t flags){
  double ca0 = realtime();

  const int32_t info_level = flags->info_level;

  for(int attempt = 0; attempt < LEXGB_MAX_ATTEMPTS; attempt++){
    bs_t *bs  = NULL;
    ht_t *bht = NULL;
    md_t *md  = NULL;
    int success = initialize_gba_input_data(&bs, &bht, &md,
            gens->lens, gens->exps, (void *)gens->mpz_cfs, 0 /* char */,
            0 /* DRL */, flags->elim_block_len, gens->nvars, gens->ngens,
            0, flags->ht_size, flags->nr_threads, flags->max_nr_pairs,
            flags->reset_ht, flags->la_option, flags->use_signatures,
            1 /* reduce_gb */, flags->pbm_file, flags->truncate_lifting,
            info_level);
    if(success == -1){
      if(gens->lexgb_res != NULL){
        lexgb_res_set(gens->lexgb_res, NULL, NULL, 1);
        return 0;
      }
      fprintf(ERRSTREAM, "All input generators are zero: "
              "the ideal is not zero-dimensional.\n");
      return -1;
    }
    if(success == 0){
      fprintf(ERRSTREAM, "Bad input data, stopped computation.\n");
      exit(1);
    }

    /* learning on p0 */
    uint32_t p0 = lexgb_next_prime(rand() % (1303905301 - (1 << 30) + 1) + (1 << 30),
                                   bs, 0);
    if(info_level){
      fprintf(VERBSTREAM, "Initial prime = %u\n", p0);
    }
    int32_t err = 0;
    md->f4_qq_round = 1;
    bs_t *bsp = core_gba(bs, md, &err, p0);
    if(err || bsp == NULL){
      fprintf(ERRSTREAM, "Problem with F4, stopped computation.\n");
      exit(1);
    }
    const int nv = bsp->ht->nv;
    const long nlm0 = bsp->lml;
    int32_t *lm0 = get_lm_from_bs(bsp, bsp->ht);

    int unit = (nlm0 == 1);
    for(int i = 0; i < nv && unit; i++) {
        if(lm0[i]) {
            unit = 0;
        }
    }
    if((unit || !has_dimension_zero(nlm0, nv, lm0))
       && gens->lexgb_res != NULL){
      if(unit){
        mpz_t *cf = malloc(sizeof(mpz_t));
        mpz_init_set_ui(cf[0], 1);
        lexgb_res_set(gens->lexgb_res, lexgb_unit(nv, 0), cf, 0);
      } else {
        lexgb_res_set(gens->lexgb_res, NULL, NULL, 1);
      }
      free(lm0);
      free_basis_without_hash_table(&bsp);
      free_basis_without_hash_table(&bs);
      free_shared_hash_data(bht);
      free_hash_table(&bht);
      free_trace(&md->tr);
      free(md);
      return 0;
    }
    if(unit || !has_dimension_zero(nlm0, nv, lm0)){
      output_timer_t ot;
      FILE *file = lexgb_open_output(flags->files, &ot);
      if(unit){
        if (flags->print_gb == 3) {
          fprintf(file, "#Leading ideal data\n");
        } else {
          fprintf(file, "#Reduced Groebner basis data\n");
        }
        fprintf(file,"#---\n");
        fprintf(file, "#field characteristic: 0\n");
        fprintf(file, "#variable order:       ");
        for(int i = 0; i < nv - 1; i++) fprintf(file, "%s, ", gens->vnames[i]);
        fprintf(file, "%s\n", gens->vnames[nv - 1]);
        fprintf(file, "#monomial order:       lexicographical\n");
        fprintf(file, "#length of basis:      1 element\n");
        fprintf(file, "#---\n");
        fprintf(file, "[1]:\n");
      }
      if(!unit){
        /* positive dimension: same output as the default call */
        fprintf(file, "[1, %d, -1, []]:\n", gens->nvars);
      }
      lexgb_close_output(file, flags->files, &ot);
      free(lm0);
      free_basis_without_hash_table(&bsp);
      free_basis_without_hash_table(&bs);
      free_shared_hash_data(bht);
      free_hash_table(&bht);
      free_trace(&md->tr);
      free(md);
      return 0;
    }

    md->fglm_rtime = realtime();
    md->fglm_ctime = cputime();
    long dquot = 0;
    int32_t *lmb = monomial_basis(nlm0, nv, lm0, &dquot);
    fglm_trace_t tr;
    memset(&tr, 0, sizeof(tr));
    fglmc_rows_t rp;
    memset(&rp, 0, sizeof(rp));
    print_fglm_header(VERBSTREAM,md);
    szmat_t dmin = 0;
    sp_multimatfglm_t *M =
        build_multiplication_matrices_from_bs(lmb, dquot, bsp, bsp->ht, lm0,
                                              md, nv, p0, info_level, &tr, &rp,
                                              &dmin);
    /* p0 uses all the threads, each next prime only one */
    M->nthreads = md->nthrds;
    const int old_flint = fglmc_flint_threads_push(md->nthrds);
    /* shape position modulo p0: sparse-FGLM on all the primes, else
     * classical FGLM */
    CF_t *res = malloc(((uint64_t)nv * dquot + 1) * sizeof(CF_t));
    int ok = lexgb_shape_mod(res, M, lmb, md, p0, flags->print_gb == 3);
    const int shape = ok;
    if(ok){
      lexgb_shape_staircase(&tr.lex, nv, dquot);
      /* if(info_level){ */
      /*   fprintf(VERBSTREAM, "Shape position: lex Gb by sparse-FGLM\n"); */
      /* } */
    } else {
      free(res);
      res = NULL;
      ok = fglm_classic_learn(M, FGLM_ORDER_LEX, &tr.lex, &tr, &rp, dmin,
                              &res, md);
    }
    /* the next primes only compute the rows computed on p0 */
    mm_trace_keep_computed_rows(&tr, M);
    mm_rows_clear(&rp);
    if(res == NULL) {
        res = malloc(sizeof(CF_t));
    }
    fglmc_flint_threads_pop(old_flint);
    md->fglm_rtime = realtime() - md->fglm_rtime;
    md->fglm_ctime = cputime() - md->fglm_ctime;
    md->learning_rtime = realtime()-ca0;
    if(!shape){
      print_fglm_classic_data(VERBSTREAM, md, M, &tr.lex);
    }
    if(info_level){
      fprintf(VERBSTREAM,"\n---------- COMPUTATIONAL DATA -----------\n");
      if(tr.lex.npols != NULL){
        for(int i = nv-1; i >= 0; i--){
          fprintf(VERBSTREAM, "[%lu]", (unsigned long)tr.lex.npols[i]);
        }
        fprintf(VERBSTREAM, "\n");
      }
      fprintf(VERBSTREAM,
              "#polynomials to lift %14lu\n",
              (unsigned long) tr.lex.ngens);
      fprintf(VERBSTREAM, "-----------------------------------------\n");
    }
    /* -x 1: leading ideal of the lex Gb from the first prime only, as -g 1
     * over Q (no lifting) */
    if(flags->print_gb == 3 && ok){
      free_sp_multimat_fglm(M);
      free_basis_without_hash_table(&bsp);
      if(gens->lexgb_res != NULL){
        lexgb_res_set_qq(gens->lexgb_res, &tr.lex, NULL);
      } else {
        output_timer_t ot;
        FILE *f = lexgb_open_output(flags->files, &ot);
        lexgb_print(f, &tr.lex, NULL, gens,
                    flags->print_gb == 3, flags->nr_threads);
        lexgb_close_output(f, flags->files, &ot);
      }
      free(res);
      free_fglm_trace(&tr);
      free(lmb);
      free(lm0);
      free_basis_without_hash_table(&bs);
      free_shared_hash_data(bht);
      free_hash_table(&bht);
      free_trace(&md->tr);
      free(md);
      return 0;
    }
    /* -L: the rows of dense_mat computed on p0 are lifted too */
    const int use_ml = flags->lift_matrix && ok;
    int ml_on = use_ml;   // 0 once -L is given up
    lexgb_matlift_t ML;
    if(use_ml){
      lexgb_matlift_init(&ML, &tr);
      /* the LLL attempts of the lifting are bounded by a share of the
       * cost of the primes, here the one of the F4 trace (lower bound) */
      ML.pcost = lll_prime_cost(md);
      lexgb_matlift_add(&ML, M->dense_mat, p0);
    }
    free_sp_multimat_fglm(M);
    free_basis_without_hash_table(&bsp);

    /* lifting with the machinery of lifting-gb.c */
    gb_modpoly_t modgbs;
    data_lift_t dl;
    rrec_data_t rd1, rd2;
    mpz_t mod_p, prod_p;
    mpz_init_set_ui(mod_p, 1);
    mpz_init(prod_p);
    initialize_rrec_data(rd1);
    initialize_rrec_data(rd2);
    lexgb_modpoly_init(modgbs, &tr.lex, 2);
    int32_t step = tr.lex.ngens;
    data_lift_init(dl, tr.lex.ngens, &step, 1);
    double st_crt = 0, st_rrec = 0, st_wit = 0;
    int done = 0;
    if(ok){
      lexgb_modpoly_add(modgbs, &tr.lex, res, p0);
      choose_coef_to_lift(modgbs, dl);
    }

    /* application: as in secondary_modular_steps, nthr primes are handled in
     * parallel (one thread each), then their results are used in order */
    md->info_level = 0;
    const int nthr = md->nthrds > 0 ? md->nthrds : 1;
    md->nthrds = 1;
    md->f4_qq_round = 2;
    /* -L: rows of dense_mat of each prime of a batch (before the lifting of
     * the matrices) or lifted matrices modulo the primes of a batch (after:
     * batches of up to LEXGB_MATB primes) */
    const uint64_t mstride = (uint64_t)tr.nnfs * tr.D + 1;
    int Kmax = nthr;
    if(use_ml){
      uint64_t kb = LEXGB_MATBUF / mstride;
      if(kb > LEXGB_MATB) kb = LEXGB_MATB;
      if(kb > (uint64_t)Kmax) Kmax = (int)kb;
    }
    uint32_t *bprimes = malloc(Kmax * sizeof(uint32_t));
    mp_limb_t *lprimes = malloc(Kmax * sizeof(mp_limb_t));
    int *bbad = malloc(Kmax * sizeof(int));
    int *pbad = malloc(Kmax * sizeof(int));
    CF_t *bres = malloc((uint64_t)Kmax * (tr.lex.ncoeffs + 1) * sizeof(CF_t));
    CF_t *bmat = use_ml ? malloc((uint64_t)Kmax * mstride * sizeof(CF_t)) : NULL;
    uint32_t nskip = 0, nf4 = 0;
    uint32_t prime = rand() % (1303905301 - (1 << 30) + 1) + (1 << 30);
    int consec_bad = 0;
    uint32_t nbad = 0;
    /* timings of the second prime (first prime of the first batch) */
    double st_f4 = 0, st_fglm = 0, st_prime2 = 0;
    int first_batch = 1;
    /* progress display: {n} = good primes used, p0 included, as for the
     * parametrizations (msolve_trace_qq) */
    int32_t lstart = dl->lstart;
    while(ok && !done && consec_bad < LEXGB_MAX_BAD){
      const int lifted = ml_on && ML.lifted;
      const int K = lifted ? Kmax : nthr;
      for(int i = 0; i < K; i++){
        prime = lexgb_next_prime(prime, bs, p0);
        bprimes[i] = prime;
        lprimes[i] = prime;
      }
      if(lifted){
        lexgb_matlift_residues(bmat, mstride, pbad, &ML, lprimes, K, nthr);
      } else {
        nf4 += K;
      }
      if(info_level && first_batch){
        fprintf(VERBSTREAM, "New prime = %u\n", bprimes[0]);
      }
#pragma omp parallel for num_threads(nthr) schedule(dynamic)
      for(int i = 0; i < K; i++){
        CF_t *ri = bres + (uint64_t)i * (tr.lex.ncoeffs + 1);
        if(lifted){
          /* lifted matrices: neither F4 nor core_nf */
          int bad = 0;
          if(pbad[i]){
            bad = 3;                   /* p divides a denominator */
          } else {
            sp_multimatfglm_t *Mq =
                lexgb_matrices_view(&tr, bmat + (uint64_t)i * mstride,
                                    bprimes[i]);
            if(lexgb_apply(ri, Mq, &tr, lmb, shape, md, bprimes[i])) bad = 1;
            Mq->dense_mat = NULL;
            free_sp_multimat_fglm(Mq);
          }
          bbad[i] = bad;
        } else {
          /* matrices not lifted (yet): F4 and normal forms on this prime */
          const int timed = (first_batch && i == 0);
          double rt_p = timed ? realtime() : 0;
          int32_t lerr = 0;
          bs_t *bsq = core_gba(bs, md, &lerr, bprimes[i]);
          double rt_f = 0;
          if(timed){
            rt_f = realtime();
            st_f4 = rt_f - rt_p;
          }
          int bad = (lerr != 0 || bsq == NULL);
          if(!bad && bsq->lml != nlm0){
            bad = 1;
          }
          if(!bad){
            int32_t *lm = get_lm_from_bs(bsq, bsq->ht);
            if(memcmp(lm, lm0, (uint64_t)nlm0 * nv * sizeof(int32_t))) bad = 1;
            free(lm);
          }
          if(!bad){
            sp_multimatfglm_t *Mq =
              build_multiplication_matrices_from_trace(&tr, lmb, bsq, bsq->ht,
                                                         md, bprimes[i]);
            if(lexgb_apply(ri, Mq, &tr, lmb, shape, md, bprimes[i])) bad = 1;
            if(ml_on && !bad){
              /* rows for the lifting of the matrices */
              CF_t *bm = bmat + (uint64_t)i * mstride;
              for(szmat_t q = 0; q < ML.nrows; q++){
                const uint64_t o = (uint64_t)ML.rows[q] * tr.D;
                memcpy(bm + o, Mq->dense_mat + o, tr.D * sizeof(CF_t));
              }
            }
            free_sp_multimat_fglm(Mq);
            if(timed) st_fglm = realtime() - rt_f;
          }
          if(bsq != NULL){
            free_basis_and_only_local_hash_table_data(&bsq);
          }
          bbad[i] = bad;
          if(timed){
            st_prime2 = realtime() - rt_p;
            if(info_level){
              fprintf(VERBSTREAM, "\n---------------- TIMINGS ----------------\n");
              fprintf(VERBSTREAM, "multi-mod overall(elapsed) %9.2f sec\n", st_prime2);
              fprintf(VERBSTREAM, "multi-mod F4               %9.2f sec\n", st_f4);
              fprintf(VERBSTREAM, "multi-mod FGLM             %9.2f sec\n", st_fglm);
              fprintf(VERBSTREAM, "-----------------------------------------\n");
              fprintf(VERBSTREAM, "\nmulti-modular steps\n");
              fprintf(VERBSTREAM, "-------------------------------------------------\
-----------------------------------------------------\n");
              fflush(VERBSTREAM);
            }
          }
        }
      }
      first_batch = 0;
      for(int i = 0; i < K && !done; i++){
        const CF_t *ri = bres + (uint64_t)i * (tr.lex.ncoeffs + 1);
        if(bbad[i] == 3){
          nskip++;
          continue;
        }
        if(bbad[i]){
          nbad++;
          consec_bad++;
          if(info_level > 1){
            fprintf(VERBSTREAM, "[!]");
            fflush(VERBSTREAM);
          }
          continue;
        }
        consec_bad = 0;
        /* every F4 prime is checked against the lifted rows, including
         * the primes of the batch in which the lifting completes: otherwise
         * their residues would be mixed with the images computed from wrong
         * lifted matrices, and the lifting might never terminate; on a
         * mismatch, -L is given up (all residues so far come from F4) */
        if(ml_on && !lifted){
          const int was_lifted = ML.lifted;
          const int s = lexgb_matlift_add(&ML, bmat + (uint64_t)i * mstride,
                                          bprimes[i]);
          if(s < 0){
            lexgb_matlift_clear(&ML);
            ml_on = 0;
            if(info_level){
              fprintf(VERBSTREAM, "<-L given up>");
              fflush(VERBSTREAM);
            }
          } else if(s && !was_lifted && info_level > 1){
            fprintf(VERBSTREAM, "[L]");
            fflush(VERBSTREAM);
          }
        }
        lexgb_modpoly_add(modgbs, &tr.lex, ri, bprimes[i]);
        /* one new prime: the checks use the last prime only (thrds = 1) */
        ratrecon_gb(modgbs, dl, mod_p, prod_p, rd1, rd2, 1,
                    &st_crt, &st_rrec, &st_wit, lll_prime_cost(md));
        /* same period of reconstruction attempts as in lifting-gb.c */
        int32_t rr = 1;
        while(2 * rr <= (int32_t)modgbs->nprimes / RR_PERIOD_DIV){
            rr *= 2;
        }
        if(rr != dl->rr){
          dl->rr = rr;
          if(info_level){
            fprintf(VERBSTREAM, "(->%d)", dl->rr);
            fflush(VERBSTREAM);
          }
        }
        if(info_level && !(modgbs->nprimes & (modgbs->nprimes - 1))){
          fprintf(VERBSTREAM, "{%u}", modgbs->nprimes);
          fflush(VERBSTREAM);
        }
        if(dl->lstart != lstart){
          if(info_level){
            fprintf(VERBSTREAM, "<%.2f%%>",
                    100 * (float)MIN((dl->lstart + 1), modgbs->ld) / modgbs->ld);
            fflush(VERBSTREAM);
          }
          lstart = dl->lstart;
        }
        done = 1;
        for(int32_t j = 0; j < tr.lex.ngens; j++){
          if(dl->check2[j] < NBCHECK){ done = 0; break; }
        }
      }
    }
    if(info_level && ok){
      fprintf(VERBSTREAM, " \n-------------------------------------------------\
-----------------------------------------------------\n");
    }
    md->nthrds = nthr;
    free(bprimes); free(bbad); free(bres);
    free(lprimes); free(pbad); free(bmat);
    md->info_level = info_level;

    if(done){
      if(info_level){
        fprintf(VERBSTREAM,"\n\n---------- COMPUTATIONAL DATA -----------\n");
        fprintf(VERBSTREAM, "Max coeff. bitsize %16lu\n",
                (unsigned long)max_bit_size_gb(modgbs));
        fprintf(VERBSTREAM, "#primes            %16lu\n", (unsigned long) modgbs->nprimes);
        fprintf(VERBSTREAM, "#bad primes        %16lu\n", (unsigned long) nbad);
        if(use_ml){
          fprintf(VERBSTREAM, "#primes with F4    %16lu\n", (unsigned long) nf4 + 1);
          if(ml_on && ML.lifted){
            fprintf(VERBSTREAM, "#primes matrices   %16lu\n",
                    (unsigned long) ML.nprimes);
            fprintf(VERBSTREAM, "matrices bitsize   %16lu\n",
                    (unsigned long)FLINT_ABS(_fmpz_vec_max_bits(ML.num,
                                                  (slong)ML.nrows * ML.D)));
          }
          fprintf(VERBSTREAM, "#skipped primes    %16lu\n", (unsigned long) nskip);
        }
        fprintf(VERBSTREAM, "-----------------------------------------\n");
        fprintf(VERBSTREAM, "\n---------------- TIMINGS ----------------\n");
        fprintf(VERBSTREAM, "CRT     (elapsed)         %10.2f sec\n", st_crt);
        fprintf(VERBSTREAM, "ratrecon(elapsed)         %10.2f sec\n", st_rrec);
        fprintf(VERBSTREAM, "-----------------------------------------\n");
      }
      if(gens->lexgb_res != NULL){
        lexgb_res_set_qq(gens->lexgb_res, &tr.lex, modgbs);
      } else {
        output_timer_t ot;
        FILE *f = lexgb_open_output(flags->files, &ot);
        lexgb_print(f, &tr.lex, modgbs, gens,
                    flags->print_gb == 3, flags->nr_threads);
        lexgb_close_output(f, flags->files, &ot);
      }
    } else if(info_level){
      fprintf(VERBSTREAM, "Too many bad primes (learning prime %u is probably "
              "unlucky), computation restarts.\n", p0);
    }
    data_lift_clear(dl);
    if(ml_on){
      lexgb_matlift_clear(&ML);
    }
    gb_modpoly_without_hash_table_clear(modgbs);
    free_rrec_data(rd1);
    free_rrec_data(rd2);
    mpz_clear(mod_p);
    mpz_clear(prod_p);
    free(res);
    free_fglm_trace(&tr);
    free(lmb);
    free(lm0);
    free_basis_without_hash_table(&bs);
    free_shared_hash_data(bht);
    free_hash_table(&bht);
    free_trace(&md->tr);
    free(md);
    if(done){
        return 0;
    }
  }
  fprintf(ERRSTREAM, "Lex Groebner basis over Q: too many failures, giving up.\n");
  return -1;
}
