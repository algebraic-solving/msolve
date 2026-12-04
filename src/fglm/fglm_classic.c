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

/* Classical FGLM, from DRL to lex, over a prime field.
 *
 * Reference: J.-C. Faugère, P. Gianni, D. Lazard, T. Mora, Efficient
 * computation of zero-dimensional Gröbner bases by change of ordering,
 * J. Symbolic Comput. 16(4), 1993.
 *
 * Input: the multiplication matrices T_1, ..., T_n of the quotient algebra
 * (dimension D) in the DRL basis, x_n being the smallest variable.
 * Monomials m without x_n are scanned in increasing lex order (heap H); for
 * each one, the chain m, m x_n, m x_n^2, ... is followed, with
 * NF(m x_n^{k+1}) = T_n NF(m x_n^k), NF(x_i m') = T_i NF(m') for its first
 * element. Each normal form is reduced against the previous ones, kept in an
 * incremental LU decomposition (U, PtT, L):
 *  - if it is independent, the monomial is a new element of the lex staircase;
 *  - otherwise, the monomial is a leading monomial of the reduced lex Gb, the
 *    dependency gives its tail and the chain stops.
 * Candidates x_i m, i < n, multiples of a leading monomial are skipped.
 *
 * Efficiency: long chains are computed by blocks of vectors reduced together
 * by matrix products (fglmc_gemm_sub); the next candidates are reduced ahead
 * in batches (fglmc_prefetch); the triangular systems giving the tails are
 * solved in batches (fglmc_rel_flush), and the relations found once the
 * staircase is complete are computed at the end (fglmc_last_relations).
 * Products mod p use a delayed 64-bit accumulation.
 *
 * Over Q, the first prime records a trace (parents of the elements of the
 * staircase and of the leading monomials); fglm_classic_apply replays it
 * on the next primes by solving one linear system. */

#include <flint/nmod_mat.h>
#ifdef _OPENMP
#include <omp.h>
#endif

void print_fglm_classic_data(
        FILE *file,
        const md_t * const st,
        const sp_multimatfglm_t *matrix,
        fglm_lex_staircase_t *lex
                     )
{
  if (st->info_level > 0) {
    fprintf(file, "\n---------------- TIMINGS ----------------\n");
    fprintf(file, "overall(elapsed) %11.2f sec\n", st->fglm_rtime);
    fprintf(file, "overall(cpu) %15.2f sec\n", st->fglm_ctime);
    fprintf(file, "normal forms(elapsed) %6.2f sec\n", matrix->nf_rtime);
    fprintf(file, "-----------------------------------------\n");
    /* normal forms computed (on demand included) which are not lm of the
     * DRL Gb */
    unsigned long nfc = 0;
    for(szmat_t r = 0; r < matrix->nnfs; r++){
      if(!matrix->is_lm[r] && (matrix->have_row == NULL || matrix->have_row[r])){
        nfc++;
      }
    }
    fprintf(file, "\n---------- COMPUTATIONAL DATA -----------\n");
    fprintf(file, "degree of ideal    %16lu\n", (unsigned long)matrix->ncols);
    fprintf(file, "#dense rows        %16lu\n", (unsigned long)matrix->nnfs);
    fprintf(file, "#normal forms      %16lu\n", nfc);
    fprintf(file, "deg. elim. pol.    %16lu\n", (unsigned long)(lex->g_lm[lex->nvars-1]));
    fprintf(file, "size of basis      %16lu\n", (unsigned long)(lex->ngens));
    fprintf(file, "#terms in basis    %16lu\n", (unsigned long)(lex->nterms));
    fprintf(file, "-----------------------------------------\n\n");
  }
}


/* Threshold on D for parallelism in fglmc_mulvec: below it, the sequential
 * path is used (fglmc_gemm_sub has its own threshold). */
#define FGLMC_PAR_MIN 256

/* Threads for FLINT (products, echelon form, block solving) :
 * activated modulo only one prime */
static int fglmc_flint_threads_push(int t){
  const int old = flint_get_num_threads();
  if(t > 1) {
      flint_set_num_threads(t);
  }
  return old;
}
static void fglmc_flint_threads_pop(int old){
  flint_set_num_threads(old);
}

#define FGLM_ORDER_LEX     0
#define FGLM_ORDER_GREVLEX 1

static inline CF_t fglmc_addmod(CF_t a, CF_t b, CF_t p){
  CF_t s = a + b; return s >= p ? s - p : s;          /* p < 2^31 */
}
static inline CF_t fglmc_negmod(CF_t a, CF_t p){ return a ? p - a : 0; }

static int fglmc_cmp(const int32_t *a, const int32_t *b, int32_t nv, int ord){
  if(ord == FGLM_ORDER_LEX){
    for(int32_t i = 0; i < nv; i++)
      if(a[i] != b[i]) return a[i] > b[i] ? 1 : -1;
    return 0;
  }
  int64_t da = 0, db = 0;
  for(int32_t i = 0; i < nv; i++){ da += a[i]; db += b[i]; }
  if(da != db) return da > db ? 1 : -1;
  for(int32_t i = nv - 1; i >= 0; i--)
    if(a[i] != b[i]) return a[i] < b[i] ? 1 : -1;
  return 0;
}

/* Factor of the 64-bit products in the delayed accumulations. With
 * AVX-512DQ, 64-bit factors give vpmullq; with 32-bit ones, GCC widens them
 * (vpmuludq plus shuffles). Measured on the FGLM of a 12-variable example
 * (D = 4096): about 10% faster with 64-bit factors on AMD Zen 4, same time
 * on Intel Cascade Lake, where vpmullq is slow but the kernel is not limited
 * by the products. Without AVX-512DQ, 64-bit products are emulated, so
 * 32-bit factors are used. */
#if defined(__AVX512DQ__)
typedef uint64_t fglmc_fac_t;
#else
typedef uint32_t fglmc_fac_t;
#endif

/* At -O2, GCC leaves the inner loops of fglmc_mulvec scalar (very cheap cost
 * model); this cost model lets it vectorize them. GCC < 12 does not
 * vectorize at -O2: tree-vectorize. */
#if defined(__GNUC__) && !defined(__clang__)
#define FGLMC_VECTORIZE \
  __attribute__((optimize("tree-vectorize", "vect-cost-model=dynamic")))
#else
#define FGLMC_VECTORIZE
#endif

/* Products by x_n with dot products: the dense rows of T_n (NF(x_n b_k)) are
 * the columns of the multiplication matrix; stored transposed (row l: the
 * coefficients of b_l in these rows), the dense part of the product is D dot
 * products of length tn_nd instead of tn_nd combinations of rows of length D:
 * about 1.6-2x faster (D = 4096 to 16384). Dot products of linalg-fglm.c
 * (libfglm), which need p <= 1515531528 (DOT2_ACC8_MAX_MODULUS there). */
#if defined(HAVE_AVX512_F) || defined(HAVE_AVX2)
#ifdef HAVE_FLINT_NMOD_H
#include <flint/nmod.h>
#endif
#define FGLMC_TN 1
#define FGLMC_TN_MAX_PRIME 1515531528
#define FGLMC_TN_SPLIT_BITS 56   // __DOT_SPLIT_BITS of linalg-fglm.c
#if defined(HAVE_AVX512_F)
#define FGLMC_DOT _nmod32_vec_dot_split_avx512
#define FGLMC_DOT3 _nmod32_vec_dot3_split_avx512
#else
#define FGLMC_DOT _nmod32_vec_dot_split_avx2
#define FGLMC_DOT3 _nmod32_vec_dot3_split_avx2
#endif
uint32_t FGLMC_DOT(const uint32_t *, const uint32_t *, int64_t, nmod_t,
                   uint64_t);
void FGLMC_DOT3(uint32_t *, const uint32_t *, const uint32_t *,
                const uint32_t *, const uint32_t *, int64_t, nmod_t, uint64_t);
#elif defined(MSOLVE_SIMD_DISPATCH_ENABLED)
/* the same with the dot products of the variants of libfglm selected at
 * runtime, see simd_dispatch.h, if any */
#ifdef HAVE_FLINT_NMOD_H
#include <flint/nmod.h>
#endif
#define FGLMC_TN 1
#define FGLMC_TN_MAX_PRIME 1515531528
#define FGLMC_TN_SPLIT_BITS 56   // __DOT_SPLIT_BITS of linalg-fglm.c
typedef uint32_t (*fglmc_dot_t)(const uint32_t *, const uint32_t *, int64_t,
                                nmod_t, uint64_t);
typedef void (*fglmc_dot3_t)(uint32_t *, const uint32_t *, const uint32_t *,
                             const uint32_t *, const uint32_t *, int64_t,
                             nmod_t, uint64_t);
#ifdef MSOLVE_SIMD_HAVE_V3
uint32_t _nmod32_vec_dot_split_avx2_v3(const uint32_t *, const uint32_t *,
                                       int64_t, nmod_t, uint64_t);
void _nmod32_vec_dot3_split_avx2_v3(uint32_t *, const uint32_t *,
                                    const uint32_t *, const uint32_t *,
                                    const uint32_t *, int64_t, nmod_t,
                                    uint64_t);
#endif
#ifdef MSOLVE_SIMD_HAVE_V4
uint32_t _nmod32_vec_dot_split_avx512_v4(const uint32_t *, const uint32_t *,
                                         int64_t, nmod_t, uint64_t);
void _nmod32_vec_dot3_split_avx512_v4(uint32_t *, const uint32_t *,
                                      const uint32_t *, const uint32_t *,
                                      const uint32_t *, int64_t, nmod_t,
                                      uint64_t);
#endif
/* the dot products of the level selected at runtime (libfglm has no
 * x86-64-v4-ifma variant), NULL at the baseline level */
static inline fglmc_dot_t fglmc_dot(void){
  switch(msolve_simd_level()){
    case MSOLVE_SIMD_V4IFMA:
    case MSOLVE_SIMD_V4:
#ifdef MSOLVE_SIMD_HAVE_V4
      return _nmod32_vec_dot_split_avx512_v4;
#endif
    case MSOLVE_SIMD_V3:
#ifdef MSOLVE_SIMD_HAVE_V3
      return _nmod32_vec_dot_split_avx2_v3;
#endif
    default:
      return NULL;
  }
}
static inline fglmc_dot3_t fglmc_dot3(void){
  switch(msolve_simd_level()){
    case MSOLVE_SIMD_V4IFMA:
    case MSOLVE_SIMD_V4:
#ifdef MSOLVE_SIMD_HAVE_V4
      return _nmod32_vec_dot3_split_avx512_v4;
#endif
    case MSOLVE_SIMD_V3:
#ifdef MSOLVE_SIMD_HAVE_V3
      return _nmod32_vec_dot3_split_avx2_v3;
#endif
    default:
      return NULL;
  }
}
#define FGLMC_DOT (fglmc_dot())
#define FGLMC_DOT3 (fglmc_dot3())
#define FGLMC_TN_RUNTIME 1
#endif

#ifdef FGLMC_TN
/* M->tn_t and M->tn_rows, if all the rows of T_n are computed and p is small
 * enough */
static void fglmc_tn_init(sp_multimatfglm_t *M){
  const szmat_t D = M->ncols;
  if(M->tn_t != NULL || M->nvars < 1 || M->charac > FGLMC_TN_MAX_PRIME){
    return;
  }
#ifdef FGLMC_TN_RUNTIME
  if(fglmc_dot() == NULL){
    return;
  }
#endif
  const szmat_t *sel = M->rowsel + (uint64_t)(M->nvars - 1) * D;
  szmat_t nd = 0;
  for(szmat_t k = 0; k < D; k++){
    if(sel[k] >= D){
      if(M->have_row != NULL && !M->have_row[sel[k] - D]){
        return;
      }
      nd++;
    }
  }
  if(nd == 0){
    return;
  }
  CF_t *T = malloc((uint64_t)D * nd * sizeof(CF_t));
  szmat_t *rows = malloc(nd * sizeof(szmat_t));
  if(T == NULL || rows == NULL){
    free(T);
    free(rows);
    return;
  }
  szmat_t r = 0;
  for(szmat_t k = 0; k < D; k++){
    if(sel[k] < D){
      continue;
    }
    const CF_t *row = M->dense_mat + (uint64_t)(sel[k] - D) * D;
    for(szmat_t l = 0; l < D; l++){
      T[(uint64_t)l * nd + r] = row[l];
    }
    rows[r++] = k;
  }
  M->tn_t = T;
  M->tn_rows = rows;
  M->tn_nd = nd;
}

/* w = NF(x_n m), v = NF(m), with M->tn_t; vd: tn_nd entries of workspace */
static void fglmc_mulvec_tn(CF_t *w, const sp_multimatfglm_t *M,
                            const CF_t *v, CF_t *vd){
  const szmat_t D = M->ncols, nd = M->tn_nd;
  const CF_t p = M->charac;
  const szmat_t *sel = M->rowsel + (uint64_t)(M->nvars - 1) * D;
  for(szmat_t r = 0; r < nd; r++){
    vd[r] = v[M->tn_rows[r]];
  }
  nmod_t mod;
  nmod_init(&mod, p);
  uint64_t pw;
  NMOD_RED(pw, UINT64_C(1) << FGLMC_TN_SPLIT_BITS, mod);
  const CF_t *T = M->tn_t;
  const slong n3 = (slong)(D / 3) * 3;
  const int nth = (M->nthreads > 1 && D >= FGLMC_PAR_MIN) ? M->nthreads : 1;
#pragma omp parallel for num_threads(nth) if(nth > 1)
  for(slong l = 0; l < n3; l += 3){
    FGLMC_DOT3(w + l, vd, T + (uint64_t)l * nd, T + (uint64_t)(l + 1) * nd,
               T + (uint64_t)(l + 2) * nd, nd, mod, pw);
  }
  for(slong l = n3; l < (slong)D; l++){
    w[l] = FGLMC_DOT(vd, T + (uint64_t)l * nd, nd, mod, pw);
  }
  /* trivial rows: NF(x_n b_k) = b_s */
  for(szmat_t k = 0; k < D; k++){
    const szmat_t s = sel[k];
    if(s < D && v[k]){
      const CF_t t = w[s] + v[k] - p;   /* p < 2^31: no overflow */
      w[s] = (t >> 31) ? t + p : t;
    }
  }
}
#endif

/* delayed accumulation on 64 bits; if a dense row which is not computed
 * (M->have_row) is needed, *missing is set to 1 (if missing != NULL) */
FGLMC_VECTORIZE
static void fglmc_mulvec(CF_t *w, const sp_multimatfglm_t *M, int32_t i,
                         const CF_t *v, uint64_t *acc, int *missing){
  const szmat_t D = M->ncols;
  const CF_t p = M->charac;
  const uint64_t pp = (uint64_t)p * p;
  const uint64_t Mred = ((UINT64_C(1) << 63) / pp) * pp;
  /* dense rows are added m at a time (products < (p-1)^2) to accumulators
   * kept below 2^63, then folded */
  const uint64_t q = (uint64_t)(p - 1) * (p - 1);
  uint32_t m = (uint32_t)(((UINT64_C(1) << 63) - 1) / (q ? q : 1));
  if(m < 1) m = 1;
  if(m > 8) m = 8;
#ifdef FGLMC_TN
  if(i == M->nvars - 1 && M->tn_t != NULL){
    /* acc: at least D >= tn_nd entries */
    fglmc_mulvec_tn(w, M, v, (CF_t *)acc);
    return;
  }
#endif
  const szmat_t *sel = M->rowsel + (uint64_t)i * D;
#ifdef _OPENMP
  if(M->nthreads > 1 && D >= FGLMC_PAR_MIN){
    /* parallelisation on the columns */
#pragma omp parallel num_threads(M->nthreads)
    {
      const int tid = omp_get_thread_num(), nth = omp_get_num_threads();
      const szmat_t l0 = (szmat_t)((uint64_t)D * tid / nth);
      const szmat_t l1 = (szmat_t)((uint64_t)D * (tid + 1) / nth);
      memset(acc + l0, 0, (l1 - l0) * sizeof(uint64_t));
      uint32_t nd = 0;
      for(szmat_t k = 0; k < D; k++){
        const fglmc_fac_t a = (fglmc_fac_t)v[k];
        if(!a) continue;
        const szmat_t s = sel[k];
        if(s < D){
          if(s >= l0 && s < l1){
            uint64_t t = acc[s] + a;
            acc[s] = t - (Mred & -(t >> 63));
          }
        } else {
          if(M->have_row != NULL && !M->have_row[s - D]){
            if(missing != NULL){
#pragma omp atomic write
              *missing = 1;
            }
            continue;
          }
          const CF_t *row = M->dense_mat + (uint64_t)(s - D) * D;
          for(szmat_t l = l0; l < l1; l++) acc[l] += (uint64_t)a * row[l];
          if(++nd == m){
            for(szmat_t l = l0; l < l1; l++) acc[l] -= Mred & -(acc[l] >> 63);
            nd = 0;
          }
        }
      }
      for(szmat_t l = l0; l < l1; l++) w[l] = (CF_t)(acc[l] % p);
    }
    return;
  }
#endif
  memset(acc, 0, D * sizeof(uint64_t));
  uint32_t nd = 0;
  for(szmat_t k = 0; k < D; k++){
    const fglmc_fac_t a = (fglmc_fac_t)v[k];
    if(!a) continue;
    const szmat_t s = sel[k];
    if(s < D){
      uint64_t t = acc[s] + a;
      acc[s] = t - (Mred & -(t >> 63));
    } else {
      if(M->have_row != NULL && !M->have_row[s - D]){
        if(missing != NULL) *missing = 1;
        continue;
      }
      const CF_t *row = M->dense_mat + (uint64_t)(s - D) * D;
      for(szmat_t l = 0; l < D; l++) acc[l] += (uint64_t)a * row[l];
      if(++nd == m){
        for(szmat_t l = 0; l < D; l++) acc[l] -= Mred & -(acc[l] >> 63);
        nd = 0;
      }
    }
  }
  for(szmat_t l = 0; l < D; l++) w[l] = (CF_t)(acc[l] % p);
}

/* Incremental LU decomposition */
typedef struct {
  szmat_t D, r;
  mp_limb_t p;
  CF_t *U;           /* D x D, rows 0..r-1                           */
  CF_t *PtT;         /* D x D: PtT[j][i] = U_j[piv[i]] for i >= j     */
  CF_t *L;           /* D x D, lower triangular                      */
  mp_limb_t *dinv;   /* inverse of L[t][t]                           */
  slong *piv;        /* pivots                                       */
  int nthr;          /* number of threads                            */
  uint64_t *tmp;
} fglmc_lu_t;

static int fglmc_lu_init(fglmc_lu_t *E, szmat_t D, CF_t p){
  E->D = D;
  E->r = 0;
  E->p = p;
  E->nthr = 1;
  E->U = malloc((uint64_t)D * D * sizeof(CF_t) + sizeof(CF_t));
  E->PtT = malloc((uint64_t)D * D * sizeof(CF_t) + sizeof(CF_t));
  E->L = malloc((uint64_t)D * D * sizeof(CF_t) + sizeof(CF_t));
  E->dinv = malloc((D + 1) * sizeof(mp_limb_t));
  E->piv = malloc((D + 1) * sizeof(slong));
  E->tmp = malloc((D + 1) * sizeof(uint64_t));
  return E->U && E->PtT && E->L && E->dinv && E->piv && E->tmp;
}
static void fglmc_lu_clear(fglmc_lu_t *E){
  free(E->U);
  free(E->PtT);
  free(E->L);
  free(E->dinv);
  free(E->piv);
  free(E->tmp);
}

static void fglmc_gemm_sub(mp_limb_t *B, const slong ldb,
                           const mp_limb_t *C, const slong ldc,
                           const CF_t *U, const slong ldu,
                           const slong K, const slong n, const slong w,
                           const mp_limb_t p, const int nthr,
                           const szmat_t *uidx);

/* Reduce w by the rows U_j, j0 <= j < r.
 * Returns 1 if w becomes 0 */
FGLMC_VECTORIZE
static int fglmc_lu_reduce(fglmc_lu_t *E, mp_limb_t *w, slong j0, mp_limb_t *a){
  const slong D = E->D, r = E->r;
  const mp_limb_t p = E->p;
  const uint64_t pp = (uint64_t)p * p;
  const uint64_t Mred = ((UINT64_C(1) << 63) / pp) * pp;
  /* coefficients: forward substitution on the pivots, PtT row by row
   * (t_i = w[piv_i] - sum_{j<i} a_j U_j[piv_i]), delayed reduction */
  const slong n = r - j0;
  const uint64_t q = (uint64_t)(p - 1) * (p - 1);
  uint32_t m = (uint32_t)(((UINT64_C(1) << 63) - 1) / (q ? q : 1));
  if(m < 1) m = 1;
  if(m > 8) m = 8;
  uint64_t *t = E->tmp;
  for(slong i = 0; i < n; i++) t[i] = w[E->piv[j0 + i]];
  uint32_t nd = 0;
  for(slong j = 0; j < n; j++){
    const mp_limb_t aj = (mp_limb_t)(t[j] % p);
    a[j] = aj;
    if(!aj) continue;
    const fglmc_fac_t na = (fglmc_fac_t)(p - aj);
    const CF_t *Pj = E->PtT + (uint64_t)(j0 + j) * D + j0;
    for(slong i = j + 1; i < n; i++) t[i] += (uint64_t)na * Pj[i];
    if(++nd == m){
      for(slong i = j + 1; i < n; i++) t[i] -= Mred & -(t[i] >> 63);
      nd = 0;
    }
  }
  /* w -= a U[j0..r) (in parallel above the threshold of fglmc_gemm_sub) */
  fglmc_gemm_sub(w, D, a, n, E->U + (uint64_t)j0 * D, D, 1, n, D, p,
                 E->nthr, NULL);
  for(slong l = 0; l < D; l++){
      if(w[l]){
          return 0;
      }
  }
  return 1;
}

/* Insert w if reduced and non zero */
static void fglmc_lu_insert(fglmc_lu_t *E, const mp_limb_t *w, const mp_limb_t *a){
  const slong D = E->D, r = E->r;
  const mp_limb_t p = E->p;
  slong pv = 0;
  while(!w[pv]) {
      pv++;
  }
  const mp_limb_t d = w[pv];
  const mp_limb_t inv = n_invmod(d, p);
  CF_t *Ur = E->U + (uint64_t)r * D;
  for(slong l = 0; l < D; l++){
      Ur[l] = w[l] ? (CF_t)(((uint64_t)w[l] * inv) % p) : 0;
  }
  CF_t *Lr = E->L + (uint64_t)r * D;
  for(slong j = 0; j < r; j++){
      Lr[j] = (CF_t)a[j];
  }
  Lr[r] = (CF_t)d;
  E->dinv[r] = inv;
  for(slong j = 0; j < r; j++){
      E->PtT[(uint64_t)j * D + r] = E->U[(uint64_t)j * D + pv];
  }
  E->PtT[(uint64_t)r * D + r] = 1;
  E->piv[r] = pv;
  E->r++;
}

/* B -= C U mod p, with B (K x w), C (K x n) and U (n x w) given by their first
 * entry and their row strides; entries of B and C are reduced modulo p, U
 * has 32-bit entries. Tiles of FGLMC_RB rows and FGLMC_WB columns; the
 * products are accumulated in 64-bit integers kept below 2^63, m at a time
 * before folding (m depends on p: 8 for p < 2^30).
 * If uidx != NULL, the row j of U is the row uidx[j] of the array U. */
#ifndef FGLMC_RB
#define FGLMC_RB 32
#endif
#ifndef FGLMC_WB
#define FGLMC_WB 512
#endif
#ifndef FGLMC_GEMM_PAR
#define FGLMC_GEMM_PAR (UINT64_C(1) << 18) // min. K n w for threads
#endif

/* _nmod_mat_mul_u32 (FLINT >= 3.7, not released yet: enabled with
 * -DFGLMC_MUL_U32). It is used for p > 2^30 + 1, where the kernel below
 * folds every m < 8 products: FGLM of a 12-variable example (D = 4096, -t 1)
 * is 30% (Zen 4) to 42% (Cascade Lake) faster for m = 6 and 45% to 54% for
 * m = 2. For p < 2^30 (m = 8), it is a few % slower, the kernel below
 * skipping the zero entries of C. It is slower for K = 4, and for K = 8 with
 * large n. */
#if defined(FGLMC_MUL_U32) && __FLINT_RELEASE >= 30700
#include <flint/nmod.h>
#define FGLMC_USE_MUL_U32 1
#ifndef FGLMC_MUL_U32_MIN
#define FGLMC_MUL_U32_MIN 12   // min. K for _nmod_mat_mul_u32
#endif
/* B -= C U as above (uidx == NULL) with _nmod_mat_mul_u32. Returns 0 if
 * FLINT does not handle it (B unchanged). */
static int fglmc_gemm_sub_u32(mp_limb_t *B, const slong ldb,
                              const mp_limb_t *C, const slong ldc,
                              const CF_t *U, const slong ldu,
                              const slong K, const slong n, const slong w,
                              const mp_limb_t p){
  uint32_t *C32 = malloc((uint64_t)K * n * sizeof(uint32_t));
  uint32_t *T = malloc((uint64_t)K * w * sizeof(uint32_t));
  int ok = (C32 != NULL && T != NULL);
  if(ok){
    for(slong i = 0; i < K; i++){
      for(slong j = 0; j < n; j++){
        C32[(uint64_t)i * n + j] = (uint32_t)C[(uint64_t)i * ldc + j];
      }
    }
    nmod_t mod;
    nmod_init(&mod, p);
    ok = _nmod_mat_mul_u32(T, w, C32, n, U, ldu, K, n, w, mod);
  }
  if(ok){
    for(slong i = 0; i < K; i++){
      mp_limb_t *b = B + (uint64_t)i * ldb;
      const uint32_t *t = T + (uint64_t)i * w;
      for(slong l = 0; l < w; l++){
        b[l] = (b[l] >= t[l]) ? b[l] - t[l] : b[l] + p - t[l];
      }
    }
  }
  free(C32);
  free(T);
  return ok;
}
#endif

FGLMC_VECTORIZE
static void fglmc_gemm_sub(mp_limb_t *B, const slong ldb,
                           const mp_limb_t *C, const slong ldc,
                           const CF_t *U, const slong ldu,
                           const slong K, const slong n, const slong w,
                           const mp_limb_t p, const int nthr,
                           const szmat_t *uidx){
  if(K == 0 || n == 0 || w == 0) return;
  const uint64_t pp = (uint64_t)p * p;
  const uint64_t Mred = ((UINT64_C(1) << 63) / pp) * pp;
  const uint64_t q = (uint64_t)(p - 1) * (p - 1);
  slong m = (slong)(((UINT64_C(1) << 63) - 1) / (q ? q : 1));
  if(m < 1) m = 1;
  if(m > 8) m = 8;
#ifdef FGLMC_USE_MUL_U32
  if(m < 8 && K >= FGLMC_MUL_U32_MIN && uidx == NULL
     && fglmc_gemm_sub_u32(B, ldb, C, ldc, U, ldu, K, n, w, p)){
    return;
  }
#endif
  (void)nthr;
  /* column tiles in parallel; in a column tile, the rows j0..j1-1 of U are
   * used by FGLMC_RB rows of C */
#pragma omp parallel for num_threads(nthr) schedule(static) \
  if(nthr > 1 && (uint64_t)K * n * w >= FGLMC_GEMM_PAR)
  for(slong l0 = 0; l0 < w; l0 += FGLMC_WB){
    const slong wl = (w - l0 < FGLMC_WB) ? w - l0 : FGLMC_WB;
    uint64_t acc[FGLMC_RB][FGLMC_WB];
    for(slong i0 = 0; i0 < K; i0 += FGLMC_RB){
      const slong nr = (K - i0 < FGLMC_RB) ? K - i0 : FGLMC_RB;
      for(slong a = 0; a < nr; a++) memset(acc[a], 0, wl * sizeof(uint64_t));
      for(slong j0 = 0; j0 < n; j0 += m){
        const slong j1 = (j0 + m < n) ? j0 + m : n;
        for(slong a = 0; a < nr; a++){
          /* the (at most m) nonzero terms of the group in one pass, padded
           * with zero coefficients to 4 or 8 terms */
          const mp_limb_t *cr = C + (uint64_t)(i0 + a) * ldc;
          fglmc_fac_t c[8];
          const CF_t *u[8];
          int nz = 0;
          for(slong j = j0; j < j1; j++){
            if(cr[j]){
              c[nz] = (fglmc_fac_t)cr[j];
              u[nz] = U + (uint64_t)(uidx ? uidx[j] : j) * ldu + l0;
              nz++;
            }
          }
          if(!nz) continue;
          const int nt = (nz <= 4) ? 4 : 8;
          for(int z = nz; z < nt; z++){
            c[z] = 0;
            u[z] = u[0];
          }
          uint64_t *ac = acc[a];
          const fglmc_fac_t c0 = c[0], c1 = c[1], c2 = c[2], c3 = c[3];
          const CF_t *u0 = u[0], *u1 = u[1], *u2 = u[2], *u3 = u[3];
          if(nt == 4){
            for(slong l = 0; l < wl; l++){
              const uint64_t t = ac[l] + (uint64_t)c0 * u0[l] + (uint64_t)c1 * u1[l]
                                       + (uint64_t)c2 * u2[l] + (uint64_t)c3 * u3[l];
              ac[l] = t - (Mred & -(t >> 63));
            }
          } else {
            const fglmc_fac_t c4 = c[4], c5 = c[5], c6 = c[6], c7 = c[7];
            const CF_t *u4 = u[4], *u5 = u[5], *u6 = u[6], *u7 = u[7];
            for(slong l = 0; l < wl; l++){
              const uint64_t t = ac[l] + (uint64_t)c0 * u0[l] + (uint64_t)c1 * u1[l]
                                       + (uint64_t)c2 * u2[l] + (uint64_t)c3 * u3[l]
                                       + (uint64_t)c4 * u4[l] + (uint64_t)c5 * u5[l]
                                       + (uint64_t)c6 * u6[l] + (uint64_t)c7 * u7[l];
              ac[l] = t - (Mred & -(t >> 63));
            }
          }
        }
      }
      for(slong a = 0; a < nr; a++){
        mp_limb_t *bl = B + (uint64_t)(i0 + a) * ldb + l0;
        for(slong l = 0; l < wl; l++){
          const mp_limb_t sv = (mp_limb_t)(acc[a][l] % p);
          bl[l] = (bl[l] >= sv) ? bl[l] - sv : bl[l] + p - sv;
        }
      }
    }
  }
}

/* row stride of a FLINT matrix (windows included) */
static inline slong fglmc_stride(const nmod_mat_t A){
#if __FLINT_RELEASE >= 30300
  return A->stride;
#else
  /* rows pointers: valid as long as the rows are not permuted (no
   * nmod_mat_swap_rows, LU or rref on A) */
  return (A->r > 1) ? (slong)(nmod_mat_entry_ptr(A, 1, 0) - nmod_mat_entry_ptr(A, 0, 0))
                    : A->c;
#endif
}

#define FGLMC_NB 64      // panel width of the triangular solve

/* Reduces the rows of B against the rows a..b-1 of E, B being already reduced
 * against the rows 0..a-1: B -= C U[a..b), C (K x (b - a)) receiving the
 * coefficients. */
static void fglmc_lu_reduce_range(fglmc_lu_t *E, nmod_mat_t B, nmod_mat_t C,
                                  const slong a, const slong b){
  const slong K = B->r, n = b - a, D = E->D;
  const mp_limb_t p = E->p;
  nmod_mat_init(C, K, n, p);
  if(n == 0 || K == 0) return;
  const slong ldb = fglmc_stride(B), ldc = fglmc_stride(C);
  mp_limb_t *Cp = nmod_mat_entry_ptr(C, 0, 0);
  /* Bp = B[:, piv[a..b)] */
  mp_limb_t *Bp = malloc((uint64_t)K * n * sizeof(mp_limb_t));
  for(slong i = 0; i < K; i++){
    const mp_limb_t *bi = nmod_mat_entry_ptr(B, i, 0);
    for(slong j = 0; j < n; j++) Bp[(uint64_t)i * n + j] = bi[E->piv[a + j]];
  }
  /* C T = Bp with T = PtT[a..b, a..b] unit upper triangular: by panels of
   * FGLMC_NB columns, substitution inside a panel, then update of the next
   * columns of Bp */
  const CF_t *T = E->PtT + (uint64_t)a * D + a;
  for(slong jb = 0; jb < n; jb += FGLMC_NB){
    const slong je = (jb + FGLMC_NB < n) ? jb + FGLMC_NB : n;
    for(slong i = 0; i < K; i++){
      mp_limb_t *bp = Bp + (uint64_t)i * n;
      mp_limb_t *c = Cp + (uint64_t)i * ldc;
      for(slong l = jb; l < je; l++){
        const mp_limb_t cl = bp[l];
        c[l] = cl;
        if(!cl) continue;
        const uint64_t ncl = p - cl;
        const CF_t *tr = T + (uint64_t)l * D;
        for(slong j = l + 1; j < je; j++){
          if(tr[j]) bp[j] = (mp_limb_t)((bp[j] + ncl * tr[j]) % p);
        }
      }
    }
    if(je < n){
      fglmc_gemm_sub(Bp + je, n, Cp + jb, ldc, T + (uint64_t)jb * D + je, D,
                     K, je - jb, n - je, p, E->nthr, NULL);
    }
  }
  free(Bp);
  /* B -= C U[a..b) */
  fglmc_gemm_sub(nmod_mat_entry_ptr(B, 0, 0), ldb, Cp, ldc,
                 E->U + (uint64_t)a * D, D, K, n, D, p, E->nthr, NULL);
}

/* Candidates */
typedef struct {
    const int32_t *e;
    szmat_t parent;
    int32_t var;
} fglmc_cand_t;
typedef struct {
    fglmc_cand_t *a;
    uint64_t n;
    int32_t nv;
    int ord;
} fglmc_heap_t;

static inline int fglmc_hless(const fglmc_heap_t *H, uint64_t i, uint64_t j){
  return fglmc_cmp(H->a[i].e, H->a[j].e, H->nv, H->ord) < 0;
}
static void fglmc_hpush(fglmc_heap_t *H, fglmc_cand_t c){
  uint64_t i = H->n++;
  H->a[i] = c;
  while(i && fglmc_hless(H, i, (i - 1) / 2)){
    fglmc_cand_t t = H->a[i];
    H->a[i] = H->a[(i - 1) / 2];
    H->a[(i - 1) / 2] = t;
    i = (i - 1) / 2;
  }
}
static fglmc_cand_t fglmc_hpop(fglmc_heap_t *H){
  fglmc_cand_t top = H->a[0];
  H->a[0] = H->a[--H->n];
  uint64_t i = 0;
  for(;;){
    uint64_t l = 2 * i + 1, r = l + 1, m = i;
    if(l < H->n && fglmc_hless(H, l, m)){
        m = l;
    }
    if(r < H->n && fglmc_hless(H, r, m)){
        m = r;
    }
    if(m == i){
        break;
    }
    fglmc_cand_t t = H->a[i];
    H->a[i] = H->a[m];
    H->a[m] = t;
    i = m;
  }
  return top;
}

/* FGLM for lex
 * Monomials m without any xn are scanned in increasing lex order
 * For each of them, we deal with m x_n^k by block
 * Fills lex: the staircase S, the leading monomials g_lm and g_ntail
 * Returns 1 on success, 0 otherwise (in particular if ord is not lex). */
/* block sizes; can be set at compile time (-DFGLMC_KMAX=...) */
#ifndef FGLMC_KMAX
#define FGLMC_KMAX 256   // max size of a block
#endif
#ifndef FGLMC_KSUB
#define FGLMC_KSUB 64    // sub-blocks reduced together inside a block
#endif
#define FGLMC_VLEN 16    // vectors handled one by one

/* m x_n^k is added to the staircase: S[t] = m x_n^k, then t++ */
static inline void fglmc_new_stair(const int32_t *m, const int32_t k,
                                   const int32_t nv, int32_t *S,
                                   szmat_t *t){
    int32_t *e = S + (uint64_t)(*t) * nv;
    memcpy(e, m, nv * sizeof(int32_t));
    e[nv - 1] = k;
    (*t)++;
}

/* m x_n^k is a new leading monomial of the lex Gb; its tail lives in
 * s_0, ..., s_{t-1} (the t current elements of the staircase) */
static inline void fglmc_new_head(fglm_lex_staircase_t *lex,
                                  const int32_t *m, const int32_t k,
                                  const int32_t nv, const szmat_t t){
    int32_t *g = lex->g_lm + (uint64_t)lex->ngens * nv;
    memcpy(g, m, nv * sizeof(int32_t));
    g[nv - 1] = k;
    lex->g_ntail[lex->ngens] = t;
    lex->ncoeffs += t;
    lex->ngens++;
}

#ifndef FGLMC_NREL
#define FGLMC_NREL 32    // relations solved together
#endif

/* Relations waiting for their coefficients */
typedef struct {
  mp_limb_t *A;     // FGLMC_NREL x D: coefficients a against the rows of U
  mp_limb_t *X;     // FGLMC_NREL x D
  uint64_t *off;    // offset of the relation in coeffs
  szmat_t *len;     // number of coefficients (t)
  uint32_t n;
} fglmc_rel_t;

/* Coefficients of the pending relations: X Lt = A, Lt lower triangular
 * (row m: L_m[0..m), diagonal L[m][m]), by panels of FGLMC_NB rows from the
 * last one, the other rows being updated by fglmc_gemm_sub (L read once for
 * all the relations); c = -X. */
FGLMC_VECTORIZE
static void fglmc_rel_flush(fglmc_lu_t *E, fglmc_rel_t *R, CF_t *coeffs){
  const slong K = R->n, D = E->D;
  const mp_limb_t p = E->p;
  if(K == 0) return;
  slong r = 0;
  for(slong i = 0; i < K; i++){
      if((slong)R->len[i] > r) r = R->len[i];
  }
  for(slong i = 0; i < K; i++){
      mp_limb_t *a = R->A + (uint64_t)i * D;
      for(slong m = R->len[i]; m < r; m++) a[m] = 0;
  }
  const uint64_t pp = (uint64_t)p * p;
  const uint64_t Mred = ((UINT64_C(1) << 63) / pp) * pp;
  const uint64_t q = (uint64_t)(p - 1) * (p - 1);
  uint32_t nf = (uint32_t)(((UINT64_C(1) << 63) - 1) / (q ? q : 1));
  if(nf < 1) nf = 1;
  if(nf > 8) nf = 8;
  for(slong m1 = r; m1 > 0;){
    const slong m0 = (m1 > FGLMC_NB) ? m1 - FGLMC_NB : 0;
    for(slong i = 0; i < K; i++){
      /* inside the panel: delayed reduction of a[m0..m) */
      mp_limb_t *a = R->A + (uint64_t)i * D;
      mp_limb_t *x = R->X + (uint64_t)i * D;
      uint32_t nd = 0;
      for(slong m = m1 - 1; m >= m0; m--){
        const mp_limb_t xm = (mp_limb_t)((a[m] % p) * E->dinv[m] % p);
        x[m] = xm;
        if(!xm) continue;
        const fglmc_fac_t nx = (fglmc_fac_t)(p - xm);
        const CF_t *Lm = E->L + (uint64_t)m * D;
        for(slong k = m0; k < m; k++) a[k] += (uint64_t)nx * Lm[k];
        if(++nd == nf){
          for(slong k = m0; k < m; k++) a[k] -= Mred & -(a[k] >> 63);
          nd = 0;
        }
      }
    }
    if(m0 > 0){
      /* A[:, 0..m0) -= X[:, m0..m1) L[m0..m1, 0..m0) */
      fglmc_gemm_sub(R->A, D, R->X + m0, D, E->L + (uint64_t)m0 * D, D,
                     K, m1 - m0, m0, p, E->nthr, NULL);
    }
    m1 = m0;
  }
  for(slong i = 0; i < K; i++){
      const mp_limb_t *x = R->X + (uint64_t)i * D;
      CF_t *c = coeffs + R->off[i];
      for(slong m = 0; m < (slong)R->len[i]; m++){
          c[m] = x[m] ? (CF_t)(p - x[m]) : 0;
      }
  }
  R->n = 0;
}

/* Relation for the current leading monomial: its coefficients against
 * s_0, ..., s_{t-1} go to coeffs[lex->ncoeffs .. lex->ncoeffs + t) (when R
 * is flushed), coeffs being enlarged if needed. Returns 0 if the allocation
 * fails. */
static int fglmc_push_relation_at(fglmc_lu_t *E, fglmc_rel_t *R,
                                  const mp_limb_t *al, const uint64_t off,
                                  const szmat_t t,
                                  CF_t **coeffs, uint64_t *cap_c){
    if(off + t > *cap_c){
        uint64_t c = *cap_c;
        while(off + t > c) c *= 2;
        CF_t *nc = realloc(*coeffs, c * sizeof(CF_t));
        if(nc == NULL) return 0;
        *coeffs = nc;
        *cap_c = c;
    }
    const uint32_t i = R->n++;
    memcpy(R->A + (uint64_t)i * E->D, al, t * sizeof(mp_limb_t));
    R->off[i] = off;
    R->len[i] = t;
    if(R->n == FGLMC_NREL){
        fglmc_rel_flush(E, R, *coeffs);
    }
    return 1;
}

static int fglmc_push_relation(fglmc_lu_t *E, fglmc_rel_t *R,
                               const mp_limb_t *al,
                               const fglm_lex_staircase_t *lex,
                               const szmat_t t,
                               CF_t **coeffs, uint64_t *cap_c){
    return fglmc_push_relation_at(E, R, al, lex->ncoeffs, t, coeffs, cap_c);
}

/* Parent of a new element m x_n^k of the staircase or of a new lm (trace
 * over Q): x_var times the parent of the prefix for k = 0, x_n times the
 * previous element of the chain (s_{t-1}) otherwise */
static inline void fglmc_set_parent(szmat_t *parent, int32_t *var,
                                    const fglmc_cand_t *u, const uint64_t k,
                                    const szmat_t t, const int32_t xn){
    if(k == 0){
        *parent = u->parent;
        *var = u->var;
    } else {
        *parent = t - 1;
        *var = xn;
    }
}

/* If tr != NULL, the parents of the elements of the staircase and of the
 * leading monomials are recorded in tr (trace over Q). */
/* Dense rows computed on demand (normal forms by core_nf, see hilbert.c):
 * fill computes the dense rows rows[0..n) of M, returns 0 on failure. */
typedef struct {
  int (*fill)(void *ctx, sp_multimatfglm_t *M, const szmat_t *rows,
              szmat_t n, const int info_level);
  void *ctx;
} fglmc_rows_t;

/* computes, if needed, the rows of the matrix of x_i used by the product
 * with v. Returns 0 on failure. */
static int fglmc_need_rows(const fglmc_rows_t *rp, sp_multimatfglm_t *M,
                           const int32_t i, const CF_t *v,
                           const int info_level){
  if(rp == NULL || rp->fill == NULL || M->have_row == NULL) return 1;
  const szmat_t D = M->ncols;
  const szmat_t *sel = M->rowsel + (uint64_t)i * D;
  szmat_t *rows = malloc((D + 1) * sizeof(szmat_t));
  szmat_t n = 0;
  for(szmat_t k = 0; k < D; k++){
    if(v[k] && sel[k] >= D && !M->have_row[sel[k] - D]){
      rows[n++] = sel[k] - D;
    }
  }
  int ok = 1;
  if(n > 0) ok = rp->fill(rp->ctx, M, rows, n, info_level);
  free(rows);
  return ok;
}

/* 1 if the product of v by the matrix of x_i needs a dense row which is
 * not computed yet */
static int fglmc_rows_missing(const sp_multimatfglm_t *M, const int32_t i,
                              const CF_t *v){
  if(M->have_row == NULL) return 0;
  const szmat_t D = M->ncols;
  const szmat_t *sel = M->rowsel + (uint64_t)i * D;
  for(szmat_t k = 0; k < D; k++){
    if(v[k] && sel[k] >= D && !M->have_row[sel[k] - D]) return 1;
  }
  return 0;
}

/* Bound on the chain of the prefix e: the chain stops before x_n^kmax.
 * Returns 0 if e is a multiple of a lm free of x_n (no chain). */
static uint64_t fglmc_kmax(const fglm_lex_staircase_t *lex, const int32_t *e,
                           const int32_t nv, const szmat_t D){
  const int32_t xn = nv - 1;
  uint64_t kmax = (uint64_t)D + 1;
  for(int32_t l = 0; l < lex->ngens; l++){
    const int32_t *lm = lex->g_lm + (uint64_t)l * nv;
    int div = 1;
    for(int32_t i = 0; i < xn && div; i++) {
        if(lm[i] > e[i]) {
            div = 0;
        }
    }
    if(!div) continue;
    if(lm[xn] == 0){
        return 0;
    }
    if((uint64_t)lm[xn] < kmax) {
        kmax = lm[xn];
    }
  }
  return kmax;
}

#ifndef FGLMC_PRE
#define FGLMC_PRE 32     // vectors reduced together ahead of the candidates
#endif

/* Candidates taken ahead from the heap (increasing order). The first
 * vectors of their chains (NF(e x_n^k), k < len) are reduced together
 * against the rows 0..r0-1 of the LU, U being read once. */
typedef struct {
  fglmc_cand_t *c;
  uint32_t *off;     // first row of c[i] in V and B
  uint32_t *len;     // number of vectors of c[i]
  uint32_t n, h;     // number of candidates, next one
  CF_t *V;           // FGLMC_PRE x D: vectors, not reduced
  nmod_mat_t B, C;   // reduced vectors, coefficients (K x r0)
  /* buffers of fglmc_mulvec_multi */
  mp_limb_t *Cb, *Bb;  // FGLMC_PRE x D
  szmat_t *uidx;       // D
  const CF_t **vp;     // FGLMC_PRE
  CF_t **wp;           // FGLMC_PRE
  slong r0;
  int init;
} fglmc_pre_t;

static void fglmc_pre_clear(fglmc_pre_t *Q){
  if(Q->init){
      nmod_mat_clear(Q->B);
      nmod_mat_clear(Q->C);
      Q->init = 0;
  }
  Q->n = Q->h = 0;
}

/* Number of vectors taken ahead for a chain whose length is at most b:
 * h[a] counts the previous chains with this bound which used a vectors.
 * A vector reduced ahead costs about half of a vector reduced alone, hence
 * the largest a reached by half of these chains. */
static uint64_t fglmc_predict(const uint32_t *h, const uint64_t b){
  uint64_t n = 0;
  for(uint64_t a = 1; a <= FGLMC_VLEN; a++) n += h[a];
  if(n < 8) return b;
  uint64_t s = 0;
  for(uint64_t a = FGLMC_VLEN; a > 1; a--){
    s += h[a];
    if(2 * s >= n) return a < b ? a : b;
  }
  return 1;
}

/* W[i] = V[i] T_var for i < K: the dense rows of T_var used by one of the
 * V[i] are read once (kernel of fglmc_gemm_sub). These rows must be
 * computed. Buffers: Cb, Bb (K x D), uidx (D). */
static void fglmc_mulvec_multi(CF_t *const *W, const CF_t *const *V,
                               const slong K, const sp_multimatfglm_t *M,
                               const int32_t var, mp_limb_t *Cb,
                               mp_limb_t *Bb, szmat_t *uidx, const int nthr){
  const szmat_t D = M->ncols;
  const mp_limb_t p = M->charac;
  const szmat_t *sel = M->rowsel + (uint64_t)var * D;
  /* columns k of V whose row of T_var is dense and used */
  slong nd = 0;
  for(szmat_t k = 0; k < D; k++){
    if(sel[k] < D) continue;
    for(slong i = 0; i < K; i++){
      if(V[i][k]){
        uidx[nd++] = k;
        break;
      }
    }
  }
  /* B = trivial rows part, C = -V on the dense columns */
  memset(Bb, 0, (uint64_t)K * D * sizeof(mp_limb_t));
  for(slong i = 0; i < K; i++){
    const CF_t *v = V[i];
    mp_limb_t *b = Bb + (uint64_t)i * D;
    mp_limb_t *c = Cb + (uint64_t)i * nd;
    for(szmat_t k = 0; k < D; k++){
      if(v[k] && sel[k] < D) b[sel[k]] = fglmc_addmod(b[sel[k]], v[k], p);
    }
    for(slong j = 0; j < nd; j++){
      c[j] = fglmc_negmod(v[uidx[j]], p);
    }
  }
  for(slong j = 0; j < nd; j++){
    uidx[j] = sel[uidx[j]] - D;
  }
  /* B -= C N = B + V N */
  fglmc_gemm_sub(Bb, D, Cb, nd, M->dense_mat, D, K, nd, D, p, nthr, uidx);
  for(slong i = 0; i < K; i++){
    const mp_limb_t *b = Bb + (uint64_t)i * D;
    for(szmat_t l = 0; l < D; l++) W[i][l] = (CF_t)b[l];
  }
}

/* Fills Q with the next candidates of H (the unused ones of Q go back to
 * H first). clen[s] is the length of the
 * chain starting at the element s of the staircase: the chain of x_i m is
 * not longer than the one of m, hence at most clen[parent] + 1 vectors
 * (the last one may give a relation). */
static void fglmc_prefetch(fglmc_pre_t *Q, fglmc_heap_t *H, fglmc_lu_t *E,
                           const sp_multimatfglm_t *Mt,
                           const fglm_lex_staircase_t *lex, const CF_t *Vs,
                           const uint32_t *clen,
                           const uint32_t (*chist)[FGLMC_VLEN + 1],
                           const int32_t *last, uint64_t *acc){
  const szmat_t D = Mt->ncols;
  const int32_t nv = Mt->nvars, xn = nv - 1;
  /* candidates not used yet go back to the heap */
  for(uint32_t i = Q->h; i < Q->n; i++){
      fglmc_hpush(H, Q->c[i]);
  }
  fglmc_pre_clear(Q);
  uint32_t K = 0;
  while(H->n && Q->n < FGLMC_PRE){
    const fglmc_cand_t u = H->a[0];
    const int32_t *prev = Q->n ? Q->c[Q->n - 1].e : last;
    if(prev && !memcmp(prev, u.e, nv * sizeof(int32_t))){
      /* same monomial from another parent: tighter bound on the chain */
      fglmc_hpop(H);
      uint32_t *c = Q->len + Q->n - 1;
      if(Q->n && u.parent != UINT32_MAX && *c > clen[u.parent] + 1){
        K -= *c - (clen[u.parent] + 1);
        *c = clen[u.parent] + 1;
      }
      /* (the bound only decreases: the prediction stays an upper bound) */
      continue;
    }
    uint64_t c = 0;
    if(u.parent != UINT32_MAX){
      c = fglmc_kmax(lex, u.e, nv, D);
      if(c > (uint64_t)clen[u.parent] + 1) c = clen[u.parent] + 1;
      if(c > FGLMC_VLEN) c = FGLMC_VLEN;
      /* at most D - r new elements of the staircase, then a relation */
      if(c > (uint64_t)(D - E->r) + 1) c = (uint64_t)(D - E->r) + 1;
      if(c) c = fglmc_predict(chist[c], c);
      if(c > FGLMC_PRE) c = FGLMC_PRE;
      /* normal forms are left to the main loop (computed only if needed) */
      if(c && fglmc_rows_missing(Mt, u.var, Vs + (uint64_t)u.parent * D)){
          c = 0;
      }
    }
    if(K + c > FGLMC_PRE && Q->n > 0) break;
    fglmc_hpop(H);
    Q->c[Q->n] = u;
    Q->len[Q->n] = (uint32_t)c;
    Q->n++;
    K += (uint32_t)c;
  }
  /* vectors NF(e x_n^k), k < len: first ones by variable, then level by
   * level (products by x_n) */
  K = 0;
  for(uint32_t i = 0; i < Q->n; i++){
    Q->off[i] = K;
    K += Q->len[i];
  }
  for(int32_t var = 0; var <= FGLMC_VLEN + xn; var++){
    const uint32_t k = (var < xn) ? 0 : (uint32_t)(var - xn + 1);
    if(k >= FGLMC_VLEN) break;
    slong nk = 0;
    for(uint32_t i = 0; i < Q->n; i++){
      if(Q->len[i] <= k || (k == 0 && Q->c[i].var != var)) continue;
      CF_t *row = Q->V + (uint64_t)(Q->off[i] + k) * D;
      Q->vp[nk] = (k == 0) ? Vs + (uint64_t)Q->c[i].parent * D : row - D;
      Q->wp[nk] = row;
      nk++;
    }
    if(nk == 1){
      fglmc_mulvec(Q->wp[0], Mt, k ? xn : var, Q->vp[0], acc, NULL);
    } else if(nk > 1){
      fglmc_mulvec_multi(Q->wp, Q->vp, nk, Mt, k ? xn : var, Q->Cb, Q->Bb,
                         Q->uidx, E->nthr);
    }
  }
  Q->r0 = E->r;
  if(K){
    nmod_mat_init(Q->B, K, D, Mt->charac);
    for(uint32_t i = 0; i < K; i++){
      const CF_t *row = Q->V + (uint64_t)i * D;
      mp_limb_t *b = nmod_mat_entry_ptr(Q->B, i, 0);
      for(szmat_t l = 0; l < D; l++) b[l] = row[l];
    }
    fglmc_lu_reduce_range(E, Q->B, Q->C, 0, E->r);
    Q->init = 1;
  }
}

/* Relations of the leading monomials fin[0..nfin) found once the staircase
 * is complete: their coefficients go to coeffs + fin_off[i] (D of them).
 * By groups of FGLMC_PRE: the missing dense rows are computed at once, the
 * products by variable (fglmc_mulvec_multi), the vectors reduced together
 * against the D rows of the LU. Returns 0 on failure. */
static int fglmc_last_relations(fglmc_lu_t *E, fglmc_rel_t *R, fglmc_pre_t *Q,
                                sp_multimatfglm_t *Mt, const fglmc_rows_t *rp,
                                const CF_t *Vs, const fglmc_cand_t *fin,
                                const uint64_t *fin_off, const uint64_t nfin,
                                uint64_t *acc, CF_t **coeffs, uint64_t *cap_c,
                                const int info_level){
  const szmat_t D = Mt->ncols;
  const int32_t xn = Mt->nvars - 1;
  int ok = 1;
  char *mark = NULL;
  szmat_t *rows = NULL;
  if(rp != NULL && rp->fill != NULL && Mt->have_row != NULL){
      mark = calloc((uint64_t)Mt->nnfs + 1, 1);
      rows = malloc(((uint64_t)Mt->nnfs + 1) * sizeof(szmat_t));
      if(mark == NULL || rows == NULL) ok = 0;
  }
  mp_limb_t *al = malloc((D + 1) * sizeof(mp_limb_t));
  if(al == NULL) ok = 0;
  for(uint64_t i0 = 0; i0 < nfin && ok; i0 += FGLMC_PRE){
    const slong n = (nfin - i0 < FGLMC_PRE) ? (slong)(nfin - i0) : FGLMC_PRE;
    /* dense rows needed by these products and not computed yet */
    if(mark != NULL){
      szmat_t nr = 0;
      for(slong j = 0; j < n; j++){
        const fglmc_cand_t *u = fin + i0 + j;
        const szmat_t *sel = Mt->rowsel + (uint64_t)u->var * D;
        const CF_t *v = Vs + (uint64_t)u->parent * D;
        for(szmat_t k = 0; k < D; k++){
          if(v[k] && sel[k] >= D){
            const szmat_t r = sel[k] - D;
            if(!Mt->have_row[r] && !mark[r]){
              mark[r] = 1;
              rows[nr++] = r;
            }
          }
        }
      }
      if(nr > 0 && !rp->fill(rp->ctx, Mt, rows, nr, info_level)){
        ok = 0;
        break;
      }
    }
    /* products, grouped by variable */
    for(int32_t var = 0; var < xn; var++){
      slong nk = 0;
      for(slong j = 0; j < n; j++){
        if(fin[i0 + j].var != var) continue;
        Q->vp[nk] = Vs + (uint64_t)fin[i0 + j].parent * D;
        Q->wp[nk] = Q->V + (uint64_t)j * D;
        nk++;
      }
      if(nk == 1){
        fglmc_mulvec(Q->wp[0], Mt, var, Q->vp[0], acc, NULL);
      } else if(nk > 1){
        fglmc_mulvec_multi(Q->wp, Q->vp, nk, Mt, var, Q->Cb, Q->Bb,
                           Q->uidx, E->nthr);
      }
    }
    /* reduction against the D rows of the LU: each vector reduces to 0 */
    nmod_mat_t B, C;
    nmod_mat_init(B, n, D, E->p);
    for(slong j = 0; j < n; j++){
      const CF_t *row = Q->V + (uint64_t)j * D;
      mp_limb_t *b = nmod_mat_entry_ptr(B, j, 0);
      for(szmat_t l = 0; l < D; l++) b[l] = row[l];
    }
    fglmc_lu_reduce_range(E, B, C, 0, E->r);
    for(slong j = 0; j < n && ok; j++){
      const mp_limb_t *b = nmod_mat_entry_ptr(B, j, 0);
      for(szmat_t l = 0; l < D; l++){
        if(b[l]){
          ok = 0;
          break;
        }
      }
      if(!ok) break;
      for(szmat_t l = 0; l < D; l++) al[l] = nmod_mat_entry(C, j, l);
      if(!fglmc_push_relation_at(E, R, al, fin_off[i0 + j], D, coeffs, cap_c)){
        ok = 0;
      }
    }
    nmod_mat_clear(B);
    nmod_mat_clear(C);
  }
  free(al);
  free(mark);
  free(rows);
  return ok;
}

/* Univariate case: the staircase is 1, x, ..., x^(D-1) (index k of the basis
 * is x^k) and the lex Gb is {x^D - NF(x^D)}, NF(x^D) being the product of
 * x^(D-1) by T_x, i.e. the tail of the DRL Gb: no linear algebra.
 * c[k] receives the coefficient of x^k; returns 1 if a row of T_x which
 * is not computed is needed (on demand rows: rp, computed first). */
static int fglmc_univariate_relation(sp_multimatfglm_t *Mt,
                                    const fglmc_rows_t *rp, CF_t *c,
                                    const int info_level){
  const szmat_t D = Mt->ncols;
  const CF_t p = Mt->charac;
  CF_t *v = calloc((uint64_t)D + 1, sizeof(CF_t));
  CF_t *w = malloc(((uint64_t)D + 1) * sizeof(CF_t));
  uint64_t *acc = malloc(((uint64_t)D + 1) * sizeof(uint64_t));
  int missing = (v == NULL || w == NULL || acc == NULL);
  if(!missing){
    v[D - 1] = 1;
    if(rp != NULL && !fglmc_need_rows(rp, Mt, 0, v, info_level)){
      missing = 1;
    } else {
      fglmc_mulvec(w, Mt, 0, v, acc, &missing);
      for(szmat_t k = 0; k < D; k++){
        c[k] = w[k] ? p - w[k] : 0;
      }
    }
  }
  free(v);
  free(w);
  free(acc);
  return missing;
}

/* fglm_classic_learn in the univariate case: same outputs (staircase,
 * leading monomial, trace, coefficients) without the greedy phase */
static int fglmc_learn_univariate(sp_multimatfglm_t *Mt,
                                  fglm_lex_staircase_t *lex,
                                  fglm_trace_t *tr, const fglmc_rows_t *rp,
                                  CF_t **coeffs_out, md_t *st){
  const szmat_t D = Mt->ncols;
  double rt = realtime(), ct = cputime();
  if(st->info_level > 1){
    fprintf(VERBSTREAM, "elimination polynomial                  ");
  }
  CF_t *coeffs = malloc(((uint64_t)D + 1) * sizeof(CF_t));
  lex->S = malloc(((uint64_t)D + 1) * sizeof(int32_t));
  lex->g_lm = malloc(sizeof(int32_t));
  lex->g_ntail = malloc(sizeof(szmat_t));
  lex->npols = calloc(1, sizeof(uint64_t));
  int ok = coeffs && lex->S && lex->g_lm && lex->g_ntail && lex->npols;
  if(ok && tr != NULL){
    tr->s_parent = malloc(((uint64_t)D + 1) * sizeof(szmat_t));
    tr->s_var    = malloc(((uint64_t)D + 1) * sizeof(int32_t));
    tr->g_parent = malloc(sizeof(szmat_t));
    tr->g_var    = malloc(sizeof(int32_t));
    ok = tr->s_parent && tr->s_var && tr->g_parent && tr->g_var;
  }
  if(ok){
    ok = !fglmc_univariate_relation(Mt, rp, coeffs, st->info_level);
  }
  if(ok){
    for(szmat_t k = 0; k < D; k++){
      lex->S[k] = (int32_t)k;
    }
    lex->g_lm[0] = (int32_t)D;
    lex->g_ntail[0] = D;
    lex->ngens = 1;
    lex->ncoeffs = D;
    lex->D = D;
    lex->nvars = 1;
    lex->npols[0] = 1;
    lex->nterms = 1;
    for(szmat_t k = 0; k < D; k++){
      if(coeffs[k]) lex->nterms++;
    }
    if(tr != NULL){
      /* s_0 = 1, s_k = x s_{k-1}, g_0 = x s_{D-1} */
      tr->s_parent[0] = UINT32_MAX;
      tr->s_var[0] = -1;
      for(szmat_t k = 1; k < D; k++){
        tr->s_parent[k] = k - 1;
        tr->s_var[k] = 0;
      }
      tr->g_parent[0] = D - 1;
      tr->g_var[0] = 0;
    }
  }
  if(ok && coeffs_out != NULL){
    *coeffs_out = coeffs;
    coeffs = NULL;
  }
  free(coeffs);
  if(st->info_level > 1){
    fprintf(VERBSTREAM, "%16lu new           ", (unsigned long)1);
    fprintf(VERBSTREAM, "%15.2f | %-13.2f\n", realtime() - rt, cputime() - ct);
    fprintf(VERBSTREAM, "-------------------------------------------------\
-----------------------------------------------------\n");
  }
  return ok;
}

/* If rp != NULL, the dense rows which are not computed yet are computed on
 * demand (only the rows of the matrix of x_n are needed beforehand). */
static int fglm_classic_learn(sp_multimatfglm_t *Mt, const int ord,
                              fglm_lex_staircase_t *lex, fglm_trace_t *tr,
                              const fglmc_rows_t *rp, const szmat_t dmin,
                              CF_t **coeffs_out, md_t * st){
  if(ord != FGLM_ORDER_LEX) return 0;
  if(Mt->nvars == 1){
      return fglmc_learn_univariate(Mt, lex, tr, rp, coeffs_out, st);
  }
#ifdef FGLMC_TN
  fglmc_tn_init(Mt);
#endif
  const szmat_t D = Mt->ncols;
  const int32_t nv = Mt->nvars;
  const int32_t xn = nv - 1;
  const CF_t p = Mt->charac;
  const uint64_t maxc = (uint64_t)nv * D + 1;
  int ok = 1;

  fglmc_lu_t E;
  ok = fglmc_lu_init(&E, D, p);
  E.nthr = Mt->nthreads > 1 ? Mt->nthreads : 1;
  /* D + FGLMC_KMAX rows: rows t, t+1, ... are buffers */
  /* Vs: row s = NF(s_s) for the first elements of the chains only (parents
   * of the next candidates); the other rows are never touched. Vc: the other
   * elements of the current chain (rows 0, 1: alternately; row 2: copy of
   * the last one; rows 3..: block of vectors). */
  CF_t *Vs    = malloc(((uint64_t)D * D + 1) * sizeof(CF_t));
  CF_t *Vc    = malloc((uint64_t)(FGLMC_KMAX + 3) * D * sizeof(CF_t));
  int32_t *S  = malloc((uint64_t)D * nv * sizeof(int32_t));
  int32_t *pool = malloc(maxc * nv * sizeof(int32_t));
  uint64_t *acc = malloc(D * sizeof(uint64_t));
  mp_limb_t *wl = malloc((D + 1) * sizeof(mp_limb_t));
  mp_limb_t *al = malloc((D + 1) * sizeof(mp_limb_t));
  uint64_t cap_c = 4 * (uint64_t)D + 16;
  CF_t *coeffs = malloc(cap_c * sizeof(CF_t));
  fglmc_heap_t H = { malloc(maxc * sizeof(fglmc_cand_t)), 0, nv, ord };
  uint32_t *clen = malloc((D + 1) * sizeof(uint32_t));
  /* leading monomials found once the staircase is complete (t = D) and the
   * offsets of their coefficients */
  fglmc_cand_t *fin = malloc(maxc * sizeof(fglmc_cand_t));
  uint64_t *fin_off = malloc(maxc * sizeof(uint64_t));
  uint64_t nfin = 0;
  fglmc_rel_t R;
  R.A   = malloc((uint64_t)FGLMC_NREL * D * sizeof(mp_limb_t));
  R.X   = malloc((uint64_t)FGLMC_NREL * D * sizeof(mp_limb_t));
  R.off = malloc(FGLMC_NREL * sizeof(uint64_t));
  R.len = malloc(FGLMC_NREL * sizeof(szmat_t));
  R.n   = 0;
  /* chist[b][a]: chains with bound b (see fglmc_predict) using a vectors */
  uint32_t chist[FGLMC_VLEN + 1][FGLMC_VLEN + 1];
  memset(chist, 0, sizeof(chist));
  fglmc_pre_t Q;
  memset(&Q, 0, sizeof(Q));
  Q.c   = malloc(FGLMC_PRE * sizeof(fglmc_cand_t));
  Q.off = malloc(FGLMC_PRE * sizeof(uint32_t));
  Q.len = malloc(FGLMC_PRE * sizeof(uint32_t));
  Q.V   = malloc((uint64_t)FGLMC_PRE * D * sizeof(CF_t));
  Q.Cb  = malloc((uint64_t)FGLMC_PRE * D * sizeof(mp_limb_t));
  Q.Bb  = malloc((uint64_t)FGLMC_PRE * D * sizeof(mp_limb_t));
  Q.uidx = malloc((D + 1) * sizeof(szmat_t));
  Q.vp  = malloc(FGLMC_PRE * sizeof(CF_t *));
  Q.wp  = malloc(FGLMC_PRE * sizeof(CF_t *));
  lex->g_lm     = malloc(maxc * nv * sizeof(int32_t));
  lex->g_ntail  = malloc(maxc * sizeof(szmat_t));
  lex->ngens = 0;
  lex->ncoeffs = 0;
  if(tr != NULL){
      tr->s_parent = malloc((D + 1) * sizeof(szmat_t));
      tr->s_var    = malloc((D + 1) * sizeof(int32_t));
      tr->g_parent = malloc(maxc * sizeof(szmat_t));
      tr->g_var    = malloc(maxc * sizeof(int32_t));
      if(!tr->s_parent || !tr->s_var || !tr->g_parent || !tr->g_var){
          ok = 0;
      }
  }
  if(!ok || !Vs || !Vc || !S || !pool || !acc || !wl || !al || !coeffs || !H.a
     || !lex->g_lm || !lex->g_ntail || !clen || !Q.c || !Q.off || !Q.len
     || !Q.V || !Q.Cb || !Q.Bb || !Q.uidx || !Q.vp || !Q.wp
     || !R.A || !R.X || !R.off || !R.len || !fin || !fin_off){
      ok = 0;
      goto done;
  }

  uint64_t npool = 1;
  szmat_t t = 0;
  memset(pool, 0, nv * sizeof(int32_t));
  fglmc_hpush(&H,
              (fglmc_cand_t){
                  pool,
                  UINT32_MAX, -1
              }
              );
  const int32_t *last = NULL;

  double rt = realtime();
  double ct = cputime();
  lex->npols = calloc(nv, sizeof(uint64_t)); // number of polynomials by variables
  if(lex->npols == NULL){
      ok = 0;
  }
  uint64_t npols = 0;
  if (st->info_level > 1) {
      fprintf(VERBSTREAM, "elimination polynomial                  ");
  }
  int32_t curvar = xn;
  while((H.n || Q.h < Q.n) && ok){
    /* new candidates ahead when Q is empty or when too many rows were
     * inserted since its reduction */
    if(t < D && (Q.h == Q.n || E.r - Q.r0 >= FGLMC_PRE)){
        fglmc_prefetch(&Q, &H, &E, Mt, lex, Vs, clen,
                       (const uint32_t (*)[FGLMC_VLEN + 1])chist, last, acc);
    }
    /* next candidate: the smallest one of Q and H */
    fglmc_cand_t u;
    int64_t qi = -1;
    if(Q.h < Q.n && (H.n == 0 || fglmc_cmp(Q.c[Q.h].e, H.a[0].e, nv, ord) <= 0)){
        qi = Q.h++;
        u = Q.c[qi];
    } else {
        u = fglmc_hpop(&H);
    }
    if(last && !memcmp(last, u.e, nv * sizeof(int32_t))) continue;
    last = u.e;
    int32_t degu = 0;
    for(int32_t i = 0; i < xn; i++) {
        degu += u.e[i];
        if (degu > 1) break;
    }
    if (degu == 1) { // new variable for the chain
        rt = realtime() - rt;
        ct = cputime() - ct;
        if (st->info_level > 1) {
            if (curvar != xn){
                fprintf(VERBSTREAM,
                        "variable %3d                            ",
                        curvar);
            }
            fprintf(VERBSTREAM,
                    "%16lu new           ",npols);
            fprintf (VERBSTREAM, "%15.2f | %-13.2f\n",rt,ct);
            fflush(VERBSTREAM);
        }
        rt = realtime();
        ct = cputime();
        lex->npols[curvar] = npols;
        curvar--;
        npols = 0;
    }
    /* is it a multiple of a lm? if not bound kmax */
    uint64_t kmax = fglmc_kmax(lex, u.e, nv, D);
    if(kmax == 0) continue;
    if(t == D){
        /* staircase complete: u is a leading monomial (k = 0); its relation
         * is computed at the end with the other ones (fglmc_last_relations) */
        fin[nfin] = u;
        fin_off[nfin] = lex->ncoeffs;
        nfin++;
        if(tr != NULL){
            fglmc_set_parent(tr->g_parent + lex->ngens,
                             tr->g_var + lex->ngens, &u, 0, t, xn);
        }
        fglmc_new_head(lex, u.e, 0, nv, t);
        npols++;
        continue;
    }
    /* at most D - t new elements of the staircase, then a relation */
    if(kmax > (uint64_t)(D - t) + 1) kmax = (uint64_t)(D - t) + 1;
    const int32_t ng0 = lex->ngens;

    const szmat_t t_head = t;
    uint64_t k = 0;
    slong K = (FGLMC_VLEN < FGLMC_KMAX) ? FGLMC_VLEN : FGLMC_KMAX;
    int chain_done = 0;
    const CF_t *last = NULL;   /* NF of the last element of the chain */
    if(u.parent == UINT32_MAX){
      /* chain of 1: 1, x_n, ..., x_n^(dmin-1) are standard monomials of the
       * DRL Gb (x_n^dmin is a leading monomial), their normal forms are
       * distinct unit vectors: inserted in the LU without products nor
       * reductions (the reduction would not change them). */
      const szmat_t *seln = Mt->rowsel + (uint64_t)xn * D;
      szmat_t j = Mt->one;
      while(ok && k < dmin && k + 1 < kmax && t < D){
        CF_t *row = (k == 0) ? Vs + (uint64_t)t * D : Vc + (k & 1) * (uint64_t)D;
        memset(row, 0, D * sizeof(CF_t));
        row[j] = 1;
        for(szmat_t l = 0; l < D; l++){
            wl[l] = 0;
        }
        wl[j] = 1;
        for(szmat_t l = 0; l < t; l++){
            al[l] = 0;
        }
        fglmc_lu_insert(&E, wl, al);
        if(tr != NULL){
            fglmc_set_parent(tr->s_parent + t, tr->s_var + t, &u, k, t, xn);
        }
        fglmc_new_stair(u.e, (int32_t)k, nv, S, &t);
        last = row;
        k++;
        j = seln[j];   /* position of x_n^k if k < dmin */
      }
    }
    while(!chain_done && ok){
      if(k < FGLMC_VLEN){
        if(t >= D + 1){
            ok = 0;
            break;
        }
        CF_t *row = (k > 0) ? Vc + (k & 1) * (uint64_t)D
                  : (t < D) ? Vs + (uint64_t)t * D : Vc + 2 * (uint64_t)D;
        int zero;
        if(qi >= 0 && k < Q.len[qi]){
          /* vector reduced ahead against the rows 0..Q.r0-1 */
          const uint64_t ib = Q.off[qi] + k;
          memcpy(row, Q.V + ib * D, D * sizeof(CF_t));
          const mp_limb_t *b = nmod_mat_entry_ptr(Q.B, ib, 0);
          for(szmat_t l = 0; l < D; l++){
              wl[l] = b[l];
          }
          for(slong j = 0; j < Q.r0; j++){
              al[j] = nmod_mat_entry(Q.C, ib, j);
          }
          zero = fglmc_lu_reduce(&E, wl, Q.r0, al + Q.r0);
        } else {
        if(k == 0){
          if(u.parent == UINT32_MAX){
              memset(row, 0, D * sizeof(CF_t));
              row[Mt->one] = 1;
          }
          else {
              if(!fglmc_need_rows(rp, Mt, u.var,
                                  Vs + (uint64_t)u.parent * D,
                                  st->info_level)){
                  ok = 0;
                  break;
              }
              fglmc_mulvec(row, Mt, u.var,
                           Vs + (uint64_t)u.parent * D,
                           acc, NULL);
          }
        } else {
          fglmc_mulvec(row, Mt, xn, last, acc, NULL);
        }
        for(szmat_t l = 0; l < D; l++){
            wl[l] = row[l];
        }
        zero = fglmc_lu_reduce(&E, wl, 0, al);
        }
        if(zero){
            if(!fglmc_push_relation(&E, &R, al, lex, t, &coeffs, &cap_c)){
                ok = 0;
                break;
            }
            if(tr != NULL){
                fglmc_set_parent(tr->g_parent + lex->ngens,
                                 tr->g_var + lex->ngens, &u, k, t, xn);
            }
            fglmc_new_head(lex, u.e, (int32_t)k, nv, t);
            npols++;
            chain_done = 1;
        } else {
          if(t == D){
              ok = 0;
              break;
          }
          fglmc_lu_insert(&E, wl, al);
          if(tr != NULL){
              fglmc_set_parent(tr->s_parent + t, tr->s_var + t, &u, k, t, xn);
          }
          fglmc_new_stair(u.e, (int32_t)k, nv, S, &t);
          last = row;
          k++;
          if(k >= kmax) {
              chain_done = 1;          /* multiple of a lm */
          }
        }
        continue;
      }
      if((uint64_t)K > kmax - k) {
          K = (slong)(kmax - k);
      }
      CF_t *V0 = Vc + 2 * (uint64_t)D, *Vb = Vc + 3 * (uint64_t)D;
      if(last != V0){
          memcpy(V0, last, D * sizeof(CF_t));
      }
      for(slong i = 0; i < K; i++){
          fglmc_mulvec(Vb + (uint64_t)i * D, Mt, xn,
                       i ? Vb + (uint64_t)(i - 1) * D : V0, acc, NULL);
      }
      last = Vb + (uint64_t)(K - 1) * D;  /* used only if the chain goes on */
      nmod_mat_t B, C;
      nmod_mat_init(B, K, D, p);
      for(slong i = 0; i < K; i++){
        const CF_t *row = Vb + (uint64_t)i * D;
        for(szmat_t l = 0; l < D; l++){
            nmod_mat_entry(B, i, l) = row[l];
        }
      }
      /* the block is reduced against the rows of E (one product), then by
       * sub-blocks of FGLMC_KSUB rows: each one against the rows inserted by
       * the previous sub-blocks (one product), then row by row. The first
       * row which reduces to zero ends the chain. */
      const slong r_old = E.r;
      fglmc_lu_reduce_range(&E, B, C, 0, r_old);   /* C : K x r_old */
      slong j0 = K;
      for(slong i0 = 0; i0 < K && ok && j0 == K; i0 += FGLMC_KSUB){
          const slong i1 = (i0 + FGLMC_KSUB < K) ? i0 + FGLMC_KSUB : K;
          const slong rb = E.r;
          nmod_mat_t Bs, Cs;
          nmod_mat_window_init(Bs, B, i0, 0, i1, D);
          fglmc_lu_reduce_range(&E, Bs, Cs, r_old, rb);
          for(slong i = i0; i < i1; i++){
              for(szmat_t l = 0; l < D; l++){
                  wl[l] = nmod_mat_entry(B, i, l);
              }
              for(slong j = 0; j < r_old; j++){
                  al[j] = nmod_mat_entry(C, i, j);
              }
              for(slong j = r_old; j < rb; j++){
                  al[j] = nmod_mat_entry(Cs, i - i0, j - r_old);
              }
              const int zero = fglmc_lu_reduce(&E, wl, rb, al + rb);
              if(!zero){
                  if(t == D){
                      ok = 0;
                      break;
                  }
                  fglmc_lu_insert(&E, wl, al);
                  if(tr != NULL){
                      fglmc_set_parent(tr->s_parent + t, tr->s_var + t, &u,
                                       k + i, t, xn);
                  }
                  fglmc_new_stair(u.e, (int32_t)(k + i), nv, S, &t);
              } else {
                  if(!fglmc_push_relation(&E, &R, al, lex, t, &coeffs, &cap_c)){
                      ok = 0;
                      break;
                  }
                  if(tr != NULL){
                      fglmc_set_parent(tr->g_parent + lex->ngens,
                                       tr->g_var + lex->ngens, &u, k + i, t, xn);
                  }
                  fglmc_new_head(lex, u.e, (int32_t)(k + i), nv, t);
                  npols++;
                  j0 = i;
                  break;
              }
          }
          nmod_mat_clear(Cs);
          nmod_mat_window_clear(Bs);
      }
      nmod_mat_clear(B);
      nmod_mat_clear(C);
      if(!ok) {
          break;
      }
      if(j0 < K){
          chain_done = 1;
      } else {
          k += K;
          if(k >= kmax) {
              chain_done = 1;
          }
          if(2 * K <= FGLMC_KMAX) {
              K *= 2;
          }
      }
    }
    /* statistics for fglmc_predict */
    if(ok && u.parent != UINT32_MAX){
        uint64_t b = (uint64_t)clen[u.parent] + 1;
        if(b > kmax) b = kmax;
        if(b > FGLMC_VLEN) b = FGLMC_VLEN;
        uint64_t a = (uint64_t)(t - t_head) + (lex->ngens > ng0);
        if(a > FGLMC_VLEN) a = FGLMC_VLEN;
        chist[b][a]++;
    }
    /* monomial m is in the staircase, next ones are x_i m, i < n */
    if(ok && t > t_head){
        clen[t_head] = t - t_head;
        for(int32_t i = 0; i < xn; i++){
            int32_t *e = pool + npool++ * nv;
            memcpy(e, u.e, nv * sizeof(int32_t));
            e[i]++;
            fglmc_hpush(&H, (fglmc_cand_t){ e, t_head, i });
        }
    }
  }
  if(ok && nfin > 0){
      ok = fglmc_last_relations(&E, &R, &Q, Mt, rp, Vs, fin, fin_off, nfin,
                                acc, &coeffs, &cap_c, st->info_level);
  }
  // largest variable is done
  rt = realtime() - rt;
  ct = cputime() - ct;
  if(st->info_level > 1) {
      if (nv != 1) {// univariate, no need to print the variable index
          fprintf(VERBSTREAM,
                  "variable %3d                            ", curvar);
      }
      fprintf(VERBSTREAM,
              "%16lu new           ",npols);
      fprintf (VERBSTREAM, "%15.2f | %-13.2f\n",rt,ct);
      fflush(VERBSTREAM);
  }
  rt = realtime();
  ct = cputime();
  if(lex->npols != NULL){
      lex->npols[curvar] = npols;
  }
  if(t != D) {
      ok = 0;
  }
  if(ok){
      fglmc_rel_flush(&E, &R, coeffs);
  }

done:
  if(ok){
      lex->S = S;
      S = NULL;
      lex->D = D;
      lex->nvars = nv;
      lex->nterms = lex->ngens;
      for(uint64_t i = 0; i < lex->ncoeffs; i++){
          if(coeffs[i]){
              lex->nterms++;
          }
      }

  }
  if(ok && coeffs_out != NULL){
      *coeffs_out = coeffs;
      coeffs = NULL;
  }
  fglmc_lu_clear(&E);
  free(Vs);
  free(Vc);
  free(S);
  free(pool);
  free(acc);
  free(wl);
  free(al);
  free(coeffs);
  free(H.a);
  fglmc_pre_clear(&Q);
  free(Q.c);
  free(Q.off);
  free(Q.len);
  free(Q.V);
  free(Q.Cb);
  free(Q.Bb);
  free(Q.uidx);
  free(Q.vp);
  free(Q.wp);
  free(R.A);
  free(R.X);
  free(R.off);
  free(R.len);
  free(fin);
  free(fin_off);
  free(clen);
  if (st->info_level > 1){
      fprintf(VERBSTREAM,
              "-------------------------------------------------\
-----------------------------------------------------\n");
  }
  return ok;
}


/* Replays the trace on a new prime.
 * V (D x D): row k = NF(s_k), computed from the row of its parent;
 * W (ngens x D): row j = NF(g_j);
 * X such that X V = -W gives g_j = lm + sum_k X[j][k] s_k: the transposed
 * system V^T X^T = -W^T is solved. The trace is valid modulo p iff V is
 * invertible and X[j][k] = 0 for k >= g_ntail[j].
 * coeffs (tr->lex.ncoeffs) receives, polynomial after polynomial, the
 * coefficients of s_0, ..., s_{g_ntail[j]-1}.
 * Returns 0 on success, 1 if V is singular, 2 if the support differs, 3 if
 * a dense row not computed on the first prime is needed. */
static int fglm_classic_apply(CF_t *coeffs, const sp_multimatfglm_t *Mt,
                              const fglm_trace_t *tr){
  if(Mt->nvars == 1){
      /* univariate: the relation is read from T_x */
      return fglmc_univariate_relation((sp_multimatfglm_t *)Mt, NULL, coeffs, 0)
          ? 3 : 0;
  }
#ifdef FGLMC_TN
  fglmc_tn_init((sp_multimatfglm_t *)Mt);
#endif
  const szmat_t D = Mt->ncols;
  const CF_t p = Mt->charac;
  const fglm_lex_staircase_t *lex = &tr->lex;
  const int32_t ng = lex->ngens;
  int ret = 0;
  int missing = 0;
  CF_t *Vs = malloc((uint64_t)D * D * sizeof(CF_t));
  CF_t *w  = malloc(D * sizeof(CF_t));
  uint64_t *acc = malloc(D * sizeof(uint64_t));
  nmod_mat_t Vt, Bt, Xt;
  nmod_mat_init(Vt, D, D, p);
  nmod_mat_init(Bt, D, ng, p);
  nmod_mat_init(Xt, D, ng, p);

  for(szmat_t k = 0; k < D; k++){
      CF_t *row = Vs + (uint64_t)k * D;
      if(tr->s_parent[k] == UINT32_MAX){
          memset(row, 0, D * sizeof(CF_t));
          row[Mt->one] = 1;
      } else {
          fglmc_mulvec(row, Mt, tr->s_var[k],
                       Vs + (uint64_t)tr->s_parent[k] * D, acc, &missing);
      }
      for(szmat_t l = 0; l < D; l++){
          nmod_mat_entry(Vt, l, k) = row[l];
      }
  }
  for(int32_t j = 0; j < ng; j++){
      fglmc_mulvec(w, Mt, tr->g_var[j], Vs + (uint64_t)tr->g_parent[j] * D,
                   acc, &missing);
      for(szmat_t l = 0; l < D; l++){
          nmod_mat_entry(Bt, l, j) = w[l] ? p - w[l] : 0;
      }
  }
  if(missing){
      ret = 3;
      goto done;
  }
  if(!nmod_mat_solve(Xt, Vt, Bt)){
      ret = 1;
      goto done;
  }
  uint64_t pos = 0;
  for(int32_t j = 0; j < ng && !ret; j++){
      for(szmat_t k = lex->g_ntail[j]; k < D; k++){
          if(nmod_mat_entry(Xt, k, j)){
              ret = 2;
              break;
          }
      }
      for(szmat_t k = 0; k < lex->g_ntail[j]; k++){
          coeffs[pos++] = (CF_t)nmod_mat_entry(Xt, k, j);
      }
  }
done:
  nmod_mat_clear(Vt);
  nmod_mat_clear(Bt);
  nmod_mat_clear(Xt);
  free(Vs);
  free(w);
  free(acc);
  return ret;
}

/* Reduced lex Gb (sparse form) from the staircase and the dense coefficients
 * given by fglm_classic_learn */
static fglm_gb_t *fglm_gb_from_staircase(const fglm_lex_staircase_t *lex,
                                         const CF_t *coeffs, const CF_t p){
  const int32_t nv = lex->nvars;
  fglm_gb_t *G = calloc(1, sizeof(fglm_gb_t));
  G->charac = p;
  G->nvars = nv;
  G->ngens = lex->ngens;
  G->nterms = lex->nterms;
  G->lens = malloc((lex->ngens) * sizeof(int32_t));
  G->exps = malloc((lex->nterms) * nv * sizeof(int32_t));
  G->cfs  = malloc((lex->nterms) * sizeof(CF_t));
  uint64_t off = 0, pos = 0;
  for(int32_t j = 0; j < lex->ngens; j++){
      const szmat_t nt = lex->g_ntail[j];
      uint64_t start = pos;
      memcpy(G->exps + pos * nv, lex->g_lm + (uint64_t)j * nv,
             nv * sizeof(int32_t));
      G->cfs[pos++] = 1;
      for(szmat_t k = nt; k-- > 0; ){
          if(!coeffs[off + k]) continue;
          memcpy(G->exps + pos * nv, lex->S + (uint64_t)k * nv,
                 nv * sizeof(int32_t));
          G->cfs[pos++] = coeffs[off + k];
      }
      G->lens[j] = (int32_t)(pos - start);
      off += nt;
  }
  return G;
}

/* FGLM over a prime field: the greedy phase (LU elimination) gives at once the
 * staircase, the leading monomials and the relations. */
static fglm_gb_t *fglm_classic(sp_multimatfglm_t *Mt, const int ord,
                               const fglmc_rows_t *rp, const szmat_t dmin,
                               md_t * st){
  fglm_lex_staircase_t lex;
  memset(&lex, 0, sizeof(lex));
  fglm_gb_t *G = NULL;
  CF_t *coeffs = NULL;
  const int old_thr = fglmc_flint_threads_push(Mt->nthreads);
  if(fglm_classic_learn(Mt, ord, &lex, NULL, rp, dmin, &coeffs, st)){
      G = fglm_gb_from_staircase(&lex, coeffs, Mt->charac);
  }
  st->fglm_rtime = realtime() - st->fglm_rtime;
  st->fglm_ctime = cputime() - st->fglm_ctime;
  print_fglm_classic_data (VERBSTREAM, st, Mt, /* G,*/ &lex);
  free(coeffs);
  fglmc_flint_threads_pop(old_thr);
  free_fglm_lex_staircase(&lex);
  return G;
}

