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

/* Chinese remaindering of many integers modulo the same primes, see
   crt_tree.h for the method and the interface. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/ulong_extras.h>
#include <flint/mpn_extras.h>
#include "crt_tree.h"

/* product of {x, xn} and {y, yn} (xn, yn > 0) in {z, xn + yn} */
static inline void crt_tree_mul(mp_limb_t *z, const mp_limb_t *x,
                                const slong xn, const mp_limb_t *y,
                                const slong yn){
#if __FLINT_RELEASE >= 30000
  if(xn >= yn){
    flint_mpn_mul(z, x, xn, y, yn);
  }
  else{
    flint_mpn_mul(z, y, yn, x, xn);
  }
#else
  if(xn >= yn){
    mpn_mul(z, x, xn, y, yn);
  }
  else{
    mpn_mul(z, y, yn, x, xn);
  }
#endif
}

/* length of {x, n} without its leading zero limbs */
static inline slong crt_tree_trim(const mp_limb_t *x, slong n){
  while(n > 0 && x[n - 1] == 0){
    n--;
  }
  return n;
}

/* limbs reserved for a value S_v of level k: S_v < 2^64 M_v has at most
   sl[k] + 1 limbs, and the products computing it are written on up to two
   more limbs */
static inline slong crt_tree_slot(const crt_tree_struct *T, const slong k){
  return T->sl[k] + 3;
}

/* {r, returned length} = {x, xn} {y, yn} mod {m, mn}; tmp has room for
   xn + yn limbs, q for xn + yn - mn + 1 limbs */
static slong crt_tree_mulmod(mp_limb_t *r, const mp_limb_t *x, const slong xn,
                             const mp_limb_t *y, const slong yn,
                             const mp_limb_t *m, const slong mn,
                             mp_limb_t *tmp, mp_limb_t *q){
  if(xn == 0 || yn == 0){
    return 0;
  }
  crt_tree_mul(tmp, x, xn, y, yn);
  const slong tn = crt_tree_trim(tmp, xn + yn);
  if(tn < mn){
    flint_mpn_copyi(r, tmp, tn);
    return tn;
  }
  mpn_tdiv_qr(q, r, 0, tmp, tn, m, mn);
  return crt_tree_trim(r, mn);
}

/* the products M_v of the nodes, level by level, see crt_tree.h */
static void crt_tree_products(crt_tree_t T, const slong maxbits){
  const slong n = T->n;
  const slong nch = (n + CRT_TREE_CHUNK - 1) / CRT_TREE_CHUNK;
  /* leaves, and the cofactors M_v / p_j */
  T->cl = (CRT_TREE_CHUNK * maxbits + FLINT_BITS - 1) / FLINT_BITS + 1;
  T->cnt[0] = nch;
  T->sl[0] = T->cl;
  T->M[0] = flint_calloc(nch * T->cl, sizeof(mp_limb_t));
  T->Ml[0] = flint_malloc(nch * sizeof(slong));
  T->Q = flint_calloc(n * T->cl, sizeof(mp_limb_t));
  for(slong c = 0; c < nch; c++){
    const slong j0 = c * CRT_TREE_CHUNK;
    const slong j1 = FLINT_MIN(n, j0 + CRT_TREE_CHUNK);
    mp_limb_t *m = T->M[0] + c * T->cl;
    slong ml = 1;
    m[0] = 1;
    for(slong j = j0; j < j1; j++){
      const mp_limb_t cy = mpn_mul_1(m, m, ml, T->p[j]);
      if(cy){
        m[ml++] = cy;
      }
    }
    T->Ml[0][c] = ml;
    for(slong j = j0; j < j1; j++){
      mpn_divrem_1(T->Q + j * T->cl, 0, m, ml, T->p[j]);
    }
  }
  /* upper levels: the nodes of level k - 1 are paired, the last one goes
     up alone when their number is odd */
  slong k = 0;
  while(T->cnt[k] > 1){
    const slong c = T->cnt[k], pc = (c + 1) / 2;
    k++;
    T->cnt[k] = pc;
    slong mx = 0;
    for(slong i = 0; i < c; i++){
      mx = FLINT_MAX(mx, T->Ml[k - 1][i]);
    }
    T->sl[k] = 2 * mx;
    T->M[k] = flint_calloc(pc * T->sl[k], sizeof(mp_limb_t));
    T->Ml[k] = flint_malloc(pc * sizeof(slong));
    for(slong i = 0; i < pc; i++){
      const mp_limb_t *a = T->M[k - 1] + 2 * i * T->sl[k - 1];
      const slong an = T->Ml[k - 1][2 * i];
      mp_limb_t *z = T->M[k] + i * T->sl[k];
      if(2 * i + 1 < c){
        const mp_limb_t *b = T->M[k - 1] + (2 * i + 1) * T->sl[k - 1];
        const slong bn = T->Ml[k - 1][2 * i + 1];
        crt_tree_mul(z, a, an, b, bn);
        T->Ml[k][i] = crt_tree_trim(z, an + bn);
      }
      else{
        flint_mpn_copyi(z, a, an);
        T->Ml[k][i] = an;
      }
    }
  }
  T->nlev = k + 1;
  T->P = T->M[k];
  T->pn = T->Ml[k][0];
}

/* c_j = (P / p_j)^-1 mod p_j. Going down the tree, R_v = (P / M_v) mod M_v
   is obtained from the one of its parent u, R_v = R_u M_w mod M_v where w
   is the other child of u (R_root = 1); then P / p_j = (P / M_v) (M_v /
   p_j) for the leaf v of p_j. This costs O(M(pn) log(n)), instead of n
   divisions of P by single limbs. */
static void crt_tree_cofactors(crt_tree_t T){
  const slong top = T->nlev - 1;
  mp_limb_t *tmp = flint_malloc((2 * T->pn + 2) * sizeof(mp_limb_t));
  mp_limb_t *q = flint_malloc((2 * T->pn + 2) * sizeof(mp_limb_t));
  mp_limb_t *R = flint_calloc(T->sl[top] + 1, sizeof(mp_limb_t));
  slong *Rl = flint_malloc(sizeof(slong));
  R[0] = 1;
  Rl[0] = 1;
  for(slong k = top; k >= 1; k--){
    const slong c = T->cnt[k - 1];
    mp_limb_t *R2 = flint_calloc(c * T->sl[k - 1], sizeof(mp_limb_t));
    slong *Rl2 = flint_malloc(c * sizeof(slong));
    for(slong i = 0; i < T->cnt[k]; i++){
      const mp_limb_t *r = R + i * T->sl[k];
      const mp_limb_t *ma = T->M[k - 1] + 2 * i * T->sl[k - 1];
      const slong an = T->Ml[k - 1][2 * i];
      mp_limb_t *ra = R2 + 2 * i * T->sl[k - 1];
      if(2 * i + 1 >= c){
        /* M_v = M_u */
        flint_mpn_copyi(ra, r, Rl[i]);
        Rl2[2 * i] = Rl[i];
        continue;
      }
      const mp_limb_t *mb = T->M[k - 1] + (2 * i + 1) * T->sl[k - 1];
      const slong bn = T->Ml[k - 1][2 * i + 1];
      mp_limb_t *rb = R2 + (2 * i + 1) * T->sl[k - 1];
      Rl2[2 * i] = crt_tree_mulmod(ra, r, Rl[i], mb, bn, ma, an, tmp, q);
      Rl2[2 * i + 1] = crt_tree_mulmod(rb, r, Rl[i], ma, an, mb, bn, tmp, q);
    }
    flint_free(R);
    flint_free(Rl);
    R = R2;
    Rl = Rl2;
  }
  T->cinv = flint_malloc(T->n * sizeof(mp_limb_t));
  for(slong j = 0; j < T->n; j++){
    const slong c = j / CRT_TREE_CHUNK;
    const mp_limb_t *r = R + c * T->sl[0];
    const mp_limb_t *qj = T->Q + j * T->cl;
    const mp_limb_t a = Rl[c] > 0 ? mpn_mod_1(r, Rl[c], T->p[j]) : 0;
    const slong qn = crt_tree_trim(qj, T->cl);
    const mp_limb_t b = qn > 0 ? mpn_mod_1(qj, qn, T->p[j]) : 0;
    T->cinv[j] = n_invmod(nmod_mul(a, b, T->mod[j]), T->p[j]);
  }
  flint_free(R);
  flint_free(Rl);
  flint_free(tmp);
  flint_free(q);
}

#ifdef HAVE_FLINT_FFT_SMALL_OP
/* forward transforms of the products M_a, M_b of the children of the
   nodes of the levels whose children have at least CRT_TREE_FFT_THRESHOLD
   limbs; the plan of a node allows S_a and S_b of up to sl[k - 1] + 1
   limbs (S_v < 2^64 M_v) and two accumulated products */
static void crt_tree_transforms(crt_tree_t T){
  mpn_ctx_struct *R = get_default_mpn_ctx();
  T->opsz = 0;
  for(slong k = 1; k < T->nlev; k++){
    const slong c = T->cnt[k - 1], pc = T->cnt[k];
    slong mx = 0;
    for(slong i = 0; i < c; i++){
      mx = FLINT_MAX(mx, T->Ml[k - 1][i]);
    }
    if(mx < CRT_TREE_FFT_THRESHOLD){
      continue;
    }
    T->plan[k] = flint_malloc(pc * sizeof(fft_small_plan_struct));
    T->opM[k] = flint_malloc(2 * pc * sizeof(fft_small_op_struct));
    slong i;
    for(i = 0; i < pc && 2 * i + 1 < c; i++){
      const mp_limb_t *a = T->M[k - 1] + 2 * i * T->sl[k - 1];
      const slong an = T->Ml[k - 1][2 * i];
      const mp_limb_t *b = T->M[k - 1] + (2 * i + 1) * T->sl[k - 1];
      const slong bn = T->Ml[k - 1][2 * i + 1];
      if(!fft_small_plan_init_mpn(T->plan[k] + i, R, T->sl[k - 1] + 1,
                                  FLINT_MAX(an, bn), 2, 0)){
        break;
      }
      fft_small_op_init(T->opM[k] + 2 * i, T->plan[k] + i);
      fft_small_op_init(T->opM[k] + 2 * i + 1, T->plan[k] + i);
      fft_small_fft_mpn(T->opM[k] + 2 * i, b, bn, T->plan[k] + i);
      fft_small_fft_mpn(T->opM[k] + 2 * i + 1, a, an, T->plan[k] + i);
    }
    if(i < pc && 2 * i + 1 < c){
      /* no plan for this node: the level uses ordinary products */
      for(slong l = 0; l < i; l++){
        fft_small_op_clear(T->opM[k] + 2 * l);
        fft_small_op_clear(T->opM[k] + 2 * l + 1);
        fft_small_plan_clear(T->plan[k] + l);
      }
      flint_free(T->plan[k]);
      flint_free(T->opM[k]);
      T->plan[k] = NULL;
      T->opM[k] = NULL;
      continue;
    }
    T->fft[k] = 1;
    for(i = 0; i < pc && 2 * i + 1 < c; i++){
      T->opsz = FLINT_MAX(T->opsz, fft_small_op_sizeof_data(T->plan[k] + i)
                          / sizeof(double));
    }
  }
}
#endif

void crt_tree_init(crt_tree_t T, const mp_limb_t *primes, const slong n,
                   const int precomp){
  memset(T, 0, sizeof(crt_tree_struct));
  T->n = n;
  if(n == 0){
    T->backend = CRT_TREE_EMPTY;
    return;
  }
  slong maxbits = 0, tbits = 0;
  for(slong j = 0; j < n; j++){
    maxbits = FLINT_MAX(maxbits, (slong)FLINT_BIT_COUNT(primes[j]));
    tbits += FLINT_BIT_COUNT(primes[j]);
  }
  /* with FLINT 3.7 or later, fmpz_multi_CRT_ui is as fast as the sum tree
     without shared transforms, which are only used when the children of
     the root have at least CRT_TREE_FFT_THRESHOLD limbs; with older
     versions, the sum tree is faster from CRT_TREE_SUM_MIN_PRIMES primes
     on */
#if __FLINT_RELEASE >= 30700
  int sum = 0;
#ifdef HAVE_FLINT_FFT_SMALL_OP
  sum = precomp && tbits / FLINT_BITS >= 2 * CRT_TREE_FFT_THRESHOLD;
#endif
#else
  int sum = n >= CRT_TREE_SUM_MIN_PRIMES;
#endif
  (void)precomp;
  if(!sum){
    T->backend = CRT_TREE_COMB;
    fmpz_comb_init(T->comb, (mp_limb_t *)primes, n);
    return;
  }
  T->backend = CRT_TREE_SUM;
  T->p = flint_malloc(n * sizeof(mp_limb_t));
  T->mod = flint_malloc(n * sizeof(nmod_t));
  for(slong j = 0; j < n; j++){
    T->p[j] = primes[j];
    nmod_init(T->mod + j, primes[j]);
  }
  crt_tree_products(T, maxbits);
  crt_tree_cofactors(T);
  /* (P - 1) / 2, P being odd */
  T->half = flint_malloc(T->pn * sizeof(mp_limb_t));
  mpn_rshift(T->half, T->P, T->pn, 1);
  T->wsz = 0;
  for(slong k = 0; k < T->nlev; k++){
    T->wsz = FLINT_MAX(T->wsz, T->cnt[k] * crt_tree_slot(T, k));
  }
#ifdef HAVE_FLINT_FFT_SMALL_OP
  if(precomp){
    crt_tree_transforms(T);
  }
#endif
}

void crt_tree_clear(crt_tree_t T){
  if(T->backend == CRT_TREE_COMB){
    fmpz_comb_clear(T->comb);
  }
  else if(T->backend == CRT_TREE_SUM){
#ifdef HAVE_FLINT_FFT_SMALL_OP
    for(slong k = 1; k < T->nlev; k++){
      if(!T->fft[k]){
        continue;
      }
      for(slong i = 0; i < T->cnt[k] && 2 * i + 1 < T->cnt[k - 1]; i++){
        fft_small_op_clear(T->opM[k] + 2 * i);
        fft_small_op_clear(T->opM[k] + 2 * i + 1);
        fft_small_plan_clear(T->plan[k] + i);
      }
      flint_free(T->plan[k]);
      flint_free(T->opM[k]);
    }
#endif
    for(slong k = 0; k < T->nlev; k++){
      flint_free(T->M[k]);
      flint_free(T->Ml[k]);
    }
    flint_free(T->Q);
    flint_free(T->cinv);
    flint_free(T->half);
    flint_free(T->mod);
    flint_free(T->p);
  }
  memset(T, 0, sizeof(crt_tree_struct));
}

void crt_tree_ws_init(crt_tree_ws_t W, const crt_tree_t T){
  memset(W, 0, sizeof(crt_tree_ws_struct));
  W->backend = T->backend;
  if(T->backend == CRT_TREE_COMB){
    fmpz_comb_temp_init(W->ct, T->comb);
    fmpz_init(W->y);
  }
  else if(T->backend == CRT_TREE_SUM){
    W->A = flint_malloc(T->wsz * sizeof(mp_limb_t));
    W->B = flint_malloc(T->wsz * sizeof(mp_limb_t));
    W->t = flint_malloc(crt_tree_slot(T, T->nlev - 1) * sizeof(mp_limb_t));
    W->la = flint_malloc(T->cnt[0] * sizeof(slong));
    W->lb = flint_malloc(T->cnt[0] * sizeof(slong));
#ifdef HAVE_FLINT_FFT_SMALL_OP
    if(T->opsz > 0){
      /* fft_small_op_init_borrowed needs data aligned on 4096 bytes */
      const size_t sz = (2 * T->opsz * sizeof(double) + 4095) / 4096 * 4096;
      W->opbuf = aligned_alloc(4096, sz);
      if(W->opbuf == NULL){
        fprintf(stderr, "crt_tree_ws_init: cannot allocate %zu bytes\n", sz);
        exit(1);
      }
    }
#endif
  }
}

void crt_tree_ws_clear(crt_tree_ws_t W){
  if(W->backend == CRT_TREE_COMB){
    fmpz_comb_temp_clear(W->ct);
    fmpz_clear(W->y);
  }
  else if(W->backend == CRT_TREE_SUM){
    flint_free(W->A);
    flint_free(W->B);
    flint_free(W->t);
    flint_free(W->la);
    flint_free(W->lb);
    free(W->opbuf);
  }
  memset(W, 0, sizeof(crt_tree_ws_struct));
}

/* S = S_a M_b + S_b M_a in {z, returned length}, by ordinary products */
static slong crt_tree_node(mp_limb_t *z, mp_limb_t *t,
                           const mp_limb_t *sa, const slong san,
                           const mp_limb_t *sb, const slong sbn,
                           const mp_limb_t *ma, const slong an,
                           const mp_limb_t *mb, const slong bn){
  slong zn = 0;
  if(san > 0){
    crt_tree_mul(z, sa, san, mb, bn);
    zn = san + bn;
  }
  if(sbn > 0){
    crt_tree_mul(t, sb, sbn, ma, an);
    const slong tn = sbn + an;
    if(zn == 0){
      flint_mpn_copyi(z, t, tn);
      zn = tn;
    }
    else if(zn >= tn){
      const mp_limb_t cy = mpn_add(z, z, zn, t, tn);
      if(cy){
        z[zn++] = cy;
      }
    }
    else{
      const mp_limb_t cy = mpn_add(z, t, tn, z, zn);
      zn = tn;
      if(cy){
        z[zn++] = cy;
      }
    }
  }
  return crt_tree_trim(z, zn);
}

/* S at the root of the tree, in W->A or W->B; returns it and sets *sn to
   its length */
static mp_limb_t *crt_tree_sum(slong *sn, const mp_limb_t *res,
                               const crt_tree_t T, crt_tree_ws_t W){
  mp_limb_t *S = W->A, *S2 = W->B;
  slong *ls = W->la, *ls2 = W->lb;
  slong ss = crt_tree_slot(T, 0);
  /* leaves */
  for(slong c = 0; c < T->cnt[0]; c++){
    const slong j0 = c * CRT_TREE_CHUNK;
    const slong j1 = FLINT_MIN(T->n, j0 + CRT_TREE_CHUNK);
    const slong ml = T->Ml[0][c];
    mp_limb_t *y = S + c * ss;
    flint_mpn_zero(y, ml + 1);
    for(slong j = j0; j < j1; j++){
      const mp_limb_t r = nmod_mul(res[j], T->cinv[j], T->mod[j]);
      y[ml] += mpn_addmul_1(y, T->Q + j * T->cl, ml, r);
    }
    ls[c] = crt_tree_trim(y, ml + 1);
  }
  /* upper levels */
  for(slong k = 1; k < T->nlev; k++){
    const slong c = T->cnt[k - 1];
    const slong s2 = crt_tree_slot(T, k);
    for(slong i = 0; i < T->cnt[k]; i++){
      mp_limb_t *z = S2 + i * s2;
      const mp_limb_t *sa = S + 2 * i * ss;
      const slong san = ls[2 * i];
      if(2 * i + 1 >= c){
        flint_mpn_copyi(z, sa, san);
        ls2[i] = san;
        continue;
      }
      const mp_limb_t *sb = S + (2 * i + 1) * ss;
      const slong sbn = ls[2 * i + 1];
      const mp_limb_t *ma = T->M[k - 1] + 2 * i * T->sl[k - 1];
      const slong an = T->Ml[k - 1][2 * i];
      const mp_limb_t *mb = T->M[k - 1] + (2 * i + 1) * T->sl[k - 1];
      const slong bn = T->Ml[k - 1][2 * i + 1];
#ifdef HAVE_FLINT_FFT_SMALL_OP
      if(T->fft[k] && san > 0 && sbn > 0){
        /* transforms of S_a and S_b, pointwise products by the ones of
           M_b and M_a, one inverse transform */
        const fft_small_plan_struct *P = T->plan[k] + i;
        fft_small_op_t X, Y;
        fft_small_op_init_borrowed(X, P, W->opbuf);
        fft_small_op_init_borrowed(Y, P, W->opbuf + T->opsz);
        fft_small_fft_mpn(X, sa, san, P);
        fft_small_fft_mpn(Y, sb, sbn, P);
        fft_small_op_mul(X, X, T->opM[k] + 2 * i, P);
        fft_small_op_addmul(X, Y, T->opM[k] + 2 * i + 1, P);
        fft_small_ifft(X, P);
        const slong zn = FLINT_MAX(san + bn, sbn + an) + 1;
        fft_small_export_mpn(z, zn, X, P);
        fft_small_op_clear(X);
        fft_small_op_clear(Y);
        ls2[i] = crt_tree_trim(z, zn);
        continue;
      }
#endif
      ls2[i] = crt_tree_node(z, W->t, sa, san, sb, sbn, ma, an, mb, bn);
    }
    mp_limb_t *tt = S;
    S = S2;
    S2 = tt;
    slong *tl = ls;
    ls = ls2;
    ls2 = tl;
    ss = s2;
  }
  *sn = ls[0];
  return S;
}

void crt_tree_mpz(mpz_t out, const mp_limb_t *res, const crt_tree_t T,
                  crt_tree_ws_t W, const int sign){
  if(T->backend == CRT_TREE_EMPTY){
    mpz_set_ui(out, 0);
    return;
  }
  if(T->backend == CRT_TREE_COMB){
    fmpz_multi_CRT_ui(W->y, (mp_limb_t *)res, T->comb, W->ct, sign);
    fmpz_get_mpz(out, W->y);
    return;
  }
  slong sn;
  const mp_limb_t *S = crt_tree_sum(&sn, res, T, W);
  const slong pn = T->pn;
  /* x = S mod P, with S < n P < 2^64 P */
  mp_limb_t *x = mpz_limbs_write(out, pn);
  if(sn < pn || (sn == pn && mpn_cmp(S, T->P, pn) < 0)){
    flint_mpn_copyi(x, S, sn);
    flint_mpn_zero(x + sn, pn - sn);
  }
  else{
    mp_limb_t q[2];
    mpn_tdiv_qr(q, x, 0, S, sn, T->P, pn);
  }
  if(sign && mpn_cmp(x, T->half, pn) > 0){
    /* x > (P - 1) / 2: x - P = -(P - x) */
    mpn_sub_n(x, T->P, x, pn);
    mpz_limbs_finish(out, -crt_tree_trim(x, pn));
  }
  else{
    mpz_limbs_finish(out, crt_tree_trim(x, pn));
  }
}

void crt_tree_fmpz(fmpz_t out, const mp_limb_t *res, const crt_tree_t T,
                   crt_tree_ws_t W, const int sign){
  if(T->backend == CRT_TREE_COMB){
    fmpz_multi_CRT_ui(out, (mp_limb_t *)res, T->comb, W->ct, sign);
    return;
  }
  crt_tree_mpz(_fmpz_promote(out), res, T, W, sign);
  _fmpz_demote_val(out);
}
