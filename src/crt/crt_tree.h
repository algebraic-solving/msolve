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

/*

  Chinese remaindering of many integers modulo the same primes
  =============================================================

  The rational lifting steps of msolve (Groebner bases with -g 2,
  parametrizations, multiplication matrices) apply the Chinese remainder
  theorem to thousands or millions of coefficients, all with the same
  primes p_1, ..., p_n. This file provides one data structure, built once
  for these primes, and a function which computes the CRT of one
  coefficient from its residues; the work which depends only on the
  primes is done once, at initialization, and shared by all the
  coefficients.

  Sum tree
  --------

  With P = p_1 ... p_n and c_j = (P / p_j)^-1 mod p_j, the integer
  x in [0, P) with x = r_j mod p_j for all j is the remainder modulo P of

      S = sum_j (r_j c_j mod p_j) P / p_j,     0 <= S < n P.

  S is computed on a binary tree whose leaves are chunks of
  CRT_TREE_CHUNK consecutive primes, M_v denoting the product of the
  primes below the node v:

  - for a leaf v, S_v = sum_{j in v} (r_j c_j mod p_j) M_v / p_j, by
    multiplications of the precomputed M_v / p_j by single limbs;
  - for a node v of children a and b, S_v = S_a M_b + S_b M_a.

  At the root S_root = S, which is reduced once modulo P. The products
  M_v, the cofactors M_v / p_j and the constants c_j only depend on the
  primes: they are computed by crt_tree_init.

  Shared transforms
  -----------------

  At the upper levels of the tree, the products S_a M_b + S_b M_a are long
  and computed by FFT. Since M_a and M_b are the same for all the
  coefficients, their transforms are computed once (crt_tree_init with
  precomp = 1), and each node costs two forward transforms (of S_a and
  S_b), two pointwise products and a single inverse transform, instead of
  two full multiplications: about 1.15 to 1.4 times faster than FLINT 3.7's
  multi-CRT from 1000 primes on, and about 2 times faster than FLINT 3.6's.
  This needs the transformed operands of FLINT's fft_small module (FLINT
  3.7 or later, configure defines HAVE_FLINT_FFT_SMALL_OP); the levels of
  the tree whose children have less than CRT_TREE_FFT_THRESHOLD limbs use
  ordinary multiplications.

  Back ends
  ---------

  crt_tree_init chooses between:
  - the sum tree, with the shared transforms when they are available, the
    precomputation is asked for, and the tree is large enough for them;
  - FLINT's fmpz_multi_CRT_ui otherwise with FLINT 3.7 or later, whose
    multi-CRT is as fast as the sum tree without shared transforms;
  - the sum tree without shared transforms with older FLINT versions,
    where it is 1.15 to 1.75 times faster than fmpz_multi_CRT_ui from
    CRT_TREE_SUM_MIN_PRIMES primes on (fmpz_multi_CRT_ui below).
  The results do not depend on the back end.

  Threads
  -------

  After crt_tree_init, the structure is only read: several threads may
  use it at the same time, each with its own workspace (crt_tree_ws_t).

  Usage
  -----

      crt_tree_t T;
      crt_tree_init(T, primes, n, 1);
      crt_tree_ws_t W;
      crt_tree_ws_init(W, T);            one per thread
      for each coefficient:
        crt_tree_mpz(x, residues, T, W, 1);
      crt_tree_ws_clear(W);
      crt_tree_clear(T);

 */

#ifndef MSOLVE_CRT_TREE_H
#define MSOLVE_CRT_TREE_H

#include <stdint.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>

#ifdef HAVE_FLINT_FFT_SMALL_OP
#include <flint/fft_small.h>
#endif

/* number of primes of a leaf of the tree */
#define CRT_TREE_CHUNK 16

/* The two thresholds below may be defined before including this file:
   test/crt/crt_tree.c makes them small so that all the code paths are
   exercised with few primes. */

/* the transforms of the products M_a, M_b are shared from children of
   this number of limbs on (below, the FFT costs more than the ordinary
   multiplications it replaces) */
#ifndef CRT_TREE_FFT_THRESHOLD
#define CRT_TREE_FFT_THRESHOLD 240
#endif

/* with FLINT 3.6 or older, the sum tree is used from this number of
   primes on: below, fmpz_multi_CRT_ui is faster (with 31-bit primes, the
   sum tree takes 1.15 times longer for 88 primes, as long for 130 primes,
   and 1.15 times less for 200 primes) */
#ifndef CRT_TREE_SUM_MIN_PRIMES
#define CRT_TREE_SUM_MIN_PRIMES 128
#endif

/* bound on the number of levels of the tree (2^64 leaves) */
#define CRT_TREE_MAXLEV 64

/* back ends, see above */
#define CRT_TREE_EMPTY 0  /* no prime: the CRT is 0 */
#define CRT_TREE_SUM 1    /* sum tree */
#define CRT_TREE_COMB 2   /* fmpz_multi_CRT_ui */

typedef struct{
  int backend;
  slong n;               /* number of primes */
  /* back end CRT_TREE_COMB */
  fmpz_comb_t comb;
  /* back end CRT_TREE_SUM */
  mp_limb_t *p;          /* the primes */
  nmod_t *mod;           /* their moduli */
  mp_limb_t *cinv;       /* (P / p_j)^-1 mod p_j */
  slong nlev;            /* number of levels, the leaves are at level 0 */
  slong cnt[CRT_TREE_MAXLEV];  /* number of nodes of each level */
  slong sl[CRT_TREE_MAXLEV];   /* limbs reserved for each M_v of a level */
  mp_limb_t *M[CRT_TREE_MAXLEV];  /* the products M_v, sl[k] limbs apart */
  slong *Ml[CRT_TREE_MAXLEV];     /* their lengths */
  slong cl;              /* limbs reserved for the cofactors of a leaf */
  mp_limb_t *Q;          /* M_v / p_j for the leaf v of p_j, cl limbs apart */
  mp_limb_t *P;          /* product of all the primes (M of the root) */
  mp_limb_t *half;       /* (P - 1) / 2, pn limbs */
  slong pn;              /* limbs of P */
  slong wsz;             /* limbs of each of the two level buffers */
#ifdef HAVE_FLINT_FFT_SMALL_OP
  /* for each level k >= 1 using shared transforms (fft[k] != 0), the
     plan of each node i and the transforms of M_b and M_a, in opM[k][2i]
     and opM[k][2i + 1] */
  int fft[CRT_TREE_MAXLEV];
  fft_small_plan_struct *plan[CRT_TREE_MAXLEV];
  fft_small_op_struct *opM[CRT_TREE_MAXLEV];
  ulong opsz;            /* doubles of the largest transformed operand */
#endif
} crt_tree_struct;

typedef crt_tree_struct crt_tree_t[1];

/* workspace of a thread */
typedef struct{
  int backend;
  /* back end CRT_TREE_COMB */
  fmpz_comb_temp_t ct;
  fmpz_t y;
  /* back end CRT_TREE_SUM */
  mp_limb_t *A, *B;      /* values S_v of two consecutive levels */
  mp_limb_t *t;          /* product S_b M_a */
  slong *la, *lb;        /* lengths of the S_v */
  double *opbuf;         /* data of two transformed operands */
} crt_tree_ws_struct;

typedef crt_tree_ws_struct crt_tree_ws_t[1];

/* Initializes T for the n distinct odd primes primes[0], ..., primes[n-1]
   (any n >= 0, primes of at most FLINT_BITS - 1 bits, copied). With
   precomp != 0, the transforms of the products of primes are precomputed
   when they are available: this costs about as much as a few dozens of
   CRTs, so precomp should only be given when the structure is used for
   more coefficients than that. */
void crt_tree_init(crt_tree_t T, const mp_limb_t *primes, const slong n,
                   const int precomp);

void crt_tree_clear(crt_tree_t T);

/* workspace for the CRTs of one thread with T */
void crt_tree_ws_init(crt_tree_ws_t W, const crt_tree_t T);

void crt_tree_ws_clear(crt_tree_ws_t W);

/* Sets out to the integer x with x = res[j] mod primes[j] for all j
   (0 <= res[j] < primes[j]), with 0 <= x < P if sign == 0 and
   -P / 2 < x < P / 2 if sign != 0, as fmpz_multi_CRT_ui does. */
void crt_tree_mpz(mpz_t out, const mp_limb_t *res, const crt_tree_t T,
                  crt_tree_ws_t W, const int sign);

/* the same as crt_tree_mpz, for an fmpz */
void crt_tree_fmpz(fmpz_t out, const mp_limb_t *res, const crt_tree_t T,
                   crt_tree_ws_t W, const int sign);

#endif
