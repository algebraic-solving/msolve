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

/* tests of the Chinese remaindering of src/crt/crt_tree.c: for numbers of
 * primes around the leaf size and large enough for the shared transforms,
 * primes of 31, 52 and 62 bits (and mixed sizes), with and without the
 * precomputed transforms and for both representations, the results are
 * compared with FLINT's fmpz_multi_CRT_ui on random residues and on the
 * residues of 0, 1, -1, (P - 1) / 2 and (P + 1) / 2. The thresholds of
 * crt_tree.h are lowered, so that the sum tree is used for any number of
 * primes and the shared transforms (with FLINT 3.7 or later) from a few
 * dozens of primes on. */

#include "config.h"
#include <stdio.h>
#include <stdlib.h>
#include <flint/fmpz_vec.h>
/* small thresholds, so that the sum tree and the shared transforms (when
   available) are used with few primes too */
#define CRT_TREE_FFT_THRESHOLD 4
#define CRT_TREE_SUM_MIN_PRIMES 0
#include "../../src/crt/crt_tree.c"

static int nfail = 0;

/* xorshift64*, so that the test does not depend on the random generators
   of FLINT, whose interface changed with its versions */
static uint64_t next_random(uint64_t *state){
  uint64_t x = *state;
  x ^= x >> 12;
  x ^= x << 25;
  x ^= x >> 27;
  *state = x;
  return x * UINT64_C(2685821657736338717);
}

/* n primes: of bits bits, or of 31 to 62 bits in turn if bits == 0 */
static void make_primes(mp_limb_t *p, const slong n, const int bits){
  mp_limb_t q[4];
  const int b[4] = {31, 52, 62, 40};
  for(int i = 0; i < 4; i++){
    q[i] = (UWORD(1) << (b[i] - 1)) + (UWORD(1) << (b[i] - 3));
  }
  for(slong j = 0; j < n; j++){
    const int i = bits == 0 ? j % 4 : (bits == 31 ? 0 : (bits == 52 ? 1 : 2));
    q[i] = n_nextprime(q[i], 1);
    p[j] = q[i];
  }
}

/* residues of x modulo the primes */
static void residues(mp_limb_t *r, const fmpz_t x, const mp_limb_t *p,
                     const slong n){
  for(slong j = 0; j < n; j++){
    r[j] = fmpz_fdiv_ui(x, p[j]);
  }
}

static void check_one(const mp_limb_t *r, const crt_tree_t T,
                      crt_tree_ws_t W, const fmpz_comb_t comb,
                      fmpz_comb_temp_t ct, const slong n, const int bits,
                      const int precomp, const char *what){
  fmpz_t ref, y;
  mpz_t z;
  fmpz_init(ref);
  fmpz_init(y);
  mpz_init(z);
  for(int sign = 0; sign < 2; sign++){
    if(n > 0){
      fmpz_multi_CRT_ui(ref, (mp_limb_t *)r, comb, ct, sign);
    }
    else{
      fmpz_zero(ref);
    }
    crt_tree_mpz(z, r, T, W, sign);
    fmpz_set_mpz(y, z);
    crt_tree_fmpz(y, r, T, W, sign);
    fmpz_t y2;
    fmpz_init(y2);
    fmpz_set_mpz(y2, z);
    if(!fmpz_equal(y2, ref) || !fmpz_equal(y, ref)){
      fprintf(stderr, "FAIL: n=%ld bits=%d precomp=%d sign=%d %s"
              " (backend %d)\n", (long)n, bits, precomp, sign, what,
              T->backend);
      nfail++;
    }
    fmpz_clear(y2);
  }
  fmpz_clear(ref);
  fmpz_clear(y);
  mpz_clear(z);
}

static void test(const slong n, const int bits, const int precomp,
                 const int nrand, uint64_t *state){
  mp_limb_t *p = flint_malloc((n + 1) * sizeof(mp_limb_t));
  mp_limb_t *r = flint_malloc((n + 1) * sizeof(mp_limb_t));
  make_primes(p, n, bits);
  crt_tree_t T;
  crt_tree_init(T, p, n, precomp);
  crt_tree_ws_t W;
  crt_tree_ws_init(W, T);
  fmpz_comb_t comb;
  fmpz_comb_temp_t ct;
  if(n > 0){
    fmpz_comb_init(comb, p, n);
    fmpz_comb_temp_init(ct, comb);
  }
  /* special values */
  fmpz_t P, x;
  fmpz_init(P);
  fmpz_init(x);
  fmpz_one(P);
  for(slong j = 0; j < n; j++){
    fmpz_mul_ui(P, P, p[j]);
  }
  const char *names[5] = {"0", "1", "-1", "(P-1)/2", "(P+1)/2"};
  for(int v = 0; v < 5; v++){
    switch(v){
      case 0: fmpz_zero(x); break;
      case 1: fmpz_one(x); break;
      case 2: fmpz_sub_ui(x, P, 1); break;
      case 3: fmpz_sub_ui(x, P, 1); fmpz_fdiv_q_2exp(x, x, 1); break;
      default: fmpz_add_ui(x, P, 1); fmpz_fdiv_q_2exp(x, x, 1); break;
    }
    residues(r, x, p, n);
    check_one(r, T, W, comb, ct, n, bits, precomp, names[v]);
  }
  /* random residues */
  for(int i = 0; i < nrand; i++){
    for(slong j = 0; j < n; j++){
      r[j] = next_random(state) % p[j];
    }
    check_one(r, T, W, comb, ct, n, bits, precomp, "random");
  }
  if(n > 0){
    fmpz_comb_temp_clear(ct);
    fmpz_comb_clear(comb);
  }
  fmpz_clear(P);
  fmpz_clear(x);
  crt_tree_ws_clear(W);
  crt_tree_clear(T);
  flint_free(p);
  flint_free(r);
}

int main(void){
  uint64_t st = UINT64_C(0x9e3779b97f4a7c15);
  uint64_t *state = &st;
  const slong ns[] = {0, 1, 2, 15, 16, 17, 33, 100, 257, 1000};
  const int bits[] = {31, 52, 62, 0};
  for(size_t a = 0; a < sizeof(ns) / sizeof(slong); a++){
    for(int b = 0; b < 4; b++){
      for(int precomp = 0; precomp < 2; precomp++){
        test(ns[a], bits[b], precomp, 20, state);
      }
    }
  }
  /* large enough for the shared transforms at several levels */
  test(3000, 52, 1, 10, state);
  test(4100, 31, 1, 10, state);
  test(2500, 0, 1, 10, state);
  test(3000, 62, 1, 10, state);
#ifdef HAVE_FLINT_FFT_SMALL_OP
  printf("crt_tree: transformed operands of fft_small available\n");
#endif
  if(nfail){
    fprintf(stderr, "crt_tree: %d failures\n", nfail);
    return 1;
  }
  printf("crt_tree: all tests passed\n");
  return 0;
}
