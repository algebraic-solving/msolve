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

#ifndef GMP_U64_H
#define GMP_U64_H

/* GMP functions with an operand of 64 bits. The functions mpz_*_ui of GMP
 * take or return an unsigned long, which has only 32 bits on Windows, so
 * that they cannot be used with the primes of more than 32 bits (e.g. the
 * primes of 52 bits of the Groebner bases over the rationals). The
 * operand is passed as limbs instead: one limb on all the 64 bit
 * platforms, two limbs of 32 bits on the 32 bit platforms. */

#include <stdint.h>
#include <gmp.h>
#include "data.h"

/* the number of limbs of a 64 bit operand */
#define U64_LIMBS (GMP_NUMB_BITS < 64 ? 2 : 1)

/* stores v in the limbs l, returns their number without the leading
 * zero limbs */
static inline mp_size_t u64_limbs(mp_limb_t *l, const uint64_t v)
{
#if GMP_NUMB_BITS < 64
    l[0] = (mp_limb_t)v;
    l[1] = (mp_limb_t)(v >> 32);
    return l[1] != 0 ? 2 : l[0] != 0;
#else
    l[0] = v;
    return v != 0;
#endif
}

/* r = v */
static inline void mpz_set_u64(mpz_t r, const uint64_t v)
{
    mp_limb_t l[U64_LIMBS];
    mpz_t t;
    mpz_roinit_n(t, l, u64_limbs(l, v));
    mpz_set(r, t);
}

/* initializes r to v */
static inline void mpz_init_set_u64(mpz_t r, const uint64_t v)
{
    mpz_init(r);
    mpz_set_u64(r, v);
}

/* r = a * v */
static inline void mpz_mul_u64(mpz_t r, const mpz_t a, const uint64_t v)
{
    mp_limb_t l[U64_LIMBS];
    mpz_t t;
    mpz_roinit_n(t, l, u64_limbs(l, v));
    mpz_mul(r, a, t);
}

/* r = r + a * v */
static inline void mpz_addmul_u64(mpz_t r, const mpz_t a, const uint64_t v)
{
    mp_limb_t l[U64_LIMBS];
    mpz_t t;
    mpz_roinit_n(t, l, u64_limbs(l, v));
    mpz_addmul(r, a, t);
}

/* the absolute value of a, which has to fit in 64 bits (as mpz_get_ui) */
static inline uint64_t mpz_get_u64(const mpz_t a)
{
    const size_t n = mpz_size(a);
    uint64_t v     = n == 0 ? 0 : (uint64_t)mpz_getlimbn(a, 0);
#if GMP_NUMB_BITS < 64
    if (n > 1) {
        v |= (uint64_t)mpz_getlimbn(a, 1) << 32;
    }
#endif
    return v;
}

/* a mod d in [0, d), for d > 0 (as mpz_fdiv_ui) */
static inline uint64_t mpz_fdiv_u64(const mpz_t a, const uint64_t d)
{
    const size_t n = mpz_size(a);
    if (n == 0) {
        return 0;
    }
#if GMP_NUMB_BITS < 64
    /* d may not fit into a limb: Horner's scheme on the limbs of a */
    const mp_limb_t *ap = mpz_limbs_read(a);
    uint64_t r = 0;
    size_t i;
    for (i = n; i > 0; --i) {
        /* r < d, thus r >> 32 < d */
        u128_divrem_u64(&r, r >> 32, (r << 32) | ap[i-1], d);
    }
#else
    mp_limb_t r = mpn_mod_1(mpz_limbs_read(a), (mp_size_t)n, (mp_limb_t)d);
#endif
    if (mpz_sgn(a) < 0 && r != 0) {
        r = d - r;
    }
    return r;
}

#endif
