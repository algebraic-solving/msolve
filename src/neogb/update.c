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


#include "update.h"

#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif

ps_t *initialize_pairset(
        void
        )
{
    ps_t *ps  = (ps_t *)malloc(sizeof(ps_t));
    ps->ld  = 0;
    ps->sz  = 192;
    ps->p = (spair_t *)calloc((unsigned long)ps->sz, sizeof(spair_t));
    return ps;
}

static inline void check_enlarge_pairset(
        ps_t *ps,
        len_t added
        )
{
    if (ps->ld+added >= ps->sz) {
        ps->sz  = ps->sz*2 > ps->ld+added ? ps->sz*2 : ps->ld+added;
        ps->p   = realloc(ps->p, (unsigned long)ps->sz * sizeof(spair_t));
        memset(ps->p+ps->ld, 0,
                (unsigned long)(ps->sz-ps->ld) * sizeof(spair_t));
    }
}

void free_pairset(
        ps_t **psp
        )
{
    ps_t *ps  = *psp;
    if (ps->p) {
        free(ps->p);
        ps->p   = NULL;
        ps->ld  = 0;
        ps->sz  = 0;
    }
    free(ps);
    ps  = NULL;
    *psp  = ps;
}

/* exponent vector of the lcm of the monomials with exponents ea and eb */
static inline void lcm_exponents(
        exp_t *etmp,
        const exp_t * const ea,
        const exp_t * const eb,
        const ht_t * const ht
        )
{
    len_t i;
    const len_t evl = ht->evl;
    const len_t ebl = ht->ebl;
    /* sums modulo the width of exp_t, see gcd_degree() */
    exp_t d0 = 0, d1 = 0;

    /* the loops are vectorized for the SIMD extensions of the build */
#pragma omp simd
    for (i = 1; i < evl; ++i) {
        etmp[i]  = ea[i] < eb[i] ? eb[i] : ea[i];
    }
#pragma omp simd reduction(+:d0)
    for (i = 1; i < ebl; ++i) {
        d0  += etmp[i];
    }
#pragma omp simd reduction(+:d1)
    for (i = ebl+1; i < evl; ++i) {
        d1  += etmp[i];
    }
    etmp[0]   = d0;
    etmp[ebl] = d1;
}

/* total degree of the monomial with exponents e as computed by
 * lcm_exponents() */
static inline deg_t total_degree(
        const exp_t * const e,
        const ht_t * const ht
        )
{
    return e[0] + (ht->ebl > 0 ? e[ht->ebl] : 0);
}

/* total degree of the gcd of the monomials with exponents ea and eb */
static inline deg_t gcd_degree(
        const exp_t * const ea,
        const exp_t * const eb,
        const ht_t * const ht
        )
{
    len_t i;
    /* the sum is taken modulo the width of exp_t, so that the loop is
     * vectorized for the SIMD extensions of the build without widening;
     * the degree of the gcd fits exp_t, so the result is exact */
    exp_t d = 0;
    const len_t evl = ht->evl;
    const len_t ebl = ht->ebl;

#pragma omp simd reduction(+:d)
    for (i = 0; i < evl; ++i) {
        d += ea[i] < eb[i] ? ea[i] : eb[i];
    }
    d -= ea[0] < eb[0] ? ea[0] : eb[0];
    if (ebl > 0) {
        d -= ea[ebl] < eb[ebl] ? ea[ebl] : eb[ebl];
    }
    return (deg_t)d;
}

/* total degree of the gcd of two monomials with the exponents of their
 * variables a and b packed into bytes, padded with zeros to a multiple
 * nb of 64 bytes, the degree lanes being zero */
static inline deg_t gcd_degree_8(
        const uint8_t * const a,
        const uint8_t * const b,
        const len_t nb
        )
{
    len_t i;
#if defined(__AVX512BW__)
    __m512i s = _mm512_setzero_si512();
    for (i = 0; i < nb; i += 64) {
        const __m512i m = _mm512_min_epu8(
                _mm512_loadu_si512((const void *)(a + i)),
                _mm512_loadu_si512((const void *)(b + i)));
        s = _mm512_add_epi64(s, _mm512_sad_epu8(m, _mm512_setzero_si512()));
    }
    return (deg_t)_mm512_reduce_add_epi64(s);
#elif defined(__AVX2__)
    __m256i s = _mm256_setzero_si256();
    for (i = 0; i < nb; i += 32) {
        const __m256i m = _mm256_min_epu8(
                _mm256_loadu_si256((const __m256i *)(a + i)),
                _mm256_loadu_si256((const __m256i *)(b + i)));
        s = _mm256_add_epi64(s, _mm256_sad_epu8(m, _mm256_setzero_si256()));
    }
    return (deg_t)(_mm256_extract_epi64(s, 0) + _mm256_extract_epi64(s, 1)
            + _mm256_extract_epi64(s, 2) + _mm256_extract_epi64(s, 3));
#elif defined(__aarch64__)
    uint32x4_t s = vdupq_n_u32(0);
    for (i = 0; i < nb; i += 16) {
        const uint8x16_t m = vminq_u8(vld1q_u8(a + i), vld1q_u8(b + i));
        s = vpadalq_u16(s, vpaddlq_u8(m));
    }
    return (deg_t)vaddvq_u32(s);
#else
    deg_t d = 0;
    for (i = 0; i < nb; ++i) {
        d += a[i] < b[i] ? a[i] : b[i];
    }
    return d;
#endif
}

/* mask of the variables of the monomial with exponents e, folded to 64
 * bits */
static inline uint64_t variable_mask(
        const exp_t * const e,
        const ht_t * const ht
        )
{
    len_t i;
    uint64_t m = 0;
    const len_t evl = ht->evl;
    const len_t ebl = ht->ebl;

    for (i = 1; i < evl; ++i) {
        if (e[i] != 0 && i != ebl) {
            m |= (uint64_t)1 << (i & 63);
        }
    }
    return m;
}

/* data for comparing the new pairs of one new element whose lcms are
 * stored in a local hash table view */
typedef struct {
    const spair_t *p;
    const ht_t *ht;
} spair_cmp_local_t;

/* order of the pairs of one new element with lcms of one degree for
 * finding the equal lcms: by the hash values of the lcms, stored in the
 * local hash table view, then by degree and older element for pairs of
 * equal lcms; equal lcms have equal hash values */
static int spair_cmp_update_hash(
        const void *a,
        const void *b,
        void *ctx
        )
{
    const spair_cmp_local_t *c = (spair_cmp_local_t *)ctx;
    const len_t ta = *((len_t *)a);
    const len_t tb = *((len_t *)b);
    const val_t ha = c->ht->hd[ta].val;
    const val_t hb = c->ht->hd[tb].val;
    if (ha != hb) {
        return ha < hb ? -1 : 1;
    }
    const spair_t *sa = c->p + ta;
    const spair_t *sb = c->p + tb;
    if (sa->deg != sb->deg) {
        return (sa->deg < sb->deg) ? -1 : 1;
    }
    if (sa->gen1 != sb->gen1) {
        return (sa->gen1 < sb->gen1) ? -1 : 1;
    }
    return 0;
}

/* the total degree of the lcm of the lead monomials of the elements g and
 * n, and the degree of their pair before the criteria are applied: -1 if
 * the pair is useless as g is redundant, -2 for coprime lead monomials */
static inline deg_t pair_degree(
        deg_t *ldp,
        const bi_t g,
        const bi_t n,
        const int useless,
        const uint64_t * const vm,
        const bs_t * const bs,
        const ht_t * const bht,
        const md_t * const st
        )
{
    const hm_t lg = bs->hm[g][OFFSET];
    const hm_t ln = bs->hm[n][OFFSET];
    const exp_t * const ea  = bht->ev[lg];
    const exp_t * const eb  = bht->ev[ln];
    const deg_t gdeg  = (vm[g] & vm[n]) == 0 ? 0 : gcd_degree(ea, eb, bht);
    const deg_t ldeg  = total_degree(ea, bht) + total_degree(eb, bht) - gdeg;
    *ldp = ldeg;
    if (useless) {
        return -1;
    }
    if (gdeg == 0) {
        return -2;
    }
    /* total degree of the pair, not trivial if block order is chosen */
    if (st->nev == 0) {
        return ldeg;
    }
    const deg_t deg1  = ldeg - bht->hd[lg].deg + bs->hm[g][DEG];
    const deg_t deg2  = ldeg - bht->hd[ln].deg + bs->hm[n][DEG];
    return deg1 > deg2 ? deg1 : deg2;
}

/* bit i - b0 is set for each i = b0, ..., b1-1, b1 - b0 <= 64, where the
 * variable mask vm[i] meets bvm and k < mk[i], and where the variables of
 * the monomial outside of the new lead monomial are not at least two with
 * one of them among the variables ones: a kept pair whose lcm is the lead
 * monomial times a variable of ones divides the lcm of such a pair
 * properly. The variables are given exactly in two words, the variables
 * below 64 in lo[i] and the others in hi[i], the complements of the ones of
 * the new lead monomial are nlo and nhi, the variables ones are onl and
 * onh */
static inline uint64_t pair_candidates(
        const uint64_t * const vm,
        const len_t * const mk,
        const uint64_t * const lo,
        const uint64_t * const hi,
        const len_t b0,
        const len_t b1,
        const uint64_t bvm,
        const uint64_t nlo,
        const uint64_t nhi,
        const uint64_t onl,
        const uint64_t onh,
        const len_t k
        )
{
    len_t i = b0;
    uint64_t bits = 0;
#if defined(__AVX512F__) && defined(__AVX512VL__)
    const __m512i vb = _mm512_set1_epi64((long long)bvm);
    const __m512i vnl = _mm512_set1_epi64((long long)nlo);
    const __m512i vnh = _mm512_set1_epi64((long long)nhi);
    const __m512i vol = _mm512_set1_epi64((long long)onl);
    const __m512i voh = _mm512_set1_epi64((long long)onh);
    const __m256i vk = _mm256_set1_epi32((int)k);
    const __m512i one = _mm512_set1_epi64(1);
    for (; i + 8 <= b1; i += 8) {
        const __m512i v   = _mm512_loadu_si512((const void *)(vm + i));
        const __m256i m   = _mm256_loadu_si256((const __m256i *)(mk + i));
        const __m512i tl  = _mm512_and_si512(
                _mm512_loadu_si512((const void *)(lo + i)), vnl);
        const __m512i th  = _mm512_and_si512(
                _mm512_loadu_si512((const void *)(hi + i)), vnh);
        const __mmask8 a  = _mm512_test_epi64_mask(v, vb);
        const __mmask8 c  = _mm256_cmpgt_epu32_mask(m, vk);
        const __mmask8 nl = _mm512_test_epi64_mask(tl, tl);
        const __mmask8 nh = _mm512_test_epi64_mask(th, th);
        const __mmask8 d  = (_mm512_test_epi64_mask(tl, vol)
                | _mm512_test_epi64_mask(th, voh))
            & (_mm512_test_epi64_mask(tl, _mm512_sub_epi64(tl, one))
                | _mm512_test_epi64_mask(th, _mm512_sub_epi64(th, one))
                | (nl & nh));
        bits |= (uint64_t)(a & c & ~d) << (i - b0);
    }
#elif defined(__AVX2__)
    /* four candidates at a time; the tests are made on the lanes which are
     * zero, AVX2 has no unsigned comparison: m > k is m >= k + 1 */
    const __m256i vb  = _mm256_set1_epi64x((long long)bvm);
    const __m256i vnl = _mm256_set1_epi64x((long long)nlo);
    const __m256i vnh = _mm256_set1_epi64x((long long)nhi);
    const __m256i vol = _mm256_set1_epi64x((long long)onl);
    const __m256i voh = _mm256_set1_epi64x((long long)onh);
    const __m256i one = _mm256_set1_epi64x(1);
    const __m256i z   = _mm256_setzero_si256();
    const __m128i vk1 = _mm_set1_epi32((int)(k + 1));
    for (; i + 4 <= b1; i += 4) {
        const __m256i v   = _mm256_loadu_si256((const __m256i *)(vm + i));
        const __m256i tl  = _mm256_and_si256(
                _mm256_loadu_si256((const __m256i *)(lo + i)), vnl);
        const __m256i th  = _mm256_and_si256(
                _mm256_loadu_si256((const __m256i *)(hi + i)), vnh);
        const __m256i az  = _mm256_cmpeq_epi64(_mm256_and_si256(v, vb), z);
        const __m256i hz  = _mm256_and_si256(
                _mm256_cmpeq_epi64(_mm256_and_si256(tl, vol), z),
                _mm256_cmpeq_epi64(_mm256_and_si256(th, voh), z));
        const __m256i tlz = _mm256_cmpeq_epi64(tl, z);
        const __m256i thz = _mm256_cmpeq_epi64(th, z);
        /* at least two variables: one word has two bits or both have one */
        const __m256i twz = _mm256_and_si256(_mm256_and_si256(
                    _mm256_cmpeq_epi64(_mm256_and_si256(tl,
                            _mm256_sub_epi64(tl, one)), z),
                    _mm256_cmpeq_epi64(_mm256_and_si256(th,
                            _mm256_sub_epi64(th, one)), z)),
                _mm256_or_si256(tlz, thz));
        /* d = !hz && !twz, the candidate is kept where a, i.e. !az, and !d */
        const __m256i d   = _mm256_andnot_si256(_mm256_or_si256(hz, twz),
                _mm256_set1_epi64x(-1));
        const __m256i ok  = _mm256_andnot_si256(az,
                _mm256_andnot_si256(d, _mm256_set1_epi64x(-1)));
        const __m128i m   = _mm_loadu_si128((const __m128i *)(mk + i));
        const __m128i c   = _mm_cmpeq_epi32(_mm_max_epu32(m, vk1), m);
        const uint32_t r  = (uint32_t)_mm256_movemask_pd(_mm256_castsi256_pd(ok))
            & (uint32_t)_mm_movemask_ps(_mm_castsi128_ps(c));
        bits |= (uint64_t)r << (i - b0);
    }
#elif defined(__aarch64__)
    /* four candidates at a time, the 64-bit lanes in pairs; the masks of
     * the pairs are narrowed to 32-bit lanes for the test of mk */
    const uint64x2_t vb  = vdupq_n_u64(bvm);
    const uint64x2_t vnl = vdupq_n_u64(nlo);
    const uint64x2_t vnh = vdupq_n_u64(nhi);
    const uint64x2_t vol = vdupq_n_u64(onl);
    const uint64x2_t voh = vdupq_n_u64(onh);
    const uint64x2_t one = vdupq_n_u64(1);
    const uint32x4_t vk  = vdupq_n_u32((uint32_t)k);
    static const uint32_t wt[4] = {1, 2, 4, 8};
    const uint32x4_t w   = vld1q_u32(wt);
    for (; i + 4 <= b1; i += 4) {
        uint32x2_t ok[2];
        len_t h;
        for (h = 0; h < 2; ++h) {
            const uint64x2_t v  = vld1q_u64(vm + i + 2 * h);
            const uint64x2_t tl = vandq_u64(vld1q_u64(lo + i + 2 * h), vnl);
            const uint64x2_t th = vandq_u64(vld1q_u64(hi + i + 2 * h), vnh);
            const uint64x2_t a  = vtstq_u64(v, vb);
            const uint64x2_t hit = vorrq_u64(vtstq_u64(tl, vol),
                    vtstq_u64(th, voh));
            const uint64x2_t two = vorrq_u64(vorrq_u64(
                        vtstq_u64(tl, vsubq_u64(tl, one)),
                        vtstq_u64(th, vsubq_u64(th, one))),
                    vandq_u64(vtstq_u64(tl, tl), vtstq_u64(th, th)));
            ok[h] = vmovn_u64(vbicq_u64(a, vandq_u64(hit, two)));
        }
        const uint32x4_t c = vcgtq_u32(vld1q_u32(mk + i), vk);
        const uint32x4_t r = vandq_u32(vcombine_u32(ok[0], ok[1]), c);
        bits |= (uint64_t)vaddvq_u32(vandq_u32(r, w)) << (i - b0);
    }
#endif
    for (; i < b1; ++i) {
        const uint64_t tl = lo[i] & nlo;
        const uint64_t th = hi[i] & nhi;
        const int d = ((tl & onl) != 0 || (th & onh) != 0)
            && ((tl & (tl - 1)) != 0 || (th & (th - 1)) != 0
                    || (tl != 0 && th != 0));
        bits |= (uint64_t)((vm[i] & bvm) != 0 && k < mk[i] && !d) << (i - b0);
    }
    return bits;
}

/* bit i - b0 is set for each i = b0, ..., b1-1, b1 - b0 <= 64, where the
 * divmask ms has no bit outside of the divmask whose complement is nm[i] */
static inline uint64_t mask_passes(
        const sdm_t * const nm,
        const uint64_t b0,
        const uint64_t b1,
        const sdm_t ms
        )
{
    uint64_t i = b0, bits = 0;
#if defined(__AVX512F__)
    const __m512i vm = _mm512_set1_epi32((int)ms);
    for (; i + 16 <= b1; i += 16) {
        const __m512i v = _mm512_loadu_si512((const void *)(nm + i));
        bits |= (uint64_t)_mm512_testn_epi32_mask(v, vm) << (i - b0);
    }
#elif defined(__AVX2__)
    const __m256i vm = _mm256_set1_epi32((int)ms);
    const __m256i z  = _mm256_setzero_si256();
    for (; i + 8 <= b1; i += 8) {
        const __m256i v = _mm256_and_si256(
                _mm256_loadu_si256((const __m256i *)(nm + i)), vm);
        const uint32_t r = (uint32_t)_mm256_movemask_ps(
                _mm256_castsi256_ps(_mm256_cmpeq_epi32(v, z)));
        bits |= (uint64_t)r << (i - b0);
    }
#elif defined(__aarch64__)
    const uint32x4_t vm = vdupq_n_u32(ms);
    const uint32x4_t z  = vdupq_n_u32(0);
    static const uint32_t wt[4] = {1, 2, 4, 8};
    const uint32x4_t w  = vld1q_u32(wt);
    for (; i + 4 <= b1; i += 4) {
        const uint32x4_t c = vceqq_u32(
                vandq_u32(vld1q_u32(nm + i), vm), z);
        bits |= (uint64_t)vaddvq_u32(vandq_u32(c, w)) << (i - b0);
    }
#endif
    for (; i < b1; ++i) {
        bits |= (uint64_t)((ms & nm[i]) == 0) << (i - b0);
    }
    return bits;
}

/* the bitmap index over the variables of the pairs, see
 * remove_pairs_by_new_elements(): made from this many pairs on, where this
 * many new elements come for each variable of the lcm of a pair on average,
 * and used for new elements with at most IDX_MAX_VARS variables */
#define IDX_MIN_PAIRS 8192
#define IDX_ELEMENTS_PER_VAR 8
#define IDX_MAX_VARS 12

/* whether the exponents en of a monomial, in bytes, are at most the ones of
 * the lcm of the monomials with the exponents ea and eb, padded to a
 * multiple nb of 64 bytes */
static inline int divides_lcm_8(
        const uint8_t * const ea,
        const uint8_t * const eb,
        const uint8_t * const en,
        const len_t nb
        )
{
    len_t i;
#if defined(__AVX512BW__)
    for (i = 0; i < nb; i += 64) {
        const __m512i m = _mm512_max_epu8(
                _mm512_loadu_si512((const void *)(ea + i)),
                _mm512_loadu_si512((const void *)(eb + i)));
        if (_mm512_cmple_epu8_mask(
                    _mm512_loadu_si512((const void *)(en + i)), m)
                != ~(__mmask64)0) {
            return 0;
        }
    }
    return 1;
#elif defined(__AVX2__)
    for (i = 0; i < nb; i += 32) {
        const __m256i m = _mm256_max_epu8(
                _mm256_loadu_si256((const __m256i *)(ea + i)),
                _mm256_loadu_si256((const __m256i *)(eb + i)));
        const __m256i n = _mm256_loadu_si256((const __m256i *)(en + i));
        if (_mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_max_epu8(n, m), m))
                != -1) {
            return 0;
        }
    }
    return 1;
#elif defined(__aarch64__)
    for (i = 0; i < nb; i += 16) {
        const uint8x16_t m = vmaxq_u8(vld1q_u8(ea + i), vld1q_u8(eb + i));
        if (vminvq_u8(vcleq_u8(vld1q_u8(en + i), m)) != 0xFF) {
            return 0;
        }
    }
    return 1;
#else
    for (i = 0; i < nb; ++i) {
        if (en[i] > (ea[i] > eb[i] ? ea[i] : eb[i])) {
            return 0;
        }
    }
    return 1;
#endif
}

/* as pair_degree() for a graded order, with the exponents of the lead
 * monomials in bytes and their total degrees */
static inline deg_t pair_degree_8(
        deg_t *ldp,
        const bi_t g,
        const bi_t n,
        const int useless,
        const uint64_t * const vm,
        const uint8_t * const lev8,
        const deg_t * const ltd,
        const len_t nb
        )
{
    const deg_t gdeg = (vm[g] & vm[n]) == 0 ? 0
        : gcd_degree_8(lev8 + (uint64_t)g * nb, lev8 + (uint64_t)n * nb, nb);
    const deg_t ldeg = ltd[g] + ltd[n] - gdeg;
    *ldp = ldeg;
    if (useless) {
        return -1;
    }
    return gdeg == 0 ? -2 : ldeg;
}

/* the pairs may hold no lcm in the hash table (lcm == 0), it is made where
 * the pair is selected: the short divisor mask of the lcm is the one of the
 * lead monomials, the lcm is divisible by the lead monomial nlm iff one of
 * the exponents of each variable of the lead monomials is, and its degree is
 * the degree of the pair, as the pairs are only deferred where the order is
 * graded */
static inline sdm_t pair_lcm_sdm(
        const spair_t * const q,
        const bs_t * const bs,
        const ht_t * const bht
        )
{
    if (q->lcm != 0) {
        return bht->hd[q->lcm].sdm;
    }
    return bht->hd[bs->hm[q->gen1][OFFSET]].sdm
        | bht->hd[bs->hm[q->gen2][OFFSET]].sdm;
}

static inline int pair_lcm_divisible(
        const spair_t * const q,
        const hm_t nlm,
        const bs_t * const bs,
        const ht_t * const bht
        )
{
    if (q->lcm != 0) {
        return check_monomial_division(q->lcm, nlm, bht);
    }
    const hm_t l1 = bs->hm[q->gen1][OFFSET];
    const hm_t l2 = bs->hm[q->gen2][OFFSET];
    if (bht->hd[nlm].sdm & ~(bht->hd[l1].sdm | bht->hd[l2].sdm)) {
        return 0;
    }
    const exp_t * const ea = bht->ev[l1];
    const exp_t * const eb = bht->ev[l2];
    const exp_t * const en = bht->ev[nlm];
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    len_t i;
    for (i = 1; i < evl; ++i) {
        if (i != ebl && en[i] > (ea[i] > eb[i] ? ea[i] : eb[i])) {
            return 0;
        }
    }
    return 1;
}

/* mask of the variables of the lcm of the pair q */
static inline uint64_t pair_support(
        const spair_t * const q,
        const uint64_t * const vm,
        const ht_t * const bht
        )
{
    if (q->type == FIELD_PAIR) {
        return variable_mask(bht->ev[q->lcm], bht);
    }
    return vm[q->gen1] | vm[q->gen2];
}

/* Gebauer-Moeller: removes the pairs p[0], ..., p[np-1] whose lcm the
 * lead monomial of a new element n = bl + k, k = k0, ..., npivs-1,
 * divides properly, unless the lcm equals the lcm of the pair of one of
 * the elements of the pair with n. Where soff is given, only the pairs
 * before soff[k] are checked against the k-th new element. nm holds the
 * complements of the divmasks of the lcms. The pairs are handled in tiles
 * which stay in the cache while all new elements are checked against them,
 * by increasing k as when the new elements are added one after the other;
 * the masks of a block of pairs are tested at once and only the pairs
 * passing them are looked at. The lcm of a pair (g, h) is compared with
 * the lcm of g and n only if n divides it: then g and n divide it, so
 * does their lcm, and both lcms are equal iff their total degrees are
 * equal. Thus the lcms of the new pairs are not looked up in the hash
 * table. */
#define GM_TILE 2048
static void remove_pairs_by_new_elements(
        spair_t *p,
        sdm_t *nm,
        const uint64_t np,
        const uint64_t * const soff,
        const len_t k0,
        const len_t npivs,
        const len_t bl,
        const len_t * const mby,
        const len_t * const nby,
        const uint64_t * const vm,
        const bs_t * const bs,
        const ht_t * const bht,
        const md_t * const st
        )
{
    uint64_t t0;
    const uint64_t nt = (np + GM_TILE - 1) / GM_TILE;
    const uint8_t * const lev8 = st->lev8;
    const deg_t * const ltd = st->ltd;
    const len_t nb8 = 64 * ((bht->evl + 63) / 64);

    /* Bitmap index over the variables: plane v holds a bit for each pair
     * whose lcm has the variable v (folded to 64 variables). A new element
     * can only divide the lcms which have all of its variables, so the
     * pairs to look at are found by the conjunction of a few planes, not
     * by testing the masks of all pairs. The index is made where enough new
     * elements use it: it takes a bit for each variable of each pair. */
    const uint64_t nw = (np + 63) / 64;
    uint64_t *planes = NULL;
    if (np >= IDX_MIN_PAIRS && st->nev == 0) {
        uint64_t sup = 0, c, i;
        const uint64_t step = np / 64;
        for (c = 0, i = 0; c < 64; ++c, i += step) {
            sup += (uint64_t)__builtin_popcountll(pair_support(p + i, vm, bht));
        }
        sup = (sup + 63) / 64;
        if ((uint64_t)(npivs - k0) >= IDX_ELEMENTS_PER_VAR * sup) {
            planes = (uint64_t *)calloc(64 * nw, sizeof(uint64_t));
#pragma omp parallel for num_threads(st->nthrds) private(i) \
            schedule(static, 256)
            for (i = 0; i < nw; ++i) {
                const uint64_t e = 64 * i + 64 < np ? 64 * i + 64 : np;
                uint64_t j;
                for (j = 64 * i; j < e; ++j) {
                    uint64_t m = pair_support(p + j, vm, bht);
                    while (m != 0) {
                        const uint64_t v = (uint64_t)__builtin_ctzll(m);
                        m &= m - 1;
                        planes[v * nw + i] |= (uint64_t)1 << (j & 63);
                    }
                }
            }
        }
    }

#pragma omp parallel for num_threads(st->nthrds) private(t0) \
        schedule(dynamic, 1)
    for (t0 = 0; t0 < nt; ++t0) {
        const uint64_t tb = GM_TILE * t0;
        const uint64_t te = np - tb < GM_TILE ? np : tb + GM_TILE;
        len_t k;
        for (k = k0; k < npivs; ++k) {
            const uint64_t ke = soff == NULL || soff[k] > te ? te : soff[k];
            if (ke <= tb) {
                continue;
            }
            const len_t n     = bl + k;
            const hm_t nlm    = bs->hm[n][OFFSET];
            const sdm_t nsdm  = bht->hd[nlm].sdm;
            /* the variables of the new element, if the index is used */
            uint64_t nv[IDX_MAX_VARS];
            len_t nnv = 0;
            if (planes != NULL) {
                uint64_t m = vm[n];
                if (__builtin_popcountll(m) <= IDX_MAX_VARS) {
                    while (m != 0) {
                        nv[nnv++] = (uint64_t)__builtin_ctzll(m) * nw;
                        m &= m - 1;
                    }
                }
            }
            /* the pairs of the tile whose lcms have all the variables */
            uint64_t acc[GM_TILE / 64];
            if (nnv > 0) {
                const uint64_t nwt = (ke - tb + 63) / 64;
                const uint64_t w0  = tb >> 6;
                uint64_t w;
                len_t v;
                const uint64_t * const p0 = planes + nv[0] + w0;
#pragma omp simd
                for (w = 0; w < nwt; ++w) {
                    acc[w] = p0[w];
                }
                for (v = 1; v < nnv; ++v) {
                    const uint64_t * const pl = planes + nv[v] + w0;
#pragma omp simd
                    for (w = 0; w < nwt; ++w) {
                        acc[w] &= pl[w];
                    }
                }
            }
            /* the words of the tile that have a pair */
            uint64_t wl[GM_TILE / 64];
            uint64_t nwl = 0, wz;
            if (nnv > 0) {
                const uint64_t nwt = (ke - tb + 63) / 64;
                uint64_t w;
                for (w = 0; w < nwt; ++w) {
                    wl[nwl] = w;
                    nwl += acc[w] != 0;
                }
            } else {
                nwl = (ke - tb + 63) / 64;
                for (wz = 0; wz < nwl; ++wz) {
                    wl[wz] = wz;
                }
            }
            for (wz = 0; wz < nwl; ++wz) {
                const uint64_t b0 = tb + 64 * wl[wz];
                const uint64_t b1 = ke - b0 < 64 ? ke : b0 + 64;
                uint64_t i, bits;
                if (nnv > 0) {
                    bits = acc[wl[wz]];
                    if (b1 - b0 < 64) {
                        bits &= ((uint64_t)1 << (b1 - b0)) - 1;
                    }
                    bits &= mask_passes(nm, b0, b1, nsdm);
                } else {
                    bits = mask_passes(nm, b0, b1, nsdm);
                }
                while (bits != 0) {
                    i     = b0 + (uint64_t)__builtin_ctzll(bits);
                    bits  &= bits - 1;
                    if (p[i].deg < 0) {
                        continue;
                    }
                    if (p[i].lcm == 0 && lev8 != NULL) {
                        if (!divides_lcm_8(lev8 + (uint64_t)p[i].gen1 * nb8,
                                    lev8 + (uint64_t)p[i].gen2 * nb8,
                                    lev8 + (uint64_t)n * nb8, nb8)) {
                            continue;
                        }
                    } else if (!pair_lcm_divisible(p + i, nlm, bs, bht)) {
                        continue;
                    }
                    /* the degrees of the pairs of g1 and g2 with n, only
                     * computed where n divides the lcm */
                    const bi_t g1   = p[i].gen1;
                    const bi_t g2   = p[i].gen2;
                    const deg_t ld  = p[i].lcm != 0
                        ? total_degree(bht->ev[p[i].lcm], bht) : p[i].deg;
                    deg_t l1, l2;
                    const int u1 = g1 < bl ? mby[g1] <= k : nby[g1-bl] <= k;
                    const int u2 = g2 < bl ? mby[g2] <= k : nby[g2-bl] <= k;
                    const deg_t d1  = lev8 != NULL
                        ? pair_degree_8(&l1, g1, n, u1, vm, lev8, ltd, nb8)
                        : pair_degree(&l1, g1, n, u1, vm, bs, bht, st);
                    const deg_t d2  = lev8 != NULL
                        ? pair_degree_8(&l2, g2, n, u2, vm, lev8, ltd, nb8)
                        : pair_degree(&l2, g2, n, u2, vm, bs, bht, st);
                    /* a pair of coprime lead monomials is settled by the
                     * product criterion alone, so it also counts where its
                     * lcm is the one of the pair (Roune, 2012, D.1) */
                    const int s1 = l1 != ld || d1 == -2;
                    const int s2 = l2 != ld || d2 == -2;
                    if (d1 <= p[i].deg && d2 <= p[i].deg && s1 && s2) {
                        p[i].deg  = -1;
                        /* no later new element looks at the pair */
                        nm[i]     = ~(sdm_t)0;
                    }
                }
            }
        }
    }
    free(planes);
}

/* Boolean ring: writes the field pairs of the basis element g to p and
 * returns their number, i.e. the pairs of g with the field equations
 * x^2 + x of the variables x of its lead monomial. The polynomial of such
 * a pair is x * g in the Boolean ring, its lead term is not known before
 * it is computed. Its lcm x times the lead monomial of g is inserted in
 * bht, which must have enough space. */
static len_t field_pairs(
        spair_t *p,
        const bi_t g,
        const bs_t * const bs,
        ht_t *bht,
        const md_t * const st
        )
{
    len_t i, np = 0;
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    const hm_t lm   = bs->hm[g][OFFSET];
    exp_t etmp[evl];

    for (i = 1; i < evl; ++i) {
        if (i == ebl || bht->ev[lm][i] == 0) {
            continue;
        }
        memcpy(etmp, bht->ev[lm], (uint64_t)evl * sizeof(exp_t));
        etmp[i]++;
        if (ebl > 0 && i > ebl) {
            etmp[ebl]++;
        } else {
            etmp[0]++;
        }
        const deg_t ldeg  = total_degree(etmp, bht);
        p[np].lcm   = insert_in_hash_table(etmp, bht);
        p[np].gen1  = g;
        p[np].gen2  = g;
        p[np].type  = FIELD_PAIR;
        /* degree of the pair, not trivial if block order is chosen */
        if (st->nev == 0) {
            p[np].deg = ldeg;
        } else {
            p[np].deg = ldeg - bht->hd[lm].deg + bs->hm[g][DEG];
        }
        np++;
    }
    return np;
}

/* Adds the pairs of the npivs new basis elements bs->hm[bs->ld], ...,
 * bs->hm[bs->ld+npivs-1] to the pairset and applies the Gebauer-Moeller
 * criteria. The result is the same as adding the new elements one after
 * the other (the new pairs of one element, the removal of the old pairs
 * by it, the removal of the multiples among its new pairs and the
 * marking of redundant elements), including the order of the pairs, but
 * all elements are handled in bulk steps that are run in parallel. Most
 * new pairs are removed, so only the lcms of the remaining ones are
 * inserted into the hash table. */
static void insert_and_update_spairs(
        ps_t *psl,
        bs_t *bs,
        ht_t *bht,
        md_t *st,
        const len_t npivs
        )
{
    len_t i, k;
    uint64_t j;
    const int nthrds  = st->nthrds;
    const len_t bl    = bs->ld;
    const len_t pl    = psl->ld;
    const len_t evl   = bht->evl;
    const bl_t lml    = bs->lml;
    const bl_t * const lmps = bs->lmps;

    if (npivs == 0) {
        return;
    }

    /* data of the new elements: the maximal degree up to the k-th one
     * and if it marks old elements as redundant */
    hm_t *nch     = (hm_t *)malloc((uint64_t)npivs * sizeof(hm_t));
    deg_t *ndeg   = (deg_t *)malloc((uint64_t)npivs * sizeof(deg_t));
    int *marks    = (int *)malloc((uint64_t)npivs * sizeof(int));
    for (k = 0; k < npivs; ++k) {
        nch[k]    = bs->hm[bl+k][OFFSET];
        ndeg[k]   = bs->hm[bl+k][DEG];
        bs->mltdeg  = bs->mltdeg > ndeg[k] ? bs->mltdeg : ndeg[k];
        marks[k]  = bs->mltdeg > ndeg[k];
    }

    /* 1 + the index of the new element marking an old one as redundant
     * first, 0 if it is already redundant, npivs + 1 if it stays */
    len_t *mby  = (len_t *)malloc((uint64_t)bl * sizeof(len_t));
#pragma omp parallel for num_threads(nthrds) private(i)
    for (i = 0; i < bl; ++i) {
        mby[i] = bs->red[i] != 0 ? 0 : npivs + 1;
    }
    len_t nred = 0;
#pragma omp parallel for num_threads(nthrds) private(i, k) \
    reduction(+:nred) schedule(dynamic, 64)
    for (i = 0; i < lml; ++i) {
        const bl_t b  = lmps[i];
        const hm_t lm = bs->hm[b][OFFSET];
        if (bs->red[b] != 0) {
            continue;
        }
        const deg_t d = bs->hm[b][DEG] - bht->hd[lm].deg;
        for (k = 0; k < npivs; ++k) {
            if (marks[k] && check_monomial_division(lm, nch[k], bht)
                    && d >= ndeg[k] - bht->hd[nch[k]].deg) {
                /* pairs with b of later elements are useless */
                mby[b] = k + 1;
                nred++;
                break;
            }
        }
    }
    /* a new element is redundant once a later new element's lead
     * monomial divides its own, as when the new elements are entered one
     * after the other: the input generators or the new elements of a
     * round whose lead monomials have different degrees. nby is as mby
     * for the new elements. */
    len_t *nby  = (len_t *)malloc((uint64_t)npivs * sizeof(len_t));
#pragma omp parallel for num_threads(nthrds) private(k) \
    reduction(+:nred) schedule(dynamic, 64)
    for (k = 0; k < npivs; ++k) {
        nby[k] = bs->red[bl+k] != 0 ? 0 : npivs + 1;
        if (nby[k] == 0) {
            continue;
        }
        const sdm_t ns  = ~bht->hd[nch[k]].sdm;
        const deg_t d   = ndeg[k] - bht->hd[nch[k]].deg;
        if (st->crit_early) {
            /* over GF(2) the new elements enter by increasing lead
             * monomial, so an element is also redundant if the lead
             * monomial of an earlier one divides its own: its pair with it
             * is the only one that its criteria keep, and the elements
             * entering later form no pairs with it */
            for (len_t l = 0; l < k; ++l) {
                if (marks[l] && (bht->hd[nch[l]].sdm & ns) == 0
                        && check_monomial_division(nch[k], nch[l], bht)
                        && d >= ndeg[l] - bht->hd[nch[l]].deg) {
                    nby[k] = l + 1;
                    nred++;
                    break;
                }
            }
            if (nby[k] != npivs + 1) {
                continue;
            }
        }
        for (len_t l = k + 1; l < npivs; ++l) {
            if (marks[l] && (bht->hd[nch[l]].sdm & ns) == 0
                    && check_monomial_division(nch[k], nch[l], bht)
                    && d >= ndeg[l] - bht->hd[nch[l]].deg) {
                nby[k] = l + 1;
                nred++;
                break;
            }
        }
    }
    st->num_redundant += nred;

    /* the elements a new element may form a useful pair with: the old
     * elements which are not redundant, by increasing index, followed by
     * the earlier new elements; the pairs with redundant elements are
     * useless and are neither formed nor counted, which keeps the work of
     * a round linear in the size of the minimal basis instead of the
     * whole basis */
    len_t nlv = 0;
    for (i = 0; i < bl; ++i) {
        nlv += mby[i] != 0;
    }
    len_t *cand = (len_t *)malloc((uint64_t)(nlv + npivs) * sizeof(len_t));
    nlv = 0;
    for (i = 0; i < bl; ++i) {
        if (mby[i] != 0) {
            cand[nlv++] = i;
        }
    }
    for (k = 0; k < npivs; ++k) {
        cand[nlv+k] = bl + k;
    }
    /* position of the pairs of the k-th new element */

    /* variable masks of the lead monomials */
    if (st->vmn < bl + npivs) {
        st->vm = (uint64_t *)realloc(st->vm,
                (uint64_t)(bl + npivs) * sizeof(uint64_t));
        /* the masks of the elements known are kept over the rounds */
#pragma omp parallel for num_threads(nthrds) private(i)
        for (i = st->vmn; i < bl + npivs; ++i) {
            st->vm[i] = variable_mask(bht->ev[bs->hm[i][OFFSET]], bht);
        }
        if (!st->lev8_off && st->nev == 0) {
            const len_t nb = 64 * ((evl + 63) / 64);
            int big = 0;
            st->lev8 = (uint8_t *)realloc(st->lev8,
                    (uint64_t)(bl + npivs) * nb);
            st->ltd  = (deg_t *)realloc(st->ltd,
                    (uint64_t)(bl + npivs) * sizeof(deg_t));
#pragma omp parallel for num_threads(nthrds) private(i) reduction(|:big)
            for (i = st->vmn; i < bl + npivs; ++i) {
                const exp_t * const e = bht->ev[bs->hm[i][OFFSET]];
                uint8_t * const r = st->lev8 + (uint64_t)i * nb;
                memset(r, 0, nb);
                for (len_t v = 1; v < evl; ++v) {
                    if (v != bht->ebl) {
                        big |= e[v] > 255;
                        r[v] = (uint8_t)e[v];
                    }
                }
                st->ltd[i] = total_degree(e, bht);
            }
            if (big) {
                free(st->lev8);
                free(st->ltd);
                st->lev8     = NULL;
                st->ltd      = NULL;
                st->lev8_off = 1;
            }
        }
        st->vmn = bl + npivs;
    }
    uint64_t *vm = st->vm;

    /* the data of the lead monomials of the candidates side by side, the
     * candidate loop below reads them for each new element */
    const len_t ncd = nlv + npivs;
    uint64_t *cvm = (uint64_t *)malloc((uint64_t)ncd * sizeof(uint64_t));
    sdm_t *csdm   = (sdm_t *)malloc((uint64_t)ncd * sizeof(sdm_t));
    /* the variables of the lead monomials exactly, below 64 and above */
    uint64_t *clo = (uint64_t *)calloc((uint64_t)ncd + 8, sizeof(uint64_t));
    uint64_t *chi = (uint64_t *)calloc((uint64_t)ncd + 8, sizeof(uint64_t));
    deg_t *ctd    = (deg_t *)malloc((uint64_t)ncd * sizeof(deg_t));
    exp_t *cev    = (exp_t *)malloc((uint64_t)ncd * evl * sizeof(exp_t));
    /* the pair of the k-th new element and the candidate at position i is
     * useless iff k >= cmby[i] */
    len_t *cmby   = (len_t *)malloc((uint64_t)ncd * sizeof(len_t));
    /* the number of the remaining new pairs of the k-th new element */
    len_t *nkp    = (len_t *)calloc((uint64_t)npivs, sizeof(len_t));
    /* where all exponents of the variables are below 256 they are also
     * stored in bytes for gcd_degree_8(), the degree lanes being zero */
    exp_t emax = 0;
    for (i = 0; i < ncd; ++i) {
        const exp_t * const e = bht->ev[bs->hm[cand[i]][OFFSET]];
        for (len_t v = 1; v < evl; ++v) {
            if (v != bht->ebl && e[v] > emax) {
                emax = e[v];
            }
        }
    }
    const len_t nb8 = 64 * ((evl + 63) / 64);
    /* the variable masks hold one bit for each variable */
    const int exact_vm = evl <= 128;
    uint8_t *cev8   = NULL;
    if (emax < 256 && st->nev == 0) {
        cev8 = (uint8_t *)calloc((uint64_t)ncd * nb8, sizeof(uint8_t));
    }
#pragma omp parallel for num_threads(nthrds) private(i)
    for (i = 0; i < ncd; ++i) {
        if (cev8 != NULL) {
            const exp_t * const e = bht->ev[bs->hm[cand[i]][OFFSET]];
            uint8_t * const c = cev8 + (uint64_t)i * nb8;
            for (len_t v = 1; v < evl; ++v) {
                c[v] = v == bht->ebl ? 0 : (uint8_t)e[v];
            }
        }
        cmby[i] = i < nlv ? mby[cand[i]] : nby[cand[i]-bl];
        const hm_t lm = bs->hm[cand[i]][OFFSET];
        cvm[i]  = vm[cand[i]];
        csdm[i] = bht->hd[lm].sdm;
        ctd[i]  = total_degree(bht->ev[lm], bht);
        memcpy(cev + (uint64_t)i * evl, bht->ev[lm], (uint64_t)evl * sizeof(exp_t));
        if (exact_vm) {
            const exp_t * const e = bht->ev[lm];
            for (len_t v = 1; v < evl; ++v) {
                if (e[v] != 0 && v != bht->ebl) {
                    if (v < 64) {
                        clo[i] |= (uint64_t)1 << v;
                    } else {
                        chi[i] |= (uint64_t)1 << (v - 64);
                    }
                }
            }
        }
    }

    /* Generate the new pairs of each new element and apply the
     * Gebauer-Moeller criterion to them: sorted by increasing lcm, earlier
     * polys coming first, a pair is removed if the lcm of an earlier pair
     * that is not removed divides its lcm. A proper divisor has a smaller
     * total degree, so we handle the pairs by increasing degree of the lcm
     * and check them only against the remaining pairs of lower degree;
     * pairs of the same degree only remove the ones with the same lcm.
     * Only the pairs of one degree with a new lcm and the remaining pairs
     * in the end have to be sorted. The lcms are compared in a local view
     * of the hash table. Only the pairs which are not removed by the
     * redundancy of their older element or by the product criterion are
     * formed, cps holds the position of their older element in cand. */
    /* the variables of the kept pairs of one variable of each new element */
    uint64_t *onlk = (uint64_t *)calloc((uint64_t)npivs + 1, sizeof(uint64_t));
    uint64_t *onhk = (uint64_t *)calloc((uint64_t)npivs + 1, sizeof(uint64_t));
#pragma omp parallel for num_threads(nthrds) private(k) schedule(dynamic, 16)
    for (k = 0; k < npivs; ++k) {
        const len_t nc = nlv + k;
        const exp_t * const eb = bht->ev[nch[k]];
        const uint64_t bvm  = vm[bl + k];
        const deg_t bdeg    = total_degree(eb, bht);
        const uint8_t * const eb8 = cev8 != NULL
            ? cev8 + (uint64_t)nc * nb8 : NULL;
        len_t c0;
        uint64_t onl = 0, onh = 0;
        const uint64_t blo = clo[nc], bhi = chi[nc];
        /* the variables x such that the lcm of the lead monomial and the
         * one of an older element is the lead monomial times x: of the
         * pairs whose lcm has x and another variable outside of the lead
         * monomial no one is formed, the lcm of the pair of x divides
         * theirs properly. Needs one bit for each variable. */
        if (exact_vm && st->nev == 0) {
            for (c0 = 0; c0 < nc; c0 += 64) {
                uint64_t bits = pair_candidates(cvm, cmby, clo, chi, c0,
                        nc - c0 < 64 ? nc : c0 + 64, bvm, 0, 0, 0, 0, k);
                while (bits != 0) {
                    const len_t j = c0 + (len_t)__builtin_ctzll(bits);
                    bits &= bits - 1;
                    const uint64_t cl = clo[j] & ~blo;
                    const uint64_t ch = chi[j] & ~bhi;
                    if (__builtin_popcountll(cl) + __builtin_popcountll(ch)
                            != 1 || (cl & onl) != 0 || (ch & onh) != 0) {
                        continue;
                    }
                    const deg_t gdeg = eb8 != NULL
                        ? gcd_degree_8(cev8 + (uint64_t)j * nb8, eb8, nb8)
                        : gcd_degree(cev + (uint64_t)j * evl, eb, bht);
                    if (gdeg != 0 && ctd[j] + bdeg - gdeg == bdeg + 1) {
                        onl |= cl;
                        onh |= ch;
                    }
                }
            }
        }
        onlk[k]  = onl;
        onhk[k]  = onh;
    }
    /* the remaining pairs of each new element */
    spair_t **pk = (spair_t **)calloc((uint64_t)npivs + 1, sizeof(spair_t *));
    const len_t nmax  = nlv + npivs;
#pragma omp parallel num_threads(nthrds) private(i, k)
    {
    exp_t *e      = (exp_t *)calloc((uint64_t)nmax * evl + 8, sizeof(exp_t));
    exp_t **ev    = (exp_t **)malloc((uint64_t)nmax * sizeof(exp_t *));
    hd_t *hd      = (hd_t *)calloc((uint64_t)nmax, sizeof(hd_t));
    len_t *srt    = (len_t *)malloc((uint64_t)nmax * sizeof(len_t));
    /* the pairs formed for one new element */
    spair_t *pf   = (spair_t *)malloc(((uint64_t)nmax + 1) * sizeof(spair_t));
    sdm_t *dsdm   = (sdm_t *)malloc((uint64_t)nmax * sizeof(sdm_t));
    /* the lcm of the pair of a remaining older element g and the new
     * element n divides the lcm of the pair of h and n iff g has at most
     * the exponents of h in the variables where its exponent is larger than
     * the one of n, these exponents are stored in dx and dp in the range
     * given by doff, the mask of these variables in dm */
    uint64_t *dm  = (uint64_t *)malloc((uint64_t)nmax * sizeof(uint64_t));
    len_t *doff   = (len_t *)malloc((uint64_t)(nmax + 1) * sizeof(len_t));
    len_t dxsz    = nmax;
    exp_t *dx     = (exp_t *)malloc((uint64_t)dxsz * sizeof(exp_t));
    len_t *dp     = (len_t *)malloc((uint64_t)dxsz * sizeof(len_t));
    len_t *cps    = (len_t *)malloc((uint64_t)nmax * sizeof(len_t));
    /* hash set of the lcms of one degree: slots, the stamp of the set a
     * slot belongs to, which is cleared by the next stamp */
    len_t hsz = 16;
    while (hsz < 2 * nmax) {
        hsz *= 2;
    }
    const len_t hmask = hsz - 1;
    len_t *hslot      = (len_t *)malloc((uint64_t)hsz * sizeof(len_t));
    uint32_t *hstamp  = (uint32_t *)calloc((uint64_t)hsz, sizeof(uint32_t));
    uint32_t hcur     = 0;
    len_t *cnt    = NULL;
    deg_t ccap    = 0;
    ht_t lht      = *bht;
    lht.ev  = ev;
    lht.hd  = hd;
    for (i = 0; i < nmax; ++i) {
        ev[i] = e + (uint64_t)i * evl;
    }
#pragma omp for schedule(dynamic)
    for (k = 0; k < npivs; ++k) {
        spair_t *p    = pf;
        const len_t n = bl + k;
        const len_t nc = nlv + k;
        const exp_t * const eb = bht->ev[nch[k]];
        const sdm_t bsdm  = bht->hd[nch[k]].sdm;
        deg_t d, dmax = 0;
        len_t l, m, t;
        const uint64_t bvm  = vm[n];
        const deg_t bdeg    = total_degree(eb, bht);
        const uint8_t * const eb8 = cev8 != NULL
            ? cev8 + (uint64_t)nc * nb8 : NULL;
        len_t nf = 0;
        len_t c0;
        const uint64_t onl = onlk[k], onh = onhk[k];
        const uint64_t blo = clo[nc], bhi = chi[nc];
        for (c0 = 0; c0 < nc; c0 += 64) {
        /* the pairs with redundant elements and the pairs of coprime lead
         * terms, i.e. of disjoint variable masks, are not formed */
        uint64_t bits = pair_candidates(cvm, cmby, clo, chi, c0,
                nc - c0 < 64 ? nc : c0 + 64, bvm, ~blo, ~bhi, onl, onh, k);
        while (bits != 0) {
            /* the exponents of the lcm are only computed for the pairs
             * that are not removed by an lcm of lower degree, the short
             * divisor mask of the lcm is the one of the lead monomials */
            i     = c0 + (len_t)__builtin_ctzll(bits);
            bits  &= bits - 1;
            const len_t g = cand[i];
            deg_t ldeg, pdg;
            if (st->nev == 0) {
                const deg_t gdeg = eb8 != NULL
                    ? gcd_degree_8(cev8 + (uint64_t)i * nb8, eb8, nb8)
                    : gcd_degree(cev + (uint64_t)i * evl, eb, bht);
                if (gdeg == 0) {
                    continue;
                }
                ldeg  = ctd[i] + bdeg - gdeg;
                pdg   = ldeg;
            } else {
                pdg   = pair_degree(&ldeg, g, n, 0, vm, bs, bht, st);
                if (pdg < 0) {
                    continue;
                }
            }
            hd[nf].sdm  = csdm[i] | bsdm;
            hd[nf].deg  = ldeg;
            dmax        = dmax > ldeg ? dmax : ldeg;
            cps[nf]     = i;
            p[nf].deg   = pdg;
            p[nf].lcm   = 0;
            p[nf].gen1  = g;
            p[nf].gen2  = n;
            p[nf].type  = S_PAIR;
            nf++;
        }
        }
        /* bucket the pairs that are not removed by the degree of
         * their lcms, cnt[d] is the end of the bucket of degree d */
        if (dmax + 2 > ccap) {
            ccap  = dmax + 2;
            cnt   = realloc(cnt, (uint64_t)ccap * sizeof(len_t));
        }
        memset(cnt, 0, (uint64_t)(dmax + 2) * sizeof(len_t));
        /* pairs with coprime lead terms are removed by the product
         * criterion, their lcms divide no other lcm of the new pairs of
         * non-redundant elements, so they are not bucketed */
        for (i = 0; i < nf; ++i) {
            cnt[hd[i].deg+1]++;
        }
        for (d = 0; d <= dmax; ++d) {
            cnt[d+1] += cnt[d];
        }
        for (i = 0; i < nf; ++i) {
            srt[cnt[hd[i].deg]++] = i;
        }
        spair_cmp_local_t ctx = {p, &lht};
        len_t nd  = 0;
        len_t ns  = 0;
        doff[0]   = 0;
        len_t b0  = 0;
        for (d = 0; d <= dmax; ++d) {
            const len_t b1  = cnt[d];
            /* remove the pairs divisible by an lcm of lower degree */
            for (m = b0, l = b0; l < b1; ++l) {
                const len_t x   = srt[l];
                const sdm_t nsx = ~hd[x].sdm;
                const uint64_t nvx  = ~cvm[cps[x]];
                const exp_t * const ea  = cev + (uint64_t)cps[x] * evl;
                if (p[x].deg >= 0) {
                    for (t = 0; t < nd; ++t) {
                        if (!(dm[t] & nvx) && !(dsdm[t] & nsx)) {
                            len_t u;
                            for (u = doff[t]; u < doff[t+1]; ++u) {
                                if (ea[dp[u]] < dx[u]) {
                                    break;
                                }
                            }
                            if (u == doff[t+1]) {
                                break;
                            }
                        }
                    }
                    if (t < nd) {
                        p[x].deg = -1;
                        continue;
                    }
                }
                lcm_exponents(ev[x], ea, eb, bht);
                srt[m++] = x;
            }
            /* only the first pair with a given lcm remains: the pairs are
             * sorted by the hash values of their lcms, a pair is removed
             * if an earlier pair with the same hash value has its lcm */
            if (m - b0 > 1) {
                /* any function of the exponents groups equal lcms; the
                 * exponent vectors are read as 64-bit words, the buffer
                 * holds one more word after the last one */
                const len_t nby = evl * sizeof(exp_t);
                const len_t nwd = (nby + 7) / 8;
                /* the bytes of the last word past the exponent vector
                 * belong to the next one */
                const uint64_t lmk = nby % 8 == 0 ? ~(uint64_t)0
                    : (((uint64_t)1 << (8 * (nby % 8))) - 1);
                for (l = b0; l < m; ++l) {
                    const exp_t * const el = ev[srt[l]];
                    uint64_t h = 0, w;
                    for (t = 0; t < nwd; ++t) {
                        memcpy(&w, (const char *)el + 8 * t, 8);
                        if (t == nwd - 1) {
                            w &= lmk;
                        }
                        h = (h ^ w) * 0x9E3779B97F4A7C15ULL;
                    }
                    hd[srt[l]].val = (val_t)(h >> 32);
                }
                /* in a graded order equal lcms have equal degrees, the
                 * first pair of an lcm is the one of the oldest element,
                 * found by a hash set in the order of the pairs; else
                 * the pairs are sorted */
                if (st->nev != 0) {
                    sort_r(srt+b0, (unsigned long)(m - b0), sizeof(len_t),
                            spair_cmp_update_hash, &ctx);
                } else {
                    hcur++;
                }
            }
            const int hs_on = st->nev == 0 && m - b0 > 1;
            len_t r0 = b0;  /* start of the run of equal hash values */
            for (l = b0; l < m; ++l) {
                const len_t x = srt[l];
                if (hs_on) {
                    const val_t hv = hd[x].val;
                    len_t sl = (len_t)hv & hmask;
                    int dup = 0;
                    while (hstamp[sl] == hcur) {
                        const len_t y = hslot[sl];
                        if (hd[y].val == hv && memcmp(ev[y], ev[x],
                                    (uint64_t)evl * sizeof(exp_t)) == 0) {
                            dup = 1;
                            break;
                        }
                        sl = (sl + 1) & hmask;
                    }
                    if (dup) {
                        if (p[x].deg >= 0) {
                            p[x].deg = -1;
                        }
                        continue;
                    }
                    hstamp[sl] = hcur;
                    hslot[sl]  = x;
                } else {
                    if (m - b0 == 1
                            || (l > b0 && hd[srt[l-1]].val != hd[x].val)) {
                        r0 = l;
                    }
                    len_t q;
                    for (q = r0; q < l; ++q) {
                        if (memcmp(ev[srt[q]], ev[x],
                                    (uint64_t)evl * sizeof(exp_t)) == 0) {
                            break;
                        }
                    }
                    if (q < l) {
                        if (p[x].deg >= 0) {
                            p[x].deg = -1;
                        }
                        continue;
                    }
                }
                const exp_t * const ex  = cev + (uint64_t)cps[x] * evl;
                if (doff[nd] + evl > dxsz) {
                    dxsz  = 2 * dxsz > doff[nd] + evl ? 2 * dxsz : doff[nd] + evl;
                    dx    = realloc(dx, (uint64_t)dxsz * sizeof(exp_t));
                    dp    = realloc(dp, (uint64_t)dxsz * sizeof(len_t));
                }
                len_t u   = doff[nd];
                dm[nd]    = 0;
                for (t = 1; t < evl; ++t) {
                    if (ex[t] > eb[t] && t != bht->ebl) {
                        dx[u]   = ex[t];
                        dp[u]   = t;
                        dm[nd]  |= (uint64_t)1 << (t & 63);
                        u++;
                    }
                }
                doff[nd+1]  = u;
                dsdm[nd]    = hd[x].sdm;
                nd++;
                if (p[x].deg >= 0) {
                    srt[ns++] = x;
                }
            }
            b0  = b1;
        }
        /* the remaining pairs come first, by increasing older element: the
         * selection of the pairs sorts them by their lcms */
        for (l = 0, ns = 0; l < nf; ++l) {
            if (p[l].deg >= 0) {
                p[ns++] = p[l];
            }
        }
        nkp[k] = ns;
        pk[k]  = (spair_t *)malloc(((uint64_t)ns + 1) * sizeof(spair_t));
        memcpy(pk[k], p, (uint64_t)ns * sizeof(spair_t));
    }
    free(pf);
    free(e);
    free(ev);
    free(hd);
    free(srt);
    free(dsdm);
    free(dm);
    free(doff);
    free(dx);
    free(dp);
    free(cps);
    free(hslot);
    free(hstamp);
    free(cnt);
    }
    free(onlk);
    free(onhk);
    free(clo);
    free(chi);

    /* Gebauer-Moeller: check old pairs, see
     * remove_pairs_by_new_elements() */
    spair_t *ps = psl->p;
    /* the complements of the divmasks of the old pairs' lcms side by side:
     * the scan over the old pairs for each new element reads them first
     * and not the hash table at each lcm */
    sdm_t *pnm  = (sdm_t *)malloc((unsigned long)(pl + 1) * sizeof(sdm_t));
#pragma omp parallel for num_threads(nthrds) private(i) \
        schedule(static, 4096)
    for (i = 0; i < pl; ++i) {
        pnm[i]  = ~pair_lcm_sdm(ps + i, bs, bht);
    }
    remove_pairs_by_new_elements(ps, pnm, pl, NULL, 0, npivs, bl, mby,
            nby, vm, bs, bht, st);
    free(pnm);

    /* in the Boolean ring each new element f also gets the pairs with the
     * field equations x^2 + x of the variables x of its lead monomial,
     * their lcm is x times the lead monomial of f; they come after the
     * other new pairs of f, so the criteria for the pairs of the earlier
     * new elements below apply to them, too */
    uint64_t nfp  = 0;
    if (st->boolean) {
        for (k = 0; k < npivs; ++k) {
            if (bs->red[bl+k] == 0) {
                nfp += total_degree(bht->ev[nch[k]], bht);
            }
        }
    }
    /* remove the useless new pairs, soff[k] is the number of remaining
     * pairs of the first k new elements */
    uint64_t *soff  = (uint64_t *)malloc((uint64_t)(npivs+1) * sizeof(uint64_t));
    uint64_t nrem   = 0;
    for (k = 0; k < npivs; ++k) {
        nrem  += nkp[k];
    }
    spair_t *pq     = (spair_t *)malloc((nrem + nfp) * sizeof(spair_t));
    /* the lcms of the remaining pairs are inserted in bht, where the order
     * is graded they are made where a pair is selected: most pairs are
     * removed by later elements before */
    const int defer = st->nev == 0;
    while (bht->esz - bht->eld < (defer ? 0 : nrem) + nfp) {
        enlarge_hash_table(bht);
    }
    j = 0;
    soff[0] = 0;
    for (k = 0; k < npivs; ++k) {
        for (i = 0; i < nkp[k]; ++i) {
            if (pk[k][i].deg >= 0) {
                pq[j] = pk[k][i];
                /* insert the lcm of the remaining new pair */
                pq[j].lcm = defer ? 0 : get_lcm(bs->hm[pq[j].gen1][OFFSET],
                        bs->hm[pq[j].gen2][OFFSET], bht, bht);
                j++;
            }
        }
        if (st->boolean && bs->red[bl+k] == 0) {
            j += field_pairs(pq + j, bl+k, bs, bht, st);
        }
        soff[k+1] = j;
    }
    for (k = 0; k < npivs; ++k) {
        free(pk[k]);
    }
    free(pk);
    spair_t *pp = pq;

    /* Gebauer-Moeller: the old pair check of the later new elements for
     * the pairs of the earlier ones, the lcms are compared as above */
    sdm_t *qnm  = (sdm_t *)malloc((unsigned long)(soff[npivs] + 1) * sizeof(sdm_t));
#pragma omp parallel for num_threads(nthrds) private(j) \
        schedule(static, 4096)
    for (j = 0; j < soff[npivs]; ++j) {
        qnm[j]  = ~pair_lcm_sdm(pp + j, bs, bht);
    }
    remove_pairs_by_new_elements(pp, qnm, soff[npivs], soff, 1, npivs, bl,
            mby, nby, vm, bs, bht, st);
    free(qnm);

    /* remove useless pairs from pairset, old ones first, then the new
     * ones in the order of the new elements */
    check_enlarge_pairset(psl, (len_t)soff[npivs]);
    ps  = psl->p;
    j = 0;
    for (i = 0; i < pl; ++i) {
        if (ps[i].deg >= 0) {
            ps[j++] = ps[i];
        }
    }
    for (uint64_t m = 0; m < soff[npivs]; ++m) {
        if (pp[m].deg >= 0) {
            ps[j++] = pp[m];
        }
    }
    psl->ld = j;

    /* mark redundant elements in basis */
    for (i = 0; i < lml; ++i) {
        if (mby[lmps[i]] > 0 && mby[lmps[i]] <= npivs && bs->red[lmps[i]] == 0) {
            bs->red[lmps[i]] = 1;
        }
    }
    for (k = 0; k < npivs; ++k) {
        if (nby[k] > 0 && nby[k] <= npivs) {
            bs->red[bl+k] = 1;
        }
    }

    /* the pairs with redundant elements count as removed */
    st->num_gb_crit +=  pl + (uint64_t)npivs * bl
        + (uint64_t)npivs * (npivs - 1) / 2 + nfp - psl->ld;

    bs->ld += npivs;

    free(nch);
    free(ndeg);
    free(marks);
    free(soff);
    free(mby);
    free(nby);
    free(pp);
    free(cand);
    free(cvm);
    free(cmby);
    free(nkp);
    free(csdm);
    free(ctd);
    free(cev);
    free(cev8);
}

static void update_lm(
        bs_t *bs,
        const ht_t * const bht,
        md_t *st
        )
{
    len_t i, j, k, l;

    const bl_t * const lmps = bs->lmps;

    j = bs->lo;
nextj:
    for (; j < bs->ld; ++j) {
        k = 0;
        for (l = bs->lo; l < j; ++l) {
            if (bs->red[l]) {
                continue;
            }
            if (check_monomial_division(bs->hm[j][OFFSET], bs->hm[l][OFFSET], bht)) {
                bs->red[j]  = 1;
                st->num_redundant++;
                j++;
                goto nextj;
            }
        }
        for (i = 0; i < bs->lml; ++i) {
            if (bs->red[lmps[i]] == 0
                    && check_monomial_division(bs->hm[lmps[i]][OFFSET], bs->hm[j][OFFSET], bht)) {
                bs->red[lmps[i]]  = 1;
                st->num_redundant++;
            }
        }
        const sdm_t *lms  = bs->lm;
        for (i = 0; i < bs->lml; ++i) {
            if (bs->red[lmps[i]] == 0) {
                bs->lm[k]   = lms[i];
                bs->lmps[k] = lmps[i];
                k++;
            }
        }
        bs->lml = k;
        k = bs->lml;
        if (bs->red[j] == 0) {
            bs->lm[k]   = bht->hd[bs->hm[j][OFFSET]].sdm;
            bs->lmps[k] = j;
            k++;
        }
        bs->lml = k;
    }
    bs->lo  = bs->ld;

    st->num_redundant_old = st->num_redundant;
}

static void update_basis_f4(
        ps_t *ps,
        bs_t *bs,
        ht_t *bht,
        md_t *st,
        const len_t npivs
        )
{
    len_t i;


    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* the pairset is enlarged by the number of the remaining new pairs
     * in insert_and_update_spairs() */
    insert_and_update_spairs(ps, bs, bht, st, npivs);

    const bl_t lml          = bs->lml;
    const bl_t * const lmps = bs->lmps;

    len_t k = 0;

    /* Check new elements on redundancy:
     * Only elements coming from the same matrix are possible leading
     * monomial divisors, thus we only check down to bs->lo */
/* #pragma omp parallel for num_threads(st->nthrds)
    for (int l = bs->lo; l < bs->ld; ++l) {
        hm_t lm  = bs->hm[l][OFFSET];
        deg_t dd = bs->hm[l][DEG] - bht->hd[lm].deg;
        for (int m = bs->lo; m < l; ++m) {
            if (check_monomial_division(lm, bs->hm[m][OFFSET], bht) == 1
                && dd >= (bs->hm[m][DEG] - bht->hd[bs->hm[m][OFFSET]].deg)) {
                bs->red[l]  =   1;
                st->num_redundant++;
                break;
            }
        }
    } */
    if (st->mo == 0 && st->num_redundant_old < st->num_redundant) {
        const sdm_t *lms  = bs->lm;
        for (i = 0; i < lml; ++i) {
            if (bs->red[lmps[i]] == 0) {
                bs->lm[k]   = lms[i];
                bs->lmps[k] = lmps[i];
                k++;
            }
        }
        bs->lml = k;
    }
    k = bs->lml;
    for (i = bs->lo; i < bs->ld; ++i) {
        if (bs->red[i] == 0) {
            bs->lm[k]   = bht->hd[bs->hm[i][OFFSET]].sdm;
            bs->lmps[k] = i;
            k++;
        }
    }
    bs->lml = k;
    bs->lo  = bs->ld;

    st->num_redundant_old = st->num_redundant;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->update_ctime  +=  ct1 - ct0;
    st->update_rtime  +=  rt1 - rt0;
}

/* lead coefficient of the i-th basis element over the integers */
static inline mpz_t *zz_lc(
        const bs_t * const bs,
        const bl_t i
        )
{
    return &(bs->cf_qq[bs->hm[i][COEFFS]][0]);
}

/* 1 if the lead term of the basis element a divides the one of b over the
 * integers, i.e. lead monomial and lead coefficient */
static inline int zz_lt_divides(
        const bs_t * const bs,
        const bl_t a,
        const bl_t b,
        const ht_t * const ht
        )
{
    return check_monomial_division(bs->hm[b][OFFSET], bs->hm[a][OFFSET], ht)
        && mpz_divisible_p(*zz_lc(bs, b), *zz_lc(bs, a)) != 0;
}

/* total degree of the lcm of the lead monomials of the basis elements a
 * and b */
static inline deg_t zz_lcm_degree(
        const bs_t * const bs,
        const bl_t a,
        const bl_t b,
        const ht_t * const ht
        )
{
    const exp_t * const ea = ht->ev[bs->hm[a][OFFSET]];
    const exp_t * const eb = ht->ev[bs->hm[b][OFFSET]];
    return total_degree(ea, ht) + total_degree(eb, ht) - gcd_degree(ea, eb, ht);
}

/* candidate for a new pair (i, n) in update_basis_zz */
typedef struct {
    bl_t i;
    deg_t deg;  /* total degree of the lcm of the lead monomials */
    int prod;   /* 1 if removed by the product criterion */
    int gcd;    /* 1 if its G-polynomial is needed */
} zz_cand_t;

/* Update of the pairs and the basis for strong Groebner bases over the
 * integers. A pair (f, g) stands for its S- and its G-polynomial: both
 * multiplied elements become rows of the same matrix and the linear
 * algebra over the integers computes both. The new elements are added one
 * after the other, with lead terms a * m, criteria:
 * - the G-polynomial is not needed if one lead coefficient divides the
 *   other one, the S-polynomial not if the lead monomials and the lead
 *   coefficients are coprime (product criterion); a pair is only removed
 *   if neither is needed,
 * - the criterion of Gebauer and Moeller for the new pairs, see below,
 * - chain criterion: the new element h removes the pair (f, g) if lm(h)
 *   divides L = lcm(lm(f), lm(g)), c = lc(h) divides a = lc(f) (or lc(g),
 *   symmetrically) and both lcm(lm(f), lm(h)) and lcm(lm(g), lm(h)) differ
 *   from L. With b = lc(g), u * a + v * b = gcd(a, b), the S-polynomials
 *   S(., .)_L at L, multiples of the ones at the lcms, and the
 *   G-polynomial G(h, g)_L at L,
 *     S(f, g) = lcm(a, b)/a * S(f, h)_L + k * S(h, g)_L,
 *     G(f, g) = u * S(f, h)_L + gcd(a, b)/gcd(c, b) * G(h, g)_L
 *               + k' * S(h, g)_L
 *   for integers k, k': as c divides a, f' = L/lm(f) * f is
 *   S(f, h)_L + a/c * h', and the combinations of h' and g' with lead
 *   coefficient zero are the multiples of S(h, g)_L. The pairs (f, h) and
 *   (h, g) have smaller lcms,
 * - an element is redundant if the lead term of a new element divides its
 *   lead term, including the coefficient. If n makes f redundant, the
 *   same holds for an old pair (f, g) with lcm(lm(g), lm(n)) = L != lm(f):
 *   (f, n) has the smaller lcm lm(f) and (g, n) the same lcm L. Then (g, n)
 *   must be reduced in a matrix or handled by the product criterion or
 *   the matrix of n, without the old pairs; the criterion of Gebauer and
 *   Moeller may rely on (f, g),
 * - pairs handled by the matrix of a new element n: its rows generate a
 *   lattice M which the linear algebra keeps and whose elements reduce to
 *   zero by its pivots, n is one of them. Let m = lm(n). If the matrix has
 *   the row m/lm(f) * f of an element f, the S- and the G-polynomial of
 *   (f, n) are in M, the pair is not needed. Otherwise, for an old element
 *   f with lm(f) | m, let r be an element with a row m/lm(r) * r =: r' in
 *   the matrix, lc(r) | lc(f) =: a and lcm(lm(f), lm(r)) a proper divisor
 *   of m. With b = lc(n), L = lcm(a, b), L' = lcm(lc(r), b) and the
 *   S-polynomial S(f, r) at m, a multiple of the one at the lcm,
 *     S(f, n) = L/a * S(f, r) + L/L' * S(r, n),
 *     G(f, n) = u * S(f, r) + (u * a/lc(r) * r' + v * n),
 *   with u * a + v * b = gcd(a, b), the last summand is in M. The pair
 *   (r, n) is handled by the matrix, (f, r) has a lower degree, so it was
 *   reduced or removed in an earlier round, independently of n. */
static void update_basis_zz(
        ps_t *psl,
        bs_t *bs,
        ht_t *bht,
        md_t *st,
        const len_t npivs
        )
{
    len_t i, k;
    uint64_t j;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    len_t np  = bs->ld * npivs;
    for (i = 1; i < npivs; ++i) {
        np  = np + i;
    }
    check_enlarge_pairset(psl, np);

    mpz_t g;
    mpz_init(g);
    spair_t *ps = psl->p;
    /* candidates for the new pairs of one element and the remaining ones,
     * with the exponents and short divisor masks of their lcms */
    const len_t evl = bht->evl;
    const len_t ebl = bht->ebl;
    const len_t mx  = bs->ld + npivs;
    zz_cand_t *cd   = (zz_cand_t *)malloc((uint64_t)mx * sizeof(zz_cand_t));
    exp_t *eb       = (exp_t *)malloc((uint64_t)evl * sizeof(exp_t));
    exp_t *kx       = (exp_t *)malloc((uint64_t)mx * evl * sizeof(exp_t));
    len_t *kv       = (len_t *)malloc((uint64_t)mx * evl * sizeof(len_t));
    len_t *koff     = (len_t *)malloc((uint64_t)(mx+1) * sizeof(len_t));
    uint64_t *km    = (uint64_t *)malloc((uint64_t)mx * sizeof(uint64_t));
    sdm_t *ksdm     = (sdm_t *)malloc((uint64_t)mx * sizeof(sdm_t));
    bl_t *kc        = (bl_t *)malloc((uint64_t)mx * sizeof(bl_t));
    zz_cand_t *cs   = (zz_cand_t *)malloc((uint64_t)mx * sizeof(zz_cand_t));
    len_t *cnt      = NULL;
    len_t scnt      = 0;
    /* variable masks of the lead monomials and if the lead coefficients
     * are +-1 */
    uint64_t *vm    = (uint64_t *)malloc((uint64_t)mx * sizeof(uint64_t));
    int8_t *un      = (int8_t *)malloc((uint64_t)mx * sizeof(int8_t));
    for (i = 0; i < mx; ++i) {
        vm[i] = variable_mask(bht->ev[bs->hm[i][OFFSET]], bht);
        un[i] = mpz_cmpabs_ui(*zz_lc(bs, i), 1) == 0;
    }
    /* rw[i] = n+1 if a row of the matrix of the new element n is a
     * multiple of i with the lead monomial of n */
    bl_t *rw = st->zz_roff != NULL
        ? (bl_t *)calloc((uint64_t)mx, sizeof(bl_t)) : NULL;
    /* hn[i] = n+1 if the pair (i, n) of the new element n is kept or
     * handled by the product criterion or the matrix of n, rn[i] = n+1 if
     * n makes i redundant */
    bl_t *hn = (bl_t *)calloc((uint64_t)mx, sizeof(bl_t));
    bl_t *rn = (bl_t *)calloc((uint64_t)mx, sizeof(bl_t));
    len_t l;
    for (k = 0; k < npivs; ++k) {
        const bl_t n    = bs->ld;
        const hm_t lmn  = bs->hm[n][OFFSET];
        const deg_t dn  = bs->hm[n][DEG];
        mpz_t * const an = zz_lc(bs, n);
        bs->mltdeg  = bs->mltdeg > dn ? bs->mltdeg : dn;
        bs->ld++;
        if (rw != NULL) {
            for (l = st->zz_roff[k]; l < st->zz_roff[k+1]; ++l) {
                rw[st->zz_rbi[l]] = n + 1;
            }
        }

        /* chain criterion for the old pairs */
        const len_t pl = psl->ld;
        for (j = 0; j < pl; ++j) {
            const bl_t g1 = ps[j].gen1;
            const bl_t g2 = ps[j].gen2;
            if (ps[j].deg < 0
                    || !check_monomial_division(ps[j].lcm, lmn, bht)) {
                continue;
            }
            if (mpz_divisible_p(*zz_lc(bs, g1), *an) == 0
                    && mpz_divisible_p(*zz_lc(bs, g2), *an) == 0) {
                continue;
            }
            const deg_t ld = bht->hd[ps[j].lcm].deg;
            if (zz_lcm_degree(bs, g1, n, bht) != ld
                    && zz_lcm_degree(bs, g2, n, bht) != ld) {
                ps[j].deg = -1;
                st->num_gb_crit++;
            }
        }

        /* new pairs, removed by the criterion of Gebauer and Moeller:
         * (i, n) is not needed if the lcm of a remaining pair (j, n)
         * divides its lcm, the first one of the pairs with equal lcms
         * remains, and lc(j) divides gcd(lc(i), lc(n)). Then the lead term
         * of j divides the ones of the S- and the G-polynomial of (i, n),
         * which are combinations of the S-polynomials of (i, j) and (j, n)
         * and a multiple of j with integer coefficients. As over fields
         * the pairs removed by the product criterion take part in this. */
        /* a copy, inserting lcms may move the exponents in the hash table */
        memcpy(eb, bht->ev[lmn], (uint64_t)evl * sizeof(exp_t));
        const sdm_t bsdm = bht->hd[lmn].sdm;
        len_t nc = 0;
        for (i = 0; i < n; ++i) {
            if (bs->red[i] != 0) {
                continue;
            }
            /* a lead coefficient +-1 divides the other one and is coprime
             * to it */
            mpz_t * const ai = zz_lc(bs, i);
            const int unit  = un[i] != 0 || un[n] != 0;
            const int gneed = unit == 0
                && mpz_divisible_p(*ai, *an) == 0
                && mpz_divisible_p(*an, *ai) == 0;
            const exp_t * const ea = bht->ev[bs->hm[i][OFFSET]];
            const deg_t gd = gcd_degree(ea, eb, bht);
            int sneed = gd != 0;
            if (sneed == 0 && unit == 0) {
                mpz_gcd(g, *ai, *an);
                sneed = mpz_cmp_ui(g, 1) != 0;
            }
            cd[nc].i    = i;
            cd[nc].deg  = total_degree(ea, bht) + total_degree(eb, bht) - gd;
            cd[nc].prod = gneed == 0 && sneed == 0;
            /* pairs handled by the matrix of n, see above, they take
             * part in the criterion of Gebauer and Moeller as the ones
             * removed by the product criterion */
            if (cd[nc].prod == 0 && rw != NULL && rw[i] == n + 1) {
                cd[nc].prod = 1;
            }
            if (cd[nc].prod == 0 && rw != NULL && i < bs->lo
                    && cd[nc].deg == total_degree(eb, bht)) {
                len_t q;
                for (q = st->zz_roff[k]; q < st->zz_roff[k+1]; ++q) {
                    const bl_t r = st->zz_rbi[q];
                    if (mpz_divisible_p(*ai, *zz_lc(bs, r)) == 0) {
                        continue;
                    }
                    const exp_t * const er = bht->ev[bs->hm[r][OFFSET]];
                    len_t v;
                    for (v = 1; v < evl; ++v) {
                        if (v != ebl && (ea[v] > er[v] ? ea[v] : er[v]) < eb[v]) {
                            break;
                        }
                    }
                    if (v < evl) {
                        break;
                    }
                }
                cd[nc].prod = q < st->zz_roff[k+1];
            }
            cd[nc].gcd  = gneed;
            nc++;
        }
        /* sort the candidates by increasing degree of the lcm, the ones
         * removed by the product criterion first, then by increasing i:
         * counting sort by the key 2 * degree + 1 - prod */
        deg_t dmax = 0;
        for (l = 0; l < nc; ++l) {
            dmax = cd[l].deg > dmax ? cd[l].deg : dmax;
        }
        const len_t nkey = 2 * (len_t)dmax + 2;
        if (nkey + 1 > scnt) {
            scnt = nkey + 1;
            cnt  = realloc(cnt, (uint64_t)scnt * sizeof(len_t));
        }
        memset(cnt, 0, (uint64_t)(nkey + 1) * sizeof(len_t));
        for (l = 0; l < nc; ++l) {
            cnt[2 * cd[l].deg + 1 - cd[l].prod + 1]++;
        }
        for (l = 0; l < nkey; ++l) {
            cnt[l+1] += cnt[l];
        }
        for (l = 0; l < nc; ++l) {
            cs[cnt[2 * cd[l].deg + 1 - cd[l].prod]++] = cd[l];
        }
        memcpy(cd, cs, (uint64_t)nc * sizeof(zz_cand_t));
        /* the lcm of a remaining pair (j, n) divides the one of (i, n) iff
         * the exponents of i are at least the ones of j in the variables
         * where the exponent of j is larger than the one of n, these are
         * stored in kx and kv in the range given by koff, the mask of
         * these variables in km */
        len_t nk = 0;
        koff[0]  = 0;
        for (l = 0; l < nc; ++l) {
            const bl_t ci = cd[l].i;
            const exp_t * const ea = bht->ev[bs->hm[ci][OFFSET]];
            const sdm_t sx  = bht->hd[bs->hm[ci][OFFSET]].sdm | bsdm;
            const uint64_t nvx = ~vm[ci];
            len_t t;
            for (t = 0; t < nk; ++t) {
                if ((km[t] & nvx) != 0 || (ksdm[t] & ~sx) != 0) {
                    continue;
                }
                len_t u;
                for (u = koff[t]; u < koff[t+1]; ++u) {
                    if (ea[kv[u]] < kx[u]) {
                        break;
                    }
                }
                if (u < koff[t+1]) {
                    continue;
                }
                if (un[kc[t]] != 0) {
                    break;
                }
                mpz_t * const aj = zz_lc(bs, kc[t]);
                mpz_gcd(g, *zz_lc(bs, ci), *an);
                if (mpz_divisible_p(g, *aj) != 0) {
                    break;
                }
            }
            if (t < nk) {
                st->num_gb_crit++;
                continue;
            }
            len_t u  = koff[nk];
            km[nk]   = 0;
            for (len_t v = 1; v < evl; ++v) {
                if (ea[v] > eb[v] && v != ebl) {
                    kx[u] = ea[v];
                    kv[u] = v;
                    km[nk] |= (uint64_t)1 << (v & 63);
                    u++;
                }
            }
            koff[nk+1] = u;
            ksdm[nk]   = sx;
            kc[nk]     = ci;
            nk++;
            hn[ci] = n + 1;
            if (cd[l].prod != 0) {
                st->num_gb_crit++;
                continue;
            }
            if (bht->esz - bht->eld <= 1) {
                enlarge_hash_table(bht);
            }
            spair_t *p = ps + psl->ld;
            p->lcm  = get_lcm(bs->hm[ci][OFFSET], lmn, bht, bht);
            p->gen1 = ci;
            p->gen2 = n;
            p->type = cd[l].gcd != 0 ? GCD_PAIR : S_PAIR;
            if (st->nev == 0) {
                p->deg = bht->hd[p->lcm].deg;
            } else {
                const deg_t ld    = bht->hd[p->lcm].deg;
                const deg_t deg1  = ld - bht->hd[bs->hm[ci][OFFSET]].deg
                    + bs->hm[ci][DEG];
                const deg_t deg2  = ld - bht->hd[lmn].deg + dn;
                p->deg = deg1 > deg2 ? deg1 : deg2;
            }
            psl->ld++;
        }

        /* older elements made redundant by the new one */
        len_t nrd = 0;
        for (i = 0; i < n; ++i) {
            if (bs->red[i] == 0 && zz_lt_divides(bs, n, i, bht)) {
                bs->red[i] = 1;
                rn[i] = n + 1;
                nrd++;
                st->num_redundant++;
            }
        }
        /* and their old pairs (f, g) with lcm(lm(g), lm(n)) = L */
        for (j = 0; nrd > 0 && j < pl; ++j) {
            if (ps[j].deg < 0) {
                continue;
            }
            bl_t f  = ps[j].gen1;
            bl_t g2 = ps[j].gen2;
            if (rn[f] != n + 1) {
                f  = ps[j].gen2;
                g2 = ps[j].gen1;
                if (rn[f] != n + 1) {
                    continue;
                }
            }
            if (hn[g2] != n + 1) {
                continue;
            }
            const deg_t ld = bht->hd[ps[j].lcm].deg;
            if (bht->hd[bs->hm[f][OFFSET]].deg < ld
                    && zz_lcm_degree(bs, g2, n, bht) == ld) {
                ps[j].deg = -1;
                st->num_gb_crit++;
            }
        }
    }
    free(hn);
    free(rn);
    /* the rows belong to this matrix only */
    free(rw);
    free(st->zz_roff);
    free(st->zz_rbi);
    st->zz_roff = NULL;
    st->zz_rbi  = NULL;
    mpz_clear(g);
    free(cd);
    free(eb);
    free(kx);
    free(kv);
    free(koff);
    free(km);
    free(ksdm);
    free(kc);
    free(vm);
    free(un);
    free(cs);
    free(cnt);

    /* remove useless pairs */
    j = 0;
    for (i = 0; i < psl->ld; ++i) {
        if (ps[i].deg >= 0) {
            ps[j++] = ps[i];
        }
    }
    psl->ld = j;

    /* non-redundant lead monomials */
    k = 0;
    for (i = 0; i < bs->ld; ++i) {
        if (bs->red[i] == 0) {
            bs->lm[k]   = bht->hd[bs->hm[i][OFFSET]].sdm;
            bs->lmps[k] = i;
            k++;
        }
    }
    bs->lml = k;
    bs->lo  = bs->ld;
    st->num_redundant_old = st->num_redundant;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->update_ctime  +=  ct1 - ct0;
    st->update_rtime  +=  rt1 - rt0;
}

static int32_t update(
        bs_t *bs,
        md_t *md
        )
{
        if (md->zz != 0) {
            update_basis_zz(md->ps, bs, bs->ht, md, md->np);
        } else {
            update_basis_f4(md->ps, bs, bs->ht, md, md->np);
        }
        if (bs->constant) {
            return 1;
        } else {
            return md->ps->ld == 0;
        }
}

/* not needed right now, maybe in a later iteration of sba implementations */
#if 0
static void update_basis_sba_schreyer(
        ps_t *ps,
        bs_t *bs,
        ht_t *bht,
        ht_t *uht,
        md_t *st,
        const len_t npivs
        )
{
    len_t i;

    /* timings */
    double ct0, ct1, rt0, rt1;
    ct0 = cputime();
    rt0 = realtime();

    /* compute number of new pairs we need to handle at most */
    len_t np  = bs->ld * npivs;
    for (i = 1; i < npivs; ++i) {
        np  = np + i;
    }
    check_enlarge_pairset(ps, np);

    for (i = 0; i < npivs; ++i) {
        insert_and_update_spairs(ps, bs, bht, uht, st);
    }

    const bl_t lml          = bs->lml;
    const bl_t * const lmps = bs->lmps;

    len_t k = 0;
    if (st->mo == 0 && st->num_redundant_old < st->num_redundant) {
        const sdm_t *lms  = bs->lm;
        for (i = 0; i < lml; ++i) {
            if (bs->red[lmps[i]] == 0) {
                bs->lm[k]   = lms[i];
                bs->lmps[k] = lmps[i];
                k++;
            }
        }
        bs->lml = k;
    }
    k = bs->lml;
    for (i = bs->lo; i < bs->ld; ++i) {
        if (bs->red[i] == 0) {
            bs->lm[k]   = bht->hd[bs->hm[i][OFFSET]].sdm;
            j>lmps[k] = i;
            k++;
        }
    }
    bs->lml = k;
    bs->lo  = bs->ld;

    st->num_redundant_old = st->num_redundant;

    /* timings */
    ct1 = cputime();
    rt1 = realtime();
    st->update_ctime  +=  ct1 - ct0;
    st->update_rtime  +=  rt1 - rt0;
}
#endif
