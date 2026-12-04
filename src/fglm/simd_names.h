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

/* The external functions of fglm (fglm_core.c), which get the suffix of the variant in
 * the variants compiled for runtime dispatch, see
 * ../msolve/simd_dispatch.h. A function which is missing here is defined
 * by several variants: the link of the library then fails. */

#define MSOLVE_SIMD_PASTE2(f, s) f##_##s
#define MSOLVE_SIMD_PASTE(f, s) MSOLVE_SIMD_PASTE2(f, s)
#define MSOLVE_SIMD_NAME(f) MSOLVE_SIMD_PASTE(f, MSOLVE_SIMD_VARIANT)
#define _mod_mat_addmul_transpose_op MSOLVE_SIMD_NAME(_mod_mat_addmul_transpose_op)
#define _nmod32_vec_dot2_split_avx2 MSOLVE_SIMD_NAME(_nmod32_vec_dot2_split_avx2)
#define _nmod32_vec_dot2_split_avx512 MSOLVE_SIMD_NAME(_nmod32_vec_dot2_split_avx512)
#define _nmod32_vec_dot3_split_avx2 MSOLVE_SIMD_NAME(_nmod32_vec_dot3_split_avx2)
#define _nmod32_vec_dot3_split_avx512 MSOLVE_SIMD_NAME(_nmod32_vec_dot3_split_avx512)
#define _nmod32_vec_dot_split_avx2 MSOLVE_SIMD_NAME(_nmod32_vec_dot_split_avx2)
#define _nmod32_vec_dot_split_avx512 MSOLVE_SIMD_NAME(_nmod32_vec_dot_split_avx512)
#define display_fglm_param MSOLVE_SIMD_NAME(display_fglm_param)
#define display_fglm_param_maple MSOLVE_SIMD_NAME(display_fglm_param_maple)
#define display_nmod_poly MSOLVE_SIMD_NAME(display_nmod_poly)
#define nmod_berlekamp_massey_add_point_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_add_point_modif)
#define nmod_berlekamp_massey_add_points_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_add_points_modif)
#define nmod_berlekamp_massey_add_zeros_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_add_zeros_modif)
#define nmod_berlekamp_massey_clear_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_clear_modif)
#define nmod_berlekamp_massey_init_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_init_modif)
#define nmod_berlekamp_massey_print_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_print_modif)
#define nmod_berlekamp_massey_reduce_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_reduce_modif)
#define nmod_berlekamp_massey_set_prime_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_set_prime_modif)
#define nmod_berlekamp_massey_start_over_modif MSOLVE_SIMD_NAME(nmod_berlekamp_massey_start_over_modif)
#define nmod_em_gcd MSOLVE_SIMD_NAME(nmod_em_gcd)
#define nmod_em_gcd_preinstantiated MSOLVE_SIMD_NAME(nmod_em_gcd_preinstantiated)
#define nmod_fglm_compute_apply_trace_data MSOLVE_SIMD_NAME(nmod_fglm_compute_apply_trace_data)
#define nmod_fglm_compute_trace_data MSOLVE_SIMD_NAME(nmod_fglm_compute_trace_data)
#define nmod_fglm_guess_colon MSOLVE_SIMD_NAME(nmod_fglm_guess_colon)
#define nmod_fglm_shape MSOLVE_SIMD_NAME(nmod_fglm_shape)
#define print_fglm_data MSOLVE_SIMD_NAME(print_fglm_data)
