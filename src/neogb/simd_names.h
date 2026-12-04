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

/* The external functions of neogb (gb.c), which get the suffix of the variant in
 * the variants compiled for runtime dispatch, see
 * ../msolve/simd_dispatch.h. A function which is missing here is defined
 * by several variants: the link of the library then fails. */

#define MSOLVE_SIMD_PASTE2(f, s) f##_##s
#define MSOLVE_SIMD_PASTE(f, s) MSOLVE_SIMD_PASTE2(f, s)
#define MSOLVE_SIMD_NAME(f) MSOLVE_SIMD_PASTE(f, MSOLVE_SIMD_VARIANT)

#define add_syzygy_schreyer MSOLVE_SIMD_NAME(add_syzygy_schreyer)
#define allocate_meta_data MSOLVE_SIMD_NAME(allocate_meta_data)
#define application_linear_algebra MSOLVE_SIMD_NAME(application_linear_algebra)
#define calculate_divmask MSOLVE_SIMD_NAME(calculate_divmask)
#define check_and_set_meta_data MSOLVE_SIMD_NAME(check_and_set_meta_data)
#define check_and_set_meta_data_trace MSOLVE_SIMD_NAME(check_and_set_meta_data_trace)
#define check_enlarge_basis MSOLVE_SIMD_NAME(check_enlarge_basis)
#define check_ff_bits MSOLVE_SIMD_NAME(check_ff_bits)
#define copy_basis_mod_p MSOLVE_SIMD_NAME(copy_basis_mod_p)
#define copy_hash_table MSOLVE_SIMD_NAME(copy_hash_table)
#define copy_meta_data MSOLVE_SIMD_NAME(copy_meta_data)
#define core_f4 MSOLVE_SIMD_NAME(core_f4)
#define core_f4_multi MSOLVE_SIMD_NAME(core_f4_multi)
#define core_f4_multi_read_only MSOLVE_SIMD_NAME(core_f4_multi_read_only)
#define core_f4sat MSOLVE_SIMD_NAME(core_f4sat)
#define core_gba MSOLVE_SIMD_NAME(core_gba)
#define core_nf MSOLVE_SIMD_NAME(core_nf)
#define core_sba_schreyer MSOLVE_SIMD_NAME(core_sba_schreyer)
#define cputime MSOLVE_SIMD_NAME(cputime)
#define exact_linear_algebra MSOLVE_SIMD_NAME(exact_linear_algebra)
#define export_f4 MSOLVE_SIMD_NAME(export_f4)
#define export_f4_64 MSOLVE_SIMD_NAME(export_f4_64)
#define export_nf MSOLVE_SIMD_NAME(export_nf)
#define export_results_from_f4 MSOLVE_SIMD_NAME(export_results_from_f4)
#define export_results_from_gba MSOLVE_SIMD_NAME(export_results_from_gba)
#define f4_trace_application_phase MSOLVE_SIMD_NAME(f4_trace_application_phase)
#define f4_trace_julia MSOLVE_SIMD_NAME(f4_trace_julia)
#define f4_trace_learning_phase MSOLVE_SIMD_NAME(f4_trace_learning_phase)
#define f4sat_trace_application_phase MSOLVE_SIMD_NAME(f4sat_trace_application_phase)
#define f4sat_trace_application_test_phase MSOLVE_SIMD_NAME(f4sat_trace_application_test_phase)
#define f4sat_trace_learning_phase_1 MSOLVE_SIMD_NAME(f4sat_trace_learning_phase_1)
#define f4sat_trace_learning_phase_2 MSOLVE_SIMD_NAME(f4sat_trace_learning_phase_2)
#define free_basis MSOLVE_SIMD_NAME(free_basis)
#define free_basis_and_only_local_hash_table_data MSOLVE_SIMD_NAME(free_basis_and_only_local_hash_table_data)
#define free_basis_without_hash_table MSOLVE_SIMD_NAME(free_basis_without_hash_table)
#define free_elim_drl_data MSOLVE_SIMD_NAME(free_elim_drl_data)
#define free_f4_julia_result_data MSOLVE_SIMD_NAME(free_f4_julia_result_data)
#define free_hash_table MSOLVE_SIMD_NAME(free_hash_table)
#define free_lucky_primes MSOLVE_SIMD_NAME(free_lucky_primes)
#define free_meta_data MSOLVE_SIMD_NAME(free_meta_data)
#define free_pairset MSOLVE_SIMD_NAME(free_pairset)
#define free_shared_hash_data MSOLVE_SIMD_NAME(free_shared_hash_data)
#define free_trace MSOLVE_SIMD_NAME(free_trace)
#define free_trace_cache MSOLVE_SIMD_NAME(free_trace_cache)
#define full_free_hash_table MSOLVE_SIMD_NAME(full_free_hash_table)
#define gba_trace_application_phase MSOLVE_SIMD_NAME(gba_trace_application_phase)
#define gba_trace_learning_phase MSOLVE_SIMD_NAME(gba_trace_learning_phase)
#define get_and_print_final_statistics MSOLVE_SIMD_NAME(get_and_print_final_statistics)
#define get_normal_form_matrix MSOLVE_SIMD_NAME(get_normal_form_matrix)
#define hcm_cmp MSOLVE_SIMD_NAME(hcm_cmp)
#define import_input_data MSOLVE_SIMD_NAME(import_input_data)
#define initial_gens_cmp MSOLVE_SIMD_NAME(initial_gens_cmp)
#define initial_input_cmp MSOLVE_SIMD_NAME(initial_input_cmp)
#define initialize_basis MSOLVE_SIMD_NAME(initialize_basis)
#define initialize_basis_hash_table MSOLVE_SIMD_NAME(initialize_basis_hash_table)
#define initialize_gba_input_data MSOLVE_SIMD_NAME(initialize_gba_input_data)
#define initialize_gba_input_data_zz MSOLVE_SIMD_NAME(initialize_gba_input_data_zz)
#define initialize_pairset MSOLVE_SIMD_NAME(initialize_pairset)
#define initialize_secondary_hash_table MSOLVE_SIMD_NAME(initialize_secondary_hash_table)
#define initialize_trace MSOLVE_SIMD_NAME(initialize_trace)
#define interreduce_matrix_rows MSOLVE_SIMD_NAME(interreduce_matrix_rows)
#define linear_algebra MSOLVE_SIMD_NAME(linear_algebra)
#define make_lead_coefficients_positive MSOLVE_SIMD_NAME(make_lead_coefficients_positive)
#define modular_f4 MSOLVE_SIMD_NAME(modular_f4)
#define monomial_cmp MSOLVE_SIMD_NAME(monomial_cmp)
#define normalize_initial_basis MSOLVE_SIMD_NAME(normalize_initial_basis)
#define print_initial_statistics MSOLVE_SIMD_NAME(print_initial_statistics)
#define print_round_information_footer MSOLVE_SIMD_NAME(print_round_information_footer)
#define print_round_information_header MSOLVE_SIMD_NAME(print_round_information_header)
#define print_round_timings MSOLVE_SIMD_NAME(print_round_timings)
#define print_sat_nf_round_timings MSOLVE_SIMD_NAME(print_sat_nf_round_timings)
#define print_sat_round_timings MSOLVE_SIMD_NAME(print_sat_round_timings)
#define print_tracer_statistics MSOLVE_SIMD_NAME(print_tracer_statistics)
#define realtime MSOLVE_SIMD_NAME(realtime)
#define reduce_basis_no_hash_table_switching MSOLVE_SIMD_NAME(reduce_basis_no_hash_table_switching)
#define reduce_dense_row_by_all_pivots_ff_32 MSOLVE_SIMD_NAME(reduce_dense_row_by_all_pivots_ff_32)
#define reduce_dense_row_by_dense_new_pivots_ff_32 MSOLVE_SIMD_NAME(reduce_dense_row_by_dense_new_pivots_ff_32)
#define reduce_dense_row_by_known_pivots_sparse_ff_32 MSOLVE_SIMD_NAME(reduce_dense_row_by_known_pivots_sparse_ff_32)
#define remove_content_of_initial_basis MSOLVE_SIMD_NAME(remove_content_of_initial_basis)
#define reset_hash_table_indices MSOLVE_SIMD_NAME(reset_hash_table_indices)
#define return_zero MSOLVE_SIMD_NAME(return_zero)
#define sba_linear_algebra MSOLVE_SIMD_NAME(sba_linear_algebra)
#define sba_reduce_dense_row_by_known_pivots_sparse_ff_32 MSOLVE_SIMD_NAME(sba_reduce_dense_row_by_known_pivots_sparse_ff_32)
#define set_ff_bits MSOLVE_SIMD_NAME(set_ff_bits)
#define set_function_pointers MSOLVE_SIMD_NAME(set_function_pointers)
#define sig_record_banded MSOLVE_SIMD_NAME(sig_record_banded)
#define sig_record_lead_terms MSOLVE_SIMD_NAME(sig_record_lead_terms)
#define sort_terms_ff_16 MSOLVE_SIMD_NAME(sort_terms_ff_16)
#define sort_terms_ff_32 MSOLVE_SIMD_NAME(sort_terms_ff_32)
#define sort_terms_ff_64 MSOLVE_SIMD_NAME(sort_terms_ff_64)
#define sort_terms_ff_8 MSOLVE_SIMD_NAME(sort_terms_ff_8)
#define sort_terms_qq MSOLVE_SIMD_NAME(sort_terms_qq)
#define spair_cmp MSOLVE_SIMD_NAME(spair_cmp)
#define trace_linear_algebra MSOLVE_SIMD_NAME(trace_linear_algebra)
#define trace_reduce_dense_row_by_known_pivots_sparse_ff_32 MSOLVE_SIMD_NAME(trace_reduce_dense_row_by_known_pivots_sparse_ff_32)
#define validate_input_data MSOLVE_SIMD_NAME(validate_input_data)
#define validate_input_data_64 MSOLVE_SIMD_NAME(validate_input_data_64)
