AUTOMAKE_OPTIONS = color-tests
SUBDIRS = src/usolve src/fglm src/neogb src/msolve

AM_CFLAGS	= $(BRANCH_ALIGN_FLAGS) $(OPENMP_CFLAGS)
LDADD 		= src/neogb/libneogb.la src/fglm/libfglm.la src/usolve/libusolve.la

bin_PROGRAMS	= msolve
msolve_SOURCES 	= src/msolve/main.c

ctests          = \
			  neogb_io \
			  neogb_f4_52_bit \
			  neogb_shoup_64 \
			  neogb_gf2_ext \
			  neogb_gf2 \
			  neogb_zz \
			  fglm_build_matrixn_radical-shape-31 \
			  fglm_build_matrixn_nonradical-shape-31 \
			  fglm_build_matrixn_nonradical-radicalshape-31 \
			  line_endings_support \
			  hensel_lifting

if REQUIRE_OPENMP
ctests += openmp_threads
endif

# julia_param and julia_zz are not tests by themselves, they are run by
# diff_julia-param.sh and diff_julia-zz.sh
check_PROGRAMS  = $(ctests) julia_param julia_zz

openmp_threads_SOURCES = test/openmp_threads.c
openmp_threads_LDADD =

checkdiff       = \
			  test/diff/diff_boolean-elim10.sh \
			  test/diff/diff_boolean-random12.sh \
			  test/diff/diff_boolean-zeros-random12.sh \
			  test/diff/diff_boolean-zeros-lex-random12.sh \
			  test/diff/diff_bug-2nd-prime-bad.sh \
			  test/diff/diff_bug-68.sh \
			  test/diff/diff_bug-empty-tracer.sh \
			  test/diff/diff_bug-prob-sparse-dense-la.sh \
			  test/diff/diff_bug-sparse-dense-la-qq.sh \
			  test/diff/diff_cp-d3-n4-p2.sh \
			  test/diff/diff_cyclic5-16.sh \
			  test/diff/diff_cyclic5-31.sh \
			  test/diff/diff_cyclic5-qq.sh \
			  test/diff/diff_cyclic5-qq-options.sh \
			  test/diff/diff_cyclic5-qq-wide.sh \
			  test/diff/diff_kat7-qq-wide.sh \
			  test/diff/diff_gb-lifting-qq.sh \
			  test/diff/diff_trace-cache-compressed-qq.sh \
			  test/diff/diff_multi-primes-qq.sh \
			  test/diff/diff_multi-primes-support-qq.sh \
			  test/diff/diff_multi-primes-elim-qq.sh \
			  test/diff/diff_threads-qq.sh \
			  test/diff/diff_guided-learning-qq.sh \
			  test/diff/diff_zero-coefficients-p7.sh \
			  test/diff/diff_zero-generator-last-p31.sh \
			  test/diff/diff_zero-coefficients-syntax-p7.sh \
			  test/diff/diff_cyclic7-qq-truncate.sh \
			  test/diff/diff_katsura4-zz.sh \
			  test/diff/diff_quadrics3-zz.sh \
			  test/diff/diff_binomial7-zz.sh \
			  test/diff/diff_cyclic5-zz.sh \
			  test/diff/diff_eco10-31.sh \
			  test/diff/diff_eco6-16.sh \
			  test/diff/diff_eco6-31.sh \
			  test/diff/diff_eco6-qq.sh \
			  test/diff/diff_elim-31.sh \
			  test/diff/diff_elim-full-qq.sh \
			  test/diff/diff_elim-qq.sh \
			  test/diff/diff_elim-drl-31.sh \
			  test/diff/diff_elim-drl-qq.sh \
			  test/diff/diff_empty-elim-qq.sh \
			  test/diff/diff_f4sat-31.sh \
			  test/diff/diff_f4sat-byone-31.sh \
			  test/diff/diff_f4sat-field-char.sh \
			  test/diff/diff_f4sat-is-saturated-check.sh \
			  test/diff/diff_f4sat-zero-input.sh \
			  test/diff/diff_f4sat-constant-input.sh \
			  test/diff/diff_fekete-valdes-n5-qq.sh \
			  test/diff/diff_groebner-g2.sh \
			  test/diff/diff_hankel-degenerate-16.sh \
			  test/diff/diff_sum-squares-system.sh \
			  test/diff/diff_henrion5-qq.sh \
			  test/diff/diff_input-overflow-a-16.sh \
			  test/diff/diff_input-overflow-b-16.sh \
			  test/diff/diff_issue-230.sh \
			  test/diff/diff_issue-230-squared.sh \
			  test/diff/diff_issue-310-bivariate.sh \
			  test/diff/diff_julia-param.sh \
			  test/diff/diff_julia-zz.sh \
			  test/diff/diff_kat6-31.sh \
			  test/diff/diff_kat6-32.sh \
			  test/diff/diff_kat6-52.sh \
			  test/diff/diff_kat6-gf16.sh \
			  test/diff/diff_kat6-gf256.sh \
			  test/diff/diff_kat6sq-qq.sh \
			  test/diff/diff_kat7-30.sh \
			  test/diff/diff_kat7-qq.sh \
			  test/diff/diff_kat8-qq-truncate.sh \
			  test/diff/diff_kat8-qq-trapped-1st-prime.sh \
			  test/diff/diff_kat8-qq-trapped-L.sh \
			  test/diff/diff_lexgb-longchain-31.sh \
			  test/diff/diff_lexgb-lowerset-31.sh \
			  test/diff/diff_lexgb-lowerset-qq.sh \
			  test/diff/diff_lexgb-nonradical-31.sh \
			  test/diff/diff_lexgb-nonradical-qq.sh \
			  test/diff/diff_lexgb-nonshape-31.sh \
			  test/diff/diff_lexgb-nonshape-qq.sh \
			  test/diff/diff_lexgb-shape-31.sh \
			  test/diff/diff_lexgb-shape-qq.sh \
			  test/diff/diff_lifting-single-point.sh \
			  test/diff/diff_line-endings.sh \
			  test/diff/diff_linear0-qq.sh \
			  test/diff/diff_linear1-qq.sh \
			  test/diff/diff_linear2-qq.sh \
			  test/diff/diff_maxbitsize-bug.sh \
			  test/diff/diff_mq-2-1.sh \
			  test/diff/diff_multy-16.sh \
			  test/diff/diff_multy-31.sh \
			  test/diff/diff_multy-qq.sh \
			  test/diff/diff_nf-16.sh \
			  test/diff/diff_nf-31.sh \
			  test/diff/diff_nf-8.sh \
			  test/diff/diff_nf-lm-bug.sh \
			  test/diff/diff_nonradical-radicalshape-no-square-31.sh \
			  test/diff/diff_nonradical-radicalshape-no-square-qq.sh \
			  test/diff/diff_nonradical-radicalshape-qq.sh \
			  test/diff/diff_nonradical-shape-31.sh \
			  test/diff/diff_nonradical-shape-qq.sh \
			  test/diff/diff_one-16.sh \
			  test/diff/diff_one-31.sh \
			  test/diff/diff_one-8.sh \
			  test/diff/diff_one-qq.sh \
			  test/diff/diff_param-prime-limit.sh \
			  test/diff/diff_quadratic-nonradical-qq.sh \
			  test/diff/diff_radical-shape-31.sh \
			  test/diff/diff_radical-shape-qq.sh \
			  test/diff/diff_random6-gf256-int.sh \
			  test/diff/diff_random8-gf2.sh \
			  test/diff/diff_gf2-final-reduction.sh \
			  test/diff/diff_realroot1.sh \
			  test/diff/diff_realroot-extraction-exact-root.sh \
			  test/diff/diff_reals-close-components.sh \
			  test/diff/diff_reals-dim0-chgvar.sh \
			  test/diff/diff_reals-dim0-extract.sh \
			  test/diff/diff_reals-dim0.sh \
			  test/diff/diff_reals-dim0-swapvar.sh \
			  test/diff/diff_reals-exact-left-end.sh \
			  test/diff/diff_reals-zero-equal.sh \
			  test/diff/diff_test-lifting2.sh \
			  test/diff/diff_univariate-assign-left.sh \
			  test/diff/diff_univariate-cubic-close-roots.sh \
			  test/diff/diff_univariate-gcd.sh \
			  test/diff/diff_univariate-middle-root.sh \
			  test/diff/diff_univariate-sgn.sh \
			  test/diff/diff_univariate-wilkinson-both-signs.sh

# dist_check_DATA         = test/input_files
neogb_io_SOURCES 	= test/neogb/io/validate_input_data.c
neogb_f4_52_bit_SOURCES = test/neogb/f4/f4_52_bit.c
neogb_shoup_64_SOURCES = test/neogb/f4/shoup_64.c
neogb_gf2_ext_SOURCES 	= test/neogb/la/gf2_ext.c
neogb_gf2_SOURCES 	= test/neogb/la/gf2.c
neogb_zz_SOURCES 	= test/neogb/la/zz.c
fglm_build_matrixn_radical_shape_31_SOURCES = test/fglm/build_matrixn_radical-shape-31.c
fglm_build_matrixn_nonradical_shape_31_SOURCES = test/fglm/build_matrixn_nonradical-shape-31.c
fglm_build_matrixn_nonradical_radicalshape_31_SOURCES = test/fglm/build_matrixn_nonradical-radicalshape-31.c
line_endings_support_SOURCES = test/msolve/line_endings_support.c
hensel_lifting_SOURCES = test/msolve/hensel_lifting.c
julia_param_SOURCES = test/msolve/julia_param.c
julia_zz_SOURCES = test/msolve/julia_zz.c

TESTS = $(ctests) $(checkdiff)

pkgconfigdir = $(libdir)/pkgconfig
pkgconfig_DATA = msolve.pc
