lib_LTLIBRARIES 		= libneogb.la
libneogb_la_SOURCES = libneogb.h gb.c
libneogb_ladir			=	$(includedir)/msolve/neogb
libneogb_la_HEADERS	=libneogb.h basis.h data.h engine.h f4.h sba.h hash.h \
					 io.h modular.h nf.h f4sat.h sort_r.h meta_data.h \
					 tools.h update.h
libneogb_la_LDFLAGS	= -version-info $(LT_VERSION)
libneogb_la_CFLAGS	= $(BRANCH_ALIGN_FLAGS) $(OPENMP_CFLAGS) -Wall -Wextra -Wno-unused-parameter -Wno-sign-compare
libneogb_la_LIBADD	=

# runtime dispatch, see ../msolve/simd_dispatch.h: gb.c also compiled
# (gb_simd.c) for the feature levels selected by configure
# (--enable-simd-dispatch)
noinst_LTLIBRARIES	=
if SIMD_DISPATCH_V3
noinst_LTLIBRARIES	+= libneogb_v3.la
libneogb_v3_la_SOURCES	= gb_simd.c
libneogb_v3_la_CPPFLAGS	= -DMSOLVE_SIMD_VARIANT=v3
libneogb_v3_la_CFLAGS	= $(libneogb_la_CFLAGS) $(SIMD_V3_CFLAGS)
libneogb_la_LIBADD	+= libneogb_v3.la
endif
if SIMD_DISPATCH_V4
noinst_LTLIBRARIES	+= libneogb_v4.la
libneogb_v4_la_SOURCES	= gb_simd.c
libneogb_v4_la_CPPFLAGS	= -DMSOLVE_SIMD_VARIANT=v4
libneogb_v4_la_CFLAGS	= $(libneogb_la_CFLAGS) $(SIMD_V4_CFLAGS)
libneogb_la_LIBADD	+= libneogb_v4.la
endif
if SIMD_DISPATCH_V4IFMA
noinst_LTLIBRARIES	+= libneogb_v4ifma.la
libneogb_v4ifma_la_SOURCES	= gb_simd.c
libneogb_v4ifma_la_CPPFLAGS	= -DMSOLVE_SIMD_VARIANT=v4ifma
libneogb_v4ifma_la_CFLAGS	= $(libneogb_la_CFLAGS) $(SIMD_V4IFMA_CFLAGS)
libneogb_la_LIBADD	+= libneogb_v4ifma.la
endif

EXTRA_DIST	=	simd_names.h \
								basis.h \
								gmp_u64.h \
								data.h \
								engine.h \
								f4.h \
								sba.h \
								hash.h \
								io.h \
								modular.h \
								nf.h \
								f4sat.h \
								sort_r.h \
								meta_data.h \
								tools.h \
								update.h \
								basis.c \
								convert.c \
								data.c \
								engine.c \
								f4.c \
								multi.c \
								sigf4.c \
								f4sat.c \
								gf2_ext.c \
								sba.c \
								hash.c \
								io.c \
								la_ff_16.c \
								la_ff_32.c \
								la_ff_64.c \
								la_ff_8.c \
								la_ff_common.c \
								la_ff_small_prime.c \
								la_gf2_ext.c \
								la_gf2.c \
								la_qq.c \
								la_zz.c \
								modular.c \
								nf.c \
								order.c \
								meta_data.c \
								symbol.c \
								tools.c \
								update.c
