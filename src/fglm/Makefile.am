noinst_LTLIBRARIES 	= libfglm.la
libfglm_la_SOURCES 	= fglm_core.c
libfglm_ladir				=	$(includedir)/msolve/fglm
libfglm_la_HEADERS	= fglm.h
libfglm_la_CFLAGS		= $(BRANCH_ALIGN_FLAGS) $(OPENMP_CFLAGS) -Wall -Wextra
libfglm_la_LIBADD	=

# runtime dispatch, see ../msolve/simd_dispatch.h: fglm_core.c also
# compiled (fglm_simd.c) for the feature levels selected by configure
# (--enable-simd-dispatch)
if SIMD_DISPATCH_V3
noinst_LTLIBRARIES	+= libfglm_v3.la
libfglm_v3_la_SOURCES	= fglm_simd.c
libfglm_v3_la_CPPFLAGS	= -DMSOLVE_SIMD_VARIANT=v3
libfglm_v3_la_CFLAGS	= $(libfglm_la_CFLAGS) $(SIMD_V3_CFLAGS)
libfglm_la_LIBADD	+= libfglm_v3.la
endif
if SIMD_DISPATCH_V4
noinst_LTLIBRARIES	+= libfglm_v4.la
libfglm_v4_la_SOURCES	= fglm_simd.c
libfglm_v4_la_CPPFLAGS	= -DMSOLVE_SIMD_VARIANT=v4
libfglm_v4_la_CFLAGS	= $(libfglm_la_CFLAGS) $(SIMD_V4_CFLAGS)
libfglm_la_LIBADD	+= libfglm_v4.la
endif

EXTRA_DIST	=	simd_names.h \
								fglm.h \
                libfglm.h \
					aligned_alloc.h \
								berlekamp_massey.c \
								data_fglm.c \
								fglm_core.c \
								matrix-mult.c \
								linalg-fglm.c \
								fglm_classic.c
