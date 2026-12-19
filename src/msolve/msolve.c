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
 * Vincent Neiger
 * Mohab Safey El Din */

#include "msolve.h"
#include "streams.h"
#include <flint/arb.h>
#include <flint/arb_fmpz_poly.h>

/* duplicate.c, linear.c, lifting.c and lifting-gb.c are included below as a
 * single translation unit and some of them call into functions defined
 * further down that list (lifting.c uses linear.c's *_linear_forms helpers,
 * lifting-gb.c uses lifting.c's *_rrec_data and duplicate.c's
 * duplicate_data_mthread_gbtrace). Forward-declaring them here makes the
 * #include order below cosmetic instead of load-bearing, so a formatter (or
 * anyone) resorting those lines can no longer break the build. */
static inline void duplicate_data_mthread_gbtrace(int nthreads,
                                                   bs_t *bs,
                                                   md_t *st,
                                                   int32_t *num_gb,
                                                   int32_t **leadmons_ori,
                                                   int32_t **leadmons_current,
                                                   trace_t **btrace);
static inline int lifted_nvars(const md_t *st);

static inline mpz_t *allocate_crt_linear_forms(int nlins, int nv,
                                                uint32_t **lineqs_ptr);
static inline mpz_t *allocate_mpq_linear_forms(int nlins, int nv);
static inline void crt_linear_forms_clear(mpz_t *crt_linear_forms, int nlins,
                                          int nv);
static inline void mpq_linear_forms_clear(mpz_t *mpq_linear_forms, int nlins,
                                          int nv);
static inline mpz_t *mpz_linear_forms_allocate(int nlins, int nv);
static inline void mpz_linear_forms_clear(mpz_t *mpz_linear_forms, int nlins,
                                          int nv);

void initialize_rrec_data(rrec_data_t recdata);
void free_rrec_data(rrec_data_t recdata);

#include "duplicate.c"
#include "linear.c"
#include "lifting.c"
#include "lifting-gb-sig.c"
#include "lifting-gb.c"
#include "separating.c"
#include "splitting.c"
#include "relations.c"
#include "univariate.c"
#include "hensel.c"
#include "boolean-zeros.c"
#include "lifting-lexgb.c"
#include "streams.h"

/* internal values of print_gb for option -x (lex Gb by FGLM):
 * 3, leading ideal only
 * 4, full basis;
 * 5, full basis in the default output format (default call over prime
 *    fields of characteristic < 2^15) */
#define PRINT_LEX_DEFAULT 5
#define PRINT_LEX_GB(pg) ((pg) >= 3 && (pg) <= PRINT_LEX_DEFAULT)

#ifndef MAX
#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#endif
#ifndef MIN
#define MIN(x, y) ((x) > (y) ? (y) : (x))
#endif
#define LOG2(X)                                                                \
  ((unsigned)(8 * sizeof(unsigned long long) - __builtin_clzll((X)) - 1))
#define ilog2_mpz(a) mpz_sizeinbase(a, 2)

static void mpz_upoly_init(mpz_upoly_t poly, deg_t alloc) {
  mpz_t *tmp = NULL;
  if (alloc > 0) {
    tmp = (mpz_t *)(malloc(alloc * sizeof(mpz_t)));
    if (tmp == NULL) {
      fprintf(ERRSTREAM, "Unable to allocate in mpz_upoly_init\n");
      exit(1);
    }
    for (deg_t i = 0; i < alloc; i++) {
      mpz_init(tmp[i]);
      mpz_set_si(tmp[i], 0);
    }
  }
  poly->coeffs = tmp;
  poly->alloc = alloc;
  poly->length = -1;
}

static void mpz_upoly_init2(mpz_upoly_t poly, deg_t alloc, bits_t nbits) {
  mpz_t *tmp = NULL;
  if (alloc > 0) {
    tmp = (mpz_t *)(malloc(alloc * sizeof(mpz_t)));
    if (tmp == NULL) {
      fprintf(ERRSTREAM, "Unable to allocate in mpz_upoly_init\n");
      exit(1);
    }
    for (deg_t i = 0; i < alloc; i++) {
      mpz_init2(tmp[i], nbits);
      mpz_set_si(tmp[i], 0);
    }
  }
  poly->coeffs = tmp;
  poly->alloc = alloc;
  poly->length = -1;
}

void mpz_upoly_clear(mpz_upoly_t pol) {

  for (long i = 0; i < pol->alloc; i++) {
    mpz_clear(pol->coeffs[i]);
  }
  free(pol->coeffs);
}

static inline void mpz_upoly_out_str(FILE *file, mpz_upoly_t pol) {
  fprintf(file, "[");
  if (pol->length > 0) {
    fprintf(file, "%d, ", pol->length - 1); // degree
    fprintf(file, "[");
    for (long i = 0; i < pol->length - 1; i++) {
      mpz_out_str_10(file, pol->coeffs[i]);
      fprintf(file, ", ");
    }
    mpz_out_str_10(file, pol->coeffs[pol->length - 1]);
    fprintf(file, "]");
  } else {
    fprintf(file, "-1, [0]");
  }
  fprintf(file, "]");
}

void mpz_param_init(mpz_param_t param) {
  param->nvars = 0;
  param->nsols = 0;
  mpz_upoly_init(param->elim, 0);
  mpz_upoly_init(param->denom, 0);
  param->coords = NULL;
  param->cfs = NULL;
}

void mpz_param_clear(mpz_param_t param) {
  mpz_upoly_clear(param->elim);
  mpz_upoly_clear(param->denom);
  if (param->coords != NULL) {
    for (long i = 0; i < param->nvars - 1; i++) {
      mpz_upoly_clear(param->coords[i]);
      mpz_clear(param->cfs[i]);
    }
  }
  free(param->coords);
  free(param->cfs);
  param->nvars = 0;
  param->nsols = 0;
}

static inline void mpz_param_out_str(FILE *file, const data_gens_ff_t *gens,
                                     const long dquot, mpz_param_t param,
                                     param_t *mod_param) {
  fprintf(file, "[");
  fprintf(file, "%" PRId64 ", \n", gens->field_char); /* field charac */
  fprintf(file, "%d, \n", param->nvars);     // nvars
  fprintf(file, "%ld, \n", dquot);           // dim quotient
  /* Print all variables:
   * 1. may include new variable from added linear form,
   * 2. variables may have a different order than in the.
   *    input system
   * Both of the above points are due to genericity handling. */
  fprintf(file, "[");
  for (int i = 0; i < param->nvars - 1; ++i) {
    fprintf(file, "'%s', ", gens->vnames[i]);
  }
  fprintf(file, "'%s'],\n", gens->vnames[param->nvars - 1]);

  fprintf(file, "[");
  if (gens->rand_linear) {
    int32_t sum = 0;
    if (gens->field_char == 0) {
      for (int i = 0; i < param->nvars; i++) {
        sum += abs(gens->random_linear_form[i]) * param->nvars - 1;
      }
    }
    for (int i = 0; i < param->nvars - 1; i++) {
      fprintf(file, "%d", gens->random_linear_form[i]);
      if (gens->field_char == 0) {
        fprintf(file, "/%d", sum);
      }
      fprintf(file, ",");
    }
    fprintf(file, "%d", gens->random_linear_form[param->nvars - 1]);
    if (gens->field_char == 0) {
      fprintf(file, "/%d", sum);
    }
  } else {
    if (gens->linear_form_base_coef > 0 && gens->sep_form != NULL) {
      for (int i = 0; i < param->nvars - 1; ++i) {
        fprintf(file, "%d,", gens->sep_form[i]);
      }
      fprintf(file, "%d", (int32_t)(1));
    } else if (gens->linear_form_base_coef > 0) {
      const int32_t bcf = gens->linear_form_base_coef;
      for (int i = 0; i < param->nvars - 1; ++i) {
        fprintf(file, "%d,", (int32_t)(pow(i + 1, bcf - 1)));
      }
      fprintf(file, "%d", (int32_t)(1));
    } else {
      for (int i = 0; i < param->nvars - 1; ++i) {
        fprintf(file, "%d, ", (int32_t)(0));
      }
      fprintf(file, "%d", (int32_t)(1));
    }
  }
  fprintf(file, "],\n");
  fprintf(file, "[1,\n["); /*at the moment, a single param is returned */
  if (gens->field_char) {
    display_nmod_poly(file, mod_param->elim);
  } else {
    mpz_upoly_out_str(file, param->elim); // elim. poly
  }
  fprintf(file, ",\n");
  if (gens->field_char) {
    display_nmod_poly(file, mod_param->denom);
  } else {
    mpz_upoly_out_str(file, param->denom); // denom. poly
  }
  fprintf(file, ",\n");
  fprintf(file, "[\n");
  if (gens->field_char) { /* positive characteristic */
    if (mod_param->coords != NULL) {
      for (int i = 0; i < mod_param->nvars - 1; i++) {
        fprintf(file, "[");
        if (gens->field_char) {
          display_nmod_poly(file, mod_param->coords[i]);
        }
        if (i == mod_param->nvars - 2) {
          fprintf(file, "]\n");
        } else {
          fprintf(file, "],\n");
        }
      }
    }
  } else {
    if (param->coords != NULL) {
      for (int i = 0; i < param->nvars - 1; i++) {
        fprintf(file, "[");
        mpz_upoly_out_str(file, param->coords[i]); // param. polys
        fprintf(file, ",\n");
        mpz_out_str_10(file, param->cfs[i]);
        if (i == param->nvars - 2) {
          fprintf(file, "]\n");
        } else {
          fprintf(file, "],\n");
        }
      }
    }
  }
  /* fprintf(file, "]"); */
  fprintf(file, "]");
  fprintf(file, "]]");
}

static inline void mpz_param_out_str_maple(FILE *file,
                                           const data_gens_ff_t *gens,
                                           const long dquot, mpz_param_t param,
                                           param_t *mod_param) {
  mpz_param_out_str(file, gens, dquot, param, mod_param);
  fprintf(file, "]");
}

/* number of variables for comparing exponent vectors in
 * make_input_boolean() */
static int32_t boolean_nvars = 0;

static int boolean_exps_cmp(const void *a, const void *b)
{
  const int32_t *ea = *((const int32_t **)a);
  const int32_t *eb = *((const int32_t **)b);
  for (int32_t i = 0; i < boolean_nvars; ++i) {
    if (ea[i] != eb[i]) {
      return ea[i] < eb[i] ? -1 : 1;
    }
  }
  return ea < eb ? -1 : (ea > eb);
}

/* Boolean ring over GF(2): makes the input polynomials squarefree using
 * x^2 = x for all variables x, terms that become equal cancel in pairs
 * and polynomials that vanish are removed. Over GF(2) all coefficients
 * read are 1. */
static void make_input_boolean(data_gens_ff_t *gens)
{
  const int32_t nv  = gens->nvars;
  int64_t i, j, k, pos = 0, npos = 0;
  int32_t ng = 0;

  boolean_nvars = nv;
  for (i = 0; i < (int64_t)gens->nterms * nv; ++i) {
    gens->exps[i] = gens->exps[i] != 0;
  }
  for (i = 0; i < gens->ngens; ++i) {
    const int32_t len = gens->lens[i];
    int32_t **t = (int32_t **)malloc((uint64_t)len * sizeof(int32_t *));
    for (j = 0; j < len; ++j) {
      t[j] = gens->exps + (pos + j) * nv;
    }
    qsort(t, (size_t)len, sizeof(int32_t *), boolean_exps_cmp);
    /* the remaining terms, first in a temporary array since they may
     * overlap with the terms not handled yet */
    int32_t *e  = (int32_t *)malloc((uint64_t)len * nv * sizeof(int32_t));
    int32_t nl  = 0;
    for (j = 0; j < len; j = k) {
      for (k = j+1; k < len
          && memcmp(t[j], t[k], (uint64_t)nv * sizeof(int32_t)) == 0; ++k) {
      }
      if ((k - j) % 2 == 1) {
        memcpy(e + (int64_t)nl * nv, t[j], (uint64_t)nv * sizeof(int32_t));
        nl++;
      }
    }
    if (nl > 0) {
      memcpy(gens->exps + npos * nv, e, (uint64_t)nl * nv * sizeof(int32_t));
      for (j = 0; j < nl; ++j) {
        gens->cfs[npos + j] = 1;
      }
      gens->lens[ng++] = nl;
      npos += nl;
    }
    pos += len;
    free(e);
    free(t);
  }
  gens->ngens   = ng;
  gens->nterms  = npos;
}

data_gens_ff_t *allocate_data_gens() {
  data_gens_ff_t *gens = (data_gens_ff_t *)(malloc(sizeof(data_gens_ff_t)));
  gens->lens = NULL;
  gens->exps = NULL;
  gens->cfs = NULL;
  gens->mpz_cfs = NULL;
  gens->cfs_64 = NULL;
  gens->random_linear_form = NULL;
  gens->sep_status = SEP_NONE;
  gens->sep_var = -1;
  gens->sep_form = NULL;
  gens->sep_matnterms = 0;
  gens->sep_matnterms_ori = 0;
  gens->sep_nsols = 0;
  gens->split_params.nb = 0;
  gens->split_params.params = NULL;
  gens->split_global = 1;
  gens->sep_search = 1;
  gens->sep_dense = 0;
  gens->split_mode = 0;
  gens->lifting = 0;
  gens->hensel_prec = 0;
  gens->hensel_cost_scale = 1.0;
  gens->hensel_memory = 0;
  gens->gb_prime_bits = 0;
  gens->gb_local_threads = 0;
  gens->boolean = 0;
  gens->boolean_zeros = 0;
  gens->zz = 0;
  gens->lex = 0;
  gens->lexgb_res = NULL;

  gens->elim = 0;
  gens->elim_drl = 2;
  gens->ngens_last_kept = 0;
  gens->elim_full_basis = 0;
  return gens;
}

void free_data_gens(data_gens_ff_t *gens) {
  /* gens->vnames may already be NULL if ownership of the variable names
   * was transferred to the caller (see msolve_julia /
   * export_julia_rational_parametrization, which sets gens->vnames =
   * NULL after handing the names off to Julia). */
  if (gens->vnames != NULL) {
    for (long i = 0; i < gens->nvars; i++) {
      free(gens->vnames[i]);
    }
    free(gens->vnames);
  }
  if (gens->field_char == 0) {
    for (long i = 0; i < 2 * gens->nterms; i++) {
      mpz_clear(*(gens->mpz_cfs[i]));
      free(gens->mpz_cfs[i]);
    }
  }
  free(gens->mpz_cfs);
  free(gens->lens);
  free(gens->cfs);
  free(gens->cfs_64);
  free(gens->exps);
  free(gens->random_linear_form);
  free(gens->sep_form);
  split_params_clear(&(gens->split_params));
  free(gens);
}

static inline void display_term(FILE *file, int64_t ind, data_gens_ff_t *gens,
                                int32_t **blen, int32_t *bcf, int32_t **bexp) {
  if (bcf[ind] != 0 && bcf[ind] != 1) {
    fprintf(file, "%d", bcf[ind]);
    display_monomial(file, gens, ind, bexp);
  } else {
    if (bcf[ind] == 1) {
      int32_t b = display_monomial_single(file, gens, ind, bexp);
      if (b == 0) {
        fprintf(file, "1");
      }
    }
  }
}

static inline void display_basis(FILE *file, int32_t *bld, int32_t **blen,
                                 int32_t **bexp, int32_t *bcf,
                                 data_gens_ff_t *gens) {
  int32_t npos = 0;
  for (int32_t i = 0; i < bld[0]; i++) {
    int32_t j, end = (*blen)[i];
    for (j = 0; j < end; j++) {
      display_term(file, npos + j, gens, blen, bcf, bexp);
      if (j < (*blen)[i] - 1) {
        fprintf(file, "+");
      }
    }
    //    display_term(file, npos+j, gens, blen, bcf, bexp);
    if (i < bld[0] - 1) {
      fprintf(file, ",\n");
    } else {
      fprintf(file, "\n");
    }
    npos += (*blen)[i];
  }
}

static inline void display_basis_maple(FILE *file, int32_t *bld, int32_t **blen,
                                       int32_t **bexp, int32_t *bcf,
                                       data_gens_ff_t *gens) {
  int32_t npos = 0;
  fprintf(file, "[");
  for (int32_t i = 0; i < bld[0]; i++) {
    int32_t j, end = (*blen)[i];
    for (j = 0; j < end; j++) {
      display_term(file, npos + j, gens, blen, bcf, bexp);
      if (j < (*blen)[i] - 1) {
        fprintf(file, "+");
      }
    }
    //    display_term(file, npos+j, gens, blen, bcf, bexp);
    if (i < bld[0] - 1) {
      fprintf(file, ",\n");
    } else {
      fprintf(file, "\n");
    }
    npos += (*blen)[i];
  }
  fprintf(file, "]:\n");
}

static inline void display_lead_monomials_from_gb(FILE *file, int32_t *bld,
                                                  int32_t **blen,
                                                  int32_t **bexp, int32_t *bcf,
                                                  data_gens_ff_t *gens) {
  int32_t npos = 0;
  for (int32_t i = 0; i < bld[0]; i++) {
    display_term(file, npos, gens, blen, bcf, bexp);
    if (i < bld[0] - 1) {
      fprintf(file, ",\n");
    } else {
      fprintf(file, "\n");
    }
    npos += (*blen)[i];
  }
}

static inline void display_monomials_from_array(FILE *file, long length,
                                                int32_t *bexp, const int nv,
                                                char **vnames) {
  fprintf(file, "[");
  for (long i = 0; i < length - 1; i++) {
    display_monomial_full(file, nv, vnames, i, bexp);
    fprintf(file, ", ");
  }
  display_monomial_full(file, nv, vnames, length - 1, bexp);
  fprintf(file, "]");
}

static inline void display_monomials_from_array_maple(FILE *file, long length,
                                                      int32_t *bexp,
                                                      const int nv,
                                                      char **vnames) {
  fprintf(file, "[");
  for (long i = 0; i < length - 1; i++) {
    display_monomial_full(file, nv, vnames, i, bexp);
    fprintf(file, ", ");
  }
  display_monomial_full(file, nv, vnames, length - 1, bexp);
  fprintf(file, "]:");
}

/* Used if staircase is not generic enough, before
 * we add a linear form with a new variable.
 *
 * Returns 1 if change of variable order is done,
 * 0 if all cyclic changes have already been checked
 * and we should go on to add a linear form with a
 * new variable. */
static int undo_variable_order_change(data_gens_ff_t *gens) {
  int32_t i, j;
  int64_t len;
  int32_t tmp;
  char *tmp_char = NULL;
  const int32_t cvo = gens->change_var_order;
  const int32_t nvars = gens->nvars;
  const int32_t ngens = gens->ngens;

  if (gens->linear_form_base_coef > 0) {
    return 0;
  }
  if (cvo > -1) {
    /* undo last variable change */
    tmp_char = gens->vnames[nvars - 1];
    gens->vnames[nvars - 1] = gens->vnames[cvo];
    gens->vnames[cvo] = tmp_char;
    len = 0;
    tmp = 0;
    for (i = 0; i < ngens; ++i) {
      for (j = 0; j < gens->lens[i]; ++j) {
        tmp = gens->exps[len + (int64_t)j * nvars + nvars - 1];
        gens->exps[len + (int64_t)j * nvars + nvars - 1] =
            gens->exps[len + (int64_t)j * nvars + cvo];
        gens->exps[len + (int64_t)j * nvars + cvo] = tmp;
      }
      len += (int64_t)gens->lens[i] * nvars;
    }
  }
  /* all cyclic changes already done, stop here, try to add
   * a linear form with additional variable afterwards */
  gens->change_var_order++;
  if (gens->change_var_order == nvars - 1) {
    return 0;
  } else {
    return 1;
  }
}
static int change_variable_order_in_input_system(data_gens_ff_t *gens,
                                                 int32_t info_level) {
  int32_t i, j;
  int64_t len;
  int32_t tmp;
  char *tmp_char = NULL;
  const int32_t cvo = gens->change_var_order;
  const int32_t nvars = gens->nvars;

  if (undo_variable_order_change(gens) == 0) {
    return 0;
  }
  /* do the current variable change */
  tmp_char = gens->vnames[nvars - 1];
  gens->vnames[nvars - 1] = gens->vnames[cvo + 1];
  gens->vnames[cvo + 1] = tmp_char;
  len = 0;
  tmp = 0;
  for (i = 0; i < gens->ngens; ++i) {
    for (j = 0; j < gens->lens[i]; ++j) {
      tmp = gens->exps[len + (int64_t)j * nvars + nvars - 1];
      gens->exps[len + (int64_t)j * nvars + nvars - 1] =
          gens->exps[len + (int64_t)j * nvars + cvo + 1];
      gens->exps[len + (int64_t)j * nvars + cvo + 1] = tmp;
    }
    len += (int64_t)gens->lens[i] * nvars;
  }
  if (info_level > 0) {
    fprintf(VERBSTREAM, "\nChanging variable order for possibly more generic staircase:\n");
    for (int i = 0; i < nvars - 1; i++) {
      fprintf(VERBSTREAM, "%s, ", gens->vnames[i]);
    }
    fprintf(VERBSTREAM, "%s\n", gens->vnames[nvars - 1]);
  }
  return 1;
}

/* The added linear form is the last generator; its terms are the
 * variables x_0, ..., x_{nvars-2} and then the extra variable, in this
 * order. compact_linear_form removes the terms with zero coefficient,
 * expand_linear_form restores all the terms (their coefficients are then
 * overwritten by the caller). The arrays keep their full size, and for
 * QQ the removed mpz_t are kept after the last term. */
static void compact_linear_form(data_gens_ff_t *gens) {
  const int32_t nvars = gens->nvars;
  int64_t len_old = 0;
  for (int32_t i = 0; i < gens->ngens - 1; ++i) {
    len_old += gens->lens[i];
  }
  int64_t w = len_old;
  for (int32_t t = 0; t < nvars; ++t) {
    const int64_t s = len_old + t;
    const int keep = (t == nvars - 1) ||
      (gens->field_char > 0 ? gens->cfs[s] != 0
       : mpz_sgn(*(gens->mpz_cfs[2 * s])) != 0);
    if (!keep) {
      continue;
    }
    if (w != s) {
      memcpy(gens->exps + w * nvars, gens->exps + s * nvars,
             (unsigned long)nvars * sizeof(int32_t));
      if (gens->field_char > 0) {
        gens->cfs[w] = gens->cfs[s];
      } else {
        for (int32_t k = 0; k < 2; ++k) {
          mpz_t *tmp = gens->mpz_cfs[2 * w + k];
          gens->mpz_cfs[2 * w + k] = gens->mpz_cfs[2 * s + k];
          gens->mpz_cfs[2 * s + k] = tmp;
        }
      }
    }
    w++;
  }
  gens->lens[gens->ngens - 1] = (int32_t)(w - len_old);
}

static void expand_linear_form(data_gens_ff_t *gens) {
  const int32_t nvars = gens->nvars;
  if (gens->linear_form_base_coef == 0 || gens->lens[gens->ngens - 1] == nvars) {
    return;
  }
  int64_t len_old = 0;
  for (int32_t i = 0; i < gens->ngens - 1; ++i) {
    len_old += gens->lens[i];
  }
  memset(gens->exps + len_old * nvars, 0,
         (unsigned long)nvars * nvars * sizeof(int32_t));
  for (int32_t t = 0; t < nvars; ++t) {
    gens->exps[(len_old + t) * nvars + t] = 1;
  }
  gens->lens[gens->ngens - 1] = nvars;
}

/* Used if staircase is not generic enough, after
 * we tried to change variable order.
 *
 * Returns 1 if addition of linear form is done,
 * 0 if an error occurs. */
static int add_linear_form_to_input_system(data_gens_ff_t *gens,
                                           int32_t info_level) {
  int64_t i, j;
  int32_t k;
  int32_t nvars_old, nvars_new;
  int64_t len_old = 0, len_new;
  free(gens->sep_form);
  gens->sep_form = NULL;
  expand_linear_form(gens);
  if (gens->linear_form_base_coef == 0) {
    nvars_old = gens->nvars;
    nvars_new = nvars_old + 1;
    for (i = 0; i < gens->ngens; ++i) {
      len_old += gens->lens[i];
    }
    len_new = len_old + nvars_new;
  } else {
    nvars_old = gens->nvars - 1;
    nvars_new = nvars_old + 1;
    for (i = 0; i < gens->ngens - 1; ++i) {
      len_old += gens->lens[i];
    }
    len_new = len_old + gens->lens[gens->ngens - 1];
  }
  /* for the first run we have to reinitialize gens data with the newly
   * added variable, then we add the linear form at the end. */
  if (gens->linear_form_base_coef == 0) {
    char *extra_var = (char *)malloc(2 * sizeof(char));
    strcpy(extra_var, "A");
    gens->nvars++;
    gens->ngens++;
    gens->lens =
        realloc(gens->lens, (unsigned long)gens->ngens * sizeof(int32_t));
    gens->lens[gens->ngens - 1] = (int32_t)nvars_new;
    /* add new dummy variable (only need for correct freeing of vnames at
     * the end */
    gens->vnames =
        realloc(gens->vnames, (unsigned long)gens->nvars * sizeof(char *));
    gens->vnames[gens->nvars - 1] = extra_var;
    int32_t *old_exps = gens->exps;
    gens->exps =
        (int32_t *)calloc((unsigned long)len_new * nvars_new, sizeof(int32_t));
    i = 0;
    j = 0;
    while (i < (len_old * nvars_old)) {
      memcpy(gens->exps + j, old_exps + i,
             (unsigned long)nvars_old * sizeof(int32_t));
      i += nvars_old;
      j += nvars_new;
    }
    free(old_exps);
    /* add linear form exponents */
    while (j < (len_new * nvars_new)) {
      gens->exps[j] = 1;
      j += nvars_new + 1;
    }
    /* allocate memory for coefficients of linear form */
    if (gens->field_char > 0) {
      gens->cfs = realloc(gens->cfs, (unsigned long)len_new * sizeof(int32_t));
    } else {
      gens->mpz_cfs = realloc(gens->mpz_cfs,
                              (unsigned long)2 * len_new * (sizeof(mpz_t *)));
      gens->nterms += nvars_new;
      for (i = 2 * len_old; i < 2 * len_new; i += 2) {
        gens->mpz_cfs[i] = (mpz_t *)malloc(sizeof(mpz_t));
        mpz_init(*(gens->mpz_cfs[i]));
        /* set denominators 1 for all coefficients */
        mpz_set_ui(*(gens->mpz_cfs[i]), 1);
        gens->mpz_cfs[i + 1] = (mpz_t *)malloc(sizeof(mpz_t));
        mpz_init(*(gens->mpz_cfs[i + 1]));
        /* set denominators 1 for all coefficients */
        mpz_set_ui(*(gens->mpz_cfs[i + 1]), 1);
      }
    }
  }
  gens->linear_form_base_coef++;
  const int32_t bcf = gens->linear_form_base_coef;
  k = 1;
  if (info_level > 0) {
    fprintf(VERBSTREAM, "\nAdding a linear form with an extra variable ");
    fprintf(VERBSTREAM, "(lowest w.r.t. monomial order)\n");
    fprintf(VERBSTREAM, "[coefficients of linear form are k^%d for k looping over variable "
           "index 1...n]\n",
           bcf - 1);
  }
  if (gens->field_char > 0) {
    for (i = len_old; i < len_new - 1; ++i) {
      gens->cfs[i] = ((int32_t)(pow(k, bcf - 1)) % gens->field_char);
      k++;
    }
    gens->cfs[len_new - 1] = 1;
    k++;
  } else {
    for (i = 2 * len_old; i < 2 * len_new; i += 2) {
      mpz_set_ui(*(gens->mpz_cfs[i]), (int32_t)(pow(k, bcf - 1)));
      k++;
    }
    mpz_set_si(*(gens->mpz_cfs[2 * (len_new - 1)]), 1);
  }
  return 1;
}

static int add_random_linear_form_to_input_system(data_gens_ff_t *gens,
                                                  int32_t info_level) {

  int64_t i, j;
  int32_t nvars_old, nvars_new;
  int64_t len_old = 0, len_new;
  free(gens->sep_form);
  gens->sep_form = NULL;
  expand_linear_form(gens);

  if (gens->linear_form_base_coef == 0) {
    nvars_old = gens->nvars;
    nvars_new = nvars_old + 1;
    for (i = 0; i < gens->ngens; ++i) {
      len_old += gens->lens[i];
    }
    len_new = len_old + nvars_new;
  } else {
    nvars_old = gens->nvars - 1;
    nvars_new = nvars_old + 1;
    for (i = 0; i < gens->ngens - 1; ++i) {
      len_old += gens->lens[i];
    }
    len_new = len_old + gens->lens[gens->ngens - 1];
  }

  /* for the first run we have to reinitialize gens data with the newly
   * added variable, then we add the linear form at the end. */
  if (gens->linear_form_base_coef == 0) {
    char *extra_var = (char *)malloc(2 * sizeof(char));
    strcpy(extra_var, "A");
    gens->nvars++;
    gens->ngens++;
    gens->lens =
        realloc(gens->lens, (unsigned long)gens->ngens * sizeof(int32_t));
    gens->lens[gens->ngens - 1] = (int32_t)nvars_new;
    /* add new dummy variable (only need for correct freeing of vnames at
     * the end */
    gens->vnames =
        realloc(gens->vnames, (unsigned long)gens->nvars * sizeof(char *));
    gens->vnames[gens->nvars - 1] = extra_var;
    int32_t *old_exps = gens->exps;
    gens->exps =
        (int32_t *)calloc((unsigned long)len_new * nvars_new, sizeof(int32_t));
    i = 0;
    j = 0;
    while (i < (len_old * nvars_old)) {
      memcpy(gens->exps + j, old_exps + i,
             (unsigned long)nvars_old * sizeof(int32_t));
      i += nvars_old;
      j += nvars_new;
    }
    free(old_exps);
    /* add linear form exponents */
    while (j < (len_new * nvars_new)) {
      gens->exps[j] = 1;
      j += nvars_new + 1;
    }
    /* allocate memory for coefficients of linear form */
    if (gens->field_char > 0) {
      gens->cfs = realloc(gens->cfs, (unsigned long)len_new * sizeof(int32_t));
    } else {
      gens->mpz_cfs = realloc(gens->mpz_cfs,
                              (unsigned long)2 * len_new * (sizeof(mpz_t *)));
      gens->nterms += nvars_new;
      for (i = 2 * len_old; i < 2 * len_new; i += 2) {
        gens->mpz_cfs[i] = (mpz_t *)malloc(sizeof(mpz_t));
        mpz_init(*(gens->mpz_cfs[i]));
        gens->mpz_cfs[i + 1] = (mpz_t *)malloc(sizeof(mpz_t));
        mpz_init(*(gens->mpz_cfs[i + 1]));
        /* set denominators 1 for all coefficients */
        mpz_set_ui(*(gens->mpz_cfs[i + 1]), 1);
      }
    }
  }
  gens->linear_form_base_coef++;
  /* const int32_t bcf = gens->linear_form_base_coef; */
  if (info_level > 0) {
    fprintf(VERBSTREAM, "\nAdding a linear form with an extra variable ");
    fprintf(VERBSTREAM, "(lowest w.r.t. monomial order)\n");
    fprintf(VERBSTREAM, "[coefficients of linear form are randomly chosen]\n");
  }
  /* gens->random_linear_form = malloc(sizeof(int32_t)*(nvars_new)); */
  gens->random_linear_form =
      realloc(gens->random_linear_form, sizeof(int32_t) * (nvars_new));

  if (gens->field_char > 0) {
    int j = 0;
    for (i = len_old; i < len_new; i++, j++) {
      int32_t rdval = ((int8_t)(rand()) % gens->field_char);
      while (rdval == 0) {
        rdval = ((int8_t)(rand()) % gens->field_char);
      }
      gens->random_linear_form[j] = rdval;
      gens->cfs[i] = rdval;
    }
  } else {
    int j = 0;
    for (i = len_old; i < len_new; i++, j++) {
      int32_t rdval = rand();
      while (rdval == 0) {
        rdval = rand();
      }
      gens->random_linear_form[j] = rdval;
      mpz_set_si(*(gens->mpz_cfs[2*i]), rdval);
      mpz_set_ui(*(gens->mpz_cfs[2*i + 1]), 1);
    }
  }
  gens->rand_linear = 1;
  return 1;
}

/* Applies the separating element found by find_separating_element:
 * moves the separating variable to the last position, or adds the
 * separating linear form with a new variable as add_linear_form_to_input_system
 * does. Returns 1 if the input system was changed, 0 otherwise. */
static int apply_separating_element(data_gens_ff_t *gens,
                                    int32_t info_level) {
  if (gens->sep_status == SEP_VAR) {
    const int32_t nvars = gens->nvars;
    const int32_t v = gens->sep_var;
    char *tmp_char = gens->vnames[nvars - 1];
    gens->vnames[nvars - 1] = gens->vnames[v];
    gens->vnames[v] = tmp_char;
    int64_t len = 0;
    for (int32_t i = 0; i < gens->ngens; ++i) {
      for (int32_t j = 0; j < gens->lens[i]; ++j) {
        int32_t *e = gens->exps + len + (int64_t)j * nvars;
        int32_t tmp = e[nvars - 1];
        e[nvars - 1] = e[v];
        e[v] = tmp;
      }
      len += (int64_t)gens->lens[i] * nvars;
    }
    /* same state as after the corresponding change of variable order */
    gens->change_var_order = v;
    gens->sep_status = SEP_APPLIED;
    if (info_level > 0) {
      fprintf(VERBSTREAM, "\nMoving separating variable %s to the last position\n",
              gens->vnames[nvars - 1]);
    }
    return 1;
  }
  if (gens->sep_status == SEP_FORM) {
    int32_t *c = gens->sep_form;
    gens->sep_form = NULL;
    if (add_linear_form_to_input_system(gens, 0) == 0) {
      free(c);
      return 0;
    }
    /* overwrite the coefficients k^0 of the linear form */
    const int32_t nvars_old = gens->nvars - 1;
    int64_t len_old = 0;
    for (int32_t i = 0; i < gens->ngens - 1; ++i) {
      len_old += gens->lens[i];
    }
    for (int32_t k = 0; k < nvars_old; ++k) {
      if (gens->field_char > 0) {
        gens->cfs[len_old + k] = c[k] % gens->field_char;
      } else {
        mpz_set_si(*(gens->mpz_cfs[2 * (len_old + k)]), c[k]);
      }
    }
    compact_linear_form(gens);
    gens->sep_form = c;
    gens->sep_status = SEP_APPLIED;
    if (info_level > 0) {
      fprintf(VERBSTREAM, "\nAdding a separating linear form with an extra variable ");
      fprintf(VERBSTREAM, "(lowest w.r.t. monomial order)\n[coefficients");
      for (int32_t k = 0; k < nvars_old; ++k) {
        fprintf(VERBSTREAM, " %d", c[k]);
      }
      fprintf(VERBSTREAM, "]\n");
    }
    return 1;
  }
  return 0;
}

static inline void nmod_param_out_str(FILE *file, const long dquot,
                                      param_t *param) {
  fprintf(file, "[");
  fprintf(file, "0, \n");                // charac
  fprintf(file, "%d, \n", param->nvars); // nvars
  fprintf(file, "%ld, \n", dquot);       // dim quotient
  display_nmod_poly(file, param->elim);  // elim. poly
  fprintf(file, ",\n");
  display_nmod_poly(file, param->denom); // elim. poly
  fprintf(file, ",\n");
  fprintf(file, "[\n");
  for (int i = 0; i < param->nvars - 1; i++) {
    fprintf(file, "[");
    display_nmod_poly(file, param->coords[i]); // elim. poly
    fprintf(file, ",\n");
    fprintf(file, "[1]");
    if (i == param->nvars - 2) {
      fprintf(file, "]\n");
    } else {
      fprintf(file, "],\n");
    }
  }
  fprintf(file, "]");
  fprintf(file, "]");
}

static inline void nmod_param_out_str_maple(FILE *file, const long dquot,
                                            param_t *param) {
  nmod_param_out_str(file, dquot, param);
  fprintf(file, ":\n");
}

static inline void print_msolve_message(FILE *file, int n) {
  if (n == 0) {
    fprintf(file, "The ideal has positive dimension.\n");
  }
  if (n == 1) {
    fprintf(file,
            "The staircase of the Grobner basis is not generic enough.\n");
    fprintf(file, "\nYou may add to your system a random linear combination of "
                  "\nthe variables plus a new variable which you choose to be "
                  "\nthe smallest for the monomial ordering.\n\n");
  }
}

/* the coefficients of elim and denom are preallocated with 64 bits per
 * solution if prealloc is set */
static inline void initialize_mpz_param(mpz_param_t param, param_t *bparam,
                                        const int prealloc) {

  const long nbits = prealloc ? 2 * 32 * (bparam->elim->length) : 0;
  param->nvars = bparam->nvars;
  param->nsols = bparam->elim->length - 1;
  mpz_upoly_init2(param->elim, bparam->elim->alloc, nbits);
  mpz_upoly_init2(param->denom, bparam->elim->alloc - 1, nbits);
  param->elim->length = bparam->elim->length;

  param->coords =
      (mpz_upoly_t *)malloc(sizeof(mpz_upoly_t) * (param->nvars - 1));
  if (param->coords != NULL) {
    for (len_t i = 0; i < param->nvars - 1; i++) {
      mpz_upoly_init(param->coords[i], MAX(1, bparam->elim->alloc - 1));
      param->coords[i]->length = bparam->elim->length - 1;
    }
  } else {
    fprintf(ERRSTREAM, "Error when initializing parametrization\n");
    exit(1);
  }
  param->cfs = (mpz_t *)malloc(sizeof(mpz_t) * (param->nvars - 1));
  if (param->cfs != NULL) {
    for (len_t i = 0; i < param->nvars - 1; i++) {
      mpz_init(param->cfs[i]);
      mpz_set_ui(param->cfs[i], 1);
    }
  } else {
    fprintf(ERRSTREAM, "Error when allocating cfs\n");
    exit(1);
  }
}

/* preallocates the buffers of the usual lifting as initialize_mpz_param
 * and the initializations of numer and denom do when prealloc is set */
static inline void prealloc_mpz_param(mpz_param_t param, mpz_upoly_t numer,
                                      mpz_upoly_t denom) {
  const long nsols = param->nsols;
  for (deg_t i = 0; i < param->elim->alloc; i++) {
    mpz_realloc2(param->elim->coeffs[i], 2 * 32 * (nsols + 1));
  }
  for (deg_t i = 0; i < param->denom->alloc; i++) {
    mpz_realloc2(param->denom->coeffs[i], 2 * 32 * (nsols + 1));
  }
  for (deg_t i = 0; i < numer->alloc; i++) {
    mpz_realloc2(numer->coeffs[i], 32 * (nsols + 1));
    mpz_realloc2(denom->coeffs[i], 64 * (nsols + 1));
  }
}

static inline void reduce_generators(mpz_t **tmp, long nterms, int32_t *cfs,
                                     int32_t prime) {
  for (int32_t i = 0; i < 2 * nterms; i += 2) {
    cfs[i / 2] = (int32_t)mpz_fdiv_ui(tmp[i][0], prime);
  }
}

static inline void
check_and_set_linear_poly_non_hashed(long *nlins_ptr, nvars_t *linvars,
                                     uint32_t **lineqs_ptr, int32_t *bld,
                                     int32_t *bexp_lm, int32_t **blen,
                                     int32_t **bexp, int32_t *bcf, long nvars) {
  long nlins = 0;
  uint32_t *coefpos = calloc(nvars, sizeof(uint32_t));
  uint32_t pos = 0;
  /*
    la i-ieme entree de linvars est a 0 si il n'y a pas de forme lineaire dont
    le terme dominant est vars[i].
    Sinon, on met l'indice du polynome dans la base + 1.
  */
  for (long i = 0; i < bld[0]; i++) {
    long deg = 0;
    for (int j = 0; j < nvars; j++) {
      deg += bexp_lm[i * nvars + j];
    }
    if (deg == 1) {
      nlins++;
      for (int k = 0; k < nvars-1; k++) {
        if (bexp_lm[i * nvars + k] == 1) {
          linvars[k] = i + 1;
          coefpos[k] = pos;
        }
      }
    }
    pos += (*blen)[i];
  }
  *nlins_ptr = nlins;

  // On recupere les coefficients des formes lineaires
  uint32_t *lineqs = calloc(nlins * (nvars + 1), sizeof(uint32_t));

  int cnt = 0;

  for (int i = 0; i < nvars; i++) {
    if (linvars[i] != 0) {

      long len = (*blen)[linvars[i] - 1];

      if (len == nvars + 1) {
        for (long j = 0; j < len; j++) {
          uint32_t coef = (uint32_t)((bcf)[j + coefpos[i]]);
          lineqs[cnt * (nvars + 1) + j] = coef;
        }
      } else {
        //        hm_t *dt = bs->hm[bi] + OFFSET;
        for (long j = 0; j < len; j++) {
          uint32_t coef = (uint32_t)((bcf)[j + coefpos[i]]);
          // bs->cf_32[bs->hm[bi][COEFFS]][j];

          int32_t *exp = (*bexp) + (j + coefpos[i]) * nvars; // bht->ev[dt[j]];
          int isvar = 0;
          for (int k = 0; k < nvars; k++) {
            if (exp[k] == 1) {
              lineqs[cnt * (nvars + 1) + k] = coef;
              isvar = 1;
            }
          }
          if (isvar == 0) {
            lineqs[cnt * (nvars + 1) + nvars] = coef;
          }
        }
        cnt++;
      }
    }
  }
  free(coefpos);
  lineqs_ptr[0] = lineqs;
}

static inline void
check_and_set_vars_squared_in_monomial_basis(nvars_t *squvars, int32_t *lmb,
                                             long dquot, long nvars) {
  /*
    la i-ieme entree de squvars est a 0 si le monome vars[i]^2 n'est
    pas dans la base monomiale.
    Sinon, on met l'indice du monome. De toute facon, en 0, on aurait
    le monome 1.
  */
  for (deg_t i = 0; i < dquot; i++) {
    deg_t deg = 0;
    for (nvars_t j = 0; j < nvars; j++) {
      deg += lmb[i * nvars + j];
    }
    if (deg == 2) {
      for (nvars_t j = 0; j < nvars - 1; j++) {
        if (lmb[i * nvars + j] == 2) {
          squvars[j] = i;
          break;
        }
      }
    }
  }
}

static inline void normalize_nmod_param(param_t *nmod_param) {
  if (nmod_param != NULL) {
    uint32_t prime = nmod_param->charac;
    uint32_t inv;
    ulong inv2;
    n_gcdinv(&inv2, nmod_param->elim->length - 1, prime);
    inv = inv2 % prime;
    nmod_poly_fit_length(nmod_param->denom, nmod_param->elim->length - 1);
    nmod_param->denom->length = nmod_param->elim->length - 1;

    for (long i = 1; i < nmod_param->elim->length; i++) {
      nmod_param->denom->coeffs[i - 1] =
          (uint64_t)i * (uint64_t)nmod_param->elim->coeffs[i] % (uint64_t)prime;
    }

    for (long i = 0; i < nmod_param->elim->length - 1; i++) {
      nmod_param->denom->coeffs[i] =
          (uint64_t)inv * (uint64_t)nmod_param->denom->coeffs[i] % (uint64_t)prime;
    }

    for (int j = 0; j < nmod_param->nvars - 1; j++) {
      nmod_poly_mul(nmod_param->coords[j], nmod_param->coords[j],
                    nmod_param->denom);

      nmod_poly_rem(nmod_param->coords[j], nmod_param->coords[j],
                    nmod_param->elim);
    }
  }
}

/* modular images of the parametrization, stored for each prime in one
   contiguous block (elim, then the coordinates), so that CRT is only
   applied when a rational reconstruction is attempted; blocks are grouped
   by chunks of PARAM_IMAGES_CHUNK primes, which are never moved

   TODO: the same scheme (residues stored for each prime, multi-CRT of one
   coefficient at a time right before its rational reconstruction) is used
   by gb_modpoly_t in lifting-gb.c and by trace_det->modular_matrices in
   mulmat_reconstruct (lifting.c), with different storage policies; the
   three should share one helper, e.g. in src/crt/ */
#define PARAM_IMAGES_CHUNK 64
typedef struct{
  uint32_t **chunks;  /* images, prime-major */
  mp_limb_t *primes;  /* primes of the stored images */
  int32_t nprimes;
  int32_t alloc;      /* number of primes which fit in primes */
  deg_t elen;         /* number of coefficients of elim */
  deg_t clen;         /* number of coefficients of each coordinate */
  nvars_t nc;         /* number of coordinates */
  int64_t sz;         /* number of coefficients stored per prime */
} param_images_struct;

typedef param_images_struct param_images_t[1];

static inline void param_images_init(param_images_t im,
                                     const mpz_param_t mpz_param){
  im->elen = mpz_param->elim->length;
  im->nc = mpz_param->nvars - 1;
  im->clen = im->nc > 0 ? mpz_param->coords[0]->length : 0;
  im->sz = im->elen + ((int64_t)im->nc) * im->clen;
  im->nprimes = 0;
  im->alloc = 0;
  im->chunks = NULL;
  im->primes = NULL;
}

static inline void param_images_clear(param_images_t im){
  int32_t nchunks = (im->nprimes + PARAM_IMAGES_CHUNK - 1) / PARAM_IMAGES_CHUNK;
  for (int32_t i = 0; i < nchunks; i++) {
    free(im->chunks[i]);
  }
  free(im->chunks);
  flint_free(im->primes);
  im->chunks = NULL;
  im->primes = NULL;
  im->nprimes = 0;
  im->alloc = 0;
}

/* coefficients beyond the length of a modular polynomial are zero */
static inline void copy_nmod_coeffs(uint32_t *dst, const nmod_poly_t pol,
                                    const deg_t len){
  deg_t l = MIN(len, (deg_t)pol->length);
  for (deg_t i = 0; i < l; i++) {
    dst[i] = pol->coeffs[i];
  }
  for (deg_t i = l; i < len; i++) {
    dst[i] = 0;
  }
}

static inline void param_images_add(param_images_t im,
                                    const param_t *nmod_param,
                                    const uint32_t prime){
  if (im->nprimes == im->alloc) {
    im->alloc += PARAM_IMAGES_CHUNK;
    im->primes = flint_realloc(im->primes, im->alloc * sizeof(mp_limb_t));
    im->chunks = realloc(im->chunks,
                         (im->alloc / PARAM_IMAGES_CHUNK) * sizeof(uint32_t *));
    uint32_t *chunk = malloc(PARAM_IMAGES_CHUNK * im->sz * sizeof(uint32_t));
    if (im->chunks == NULL || chunk == NULL) {
      fprintf(ERRSTREAM, "Problem when allocating modular images (%ld primes)\n",
              (long)im->alloc);
      exit(1);
    }
    im->chunks[im->alloc / PARAM_IMAGES_CHUNK - 1] = chunk;
  }
  uint32_t *dst = im->chunks[im->nprimes / PARAM_IMAGES_CHUNK]
    + (im->nprimes % PARAM_IMAGES_CHUNK) * im->sz;
  copy_nmod_coeffs(dst, nmod_param->elim, im->elen);
  for (nvars_t j = 0; j < im->nc; j++) {
    copy_nmod_coeffs(dst + im->elen + j * im->clen, nmod_param->coords[j],
                     im->clen);
  }
  im->primes[im->nprimes] = prime;
  im->nprimes++;
}

/* data used to apply CRT to the stored images, built once per attempt */
typedef struct{
  fmpz_comb_t comb;
  fmpz_comb_temp_t comb_temp;
  mp_limb_t *residues;
  fmpz_t y;
  mpz_t u;            /* CRT of the current coefficient */
} param_crt_struct;

typedef param_crt_struct param_crt_t[1];

static inline void param_crt_init(param_crt_t pc, const param_images_t im){
  fmpz_comb_init(pc->comb, im->primes, im->nprimes);
  fmpz_comb_temp_init(pc->comb_temp, pc->comb);
  pc->residues = flint_malloc(im->nprimes * sizeof(mp_limb_t));
  fmpz_init(pc->y);
  mpz_init(pc->u);
}

static inline void param_crt_clear(param_crt_t pc){
  mpz_clear(pc->u);
  fmpz_clear(pc->y);
  flint_free(pc->residues);
  fmpz_comb_temp_clear(pc->comb_temp);
  fmpz_comb_clear(pc->comb);
}

/* sets pc->u to the CRT of the stored images of the coefficient at
   position pos, in [0, modulus); coefficients are lifted one at a time,
   right before being reconstructed, so that no array of CRT images is kept
   and no CRT is applied beyond the first failed reconstruction */
static inline void param_images_crt_coeff(const param_images_t im,
                                          const int64_t pos,
                                          param_crt_struct *pc){
  for (int32_t k = 0; k < im->nprimes; k++) {
    pc->residues[k] = im->chunks[k / PARAM_IMAGES_CHUNK]
      [(k % PARAM_IMAGES_CHUNK) * im->sz + pos];
  }
  fmpz_multi_CRT_ui(pc->y, pc->residues, pc->comb, pc->comb_temp, 0);
  fmpz_get_mpz(pc->u, pc->y);
}

/* Witnesses of the eliminating polynomial reconstructed simultaneously:
   its coefficients share a common denominator d (the leading coefficient
   of the primitive integer polynomial). The denominator found is used as
   a guess for the eliminating polynomial.

   Reconstructing k coefficients u_1, .., u_k with this common denominator
   amounts to finding the short vector (d, n_1, .., n_k), n_j = d u_j mod m,
   in the lattice spanned by (1, u_1, .., u_k) and m e_1, .., m e_k. LLL
   finds it, heuristically, when it is the shortest vector of the lattice,
   which requires, with bits(n) the largest bitsize of the numerators:
   - max(bits(d), bits(n)) <= k bits(m) / (k + 1), which is the acceptance
     test of vec_wit_try (up to RR_MARGIN bits of slack);
   - 2 bits(d) - bits(n) < bits(m), since the lattice also contains
     (m, 0, .., 0), hence the vectors (t d - s m, t n_1, .., t n_k) for
     integers s, t, which have max-norm about sqrt(m 2^bits(n)) for well
     chosen s, t.
   When numerators and denominator have about the same bitsize b, this
   needs about (k + 1) b / k bits of modulus, instead of 2 b to reconstruct
   a single coefficient. There is no gain once bits(d) > 2 bits(n): a
   single reconstruction with skewed bounds then needs fewer bits, and the
   vector found by LLL is usually spurious (it is rejected by the check
   with the next prime, see vec_wit_check). Scaling the numerator columns
   by 2^(bits(d) - bits(n)) would reach about bits(n) + bits(d) / k bits in
   all cases, but requires an estimate of bits(d) - bits(n).

   As LLL is more expensive than rational reconstruction, it is tried at
   a geometric schedule: each time the number of primes grows by
   VEC_WIT_GROWTH percent. */
#define VEC_WIT_K 4
#define VEC_WIT_START 16
#define VEC_WIT_GROWTH 5

typedef struct{
  int k;                    /* number of witnesses, 0 if disabled */
  deg_t idx[VEC_WIT_K];     /* indices of the witness coefficients in elim */
  int state;                /* 0: nothing, 1: candidate to be checked with
                               the next prime, 2: candidate checked */
  int32_t next;             /* number of primes of the next attempt */
  int32_t ntries;           /* number of calls to LLL */
  double rtime;             /* elapsed time spent in vec_wit_try */
  mpz_t den;                /* common denominator */
  mpz_t num[VEC_WIT_K];     /* numerators */
} vec_wit_struct;

typedef vec_wit_struct vec_wit_t[1];

/* witnesses: the trace and det witnesses, then the first nonzero
   coefficients of elim from degrees nsols/2 and nsols/4 upwards */
static inline void vec_wit_init(vec_wit_t vw, const nmod_poly_t elim,
                                const deg_t tridx, const deg_t detidx){
  deg_t nsols = elim->length - 1;
  mpz_init(vw->den);
  for (int j = 0; j < VEC_WIT_K; j++) {
    mpz_init(vw->num[j]);
  }
  vw->state = 0;
  vw->next = VEC_WIT_START;
  vw->ntries = 0;
  vw->rtime = 0;
  vw->k = 0;
  if (nsols < 4 * VEC_WIT_K) {
    return;
  }
  deg_t cand[VEC_WIT_K] = {tridx, detidx, nsols / 2, nsols / 4};
  for (int j = 0; j < VEC_WIT_K; j++) {
    deg_t i = cand[j];
    int again = 1;
    while (again && i < nsols) {
      again = (elim->coeffs[i] == 0);
      for (int l = 0; l < vw->k; l++) {
        again = again || (vw->idx[l] == i);
      }
      if (again) {
        i++;
      }
    }
    if (i < nsols) {
      vw->idx[vw->k] = i;
      vw->k++;
    }
  }
  if (vw->k < 2) {
    vw->k = 0;
  }
}

static inline void vec_wit_clear(vec_wit_t vw){
  mpz_clear(vw->den);
  for (int j = 0; j < VEC_WIT_K; j++) {
    mpz_clear(vw->num[j]);
  }
}

/* a candidate is accepted when the max-norm of (d, n_1, .., n_k) is at most
   2^(k bits(m) / (k + 1) - RR_MARGIN), the analogue of the bounds with
   RR_MARGIN bits of slack used for rational reconstruction */
static inline void vec_wit_try(vec_wit_t vw, const param_images_t im,
                               const mpz_t modulus){
  double rt = realtime();
  const int k = vw->k;
  param_crt_t pc;
  param_crt_init(pc, im);
  fmpz_mat_t B;
  fmpz_mat_init(B, k + 1, k + 1);
  fmpz_one(fmpz_mat_entry(B, 0, 0));
  for (int j = 0; j < k; j++) {
    param_images_crt_coeff(im, vw->idx[j], pc);
    fmpz_set_mpz(fmpz_mat_entry(B, 0, j + 1), pc->u);
    fmpz_set_mpz(fmpz_mat_entry(B, j + 1, j + 1), modulus);
  }
  param_crt_clear(pc);
  fmpz_lll_t fl;
  fmpz_lll_context_init_default(fl);
  fmpz_lll(B, NULL, fl);

  slong bits = (mpz_sizeinbase(modulus, 2) * k) / (k + 1) - RR_MARGIN;
  int ok = !fmpz_is_zero(fmpz_mat_entry(B, 0, 0)) && bits > 0;
  for (int j = 0; j <= k && ok; j++) {
    ok = (fmpz_bits(fmpz_mat_entry(B, 0, j)) <= bits);
  }
  if (ok) {
    int neg = fmpz_sgn(fmpz_mat_entry(B, 0, 0)) < 0;
    fmpz_get_mpz(vw->den, fmpz_mat_entry(B, 0, 0));
    for (int j = 0; j < k; j++) {
      fmpz_get_mpz(vw->num[j], fmpz_mat_entry(B, 0, j + 1));
    }
    if (neg) {
      mpz_neg(vw->den, vw->den);
      for (int j = 0; j < k; j++) {
        mpz_neg(vw->num[j], vw->num[j]);
      }
    }
    vw->state = 1;
  }
  fmpz_mat_clear(B);
  vw->ntries++;
  vw->rtime += realtime() - rt;
}

/* checks the candidate with the modular images of elim for a new prime */
static inline void vec_wit_check(vec_wit_t vw, const nmod_poly_t elim,
                                 const uint32_t prime){
  uint64_t d = mpz_fdiv_ui(vw->den, prime);
  if (d == 0) {
    vw->state = 0;
    return;
  }
  uint64_t dinv = mod_p_inverse_32(d, prime);
  for (int j = 0; j < vw->k; j++) {
    uint64_t c = mpz_fdiv_ui(vw->num[j], prime);
    if ((c * dinv) % prime != elim->coeffs[vw->idx[j]]) {
      vw->state = 0;
      return;
    }
  }
  vw->state = 2;
}

/**

   la sortie est recons / denominator

 **/
#define RR 1

/* rational reconstruction of u * lcm modulo modulus, trying in turn the
   fixed bounds (bN[k], bD[k]) for k < nb, then the bounds set from the
   guessed denominator lcm (D = sqrt(M / lcm), N = M / D); the fixed bounds
   suit numerators much larger than denominators, the latter suit large
   denominators */
static inline int param_ratrecon_coeff(mpz_t num, mpz_t den, mpz_t u,
                                       mpz_t modulus, mpz_t lcm,
                                       rrec_data_t rd, mpz_t *bN, mpz_t *bD,
                                       const int nb){
  for (int k = 0; k < nb; k++) {
    mpz_set(rd->N, bN[k]);
    mpz_set(rd->D, bD[k]);
    if (lift_ratreconwden(num, den, u, modulus, lcm, rd)) {
      return 1;
    }
  }
  set_recdata_guess(rd, modulus, lcm);
  return lift_ratreconwden(num, den, u, modulus, lcm, rd);
}


static inline int new_rational_reconstruction_mpz_ptr_with_denom_param(
    mpz_t *recons, mpz_t denominator, const param_images_t im, int64_t start,
    param_crt_struct *pc, deg_t len, mpz_t modulus, mpz_t rden, mpz_t *tmp_num,
    mpz_t *tmp_den, mpz_t lcm, mpz_t gnum, mpz_t guessed_den, rrec_data_t rdata,
    mpz_t *bN, mpz_t *bD, const int nb) {

  mpz_set_ui(gnum, 1);

  int b = 0;

  /* lcm is the denominator accumulated so far, used as a guess for the
     next coefficient */
  for (deg_t i = len - 1; i >= 0; i--) {
    param_images_crt_coeff(im, start + i, pc);
    b = param_ratrecon_coeff(tmp_num[i], rden, pc->u, modulus, lcm,
            rdata, bN, bD, nb);

    if (b == 0) {
      return 0;
    }
    mpz_mul(tmp_den[i], rden, lcm);
    mpz_mul(lcm, lcm, rden);

  }

  mpz_set_ui(lcm, 1);
  for(deg_t i = 0; i < len; i++){
      mpz_lcm(lcm, lcm, tmp_den[i]);
  }
  for(deg_t i = 0; i < len; i++){
      mpz_divexact(gnum, lcm, tmp_den[i]);
      mpz_mul(tmp_num[i], tmp_num[i], gnum);
  }
  mpz_gcd(gnum, lcm, guessed_den);
  mpz_divexact(denominator, lcm, gnum);
  mpz_divexact(lcm, guessed_den, gnum);
  for(deg_t i = 0; i < len; i++){
      mpz_mul(recons[i], tmp_num[i], lcm);
  }

  return 1;
}


static inline int rational_reconstruction_mpz_ptr_with_denom_elim(
    mpz_t *recons, const param_images_t im, int64_t start,
    param_crt_struct *pc, deg_t len, mpz_t modulus, mpz_t rden, mpz_t *tmp_num,
    mpz_t *tmp_den, int16_t *check_lift, mpz_t lcm, mpz_t gnum,
    mpz_t guessed_den, rrec_data_t rdata, mpz_t *bN, mpz_t *bD, const int nb) {

    mpz_set_ui(gnum, 1);

    for(deg_t i = len - 1; i >= 0; i--){
        if(check_lift[i] > 1){
            mpz_lcm(gnum, tmp_den[i], gnum);
        }
    }
    if(mpz_sizeinbase(gnum, 2) < mpz_sizeinbase(guessed_den, 2)){
        mpz_set(lcm, guessed_den);
    }
    else{
        mpz_set(lcm, gnum);
    }
    int b = 0;
    for(deg_t i = len - 1; i >= 0; i--){
        if(check_lift[i] <= 1){
            param_images_crt_coeff(im, start + i, pc);
            b = param_ratrecon_coeff(tmp_num[i], rden, pc->u, modulus, lcm,
                                     rdata, bN, bD, nb);
            if(b == 0){
                check_lift[i] = 0;
                return 0;
            }
            else{
                check_lift[i]++;
                mpz_mul(tmp_den[i], rden, lcm);
                mpz_mul(lcm, lcm, rden);
                mpz_gcd(gnum, tmp_num[i], tmp_den[i]);
                mpz_divexact(tmp_num[i], tmp_num[i], gnum);
                mpz_divexact(tmp_den[i], tmp_den[i], gnum);
            }
        }
    }

    mpz_set_ui(lcm, 1);
    for(deg_t i = 0; i < len; i++){
          mpz_lcm(lcm, lcm, tmp_den[i]);
    }
    for(deg_t i = 0; i < len; i++){
      mpz_mul(tmp_num[i], tmp_num[i], lcm);
      mpz_divexact(recons[i], tmp_num[i], tmp_den[i]);
    }
    return 1;
}

/**

   la sortie est recons / denominator

 **/


static inline int rational_reconstruction_upoly_with_denom_elim(
    mpz_upoly_t recons, const param_images_t im,
    int64_t start, param_crt_struct *pc, long len, mpz_t modulus, mpz_t rden,
    mpz_upoly_t tmp_num, mpz_upoly_t tmp_den, int16_t *check_lift,
    mpz_t lcm, mpz_t guessed_num,
    mpz_t guessed_den, rrec_data_t rdata, mpz_t *bN, mpz_t *bD, const int nb) {

  return rational_reconstruction_mpz_ptr_with_denom_elim(
      recons->coeffs, im, start, pc, len, modulus,
      rden, tmp_num->coeffs, tmp_den->coeffs, check_lift, lcm, guessed_num,
      guessed_den, rdata, bN, bD, nb);
}

static inline int rational_reconstruction_upoly_with_denom_param(
    mpz_upoly_t recons, mpz_t denominator, const param_images_t im,
    int64_t start, param_crt_struct *pc, long len, mpz_t modulus, mpz_t rden,
    mpz_upoly_t tmp_num, mpz_upoly_t tmp_den, mpz_t lcm, mpz_t guessed_num,
    mpz_t guessed_den, rrec_data_t rdata, mpz_t *bN, mpz_t *bD, const int nb) {


    return new_rational_reconstruction_mpz_ptr_with_denom_param(
      recons->coeffs, denominator, im, start, pc, len, modulus,
      rden, tmp_num->coeffs, tmp_den->coeffs, lcm, guessed_num,
      guessed_den, rdata, bN, bD, nb);

}


static inline void lift_coordinate(mpz_param_t mpz_param,
        const param_images_t images, param_crt_struct *pc,
        param_t *nmod_param, mpz_upoly_t numer, mpz_upoly_t denom,
        mpz_t modulus, mpz_t rden,
        rrec_data_t recdata, mpz_t guessed_num, mpz_t guessed_den,
        int *is_lifted, mpz_t denominator, mpz_t lcm, mpq_t c, const int idx,
        mpz_t *bN, mpz_t *bD, const int nb, const int info_level){

      if(mpz_sizeinbase(guessed_den, 2) <= mpz_sizeinbase(modulus, 2)){
          mpz_set(lcm, guessed_den);
      }
      else{
          mpz_set_ui(lcm, 1);
      }


      if (is_lifted[0] > 0 && is_lifted[idx + 1] == 0) {
        int b = rational_reconstruction_upoly_with_denom_param(
            mpz_param->coords[idx], denominator, images,
            images->elen + idx * images->clen, pc,
            MIN((deg_t)nmod_param->coords[idx]->length, images->clen),
            modulus, rden,
            numer, denom, lcm, guessed_num, guessed_den, recdata, bN, bD, nb);
        if(b){
            is_lifted[idx + 1] = 1;
            mpz_set(mpq_denref(c), denominator);
            mpq_canonicalize(c);
            mpz_set(mpz_param->cfs[idx], mpq_denref(c));
            for (deg_t j = 0; j < mpz_param->coords[idx]->length; j++) {
                mpz_mul(mpz_param->coords[idx]->coeffs[j],
                      mpz_param->coords[idx]->coeffs[j], mpq_numref(c));
            }
            if(info_level){
                fprintf(VERBSTREAM, "[%d]", idx + 1);
            }
        }
      }
}


static inline int lift_parametrization(mpz_param_t mpz_param,
        const param_images_t images,
        param_t *nmod_param, mpz_upoly_t numer, mpz_upoly_t denom, int16_t *check_lift,
        mpz_t modulus, mpz_t rden,
        rrec_data_t recdata, mpz_t guessed_num, mpz_t guessed_den,
        int *is_lifted, mpz_t denominator, mpz_t lcm, const int info_level){
    mpz_set_ui(lcm, 1);
    mpz_set_ui(denominator, 1);

    /* CRT is applied to the stored images of each coefficient right before
       its rational reconstruction */
    param_crt_t pc;
    param_crt_init(pc, images);

    /* fixed bounds tried first, with M = modulus / 2^RR_MARGIN so that
       RR_MARGIN bits of slack are kept: D = M^(1/64), then D = M^(1/16) for
       elim; D = M^(1/32),
       balanced bounds, then N = M^(1/16) for the coordinates; the bounds
       set from the guessed denominator are tried last */
    mpz_t bN[5], bD[5], mm;
    for(int k = 0; k < 5; k++){
        mpz_init(bN[k]);
        mpz_init(bD[k]);
    }
    mpz_init(mm);
    mpz_fdiv_q_2exp(mm, modulus, RR_MARGIN);
    /* elim */
    mpz_root(bD[0], mm, 64);
    mpz_fdiv_q(bN[0], mm, bD[0]);
    mpz_fdiv_q_2exp(bD[0], bD[0], 1);
    mpz_root(bD[1], mm, 16);
    mpz_fdiv_q(bN[1], mm, bD[1]);
    mpz_fdiv_q_2exp(bD[1], bD[1], 1);
    /* coordinates */
    mpz_root(bD[2], mm, 32);
    mpz_fdiv_q(bN[2], mm, bD[2]);
    mpz_fdiv_q_2exp(bD[2], bD[2], 1);
    mpz_sqrt(bD[3], mm);
    mpz_fdiv_q(bN[3], mm, bD[3]);
    mpz_fdiv_q_2exp(bD[3], bD[3], 1);
    mpz_root(bN[4], mm, 16);
    mpz_fdiv_q(bD[4], mm, bN[4]);
    mpz_fdiv_q_2exp(bN[4], bN[4], 1);
    mpz_clear(mm);

    int b = 0;
    if (is_lifted[0] == 0) {

      b = rational_reconstruction_upoly_with_denom_elim(
          mpz_param->elim, images, 0, pc,
          nmod_param->elim->length, modulus, rden, numer,
          denom, check_lift, lcm, guessed_num, guessed_den, recdata,
          bN, bD, 2);
      if (b == 0) {
          is_lifted[0] = 0;
          for(int k = 0; k < 5; k++){
              mpz_clear(bN[k]);
              mpz_clear(bD[k]);
          }
          param_crt_clear(pc);
          return 0;
      }
      is_lifted[0] = 1;
      if (info_level) {
        fprintf(VERBSTREAM, "[0]");
      }

    }
    long nsols = mpz_param->nsols;
    mpz_t lc;
    mpz_init(lc);
    mpz_set(lc, mpz_param->elim->coeffs[nsols]);
    mpz_mul_ui(lc, lc, nsols);
    mpq_t c;
    mpq_init(c);
    mpz_set_ui(mpq_numref(c), 1);
    mpz_set_ui(mpq_denref(c), 1);
    int nc = mpz_param->nvars - 1;

    mpz_set(guessed_den, lc);

    for(int i = 0; i < nc; i++){
        if(is_lifted[i + 1]){
            continue;
        }
        lift_coordinate(mpz_param, images, pc,
                nmod_param, numer, denom,
                modulus, rden,
                recdata, guessed_num, guessed_den,
                is_lifted, denominator, lcm, c, i, bN + 2, bD + 2, 3,
                info_level);
    }

    for(int k = 0; k < 5; k++){
        mpz_clear(bN[k]);
        mpz_clear(bD[k]);
    }
    mpq_clear(c);
    mpz_clear(lc);
    param_crt_clear(pc);
    return 1;
}

/**

returns 0 if rational reconstruction failed

 **/

static inline int rational_reconstruction_param(
    mpz_param_t mpz_param, param_images_t images, vec_wit_t vec_wit,
    param_t *nmod_param,
    nvars_t nlins, nvars_t *linvars, uint32_t *lineqs,
    trace_det_fglm_mat_t trace_det, sp_matfglm_t *mat, mpz_upoly_t numer,
    mpz_upoly_t denom, int16_t *check_lift, mpz_t modulus, mpz_t prod_crt, int32_t prime,
    mpz_t rnum, mpz_t rden, rrec_data_t recdata,
    mpz_t guessed_num, mpz_t guessed_den, deg_t *maxrec,
    deg_t *matrec, deg_t *oldmatrec_checked, deg_t *matrec_checked,
    int *is_lifted, int *mat_lifted, int *lin_lifted, int doit,
    int nbdoit, int nthrds, const int info_level) {

  uint32_t trace_mod = nmod_param->elim->coeffs[trace_det->trace_idx];
  uint32_t det_mod = nmod_param->elim->coeffs[trace_det->det_idx];
  /* a prime that ran F4 while some data is already lifted must agree with
   * it: otherwise the lifted data is wrong (its primes may all divide some
   * coefficient of the input) and the images computed from it would be
   * mixed with these ones, which may prevent termination; -L is given up,
   * the images obtained so far all come from F4 */
  if(trace_det->lift_matrix && trace_det->f4_batch
     && trace_det->mat_lifted >= 0
     && (trace_det->mat_lifted == 2
         || (trace_det->nlins && trace_det->lin_lifted == 2))
     && !check_lifted_data(trace_det, mat, lineqs, prime)){
    trace_det_give_up_lifting(trace_det);
    if(info_level){
      fprintf(VERBSTREAM, "<-L given up>");
    }
  }
  if(trace_det->lift_matrix && trace_det->mat_lifted >= 0
     && trace_det->mat_lifted < 2){
      copy_modular_matrix(trace_det, &mat, nthrds * nbdoit, prime);
  }

  int nr = check_trace_det_data(trace_det, maxrec, trace_mod, det_mod,
          lineqs, mat, prime, trace_det->lift_matrix);
  if(nr > trace_det->w_checked){
      trace_det->w_checked = nr;
  }
  if(trace_det->mat_lifted == 1){
      check_matrix(trace_det, mat, prime);
      if(trace_det->mat_lifted == 2 && info_level){
          fprintf(VERBSTREAM, "[L]");
      }
  }
  mpz_mul_ui(prod_crt, modulus, prime);
  if(trace_det->w_checked == trace_det->nrows && trace_det->mat_lifted == 0){
      mulmat_reconstruct(trace_det, prod_crt);
  }

  /* checks the candidate common denominator of the vector witnesses */
  if (vec_wit->state == 1) {
    vec_wit_check(vec_wit, nmod_param->elim, prime);
    if (vec_wit->state == 2 && info_level) {
      fprintf(VERBSTREAM, "[v]");
    }
  }

  /**    CRT PART            **/
  /* the images of the parametrization are only stored; CRT is applied when
     a rational reconstruction is attempted (see lift_parametrization) */
  param_images_add(images, nmod_param, prime);

  crt_lift_trace_det(trace_det, trace_mod, det_mod, mat,
          lineqs, nmod_param,
          modulus, prod_crt, prime, nthrds);

  *matrec = *matrec_checked;

  mpz_mul_ui(modulus, modulus, prime);

  /* simultaneous reconstruction of the vector witnesses, while the
     eliminating polynomial is not lifted and no single witness is known */
  if (vec_wit->k && vec_wit->state == 0 && is_lifted[0] == 0
      && trace_det->done_trace < 2 && trace_det->done_det < 2
      && images->nprimes >= vec_wit->next) {
    vec_wit_try(vec_wit, images, modulus);
    vec_wit->next = MAX(images->nprimes + 1,
                        images->nprimes + images->nprimes * VEC_WIT_GROWTH / 100);
  }

  if (doit == 0) {
    return 0;
  }

  /**     CRT DONE                             **/

  /** RATIONAL RECONSTRUCTIONS                 **/
  /* keep RR_MARGIN bits of slack (2ND <= modulus / 2^RR_MARGIN) so that
     spurious reconstructions become unlikely */
  mpz_t mm;
  mpz_init(mm);
  mpz_fdiv_q_2exp(mm, modulus, RR_MARGIN);
  mpz_sqrt(recdata->N, mm);
  mpz_fdiv_q(recdata->D, mm, recdata->N);
  mpz_fdiv_q_2exp(recdata->D, recdata->D, 1);
  mpz_clear(mm);

  mpz_set_ui(guessed_den, 1);
  mpz_set_ui(rnum, 0);
  mpz_set_ui(rden, 1);
  if(trace_det->done_trace < 2 || trace_det->done_det < 2){
      rat_recon_trace_det(trace_det, recdata, modulus, rnum, rden, guessed_den);
  }
  if(trace_det->done_trace > 1){
      mpz_set(guessed_den, trace_det->trace_den);
      if(trace_det->done_det > 1){
          mpz_lcm(guessed_den, guessed_den, trace_det->det_den);
      }
  }
  else{
      if(trace_det->done_det > 1){
          mpz_set(guessed_den, trace_det->det_den);
          if(trace_det->done_trace > 1){
            mpz_lcm(guessed_den, guessed_den, trace_det->trace_den);
          }
       }
  }

  if (vec_wit->state == 2) {
    mpz_lcm(guessed_den, guessed_den, vec_wit->den);
  }

  if (trace_det->done_trace > 1 || trace_det->done_det > 1
      || vec_wit->state == 2) {

    mpz_t denominator;
    mpz_init_set_ui(denominator, 1);
    mpz_t lcm;
    mpz_init_set_ui(lcm, 1);

    int b = lift_parametrization(mpz_param, images,
        nmod_param, numer, denom, check_lift,
        modulus, rden,
        recdata, guessed_num, guessed_den,
        is_lifted, denominator, lcm, info_level);

    mpz_clear(denominator);
    mpz_clear(lcm);
    return b;
  }

  return 0;

}


/**
   on verifie que mpz_pol / lc(mpz_pol) mod prime = nm_pol
   renvoie 1 si il faut faire le modular check.
**/
static inline int check_unit_mpz_nmod_poly(const deg_t len,
                                           const mpz_upoly_t mpz_pol,
                                           const nmod_poly_t nm_pol,
                                           const int32_t prime) {
  uint32_t lc = mpz_fdiv_ui(mpz_pol->coeffs[len - 1], prime);
  lc = mod_p_inverse_32(lc, prime);
  for (deg_t i = 0; i < len; i++) {
    uint64_t c = mpz_fdiv_ui(mpz_pol->coeffs[i], prime);
    c *= (uint64_t)lc;
    c = c % prime;
    if (c != nm_pol->coeffs[i]) {
      return i + 1;
    }
  }
  return 0;
}

static inline void check_elim_poly(const nmod_poly_t nmod_poly,
        const int32_t prime, mpz_t *numer, mpz_t *denom, int16_t *check_lift){
    deg_t len = nmod_poly->length;
    for(deg_t i = len - 1; i >= 0; i--){
        if(check_lift[i] > 0){
            uint32_t lc = mpz_fdiv_ui(denom[i], prime);
            lc = mod_p_inverse_32(lc, prime);
            uint64_t c = mpz_fdiv_ui(numer[i], prime);
            c *= (uint64_t)lc;
            c = c % prime;
            if(c == nmod_poly->coeffs[i]){
                check_lift[i]++;
            }
            else{
                check_lift[i] = 0;
            }
        }
    }
}

static inline int
check_param_nmod_poly(const long len, const mpz_upoly_t mpz_pol,
                      const mpz_t den, const mpz_t lcelim, const long nbsol,
                      const nmod_poly_t nm_pol, const int32_t prime) {
  if (len == 0) {
    return 0;
  }
  mpz_t binv, bprime;
  mpz_init(binv);
  mpz_init_set_ui(bprime, prime);

  mpz_mul(binv, lcelim, den);
  mpz_mul_ui(binv, binv, nbsol);
  mpz_invert(binv, binv, bprime);

  uint32_t inv = mpz_mod_ui(binv, binv, prime);

  for (long i = 0; i < len; i++) {

    mpz_mul_ui(binv, mpz_pol->coeffs[i], inv);
    if (mpz_mod_ui(binv, binv, prime) != (nm_pol->coeffs[i] % prime)) {
      return 1;
    }
  }
  mpz_clear(binv);
  mpz_clear(bprime);
  return 0;
}

/**
   renvoie 1 si il faut faire le modular check.
**/

/* returns 0 if the parametrization is correct */
static inline int check_param_modular(const mpz_param_t mp_param,
                                      const param_t *bparam,
                                      const int32_t prime, int *is_lifted,
                                      int16_t *check_lift,
                                      trace_det_fglm_mat_t trace_det,
                                      const int info_level) {

  long len = mp_param->nsols + 1;

  int c = check_unit_mpz_nmod_poly(len, mp_param->elim, bparam->elim, prime);
  if (c) {
    if (info_level) {
      fprintf(VERBSTREAM, "<0,%d>", c);
      fflush(VERBSTREAM);
    }
    is_lifted[0] = 0;
    for (int i = 0; i < mp_param->nvars - 1; i++) {
      is_lifted[i + 1] = 0;
    }
    for(deg_t i = mp_param->elim->length - 1; i >= 0; i--){
        check_lift[i] = 0;
    }
    trace_det->done_trace = 0;
    trace_det->check_trace = 0;
    trace_det->done_det = 0;
    trace_det->check_det = 0;
    return 1;
  }

  for (int i = 0; i < mp_param->nvars - 1; i++) {
    len = mp_param->coords[0]->length;
    if(is_lifted[i + 1] == 0){
        return 1;
    }

    if (check_param_nmod_poly(
            bparam->coords[i]->length, mp_param->coords[i], mp_param->cfs[i],
            mp_param->elim->coeffs[mp_param->elim->length - 1],
            mp_param->elim->length - 1, bparam->coords[i], prime)) {
      is_lifted[i + 1] = 0;
      if (info_level) {
        fprintf(VERBSTREAM, "<%d>", i + 1);
        fflush(VERBSTREAM);
      }
      return 1;
    }
  }
  return 0;
}

static inline void get_leading_ideal_information(int32_t *num_gb,
                                                 int32_t **lead_mons,
                                                 const int32_t pos,
                                                 const bs_t *const bs) {
  lead_mons[pos] = get_lm_from_bs(bs, bs->ht);
  num_gb[pos] = bs->lml;
}

static inline void print_groebner_basis(files_gb *files,
                                        const data_gens_ff_t *gens,
                                        const bs_t *const bs, md_t *md,
                                        const int32_t fc) {
  if (md->print_gb == 1 || md->print_gb == 2) {
    int32_t gfc = md->gfc;
    md->gfc = fc;
    output_timer_t ot;
    output_timer_start(&ot);
    print_ff_basis_data(files->out_file, "ab", bs, bs->ht, md, gens,
                        md->print_gb);
    output_timer_stop(files, &ot);
    md->gfc = gfc;
  }
}


static int32_t check_for_single_element_groebner_basis(
    int *dim, long *dquot_ori, const bs_t *const bs, int32_t **leadmons,
    const int32_t pos, const md_t *const md) {
  int32_t empty_solution_set = 1;
  int32_t i;

  if (bs->lml == 1) {
    if (md->info_level > 0) {
      fprintf(VERBSTREAM, "Grobner basis has a single element\n");
    }
    for (i = 0; i < bs->ht->nv; i++) {
      if (leadmons[pos][i] != 0) {
        empty_solution_set = 0;
        break;
      }
    }
    if (empty_solution_set == 1) {
      *dquot_ori = 0;
      *dim = 0;
      if (md->info_level > 0) {
        fprintf(VERBSTREAM, "No solution\n");
      }
    }
  } else {
    empty_solution_set = 0;
  }

  return empty_solution_set;
}

/*
 * returns 1 if the parametrizations are the same else it returns 0
 * */
static int equal_param(param_t *param, param_t *test_param){
  for(int i = 0; i < param->nvars-1; i++){
    if(!nmod_poly_equal(param->coords[i], test_param->coords[i])){
      return 0;
    }
  }
  return 1;
}

/* Lex Gb in shape position from nmod_fglm_shape: f(x_n), then
 * x_i + coords_i(x_n) for i = n-2, ..., 0 (increasing leading monomials,
 * terms by decreasing lex order, zero terms skipped). If lead_only, only the
 * leading terms. */
static fglm_gb_t *shape_lexgb_from_param(const param_t *par, const int32_t nv,
                                         const int lead_only){
    const nmod_poly_struct *f = par->elim;
    const slong D = f->length - 1;
    int32_t nterms = 0;
    for (slong k = 0; k <= D; k++) {
        nterms += (f->coeffs[k] != 0 && (!lead_only || k == D));
    }
    for (int32_t i = 0; i < nv - 1; i++) {
        nterms++;
        if (!lead_only) {
            for (slong k = 0; k < par->coords[i]->length; k++) {
                nterms += (par->coords[i]->coeffs[k] != 0);
            }
        }
    }
    fglm_gb_t *G = malloc(sizeof(fglm_gb_t));
    G->charac = par->charac;
    G->nvars  = nv;
    G->ngens  = nv;
    G->nterms = nterms;
    G->lens   = malloc(nv * sizeof(int32_t));
    G->exps   = calloc((uint64_t)nterms * nv, sizeof(int32_t));
    G->cfs    = malloc((uint64_t)nterms * sizeof(CF_t));
    int32_t pos = 0;
    for (slong k = D; k >= 0; k--) {
        if (f->coeffs[k] != 0 && (!lead_only || k == D)) {
            G->exps[(uint64_t)pos * nv + nv - 1] = k;
            G->cfs[pos++] = f->coeffs[k];
        }
    }
    G->lens[0] = pos;
    for (int32_t i = nv - 2; i >= 0; i--) {
        const int32_t start = pos;
        G->exps[(uint64_t)pos * nv + i] = 1;
        G->cfs[pos++] = 1;
        const nmod_poly_struct *c = par->coords[i];
        for (slong k = lead_only ? -1 : c->length - 1; k >= 0; k--) {
            if (c->coeffs[k] != 0) {
                G->exps[(uint64_t)pos * nv + nv - 1] = k;
                G->cfs[pos++] = c->coeffs[k];
            }
        }
        G->lens[nv - 1 - i] = pos - start;
    }
    return G;
}

/* Lex Gb by sparse-FGLM if the ideal is in shape position, NULL otherwise
 * (classical FGLM is used then). T_n is taken from the matrices mm. */
static fglm_gb_t *shape_lexgb(const sp_multimatfglm_t *mm, int32_t *lmb,
                              const long dquot, md_t *md, const uint32_t fc,
                              const nvars_t nlins, nvars_t *linvars,
                              uint32_t *lineqs, nvars_t *squvars,
                              const int lead_only){
    const int nv = mm->nvars;
    sp_matfglm_t *mat = matrixn_from_multimat(mm);
    check_and_set_vars_squared_in_monomial_basis(squvars, lmb, dquot, nv);
    param_t *par = nmod_fglm_shape(mat, fc, nv, nv - nlins, nlins, linvars,
                                   lineqs, squvars, lead_only,
                                   md->info_level, md);
    fglm_gb_t *G = NULL;
    if (par != NULL) {
        G = shape_lexgb_from_param(par, nv, lead_only);
        print_fglm_data(VERBSTREAM, md, mat, par, 0, G->ngens, G->nterms);
        free_fglm_param(par);
    }
    free_sp_mat_fglm(mat);
    return G;
}

/* Frees the basis computed by core_gba in initial_modular_step.  Over a
 * prime field (in_place, the characteristic of the input is the prime) F4
 * consumes its input and the result owns the hash table of the input,
 * which nothing else frees; over the rationals the result shares the hash
 * table of the input basis, which stays with that basis. */
static void free_modular_step_basis(
        bs_t **bsp,
        const int in_place
        )
{
    if (in_place) {
        /* the result is the input basis, its owner frees the struct */
        free_basis(bsp);
    } else {
        free_basis_without_hash_table(bsp);
        free(*bsp);
    }
    *bsp = NULL;
}

static int32_t *initial_modular_step(
                                     sp_matfglm_t **bmatrix,
                                     int32_t **bdiv_xn,
                                     int32_t **blen_gb_xn,
                                     int32_t **bstart_cf_gb_xn,
                                     long **bextra_nf,
                                     int32_t **blens_extra_nf,
                                     int32_t **bexps_extra_nf,
                                     int32_t **bcfs_extra_nf,

                                     nvars_t *nlins_ptr, nvars_t *linvars,
                                     uint32_t **lineqs_ptr, nvars_t *squvars,

                                     fglm_data_t **bdata_fglm,
                                     fglm_bms_data_t **bdata_bms,
                                     int32_t *num_gb,
                                     int32_t **leadmons,
                                     uint64_t *bsz,
                                     param_t **bparam,
                                     bs_t *gbg,
                                     md_t *md,
                                     const uint32_t fc,
                                     const int32_t unstable_staircase,
                                     int print_gb,
                                     int *dim,
                                     long *dquot_ori,
                                     int *minpolydeg_ori,
                                     data_gens_ff_t *gens,
                                     files_gb *files,
                                     int *success)
{
    double rt = realtime();

    md->print_gb = print_gb;
    md->f4_qq_round = 1;

    int32_t error = 0;
    int32_t empty_solution_set = 1;
    /* F4 works in place on gbg when its characteristic is the prime */
    const int in_place = md->fc == fc;
    bs_t *bs = core_gba(gbg, md, &error, fc);

    md->learning_rtime = realtime()-rt;
    print_tracer_statistics(VERBSTREAM, rt, md);

    get_leading_ideal_information(num_gb, leadmons, 0, bs);

    print_groebner_basis(files, gens, bs, md, fc);

    empty_solution_set = check_for_single_element_groebner_basis(dim, dquot_ori,
                                                                 bs, leadmons, 0,
                                                                 md);

    if (empty_solution_set == 1) {
        if (PRINT_LEX_GB(print_gb) && gens->lexgb_res != NULL) {
            lexgb_res_set(gens->lexgb_res, lexgb_unit(gens->nvars, fc),
                          NULL, 0);
        } else if (PRINT_LEX_GB(print_gb)) {
            /* create the lex Gb [1] (default output: [-1]) */
            output_timer_t ot;
            output_timer_start(&ot);
            FILE *of = (files->out_file != NULL) ?
                fopen(files->out_file, "ab") : OUTSTREAM;
            if (print_gb == PRINT_LEX_DEFAULT) {
                fprintf(of, "[-1]:\n");
            } else {
                fglm_gb_t *one= malloc(sizeof(fglm_gb_t));
                const int32_t nv = gens->nvars;
                one->charac = fc;
                one->nvars = nv;
                one->ngens = 1;
                one->nterms = 1;
                one->lens = malloc(1 * sizeof(int32_t));
                one->exps = calloc(1 * nv, sizeof(int32_t)); //all exponents to 0
                one->cfs  = malloc(1 * sizeof(CF_t));
                one->lens[0] = 1;
                one->cfs[0] = 1;
                print_lex_basis(of, one, gens->vnames,
                                print_gb == 3);
                free_fglm_gb(one);
            }
            if(files->out_file != NULL){
                fclose(of);
            }
            output_timer_stop(files, &ot);
        }
        free_modular_step_basis(&bs, in_place);
        return NULL;
    }


    check_and_set_linear_poly(nlins_ptr, linvars, lineqs_ptr, bs->ht,
                              leadmons[0], bs);
    if (has_dimension_zero(bs->lml, bs->ht->nv, leadmons[0])) {
        if (print_gb && !PRINT_LEX_GB(print_gb)) {
            /* only the Groebner basis is asked for: the monomial basis
             * of the quotient, whose enumeration may cost more than the
             * basis itself, is not needed */
            *dim       = 0;
            *dquot_ori = -1;
            free_modular_step_basis(&bs, in_place);
            return NULL;
        }
        long dquot = 0;
        int32_t *lmb = monomial_basis(bs->lml, bs->ht->nv, leadmons[0], &dquot);

        /* if(md->info_level){ */
        /*     fprintf(ERRSTREAM, "Dimension of quotient: %ld\n", dquot); */
        /* } */
        if(PRINT_LEX_GB(print_gb)){
            md->fglm_rtime = realtime();
            md->fglm_ctime = cputime();
            print_fglm_header(VERBSTREAM,md);
            /* LEX basis by sparse-FGLM in shape position, else by
             * classical FGLM */
            fglmc_rows_t rp;
            memset(&rp, 0, sizeof(rp));
            szmat_t dmin = 0;
            sp_multimatfglm_t *mm =
                build_multiplication_matrices_from_bs(lmb, dquot, bs, bs->ht,
                                                      leadmons[0], md,
                                                      bs->ht->nv, fc,
                                                      md->info_level, NULL, &rp,
                                                      &dmin);
            /* if(md->info_level){ */
            /*     fprintf(VERBSTREAM, "Mul Mat    %.2f sec\n", realtime() - rt_fglm); */
            /* } */
            mm->nthreads = md->nthrds;   /* all threads are used */
            fglm_gb_t *lexgb = shape_lexgb(mm, lmb, dquot, md, fc, *nlins_ptr,
                                           linvars, lineqs_ptr[0], squvars,
                                           print_gb == 3);
            if (lexgb == NULL) {
                lexgb = fglm_classic(mm, FGLM_ORDER_LEX, &rp, dmin, md);
            }
            mm_rows_clear(&rp);
            if(lexgb == NULL){
                fprintf(ERRSTREAM, "FGLM failed.\n");
                *success = 0;
            } else if (gens->lexgb_res != NULL) {
                lexgb_res_set(gens->lexgb_res, lexgb, NULL, 0);
                lexgb = NULL;
            } else {
                output_timer_t ot;
                output_timer_start(&ot);
                FILE *of = (files->out_file != NULL) ?
                    fopen(files->out_file, "ab") : OUTSTREAM;
                if (print_gb == PRINT_LEX_DEFAULT) {
                    print_lex_basis_default(of, lexgb, gens->vnames, dquot);
                } else {
                    print_lex_basis(of, lexgb, gens->vnames, print_gb == 3);
                }
                if(files->out_file != NULL){
                    fclose(of);
                }
                output_timer_stop(files, &ot);
            }
            free_fglm_gb(lexgb);
            free_sp_multimat_fglm(mm);
        }
        if(print_gb==0){
            /* *bmatrix = build_matrixn_from_bs_trace(bdiv_xn, */
            /* 					 blen_gb_xn, */
            /* 					 bstart_cf_gb_xn, */
            /* 					 lmb, dquot, bs, bs->ht, */
            /* 					 leadmons[0], bs->ht->nv, */
            /* 					 fc, */
            /* 					 md->info_level); */
            md->fglm_rtime = realtime();
            md->fglm_ctime = cputime();
            print_fglm_header(VERBSTREAM,md);
            szmat_t dmin = 0;
            *bmatrix = build_matrixn_unstable_from_bs_trace(bdiv_xn,
                                                            blen_gb_xn,
                                                            bstart_cf_gb_xn,
                                                            bextra_nf,
                                                            blens_extra_nf,
                                                            bexps_extra_nf,
                                                            bcfs_extra_nf,
                                                            lmb, dquot, bs, bs->ht,
                                                            leadmons[0], md,
                                                            bs->ht->nv,
                                                            fc, unstable_staircase,
                                                            md->info_level,
                                                            files, &dmin);

            if(*bmatrix == NULL){
                *success = 0;
                *dim = 0;
                *dquot_ori = dquot;
                if(md->info_level > 1){
                    fprintf (VERBSTREAM,"------------------------------------------------------------------------------------------------------\n");
                }
                free(lmb);
                free_modular_step_basis(&bs, in_place);
                return NULL;
            }

            *bsz = bs->ht->nv - (*nlins_ptr); //nlins ;

            check_and_set_vars_squared_in_monomial_basis(squvars, lmb,
                                                         dquot, gens->nvars);
            *bparam = nmod_fglm_compute_trace_data(*bmatrix, fc, bs->ht->nv,
                                                   *bsz, *nlins_ptr, linvars,
                                                   lineqs_ptr[0], squvars,
                                                   dmin, md->info_level, bdata_fglm,
                                                   bdata_bms, success, md);
            if (*bparam == NULL) {
                *success = 0;
                *dim = 0;
                *dquot_ori = dquot;
                free(lmb);
                free_modular_step_basis(&bs, in_place);
                return NULL;
            }
            if((*bparam)->degelimpol != dquot){
                /* not in shape position */
                /* reset times for change of order */
                md->fglm_ctime = cputime();
                md->fglm_rtime = realtime();
                param_t **test_nmod_param =
                    (param_t **)malloc(sizeof(param_t *));
                /* the second call allocates its own fglm data */
                free_fglm_data(*bdata_fglm);
                *bdata_fglm = NULL;
                free_fglm_bms_data(*bdata_bms);
                *bdata_bms = NULL;
                *test_nmod_param =
                    nmod_fglm_compute_trace_data(*bmatrix, fc, bs->ht->nv,
                                                 *bsz, *nlins_ptr, linvars,
                                                 lineqs_ptr[0], squvars,
                                                 dmin, 0, bdata_fglm, bdata_bms,
                                                 success, md);
                if(*test_nmod_param == NULL){
                    *success = 0;
                } else {
                    int boo = equal_param(*bparam, *test_nmod_param);
                    if ((*test_nmod_param)->degelimpol == dquot) {
                        /* shape position
                           replace with the new parametrizations
                           necessarily correct */
                        free_fglm_param(bparam[0]);
                        *bparam = *test_nmod_param;
                        /* the failure of the first run came from
                           unlucky random vectors */
                        *success = 1;
                    } else {
                        if(boo == 0) {
                            /* both parametrizations might be incorrect */
                            *success = 0;
                        }
                        free_fglm_param(test_nmod_param[0]);
                    }
                }
                free(test_nmod_param);
            }
            if (*success == 0 && gens->field_char == 0
                && gens->sep_status == SEP_NONE
                && gens->change_var_order == -1
                && gens->linear_form_base_coef == 0) {
                gens->sep_status = SEP_FAILED;
                if (gens->sep_search) {
                    int32_t *c = calloc(bs->ht->nv, sizeof(int32_t));
                    int32_t v = -1;
                    int found = find_separating_element(bs, lmb, dquot, fc,
                                                        &v, c, &(gens->sep_nsols),
                                                        md->info_level);
                    gens->sep_matnterms_ori = md->mat_nterms;
                    if (found == 1) {
                        gens->sep_var = v;
                        gens->sep_status = SEP_VAR;
                        free(c);
                    } else if (found == 2) {
                        gens->sep_form = c;
                        gens->sep_status = SEP_FORM;
                    } else {
                        free(c);
                    }
                }
            }
        }
        if (gens->sep_status == SEP_APPLIED) {
            gens->sep_matnterms = md->mat_nterms;
        }
        *dim = 0;
        *dquot_ori = dquot;
        free_modular_step_basis(&bs, in_place);
        return lmb;
    }
    else{
        if(PRINT_LEX_GB(print_gb) && gens->lexgb_res != NULL){
            lexgb_res_set(gens->lexgb_res, NULL, NULL, 1);
        } else if(PRINT_LEX_GB(print_gb)){
            /* positive dimension: same output as the default call */
            output_timer_t ot;
            output_timer_start(&ot);
            FILE *of = (files->out_file != NULL) ?
                fopen(files->out_file, "ab") : OUTSTREAM;
            fprintf(of, "[1, %d, -1, []]:\n", gens->nvars);
            if(files->out_file != NULL){
                fclose(of);
            }
            output_timer_stop(files, &ot);
        }
        *dim  = 1;
        *dquot_ori = -1;
        free_modular_step_basis(&bs, in_place);
        return NULL;
    }
}




static void secondary_modular_steps(sp_matfglm_t **bmatrix,
				    int32_t **bdiv_xn,
				    int32_t **blen_gb_xn,
				    int32_t **bstart_cf_gb_xn,
				    long **bextra_nf,
				    int32_t **blens_extra_nf,
				    int32_t **bexps_extra_nf,
				    int32_t **bcfs_extra_nf,

				    nvars_t *bnlins,
				    nvars_t **blinvars,
				    uint32_t **blineqs,
				    nvars_t **bsquvars,

				    fglm_data_t **bdata_fglm,
				    fglm_bms_data_t **bdata_bms,

				    int32_t *num_gb,
				    int32_t **leadmons_ori,
				    int32_t **leadmons_current,

				    uint64_t bsz,
				    param_t **nmod_params,
				    /* trace_t **btrace, */
				    bs_t *bs_qq,
				    md_t *st,
				    const uint32_t fc,
				    const int32_t unstable_staircase,
				    int info_level,
				    bs_t **bs,
				    int32_t *lmb_ori,
				    int32_t dquot_ori,
				    primes_t *lp,
				    data_gens_ff_t *gens,
				    double *stf4,
				    const long nbsols,
				    const long degelim,
				    uint32_t *bad_primes,
                    trace_det_fglm_mat_t trace_det) {
    st->info_level  = 0;
    st->f4_qq_round = 2;

    double rt = realtime();
    /* tracing phase */
    len_t i;

    /* F4 and FGLM are run using a single thread */
    /* st->nthrds is reset to its original value afterwards */
    const int nthrds = st->nthrds;
    st->nthrds = 1;
    for(nvars_t i = 0; i < st->nprimes; i++){
      bad_primes[i] = 0;
    }
    trace_det->f4_batch = trace_det->mat_lifted < 2
      || trace_det->lin_lifted < 2;
#pragma omp parallel for num_threads(nthrds)  \
    private(i) schedule(static)
    for (i = 0; i < st->nprimes; ++i){
      if (trace_det->f4_batch) {
        /* each thread has its own error flag, core_gba sets it */
        int32_t error = 0;
        bs[i] = core_gba(bs_qq, st, &error, lp->p[i]);
        *stf4 = realtime()-rt;
        /* printf("F4 trace timing %13.2f\n", *stf4); */

        if (error > 0) {
            if (bs[i] != NULL) {
                free(bs[i]);
                bs[i] = NULL;
            }
            /* nmod_params[i] is kept for the next primes of this thread:
             * the parametrization of a bad prime is not used */
            bad_primes[i] = 1;
            continue;
        }
        int32_t lml = bs[i]->lml;
        if (st->nev > 0) {
            int32_t j = 0;
            for (len_t k = 0; k < bs[i]->lml; ++k) {
                if (bs[i]->ht->ev[bs[i]->hm[bs[i]->lmps[k]][OFFSET]][0] == 0) {
                    bs[i]->lm[j]   = bs[i]->lm[k];
                    bs[i]->lmps[j] = bs[i]->lmps[k];
                    ++j;
                }
            }
            lml = j;
        }
        if(lml != num_gb[i]){
            if (bs[i] != NULL) {
                free_basis_and_only_local_hash_table_data(&(bs[i]));
            }
            /* nmod_params[i] = NULL; */
            bad_primes[i] = 1;
            continue;
            /* return; */
        }
        get_lm_from_bs_trace(bs[i], bs[i]->ht, leadmons_current[i]);
      }
      if (trace_det->mat_lifted == 2 && trace_det->lin_lifted == 2) {
        compute_modular_linear_forms(bnlins[i], bs_qq->ht->nv + 1, blineqs[i],
                                   trace_det->mpz_linear_forms, lp->p[i]);
        compute_modular_matrix(bmatrix[i], trace_det, lp->p[i]);
    } else {
      if (equal_staircase(leadmons_current[i], leadmons_ori[i], num_gb[i],
                          num_gb[i], bs[i]->ht->nv)) {

          set_linear_poly(bnlins[i], blineqs[i], blinvars[i], bs[i]->ht,
                    leadmons_current[i], bs[i]);
	    /* build_matrixn_from_bs_trace_application(bmatrix[i], */
	    /* 					    div_xn[i], */
	    /* 					    len_gb_xn[i], */
	    /* 					    start_cf_gb_xn[i], */
	    /* 					    lmb_ori, dquot_ori, bs[i], bs[i]->ht, */
	    /* 					    leadmons_ori[i], bs[i]->ht->nv, */
	    /* 					    lp->p[i]); */
	       build_matrixn_unstable_from_bs_trace_application(bmatrix[i],
							     bdiv_xn[i],
							     blen_gb_xn[i],
							     bstart_cf_gb_xn[i],
							     bextra_nf[i],
							     blens_extra_nf[i],
							     bexps_extra_nf[i],
							     bcfs_extra_nf[i],
							     lmb_ori, dquot_ori, bs[i], bs[i]->ht,
							     leadmons_ori[i], st, bs[i]->ht->nv,
							     lp->p[i],i);
        }
        else{
            bad_primes[i] = 1;
            }
     }
        /* bmatrix[i] is the one of a previous prime */
        if(bad_primes[i] == 0
           && nmod_fglm_compute_apply_trace_data(bmatrix[i], lp->p[i],
                                              nmod_params[i],
                                              bs_qq->ht->nv,
                                              bsz,
                                              bnlins[i], blinvars[i], blineqs[i],
                                              bsquvars[i],
                                              bdata_fglm[i],
                                              bdata_bms[i],
                                              nbsols,
                                              degelim,
                                              info_level,
                                              st)){
                bad_primes[i] = 1;
            }
        if (bs[i] != NULL) {
            free_basis_and_only_local_hash_table_data(&(bs[i]));
        }
    }
  st->nthrds = nthrds;
}

/* threshold for the multi-modular steps on the original system */
#define SEP_DENSE_RATIO 1.2

/* Multi-modular steps when a separating linear form t was added with an
 * extra variable: when the F4 matrices for the system with t are much
 * larger than those for the original system, the tracer is run on the
 * original system and the parametrization is computed from the
 * multiplication matrix by t (see sep_dense_param), without the extra
 * variable. */
typedef struct {
  bs_t *bs_qq;      /* original system */
  md_t *st;         /* its tracer */
  int32_t num_gb;   /* number of elements of its Groebner bases */
  int32_t *lm;      /* their leading monomials */
  int32_t *lmb;     /* their staircase */
  long dquot;
  long degelim;     /* degrees of the minimal polynomial of the form */
  long degsqfr;     /* and of its squarefree part */
  const int32_t *form;
} sep_dense_t;

static void sep_dense_clear(sep_dense_t *sd) {
  if (sd->bs_qq != NULL) {
    free_basis(&(sd->bs_qq));
    free(sd->bs_qq);
  }
  if (sd->st != NULL) {
    free_trace(&(sd->st->tr));
    free(sd->st);
  }
  free(sd->lm);
  free(sd->lmb);
  sd->bs_qq = NULL;
  sd->st = NULL;
  sd->lm = NULL;
  sd->lmb = NULL;
}

/* Learns the tracer of the original system (gens without its last
 * generator, the linear form, and its last variable) modulo prime, and
 * checks that the parametrization computed from its Groebner basis is
 * param, computed with the extra variable. Returns the number of terms of
 * the Groebner basis of the original system, or 0 if it cannot be used. */
static int64_t sep_dense_init(sep_dense_t *sd, data_gens_ff_t *gens,
                              param_t *param, uint32_t prime,
                              int32_t ht_size, int32_t nr_threads,
                              int32_t max_nr_pairs, int32_t reset_ht,
                              int32_t la_option, int32_t use_signatures,
                              int32_t pbm_file) {
  sd->bs_qq = NULL;
  sd->st = NULL;
  sd->lm = NULL;
  sd->lmb = NULL;
  sd->form = gens->sep_form;

  int32_t nr_vars = gens->nvars - 1;
  int32_t nr_gens = gens->ngens - 1;
  const int32_t nva = gens->nvars;
  int64_t len = 0;
  for (int32_t i = 0; i < nr_gens; ++i) {
    len += gens->lens[i];
  }
  int32_t *exps = malloc((unsigned long)len * nr_vars * sizeof(int32_t));
  for (int64_t j = 0; j < len; ++j) {
    if (gens->exps[j * nva + nr_vars] != 0) {
      free(exps);
      return 0;
    }
    memcpy(exps + j * nr_vars, gens->exps + j * nva,
           (unsigned long)nr_vars * sizeof(int32_t));
  }

  uint32_t field_char = 0;
  int32_t mon_order = 0, elim_block_len = 0, nr_nf = 0, reduce_gb = 1;
  int32_t truncate_lifting = 0, info_level = 0;
  int *invalid_gens = NULL;
  md_t *st = allocate_meta_data();
  sd->st = st;
  if (validate_input_data(&invalid_gens, gens->mpz_cfs, gens->lens,
                          &field_char, &mon_order, &elim_block_len, &nr_vars,
                          &nr_gens, &nr_nf, &ht_size, &nr_threads,
                          &max_nr_pairs, &reset_ht, &la_option,
                          &use_signatures, &reduce_gb, &truncate_lifting,
                          &info_level) == -1
      || check_and_set_meta_data_trace(st, gens->lens, exps, gens->mpz_cfs,
                                       invalid_gens, field_char, mon_order,
                                       elim_block_len, nr_vars, nr_gens,
                                       nr_nf, ht_size, nr_threads,
                                       max_nr_pairs, reset_ht, la_option,
                                       use_signatures, reduce_gb,
                                       (uint32_t)1 << 30, nr_threads,
                                       pbm_file, 0, info_level)) {
    free(invalid_gens);
    free(exps);
    free(st);
    sd->st = NULL;
    return 0;
  }
  sd->bs_qq = initialize_basis(st, NULL);
  import_input_data(sd->bs_qq, st, 0, st->ngens_input, gens->lens, exps,
                    gens->mpz_cfs, invalid_gens);
  free(invalid_gens);
  free(exps);
  calculate_divmask(sd->bs_qq->ht);
  sort_r(sd->bs_qq->hm, (unsigned long)sd->bs_qq->ld, sizeof(hm_t *),
         initial_input_cmp, sd->bs_qq->ht);
  remove_content_of_initial_basis(sd->bs_qq);

  /* learning */
  st->print_gb = 0;
  st->f4_qq_round = 1;
  int32_t error = 0;
  const double rt = realtime();
  bs_t *bs = core_gba(sd->bs_qq, st, &error, prime);
  st->learning_rtime = realtime() - rt;
  if (bs == NULL || error > 0) {
    free(bs);
    sep_dense_clear(sd);
    return 0;
  }
  int64_t nterms = 0;
  for (len_t i = 0; i < bs->lml; ++i) {
    nterms += bs->hm[bs->lmps[i]][LENGTH];
  }
  sd->num_gb = bs->lml;
  sd->lm = get_lm_from_bs(bs, bs->ht);
  sd->dquot = 0;
  if (has_dimension_zero(bs->lml, nr_vars, sd->lm)) {
    sd->lmb = monomial_basis(bs->lml, nr_vars, sd->lm, &(sd->dquot));
  }
  sd->degelim = param->degelimpol;
  sd->degsqfr = param->degsqfrelimpol;
  int ok = sd->lmb != NULL && sd->degsqfr == param->elim->length - 1;
  if (ok) {
    sep_mulmat_t mm;
    ok = sep_mulmat_init(&mm, bs, sd->lmb, sd->dquot, prime);
    if (ok) {
      param_t *par = allocate_fglm_param(prime, gens->nvars);
      ok = sep_dense_param(par, &mm, sd->form, sd->degelim, sd->degsqfr) == 0
        && nmod_poly_equal(par->elim, param->elim);
      for (int32_t v = 0; ok && v < nr_vars; ++v) {
        ok = nmod_poly_equal(par->coords[v], param->coords[v]);
      }
      free_fglm_param(par);
      sep_mulmat_clear(&mm);
    }
  }
  free_basis_without_hash_table(&bs);
  if (!ok) {
    sep_dense_clear(sd);
    return 0;
  }
  return nterms;
}

static void sep_dense_modular_steps(sep_dense_t *sd, param_t **nmod_params,
                                    const primes_t *lp, uint32_t *bad_primes,
                                    const len_t nprimes, double *stf4) {
  md_t *st = sd->st;
  st->info_level = 0;
  st->f4_qq_round = 2;
  const int nthrds = st->nthrds;
  const int32_t nv = st->nvars;
  st->nthrds = 1;
  double rt = realtime();
  len_t i;
#pragma omp parallel for num_threads(nthrds) private(i) schedule(static)
  for (i = 0; i < nprimes; ++i) {
    bad_primes[i] = 1;
    int32_t error = 0;
    bs_t *bs = core_gba(sd->bs_qq, st, &error, lp->p[i]);
    *stf4 = realtime() - rt;
    if (bs == NULL || error > 0) {
      free(bs);
      continue;
    }
    if (bs->lml == sd->num_gb) {
      int32_t *lm = malloc((unsigned long)sd->num_gb * nv * sizeof(int32_t));
      get_lm_from_bs_trace(bs, bs->ht, lm);
      if (memcmp(lm, sd->lm, (unsigned long)sd->num_gb * nv * sizeof(int32_t)) == 0) {
        sep_mulmat_t mm;
        if (sep_mulmat_init(&mm, bs, sd->lmb, sd->dquot, lp->p[i])) {
          bad_primes[i] = sep_dense_param(nmod_params[i], &mm, sd->form,
                                          sd->degelim, sd->degsqfr);
          sep_mulmat_clear(&mm);
        }
      }
      free(lm);
    }
    free_basis_and_only_local_hash_table_data(&bs);
  }
  st->nthrds = nthrds;
}

/* returns 1 if the parametrization can be split, otherwise returns 0*/
int is_splittable(param_t **nmod_params, const int fc){
    nmod_poly_t gcd;
    nmod_poly_init(gcd, fc);
    for(int i = 0; i < nmod_params[0]->nvars - 1; i++){
        if(!nmod_poly_is_zero(nmod_params[0]->coords[i])){
            nmod_poly_gcd(gcd, nmod_params[0]->elim, nmod_params[0]->coords[i]);
            long deg = nmod_poly_degree(gcd);
            if(deg > 0){
                nmod_poly_clear(gcd);
                return 1;
            }
        }
    }
    nmod_poly_clear(gcd);
    return 0;
}


static inline int is_lucky_matmul_prime_ui(uint32_t prime,
        trace_det_fglm_mat_t trace_det) {
  if (trace_det->mat_lifted < 2) {
    return 0;
  }
  for (uint32_t i = 0; i < trace_det->nrows; i++) {
    if (mpz_fdiv_ui(trace_det->mat_denoms[i], prime) == 0) {
      return 1;
    }
  }
  return 0;
}


static void free_msolve_trace_qq_secondary_data(
        trace_det_fglm_mat_t trace_det, mpz_t modulus, mpz_t prod_crt, mpq_t result,
        mpq_t test, mpz_t rnum, mpz_t rden, mpz_upoly_t numer, mpz_upoly_t denom,
        int16_t *check_lift, mpz_t guessed_num, mpz_t guessed_den, int *is_lifted,
        rrec_data_t recdata){
    trace_det_clear(trace_det);
    mpz_clear(modulus);
    mpz_clear(prod_crt);
    mpq_clear(result);
    mpq_clear(test);
    mpz_clear(rnum);
    mpz_clear(rden);
    mpz_upoly_clear(numer);
    mpz_upoly_clear(denom);
    free(check_lift);
    mpz_clear(guessed_num);
    mpz_clear(guessed_den);
    free(is_lifted);
    free_rrec_data(recdata);
}

static void free_msolve_trace_qq_initial_data(int *invalid_gens, md_t *st, primes_t *lp,
        bs_t *bs_qq, bs_t **bs, param_t **nmod_params, uint32_t *bad_primes,
        sp_matfglm_t **bmatrix, int32_t **bdiv_xn, int32_t **blen_gb_xn,
        int32_t **bstart_cf_gb_xn, long**bextra_nf, int32_t **blens_extra_nf,
        int32_t **bexps_extra_nf, int32_t **bcfs_extra_nf, fglm_data_t **bdata_fglm,
        fglm_bms_data_t **bdata_bms, int32_t *num_gb, int32_t **leadmons_ori,
        int32_t **leadmons_current, nvars_t *bnlins, nvars_t **blinvars,
        nvars_t *linvars, uint32_t **lineqs_ptr, nvars_t **bsquvars, nvars_t *squvars,
        int32_t *lmb_ori, uint32_t field_char){
    free(invalid_gens);
    free_lucky_primes(&lp);
    free(lp);
    if(field_char == 0){
        free_basis(&(bs_qq));
        free(bs_qq);
    }
    for (int i = 0; i < st->nthrds; ++i) {
        if(bmatrix[i] != NULL){
            free_sp_mat_fglm(bmatrix[i]);
        }
        free(bdiv_xn[i]);
        free(bstart_cf_gb_xn[i]);
        free(blen_gb_xn[i]);
        free(bextra_nf[i]);
        free(blens_extra_nf[i]);
        free(bexps_extra_nf[i]);
        free(bcfs_extra_nf[i]);
        if(bdata_fglm[i] != NULL){
            free_fglm_data(bdata_fglm[i]);
        }
        if(bdata_bms[i] != NULL){
            free_fglm_bms_data(bdata_bms[i]);
        }
        if(nmod_params[i] != NULL){
            free_fglm_param(nmod_params[i]);
        }
        free(leadmons_ori[i]);
        free(leadmons_current[i]);
        free(lineqs_ptr[i]);
        if (i > 0) {
            free(blinvars[i]);
            free(bsquvars[i]);
        }
      if (bs[i] != NULL) {
        free_basis(&(bs[i]));
        free(bs[i]);
      }
    }
    free_trace(&(st->tr));
    free(st);
    free(bs);
    free(nmod_params);
    free(bad_primes);
    free(bmatrix);
    free(bdiv_xn);
    free(blen_gb_xn);
    free(bstart_cf_gb_xn);
    free(bextra_nf);
    free(blens_extra_nf);
    free(bexps_extra_nf);
    free(bcfs_extra_nf);
    free(bdata_fglm);
    free(bdata_bms);
    free(num_gb);
    free(leadmons_ori);
    free(leadmons_current);
    free(bnlins);
    free(blinvars);
    free(linvars);
    free(lineqs_ptr);
    free(bsquvars);
    free(squvars);
    free(lmb_ori);
}

void update_initial_primes(primes_t **binit_primes, uint32_t fc){
    if((*binit_primes) == NULL){
        (*binit_primes) = (primes_t *)malloc(sizeof(primes_t));
        (*binit_primes)->old = 0;
        (*binit_primes)->ld = 1;
        (*binit_primes)->p = (uint32_t *)malloc((unsigned long)((*binit_primes)->ld) * sizeof(uint32_t));
        (*binit_primes)->p[0] = fc;
    }
    else{
        (*binit_primes)->old = (*binit_primes)->ld;
        (*binit_primes)->ld++;
        (*binit_primes)->p = (uint32_t *)realloc((*binit_primes)->p,
                (unsigned long)((*binit_primes)->ld) * sizeof(uint32_t));
        (*binit_primes)->p[(*binit_primes)->ld - 1] = fc;
    }
}

int is_member(uint32_t fc, primes_t *init_primes){
    if(init_primes == NULL){
        return 0;
    }
    for(unsigned long int i = 0; i < init_primes->ld; i++){
        if(fc == init_primes->p[i]){
            return 1;
        }
    }
    return 0;
}

/*

  - returns 0 if computation is ok.
  => GB = [1] dim =0 dquot = 0
  => Positive dimension dim > 0
  => Dimension zero + computation that was done. dim=0 dquot > 0

  - returns 1 if computation failed
  => Dimension 0 => not in generic position

  - returns 2 if requires more genericity.
  => (all the squares are not under the staircase)

  - returns 3 if computation with a random linear form succeeded
  => charac 0 + requires a non random linear form now

  - returns 4 if probabilistic F4 yields dim > 0 while it is
  known to satisfy dim = 0
  or returns dim = 0 with a wrong (too large) degree

  - returns -2 if charac > 0

  - returns -3 if meta data are not correct

  - renvoie -4 if bad prime
*/

int msolve_trace_qq(mpz_param_t *mpz_paramp,
                    param_t **nmod_param,
                    int *dim_ptr,
                    long *dquot_ptr,
                    int *minpolydeg_ptr,
                    int *is0dim_ptr,
                    data_gens_ff_t *gens,
                    int32_t ht_size, //initial_hts,
                    int32_t unstable_staircase,
                    int32_t nr_threads,
                    int32_t max_nr_pairs,
                    int32_t elim_block_len,
                    int32_t reset_ht,
                    int32_t la_option,
                    int32_t use_signatures,
                    int32_t lift_matrix,
                    int *to_split_ptr,
                    primes_t **binit_primes,
                    int32_t info_level,
                    int32_t print_gb,
                    int32_t pbm_file,
                    files_gb *files,
                    int round){

  const double rtstart = realtime();
  const int32_t *lens = gens->lens;
  const int32_t *exps = gens->exps;
  uint32_t field_char = gens->field_char;
  const void *cfs = gens->mpz_cfs;
  if (gens->field_char) {
    cfs = gens->cfs;
  } else {
    cfs = gens->mpz_cfs;
  }
  int mon_order = 0;
  int32_t nr_vars = gens->nvars;
  int32_t nr_gens = gens->ngens;
  int reduce_gb = 1;
  int32_t nr_nf = 0;
  const uint32_t prime_start = (uint32_t)(1) << 30;
  const int32_t nr_primes = nr_threads;
  /* initialize stuff */
  md_t *st = allocate_meta_data();

  int truncate_lifting = 0;
  int *invalid_gens = NULL;
  int res = validate_input_data(
      &invalid_gens, cfs, lens, &field_char, &mon_order, &elim_block_len,
      &nr_vars, &nr_gens, &nr_nf, &ht_size, &nr_threads, &max_nr_pairs,
      &reset_ht, &la_option, &use_signatures, &reduce_gb,
      &truncate_lifting, &info_level);

  /* all data is corrupt */
  if (res == -1) {
    fprintf(ERRSTREAM, "Invalid input generators, msolve now terminates.\n");
    free(st);
    free(invalid_gens);
    return -3;
  }
  /* checks and set all meta data. if a nonzero value is returned then
   * some of the input data is corrupted. */

  if (check_and_set_meta_data_trace(
          st, lens, exps, cfs, invalid_gens, field_char, mon_order,
          elim_block_len, nr_vars, nr_gens, nr_nf, ht_size, nr_threads,
          max_nr_pairs, reset_ht, la_option, use_signatures, reduce_gb,
          prime_start, nr_primes, pbm_file, 0 /*truncate_lifting */,
          info_level)) {
    free(st);
    free(invalid_gens);
    return -3;
  }
  st->elim_drl = gens->elim_drl;

  /* lucky primes */
  primes_t *lp = (primes_t *)calloc(st->nthrds, sizeof(primes_t));

  /*******************
   * initialize basis
   *******************/
  bs_t *bs_qq = initialize_basis(st, NULL);
  /* read in ideal, move coefficients to integers */
  import_input_data(bs_qq, st, 0, st->ngens_input, lens, exps, cfs,
                    invalid_gens);
  free(invalid_gens);
  invalid_gens = NULL;

  print_initial_statistics(VERBSTREAM, st);

  /* for faster divisibility checks, needs to be done after we have
   * read some input data for applying heuristics */
  calculate_divmask(bs_qq->ht);

  /* the signature-based F4 takes the generators in their given order,
   * the order of the indices of the signatures follows the input as
   * read; the plain F4 sorts the initial elements, smallest lead term
   * first (gebauer-1988 §4.6) */
  {
      const int sig_run = (gens->field_char == 0)
          ? (use_signatures > 0)
          : (use_signatures != 0
              && gens->field_char > 2
              && gens->field_char < ((uint64_t)1 << 31)
              && !is_gf2_ext(gens->field_char) && st->mo == 0
              && st->nev == 0);
      if (!sig_run) {
          sort_r(bs_qq->hm, (unsigned long)bs_qq->ld, sizeof(hm_t *), initial_input_cmp,
                 bs_qq->ht);
      }
  }
  if (gens->field_char == 0) {
    remove_content_of_initial_basis(bs_qq);
    /* generate lucky prime numbers */
    generate_lucky_primes(lp, bs_qq, st->prime_start, st->nthrds);
  } else {
    lp->old = 0;
    lp->ld = 1;
    lp->p = calloc(1, sizeof(uint32_t));
    normalize_initial_basis(bs_qq, st->fc);
  }

  /* generate array to store modular bases */
  bs_t **bs = (bs_t **)malloc((unsigned long)st->nthrds * sizeof(bs_t *));

  param_t **nmod_params =
      (param_t **)malloc((unsigned long)st->nthrds * sizeof(param_t *));

  uint32_t *bad_primes = calloc((unsigned long)st->nthrds, sizeof(uint32_t));

  uint32_t prime = 0;
  uint32_t primeinit = 0;
  /* max prime "lprime" : this is previous_prime(1303905301) */
  uint32_t lprime = 1303905299;
  /* choose next_prime of some random number between 1<<30 and 1303905301 */
  /* (roughly, there are ~ 10**7 such primes) */
  prime = next_prime(rand() % (1303905301 - (1 << 30) + 1) + (1 << 30));
  while (gens->field_char == 0 && (is_lucky_prime_ui(prime, bs_qq) || is_member(prime, (*binit_primes)))) {
    prime = next_prime(rand() % (1303905301 - (1 << 30) + 1) + (1 << 30));
  }
  primeinit = prime;
  lp->p[0] = primeinit;
  if(info_level && gens->field_char == 0){
      fprintf(VERBSTREAM, "Initial prime is %d\n", lp->p[0]);
  }

  if (gens->field_char) {
    lp->p[0] = gens->field_char;
  }
  update_initial_primes(binit_primes, lp->p[0]);
  sp_matfglm_t **bmatrix =
      (sp_matfglm_t **)malloc(st->nthrds * sizeof(sp_matfglm_t *));

  int32_t **bdiv_xn = (int32_t **)malloc(st->nthrds * sizeof(int32_t *));
  int32_t **blen_gb_xn = (int32_t **)malloc(st->nthrds * sizeof(int32_t *));
  int32_t **bstart_cf_gb_xn = (int32_t **)malloc(st->nthrds * sizeof(int32_t *));
  long **bextra_nf = (long **)malloc(st->nthrds * sizeof(long *));
  int32_t **blens_extra_nf = (int32_t **)malloc(st->nthrds * sizeof(int32_t *));
  int32_t **bexps_extra_nf = (int32_t **)malloc(st->nthrds * sizeof(int32_t *));
  int32_t **bcfs_extra_nf = (int32_t **)malloc(st->nthrds * sizeof(int32_t *));

  fglm_data_t **bdata_fglm =
      (fglm_data_t **)malloc(st->nthrds * sizeof(fglm_data_t *));
  fglm_bms_data_t **bdata_bms =
      (fglm_bms_data_t **)malloc(st->nthrds * sizeof(fglm_bms_data_t *));
  int32_t *num_gb = (int32_t *)calloc(st->nthrds, sizeof(int32_t));
  int32_t **leadmons_ori = (int32_t **)malloc(st->nthrds * sizeof(int32_t *));
  int32_t **leadmons_current =
      (int32_t **)malloc(st->nthrds * sizeof(int32_t *));

  for(int i = 0; i < st->nthrds; i++){
      bs[i] = NULL;
      bdata_fglm[i] = NULL;
      bdata_bms[i] = NULL;
      bmatrix[i] = NULL;
      nmod_params[i] = NULL;
      bdiv_xn[i] = NULL;
      bstart_cf_gb_xn[i] = NULL;
      blen_gb_xn[i] = NULL;
      bextra_nf[i] = NULL;
      bexps_extra_nf[i] = NULL;
      blens_extra_nf[i] = NULL;
      bcfs_extra_nf[i] = NULL;
      leadmons_ori[i] = NULL;
      leadmons_current[i] = NULL;
  }
  uint64_t bsz = 0;

  int32_t nv = bs_qq->ht->nv;

  /* data for linear forms */
  nvars_t nlins = 0; /*number of linear forms*/
  nvars_t *bnlins = (nvars_t *)calloc(st->nthrds, sizeof(nvars_t));
  nvars_t **blinvars = (nvars_t **)calloc(
      st->nthrds, sizeof(nvars_t *)); /*indicates which variables are linear*/
  nvars_t *linvars = calloc(bs_qq->ht->nv, sizeof(nvars_t));
  blinvars[0] = linvars;
  uint32_t **lineqs_ptr =
      calloc(st->nthrds, sizeof(uint32_t *)); /*coeffs of linear forms*/

  /*data for squared variables*/
  nvars_t **bsquvars = (nvars_t **)calloc(st->nthrds, sizeof(nvars_t *));
  nvars_t *squvars = calloc(nr_vars - 1, sizeof(nvars_t));
  bsquvars[0] = squvars;

  int success = 1;
  int squares = 1;

  int32_t *lmb_ori = initial_modular_step(bmatrix, bdiv_xn, blen_gb_xn,
					  bstart_cf_gb_xn,
					  bextra_nf,
					  blens_extra_nf,
					  bexps_extra_nf,
					  bcfs_extra_nf,

					  &nlins, blinvars[0], lineqs_ptr,
					  squvars,

					  bdata_fglm, bdata_bms,

					  num_gb, leadmons_ori,

					  &bsz, nmod_params,
					  bs_qq, st,
					  lp->p[0], //prime,
					  unstable_staircase,
					  print_gb,
					  dim_ptr, dquot_ptr,
					  minpolydeg_ptr,
					  gens,
					  files,
					  &success);


  if (*is0dim_ptr == -1) {
      if (*dim_ptr == 0) {
          /* first run, detects that the ideal is 0-dim
             and save its degree */
          *is0dim_ptr= *dquot_ptr;
      }
  } else if (*dim_ptr > 0 || *is0dim_ptr < *dquot_ptr) {
      /* another run, detects that the ideal is positive-dimensional
         or has a wrong degree, too large */
      free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
          bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
          blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
          num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
          lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
      return 4;
  }
  if (gens->field_char == 0 && gens->rand_linear) {
    *minpolydeg_ptr = (*nmod_params)->degsqfrelimpol;
    free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
        bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
        blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
        num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
        lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
    return 3;
  }
  if (gens->sep_status == SEP_APPLIED && gens->sep_nsols > 0
      && *minpolydeg_ptr == -1) {
    /* degree of the squarefree part of the minimal polynomial of a random
       linear form, from the search for a separating element */
    *minpolydeg_ptr = gens->sep_nsols;
  }
  if (*dim_ptr == 0 && success && *dquot_ptr > 0 && print_gb == 0) {
    if (nmod_params[0]->degsqfrelimpol != *minpolydeg_ptr
        && nmod_params[0]->degelimpol != *dquot_ptr) {
      for (int i = 0; i < nr_vars - 1; i++) {
        if ((squvars[i] == 0) && round) {
          squares = 0;
          success = 0;
          break;
        }
      }
    }
  }

  (*mpz_paramp)->dim = *dim_ptr;
  (*mpz_paramp)->dquot = *dquot_ptr;

  if (lmb_ori == NULL || success == 0 || print_gb || gens->field_char) {
    if (print_gb) {
      free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
          bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
          blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
          num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
          lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
      return 0;
    }
    if (*dim_ptr == 0 && gens->field_char && success) {
      /* copy of parametrization */
      if (*dquot_ptr != 0) {
        param_t *par = allocate_fglm_param(gens->field_char, st->nvars);
        nmod_poly_set(par->elim, nmod_params[0]->elim);
        nmod_poly_set(par->denom, nmod_params[0]->denom);
        for (long j = 0; j <= st->nvars - 2; j++) {
          nmod_poly_set(par->coords[j], nmod_params[0]->coords[j]);
        }
        (*nmod_param) = par;
      }
      free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
          bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
          blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
          num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
          lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
      return 0;
    }
    if (*dim_ptr == 1) {
      if (info_level) {
        fprintf(VERBSTREAM, "Positive dimensional Grobner basis\n");
      }
      free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
          bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
          blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
          num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
          lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
      return 0;
    }
    if (*dquot_ptr == 0) {
      free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
          bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
          blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
          num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
          lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
      return 0;
    }
    if (*dquot_ptr > 0) {
      if (success && *minpolydeg_ptr == (*nmod_params)->degsqfrelimpol) {
	/* same degree as with a random linear form */
	free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
          bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
          blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
          num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
          lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
	return 0;
      } else {
	free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
          bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
          blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
          num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
          lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
	if (*minpolydeg_ptr == -1 && squares == 0) {
	  return 2;
	} else {
	  return 1;
	}
      }
    }
  }

  /* separating linear form with an extra variable: if the F4 matrices
     with the extra variable have more than SEP_DENSE_RATIO times more terms
     than for the original system (in the run which found the linear form),
     the multi-modular steps use the original system. These counts do not
     depend on the machine, so neither does the choice; the output does not
     depend on it either. */
  sep_dense_t sd;
  sd.bs_qq = NULL;
  sd.st = NULL;
  sd.lm = NULL;
  sd.lmb = NULL;
  int dense = 0;
  sp_matfglm_t *dmat = NULL;
  if (gens->sep_status == SEP_APPLIED && gens->sep_form != NULL
      && gens->linear_form_base_coef > 0 && lift_matrix == 0) {
    const int force = gens->sep_dense == 2;
    const int larger = gens->sep_matnterms
      > SEP_DENSE_RATIO * gens->sep_matnterms_ori;
    if (info_level) {
      fprintf(VERBSTREAM, "\nF4 matrices with the linear form: %ld terms; "
              "without: %ld terms\n", (long)gens->sep_matnterms,
              (long)gens->sep_matnterms_ori);
    }
    if (gens->sep_dense != 1 && (force || larger)) {
      double rt = realtime();
      /* learns the tracer of the original system and checks the
         parametrization from the multiplication matrix at primeinit */
      dense = sep_dense_init(&sd, gens, nmod_params[0], primeinit,
                             ht_size, nr_threads, max_nr_pairs,
                             reset_ht, la_option, use_signatures,
                             pbm_file) > 0;
      if (info_level) {
        if (dense) {
          fprintf(VERBSTREAM, "Multi-modular steps on the original system, "
                  "parametrizations from the multiplication matrix (%.2f sec)\n",
                  realtime() - rt);
        } else {
          fprintf(VERBSTREAM, "Parametrizations from the multiplication matrix "
                  "not applicable (%.2f sec)\n", realtime() - rt);
        }
      }
      if (!dense) {
        sep_dense_clear(&sd);
      } else {
        /* no witness coefficients of the multiplication matrix */
        dmat = calloc(1, sizeof(sp_matfglm_t));
        dmat->ncols = *dquot_ptr;
        dmat->nrows = 0;
      }
    }
  }

  *to_split_ptr = is_splittable(nmod_params, lp->p[0]);
  /* duplicate data for multi-threaded multi-mod computation */
  duplicate_data_mthread_trace(st->nthrds, bs_qq, st, num_gb,
                              leadmons_ori, leadmons_current,
                               bdata_bms, bdata_fglm,
                               bstart_cf_gb_xn, blen_gb_xn, bdiv_xn,
			       bextra_nf,blens_extra_nf,bexps_extra_nf,bcfs_extra_nf,
			       bmatrix,
                               nmod_params, nlins, bnlins,
                               blinvars, lineqs_ptr,
                               bsquvars);
  normalize_nmod_param(nmod_params[0]);


  /* the p-adic lifting (see hensel.c) does not use the buffers of the
   * usual lifting, which are then not preallocated: 28 D^2 bytes, 470 MB
   * on katsura 13 */
  const int prealloc = gens->lifting == 1 || gens->ngens < gens->nvars;
  initialize_mpz_param(*mpz_paramp, nmod_params[0], prealloc);

  // attention les longueurs des mpz_param sont fixees par nmod_params[0]
  // dans des cas exceptionnels, ca peut augmenter avec un autre premier.

  /* data for rational reconstruction of trace and det of mult. mat. */
  trace_det_fglm_mat_t trace_det;
  uint32_t detidx = 0;
  int32_t tridx = 15 * (nmod_params[0]->elim->length - 1) / 16;
  while (nmod_params[0]->elim->coeffs[tridx] == 0 && tridx > 0) {
    tridx--;
  }
  detidx = 1 * (nmod_params[0]->elim->length - 1) / 16;
  while (nmod_params[0]->elim->coeffs[detidx] == 0 &&
         detidx < nmod_params[0]->elim->length - 2) {
    detidx++;
  }
  trace_det_initset(trace_det, nmod_params[0]->elim->coeffs[tridx],
                    nmod_params[0]->elim->coeffs[detidx], tridx, detidx,
                    dense ? &dmat : bmatrix, lift_matrix, nlins, nv,
                    lineqs_ptr, 4*st->nthrds,
                    lp->p[0]);
  if (dense) {
    /* no multiplication matrix to lift */
    trace_det->mat_lifted = 2;
  }
  /********************************************************************/

  mpz_t modulus;
  mpz_init_set_ui(modulus, primeinit);
  mpz_t prod_crt;
  mpz_init_set_ui(prod_crt, primeinit);

  mpq_t result, test;
  mpq_init(result);
  mpq_init(test);
  mpz_t rnum, rden; /* num and den of reconstructed rationals */
  mpz_init(rnum);
  mpz_set_ui(rnum, 0);
  mpz_init(rden);
  mpz_set_ui(rden, 1);
  param_images_t images;
  param_images_init(images, *mpz_paramp);
  param_images_add(images, nmod_params[0], primeinit);
  vec_wit_t vec_wit;
  vec_wit_init(vec_wit, nmod_params[0]->elim, tridx, detidx);

  deg_t nsols = (*mpz_paramp)->nsols;
  /* degree of the minimal polynomial on the first prime: length of the
   * sequences on the other ones (early termination of sparse-FGLM) */
  const long degelim0 = nmod_params[0]->degelimpol;

  mpz_upoly_t numer;
  mpz_upoly_init2(numer, (nsols + 1), prealloc ? 32 * (nsols + 1) : 0);
  numer->length = nsols + 1;

  mpz_upoly_t denom;
  mpz_upoly_init2(denom, (nsols + 1), prealloc ? 64 * (nsols + 1) : 0);
  denom->length = nsols + 1;

  int16_t *check_lift = calloc(nsols+1, sizeof(int16_t));

  mpz_t guessed_den;
  mpz_init2(guessed_den, 32 * nsols);
  mpz_set_ui(guessed_den, 1);
  mpz_t guessed_num;
  mpz_init2(guessed_num, 32 * nsols);
  mpz_set_ui(guessed_num, 0);

  deg_t maxrec = 0;
  deg_t matrec = 0;
  deg_t oldmatrec_checked = 0;
  deg_t matrec_checked = 0;

  int rerun = 1, nprimes = 1, mcheck = 1;

  long nbadprimes = 0;

  int *is_lifted = calloc(nr_vars, sizeof(int));
  int mat_lifted = 0;
  int lin_lifted = 0;
  if(nlins == 0){
      lin_lifted = 2;
  }
  int nbdoit = 1;
  int doit = 1;
  int prdone = 0;
  int lpow2 = 1;
  int clog = 0;
  int br = 0;

  rrec_data_t recdata;
  initialize_rrec_data(recdata);

  /* elapsed times of the CRT and rational reconstruction, of the modular
   * runs (tmm, of which tmmf4 for F4), of Newton's iteration of the p-adic
   * lifting and of the checks */
  double strat = 0, tmm = 0, tmmf4 = 0, tnewton = 0, tchk = 0;
  /* number of primes of the modular runs */
  long nmm = 0;
  /* the timings of one modular run are printed once; header is 1 once
   * the multi-modular steps are announced, 2 for the p-adic ones */
  int shown = 0, header = 0;

  /* splitting of the solutions along equalities of coordinates, see
     splitting.c: the components are then lifted separately */
  split_data_t sp;
  split_params_clear(&(gens->split_params));
  int split = split_start(&sp, nmod_params[0], gens->split_mode, info_level);
  int nmismatch = 0;

  /* p-adic lifting (see hensel.c): batches of hensel_T primes, one per
   * thread, the first one made of the first prime and of the images of
   * the first multi-modular step, until the parametrization is checked */
  hensel_data_t hd, hc;
  hensel_data_init(&hd);
  /* the images computed beyond the batch: the first batch holds the first
   * prime, which leaves one */
  hensel_data_init(&hc);
  hensel_state_t hst;
  long hensel_T = gens->lifting != 1 && gens->ngens >= gens->nvars
    ? st->nthrds : 0;
  int hensel_chosen = 0;
  /* with probabilistic linear algebra (-l 42 or 44), F4 learns no
   * trace, so the cost model has no measure of the work of F4: the usual
   * lifting is used unless the p-adic one is forced */
  if (hensel_T > 0 && gens->lifting != 2 && st->laopt >= 40) {
    if (info_level) {
      fprintf(VERBSTREAM, "p-adic lifting not used: probabilistic linear "
              "algebra (option -l %d)\n", (int)st->laopt);
    }
    hensel_T = 0;
  }
  /* Newton's iteration needs simple roots: the parametrization, of the
   * radical, has degree the dimension of the quotient only when the ideal
   * is radical */
  const int nonradical = hensel_T > 0 && !split
    && nmod_params[0]->elim->length - 1 < *dquot_ptr;
  if (nonradical) {
    if (info_level) {
      fprintf(VERBSTREAM, "p-adic lifting not used: the ideal is not "
              "radical (%ld solutions, quotient of dimension %ld)\n",
              (long)(nmod_params[0]->elim->length - 1), *dquot_ptr);
    }
    hensel_T = 0;
  }
  /* the splitting along equalities of coordinates is preferred when it
   * applies */
  if (hensel_T > 0 && !split
      && hensel_state_init(&hst, gens, nmod_params[0])) {
    hensel_add_param(&hd, nmod_params[0]);
  } else {
    if (gens->lifting == 2 && !nonradical && info_level) {
      fprintf(VERBSTREAM, "p-adic lifting not applicable, usual lifting\n");
    }
    hensel_T = 0;
    if (!prealloc) {
      prealloc_mpz_param(*mpz_paramp, numer, denom);
    }
  }

  /* the first prime: learning F4, FGLM and setup of the lifting */
  const double tinit = realtime() - rtstart;
  while (rerun == 1 || mcheck == 1) {
    /* controls call to rational reconstruction */
    doit = ((prdone % nbdoit) == 0);

    /* generate lucky prime numbers */
    prime = next_prime(prime);
    if (prime >= lprime) {
      prime = next_prime(1 << 30);
    }
    lp->p[0] = prime;
    while (is_lucky_prime_ui(prime, bs_qq) || is_member(prime, (*binit_primes))) {
      prime = next_prime(prime);
      if (prime >= lprime) {
        prime = next_prime(1 << 30);
      }
      lp->p[0] = prime;
    }
    for (len_t i = 1; i < st->nthrds; i++) {
      prime = next_prime(prime);
      if (prime >= lprime) {
        prime = next_prime(1 << 30);
      }
      lp->p[i] = prime;
      if(trace_det->lift_matrix){
          while (is_lucky_prime_ui(prime, bs_qq) || prime == primeinit ||
             is_lucky_matmul_prime_ui(prime, trace_det)) {
              prime = next_prime(prime);
              if (prime >= lprime) {
                  prime = next_prime(1 << 30);
              }
              lp->p[i] = prime;
          }
      }
      else{
        while (is_lucky_prime_ui(prime, bs_qq) || prime == primeinit) {
          prime = next_prime(prime);
          if (prime >= lprime) {
            prime = next_prime(1 << 30);
          }
          lp->p[i] = prime;
        }
      }
    }
    prime = lp->p[st->nthrds - 1];

    double ca0 = realtime();
    double stf4 = 0;
    /* meta data of the F4 runs applying the trace, whose work is recorded
     * in the trace, for the cost model of hensel.c */
    md_t *const f4md = dense ? sd.st : st;
    if (dense) {
      sep_dense_modular_steps(&sd, nmod_params, lp, bad_primes, st->nprimes,
                              &stf4);
    } else
    secondary_modular_steps(bmatrix,
			    bdiv_xn,
			    blen_gb_xn,
			    bstart_cf_gb_xn,
			    bextra_nf,
			    blens_extra_nf,
			    bexps_extra_nf,
			    bcfs_extra_nf,

			    bnlins,
			    blinvars,
			    lineqs_ptr,
			    bsquvars,

			    bdata_fglm,
			    bdata_bms,
			    num_gb,
			    leadmons_ori,
			    leadmons_current,

			    bsz,
			    nmod_params, /* btrace, */
			    bs_qq, st,
			    field_char, unstable_staircase, 0, /* info_level, */
			    bs, lmb_ori, *dquot_ptr, lp,
			    gens, &stf4, nsols, degelim0, bad_primes,
                trace_det);
    double ca1 = realtime() - ca0;
    tmm += ca1;
    tmmf4 += stf4;
    nmm += st->nthrds;

    if (!shown) {
      shown = 1;
      if(info_level){
	    fprintf(VERBSTREAM,
		    "\n---------------- TIMINGS ----------------\n");
	    fprintf(VERBSTREAM,
		    "multi-mod overall(elapsed) %9.2f sec\n",
		    ca1);
	    fprintf(VERBSTREAM,
		    "multi-mod F4               %9.2f sec\n",
		    stf4);
	    fprintf(VERBSTREAM,
		    "multi-mod FGLM             %9.2f sec\n",
		    ca1-stf4);
	    /* no trace is learned with probabilistic linear algebra */
	    if (info_level > 1 && f4md->tr != NULL){
	      /* multiply-adds by the known pivots, recorded in the trace,
	       * for the st->nthrds primes of this step */
	      fprintf(VERBSTREAM,
		      "application phase          %9.2f Gops/sec\n",
		      2.0*f4md->tr->nmadd*st->nthrds/1000.0/1000.0/1000.0/(stf4));
	    }
	    fprintf(VERBSTREAM,
		    "-----------------------------------------\n");
        fflush(VERBSTREAM);
      }
    }
    for (int i = 0; i < st->nthrds; i++) {
      if (bad_primes[i] == 0) {
        normalize_nmod_param(nmod_params[i]);
      }
    }
    if (hensel_T > 0) {
      for (len_t i = 0; i < st->nthrds; i++) {
        if (bad_primes[i] == 0) {
          hensel_add_param(hd.nprimes < hensel_T ? &hd : &hc, nmod_params[i]);
        }
      }
      if (hd.nprimes < hensel_T) {
        continue;
      }
      if (!hensel_chosen) {
        /* operations of one modular run: F4, recorded in the trace when it
         * was learned, then FGLM (2 D matrix-vector products by the dense
         * rows of the multiplication matrix), or on the dense route the
         * 2 D products by the dense D x D matrix of the multiplication by
         * the separating form (see sep_dense_param) */
        const double D = *dquot_ptr;
        const trace_t *const f4tr = f4md->tr;
        /* with probabilistic linear algebra no trace is learned, which
         * happens here only when the p-adic lifting is forced: only the
         * terms of the matrices of the last run are known */
        const double f4ops = f4tr != NULL ? (double)f4tr->nmadd : 0;
        const double f4new = f4tr != NULL ? (double)f4tr->nmadd_new : 0;
        const double f4terms = f4tr != NULL ? (double)f4tr->nterms
          : (double)f4md->mat_nterms;
        const double fglmops = dense ? 0
          : 2.0 * D * bmatrix[0]->nrows * bmatrix[0]->ncols;
        const double denseops = dense ? 2.0 * D * D * D : 0;
        hensel_set_memref(&hst, MAX(st->max_mat_nterms,
                                    dense ? sd.st->max_mat_nterms : 0),
                          *dquot_ptr, st->nthrds);
        hensel_choose(&hst, *dquot_ptr, log2((double)lp->p[0]), f4ops, f4new,
                      f4terms, fglmops, denseops, info_level);
        hensel_chosen = 1;
        if (gens->lifting != 2 && hst.hs.gain < HENSEL_MIN_GAIN) {
          if (info_level) {
            fprintf(VERBSTREAM, "p-adic lifting not used: gain %.2f "
                    "predicted\n", hst.hs.gain);
          }
          hensel_data_clear(&hd, gens->nvars);
          hensel_data_clear(&hc, gens->nvars);
          hensel_state_clear(&hst, 0);
          hensel_T = 0;
          if (!prealloc) {
            prealloc_mpz_param(*mpz_paramp, numer, denom);
          }
          continue;
        }
      }
      if (info_level && header != 2) {
        hensel_print_legend();
        header = 2;
      }
      int res;
      for (;;) {
        res = hensel_state_step(&hst, &hd, st->nthrds, &tnewton, &strat,
                                &tchk, info_level);
        hensel_data_clear(&hd, gens->nvars);
        /* with one thread, the image left by the first batch is the next
         * one, without a modular run */
        if (res != 0 || hc.nprimes < st->nthrds) {
          break;
        }
        hd = hc;
        hensel_data_init(&hc);
      }
      hensel_data_clear(&hc, gens->nvars);
      if (res == 1) {
        /* the primes at which the parametrization was lifted */
        nprimes = hst.nused;
        /* with one group, the real roots are isolated from *mpz_paramp
         * when it is built, instead of a copy of it; the reconstructed
         * values are freed by the last of them */
        const int setp = hst.sp.ngroups > 1 || !gens->split_global;
        if (gens->split_global) {
          split_recombine(*mpz_paramp, &hst.sp, !setp);
        }
        if (setp) {
          split_set_params(&(gens->split_params), &hst.sp, 1);
        }
        hensel_state_clear(&hst, 1);
        hensel_T = 0;
        rerun = 0;
        mcheck = 0;
      } else if (res < 0) {
        if (info_level) {
          fprintf(VERBSTREAM, "p-adic lifting failed, usual lifting\n");
        }
        hensel_state_clear(&hst, 1);
        hensel_T = 0;
        if (!prealloc) {
          prealloc_mpz_param(*mpz_paramp, numer, denom);
        }
      } else {
        /* next batch: one prime per thread */
        hensel_T = st->nthrds;
      }
      continue;
    }
    if (info_level && header != 1) {
      fprintf(VERBSTREAM, "\nmulti-modular steps\n");
      fprintf(VERBSTREAM, "-------------------------------------------------\
-----------------------------------------------------\n");
      header = 1;
    }
    if (split) {
      double crr = realtime();
      for (len_t i = 0; i < st->nthrds; i++) {
        if (bad_primes[i] == 0 && split_add_image(&sp, nmod_params[i])) {
          nprimes++;
          continue;
        }
        if (bad_primes[i] == 0) {
          nmismatch++;
        }
        nbadprimes++;
        if (info_level) {
          fprintf(VERBSTREAM, "<bp: %d>", lp->p[i]);
        }
      }
      split_reconstruct(&sp);
      if (sp.ndone == sp.ngroups) {
        /* the parametrization of the whole solution set is only built
         * when it is returned */
        if (gens->split_global) {
          split_recombine(*mpz_paramp, &sp, 0);
        }
        split_set_params(&(gens->split_params), &sp, 0);
        rerun = 0;
        mcheck = 0;
      }
      strat += realtime() - crr;
      if (info_level && (LOG2(nprimes) > clog || sp.ndone == sp.ngroups)) {
        fprintf(VERBSTREAM, "{%d: %ld/%ld}", nprimes, sp.ndone, sp.ngroups);
        fflush(VERBSTREAM);
        clog = LOG2(nprimes);
      }
      if (rerun && nmismatch >= SPLIT_MAX_MISMATCH) {
        /* the components differ from one prime to the other */
        if (info_level) {
          fprintf(VERBSTREAM, "\ncomponents differ modulo %d primes, "
                  "usual lifting\n", nmismatch);
        }
        split_data_clear(&sp);
        split = 0;
      }
      continue;
    }
    /* scrr measures time spent in ratrecon for modular images */
    double crr = 0, scrr = 0;
    /* CRT + rational reconstruction; reconstruction is attempted only
     * once per iteration, after the last good prime has been used */
    int32_t lastgood = -1;
    for (len_t i = 0; i < st->nthrds; i++) {
      if (bad_primes[i] == 0) {
        lastgood = i;
      }
    }
    for (len_t i = 0; i < st->nthrds; i++) {
      if (bad_primes[i] == 0) {
        double cch = realtime();
        if (rerun == 0) {
          mcheck = check_param_modular(*mpz_paramp, nmod_params[i], lp->p[i],
                                       is_lifted, check_lift, trace_det, info_level);
          if (is_lifted[0] == 0) {
            /* elim is wrong: the common denominator found by the vector
               witnesses is discarded */
            vec_wit->state = 0;
          }
        }
        else{
            check_elim_poly(nmod_params[i]->elim, lp->p[i], numer->coeffs, denom->coeffs, check_lift);
        }
        tchk += realtime() - cch;
        crr = realtime();
        if (mcheck == 1) {
          br = rational_reconstruction_param(
              *mpz_paramp, images, vec_wit, nmod_params[i],
              bnlins[i], blinvars[i], lineqs_ptr[i],
              trace_det, dense ? dmat : bmatrix[i], numer,
              denom, check_lift, modulus, prod_crt, lp->p[i], rnum, rden, recdata,
              guessed_num, guessed_den, &maxrec, &matrec, &oldmatrec_checked,
              &matrec_checked, is_lifted,
              &mat_lifted, &lin_lifted, doit && (int32_t)i == lastgood, nbdoit,
              st->nthrds, info_level);

          if (br == 1) {
            rerun = 0;
          } else {
            rerun = 1;
          }
        }
        scrr += realtime() - crr;
        nprimes++;
      } else {
        if (info_level) {
          fprintf(VERBSTREAM, "<bp: %d>\n", lp->p[i]);
	      fflush(VERBSTREAM);
        }
        nbadprimes++;
        /* a prime which ran F4 disagrees with the trace: either it is bad,
         * which is rare, or the first prime is, and then the primes which
         * agree with the trace are as bad as it is (they may all divide
         * the same coefficients of the input). The images computed from
         * the matrix lifted by -L from these primes would agree with the
         * trace, so that the bad primes would no longer be seen and the
         * output would be lifted from images of another system: -L is
         * given up, so that every prime runs F4 and the computation
         * restarts with another first prime if the bad primes outnumber
         * the good ones. It is only given up in a batch which ran F4, so
         * that the images obtained so far all come from F4. */
        if (trace_det->lift_matrix && trace_det->f4_batch) {
          trace_det_give_up_lifting(trace_det);
          if (info_level) {
            fprintf(VERBSTREAM, "<-L given up>");
          }
        }
        if (nbadprimes > nprimes) {
          free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
              bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
              blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
              num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
              lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
          vec_wit_clear(vec_wit);
          param_images_clear(images);
          free_msolve_trace_qq_secondary_data(trace_det, modulus,
                  prod_crt, result, test, rnum, rden, numer, denom, check_lift,
                  guessed_num, guessed_den, is_lifted, recdata);
          sep_dense_clear(&sd);
          free(dmat);
          if (split) {
            split_data_clear(&sp);
          }
          /* the caller starts again with another initial prime, which
           * initializes the parametrization again */
          mpz_param_clear(*mpz_paramp);
          mpz_param_init(*mpz_paramp);
          return -4;
        }
      }
    }
    strat += scrr;

    /* rational reconstruction is called every nbdoit iterations, i.e.
     * about every rr primes, rr being the largest power of 2
     * <= nprimes / RR_PERIOD_DIV; the period depends only on the number of
     * primes (not on timings) so that the number of primes used is
     * reproducible */
    int32_t rr = 1;
    while (2 * rr <= nprimes / RR_PERIOD_DIV) {
      rr *= 2;
    }
    rr = MAX(1, rr / st->nthrds);
    if (rr != nbdoit) {
      nbdoit = rr;
      lpow2 = 2 * nprimes;
      if (info_level) {
        fprintf(VERBSTREAM, "\n<Step:%d>", nbdoit);
    	fflush(VERBSTREAM);
      }
    }
    prdone++;

    if ((LOG2(nprimes) > clog) ||
        (nbdoit != 1 && (nprimes % (lpow2 + 1) == 0))) {
      if (info_level) {
        fprintf(VERBSTREAM, "{%d}", nprimes);
        fflush(VERBSTREAM);
      }
      clog++;
      lpow2 = 2 * lpow2;
    }
  }

  (*mpz_paramp)->denom->length = (*mpz_paramp)->nsols;
  for (long i = 1; i <= (*mpz_paramp)->nsols; i++) {
    mpz_set((*mpz_paramp)->denom->coeffs[i - 1],
            (*mpz_paramp)->elim->coeffs[i]);
    mpz_mul_ui((*mpz_paramp)->denom->coeffs[i - 1],
               (*mpz_paramp)->denom->coeffs[i - 1], i);
  }
  if(info_level){
    fprintf(VERBSTREAM,
	    "\n-------------------------------------------------\
-----------------------------------------------------\n");
  }


  if(info_level){
    fprintf(VERBSTREAM,"\n---------- COMPUTATIONAL DATA -----------\n");
    fprintf(VERBSTREAM, "#primes            %16lu\n", (unsigned long) nprimes);
    fprintf(VERBSTREAM, "#bad primes        %16lu\n", (unsigned long) nbadprimes);
    fprintf(VERBSTREAM, "-----------------------------------------\n");
    const double tlearn = st->learning_rtime
      + (dense ? sd.st->learning_rtime : 0);
    const double ttot = realtime() - rtstart;
    fprintf(VERBSTREAM, "\n---------------- TIMINGS ----------------\n");
    /* the modular runs: number of primes x elapsed time of one run, the
     * runs being made by st->nthrds threads at once */
    const double nm = MAX(nmm, 1) / (double)st->nthrds;
    char sthr[32] = "";
    if (st->nthrds > 1) {
      snprintf(sthr, sizeof(sthr), " / %d threads", (int)st->nthrds);
    }
    fprintf(VERBSTREAM, "learning F4(elapsed)      %28.2f sec\n", tlearn);
    fprintf(VERBSTREAM, "first FGLM, setup(elapsed)%28.2f sec\n",
            tinit - tlearn);
    fprintf(VERBSTREAM, "multi-mod F4(elapsed)     %6ld x %9.3f sec%s = "
            "%7.2f sec\n", nmm, tmmf4 / nm, sthr, tmmf4);
    fprintf(VERBSTREAM, "multi-mod FGLM(elapsed)   %6ld x %9.3f sec%s = "
            "%7.2f sec\n", nmm, (tmm - tmmf4) / nm, sthr, tmm - tmmf4);
    if (tnewton > 0) {
      fprintf(VERBSTREAM, "p-adic Newton(elapsed)    %28.2f sec\n", tnewton);
    }
    fprintf(VERBSTREAM, "CRT and ratrecon(elapsed) %28.2f sec\n", strat);
    if (vec_wit->ntries > 0) {
      fprintf(VERBSTREAM, "  incl. LLL, %4d calls   %28.2f sec\n",
              vec_wit->ntries, vec_wit->rtime);
    }
    fprintf(VERBSTREAM, "checks(elapsed)           %28.2f sec\n", tchk);
    fprintf(VERBSTREAM, "other(elapsed)            %28.2f sec\n",
            ttot - tinit - tmm - tnewton - strat - tchk);
    fprintf(VERBSTREAM, "total(elapsed)            %28.2f sec\n", ttot);
    fprintf(VERBSTREAM, "-----------------------------------------\n");
    fflush(VERBSTREAM);
  }
  free_msolve_trace_qq_initial_data(invalid_gens, st, lp, bs_qq, bs, nmod_params,
              bad_primes, bmatrix, bdiv_xn, blen_gb_xn, bstart_cf_gb_xn, bextra_nf,
              blens_extra_nf, bexps_extra_nf, bcfs_extra_nf, bdata_fglm, bdata_bms,
              num_gb, leadmons_ori, leadmons_current, bnlins, blinvars, linvars,
              lineqs_ptr, bsquvars, squvars, lmb_ori, field_char);
  vec_wit_clear(vec_wit);
  param_images_clear(images);
  free_msolve_trace_qq_secondary_data(trace_det, modulus,
                  prod_crt, result, test, rnum, rden, numer, denom, check_lift,
                  guessed_num, guessed_den, is_lifted, recdata);
  sep_dense_clear(&sd);
  free(dmat);
  if (split) {
    split_data_clear(&sp);
  }
  return 0;
}

void real_point_init(real_point_t pt, long nvars) {
  pt->nvars = nvars;
  pt->coords = malloc(sizeof(coord_t) * nvars);
  for (long i = 0; i < nvars; i++) {
    mpz_init(pt->coords[i]->val_up);
    mpz_init(pt->coords[i]->val_do);
    pt->coords[i]->k_up = 0;
    pt->coords[i]->k_do = 0;
    pt->coords[i]->isexact = 0;
  }
}

void real_point_clear(real_point_t pt) {
  for (long i = 0; i < pt->nvars; i++) {
    mpz_clear(pt->coords[i]->val_up);
    mpz_clear(pt->coords[i]->val_do);
  }
  free(pt->coords);
}

void display_real_point(FILE *fstream, real_point_t pt) {
  fprintf(fstream, "[");
  for (long i = 0; i < pt->nvars - 1; i++) {
    fprintf(fstream, "[");
    mpz_out_str_10(fstream, pt->coords[i]->val_do);
    if (pt->coords[i]->k_do && mpz_sgn(pt->coords[i]->val_do)) {
      fprintf(fstream, " / ");
      fprintf(fstream, "2");
      if (pt->coords[i]->k_do > 1) {
        fprintf(fstream, "^%d", pt->coords[i]->k_do);
      }
    }
    fprintf(fstream, ", ");
    mpz_out_str_10(fstream, pt->coords[i]->val_up);
    if (pt->coords[i]->k_up && mpz_sgn(pt->coords[i]->val_up)) {
      fprintf(fstream, " / ");
      fprintf(fstream, "2");
      if (pt->coords[i]->k_up > 1) {
        fprintf(fstream, "^%d", pt->coords[i]->k_up);
      }
    }
    fprintf(fstream, "], ");
  }
  fprintf(fstream, "[");
  mpz_out_str_10(fstream, pt->coords[pt->nvars - 1]->val_do);
  if (pt->coords[pt->nvars - 1]->k_do &&
      mpz_sgn(pt->coords[pt->nvars - 1]->val_do)) {
    fprintf(fstream, " / ");
    fprintf(fstream, "2");
    if (pt->coords[pt->nvars - 1]->k_do > 1) {
      fprintf(fstream, "^%d", pt->coords[pt->nvars - 1]->k_do);
    }
  }
  fprintf(fstream, ", ");

  mpz_out_str_10(fstream, pt->coords[pt->nvars - 1]->val_up);
  if (pt->coords[pt->nvars - 1]->k_up &&
      mpz_sgn(pt->coords[pt->nvars - 1]->val_up)) {
    fprintf(fstream, " / ");
    fprintf(fstream, "2");
    if (pt->coords[pt->nvars - 1]->k_up > 1) {
      fprintf(fstream, "^%d", pt->coords[pt->nvars - 1]->k_up);
    }
  }

  fprintf(fstream, "]");
  fprintf(fstream, "]");
}

void display_real_points(FILE *fstream, real_point_t *pts, long nb) {
  fprintf(fstream, "[1,\n"); /* because at the moment we return a single list */
  fprintf(fstream, "[");
  for (long i = 0; i < nb - 1; i++) {
    display_real_point(fstream, pts[i]);
    fprintf(fstream, ", ");
  }
  if (nb) {
    display_real_point(fstream, pts[nb - 1]);
  }
  fprintf(fstream, "]\n");
  fprintf(fstream, "]");
}

void single_exact_real_root_param(mpz_param_t param, interval *rt, long nb,
                                  mpz_t *xdo, mpz_t *xup, mpz_t den_up,
                                  mpz_t den_do, mpz_t c, mpz_t tmp,
                                  mpz_t val_do, mpz_t val_up, mpz_t *tab,
                                  real_point_t pt, long prec, int info_level) {

  mpz_poly_eval_2exp_naive(param->denom->coeffs, param->denom->length - 1,
                           &rt->numer, rt->k, tab, tab + 1);

  mpz_set(den_up, tab[0]);
  mpz_set(den_do, tab[0]);

  for (long nv = 0; nv < param->nvars - 1; nv++) {

    mpz_poly_eval_2exp_naive(param->coords[nv]->coeffs,
                             param->coords[nv]->length - 1, &rt->numer, rt->k,
                             tab, tab + 1);
    mpz_set(val_up, tab[0]);
    mpz_set(val_do, tab[0]);

    mpz_neg(val_do, val_do);
    mpz_neg(val_up, val_up);
    mpz_swap(val_up, val_do);

    long exp = (rt->k) * ((param->denom->length) - (param->coords[nv]->length));

    mpz_mul_2exp(val_up, val_up, exp + prec);
    mpz_mul_2exp(val_do, val_do, exp + prec);
    mpz_mul(tab[1], den_up, param->cfs[nv]);
    mpz_cdiv_q(val_up, val_up, tab[1]);
    mpz_fdiv_q(val_do, val_do, tab[1]);

    mpz_set(pt->coords[nv]->val_up, val_up);
    mpz_set(pt->coords[nv]->val_do, val_do);
    pt->coords[nv]->k_up = prec;
    pt->coords[nv]->k_do = prec;
    pt->coords[nv]->isexact = 1;
  }

  mpz_set(pt->coords[param->nvars - 1]->val_do, rt->numer);
  mpz_set(pt->coords[param->nvars - 1]->val_up, rt->numer);
  pt->coords[param->nvars - 1]->k_up = rt->k;
  pt->coords[param->nvars - 1]->k_do = rt->k;
  pt->coords[param->nvars - 1]->isexact = 1;
}

/* Coordinates of the real solutions from the isolating intervals of the
 * real roots of the eliminating polynomial, in ball arithmetic.
 *
 * At a root t, the coordinates are x_j = -C_j(t) / (c_j D(t)), with
 * C_j = param->coords[j], c_j = param->cfs[j] and D = param->denom. On
 * the isolating interval T of t, of middle m, C_j(t) lies in the ball
 * C_j(m) + C_j'(T) (T - m) (mean value form), and similarly for D(t).
 * The working precision only has to make up for the cancellation in the
 * evaluations at m, and the radius coming from T is about |C_j'(t)|
 * rad(T): the root needs about prec bits plus the size of the derivative
 * of x_j, which is much less than with a Horner scheme on the interval T.
 * The ball of each x_j must have a radius at most 2^-(prec + 2), so that
 * its ends rounded outwards to multiples of 2^-(prec + 2) give an interval
 * of width at most 2^-prec, and, when the relations between the
 * coordinates are known (see relations.c), it must exclude 0: the
 * coordinates which vanish at the root are then given as 0 exactly, those
 * equal to t or to a previous coordinate are given the same interval, and
 * the others are not 0. When a ball fails, the root is refined
 * (usolve_refine_root_arb) if the radius coming from T dominates, and the
 * working precision is doubled otherwise. */

typedef struct {
  long nc;                /* number of coordinates */
  fmpz_poly_struct elim;  /* the coefficients of the eliminating polynomial,
                             read in place from param */
  fmpz_poly_t delim;      /* its derivative */
  fmpz *den;              /* D, read in place */
  slong lden;
  fmpz_poly_t dden;       /* its derivative */
  fmpz **co;              /* the C_j, read in place */
  slong *lco;
  fmpz_poly_struct *dco;  /* their derivatives */
  fmpz *cfs;              /* the c_j */
  long *id;               /* id[j] = j: no relation between the coordinates */
  slong extra;            /* bits lost by cancellation, see refine_arb.c */
  slong wprec;            /* same for the coordinates */
  long nref;              /* number of refinements of the roots */
} real_coords_t;

/* the coefficients of p as fmpz reading those of p, without copy */
static fmpz *real_coords_alias(const mpz_upoly_t p) {
  fmpz *v = flint_malloc(MAX(p->length, 1) * sizeof(fmpz));
  for (long i = 0; i < p->length; i++) {
    fmpz_init_set_readonly(v + i, p->coeffs[i]);
  }
  return v;
}

static void real_coords_alias_clear(fmpz *v, const slong len) {
  for (slong i = 0; i < len; i++) {
    fmpz_clear_readonly(v + i);
  }
  flint_free(v);
}

static void real_coords_init(real_coords_t *rc, mpz_param_t param) {
  rc->nc = param->nvars - 1;
  rc->elim.coeffs = real_coords_alias(param->elim);
  rc->elim.alloc = param->elim->length;
  rc->elim.length = param->elim->length;
  fmpz_poly_init(rc->delim);
  fmpz_poly_derivative(rc->delim, &rc->elim);
  rc->den = real_coords_alias(param->denom);
  rc->lden = param->denom->length;
  fmpz_poly_init(rc->dden);
  fmpz_poly_fit_length(rc->dden, MAX(rc->lden - 1, 1));
  _fmpz_poly_derivative(rc->dden->coeffs, rc->den, rc->lden);
  _fmpz_poly_set_length(rc->dden, MAX(rc->lden - 1, 0));
  _fmpz_poly_normalise(rc->dden);
  rc->co = malloc(MAX(rc->nc, 1) * sizeof(fmpz *));
  rc->lco = malloc(MAX(rc->nc, 1) * sizeof(slong));
  rc->dco = malloc(MAX(rc->nc, 1) * sizeof(fmpz_poly_struct));
  rc->cfs = _fmpz_vec_init(MAX(rc->nc, 1));
  for (long j = 0; j < rc->nc; j++) {
    rc->co[j] = real_coords_alias(param->coords[j]);
    rc->lco[j] = param->coords[j]->length;
    fmpz_poly_init(rc->dco + j);
    fmpz_poly_fit_length(rc->dco + j, MAX(rc->lco[j] - 1, 1));
    _fmpz_poly_derivative(rc->dco[j].coeffs, rc->co[j], rc->lco[j]);
    _fmpz_poly_set_length(rc->dco + j, MAX(rc->lco[j] - 1, 0));
    _fmpz_poly_normalise(rc->dco + j);
    fmpz_set_mpz(rc->cfs + j, param->cfs[j]);
  }
  rc->id = malloc(MAX(rc->nc, 1) * sizeof(long));
  for (long j = 0; j < rc->nc; j++) {
    rc->id[j] = j;
  }
  rc->extra = 64;
  rc->wprec = 64;
  rc->nref = 0;
}

static void real_coords_clear(real_coords_t *rc) {
  real_coords_alias_clear(rc->elim.coeffs, rc->elim.length);
  fmpz_poly_clear(rc->delim);
  real_coords_alias_clear(rc->den, rc->lden);
  fmpz_poly_clear(rc->dden);
  for (long j = 0; j < rc->nc; j++) {
    real_coords_alias_clear(rc->co[j], rc->lco[j]);
    fmpz_poly_clear(rc->dco + j);
  }
  free(rc->co);
  free(rc->lco);
  free(rc->dco);
  _fmpz_vec_clear(rc->cfs, MAX(rc->nc, 1));
  free(rc->id);
}

/* y = p(m) + p'(T) (T - m), with r0 the radius of p(m) (rounding errors)
 * and r1 = |p'(T)| rad(T) */
static void real_coords_eval(arb_t y, mag_t r0, mag_t r1, const fmpz *p,
                             const slong len, const fmpz_poly_t dp,
                             const arb_t T, const arb_t m, const slong prec) {
  arb_t d;
  arb_init(d);
  _arb_fmpz_poly_evaluate_arb(y, p, len, m, prec);
  arb_fmpz_poly_evaluate_arb(d, dp, T, prec);
  arb_get_mag(r1, d);
  mag_mul(r1, r1, arb_radref(T));
  mag_set(r0, arb_radref(y));
  /* d = [+/- r1] */
  arb_zero(d);
  mag_set(arb_radref(d), r1);
  arb_add(y, y, d, prec);
  arb_clear(d);
}

/* x[j] = coordinate j at the root of interval rt; returns 0 on success, 1
 * if the root must be refined, 2 if the working precision p must be
 * increased */
static int real_coords_balls(arb_ptr x, real_coords_t *rc,
                             const interval *rt, const long prec,
                             const long *rep, const int nonzero,
                             const slong p) {
  arb_t T, m, w, v;
  mag_t r0w, r1w, r0v, r1v;
  arb_init(T);
  arb_init(m);
  arb_init(w);
  arb_init(v);
  mag_init(r0w);
  mag_init(r1w);
  mag_init(r0v);
  mag_init(r1v);
  /* T = [numer, numer + 1] / 2^k */
  fmpz_t n;
  fmpz_init(n);
  fmpz_set_mpz(n, rt->numer);
  arb_set_fmpz(T, n);
  arb_set_fmpz(m, n);
  arb_add_ui(m, m, 1, ARF_PREC_EXACT);
  arb_union(T, T, m, ARF_PREC_EXACT);
  arb_mul_2exp_si(T, T, -rt->k);
  arb_get_mid_arb(m, T);
  fmpz_clear(n);

  int ret = 0;
  real_coords_eval(w, r0w, r1w, rc->den, rc->lden, rc->dden, T, m, p);
  if (arb_contains_zero(w)) {
    ret = mag_cmp(r1w, r0w) > 0 ? 1 : 2;
  }
  for (long j = 0; j < rc->nc && ret == 0; j++) {
    if (rep[j] != j) {
      continue;
    }
    real_coords_eval(v, r0v, r1v, rc->co[j], rc->lco[j], rc->dco + j, T, m, p);
    arb_mul_fmpz(x + j, w, rc->cfs + j, p);
    arb_div(x + j, v, x + j, p);
    arb_neg(x + j, x + j);
    /* radius 2^-(prec + 2): width 2^-prec after rounding the ends */
    if (mag_cmp_2exp_si(arb_radref(x + j), -prec - 2) > 0 ||
        (nonzero && arb_contains_zero(x + j))) {
      ret = (mag_cmp(r1v, r0v) > 0 || mag_cmp(r1w, r0w) > 0) ? 1 : 2;
    }
  }
  arb_clear(T);
  arb_clear(m);
  arb_clear(w);
  arb_clear(v);
  mag_clear(r0w);
  mag_clear(r1w);
  mag_clear(r0v);
  mag_clear(r1v);
  return ret;
}

/* c = [lower, upper] bounds of x, rounded outwards to multiples of
 * 2^-K, K = prec + 2, or more when x excludes 0 and the rounded interval
 * would not */
static void real_coords_set_coord(coord_t c, const arb_t x, const slong p,
                                  const long prec) {
  arf_t a, b;
  fmpz_t lo, up;
  arf_init(a);
  arf_init(b);
  fmpz_init(lo);
  fmpz_init(up);
  arb_get_lbound_arf(a, x, p);
  arb_get_ubound_arf(b, x, p);
  const int s = arb_is_positive(x) ? 1 : (arb_is_negative(x) ? -1 : 0);
  long K = prec + 2;
  for (;;) {
    arf_mul_2exp_si(a, a, K);
    arf_get_fmpz(lo, a, ARF_RND_FLOOR);
    arf_mul_2exp_si(a, a, -K);
    arf_mul_2exp_si(b, b, K);
    arf_get_fmpz(up, b, ARF_RND_CEIL);
    arf_mul_2exp_si(b, b, -K);
    if ((s > 0 && fmpz_sgn(lo) <= 0) || (s < 0 && fmpz_sgn(up) >= 0)) {
      K++;
      continue;
    }
    break;
  }
  fmpz_get_mpz(c->val_do, lo);
  fmpz_get_mpz(c->val_up, up);
  c->k_do = K;
  c->k_up = K;
  c->isexact = 0;
  arf_clear(a);
  arf_clear(b);
  fmpz_clear(lo);
  fmpz_clear(up);
}

static void real_coords_copy(coord_t c, const coord_t d) {
  mpz_set(c->val_do, d->val_do);
  mpz_set(c->val_up, d->val_up);
  c->k_do = d->k_do;
  c->k_up = d->k_up;
  c->isexact = d->isexact;
}

/* the root of rt is exact: exact coordinates, as rationals rounded to
 * 2^-prec */
static void real_coords_exact(mpz_param_t param, interval *rt,
                              real_point_t pt, const long prec) {
  mpz_t den_up, den_do, val_up, val_do;
  mpz_t *tab = malloc(2 * sizeof(mpz_t));
  mpz_init(den_up);
  mpz_init(den_do);
  mpz_init(val_up);
  mpz_init(val_do);
  mpz_init(tab[0]);
  mpz_init(tab[1]);
  single_exact_real_root_param(param, rt, 0, NULL, NULL, den_up, den_do, NULL,
                               NULL, val_do, val_up, tab, pt,
                               MAX(rt->k, prec), 0);
  mpz_clear(den_up);
  mpz_clear(den_do);
  mpz_clear(val_up);
  mpz_clear(val_do);
  mpz_clear(tab[0]);
  mpz_clear(tab[1]);
  free(tab);
}

/* rep: the representatives of the coordinates at the root of rt (see
 * real_rel_t), NULL if the relations are not known */
static void real_coords_point(real_coords_t *rc, mpz_param_t param,
                              const long *rep, interval *rt,
                              real_point_t pt, const long prec) {
  const long nv = param->nvars;
  if (rt->isexact == 1) {
    real_coords_exact(param, rt, pt, prec);
    return;
  }
  const int known = (rep != NULL);
  if (known) {
    /* t != 0: its interval does not end at 0 */
    while (rt->isexact == 0 && (mpz_sgn(rt->numer) == 0 ||
                                mpz_cmp_si(rt->numer, -1) == 0)) {
      usolve_refine_root_arb(rt, &rc->elim, rc->delim, rt->k + 1,
                             &rc->extra);
      rc->nref++;
    }
  } else {
    rep = rc->id;
  }
  if (rc->nc > 0) {
    arb_ptr x = _arb_vec_init(rc->nc);
    for (;;) {
      if (rt->isexact == 1) {
        _arb_vec_clear(x, rc->nc);
        real_coords_exact(param, rt, pt, prec);
        return;
      }
      const slong p = rt->k + rc->wprec + 32;
      const int r = real_coords_balls(x, rc, rt, prec, rep, known, p);
      if (r == 0) {
        for (long j = 0; j < rc->nc; j++) {
          if (rep[j] == j) {
            real_coords_set_coord(pt->coords[j], x + j, p, prec);
          } else if (rep[j] == -1) {
            mpz_set_ui(pt->coords[j]->val_do, 0);
            mpz_set_ui(pt->coords[j]->val_up, 0);
            pt->coords[j]->k_do = 0;
            pt->coords[j]->k_up = 0;
            pt->coords[j]->isexact = 1;
          } else if (rep[j] == -2) {
            mpz_set(pt->coords[j]->val_do, rt->numer);
            mpz_add_ui(pt->coords[j]->val_up, rt->numer, 1);
            pt->coords[j]->k_do = rt->k;
            pt->coords[j]->k_up = rt->k;
            pt->coords[j]->isexact = 0;
          } else {
            real_coords_copy(pt->coords[j], pt->coords[rep[j]]);
          }
        }
        break;
      }
      if (r == 1) {
        usolve_refine_root_arb(rt, &rc->elim, rc->delim,
                               MAX(2 * rt->k, rt->k + 1), &rc->extra);
        rc->nref++;
      } else {
        rc->wprec *= 2;
      }
    }
    _arb_vec_clear(x, rc->nc);
  }
  mpz_set(pt->coords[nv - 1]->val_do, rt->numer);
  mpz_add_ui(pt->coords[nv - 1]->val_up, rt->numer, 1);
  pt->coords[nv - 1]->k_up = rt->k;
  pt->coords[nv - 1]->k_do = rt->k;
  pt->coords[nv - 1]->isexact = 0;
}

void normalize_points(real_point_t *pts, int64_t nb, int32_t nv) {

  for (int64_t i = 0; i < nb; i++) {
    for (int32_t j = 0; j < nv; j++) {

      int64_t b = 0;
      while (mpz_cmp_ui(pts[i]->coords[j]->val_up, 0) != 0 &&
             mpz_divisible_2exp_p(pts[i]->coords[j]->val_up, b + 1) != 0) {
        b++;
      }
      b = MIN(b, pts[i]->coords[j]->k_up);
      if (b) {
        mpz_tdiv_q_2exp(pts[i]->coords[j]->val_up, pts[i]->coords[j]->val_up,
                        b);
        pts[i]->coords[j]->k_up -= b;
      }

      b = 0;

      while (mpz_cmp_ui(pts[i]->coords[j]->val_do, 0) != 0 &&
             mpz_divisible_2exp_p(pts[i]->coords[j]->val_do, b + 1) != 0) {
        b++;
      }
      b = MIN(b, pts[i]->coords[j]->k_do);
      if (b) {
        mpz_tdiv_q_2exp(pts[i]->coords[j]->val_do, pts[i]->coords[j]->val_do,
                        b);
        pts[i]->coords[j]->k_do -= b;
      }
    }
  }
}

/* when info_level > 1, a dot is printed as each point is done */
static void real_point_progress(const int info_level) {
  if (info_level > 1) {
#pragma omp critical(real_point_progress)
    {
      fputc('.', VERBSTREAM);
      fflush(VERBSTREAM);
    }
  }
}

/* The points are computed with nthreads threads, which share the
 * parametrization (read in place) and its derivatives. Each root starts
 * from the working precisions learned on the first one, computed alone, so
 * that the output does not depend on the number of threads. */
/* the root i is in the group grp[i] of rel (see real_rel_t) */
long extract_real_roots_param(mpz_param_t param, const real_rel_t *rel,
                              interval *roots, const long *grp, long nb,
                              real_point_t *pts, long prec, int nthreads,
                              int info_level) {
  if (info_level > 1) {
    fprintf(VERBSTREAM, "\nextraction of %ld point%s to 2^-%ld:\n", nb,
            nb > 1 ? "s" : "", prec);
  }
  real_coords_t rc;
  real_coords_init(&rc, param);
  if (nb > 0) {
    real_coords_point(&rc, param, rel->known ? rel->rep[grp[0]] : NULL,
                      roots, pts[0], prec);
    real_point_progress(info_level);
  }
  long nref = rc.nref;
#pragma omp parallel num_threads(nthreads) reduction(+:nref)
  {
    /* shares the polynomials of rc, with its own precisions */
    real_coords_t lc = rc;
#pragma omp for schedule(dynamic, 1)
    for (long i = 1; i < nb; i++) {
      lc.extra = rc.extra;
      lc.wprec = rc.wprec;
      lc.nref = 0;
      real_coords_point(&lc, param, rel->known ? rel->rep[grp[i]] : NULL,
                        roots + i, pts[i], prec);
      nref += lc.nref;
      real_point_progress(info_level);
    }
  }
  if (info_level > 1) {
    fprintf(VERBSTREAM, "\n");
  }
  /* integers cached by FLINT in each thread */
  hensel_release(nthreads);
  real_coords_clear(&rc);
  normalize_points(pts, nb, param->nvars);
  return nref;
}

/* statistics of the real solutions of one or several parametrizations */
typedef struct {
  long ncomps;          /* components: factors of the eliminating
                           polynomials whose roots are isolated apart */
  long deg;             /* sum of the degrees of their eliminating polynomials */
  long nbits_elim;      /* largest bit size of their coefficients */
  long nbits_coords;    /* idem for the coordinates */
  long nroots;          /* real roots */
  long nref;            /* refinements of the roots during the extraction */
  long prec;            /* precision of the isolating intervals, in bits */
  long rel_unknown;     /* parametrizations whose relations are not known */
  long rel_ident;       /* relations at all the roots of w */
  long rel_roots;       /* roots of w with other relations */
  long rel_groups;      /* groups of these roots */
  long rel_primes;      /* primes used */
  double t_rel, t_ext;  /* elapsed times of the relations and the extraction */
  usolve_stats_t iso;   /* isolation and refinement */
} real_stats_t;

static void real_stats_init(real_stats_t *rs) {
  memset(rs, 0, sizeof(real_stats_t));
}

static int real_cmp_deg(const void *a, const void *b) {
  const long da = *(const long *)a, db = *(const long *)b;
  return (da < db) - (da > db);
}

/* the number of components and of components of each degree, by
 * decreasing degree */
static void real_components_print(const long *deg, const long n) {
  long *d = malloc(MAX(n, 1) * sizeof(long));
  memcpy(d, deg, n * sizeof(long));
  qsort(d, n, sizeof(long), real_cmp_deg);
  fprintf(VERBSTREAM, "\n-------------- COMPONENTS ---------------\n");
  fprintf(VERBSTREAM, "#components              %15ld\n", n);
  for (long i = 0; i < n;) {
    long j = i;
    while (j < n && d[j] == d[i]) {
      j++;
    }
    fprintf(VERBSTREAM, "#components of degree %-6ld %11ld\n", d[i], j - i);
    i = j;
  }
  fprintf(VERBSTREAM, "-----------------------------------------\n");
  fflush(VERBSTREAM);
  free(d);
}

static void real_stats_print(const real_stats_t *rs, const double rt,
                             const int info_level) {
  fprintf(VERBSTREAM, "\n---------- COMPUTATIONAL DATA -----------\n");
  if (rs->ncomps > 1) {
    fprintf(VERBSTREAM, "#components              %15ld\n", rs->ncomps);
  }
  fprintf(VERBSTREAM, "degree of elim. poly.    %15ld\n", rs->deg);
  fprintf(VERBSTREAM, "max bit size, elim. poly.%15ld\n", rs->nbits_elim);
  fprintf(VERBSTREAM, "max bit size, coords.    %15ld\n", rs->nbits_coords);
  if (rs->rel_unknown) {
    fprintf(VERBSTREAM, "zero/equal coords.       %15s\n", "not known");
  } else {
    fprintf(VERBSTREAM, "#zero/equal at all roots %15ld\n", rs->rel_ident);
    fprintf(VERBSTREAM, "#roots with zero/equal   %15ld\n", rs->rel_roots);
    fprintf(VERBSTREAM, "  #groups                %15ld\n", rs->rel_groups);
  }
  fprintf(VERBSTREAM, "  #primes                %15ld\n", rs->rel_primes);
  if (info_level > 1) {
    fprintf(VERBSTREAM, "#nodes (isolation)       %15lu\n", rs->iso.nodes);
    fprintf(VERBSTREAM, "  #Taylor shifts         %15lu\n", rs->iso.transl);
    fprintf(VERBSTREAM, "  #half splits           %15lu\n", rs->iso.half_splits);
    fprintf(VERBSTREAM, "  #right halves skipped  %15lu\n", rs->iso.skipped);
  }
  fprintf(VERBSTREAM, "#real roots              %15ld\n", rs->nroots);
  fprintf(VERBSTREAM, "precision (bits)         %15ld\n", rs->prec);
  fprintf(VERBSTREAM, "#refinements (extraction)%15ld\n", rs->nref);
  fprintf(VERBSTREAM, "-----------------------------------------\n");
  fprintf(VERBSTREAM, "\n---------------- TIMINGS ----------------\n");
  fprintf(VERBSTREAM, "zero/equal coords(elapsed)%10.2f sec\n", rs->t_rel);
  fprintf(VERBSTREAM, "isolation(elapsed) %17.2f sec\n", rs->iso.isolation);
  if (info_level > 1) {
    fprintf(VERBSTREAM, "  Descartes(elapsed) %15.2f sec\n", rs->iso.descartes);
    fprintf(VERBSTREAM, "  Taylor shifts(elapsed) %11.2f sec\n", rs->iso.shifts);
  }
  fprintf(VERBSTREAM, "refinement(elapsed) %16.2f sec\n", rs->iso.refinement);
  fprintf(VERBSTREAM, "extraction(elapsed) %16.2f sec\n", rs->t_ext);
  fprintf(VERBSTREAM, "real roots(elapsed) %16.2f sec\n", realtime() - rt);
  fprintf(VERBSTREAM, "-----------------------------------------\n");
  fflush(VERBSTREAM);
}

/* roots of eliminating polynomials, compared by their left ends */
static const interval *split_roots_cmp_tab;

static int split_roots_cmp(const void *a, const void *b) {
  const interval *ra = split_roots_cmp_tab + *(const long *)a;
  const interval *rb = split_roots_cmp_tab + *(const long *)b;
  mpz_t na, nb;
  mpz_init(na);
  mpz_init(nb);
  const long k = MAX(ra->k, rb->k);
  mpz_mul_2exp(na, ra->numer, k - ra->k);
  mpz_mul_2exp(nb, rb->numer, k - rb->k);
  const int c = mpz_cmp(na, nb);
  mpz_clear(na);
  mpz_clear(nb);
  return c;
}

/* the factors of the eliminating polynomial w of a parametrization whose
 * real roots are isolated apart, as components: the cofactor and the
 * polynomials of the groups of roots with zero or equal coordinates (see
 * relations.c), or w alone (read in place) */
typedef struct {
  real_rel_t rel;
  long nf;    /* factors */
  long *fg;   /* group of the roots of each factor, rel.ng for the cofactor
                 or w */
  int split;  /* 0 if w is not split */
} real_comp_t;

static const fmpz_poly_struct *real_comp_factor(const real_comp_t *c,
                                                const long j) {
  const long g = c->fg[j];
  return (g < c->rel.ng) ? c->rel.g + g : c->rel.cof;
}

static long real_comp_degree(const real_comp_t *c, const mpz_param_t param,
                             const long j) {
  if (!c->split) {
    return param->elim->length - 1;
  }
  return fmpz_poly_degree(real_comp_factor(c, j));
}

/* the relations and the factors of w, added to the statistics rs */
static void real_comp_init(real_comp_t *c, const mpz_param_t param,
                           real_stats_t *rs) {
  rs->deg += param->elim->length - 1;
  rs->nbits_elim = MAX(rs->nbits_elim,
      (long)mpz_poly_max_bsize_coeffs(param->elim->coeffs,
                                      param->elim->length - 1));
  for (int i = 0; i < param->nvars - 1; i++) {
    long cmax = mpz_poly_max_bsize_coeffs(param->coords[i]->coeffs,
                                          param->coords[i]->length - 1);
    rs->nbits_coords = MAX(cmax, rs->nbits_coords);
  }
  real_rel_init(&c->rel, param);
  rs->t_rel += c->rel.time;
  rs->rel_primes += c->rel.nprimes;
  if (c->rel.known) {
    rs->rel_ident += c->rel.nident;
    rs->rel_roots += c->rel.nroots;
    rs->rel_groups += c->rel.ng;
  } else {
    rs->rel_unknown++;
  }
  const long ng = c->rel.ng;
  c->split = c->rel.known && ng > 0;
  c->fg = malloc((ng + 1) * sizeof(long));
  c->nf = 0;
  if (!c->split || fmpz_poly_degree(c->rel.cof) > 0) {
    c->fg[c->nf++] = ng;
  }
  for (long i = 0; i < ng && c->split; i++) {
    c->fg[c->nf++] = i;
  }
  rs->ncomps += c->nf;
}

static void real_comp_clear(real_comp_t *c) {
  real_rel_clear(&c->rel);
  free(c->fg);
}

/* the left end of r, numer / 2^k, compared with that of s */
static int real_cmp_left(const interval *r, const interval *s) {
  mpz_t a, b;
  mpz_init(a);
  mpz_init(b);
  const long k = MAX(r->k, s->k);
  mpz_mul_2exp(a, r->numer, k - r->k);
  mpz_mul_2exp(b, s->numer, k - s->k);
  const int c = mpz_cmp(a, b);
  mpz_clear(a);
  mpz_clear(b);
  return c;
}

/* 1 if the right end of r is at least the left end of s */
static int real_overlap(const interval *r, const interval *s) {
  mpz_t a, b;
  mpz_init(a);
  mpz_init(b);
  const long k = MAX(r->k, s->k);
  mpz_add_ui(a, r->numer, r->isexact ? 0 : 1);
  mpz_mul_2exp(a, a, k - r->k);
  mpz_mul_2exp(b, s->numer, k - s->k);
  const int c = (mpz_cmp(a, b) >= 0);
  mpz_clear(a);
  mpz_clear(b);
  return c;
}

/* halves the isolating interval r of a root of the square-free polynomial
 * f, with k >= 0 */
static void real_bisect(interval *r, const fmpz_poly_t f, slong *extra) {
  fmpz_t a;
  fmpz_init(a);
  fmpz_set_mpz(a, r->numer);
  /* the left end may be a root of f outside the interval: the sign of f
   * is taken just right of it */
  int sl = usolve_sign_2exp_arb(f, a, r->k, extra);
  if (sl == 0) {
    fmpz_poly_t df;
    fmpz_poly_init(df);
    fmpz_poly_derivative(df, f);
    sl = usolve_sign_right_2exp_arb(f, df, a, r->k, extra);
    fmpz_poly_clear(df);
  }
  fmpz_mul_2exp(a, a, 1);
  fmpz_add_ui(a, a, 1);
  const int sm = usolve_sign_2exp_arb(f, a, r->k + 1, extra);
  mpz_mul_2exp(r->numer, r->numer, 1);
  r->k++;
  if (sm == 0) {
    mpz_add_ui(r->numer, r->numer, 1);
    r->isexact = 1;
  } else if (sm == sl) {
    mpz_add_ui(r->numer, r->numer, 1);
  }
  fmpz_clear(a);
}

static const interval *real_sort_tab;

static int real_sort_cmp(const void *a, const void *b) {
  return real_cmp_left(real_sort_tab + *(const long *)a,
                       real_sort_tab + *(const long *)b);
}

/* the real solutions of the components of c, numbered from first among
 * ncomps; vnames are the names of the variables */
static real_point_t *real_comp_roots(real_comp_t *c, mpz_param_t param,
                                     long *nb_real_roots_ptr,
                                     interval **real_roots_ptr,
                                     int32_t precision, int32_t nr_threads,
                                     int32_t info_level, real_stats_t *rs,
                                     const long first, const long ncomps,
                                     char **vnames) {
  /* the coordinates are computed to 2^-(2 precision), as before; the
   * roots are refined further during the extraction when they need it */
  long prec = 2 * precision;
  rs->prec = prec;

  interval **lroots = malloc(c->nf * sizeof(interval *));
  long *lnb = malloc(c->nf * sizeof(long));
  long nb = 0;
  for (long j = 0; j < c->nf; j++) {
    const long d = real_comp_degree(c, param, j);
    if (info_level > 1) {
      fprintf(VERBSTREAM, "\ncomponent %ld of %ld: degree %ld, ", first + j + 1,
              ncomps, d);
      if (c->rel.known) {
        real_rel_print(VERBSTREAM, &c->rel, c->fg[j], vnames);
      } else {
        fprintf(VERBSTREAM, "zero and equal coordinates not known");
      }
      fprintf(VERBSTREAM, "\n");
      fflush(VERBSTREAM);
    }
    long unsigned int nbpos = 0;
    long unsigned int nbneg = 0;
    usolve_stats_t iso;
    if (!c->split) {
      /* the eliminating polynomial is read in place */
      lroots[j] = real_roots(param->elim->coeffs, d, &nbpos, &nbneg, prec,
                             nr_threads, info_level, &iso);
    } else {
      const fmpz_poly_struct *f = real_comp_factor(c, j);
      mpz_t *u = malloc((d + 1) * sizeof(mpz_t));
      for (long i = 0; i <= d; i++) {
        mpz_init(u[i]);
        fmpz_get_mpz(u[i], f->coeffs + i);
      }
      lroots[j] = real_roots(u, d, &nbpos, &nbneg, prec, nr_threads,
                             info_level, &iso);
      for (long i = 0; i <= d; i++) {
        mpz_clear(u[i]);
      }
      free(u);
    }
    lnb[j] = nbpos + nbneg;
    nb += lnb[j];
    rs->iso.isolation += iso.isolation;
    rs->iso.refinement += iso.refinement;
    rs->iso.descartes += iso.descartes;
    rs->iso.shifts += iso.shifts;
    rs->iso.nodes += iso.nodes;
    rs->iso.transl += iso.transl;
    rs->iso.half_splits += iso.half_splits;
    rs->iso.skipped += iso.skipped;
  }
  rs->nroots += nb;

  /* the roots of all the factors, by increasing values, their intervals
   * being halved until they are disjoint, so that they isolate the roots
   * of w */
  interval *roots;
  long *grp = malloc(MAX(nb, 1) * sizeof(long));
  if (c->nf == 1) {
    roots = lroots[0];
    for (long i = 0; i < nb; i++) {
      grp[i] = c->fg[0];
    }
  } else {
    interval *tmp = malloc(MAX(nb, 1) * sizeof(interval));
    long *fac = malloc(MAX(nb, 1) * sizeof(long));
    long n = 0;
    for (long j = 0; j < c->nf; j++) {
      for (long i = 0; i < lnb[j]; i++, n++) {
        tmp[n] = lroots[j][i];
        fac[n] = j;
      }
      free(lroots[j]);
    }
    long *idx = malloc(MAX(nb, 1) * sizeof(long));
    for (long i = 0; i < nb; i++) {
      idx[i] = i;
    }
    slong extra = 64;
    for (int changed = 1; changed;) {
      real_sort_tab = tmp;
      qsort(idx, nb, sizeof(long), real_sort_cmp);
      changed = 0;
      for (long i = 0; i + 1 < nb; i++) {
        interval *r = tmp + idx[i], *q = tmp + idx[i + 1];
        if (real_overlap(r, q) && (!r->isexact || !q->isexact)) {
          if (!r->isexact) {
            real_bisect(r, real_comp_factor(c, fac[idx[i]]), &extra);
          }
          if (!q->isexact) {
            real_bisect(q, real_comp_factor(c, fac[idx[i + 1]]), &extra);
          }
          changed = 1;
        }
      }
    }
    roots = malloc(MAX(nb, 1) * sizeof(interval));
    for (long i = 0; i < nb; i++) {
      roots[i] = tmp[idx[i]];
      grp[i] = c->fg[fac[idx[i]]];
    }
    free(idx);
    free(fac);
    free(tmp);
  }
  free(lroots);
  free(lnb);

  real_point_t *pts = NULL;
  if (nb) {
    double st = realtime();
    pts = malloc(sizeof(real_point_t) * nb);

    for (long i = 0; i < nb; i++) {
      real_point_init(pts[i], param->nvars);
    }

    rs->nref += extract_real_roots_param(param, &c->rel, roots, grp, nb, pts,
                                         prec, nr_threads, info_level);
    rs->t_ext += realtime() - st;
  }
  free(grp);
  *real_roots_ptr = roots;
  *nb_real_roots_ptr = nb;

  return pts;
}

/* isolates the real roots of the parametrizations params[0..np-1]
 * component by component; with several parametrizations (the components
 * of the solution set, see splitting.c), the points are sorted by the
 * values of the separating element */
static real_point_t *real_roots_params(mpz_param_struct **params,
                                       const long np, long *nb_real_roots_ptr,
                                       interval **real_roots_ptr,
                                       int32_t precision, int32_t nr_threads,
                                       int32_t info_level, char **vnames) {
  double rt = realtime();
  real_stats_t rs;
  real_stats_init(&rs);
  real_comp_t *comps = malloc(np * sizeof(real_comp_t));
  for (long i = 0; i < np; i++) {
    real_comp_init(comps + i, params[i], &rs);
  }
  /* default names of the variables */
  char **names = vnames;
  const long nv = params[0]->nvars;
  if (info_level > 1 && names == NULL) {
    names = malloc(nv * sizeof(char *));
    for (long v = 0; v < nv; v++) {
      names[v] = malloc(24);
      snprintf(names[v], 24, "x%ld", v + 1);
    }
  }
  if (info_level > 1) {
    long *deg = malloc(rs.ncomps * sizeof(long));
    long n = 0;
    for (long i = 0; i < np; i++) {
      for (long j = 0; j < comps[i].nf; j++) {
        deg[n++] = real_comp_degree(comps + i, params[i], j);
      }
    }
    real_components_print(deg, n);
    free(deg);
  }
  long *lnb = malloc(np * sizeof(long));
  interval **lroots = malloc(np * sizeof(interval *));
  real_point_t **lpts = malloc(np * sizeof(real_point_t *));
  long nb = 0;
  long first = 0;
  for (long i = 0; i < np; i++) {
    lpts[i] = real_comp_roots(comps + i, params[i], lnb + i, lroots + i,
                              precision, nr_threads, info_level, &rs, first,
                              rs.ncomps, names);
    first += comps[i].nf;
    nb += lnb[i];
    real_comp_clear(comps + i);
  }
  free(comps);
  if (names != vnames) {
    for (long v = 0; v < nv; v++) {
      free(names[v]);
    }
    free(names);
  }
  interval *roots;
  real_point_t *pts;
  if (np == 1) {
    roots = lroots[0];
    pts = lpts[0];
  } else {
    roots = malloc(MAX(nb, 1) * sizeof(interval));
    pts = NULL;
    if (nb > 0) {
      interval *tmp_roots = malloc(nb * sizeof(interval));
      real_point_t *tmp_pts = malloc(nb * sizeof(real_point_t));
      long *idx = malloc(nb * sizeof(long));
      long n = 0;
      for (long i = 0; i < np; i++) {
        for (long j = 0; j < lnb[i]; j++, n++) {
          tmp_roots[n] = lroots[i][j];
          memcpy(tmp_pts[n], lpts[i][j], sizeof(real_point_t));
          idx[n] = n;
        }
      }
      split_roots_cmp_tab = tmp_roots;
      qsort(idx, nb, sizeof(long), split_roots_cmp);
      pts = malloc(nb * sizeof(real_point_t));
      for (long i = 0; i < nb; i++) {
        roots[i] = tmp_roots[idx[i]];
        memcpy(pts[i], tmp_pts[idx[i]], sizeof(real_point_t));
      }
      free(idx);
      free(tmp_roots);
      free(tmp_pts);
    }
    for (long i = 0; i < np; i++) {
      free(lroots[i]);
      free(lpts[i]);
    }
  }
  free(lnb);
  free(lroots);
  free(lpts);
  if (info_level) {
    real_stats_print(&rs, rt, info_level);
  }
  *nb_real_roots_ptr = nb;
  *real_roots_ptr = roots;
  return pts;
}

/* isolates the real roots of the components of the solution set (see
 * splitting.c) */
static real_point_t *split_isolate_real_roots(const mpz_param_array_struct *params,
                                              long *nb_real_roots_ptr,
                                              interval **real_roots_ptr,
                                              int32_t precision,
                                              int32_t nr_threads,
                                              int32_t info_level,
                                              char **vnames) {
  mpz_param_struct **p = malloc(params->nb * sizeof(mpz_param_struct *));
  for (long i = 0; i < params->nb; i++) {
    p[i] = params->params[i];
  }
  real_point_t *pts = real_roots_params(p, params->nb, nb_real_roots_ptr,
                                        real_roots_ptr, precision, nr_threads,
                                        info_level, vnames);
  free(p);
  return pts;
}

int real_msolve_qq(mpz_param_t *mpz_paramp, param_t **nmod_param, int *dim_ptr,
                   long *dquot_ptr, int *minpolydeg_ptr, int* is0dim_ptr,
                   long *nb_real_roots_ptr,
                   interval **real_roots_ptr, real_point_t **real_pts_ptr,
                   data_gens_ff_t *gens,
                   int32_t ht_size, //initial_hts,
                   int32_t unstable_staircase,
                   int32_t nr_threads,
                   int32_t max_nr_pairs,
                   int32_t elim_block_len,
                   int32_t reset_ht,
                   int32_t la_option,
                   int32_t use_signatures,
                   int32_t lift_matrix,
                   primes_t **binit_primes,
                   int32_t info_level,
                   int32_t print_gb,
                   int32_t pbm_file,
                   int32_t precision,
                   files_gb *files,
                   int round,
                   int32_t get_param){

  /*
    0 if comp. is ok
    1 if comp. failed
    2 if more genericity is required
    3 if computation with a random linear form succeeded
    -2 if charac is > 0
    -3 if meta data are corrupted
    -4 if bad prime
  */

  double ct0 = cputime();
  double rt0 = realtime();
  int to_split = 0;
  int b;
  /* one variable: gcd and squarefree part, see univariate.c */
  if (gens->nvars == 1 && gens->field_char == 0 && print_gb == 0) {
    univariate_param_qq(*mpz_paramp, dim_ptr, dquot_ptr, gens, info_level);
    b = 0;
  } else {
  b = msolve_trace_qq(mpz_paramp,
                          nmod_param,
                          dim_ptr,
                          dquot_ptr,
                          minpolydeg_ptr,
                          is0dim_ptr,
                          gens,
                          ht_size, //initial_hts,
			              unstable_staircase,
                          nr_threads,
                          max_nr_pairs,
                          elim_block_len,
                          reset_ht,
                          la_option,
                          use_signatures,
                          lift_matrix,
                          &to_split,
                          binit_primes,
                          info_level,
                          print_gb,
                          pbm_file,
                          files,
                          round);
  }
  double ct1 = cputime();
  double rt1 = realtime();

  if(info_level && print_gb == 0){
    /* fprintf( */
    /*     ERRSTREAM, */
    /*     "Time for rational param: %13.2f (elapsed) sec / %5.2f sec (cpu)\n\n", */
    /*     rt1 - rt0, ct1 - ct0); */
    fprintf (VERBSTREAM,
	     "\n---------------- TIMINGS ----------------\n");
    fprintf(VERBSTREAM,
	    "rational param(elapsed) %12.2f sec\n",
	    rt1-rt0);
    fprintf(VERBSTREAM,
	    "rational param(cpu) %16.2f sec\n",
	    ct1-ct0);
    fprintf(VERBSTREAM,
	    "-----------------------------------------\n");
    fflush(VERBSTREAM);
  }

  if (get_param > 1) {
    return b;
  }

  if (print_gb) {
    return 0;
  }
  real_point_t *pts = NULL;

  if (b == 0 && *dim_ptr == 0 && *dquot_ptr > 0 && gens->field_char == 0) {

    if (gens->split_params.nb > 0) {
      pts = split_isolate_real_roots(&(gens->split_params), nb_real_roots_ptr,
                                     real_roots_ptr, precision, nr_threads,
                                     info_level, gens->vnames);
    } else {
      mpz_param_struct *p = *mpz_paramp;
      pts = real_roots_params(&p, 1, nb_real_roots_ptr, real_roots_ptr,
                              precision, nr_threads, info_level, gens->vnames);
    }
    int32_t nb = *nb_real_roots_ptr;

    if (nb) {
      /* If we added a linear form for genericity reasons remove do not
       * return the last (new) variable in the solutions later on */
      if (gens->linear_form_base_coef > 0) {
        for (long i = 0; i < nb; ++i) {
          pts[i]->nvars--;
          mpz_clear(pts[i]->coords[pts[i]->nvars]->val_up);
          mpz_clear(pts[i]->coords[pts[i]->nvars]->val_do);
        }
      }
      /* If we changed the variable order for genericity reasons we have
       * to rechange the entries in the solution points. */
      /* This is to be done only when the parametrization is not requested */
      if (get_param == 0 && gens->change_var_order != -1 &&
          gens->change_var_order != (*mpz_paramp)->nvars - 1 &&
          gens->linear_form_base_coef == 0) {
        coord_t *tmp = malloc(sizeof(coord_t));
        const int32_t nvars = gens->nvars;
        int32_t lidx = gens->change_var_order;
        for (long i = 0; i < nb; ++i) {
          memcpy(tmp, pts[i]->coords[nvars - 1], sizeof(coord_t));
          memcpy(pts[i]->coords[nvars - 1], pts[i]->coords[lidx],
                 sizeof(coord_t));
          memcpy(pts[i]->coords[lidx], tmp, sizeof(coord_t));
        }
        free(tmp);
      }
      *real_pts_ptr = pts;
    }
  }
  return b;
}

void display_output(int b, int dim, int dquot, files_gb *files,
                    data_gens_ff_t *gens, param_t *param,
                    mpz_param_t *mpz_paramp, int get_param,
                    long *nb_real_roots_ptr, interval **real_roots_ptr,
                    real_point_t **real_pts_ptr, int info_level) {
  if (dquot == 0) {
    if (files->out_file != NULL) {
      FILE *ofile = fopen(files->out_file, "ab+");
      fprintf(ofile, "[-1]:\n");
      fclose(ofile);
    } else {
      fprintf(OUTSTREAM, "[-1]:\n");
    }
    return;
  }

  if (dim == 0 && dquot >= 0) {
    (*mpz_paramp)->nvars = gens->nvars;
    if (files->out_file != NULL) {
      FILE *ofile = fopen(files->out_file, "ab+");
      fprintf(ofile, "[0, ");
      if (get_param >= 1 || gens->field_char) {
        mpz_param_out_str_maple(ofile, gens, dquot, *mpz_paramp, param);
      }
      if (get_param <= 1 && gens->field_char == 0) {
        if (get_param) {
          fprintf(ofile, ",");
        }
        display_real_points(ofile, *real_pts_ptr, *nb_real_roots_ptr);
      }
      fprintf(ofile, "]:\n");
      fclose(ofile);
    } else {
      fprintf(OUTSTREAM, "[0, ");
      if (get_param >= 1 || gens->field_char) {
        mpz_param_out_str_maple(OUTSTREAM, gens, dquot, *mpz_paramp, param);
      }
      if (get_param <= 1 && gens->field_char == 0) {
        if (get_param) {
          fprintf(OUTSTREAM, ",");
        }
        display_real_points(OUTSTREAM, *real_pts_ptr, *nb_real_roots_ptr);
      }
      fprintf(OUTSTREAM, "]:\n");
    }
  }
  if (dim > 0) {
    if (info_level > 0) {
      fprintf(VERBSTREAM, "The ideal has positive dimension\n");
    }
    if (files->out_file != NULL) {
      FILE *ofile2 = fopen(files->out_file, "ab+");
      // 1 because dim is >0
      fprintf(ofile2, "[1, %d, -1, []]:\n", gens->nvars);
      fclose(ofile2);
    } else {
      fprintf(OUTSTREAM, "[1, %d, -1, []]:\n", gens->nvars);
    }
  }
}

void manage_output(int b, int dim, int dquot, files_gb *files,
                   data_gens_ff_t *gens, param_t *param,
                   mpz_param_t *mpz_paramp, int get_param,
                   long *nb_real_roots_ptr, interval **real_roots_ptr,
                   real_point_t **real_pts_ptr, int info_level) {
  if (b == 0) {
    output_timer_t ot;
    output_timer_start(&ot);
    display_output(b, dim, dquot, files, gens, param, mpz_paramp, get_param,
                   nb_real_roots_ptr, real_roots_ptr, real_pts_ptr, info_level);
    output_timer_stop(files, &ot);
  }
  if (b == -2) {
    fprintf(ERRSTREAM, "Characteristic of the field here shouldn't be positive\n");
    (*mpz_paramp)->dim = -2;
  }
  if (b == -3) {
    fprintf(ERRSTREAM, "Problem when checking meta data\n");
    (*mpz_paramp)->dim = -3;
  }
}

/* prints the reduced strong Groebner basis over the integers computed by
 * zz_modular_groebner_basis in the format of print_msolve_polynomials_ff */
static void print_zz_modular_basis(
        FILE *file,
        gb_modpoly_t modgbs,
        const data_gens_ff_t *gens
        )
{
    len_t i, j, k;

    const ht_t * const ht = modgbs->bht;
    const len_t nv  = ht->nv;
    const len_t ebl = ht->ebl;
    const len_t evl = ht->evl;

    fprintf(file, "#Reduced strong Groebner basis data\n");
    fprintf(file, "#---\n");
    fprintf(file, "#coefficient ring:     integers\n");
    fprintf(file, "#variable order:       ");
    for (i = 0; i < nv-1; ++i) {
        fprintf(file, "%s, ", gens->vnames[i]);
    }
    fprintf(file, "%s\n", gens->vnames[nv-1]);
    fprintf(file, "#monomial order:       graded reverse lexicographical\n");
    if (modgbs->ld == 1) {
        fprintf(file, "#length of basis:      1 element\n");
    } else {
        fprintf(file, "#length of basis:      %u elements sorted by increasing leading monomials\n", modgbs->ld);
    }
    fprintf(file, "#---\n");

    int *evi    =   (int *)malloc((unsigned long)nv * sizeof(int));
    if (ebl == 0) {
        for (i = 1; i < evl; ++i) {
            evi[i-1]    =   i;
        }
    } else {
        for (i = 1; i < ebl; ++i) {
            evi[i-1]    =   i;
        }
        for (i = ebl+1; i < evl; ++i) {
            evi[i-2]    =   i;
        }
    }
    fprintf(file, "[");
    for (i = 0; i < modgbs->ld; ++i) {
        /* the lead coefficient is 1, the coefficient of the j-th term
         * after the lead term is cf_qq[len-j] */
        const len_t len         = modgbs->modpolys[i]->len;
        const hm_t * const hm   = modgbs->hm[i] + OFFSET;
        const mpz_t * const cf  = modgbs->modpolys[i]->cf_qq;
        fprintf(file, "1");
        for (k = 0; k < nv; ++k) {
            if (modgbs->ldm[i*nv+k] > 0) {
                fprintf(file, "*%s^%u", gens->vnames[k], modgbs->ldm[i*nv+k]);
            }
        }
        for (j = 1; j <= len; ++j) {
            const mpz_t *c = &(cf[len-j]);
            if (mpz_sgn(*c) == 0) {
                continue;
            }
            gmp_fprintf(file, mpz_sgn(*c) < 0 ? "%Zd" : "+%Zd", *c);
            for (k = 0; k < nv; ++k) {
                if (ht->ev[hm[j]][evi[k]] > 0) {
                    fprintf(file, "*%s^%u", gens->vnames[k], ht->ev[hm[j]][evi[k]]);
                }
            }
        }
        if (i < modgbs->ld-1) {
            fprintf(file, ",\n");
        } else {
            fprintf(file, "]:\n");
        }
    }
    free(evi);
}

/* intermediate basis over the integers, lifted by zz_lift_intermediate_basis,
 * in the input format of initialize_gba_input_data_zz */
typedef struct {
    int32_t ngens;
    int32_t *lens;
    int32_t *exps;
    mpz_t **cfs;  /* numerator and denominator of each term */
    mpz_t *num;   /* the numerators */
    mpz_t one;    /* the common denominator */
    int64_t nterms;
} zz_lifted_t;

static void free_zz_lifted(
        zz_lifted_t *lb
        )
{
    for (int64_t i = 0; i < lb->nterms; ++i) {
        mpz_clear(lb->num[i]);
    }
    mpz_clear(lb->one);
    free(lb->num);
    free(lb->cfs);
    free(lb->exps);
    free(lb->lens);
}

/* frees the coefficients and monomials of the nel elements lifted by
 * zz_lift_intermediate_basis, but not the arrays cf, mon and len */
static void zz_clear_lifted_elements(
        mpz_t **cf,
        hm_t **mon,
        const len_t *len,
        const len_t nel
        )
{
    for (len_t i = 0; i < nel; ++i) {
        for (len_t j = 0; j < len[i]; ++j) {
            mpz_clear(cf[i][j]);
        }
        free(cf[i]);
        free(mon[i]);
    }
}

/* After rounds rounds of F4 over the integers all pivots have had lead
 * coefficients +-1, so the basis at this point is the integer lift of the
 * one computed modulo a prime. We compute it modulo primes, stopping F4
 * after rounds rounds and keeping all elements, also the redundant ones,
 * and lift its coefficients via the Chinese remainder theorem until the
 * lift does not change for two more primes. If some lead coefficient
 * other than +-1 occurs modulo a prime before, rounds is decreased.
 * Returns the number of rounds of the lifted basis, 0 if nothing has been
 * lifted. */
static int32_t zz_lift_intermediate_basis(
        zz_lifted_t *lb,
        bs_t *bs,
        md_t *st,
        int32_t rounds,
        const int32_t info_level
        )
{
    len_t i, j;

    const ht_t * const ht = bs->ht;
    const len_t nv  = ht->nv;
    const len_t ebl = ht->ebl;
    const len_t evl = ht->evl;

    /* lifted elements: lengths, monomials and coefficients */
    len_t nel   = 0;
    len_t *len  = NULL;
    hm_t **mon  = NULL;
    mpz_t **cf  = NULL;
    mpz_t m, t;
    mpz_inits(m, t, NULL);

    const int32_t info = st->info_level;
    st->info_level = 0;
    st->reduce_gb  = 0;

    uint32_t prime = next_prime(rand() % (1303905301 - (1<<30) + 1) + (1<<30));
    int32_t nprimes = 0, stable = 0, nbad = 0;
    while (rounds > 0 && stable < 2) {
        prime = next_prime(prime);
        if (prime >= 1303905299) {
            prime = next_prime(1<<30);
        }
        if (is_lucky_prime_ui(prime, bs)) {
            continue;
        }
        st->zz_max_rd   = rounds;
        st->zz_nonunit  = 0;
        st->f4_qq_round = 1;
        st->trace_level = NO_TRACER;
        int32_t err = 0;
        bs_t *lbs   = core_gba(bs, st, &err, prime);
        if (st->tr != NULL) {
            free_trace(&st->tr);
        }
        st->trace_level = NO_TRACER;
        int bad = err != 0 || lbs == NULL;
        if (st->zz_nonunit != 0) {
            /* the lift so far is not valid anymore */
            rounds = st->zz_rd;
            bad    = 1;
            zz_clear_lifted_elements(cf, mon, len, nel);
            nel = nprimes = stable = 0;
        }
        if (bad == 0 && nprimes > 0) {
            /* the elements must be the same modulo all primes */
            int differ = 0;
            len_t k = 0;
            for (i = 0; differ == 0 && i < lbs->ld; ++i) {
                const hm_t * const row = lbs->hm[i];
                if (row == NULL) {
                    continue;
                }
                if (k >= nel || row[LENGTH] != len[k]
                        || memcmp(row + OFFSET, mon[k],
                            (uint64_t)len[k] * sizeof(hm_t)) != 0) {
                    differ = 1;
                }
                k++;
            }
            if (k != nel) {
                differ = 1;
            }
            /* either the primes lifted so far or this one are unlucky:
             * the lift starts again with this prime, so that an unlucky
             * first prime does not make all the next ones bad */
            if (differ != 0) {
                zz_clear_lifted_elements(cf, mon, len, nel);
                nel = nprimes = stable = 0;
                if (++nbad > 10) {
                    rounds = 0;
                }
            }
        }
        if (bad == 0 && nprimes == 0) {
            nel = 0;
            for (i = 0; i < lbs->ld; ++i) {
                nel += lbs->hm[i] != NULL;
            }
            len = realloc(len, (uint64_t)nel * sizeof(len_t));
            mon = realloc(mon, (uint64_t)nel * sizeof(hm_t *));
            cf  = realloc(cf, (uint64_t)nel * sizeof(mpz_t *));
            len_t k = 0;
            for (i = 0; i < lbs->ld; ++i) {
                const hm_t * const row = lbs->hm[i];
                if (row == NULL) {
                    continue;
                }
                len[k] = row[LENGTH];
                mon[k] = malloc((uint64_t)len[k] * sizeof(hm_t));
                memcpy(mon[k], row + OFFSET, (uint64_t)len[k] * sizeof(hm_t));
                cf[k]  = malloc((uint64_t)len[k] * sizeof(mpz_t));
                const cf32_t * const c = lbs->cf_32[row[COEFFS]];
                for (j = 0; j < len[k]; ++j) {
                    mpz_init_set_ui(cf[k][j], c[j]);
                    if (c[j] > prime / 2) {
                        mpz_sub_ui(cf[k][j], cf[k][j], prime);
                    }
                }
                k++;
            }
            mpz_set_ui(m, prime);
            nprimes = 1;
        } else if (bad == 0) {
            /* x + m * ((c - x) / m mod p), in the symmetric range */
            int changed = 0;
            const uint64_t mi = mpz_fdiv_ui(m, prime);
            const uint64_t inv = mod_p_inverse_32((uint32_t)mi, prime);
            len_t k = 0;
            for (i = 0; i < lbs->ld; ++i) {
                const hm_t * const row = lbs->hm[i];
                if (row == NULL) {
                    continue;
                }
                const cf32_t * const c = lbs->cf_32[row[COEFFS]];
                for (j = 0; j < len[k]; ++j) {
                    const uint64_t x = mpz_fdiv_ui(cf[k][j], prime);
                    if (x == c[j]) {
                        continue;
                    }
                    changed = 1;
                    const uint64_t d = ((uint64_t)c[j] + prime - x) % prime;
                    mpz_addmul_ui(cf[k][j], m, (d * inv) % prime);
                }
                k++;
            }
            mpz_mul_ui(m, m, prime);
            if (changed != 0) {
                mpz_fdiv_q_2exp(t, m, 1);
                for (k = 0; k < nel; ++k) {
                    for (j = 0; j < len[k]; ++j) {
                        if (mpz_cmp(cf[k][j], t) > 0) {
                            mpz_sub(cf[k][j], cf[k][j], m);
                        }
                    }
                }
            }
            nprimes++;
            stable = changed ? 0 : stable + 1;
        }
        if (lbs != NULL) {
            free_basis_without_hash_table(&lbs);
        }
        if (bad != 0 && ++nbad > 10) {
            rounds = 0;
        }
    }
    st->info_level = info;
    if (rounds > 0) {
        int *evi = (int *)malloc((unsigned long)nv * sizeof(int));
        if (ebl == 0) {
            for (i = 1; i < evl; ++i) {
                evi[i-1] = i;
            }
        } else {
            for (i = 1; i < ebl; ++i) {
                evi[i-1] = i;
            }
            for (i = ebl+1; i < evl; ++i) {
                evi[i-2] = i;
            }
        }
        lb->ngens  = nel;
        lb->nterms = 0;
        for (i = 0; i < nel; ++i) {
            lb->nterms += len[i];
        }
        lb->lens = malloc((uint64_t)nel * sizeof(int32_t));
        lb->exps = malloc((uint64_t)lb->nterms * nv * sizeof(int32_t));
        lb->cfs  = malloc((uint64_t)lb->nterms * 2 * sizeof(mpz_t *));
        lb->num  = malloc((uint64_t)lb->nterms * sizeof(mpz_t));
        mpz_init_set_ui(lb->one, 1);
        int64_t l = 0;
        for (i = 0; i < nel; ++i) {
            lb->lens[i] = len[i];
            for (j = 0; j < len[i]; ++j) {
                for (len_t k = 0; k < nv; ++k) {
                    lb->exps[l*nv+k] = ht->ev[mon[i][j]][evi[k]];
                }
                mpz_init_set(lb->num[l], cf[i][j]);
                lb->cfs[2*l]   = &(lb->num[l]);
                lb->cfs[2*l+1] = &(lb->one);
                l++;
            }
        }
        free(evi);
        if (info_level > 0) {
            fprintf(VERBSTREAM, "Lifted the basis after %d rounds, ", rounds);
            fprintf(VERBSTREAM, "%u elements, %d primes.\n", nel, nprimes);
        }
    }
    zz_clear_lifted_elements(cf, mon, len, nel);
    free(cf);
    free(mon);
    free(len);
    mpz_clears(m, t, NULL);

    return rounds;
}

/* As long as all pivots have lead coefficients +-1, F4 over the integers
 * does no gcd steps, and its computation modulo a prime is the image of the
 * integer computation. Its reduced basis is then monic and integral, and it
 * is the reduced strong Groebner basis. So we first try the multi-modular
 * computation over the rationals, checking modulo every prime used that all
 * new pivots have lead coefficients +-1, see st->zz_unit.
 * bs, bht and st are the input data initialized for the integers, they are
 * freed. Returns 1 if the basis has been computed, then it is given by
 * modgbspp and has to be freed with gb_modpoly_clear, which also frees the
 * hash table of bs. Returns 0 if some lead coefficient is not +-1 and F4
 * over the integers has to be used.
 * If this happens only after some rounds, the basis after these rounds is
 * lifted to lb, then 2 is returned and F4 over the integers starts with
 * the elements of lb. */
static int zz_modular_groebner_basis(
        zz_lifted_t *lb,
        gb_modpoly_t **modgbspp,
        bs_t *bs,
        ht_t *bht,
        md_t *st,
        const int32_t gb_prime_bits,
        const int32_t gb_local_threads,
        const int32_t info_level
        )
{
    len_t i, j;
    int ok = 1;

    /* the input elements need lead coefficients +-1, they are made
     * positive during the initialization */
    for (i = 0; i < bs->ld; ++i) {
        if (mpz_cmp_ui(bs->cf_qq[bs->hm[i][COEFFS]][0], 1) != 0) {
            ok = 0;
            break;
        }
    }
    gb_modpoly_t *modgbsp = NULL;
    mstrace_t msd;
    if (ok == 1) {
        if (info_level > 0) {
            fprintf(VERBSTREAM, "\nAll input lead coefficients are +-1, ");
            fprintf(VERBSTREAM, "trying a multi-modular computation.\n");
        }
        st->zz         = 0;
        st->zz_unit    = 1;
        st->zz_nonunit = 0;
        st->zz_rd      = 0;
        st->zz_max_rd  = 0;
        /* the check needs the exact sparse linear algebra */
        st->laopt      = 2;
        initialize_mstrace(msd, st, bs);
        int32_t err = 0;
        modgbsp = calloc(1, sizeof(gb_modpoly_t));
        /* the primes have the size chosen for -g 2 over the rationals
         * (option --gb-prime-bits); the check of the lead coefficients
         * is done by the same linear algebra for all sizes */
        modgbsp = core_groebner_qq(modgbsp, bs, msd, st, &err, 0, 2,
                gb_prime_bits, gb_local_threads);
        if (err == 3 || st->zz_nonunit != 0) {
            ok = 0;
            if (st->zz_rd > 0) {
                if (info_level > 0) {
                    fprintf(VERBSTREAM, "\nSome lead coefficient is not +-1 ");
                    fprintf(VERBSTREAM, "after %d rounds.\n", st->zz_rd);
                }
                free_mstrace(msd, st);
                free_trace(&st->tr);
                if ((*modgbsp)->modpolys != NULL) {
                    gb_modpoly_without_hash_table_clear((*modgbsp));
                }
                free(modgbsp);
                modgbsp = NULL;
                st->trace_level = NO_TRACER;
                if (zz_lift_intermediate_basis(lb, bs, st, st->zz_rd,
                            info_level) > 0) {
                    ok = 2;
                }
            }
        } else {
            if (err) {
                fprintf(ERRSTREAM,"Problem with groebner_qq, stopped computation (%d).\n", err);
                exit(1);
            }
            /* the basis is monic and integral, the common denominator is
             * stored in lm */
            gb_modpoly_array_struct *gb = (*modgbsp);
            for (i = 0; ok == 1 && i < gb->ld; ++i) {
                for (j = 0; j < gb->modpolys[i]->len; ++j) {
                    if (!mpz_divisible_p(gb->modpolys[i]->cf_qq[j],
                                gb->modpolys[i]->lm)) {
                        ok = 0;
                        break;
                    }
                    mpz_divexact(gb->modpolys[i]->cf_qq[j],
                            gb->modpolys[i]->cf_qq[j], gb->modpolys[i]->lm);
                }
                mpz_set_ui(gb->modpolys[i]->lm, 1);
            }
        }
        if (ok != 1 && info_level > 0) {
            fprintf(VERBSTREAM, "\nSome lead coefficient is not +-1, ");
            fprintf(VERBSTREAM, "switching to F4 over the integers.\n");
        }
        if (modgbsp != NULL) {
            free_mstrace(msd, st);
            free_trace(&st->tr);
            if (ok != 1) {
                if ((*modgbsp)->modpolys != NULL) {
                    gb_modpoly_without_hash_table_clear((*modgbsp));
                }
                free(modgbsp);
            }
        }
    }
    if (ok == 1) {
        /* the result uses the hash table of bs, so this is kept */
        free_basis_without_hash_table(&bs);
        *modgbspp = modgbsp;
    } else {
        free_shared_hash_data(bht);
        free_basis(&bs);
    }
    free(st);

    return ok;
}

/* Frees what a one-shot Groebner basis branch of core_msolve leaves behind:
 * the basis bs with its hash table, a further basis sharing that table (the
 * saturating element, the elements to be reduced), the meta data and the
 * arrays filled by export_results_from_gba, when exported is nonzero. */
static void free_gba_branch_data(
        bs_t **bsp,
        bs_t **auxp,
        md_t **stp,
        int32_t **blen,
        int32_t **bexp,
        void **bcf,
        const int exported
        )
{
    if (exported) {
        free(*blen);
        free(*bexp);
        free(*bcf);
        *blen = NULL;
        *bexp = NULL;
        *bcf  = NULL;
    }
    if (auxp != NULL && *auxp != NULL) {
        free_basis_without_hash_table(auxp);
    }
    if (*bsp != NULL) {
        free_shared_hash_data((*bsp)->ht);
        free_basis(bsp);
    }
    if (*stp != NULL) {
        free_meta_data(stp);
    }
}

/* Frees the result buffers of core_msolve and the primes kept across its
 * genericity restarts. */
static void free_core_msolve_buffers(
        int32_t **bldp,
        int32_t ***blenp,
        int32_t ***bexpp,
        void ***bcfp,
        primes_t **init_primesp
        )
{
    free(*bldp);
    *bldp = NULL;
    free(*blenp);
    *blenp = NULL;
    free(*bexpp);
    *bexpp = NULL;
    free(*bcfp);
    *bcfp = NULL;
    if (*init_primesp != NULL) {
        free_lucky_primes(init_primesp);
    }
}

int core_msolve(
  int32_t la_option,
  int32_t use_signatures,
  int32_t nr_threads,
  int32_t info_level,
  int32_t initial_hts,
  int32_t max_pairs,
  int32_t elim_block_len,
  int32_t update_ht,
  int32_t generate_pbm,
  int32_t reduce_gb,
  int32_t print_gb,
  int32_t truncate_lifting,
  int32_t get_param,
  int32_t genericity_handling,
  int32_t unstable_staircase,
  int32_t saturate,
  int32_t colon,
  int32_t normal_form,
  int32_t normal_form_matrix,
  int32_t is_gb,
  int32_t lift_matrix,
  int32_t precision,
  files_gb *files,
  data_gens_ff_t *gens,
  param_t **paramp,
  mpz_param_t *mpz_paramp,
  long *nb_real_roots_ptr,
  interval **real_roots_ptr,
  real_point_t **real_pts_ptr
  )
{

    param_t *param  = NULL;
    int32_t *bld    = NULL;
    int32_t **blen  = NULL;
    int32_t **bexp  = NULL;
    void **bcf      = NULL;
    primes_t *init_primes = NULL;
    int b           = 0;
    /* counter for randomly chosen linear forms */
    int round = -1;
    /* degree of the minimal polynomial for random linear forms,
       when over Q */
    int minpolydeg = -1;
    int oldminpolydeg = -1;
    int is0dim = -1;

    if(gens->field_char == 0 && la_option == 45){
        /* the basis is only proven over prime fields */
        la_option = 2;
    }
    if(0 < gens->field_char && gens->field_char < (1 << 15) && la_option > 2){
        if(info_level){
            fprintf(ERRSTREAM, "Warning: characteristic is too low for choosing \nprobabilistic linear algebra\n");
            fprintf(ERRSTREAM, "\t linear algebra option set to 2\n");
        }
        la_option = 2;
    }

restart:

    param = NULL;
    bld   = malloc(sizeof(int32_t));
    blen  = malloc(sizeof(int32_t *));
    bexp  = malloc(sizeof(int32_t *));
    bcf   = malloc(sizeof(void *));
    b     = 0;

    if (gens->zz != 0) {
        /* strong Groebner bases over the integers are computed directly by
         * F4 with integer coefficients */
        int ok = 1;
        if (print_gb == 0 || use_signatures > 0 || saturate > 0
                || colon > 0 || normal_form > 0) {
            fprintf(ERRSTREAM, "Over the integers msolve only computes ");
            fprintf(ERRSTREAM, "strong Groebner bases (option -g).\n");
            ok = 0;
        }
        for (int64_t i = 0; ok && i < gens->nterms; ++i) {
            if (mpz_cmp_ui(*(gens->mpz_cfs[2*i+1]), 1) != 0) {
                fprintf(ERRSTREAM, "Over the integers all coefficients ");
                fprintf(ERRSTREAM, "must be integers.\n");
                ok = 0;
            }
        }
        if (ok == 0) {
            free(bld);
            free(blen);
            free(bexp);
            free(bcf);
            return -1;
        }
        bs_t *bs    = NULL;
        ht_t *bht   = NULL;
        md_t *st    = NULL;
        int32_t err = 0;

        int success = initialize_gba_input_data_zz(&bs, &bht, &st,
                gens->lens, gens->exps, (void *)gens->mpz_cfs,
                0, 0 /* DRL order */, elim_block_len,
                gens->nvars, gens->ngens, 0 /* # normal forms */,
                initial_hts, nr_threads, max_pairs, update_ht, la_option,
                0 /* use_signatures */, 1 /* reduce_gb */, 0,
                0 /* truncate_lifting */, info_level);
        if (success != 1) {
            fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
            exit(1);
        }
        if (print_gb == 2 && elim_block_len == 0) {
            zz_lifted_t lb;
            gb_modpoly_t *modgbsp = NULL;
            const int mod = zz_modular_groebner_basis(&lb, &modgbsp, bs, bht,
                    st, gens->gb_prime_bits, gens->gb_local_threads,
                    info_level);
            if (mod == 1) {
                if (files->out_file != NULL) {
                    FILE *ofile = fopen(files->out_file, "ab");
                    print_zz_modular_basis(ofile, (*modgbsp), gens);
                    fclose(ofile);
                } else {
                    print_zz_modular_basis(OUTSTREAM, (*modgbsp), gens);
                }
                gb_modpoly_clear((*modgbsp));
                free(modgbsp);
                free(bld);
                free(blen);
                free(bexp);
                free(bcf);
                return 0;
            }
            /* F4 over the integers starts with the lifted basis or with
             * the input generators */
            success = initialize_gba_input_data_zz(&bs, &bht, &st,
                    mod == 2 ? lb.lens : gens->lens,
                    mod == 2 ? lb.exps : gens->exps,
                    mod == 2 ? (void *)lb.cfs : (void *)gens->mpz_cfs,
                    0, 0 /* DRL order */, elim_block_len,
                    gens->nvars, mod == 2 ? lb.ngens : gens->ngens,
                    0 /* # normal forms */,
                    initial_hts, nr_threads, max_pairs, update_ht, la_option,
                    0 /* use_signatures */, 1 /* reduce_gb */, 0,
                    0 /* truncate_lifting */, info_level);
            if (mod == 2) {
                free_zz_lifted(&lb);
            }
            if (success != 1) {
                fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
                exit(1);
            }
        }
        bs = core_gba(bs, st, &err, 0);
        if (err) {
            fprintf(ERRSTREAM,"Problem with F4, stopped computation.\n");
            exit(1);
        }
        print_ff_basis_data(files->out_file, "ab", bs, bs->ht, st, gens,
                print_gb);

        free_shared_hash_data(bht);
        free_basis(&bs);
        free(st);
        free(bld);
        free(blen);
        free(bexp);
        free(bcf);
        return 0;
    }

    if(gens->field_char > INT32_MAX || is_gf2_ext(gens->field_char)
            || gens->boolean){
        /* for field characteristics >= 2^31 only Groebner bases can be
         * computed, F4 works with 64 bit coefficients then. The same
         * holds for GF(16) and GF(256) given by the field characteristics
         * 16 and 256, and for the Boolean ring over GF(2). */
        /* no change of order (-g 3) either: FGLM needs a prime field of
         * characteristic < 2^31 */
        if (print_gb == 0 || PRINT_LEX_GB(print_gb) || use_signatures > 0
                || saturate > 0 || colon > 0 || normal_form > 0) {
            if (gens->boolean) {
                fprintf(ERRSTREAM, "In the boolean ring msolve ");
            } else if (is_gf2_ext(gens->field_char)) {
                fprintf(ERRSTREAM, "Over GF(16) and GF(256) msolve ");
            } else {
                fprintf(ERRSTREAM, "For field characteristics >= 2^31 msolve ");
            }
            fprintf(ERRSTREAM, "only computes Groebner bases (option -g 1 or -g 2).\n");
            free(bld);
            free(blen);
            free(bexp);
            free(bcf);
            return -1;
        }
        bs_t *bs    = NULL;
        ht_t *bht   = NULL;
        md_t *st    = NULL;
        int32_t err = 0;

        void *cfs = (void *)gens->cfs_64;
        uint64_t fc = gens->field_char;
        if (gens->boolean) {
            cfs = (void *)gens->cfs;
            make_input_boolean(gens);
            if (gens->ngens == 0) {
                /* all input polynomials vanish in the Boolean ring */
                FILE *ofile = files->out_file != NULL ?
                    fopen(files->out_file, "ab") : stdout;
                fprintf(ofile, "[0]:\n");
                if (ofile != stdout) {
                    fclose(ofile);
                }
                free(bld);
                free(blen);
                free(bexp);
                free(bcf);
                return 0;
            }
            if (gens->boolean_zeros) {
                /* special handling via the common zeros */
                int ret = -1;
                if (elim_block_len > 0) {
                    fprintf(ERRSTREAM, "The computation via the common ");
                    fprintf(ERRSTREAM, "zeros (option --boolean-zeros) ");
                    fprintf(ERRSTREAM, "does not support elimination ");
                    fprintf(ERRSTREAM, "orders.\n");
                } else {
                    ret = boolean_zeros_gb(gens, files->out_file, gens->lex,
                            print_gb, nr_threads, info_level);
                }
                free(bld);
                free(blen);
                free(bexp);
                free(bcf);
                return ret;
            }
        }
        if (is_gf2_ext(fc)) {
            /* the import of the data removes terms with zero coefficient,
             * e.g. from even integer coefficients */
            cfs = (void *)gens->cfs;
            /* if all coefficients lie in the prime field GF(2), so does
             * the reduced Groebner basis, thus we compute it over GF(2) */
            int64_t i = 0;
            while (i < gens->nterms && (uint32_t)gens->cfs[i] <= 1) {
                ++i;
            }
            if (i == gens->nterms) {
                fc = 2;
                if (info_level > 0) {
                    fprintf(VERBSTREAM, "All coefficients lie in GF(2), ");
                    fprintf(VERBSTREAM, "computing over GF(2).\n");
                }
            }
        }
        /* in the Boolean ring the input statistics are printed below,
         * once st knows that it computes in the Boolean ring */
        int success = initialize_gba_input_data(&bs, &bht, &st,
                gens->lens, gens->exps, cfs,
                fc, 0 /* DRL order */, elim_block_len,
                gens->nvars, gens->ngens, 0 /* # normal forms */,
                initial_hts, nr_threads, max_pairs, update_ht, la_option,
                0 /* use_signatures */, 1 /* reduce_gb */, 0,
                0 /* truncate_lifting */, gens->boolean ? 0 : info_level);

        if (success != 1) {
            fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
            exit(1);
        }
        if (gens->boolean) {
            st->boolean     = 1;
            bht->boolean    = 1;
            bs->ht->boolean = 1;
            st->info_level  = info_level;
            print_initial_statistics(VERBSTREAM, st);
        }
        st->elim_drl = gens->elim_drl;
        bs = core_gba(bs, st, &err, fc);
        if (err) {
            fprintf(ERRSTREAM,"Problem with F4, stopped computation.\n");
            exit(1);
        }
        /* a basis computed over GF(2) has only coefficients 1, these
         * are printed as elements of the given field */
        st->fc = gens->field_char;
        if (gens->field_char <= UINT32_MAX) {
            st->gfc = (uint32_t)gens->field_char;
        }
        output_timer_t ot;
        output_timer_start(&ot);
        print_ff_basis_data(files->out_file, "ab", bs, bs->ht, st, gens,
                print_gb);
        output_timer_stop(files, &ot);

        free_shared_hash_data(bht);
        free_basis(&bs);
        free(st);
        free(bld);
        free(blen);
        free(bexp);
        free(bcf);
        return 0;
    }
    if(gens->field_char > 0){
        if (use_signatures > 0) {
            /* timings */
            double ct0, ct1, rt0, rt1;
            ct0 = cputime();
            rt0 = realtime();

            /* data structures for basis, hash table and statistics */
            bs_t *bs    = NULL;
            ht_t *bht   = NULL;
            md_t *st  = NULL;

            /* for (int ii = 0; ii<gens->nvars; ++ii) {
             *     mul[ii] = 1;
             * } */

            int success = 0;

            success = initialize_gba_input_data(&bs, &bht, &st,
                    gens->lens, gens->exps, (void *)gens->cfs,
                    1073741827, 0 /* DRL order */, elim_block_len, gens->nvars,
                    /* gens->field_char, 0 [> DRL order <], gens->nvars, */
                    gens->ngens, saturate, initial_hts, nr_threads, max_pairs,
                    update_ht, la_option, use_signatures, 1 /* reduce_gb */, 0,
                    0 /*truncate_lifting */, info_level);

            if (st->homogeneous != 1) {
                fprintf(ERRSTREAM,
                        "Input system must be homogeneous.\n");
                exit(1);
            }

            st->gfc  = gens->field_char;
            if(info_level){
                fprintf(VERBSTREAM,
                        "NOTE: Field characteristic is now corrected to %u\n",
                        st->gfc);
            }
            if (!success) {
                fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
                exit(1);
            }
            /* compute a gb for initial generators */
            success = core_sba_schreyer(&bs, &bht, &st);

            if (!success) {
                fprintf(ERRSTREAM,"Problem with sba, stopped computation.\n");
                exit(1);
            }
            int64_t nb  = export_results_from_gba(bld, blen, bexp,
                    bcf, &malloc, &bs, &bht, &st);

            /* timings */
            ct1 = cputime();
            rt1 = realtime();
            st->f4_ctime = ct1 - ct0;
            st->f4_rtime = rt1 - rt0;

            get_and_print_final_statistics(VERBSTREAM, st, bs);

            if(nb==0){
                fprintf(ERRSTREAM, "Something went wrong during the computation\n");
                return -1;
            }
            return 0;
        }

        if (saturate == 1) { /* positive characteristic */
            /* timings */
            double ct0, ct1, rt0, rt1;
            ct0 = cputime();
            rt0 = realtime();

            /* data structures for basis, hash table and statistics */
            bs_t *bs    = NULL;
            bs_t *sat   = NULL;
            ht_t *bht   = NULL;
            md_t *st  = NULL;

            /* for (int ii = 0; ii<gens->nvars; ++ii) {
             *     mul[ii] = 1;
             * } */

            int32_t error = 0;
            int success   = 0;

            if(check_ff_bits(gens->field_char) < 32){
              fprintf(ERRSTREAM, "Error: not implemented yet (prime field of too low characteristic)\n");
              return 1;
            }
            /*             initialize generators of ideal, note the "gens->ngens-normal_form" which
             *             means that we only take the first nr_gens-normal_form generators from
             *             the input file, the last normal_form polynomial in the file will
             *             be reduced w.r.t. the basis
             *
             *             NOTE: There is a little hack here, instead of gens->field_char we
             *             give 1073741827 as parameter, which ensures that all F4 internal
             *             routines are the 32-bit implementations (since nf is at the moment
             *             only implemented for 32-bit elements). Later on we set st-fc by hand
             *             to the correct field characteristic. */
            success = initialize_gba_input_data(&bs, &bht, &st,
                    gens->lens, gens->exps, (void *)gens->cfs,
                    gens->field_char, 0 /* DRL order */, elim_block_len, gens->nvars,
                    /* gens->field_char, 0 [> DRL order <], gens->nvars, */
                    gens->ngens, saturate, initial_hts, nr_threads, max_pairs,
                    update_ht, la_option, use_signatures, 1 /* reduce_gb */, 0,
                    0 /*truncate_lifting */, info_level);

            if (!success) {
                fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
                exit(1);
            }

            st->gfc = gens->field_char;

            if (is_gb == 1) {
                for (len_t k = 0; k < bs->ld; ++k) {
                    bs->lmps[k] = k;
                    bs->lm[k]   = bht->hd[bs->hm[k][OFFSET]].sdm;
                    bs->lml     = bs->ld;
                }
            } else {
                sat = initialize_basis(st, bht);
                import_input_data(sat, st, gens->ngens-saturate, gens->ngens, gens->lens, gens->exps, (void *)gens->cfs, NULL);

                sat->ld = sat->lml  =  saturate;
                /* normalize_initial_basis(tbr, st->gfc); */
                for (int k = 0; k < saturate; ++k) {
                    sat->lmps[k]  = k; /* fix input element in tbr */
                }

                /* compute a gb for initial generators */
                success = core_f4sat(bs, sat, st, &error);

                if (!success) {
                    fprintf(ERRSTREAM,"Problem with f4sat, stopped computation.\n");
                    exit(1);
                }
                int64_t nb  = export_results_from_gba(bld, blen, bexp,
                        bcf, &malloc, &bs, &bht, &st);

                /* timings */
                ct1 = cputime();
                rt1 = realtime();
                st->f4_ctime = ct1 - ct0;
                st->f4_rtime = rt1 - rt0;

                get_and_print_final_statistics(VERBSTREAM, st, bs);

                if(nb==0){
                    fprintf(ERRSTREAM, "Something went wrong during the computation\n");
                    return -1;
                }
                if (print_gb) {
		  output_timer_t ot;
		  output_timer_start(&ot);
		  print_ff_basis_data(files->out_file, "ab", bs, bht,
                    st, gens, print_gb);
		  output_timer_stop(files, &ot);
		}
            }
            /* core_f4sat frees sat */
            free_gba_branch_data(&bs, NULL, &st, blen, bexp, bcf, is_gb != 1);
            free_core_msolve_buffers(&bld, &blen, &bexp, &bcf, &init_primes);
            return 0;
        }
	if (colon == 1) {
	    /* colon is 1 */
            /* data structures for basis, hash table and statistics */
            bs_t *bs    = NULL;
            bs_t *tbr   = NULL;
            ht_t *bht   = NULL;
            md_t *st  = NULL;

	    double ct0, rt0, ct0p, rt0p, ct1, rt1, ct2, rt2, ct3, rt3, ct4, rt4;
	    ct0 = cputime();
	    rt0 = realtime();

            /* generate array for storing multiplier for polynomial
             * to be reduced by basis */

            exp_t *mul  = (exp_t *)calloc(gens->nvars, sizeof(exp_t));

            /* for (int ii = 0; ii<gens->nvars; ++ii) {
             *     mul[ii] = 1;
             * } */
            int32_t err = 0;

            /* initialize generators of ideal, note the "gens->ngens-1_form" which
             * means that we only take the first nr_gens-1 generators from
             * the input file, the last polynomial in the file will
             * be reduced w.r.t. the basis
             *
             * NOTE: There is a little hack here, instead of gens->field_char we
             * give 1073741827 as parameter, which ensures that all F4 internal
             * routines are the 32-bit implementations (since nf is at the moment
             * only implemented for 32-bit elements). Later on we set st-fc by hand
             * to the correct field characteristic. */
            int success = initialize_gba_input_data(&bs, &bht, &st,
                    gens->lens, gens->exps, (void *)gens->cfs,
                    1073741827, 0 /* DRL order */, elim_block_len, gens->nvars,
                    /* gens->field_char, 0 [> DRL order <], gens->nvars, */
                    gens->ngens, 1, initial_hts, nr_threads, max_pairs,
                    update_ht, la_option, use_signatures, 1 /* reduce_gb */, 0,
                    0 /*truncate_lifting */, info_level);

	    st->gfc  = gens->field_char;
            if(info_level){
                fprintf(VERBSTREAM,
                        "NOTE: Field characteristic is now corrected to %u\n",
                        st->gfc);
            }
            if (!success) {
                fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
                exit(1);
            }

	    ct0p = cputime();
	    rt0p = realtime();
	    if (info_level) {
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	      fprintf(VERBSTREAM, "INIT   TIMING %13.2f sec (REAL) / %5.2f sec (CPU)\n",
		      rt0p-rt0, ct0p-ct0);
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	    }
            if (is_gb == 1) {
                for (len_t k = 0; k < bs->ld; ++k) {
                    bs->lmps[k] = k;
                    bs->lm[k]   = bht->hd[bs->hm[k][OFFSET]].sdm;
                    bs->lml     = bs->ld;
                }
            } else {

                /* compute a gb for initial generators */
                bs = core_gba(bs, st, &err, gens->field_char);

                if (err) {
                    fprintf(ERRSTREAM,"Problem with F4, stopped computation.\n");
                    exit(1);
                }
            }
	    export_results_from_gba(bld, blen, bexp,
						  bcf, &malloc, &bs, &bht, &st);
        fprintf(VERBSTREAM, "size of basis: %u\n", bs->lml);
	    ct1 = cputime();
	    rt1 = realtime();
	    if (info_level) {
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	      fprintf(VERBSTREAM, "F4     TIMING %13.2f sec (REAL) / %5.2f sec (CPU)\n",
		      rt1-rt0p, ct1-ct0p);
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	    }

            /* initialize data for elements to be reduced,
             * NOTE: Don't initialize BEFORE running core_f4, bht may
             * change, so hash values of tbr may become wrong. */
            tbr = initialize_basis(st, bht);
            import_input_data(tbr, st, gens->ngens-1, gens->ngens, gens->lens, gens->exps, (void *)gens->cfs, NULL);
            tbr->ld = tbr->lml  =  1;
            /* normalize_initial_basis(tbr, st->gfc); */
            for (int k = 0; k < 1; ++k) {
                tbr->lmps[k]  = k; /* fix input element in tbr */
            }

            /* compute normal form of last element in tbr */

            tbr = core_nf(tbr, st, mul, bs, &err, 0);

            if (err) {
                fprintf(ERRSTREAM,"Problem with normalform, stopped computation.\n");
                exit(1);
            }
            /* print reduced element in tbr, last one is the input element */
	    /* printf ("normal form:\n"); */
            /* print_msolve_polynomials_ff(VERBSTREAM, 1, tbr->lml, tbr, bht, */
	    /* 				st, gens->vnames, 0); */
	    ct2 = cputime();
	    rt2 = realtime();
	    if (info_level) {
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	      fprintf(VERBSTREAM, "NF     TIMING %13.2f sec (REAL) / %5.2f sec (CPU)\n",
		      rt2-rt1, ct2-ct1);
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	    }
            /* print all reduced elements in tbr, first  one
             * is the input element */
            /* print_msolve_polynomials_ff(VERBSTREAM, 1, tbr->lml, tbr, bht, */
	    /* 				st, gens->vnames, 0); */
	    /* printf("\n"); */
	    /* list of monomials */
	    /* size of the list */
	    long suppsize= tbr->hm[tbr->lmps[1]][LENGTH]; // bs->hm[bs->lmps[1]][LENGTH]
	    fprintf(VERBSTREAM, "Length of the support of phi: %lu\n",
		   suppsize);

	    /* sht and hcm will store the support of the normal form in tbr. */
	    ht_t *sht   = initialize_secondary_hash_table(bht, st);
	    hi_t *hcm   = (hi_t *)malloc(sizeof(hi_t));
	    mat_t *mat  = (mat_t *)calloc(1, sizeof(mat_t));

	    /* printf("Starts computation of normal form matrix\n"); */
	    get_normal_form_matrix(tbr, bht, 1,
				   st, &sht, &hcm, &mat);
	    fprintf(VERBSTREAM, "Length of union of support of all normal forms: %u\n",
		   mat->nc);

	    /* printf("\nUnion of support, sorted by decreasing monomial order:\n"); */
	    /* for (len_t k = 0; k < mat->nc; ++k) { */
	    /*   for (len_t l = 1; l <= sht->nv; ++l) { */
	    /* 	printf("%2u ", sht->ev[hcm[k]][l]); */
	    /*   } */
	    /*   printf("\n"); */
	    /* } */

	    int32_t *bcf_ff = (int32_t *)(*bcf);
	    int32_t *bexp_lm = get_lead_monomials(bld, blen, bexp, gens);

	    long maxdeg = sht->ev[hcm[0]][0]; /* degree of the normal
						 form */
	    for (long i = 0; i < bld[0]; i++) {
	      long degi = 0;
	      for (long k = 0; k < gens->nvars; k++) {
		degi += bexp_lm[i*gens->nvars+k];
	      }
	      maxdeg = MAX(maxdeg,degi);
	    }
	    printf ("Maximal degree of the truncated staircase: %ld\n",maxdeg);
	    long dquot;
#define ZERO 0
#if ZERO
	    int32_t *lmb= monomial_basis_colon (bld[0],
						gens->nvars, bexp_lm,
						&dquot, maxdeg);
#else
	    int32_t *lmb= monomial_basis_colon_no_zero (bld[0],
						 gens->nvars, bexp_lm,
						 &dquot, maxdeg);
#endif
	    /* printf("\nMonomial basis:\n"); */
	    /* for (len_t k = 0; k < dquot; ++k) { */
	    /*   for (len_t l = 0; l < gens->nvars; ++l){ */
	    /* 	printf("%2u ", lmb[k*gens->nvars+l]); */
	    /*   } */
	    /*   printf("\n"); */
	    /* } */
	    fprintf(VERBSTREAM, "Subspace of quotient algebra has dimension: %ld\n",dquot);
	    uint32_t * leftvector = calloc(dquot,sizeof (uint32_t));
	    uint32_t ** leftvectorsparam = malloc(2*(gens->nvars-1)*sizeof (uint32_t *));
	    for (long i = 0; i < 2*(gens->nvars-1); i++) {
	      leftvectorsparam[i] = calloc(dquot,sizeof (uint32_t));
	    }

	    /* we assume that the support of phi is enough to encode
	     * the multiplication matrix */
	    /* we need the nf of sigma x_n for all sigma is this
	       support */
#if ZERO
	    sp_matfglmcol_t  *matrix
	      = build_matrixn_colon(lmb, dquot, bld[0], blen, bexp, bcf_ff,
				    bexp_lm, tbr, bht, st, mul, bs,
				    gens->nvars, gens->field_char,
				    maxdeg, gens,
				    leftvector, leftvectorsparam,
				    suppsize);
#else
	    sp_matfglmcol_t  *matrix
	      = build_matrixn_colon_no_zero(lmb, dquot, bld[0], blen, bexp, bcf_ff,
					    bexp_lm, tbr, bht, st, mul, bs,
					    gens->nvars, gens->field_char,
					    maxdeg, gens,
					    leftvector, leftvectorsparam,
					    suppsize);
#endif
#undef ZERO
	    ct3 = cputime();
	    rt3 = realtime();
	    if (info_level) {
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	      fprintf(VERBSTREAM, "MATRIX TIMING %13.2f sec (REAL) / %5.2f sec (CPU)\n",
		      rt3-rt2, ct3-ct2);
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	    }
	    nvars_t *linvars = calloc(gens->nvars, sizeof(nvars_t));
	    uint32_t *lineqs = calloc(gens->nvars,sizeof(uint32_t));
	    nvars_t *squvars = calloc(gens->nvars-1, sizeof(nvars_t));
	    param_t * param = nmod_fglm_guess_colon(matrix, gens->field_char,
						    leftvector, leftvectorsparam,
						    gens->nvars,
						    0, linvars, lineqs, squvars, 1, st);
	    ct4 = cputime();
	    rt4 = realtime();
	    if (info_level) {
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	      fprintf(VERBSTREAM, "FGLM  TIMING %13.2f sec (REAL) / %5.2f sec (CPU)\n",
		      rt4-rt3, ct4-ct3);
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	    }
	    display_fglm_param(VERBSTREAM, param);
	    if (info_level) {
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	      fprintf(VERBSTREAM, "TOTAL  TIMING %13.2f sec (REAL) / %5.2f sec (CPU)\n",
		      rt4-rt0, ct4-ct0);
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	      fprintf(VERBSTREAM, "INIT   PERCTG %13.2f%% (REAL) / %5.2f%% (CPU)\n",
		      100*(rt0p-rt0)/(rt4-rt0), 100*(ct0p-ct0)/(ct4-ct0));
	      fprintf(VERBSTREAM, "F4     PERCTG %13.2f%% (REAL) / %5.2f%% (CPU)\n",
		      100*(rt1-rt0p)/(rt4-rt0), 100*(ct1-ct0p)/(ct4-ct0));
	      fprintf(VERBSTREAM, "NF     PERCTG %13.2f%% (REAL) / %5.2f%% (CPU)\n",
		      100*(rt2-rt1)/(rt4-rt0), 100*(ct2-ct1)/(ct4-ct0));
	      fprintf(VERBSTREAM, "MATRIX PERCTG %13.2f%% (REAL) / %5.2f%% (CPU)\n",
		      100*(rt3-rt2)/(rt4-rt0), 100*(ct3-ct2)/(ct4-ct0));
	      fprintf(VERBSTREAM, "FGLM   PERCTG %13.2f%% (REAL) / %5.2f%% (CPU)\n",
		      100*(rt4-rt3)/(rt4-rt0), 100*(ct4-ct3)/(ct4-ct0));
	      fprintf(VERBSTREAM, "-------------------------------------------------\
----------------------------------------\n");
	    }
	    free(param);
	    free(squvars);
	    free(lineqs);
	    free(linvars);
	    free(matrix);
	    for (long i = 0; i < 2*(gens->nvars-1); i++) {
	      free(leftvectorsparam[i]);
	    }
	    free(leftvectorsparam);
	    free(leftvector);
	    free(lmb);
	    free(bexp_lm);
	    free(bcf_ff);
	    free(hcm);
	    free (mul);
	    hcm = NULL;
	    if (sht != NULL) {
	      free_hash_table(&sht);
	    }

            /* free and clean up */
            if (bs != NULL) {
	      free_basis(&bs);
            }
            if (tbr != NULL) {
	      free_basis(&tbr);
	    }
            free(st);
            st  = NULL;
            free_shared_hash_data(bht);
            if (bht != NULL) {
	      free_hash_table(&bht);
            }
	    return 0;
	}
	/* no saturate = 0 */
	/* no colon    = 0 */
	if (normal_form == 0) {/* positive characteristic */

	  int dim = - 2;
	  long dquot = -1;

      if(elim_block_len && (print_gb == 0 || PRINT_LEX_GB(print_gb))){
          fprintf(ERRSTREAM, "Warning: elim order not available for ");
          if(print_gb == 0){
              fprintf(ERRSTREAM, "rational parametrizations\n");
          } else {
              fprintf(ERRSTREAM, "lexicographic Groebner basis\n");
          }
          fprintf(ERRSTREAM, "Computing Groebner basis\n");
          print_gb = (print_gb == 3) ? 1 : 2;
      }
	  b = real_msolve_qq(mpz_paramp,
                       paramp,
                       &dim,
                       &dquot,
                       &minpolydeg,
                       &is0dim,
                       nb_real_roots_ptr,
                       real_roots_ptr,
                       real_pts_ptr,
                       gens,
                       initial_hts, unstable_staircase, nr_threads, max_pairs,
                       elim_block_len, update_ht,
                       la_option, use_signatures, lift_matrix,
                       &init_primes, info_level, print_gb,
                       generate_pbm, precision, files, round, get_param);
      if(print_gb){
          free_core_msolve_buffers(&bld, &blen, &bexp, &bcf, &init_primes);
          return 0;
      }

      manage_output(b, dim, dquot, files, gens, (*paramp), mpz_paramp, get_param,
                    nb_real_roots_ptr,
                    real_roots_ptr,
                    real_pts_ptr,
                    info_level);

          if (b == 1) {// computation failed
            free(bld);
            bld = NULL;
            free(blen);
            blen  = NULL;
            free(bexp);
            bexp  = NULL;
            free(bcf);
            bcf = NULL;
            free(param);
            param = NULL;
            if (gens->field_char >= FGLM_SPARSE_MAX_PRIME) {
              /* sparse-FGLM rejects the prime: no change of
                 coordinates can help */
              fprintf(ERRSTREAM, "Error: not implemented yet (rational ");
              fprintf(ERRSTREAM, "parametrizations need a characteristic ");
              fprintf(ERRSTREAM, "< %u)\n", FGLM_SPARSE_MAX_PRIME);
            } else {
              if (genericity_handling > 0) {
                if (change_variable_order_in_input_system(gens, info_level)) {
                  goto restart;
                }
                if (genericity_handling == 2) {
                  if (add_linear_form_to_input_system(gens, info_level)) {
                    goto restart;
                  }
                }
              }
              fprintf(ERRSTREAM, "\n=====> Computation failed <=====\n");
              fprintf(ERRSTREAM, "Try to add a random linear form with ");
              fprintf(ERRSTREAM, "a new variable\n");
              fprintf(ERRSTREAM, "(smallest w.r.t. DRL) to the input system. ");
              fprintf(ERRSTREAM, "This will\n");
              fprintf(ERRSTREAM, "be done automatically if you run msolve with option\n");
              fprintf(ERRSTREAM, "\"-c2\" which is the default.\n");
            }
          }
          if(b == 2){
            free(bld);
            bld = NULL;
            free(blen);
            blen  = NULL;
            free(bexp);
            bexp  = NULL;
            free(bcf);
            bcf = NULL;
            free(param);
            param = NULL;
            round++;
            if(gens->change_var_order >= 0){
              undo_variable_order_change(gens);
            }
	    if (genericity_handling == 2) {
	      if (add_random_linear_form_to_input_system(gens, info_level)) {
		goto restart;
	      }
	    }
	    fprintf(ERRSTREAM, "\n=====> Computation failed <=====\n");
        fprintf(ERRSTREAM, "Try to add a random linear form with ");
        fprintf(ERRSTREAM, "a new variable\n");
        fprintf(ERRSTREAM, "(smallest w.r.t. DRL) to the input system. ");
        fprintf(ERRSTREAM, "This will\n");
        fprintf(ERRSTREAM, "be done automatically if you run msolve with option\n");
        fprintf(ERRSTREAM, "\"-c2\" which is the default.\n");
	  }
          if (b == 4) {
            /* Probabilistic linear algebra yields a
               Groebner basis of a positive-dimensional ideal
               or of a 0-dimensional ideal of wrong degree,
               restart with the same linear form */
            free(bld);
            bld = NULL;
            free(blen);
            blen  = NULL;
            free(bexp);
            bexp  = NULL;
            free(bcf);
            bcf = NULL;
            free(param);
            param = NULL;
            if (info_level > 0) {
              fprintf(VERBSTREAM, "\nWrong dimension or degree\n");
              fprintf(VERBSTREAM, "Restarting with the same linear form\n");
            }
            goto restart;
          }
          free(bld);
          free(blen);
          free(bexp);
          free(bcf);
          if (init_primes != NULL) {
            free_lucky_primes(&init_primes);
          }
          /* no parametrization has been written if the computation failed */
          if (b > 0) {
            (*mpz_paramp)->dim  = -1;
          }
          return !(b == 0);
        }
	else {
          /* normal_form is 1 */
            /* data structures for basis, hash table and statistics */
            bs_t *bs    = NULL;
            bs_t *tbr   = NULL;
            ht_t *bht   = NULL;
            md_t *st  = NULL;


            /* for (int ii = 0; ii<gens->nvars; ++ii) {
             *     mul[ii] = 1;
             * } */

            int32_t err = 0;
            int success = 0;

            /* initialize generators of ideal, note the "gens->ngens-normal_form" which
             * means that we only take the first nr_gens-normal_form generators from
             * the input file, the last normal_form polynomial in the file will
             * be reduced w.r.t. the basis
             *
             * NOTE: There is a little hack here, instead of gens->field_char we
             * give 1073741827 as parameter, which ensures that all F4 internal
             * routines are the 32-bit implementations (since nf is at the moment
             * only implemented for 32-bit elements). Later on we set st-fc by hand
             * to the correct field characteristic. */
            success = initialize_gba_input_data(&bs, &bht, &st,
                    gens->lens, gens->exps, (void *)gens->cfs,
                    gens->field_char, 0 /* DRL order */, elim_block_len, gens->nvars,
                    /* gens->field_char, 0 [> DRL order <], gens->nvars, */
                    gens->ngens, normal_form, initial_hts, nr_threads, max_pairs,
                    update_ht, la_option, use_signatures, 1 /* reduce_gb */, 0,
                    0 /*truncate_lifting */, info_level);

            st->gfc  = gens->field_char;
            if (!success) {
                fprintf(ERRSTREAM,"Bad input data, stopped computation.\n");
                exit(1);
            }

            if (is_gb == 1) {
                for (len_t k = 0; k < bs->ld; ++k) {
                    bs->lmps[k] = k;
                    bs->lm[k]   = bht->hd[bs->hm[k][OFFSET]].sdm;
                    bs->lml     = bs->ld;
                }
            } else {

                /* compute a gb for initial generators */
                bs = core_gba(bs, st, &err, gens->field_char);

                if (err) {
                    fprintf(ERRSTREAM, "Problem with F4, stopped computation.\n");
                    exit(1);
                }
            }
            /* initialize data for elements to be reduced,
             * NOTE: Don't initialize BEFORE running core_f4, bht may
             * change, so hash values of tbr may become wrong. */
            tbr = initialize_basis(st, bht);
            import_input_data(tbr, st, gens->ngens-normal_form, gens->ngens,
                    gens->lens, gens->exps, (void *)gens->cfs, NULL);
            tbr->ld = tbr->lml  =  normal_form;
            /* normalize_initial_basis(tbr, st->gfc); */
            for (int k = 0; k < normal_form; ++k) {
                tbr->lmps[k]  = k; /* fix input element in tbr */
            }

            /* generate array for storing multiplier for polynomial
             * to be reduced by basis */
            exp_t *mul  = (exp_t *)calloc(bht->evl, sizeof(exp_t));
            /* compute normal form of last element in tbr */
            tbr = core_nf(tbr, st, mul, bs, &err, 1);

            if (err) {
                fprintf(ERRSTREAM,"Problem with normalform, stopped computation.\n");
                exit(1);
            }
            /* print all reduced elements in tbr, first normal_form ones
             * are the input elements */
            output_timer_t ot;
            output_timer_start(&ot);
            print_ff_nf_data(files->out_file, "ab", 0, normal_form, tbr, bht, st, gens, 2);
            output_timer_stop(files, &ot);
            if (normal_form_matrix > 0) {
                /* sht and hcm will store the union of the support
                 * of all normal forms in tbr. */
                ht_t *sht   = initialize_secondary_hash_table(bht, st);
                hi_t *hcm   = (hi_t *)malloc(sizeof(hi_t));
                mat_t *mat  = (mat_t *)calloc(1, sizeof(mat_t));

                fprintf(VERBSTREAM, "\nStarts computation of normal form matrix\n");
                get_normal_form_matrix(tbr, tbr->ht, normal_form,
                        st, &sht, &hcm, &mat);

                fprintf(VERBSTREAM, "\n\nLength of union of support of all normal forms: %u\n",
                        mat->nc);

                fprintf(VERBSTREAM, "\nUnion of support, sorted by decreasing monomial order:\n");
                for (len_t k = 0; k < mat->nc; ++k) {
                    for (len_t l = 1; l <= sht->nv; ++l) {
                        fprintf(VERBSTREAM, "%2u ", sht->ev[hcm[k]][l]);
                    }
                    fprintf(VERBSTREAM, "\n");
                }

                /* sparse represented matrix of normal forms, note that the column entries
                 * of the rows are not sorted, but you can do so using any sort algorithm */
                fprintf(VERBSTREAM, "\nMatrix of normal forms (sparse format, note that entries are\n");
                fprintf(VERBSTREAM, "NOT completely sorted by column index):\n");
                int64_t nterms  = 0;
                for (len_t k = 0; k < mat->nr; ++k) {
                    fprintf(VERBSTREAM, "row %u | ", k);
                    for (len_t l = 0; l < mat->tr[k][LENGTH]; ++l) {
                        fprintf(VERBSTREAM, "%u at %u, ",
                                tbr->cf_32[mat->tr[k][COEFFS]][l],
                                mat->tr[k][l+OFFSET]);
                    }
                    fprintf(VERBSTREAM, "\n");
                    nterms  +=  mat->tr[k][LENGTH];
                }
                nterms  *=  100; /* for percentage */
                double density = (double)nterms / (double)mat->nr / (double)mat->nc;
                fprintf(VERBSTREAM, "\nMatrix of normal forms (dense format)\n");
                cf32_t *dr  = (cf32_t *)malloc(
                        (unsigned long)mat->nc * sizeof(cf32_t));
                for (len_t k = 0; k < mat->nr; ++k) {
                    memset(dr, 0, (unsigned long)mat->nc * sizeof(cf32_t));
                    fprintf(VERBSTREAM, "row %u | ", k);
                    for (len_t l = 0; l < mat->tr[k][LENGTH]; ++l) {
                        dr[mat->tr[k][l+OFFSET]]  =
                            tbr->cf_32[mat->tr[k][COEFFS]][l];
                    }
                    for (len_t l = 0; l < mat->nc; ++l) {
                        fprintf(VERBSTREAM, "%u, ", dr[l]);
                    }
                    fprintf(VERBSTREAM, "\n");
                }
                fprintf(VERBSTREAM, "density of matrix: %.2f%%\n", density);
                for (len_t k = 0; k < mat->nr; ++k) {
                    free(mat->tr[k]);
                }
                free(mat);
                mat = NULL;
                free(hcm);
                hcm = NULL;
                if (sht != NULL) {
                    free_hash_table(&sht);
                }
            }
            /* free and clean up */
            if (bs != NULL) {
                free_basis_without_hash_table(&bs);
            }
            if (tbr != NULL) {
                free_basis(&tbr);
            }
            free(st);
            st  = NULL;
            free(mul);

        }
        free_core_msolve_buffers(&bld, &blen, &bexp, &bcf, &init_primes);
        return 0;
    }
    else{/* characteristic is 0 */
#if 0
      if (elim_block_len > 0) { /* characteristic is 0 */
            /* timings */
            double ct0, ct1, rt0, rt1;
            ct0 = cputime();
            rt0 = realtime();
            uint32_t field_char         = gens->field_char;
            const uint32_t prime_start = pow(2, 30);
            const int32_t nr_primes = nr_threads;
            /* initialize stuff */
            md_t *st  = allocate_meta_data();

            int *invalid_gens       =   NULL;
            int32_t monomial_order  =   0;
            int32_t reduce_gb       =   1;
            int res = validate_input_data(&invalid_gens, gens->mpz_cfs,
                    gens->lens, &field_char, &monomial_order, &elim_block_len,
                    &gens->nvars, &gens->ngens, &saturate, &initial_hts,
                    &nr_threads, &max_pairs, &update_ht, &la_option,
                    &use_signatures, &reduce_gb, &info_level);

            /* all data is corrupt */
            if (res == -1) {
                fprintf(ERRSTREAM, "Invalid input generators, msolve now terminates.\n");
                free(invalid_gens);
                return -3;
            }

            /* checks and set all meta data. if a nonzero value is returned then
             * some of the input data is corrupted. */
            if (check_and_set_meta_data_trace(st, gens->lens, gens->exps,
                        (void *)gens->mpz_cfs, invalid_gens, gens->field_char, 0,
                        elim_block_len, gens->nvars, gens->ngens, saturate,
                        initial_hts, nr_threads, max_pairs, update_ht,
                        la_option, use_signatures, 1, prime_start,
                        nr_primes, 0, info_level)) {
                free(st);
                return -3;
            }

            /* lucky primes */
            primes_t *lp  = (primes_t *)calloc(1, sizeof(primes_t));

            /*******************
             * initialize basis
             *******************/
            bs_t *bs_qq = initialize_basis(st);
            /* initialize basis hash table, update hash table, symbolic hash table */
            ht_t *bht = initialize_basis_hash_table(st);
            /* hash table to store the hashes of the multiples of
             * the basis elements stored in the trace */
            ht_t *tht = initialize_secondary_hash_table(bht, st);
            /* read in ideal, move coefficients to integers */
            import_input_data(bs_qq, st, 0, st->ngens_input, gens->lens, gens->exps,
                    (void *)gens->mpz_cfs, invalid_gens);

            print_initial_statistics(VERBSTREAM, st);

            /* for faster divisibility checks, needs to be done after we have
             * read some input data for applying heuristics */
            calculate_divmask(bht);

            /* sort initial elements, smallest lead term first */
            sort_r(bs_qq->hm, (unsigned long)bs_qq->ld, sizeof(hm_t *),
                    initial_input_cmp, bht);
            remove_content_of_initial_basis(bs_qq);


            /* generate lucky prime numbers */
            generate_lucky_primes(lp, bs_qq, st->prime_start, st->nprimes);

            /* generate array to store modular bases */
            bs_t **bs = (bs_t **)calloc((unsigned long)st->nprimes, sizeof(bs_t *));

            /* initialize tracer */
            trace_t *trace  = initialize_trace(bs_qq, st);

            uint32_t prime = next_prime(1<<30);
            prime = next_prime(rand() % (1303905301 - (1<<30) + 1) + (1<<30));
            while(is_lucky_prime_ui(prime, bs_qq)){
                prime = next_prime(rand() % (1303905301 - (1<<30) + 1) + (1<<30));
            }

            uint32_t primeinit = prime;
            lp->p[0] = primeinit;


            if (is_gb == 1) {
                for (len_t k = 0; k < bs_qq->ld; ++k) {
                    bs_qq->lmps[k] = k;
                    bs_qq->lm[k]   = bht->hd[bs_qq->hm[k][OFFSET]].sdm;
                    bs_qq->lml     = bs_qq->ld;
                }
            }

            st->laopt = 44;
            bs_t *bsprob = modular_f4(bs_qq, bht, st, lp->p[0]);


            st->laopt = 2;
            /* compute a gb for initial generators */
            gba_trace_learning_phase(
                    trace,
                    tht,
                    bs_qq,
                    bht,
                    st,
                    lp->p[0]);

            /* int64_t nb  = export_results_from_gba(bld, blen, bexp,
             *         bcf, &bs, &bht, &st); */

            /* timings */
            ct1 = cputime();
            rt1 = realtime();
            st->f4_ctime = ct1 - ct0;
            st->f4_rtime = rt1 - rt0;

            if (st->info_level > 1) {
                print_final_statistics(VERBSTREAM, st);
            }
            if(info_level){
                fprintf(VERBSTREAM, "\nStarts trace based multi-modular computations\n");
            }

            int i;

            ht_t *lht = copy_hash_table(bht);

            prime = next_prime(1<<30);

            /* while(rerun == 1 || mcheck == 1){ */

                /* generate lucky prime numbers */
                prime = next_prime(prime);
                lp->p[0] = prime;
                while(is_lucky_prime_ui(prime, bs_qq) || prime==primeinit){
                    prime = next_prime(prime);
                    lp->p[0] = prime;
                }

                for(len_t i = 1; i < st->nprimes; i++){
                    prime = next_prime(prime);
                    lp->p[i] = prime;
                    while(is_lucky_prime_ui(prime, bs_qq) || prime==primeinit){
                        prime = next_prime(prime);
                        lp->p[i] = prime;
                    }
                }
                prime = lp->p[st->nprimes - 1];

                double ca0;

                double stf4 = 0;

                for (i = 0; i < st->nprimes; ++i){
                    ca0 = realtime();
                    bs[i] = gba_trace_application_phase(
                            trace,
                            tht,
                            bs_qq,
                            lht,
                            st,
                            lp->p[i]);

                    stf4 = realtime()-ca0;
                    fprintf(VERBSTREAM, "F4 trace timing %13.2f\n", stf4);
                    /* printf("bs[%u]->lml = %u\n", i, bs[i]->lml); */
                }
            /* } */
            return 0;
        }
#endif
      /* characteristic is 0 */
      /* characteristic is 0 and elim_block = 0 */
      if (saturate == 1) {       /* characteristic is 0 and elim_block = 0 */
            /* timings */
            double ct0, ct1, rt0, rt1;
            ct0 = cputime();
            rt0 = realtime();
            uint32_t field_char         = gens->field_char;
            const uint32_t prime_start  = (uint32_t)(1) << 30;
            const int32_t nr_primes     = nr_threads;

            /* data structures for basis, hash table and statistics */
            bs_t *sat_qq   = NULL;

            /* initialize stuff */
            md_t *st  = allocate_meta_data();

            int *invalid_gens       =   NULL;
            int32_t monomial_order  =   0;
            int32_t reduce_gb       =   1;
            int32_t truncate_lifting =  0;
            int res = validate_input_data(&invalid_gens, gens->mpz_cfs,
                    gens->lens, &field_char, &monomial_order, &elim_block_len,
                    &gens->nvars, &gens->ngens, &saturate, &initial_hts,
                    &nr_threads, &max_pairs, &update_ht, &la_option,
                    &use_signatures, &reduce_gb, &truncate_lifting, &info_level);

            /* all data is corrupt */
            if (res == -1) {
                fprintf(ERRSTREAM, "Invalid input generators, msolve now terminates.\n");
                free(invalid_gens);
                return -3;
            }

            /* checks and set all meta data. if a nonzero value is returned then
             * some of the input data is corrupted. */
            if (check_and_set_meta_data_trace(st, gens->lens, gens->exps,
                        (void *)gens->mpz_cfs, invalid_gens,
                        field_char, 0, elim_block_len, gens->nvars,
                        gens->ngens, saturate, initial_hts, nr_threads,
                        max_pairs, update_ht, la_option, use_signatures,
                        1, prime_start, nr_primes, 0, truncate_lifting,
                        info_level)) {
                free(st);
                return -3;
            }

            /* lucky primes */
            primes_t *lp  = (primes_t *)calloc(1, sizeof(primes_t));

            /*******************
             * initialize basis
             *******************/
            bs_t *bs_qq = initialize_basis(st, NULL);
            /* initialize basis hash table, update hash table, symbolic hash table */
            ht_t *bht = bs_qq->ht;
            /* hash table to store the hashes of the multiples of
             * the basis elements stored in the trace */
            ht_t *tht = initialize_secondary_hash_table(bht, st);
            /* read in ideal, move coefficients to integers */
            import_input_data(bs_qq, st, 0, st->ngens_input, gens->lens, gens->exps,
                    (void *)gens->mpz_cfs, invalid_gens);
            free(invalid_gens);
            invalid_gens    =   NULL;

            print_initial_statistics(VERBSTREAM, st);

            /* for faster divisibility checks, needs to be done after we have
             * read some input data for applying heuristics */
            calculate_divmask(bht);

            /* sort initial elements, smallest lead term first */
            sort_r(bs_qq->hm, (unsigned long)bs_qq->ld, sizeof(hm_t *),
                    initial_input_cmp, bht);
            remove_content_of_initial_basis(bs_qq);


            /* generate lucky prime numbers */
            generate_lucky_primes(lp, bs_qq, st->prime_start, st->nprimes);

            /* generate array to store modular bases */
            bs_t **bs = (bs_t **)calloc((unsigned long)st->nprimes, sizeof(bs_t *));

            /* initialize tracer */
            trace_t *trace  = initialize_trace(bs_qq, st);

            st->tr = trace;

            uint32_t prime = next_prime(1<<30);
            prime = next_prime(rand() % (1303905301 - (1<<30) + 1) + (1<<30));
            while(is_lucky_prime_ui(prime, bs_qq)){
                prime = next_prime(rand() % (1303905301 - (1<<30) + 1) + (1<<30));
            }

            uint32_t primeinit = prime;
            lp->p[0] = primeinit;


            if (is_gb == 1) {
                for (len_t k = 0; k < bs_qq->ld; ++k) {
                    bs_qq->lmps[k] = k;
                    bs_qq->lm[k]   = bht->hd[bs_qq->hm[k][OFFSET]].sdm;
                    bs_qq->lml     = bs_qq->ld;
                }
            }
            sat_qq = initialize_basis(st, bht);
            import_input_data(
                    sat_qq, st, gens->ngens-saturate, gens->ngens,
                    gens->lens, gens->exps, (void *)gens->mpz_cfs, NULL);
            sat_qq->ld = sat_qq->lml  =  saturate;
            /* normalize_initial_basis(tbr, st->gfc); */
            for (int k = 0; k < saturate; ++k) {
                sat_qq->lmps[k]  = k; /* fix input element in tbr */
            }

            if (info_level){
                fprintf(VERBSTREAM,"LEARNING PHASE -- PART 1\n");
            }
            f4sat_trace_learning_phase_1(
                    trace,
                    tht,
                    bs_qq,
                    sat_qq,
                    &bht,
                    st,
                    lp->p[0]);

            /* int64_t nb  = export_results_from_gba(bld, blen, bexp,
             *         bcf, &bs, &bht, &st); */

            /* timings */
            ct1 = cputime();
            rt1 = realtime();
            st->f4_ctime = ct1 - ct0;
            st->f4_rtime = rt1 - rt0;

            get_and_print_final_statistics(VERBSTREAM, st, bs_qq);

            if(info_level){
                fprintf(VERBSTREAM, "\nStarts trace based multi-modular computations\n");
            }

            prime = next_prime(1<<30);

            lp->p[0]  = prime;

            if (info_level){
                fprintf(VERBSTREAM,"LEARNING PHASE -- PART 2\n");
            }
            f4sat_trace_learning_phase_2(
                    trace,
                    tht,
                    bs_qq,
                    sat_qq,
                    &bht,
                    st,
                    lp->p[0]);

            /* int64_t nb  = export_results_from_gba(bld, blen, bexp,
             *         bcf, &bs, &bht, &st); */

            /* timings */
            ct1 = cputime();
            rt1 = realtime();
            st->f4_ctime = ct1 - ct0;
            st->f4_rtime = rt1 - rt0;

            get_and_print_final_statistics(VERBSTREAM, st, bs_qq);

            if(info_level){
                fprintf(VERBSTREAM, "\nStarts trace based multi-modular computations\n");
            }

            int i;

            ht_t *lht = copy_hash_table(bht);

            prime = next_prime(1<<30);

            /* while(rerun == 1 || mcheck == 1){ */

                /* generate lucky prime numbers */
                prime = next_prime(prime);
                lp->p[0] = prime;
                while(is_lucky_prime_ui(prime, bs_qq) || prime==primeinit){
                    prime = next_prime(prime);
                    lp->p[0] = prime;
                }

                for(len_t i = 1; i < st->nprimes; i++){
                    prime = next_prime(prime);
                    lp->p[i] = prime;
                    while(is_lucky_prime_ui(prime, bs_qq) || prime==primeinit){
                        prime = next_prime(prime);
                        lp->p[i] = prime;
                    }
                }
                prime = lp->p[st->nprimes - 1];

                double ca0;

                double stf4 = 0;

                for (i = 0; i < st->nprimes; ++i){
                    ca0 = realtime();
                    bs[i] = f4sat_trace_application_phase(
                            trace,
                            tht,
                            bs_qq,
                            sat_qq,
                            lht,
                            st,
                            lp->p[i]);

                    stf4 = realtime()-ca0;
                    if (info_level) {
                        fprintf(VERBSTREAM, "F4 trace timing %13.2f\n", stf4);
                    }
                    /* printf("bs[%u]->lml = %u\n", i, bs[i]->lml); */
                }
            /* } */
            for (i = 0; i < st->nprimes; ++i) {
                if (bs[i] != NULL) {
                    /* the bases of the primes use the hash table lht */
                    free_basis_without_hash_table(&(bs[i]));
                }
            }
            free(bs);
            free_hash_table(&lht);
            free_hash_table(&tht);
            free_trace(&trace);
            free_basis_without_hash_table(&sat_qq);
            free_basis(&bs_qq);
            free_lucky_primes(&lp);
            free(lp);
            free(invalid_gens);
            free_meta_data(&st);
            free_core_msolve_buffers(&bld, &blen, &bexp, &bcf, &init_primes);
            return 0;
      } else {       /* characteristic is 0 and elim_block = 0 and saturate = 0 */

            int dim = - 2;
            long dquot = -1;

            if(elim_block_len && (print_gb == 0 || PRINT_LEX_GB(print_gb))){
                fprintf(ERRSTREAM, "Warning: elim order not available for ");
                if(print_gb == 0){
                    fprintf(ERRSTREAM, "rational parametrizations\n");
                } else {
                    fprintf(ERRSTREAM, "lexicographic Groebner basis\n");
                }
                fprintf(ERRSTREAM, "Computing Groebner basis\n");
                print_gb = (print_gb == 3) ? 1 : 2;
            }

            if(print_gb){

              msflags_t flags;

              flags->ht_size = initial_hts;
              flags->nr_threads = nr_threads;
              flags->max_nr_pairs = max_pairs;
              flags->elim_block_len = elim_block_len;
              flags->truncate_lifting = truncate_lifting;
              flags->reset_ht = update_ht;
              flags->la_option = la_option;
              flags->use_signatures = use_signatures;
              flags->info_level = info_level;
              flags->pbm_file = generate_pbm;
              flags->print_gb = print_gb;
              flags->lift_matrix = lift_matrix;
              flags->files = files;

              int ret_gb = 0;
              if(PRINT_LEX_GB(print_gb)){
                  /* lex Gb by multi-modular FGLM (-x 1: leading ideal
                   * computed on one prime, as -g 1) */
                  ret_gb = print_msolve_lexgb_qq(gens, flags);
              } else {
                  print_msolve_gbtrace_qq(gens, flags);
              }

              free(bld);
              free(blen);
              free(bexp);
              free(bcf);

              return ret_gb;
            }

            b = real_msolve_qq(mpz_paramp,
                    &param,
                    &dim,
                    &dquot,
                    &minpolydeg,
                    &is0dim,
                    nb_real_roots_ptr,
                    real_roots_ptr,
                    real_pts_ptr,
                    gens,
		            initial_hts, unstable_staircase, nr_threads, max_pairs,
                    elim_block_len, update_ht,
                    la_option, use_signatures, lift_matrix,
                    &init_primes, info_level, print_gb,
                    generate_pbm, precision, files, round, get_param);

            if(print_gb){
              free_core_msolve_buffers(&bld, &blen, &bexp, &bcf, &init_primes);
              return 0;
            }

            manage_output(b, dim, dquot, files, gens, param, mpz_paramp, get_param,
                          nb_real_roots_ptr,
                          real_roots_ptr,
                          real_pts_ptr,
                          info_level);
            if (b == 1) {
                free(bld);
                bld = NULL;
                free(blen);
                blen  = NULL;
                free(bexp);
                bexp  = NULL;
                free(bcf);
                bcf = NULL;
                free(param);
                param = NULL;
                if (genericity_handling > 0) {
                    if (apply_separating_element(gens, info_level)) {
                        goto restart;
                    }
                    if (change_variable_order_in_input_system(gens, info_level)) {
                        goto restart;
                    }
                    if (genericity_handling == 2) {
                        if (add_linear_form_to_input_system(gens, info_level)) {
                            goto restart;
                        }
                    }
                }
                fprintf(ERRSTREAM, "\n=====> Computation failed <=====\n");
                fprintf(ERRSTREAM, "Try to add a random linear form with ");
                fprintf(ERRSTREAM, "a new variable\n");
                fprintf(ERRSTREAM, "(smallest w.r.t. DRL) to the input system. ");
                fprintf(ERRSTREAM, "This will\n");
                fprintf(ERRSTREAM, "be done automatically if you run msolve with option\n");
                fprintf(ERRSTREAM, "\"-c2\" which is the default.\n");
                (*mpz_paramp)->dim  = -1;
            }
            if(b == -4){
                fprintf(ERRSTREAM, "Bad prime chosen initially\n");
                free(bld);
                bld = NULL;
                free(blen);
                blen  = NULL;
                free(bexp);
                bexp  = NULL;
                free(bcf);
                bcf = NULL;
                free(param);
                param = NULL;
                round++;
                (*mpz_paramp)->dim  = 0;
                goto restart;
                /* (*mpz_paramp)->dim  = -4; */
            }
            if(b == 2){
                free(bld);
                bld = NULL;
                free(blen);
                blen  = NULL;
                free(bexp);
                bexp  = NULL;
                free(bcf);
                bcf = NULL;
                free(param);
                param = NULL;
                round++;
                if(gens->change_var_order >= 0){
                  undo_variable_order_change(gens);
                }
                if (genericity_handling == 2) {
                  if (add_random_linear_form_to_input_system(gens, info_level)) {
                    goto restart;
                  }
                }
                fprintf(ERRSTREAM, "\n=====> Computation failed <=====\n");
                fprintf(ERRSTREAM, "Try to add a random linear form with ");
                fprintf(ERRSTREAM, "a new variable\n");
                fprintf(ERRSTREAM, "(smallest w.r.t. DRL) to the input system. ");
                fprintf(ERRSTREAM, "This will\n");
                fprintf(ERRSTREAM, "be done automatically if you run msolve with option\n");
                fprintf(ERRSTREAM, "\"-c2\" which is the default.\n");
            }
	    if(b == 3){
                free(bld);
                bld = NULL;
                free(blen);
                blen  = NULL;
                free(bexp);
                bexp  = NULL;
                free(bcf);
                bcf = NULL;
                free(param);
                param = NULL;
                round++;
                if(gens->change_var_order >= 0){
                  undo_variable_order_change(gens);
                }
                if (genericity_handling == 2) {
		  if (oldminpolydeg == -1 || oldminpolydeg < minpolydeg) {
		    oldminpolydeg = minpolydeg; // need to run a 2nd time
		  } else if (oldminpolydeg == minpolydeg) {
		    /* same degree for both random linear forms */
		    if (info_level > 0) {
		        fprintf (VERBSTREAM,"\nRestarting with a non-random linear form");
		    }
		    /* set back the base coefficient to its previous form
		       before introducing the random linear form.
		       Only for value larger than 1
		    */
		    if (gens->linear_form_base_coef > 1) {
		      gens->linear_form_base_coef--;
		    }
		    /* set back the base coefficient to the
		       original one if a non random linear form had
		       been introduced before.
		       Only for value larger than 1
		    */
		    if (gens->linear_form_base_coef > 1) {
		      gens->linear_form_base_coef--;
		    }
		    /* set back the random linear form flag to 0 */
		    gens->rand_linear=0;
		    if (add_linear_form_to_input_system(gens, info_level)) {
		      goto restart;
		    }
		  } /* else oldminpolydeg > minpoly deg so need to run
		       another 2nd time */
		  minpolydeg = -1;
		  if (info_level > 0) {
		      fprintf (VERBSTREAM,"\nRestarting with another random linear form");
		  }
		  /* set back the base coefficient to its previous form
		     before introducing the random linear form.
		     Only for value larger than 1
		  */
		  if (gens->linear_form_base_coef > 1) {
		    gens->linear_form_base_coef--;
		  }
		  if (add_random_linear_form_to_input_system(gens, info_level)) {
		    goto restart;
		  }
		}
	    }
        if (b == 4){
            /* Probabilistic linear algebra yields a
               Groebner basis of a positive-dimensional ideal
               or of a 0-dimensional ideal of wrong degree,
               restart with the same linear form */
            free(bld);
            free(blen);
            free(bexp);
            free(bcf);
            free(param);
            if (info_level > 0) {
                fprintf (VERBSTREAM, "\nWrong dimension or degree\n");
                fprintf (VERBSTREAM, "Restarting with the same linear form\n");
            }
            goto restart;
        }
        }

        free(bld);
        free(blen);
        free(bexp);
        free(bcf);
        /* none with a univariate input, see univariate.c */
        if (init_primes != NULL) {
            free_lucky_primes(&init_primes);
        }

        /* get parametrization */
        *paramp     = param;

        return !(b==0);
    }
}


/* Copies the result of msolve_julia to arrays allocated by mallocp. Over Q
 * the parametrization is mpz_param, with coefficients of type mpz_t. Over a
 * prime field it is nmod_param, with coefficients of type int32_t in [0, p);
 * then only the number of variables, the dimension and the degree are set in
 * mpz_param, its polynomials are not.
 *
 * With n = mpz_param->nvars, *cfs contains one after the other, by increasing
 * degrees,
 *   - the (*lens)[0] coefficients of elim,
 *   - the (*lens)[1] coefficients of denom,
 *   - for 0 <= i < n-1 the (*lens)[i+2] - 1 coefficients of v_i, followed by
 *     a nonzero constant c_i (always 1 over a prime field).
 * The solutions are x_i = -v_i(t) / (c_i * denom(t)), x_{n-1} = t for the
 * roots t of elim.
 *
 * *cfs_linear_form contains the n coefficients of the linear form added by
 * msolve, or is NULL if there is none. Over a prime field it points into *cfs
 * and must not be freed on its own. */
void export_julia_rational_parametrization(
    void *(*mallocp)(size_t), int32_t *load, int32_t *nvars, int32_t *dim,
    int32_t *dim_quot, int32_t **lens, char ***var_namesp,
    void **cfs_linear_form, void **cfs, void **real_sols_num,
    int32_t **real_sols_den,
    data_gens_ff_t *gens, /* might change vnames, thus not const */
    const mpz_param_t mpz_param, const param_t *nmod_param,
    const long nb_real_roots, const real_point_t *real_pts) {
  int32_t i, j;
  int64_t ctr = 0;
  const int64_t field_char = gens->field_char;

  *load = (int32_t)mpz_param->nvars + 1;
  *dim = (int32_t)mpz_param->dim;
  *dim_quot = (int32_t)mpz_param->dquot;
  *nvars = (int32_t)gens->nvars;

  /* keep variable names for returning rational parametrization */
  *var_namesp = gens->vnames;
  gens->vnames = NULL;

  mpz_t *cf_lf = NULL;
  /* check existence of linear form, see below for prime fields */
  if (field_char == 0 && gens->linear_form_base_coef > 0) {
    cf_lf = (mpz_t *)(*mallocp)((unsigned long)(gens->nvars) * sizeof(mpz_t));
    if (gens->sep_form != NULL) {
      /* the terms of a separating linear form are not in the order of the
       * variables in gens->mpz_cfs, see compact_linear_form */
      for (i = 0; i < gens->nvars - 1; ++i) {
        mpz_init_set_si(cf_lf[i], gens->sep_form[i]);
      }
      /* coefficient of the new variable */
      mpz_init_set_ui(cf_lf[gens->nvars - 1], 1);
    } else {
      int64_t len = 0;
      for (i = 0; i < gens->ngens - 1; ++i) {
        len += 2 * gens->lens[i]; /* numerator plus denominator, thus "2*" */
      }
      j = 0;
      for (i = 0; i < 2 * gens->nvars; i += 2) {
        mpz_init_set(cf_lf[j++], *(gens->mpz_cfs[i + len]));
      }
    }
  }

  /* transfer ownership of the linear form coefficients (if any) to the
   * caller regardless of which branch below is taken, so they are not
   * orphaned when no parametrization is returned */
  *cfs_linear_form = (void *)cf_lf;

  if ((mpz_param->dim > 0) || (mpz_param->dim == 0 && mpz_param->dquot == 0)
      || (field_char > 0 && nmod_param == NULL)) {
    *lens = NULL;
    *cfs = NULL;
  } else {
    int32_t *len = (int32_t *)(*mallocp)((unsigned long)(mpz_param->nvars + 1) *
                                         sizeof(int32_t));

    /* In the following we add one more term to each coords[i] polynomial
     * since it also gets another coefficient for the correct denominator in
     * the rational parametrization of the solution set. */
    if (field_char > 0) {
      len[0] = (int32_t)nmod_param->elim->length;
      len[1] = (int32_t)nmod_param->denom->length;
      for (i = 0; i < mpz_param->nvars - 1; ++i) {
        len[i + 2] = (int32_t)nmod_param->coords[i]->length + 1;
      }
    } else {
      len[0] = (int32_t)mpz_param->elim->length;
      len[1] = (int32_t)mpz_param->denom->length;
      for (i = 0; i < mpz_param->nvars - 1; ++i) {
        len[i + 2] = mpz_param->coords[i]->length + 1;
      }
    }
    /* precompute number of all terms of all polynomials */
    int64_t nterms = 0;
    for (i = 0; i < mpz_param->nvars + 1; ++i) {
      nterms += len[i];
    }

    if (field_char > 0) {
      /* prime field: the polynomials are in nmod_param, there are no real
       * solutions */

      /* the linear form is stored after the parametrization in the same
       * array, so that both are freed together */
      const int32_t len_lf =
          (gens->linear_form_base_coef > 0) ? gens->nvars : 0;
      int32_t *cf_ff = (int32_t *)(*mallocp)(
          (unsigned long)(nterms + len_lf) * sizeof(int32_t));

      /* store elim */
      for (i = 0; i < nmod_param->elim->length; ++i) {
        cf_ff[ctr++] = (int32_t)nmod_param->elim->coeffs[i];
      }
      /* store denom */
      for (i = 0; i < nmod_param->denom->length; ++i) {
        cf_ff[ctr++] = (int32_t)nmod_param->denom->coeffs[i];
      }
      /* store param */
      for (i = 0; i < mpz_param->nvars - 1; ++i) {
        for (j = 0; j < nmod_param->coords[i]->length; ++j) {
          cf_ff[ctr++] = (int32_t)nmod_param->coords[i]->coeffs[j];
        }
        cf_ff[ctr++] = 1;
      }
      /* store linear form, it is the last generator */
      if (len_lf > 0) {
        *cfs_linear_form = (void *)(cf_ff + ctr);
        int64_t pos = 0;
        for (i = 0; i < gens->ngens - 1; ++i) {
          pos += gens->lens[i];
        }
        for (i = 0; i < len_lf; ++i) {
          /* randomly chosen coefficients may be negative */
          const int64_t c = gens->cfs[pos + i];
          cf_ff[ctr++] = (int32_t)(c < 0 ? c + field_char : c);
        }
      }
      *lens = len;
      *cfs = (void *)cf_ff;
    } else {
      /* Q: the polynomials are in mpz_param */
      mpz_t *cf = (mpz_t *)(*mallocp)((unsigned long)(nterms) * sizeof(mpz_t));

      /* store elim */
      for (i = 0; i < mpz_param->elim->length; ++i) {
        mpz_init_set((cf + ctr)[i], mpz_param->elim->coeffs[i]);
      }
      ctr += mpz_param->elim->length;
      /* store denom */
      for (i = 0; i < mpz_param->denom->length; ++i) {
        mpz_init_set((cf + ctr)[i], mpz_param->denom->coeffs[i]);
      }
      ctr += mpz_param->denom->length;

      /* store param */
      for (i = 0; i < mpz_param->nvars - 1; ++i) {
        for (j = 0; j < mpz_param->coords[i]->length; ++j) {
          mpz_init_set((cf + ctr)[j], mpz_param->coords[i]->coeffs[j]);
        }
        mpz_init_set((cf + ctr)[j], mpz_param->cfs[i]);
        ctr += mpz_param->coords[i]->length + 1;
      }
      *lens = len;
      *cfs = (void *)cf;

      /* if there are no real solutions return the parametrization at least */
      if (nb_real_roots <= 0) {
        return;
      }

      const long nb_real_roots_intervall = 2 * nb_real_roots;

      mpz_t *sols_num =
          (mpz_t *)(*mallocp)((unsigned long)nb_real_roots_intervall *
                              real_pts[0]->nvars * sizeof(mpz_t));

      int32_t *sols_den =
          (int32_t *)(*mallocp)((unsigned long)nb_real_roots_intervall *
                                real_pts[0]->nvars * sizeof(int32_t));

      /* mpz_t tmp;
       * mpz_init(tmp); */

      ctr = 0;
      for (i = 0; i < nb_real_roots; ++i) {
        for (j = 0; j < real_pts[i]->nvars; ++j) {
          /* mpz_add(tmp, real_pts[i]->coords[j]->val_do,
           *         real_pts[i]->coords[j]->val_up); */
          mpz_init_set(sols_num[ctr], real_pts[i]->coords[j]->val_do);
          sols_den[ctr++] = real_pts[i]->coords[j]->k_do;
          mpz_init_set(sols_num[ctr], real_pts[i]->coords[j]->val_up);
          sols_den[ctr++] = real_pts[i]->coords[j]->k_up;
        }
      }

      *real_sols_num = (void *)sols_num;
      *real_sols_den = sols_den;
    }
  }
}


/* Input data of the Julia interface: copies of lens, exps, cfs (int32_t
 * coefficients modulo field_char > 0, or 2 * nterms pointers to mpz_t,
 * numerators and denominators, over Q) and var_names (x1, x2, ... if
 * NULL) */
static data_gens_ff_t *julia_data_gens(const int32_t *lens,
                                       const int32_t *exps,
                                       const void *cfs,
                                       char **var_names,
                                       const uint32_t field_char,
                                       const int32_t nr_vars,
                                       const int32_t nr_gens)
{
    len_t i;
    data_gens_ff_t *gens = allocate_data_gens();

    unsigned long nterms  = 0;
    for (i = 0; i < nr_gens; ++i) {
        nterms  +=  lens[i];
    }
    gens->nvars                 = nr_vars;
    gens->ngens                 = nr_gens;
    gens->nterms                = nterms;
    gens->field_char            = field_char;
    gens->change_var_order      = -1;
    gens->linear_form_base_coef = 0;
    gens->vnames  = (char **)malloc((unsigned long)nr_vars * sizeof(char *));
    for (i = 0; i < nr_vars; ++i) {
        if (var_names != NULL) {
            gens->vnames[i] = calloc(strlen(var_names[i]) + 1, sizeof(char));
            memcpy(gens->vnames[i], var_names[i], (strlen(var_names[i]) + 1) * sizeof(char));
        } else {
            gens->vnames[i] = calloc(16, sizeof(char));
            snprintf(gens->vnames[i], 16, "x%u", i + 1);
        }
    }
    gens->lens  = (int32_t *)malloc((unsigned long)nr_gens * sizeof(int32_t));
    memcpy(gens->lens, lens, (unsigned long)nr_gens * sizeof(int32_t));
    gens->exps  = (int32_t *)malloc(nterms * nr_vars * sizeof(int32_t));
    memcpy(gens->exps, exps, nterms * nr_vars * sizeof(int32_t));
    gens->rand_linear           = 0;

    if (field_char > 0) {
        gens->cfs = (int32_t *)malloc(nterms * sizeof(int32_t));
        memcpy(gens->cfs, (int32_t *)cfs, nterms * sizeof(int32_t));
    } else {
        gens->mpz_cfs = (mpz_t **)malloc(nterms * 2 * sizeof(mpz_t *));
        for (i = 0; i < 2*nterms; ++i) {
            gens->mpz_cfs[i]  = (mpz_t *)malloc(sizeof(mpz_t));
            mpz_init_set(*(gens->mpz_cfs[i]), *(((mpz_t **)cfs)[i]));
        }
    }
    return gens;
}

/* Rational parametrization, and real solutions over Q, of the system given by
 * lens, exps and cfs over Q (field_char = 0) or over a prime field, see
 * julia_data_gens for the input and export_julia_rational_parametrization for
 * the output.
 *
 * Over prime fields a parametrization is only computed for
 * 2^15 <= field_char < FGLM_SPARSE_MAX_PRIME. In smaller characteristics use
 * export_lex_groebner. If the characteristic is not supported or if the
 * computation fails, *rp_ld is -1 and nothing is allocated. If there are no
 * solutions *rp_dquot is 0, in positive dimension *rp_dim is 1, and *rp_lens
 * and *rp_cfs are NULL in both cases. */
void msolve_julia(
        void *(*mallocp) (size_t),
        int32_t *rp_ld,
        int32_t *rp_nr_vars,
        int32_t *rp_dim,
        int32_t *rp_dquot,
        int32_t **rp_lens,
        char ***rp_var_namesp,
        void **rp_cfs_linear_form,
        void **rp_cfs,
        int32_t *n_real_sols,
        void **real_sols_num,
        int32_t **real_sols_den,
        int32_t *lens,
        int32_t *exps,
        void *cfs,
        char **var_names,
        char *output_file,
        const uint32_t field_char,
        const int32_t mon_order,
        const int32_t elim_block_len,
        const int32_t nr_vars,
        const int32_t nr_gens,
        const int32_t initial_hts,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t reset_ht,
        const int32_t la_option,
        const int32_t use_signatures,
        const int32_t print_gb,
        const int32_t get_param,
        const int32_t genericity_handling,
        const int32_t precision,
        const int32_t info_level
        )
{
    /* timinigs */
    double st0 = cputime();
    double rt0 = realtime();

    /* returned if the input is rejected */
    *rp_ld              = -1;
    *rp_nr_vars         = 0;
    *rp_dim             = -1;
    *rp_dquot           = 0;
    *rp_lens            = NULL;
    *rp_var_namesp      = NULL;
    *rp_cfs_linear_form = NULL;
    *rp_cfs             = NULL;
    *n_real_sols        = 0;
    *real_sols_num      = NULL;
    *real_sols_den      = NULL;

    /* the coefficients are given as 32 bit integers, thus larger field
     * characteristics are not supported via this interface */
    if (field_char > INT32_MAX) {
        fprintf(ERRSTREAM, "Field characteristic must be 0 or < 2^31.\n");
        return;
    }
    /* sparse-FGLM needs a large field, but does not support all primes; this
     * does not matter if only a Groebner basis is printed */
    if (field_char > 0 && print_gb == 0
            && (field_char < (1 << 15) || field_char >= FGLM_SPARSE_MAX_PRIME)) {
        fprintf(ERRSTREAM, "Rational parametrizations over prime fields need ");
        fprintf(ERRSTREAM, "a characteristic >= 2^15 and < %u.\n",
                FGLM_SPARSE_MAX_PRIME);
        return;
    }

    files_gb *files = calloc(1, sizeof(files_gb));

    if (output_file != NULL) {
        files->out_file = output_file;
    }

    data_gens_ff_t *gens = julia_data_gens(lens, exps, cfs, var_names,
                                           field_char, nr_vars, nr_gens);

    /* data structures for parametrization */
    param_t *param  = NULL;
    mpz_param_t mpz_param;
    mpz_param_init(mpz_param);

    long nb_real_roots      = 0;
    interval *real_roots    = NULL;
    real_point_t *real_pts  = NULL;

    /* main msolve functionality */
    int ret = core_msolve(la_option, use_signatures, nr_threads, info_level,
			  initial_hts, max_nr_pairs, elim_block_len, reset_ht,
                          0 /* generate pbm */, 1 /* reduce_gb */,
                          print_gb, 0 /*truncate_lifting*/, get_param,
			  genericity_handling, 0 /* unstable_staircase -> change to 2?*/,
			  0 /* saturate */, 0 /* colon */,
			  0 /* normal_form */, 0 /* normal_form_matrix */,
			  0 /* is_gb */, 0 /*lift_matrix */, precision, files,
			  gens, &param, &mpz_param, &nb_real_roots, &real_roots, &real_pts);

    if (ret == -1) {
        exit(1);
    }
    *rp_dim =   mpz_param->dim;

    char **rp_var_names = NULL;
    /* negative if the computation failed, then *rp_ld is still -1 */
    if (mpz_param->dim >= 0) {
        export_julia_rational_parametrization(
                mallocp, rp_ld, rp_nr_vars, rp_dim, rp_dquot, rp_lens,
                &rp_var_names, rp_cfs_linear_form, rp_cfs, real_sols_num,
                real_sols_den, gens, mpz_param, param, nb_real_roots,
                real_pts);
    }

    /* clean up data storage, but do not free data handled by julia */

    free_data_gens(gens);
    gens  = NULL;

    *rp_var_namesp = rp_var_names;

    /* free parametrization */
    if(param != NULL && field_char){
        free_fglm_param(param);
    }
    mpz_param_clear(mpz_param);

    *n_real_sols = nb_real_roots;

    if (nb_real_roots > 0) {
        for(long i = 0; i < nb_real_roots; i++){
          real_point_clear(real_pts[i]);
          mpz_clear(real_roots[i].numer);
        }
        free(real_pts);
    }
    free(real_roots);

    /* timings */
    if (info_level > 0) {
        fprintf(VERBSTREAM, "\n-------------------------------------------------\
-----------------------------------\n");
        print_overall_times(files, rt0, st0);
        fprintf(VERBSTREAM, "-------------------------------------------------\
-----------------------------------\n");
    }
    free(files);
}



/* Reduced lex Groebner basis of a zero-dimensional ideal (as -x 1 or -x 2)
 * over a prime field of characteristic < 2^31 or over Q (field_char = 0),
 * input as for msolve_julia. Output as export_groebner_qq: *bld polynomials
 * by increasing leading monomials, (*blen)[i] terms each, the leading one
 * first; nr_vars exponents per term in *bexp; coefficients in *bcf, int32_t
 * modulo field_char, mpz_t over Q (integer coefficients, the polynomials
 * being multiplied by a common denominator). With print_gb = 1, only the
 * leading monomials (coefficient 1). The arrays are allocated by mallocp.
 * Returns the number of terms; if the ideal has positive dimension, *bld is
 * -1, nothing is allocated and 0 is returned; -1 on failure. */
int64_t export_lex_groebner(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *bld,
        int32_t **blen,
        int32_t **bexp,
        void **bcf,
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const void *cfs,
        const uint32_t field_char,
        const int32_t nr_vars,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t reset_ht,
        const int32_t la_option,
        const int32_t print_gb,
        const int32_t lift_matrix,
        const int32_t info_level
        )
{
    *bld = 0;
    *blen = NULL;
    *bexp = NULL;
    *bcf = NULL;
    if (field_char > INT32_MAX || (print_gb != 1 && print_gb != 2)) {
        fprintf(ERRSTREAM, "export_lex_groebner: field characteristic must "
                "be 0 or < 2^31, print_gb 1 or 2.\n");
        return -1;
    }
    files_gb *files = calloc(1, sizeof(files_gb));
    data_gens_ff_t *gens = julia_data_gens(lens, exps, cfs, NULL,
                                           field_char, nr_vars, nr_gens);
    lexgb_res_t res = {-2, NULL, NULL};
    gens->lexgb_res = &res;

    param_t *param  = NULL;
    mpz_param_t mpz_param;
    mpz_param_init(mpz_param);
    long nb_real_roots      = 0;
    interval *real_roots    = NULL;
    real_point_t *real_pts  = NULL;

    int ret = core_msolve(la_option, 0 /* use_signatures */, nr_threads,
                          info_level, ht_size, max_nr_pairs,
                          0 /* elim_block_len */, reset_ht,
                          0 /* generate pbm */, 1 /* reduce_gb */,
                          print_gb + 2, 0 /* truncate_lifting */,
                          0 /* get_param */, 2 /* genericity_handling */,
                          0 /* unstable_staircase */, 0 /* saturate */,
                          0 /* colon */, 0 /* normal_form */,
                          0 /* normal_form_matrix */, 0 /* is_gb */,
                          lift_matrix, 128 /* precision */, files, gens,
                          &param, &mpz_param, &nb_real_roots, &real_roots,
                          &real_pts);
    if(param != NULL && field_char){
        free_fglm_param(param);
    }
    mpz_param_clear(mpz_param);
    free(real_roots);
    free(files);

    int64_t nterms = -1;
    const fglm_gb_t *G = res.gb;
    if (res.dim == 1) {
        *bld = -1;
        nterms = 0;
    } else if (res.dim == 0 && ret != -1) {
        const int32_t nv = G->nvars;
        int32_t *len = (int32_t *)(*mallocp)((uint64_t)G->ngens * sizeof(int32_t));
        nterms = 0;
        for (int32_t i = 0; i < G->ngens; i++) {
            len[i] = (print_gb == 1) ? 1 : G->lens[i];
            nterms += len[i];
        }
        int32_t *exp = (int32_t *)(*mallocp)((uint64_t)nterms * nv * sizeof(int32_t));
        void *cf = (field_char > 0) ?
            (*mallocp)((uint64_t)nterms * sizeof(int32_t)) :
            (*mallocp)((uint64_t)nterms * sizeof(mpz_t));
        uint64_t pos = 0, t = 0;
        for (int32_t i = 0; i < G->ngens; i++) {
            for (int32_t j = 0; j < len[i]; j++, t++) {
                memcpy(exp + t * nv, G->exps + (pos + j) * nv,
                       nv * sizeof(int32_t));
                if (field_char > 0) {
                    ((int32_t *)cf)[t] = (print_gb == 1) ? 1 :
                        (int32_t)G->cfs[pos + j];
                } else if (print_gb == 1) {
                    mpz_init_set_ui(((mpz_t *)cf)[t], 1);
                } else {
                    mpz_init_set(((mpz_t *)cf)[t], res.cfs_qq[pos + j]);
                }
            }
            pos += G->lens[i];
        }
        *bld = G->ngens;
        *blen = len;
        *bexp = exp;
        *bcf = cf;
    }
    lexgb_res_set(&res, NULL, NULL, -2);
    gens->lexgb_res = NULL;
    free_data_gens(gens);
    return nterms;
}

/* Keeps only the leading terms of the ld polynomials given by lens, exps and
 * cfs, in the layout of export_groebner_zz. Returns the new number of terms,
 * which is ld. */
static int64_t keep_leading_terms(
        const int32_t ld,
        int32_t *lens,
        int32_t *exps,
        mpz_t *cfs,
        const int32_t nr_vars
        )
{
    /* position of the leading term of the i-th polynomial, at least i */
    int64_t pos = 0;
    for (int32_t i = 0; i < ld; ++i) {
        memmove(exps + (int64_t)i * nr_vars, exps + pos * nr_vars,
                (unsigned long)nr_vars * sizeof(int32_t));
        mpz_swap(cfs[i], cfs[pos]);
        pos += lens[i];
        lens[i] = 1;
    }
    /* now pos is the old number of terms */
    for (int64_t i = ld; i < pos; ++i) {
        mpz_clear(cfs[i]);
    }
    return ld;
}

/* Reduced strong Groebner basis over the integers, as printed by msolve -g.
 *
 * Input as for export_groebner_qq over Q: cfs contains pointers to the
 * numerator and the denominator of each coefficient. All denominators have
 * to be 1, this is not checked.
 *
 * Output as for export_groebner_qq: *bld polynomials by increasing leading
 * monomials, (*blen)[i] terms each, the leading one first; nr_vars exponents
 * per term in *bexp; coefficients of type mpz_t in *bcf. With print_gb = 2
 * the full basis is returned, with print_gb = 1 only the leading terms,
 * including their coefficients, which generate the leading ideal over the
 * integers. If elim_block_len > 0 this is the basis w.r.t. the elimination
 * order, not only the part in the elimination ideal. The arrays are
 * allocated by mallocp, free_f4_julia_result_data with field_char = 0 frees
 * them.
 *
 * Returns the number of terms, or -1 if the input is not valid (also if all
 * generators are zero) or the computation fails; then nothing is allocated. */
int64_t export_groebner_zz(
        void *(*mallocp) (size_t),
        /* return values */
        int32_t *bld,
        int32_t **blen,
        int32_t **bexp,
        void **bcf,
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const void *cfs,
        const int32_t elim_block_len,
        const int32_t nr_vars,
        const int32_t nr_gens,
        const int32_t ht_size,
        const int32_t nr_threads,
        const int32_t max_nr_pairs,
        const int32_t reset_ht,
        const int32_t la_option,
        const int32_t print_gb,
        const int32_t info_level
        )
{
    *bld  = 0;
    *blen = NULL;
    *bexp = NULL;
    *bcf  = NULL;

    if (print_gb != 1 && print_gb != 2) {
        fprintf(ERRSTREAM, "export_groebner_zz: print_gb must be 1 or 2.\n");
        return -1;
    }

    /* the computation is the one of core_msolve over the integers */
    bs_t *bs    = NULL;
    ht_t *bht   = NULL;
    md_t *st    = NULL;
    int32_t err = 0;

    int success = initialize_gba_input_data_zz(&bs, &bht, &st,
            lens, exps, cfs,
            0, 0 /* DRL order */, elim_block_len,
            nr_vars, nr_gens, 0 /* # normal forms */,
            ht_size, nr_threads, max_nr_pairs, reset_ht, la_option,
            0 /* use_signatures */, 1 /* reduce_gb */, 0 /* pbm_file */,
            0 /* truncate_lifting */, info_level);
    if (success != 1) {
        fprintf(ERRSTREAM, "Bad input data, stopped computation.\n");
        return -1;
    }

    if (print_gb == 2 && elim_block_len == 0) {
        zz_lifted_t lb;
        gb_modpoly_t *modgbsp = NULL;
        const int mod = zz_modular_groebner_basis(&lb, &modgbsp, bs, bht, st,
                0 /* default size of the primes */, 1 /* local threads */,
                info_level);
        if (mod == 1) {
            const int64_t nterms = export_results_from_groebner_qq(bld, blen,
                    bexp, bcf, mallocp, print_gb, (*modgbsp));
            gb_modpoly_clear((*modgbsp));
            free(modgbsp);
            return nterms;
        }
        /* F4 over the integers starts with the lifted basis or with the
         * input generators */
        success = initialize_gba_input_data_zz(&bs, &bht, &st,
                mod == 2 ? lb.lens : lens,
                mod == 2 ? lb.exps : exps,
                mod == 2 ? (const void *)lb.cfs : cfs,
                0, 0 /* DRL order */, elim_block_len,
                nr_vars, mod == 2 ? lb.ngens : nr_gens,
                0 /* # normal forms */,
                ht_size, nr_threads, max_nr_pairs, reset_ht, la_option,
                0 /* use_signatures */, 1 /* reduce_gb */, 0 /* pbm_file */,
                0 /* truncate_lifting */, info_level);
        if (mod == 2) {
            free_zz_lifted(&lb);
        }
        if (success != 1) {
            fprintf(ERRSTREAM, "Bad input data, stopped computation.\n");
            return -1;
        }
    }

    bs = core_gba(bs, st, &err, 0);
    if (err) {
        /* the basis has already been freed, but not its hash table */
        fprintf(ERRSTREAM, "Problem with F4, stopped computation.\n");
        full_free_hash_table(&bht);
        free(st);
        return -1;
    }

    int64_t nterms = export_results_from_f4(bld, blen, bexp, bcf, mallocp,
            &bs, &(bs->ht), &st);
    if (print_gb == 1) {
        nterms = keep_leading_terms(*bld, *blen, *bexp, (mpz_t *)(*bcf),
                nr_vars);
    }

    free_shared_hash_data(bht);
    free_basis(&bs);
    free(st);

    return nterms;
}

/* The parameters themselves are handled by julia, thus we only
 * free what they are pointing to, julia's garbage collector then
 * takes care of everything leftover. */
void free_msolve_julia_result_data(void (*freep)(void *), int32_t **res_len,
                                   void **res_cf, void **cfs_linear_form,
                                   void **sols_num,
                                   int32_t **sols_den, const int64_t res_ld,
                                   const int64_t nr_vars,
                                   const int64_t nr_sol_vars,
                                   const int64_t nr_sols,
                                   const int64_t field_char) {

  int32_t *lens = *res_len;

  if (field_char > 0) {
    int32_t *numerators = *(int32_t **)sols_num;
    (*freep)(numerators);
    numerators = NULL;
    int32_t *cfs = *(int32_t **)res_cf;
    (*freep)(cfs);
    cfs = NULL;
  } else {
    /* denominators only exist if char == 0 */
    int32_t *denominators = *sols_den;
    (*freep)(denominators);
    denominators = NULL;
    *sols_den = denominators;

    /* rational parametrization coefficients: nelts = sum(lens[0..res_ld-1]),
     * lens itself is freed below once we no longer need it here */
    if (lens != NULL && res_ld > 0) {
      int64_t cf_len = 0;
      for (int64_t i = 0; i < res_ld; ++i) {
        cf_len += (int64_t)lens[i];
      }
      mpz_t *cfs = (mpz_t *)(*res_cf);
      if (cfs != NULL) {
        for (int64_t i = 0; i < cf_len; ++i) {
          mpz_clear(cfs[i]);
        }
        (*freep)(cfs);
      }

      /* linear form coefficients, if a linear form was added; sized by
       * gens->nvars, i.e. nr_vars as passed in (see
       * export_julia_rational_parametrization) */
      mpz_t *cf_lf = (mpz_t *)(*cfs_linear_form);
      if (cf_lf != NULL) {
        for (int64_t i = 0; i < nr_vars; ++i) {
          mpz_clear(cf_lf[i]);
        }
        (*freep)(cf_lf);
      }

      /* real solution numerators: real_point_t entries carry nr_sol_vars
       * coordinates each (the original problem's variable count, NOT
       * gens->nvars/nr_vars, which also counts the extra variable added
       * for genericity handling and is not part of the reported solution
       * coordinates) */
      mpz_t *numerators = (mpz_t *)(*sols_num);
      if (numerators != NULL) {
        const int64_t len = 2 * nr_sols * nr_sol_vars;
        for (int64_t i = 0; i < len; ++i) {
          mpz_clear(numerators[i]);
        }
        (*freep)(numerators);
      }
    }
  }
  (*freep)(lens);
  lens = NULL;
  *res_len = lens;
  *sols_num = NULL;
  *res_cf = NULL;
  *cfs_linear_form = NULL;
}

/* Sets p to the polynomial of len coefficients in[pos], ..., in[pos+len-1]
 * (by increasing degrees), without its leading zero coefficients. */
static void set_mpz_upoly_from_julia(mpz_upoly_t p, mpz_t **in,
                                     const int64_t pos, const int32_t len) {
  mpz_upoly_init(p, len);
  for (int32_t j = 0; j < len; ++j) {
    mpz_set(p->coeffs[j], *(in[pos + j]));
  }
  p->length = len;
  while (p->length > 0 && mpz_sgn(p->coeffs[p->length - 1]) == 0) {
    p->length--;
  }
}

/* Real roots of a rational parametrization given by julia, in the layout of
 * the parametrizations returned by msolve_julia (see
 * export_julia_rational_parametrization), with nr_vars variables:
 *
 * lens[0]       number of coefficients of the eliminating polynomial w,
 * lens[1]       number of coefficients of the denominator d,
 * lens[2+i]     number of coefficients of the polynomial v_i plus one,
 *               for 0 <= i < nr_vars - 1.
 *
 * cfs holds pointers to these coefficients by increasing degrees (a julia
 * Vector{BigInt}, as the input of msolve_julia): those of w, those of d,
 * then those of each v_i, followed by a nonzero integer c_i. The
 * parametrization is w(t) = 0, x_i = -v_i(t) / (c_i d(t)) for
 * i < nr_vars - 1 and x_{nr_vars-1} = t. w has to be square-free and
 * coprime with d.
 *
 * last_var_added tells whether the last variable x_{nr_vars-1} was added by
 * msolve for a linear form (not 0), i.e. whether msolve_julia returned a
 * linear form, or is a variable of the input system (0). The coordinate of
 * an added variable is not returned, as in msolve_julia.
 *
 * Only the real roots are isolated, to the precision msolve_julia uses for
 * the same value of precision. The *n_real_sols points are returned as in
 * msolve_julia, with n coordinates each, where n = nr_vars - 1 if the last
 * variable was added and n = nr_vars otherwise, in the order of the
 * variables of the parametrization. The coordinate j of the point i lies in
 * the interval [num[k] / 2^den[k], num[k+1] / 2^den[k+1]],
 * k = 2 * (i * n + j),
 * where num and den are the arrays stored in *real_sols_num (mpz_t) and
 * *real_sols_den, which are allocated with mallocp, or NULL if there are no
 * real roots. They are freed by free_msolve_julia_real_roots.
 *
 * Returns 0 on success, -1 if the input is not valid (nothing is allocated
 * then). */
int32_t msolve_julia_real_roots_param(
        void *(*mallocp) (size_t),
        int32_t *n_real_sols,
        void **real_sols_num,
        int32_t **real_sols_den,
        const int32_t nr_vars,
        const int32_t *lens,
        const void *cfs,
        const int32_t last_var_added,
        const int32_t precision,
        const int32_t nr_threads,
        const int32_t info_level
        )
{
  *n_real_sols = 0;
  *real_sols_num = NULL;
  *real_sols_den = NULL;

  if (nr_vars < 1 || lens == NULL || lens[0] < 0 || lens[1] < 0) {
    return -1;
  }
  /* number of coordinates returned for each root */
  const int32_t nr_sol_vars = last_var_added ? nr_vars - 1 : nr_vars;
  
  int64_t nterms = (int64_t)lens[0] + lens[1];
  for (int32_t i = 0; i < nr_vars - 1; ++i) {
    if (lens[i + 2] < 1) {
      return -1;
    }
    nterms += lens[i + 2];
  }
  if (nterms > 0 && cfs == NULL) {
    return -1;
  }
  mpz_t **in = (mpz_t **)cfs;

  mpz_param_t param;
  mpz_param_init(param);
  set_mpz_upoly_from_julia(param->elim, in, 0, lens[0]);
  set_mpz_upoly_from_julia(param->denom, in, lens[0], lens[1]);
  param->nvars = nr_vars;
  if (nr_vars > 1) {
    param->coords = malloc((nr_vars - 1) * sizeof(mpz_upoly_t));
    param->cfs = malloc((nr_vars - 1) * sizeof(mpz_t));
    int64_t pos = (int64_t)lens[0] + lens[1];
    for (int32_t i = 0; i < nr_vars - 1; ++i) {
      set_mpz_upoly_from_julia(param->coords[i], in, pos, lens[i + 2] - 1);
      pos += lens[i + 2] - 1;
      mpz_init_set(param->cfs[i], *(in[pos]));
      pos++;
    }
  }
  const deg_t deg = param->elim->length - 1;
  param->nsols = deg;
  param->dquot = deg;
  param->dim = 0;

  int valid = deg >= 0 && param->denom->length > 0;
  for (int32_t i = 0; valid && i < nr_vars - 1; ++i) {
    valid = mpz_sgn(param->cfs[i]) != 0;
  }
  if (!valid) {
    mpz_param_clear(param);
    return -1;
  }
  if (deg == 0) {
    /* w is a nonzero constant: no roots */
    mpz_param_clear(param);
    return 0;
  }

  long nb = 0;
  interval *roots = NULL;
  mpz_param_struct *p = param;
  real_point_t *pts = real_roots_params(&p, 1, &nb, &roots, precision,
                                        nr_threads > 0 ? nr_threads : 1,
                                        info_level, NULL);

  if (nb > 0) {
    const int64_t len = 2 * (int64_t)nb * nr_sol_vars;
    mpz_t *num = (*mallocp)(len * sizeof(mpz_t));
    int32_t *den = (*mallocp)(len * sizeof(int32_t));
    int64_t ctr = 0;
    for (long i = 0; i < nb; ++i) {
      for (int32_t j = 0; j < nr_sol_vars; ++j) {
        mpz_init_set(num[ctr], pts[i]->coords[j]->val_do);
        den[ctr++] = pts[i]->coords[j]->k_do;
        mpz_init_set(num[ctr], pts[i]->coords[j]->val_up);
        den[ctr++] = pts[i]->coords[j]->k_up;
      }
    }
    *real_sols_num = num;
    *real_sols_den = den;
  }
  *n_real_sols = (int32_t)nb;

  for (long i = 0; i < nb; ++i) {
    real_point_clear(pts[i]);
    mpz_clear(roots[i].numer);
  }
  free(pts);
  free(roots);
  mpz_param_clear(param);

  return 0;
}

/* Frees what msolve_julia_real_roots_param stored in *real_sols_num and
 * *real_sols_den for nr_sols points with nr_sol_vars coordinates each, an
 * added variable is not counted; the pointers themselves belong to julia. */
void free_msolve_julia_real_roots(
        void (*freep) (void *),
        void **real_sols_num,
        int32_t **real_sols_den,
        const int64_t nr_sols,
        const int64_t nr_sol_vars
        )
{
  mpz_t *num = *real_sols_num;
  if (num != NULL) {
    const int64_t len = 2 * nr_sols * nr_sol_vars;
    for (int64_t i = 0; i < len; ++i) {
      mpz_clear(num[i]);
    }
    (*freep)(num);
  }
  if (*real_sols_den != NULL) {
    (*freep)(*real_sols_den);
  }
  *real_sols_num = NULL;
  *real_sols_den = NULL;
}
