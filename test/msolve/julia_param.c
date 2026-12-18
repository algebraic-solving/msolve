/* Checks msolve_julia, which returns rational parametrizations to
 * AlgebraicSolving.jl. On each input file below, it is called, and so is
 * core_msolve as msolve -P 1 -d 0 calls it, with the same random seed; the
 * variables, the linear form, the parametrization and the real roots
 * returned by msolve_julia are compared with those computed by core_msolve.
 * Over Q, also checks that msolve_julia_real_roots_param computes the same
 * real roots from the parametrization returned by msolve_julia.
 * Also checks that msolve_julia rejects the characteristics it does not
 * support. The seed is the one of the environment variable SEED, if any.
 * If a check fails, the exit code is 10 * k + s for the first case k which
 * fails, counted from 1 in main, and its first step s which fails:
 * 1  core_msolve failed, or the input was not rejected;
 * 2  dimension, degree or number of polynomials;
 * 3  polynomials returned without solutions;
 * 4  number or names of the variables;
 * 5  linear form;
 * 6  parametrization;
 * 8  real roots, of msolve_julia or of msolve_julia_real_roots_param;
 * 7 and 9 are not used, so that 77 and 99 never mean skip or hard error. */

#include "../../src/msolve/libmsolve.c"

/* the output written by core_msolve, not used here; a file of the build
 * directory, as /dev/null does not exist everywhere */
#define OUT_FILE "julia_param.out"

#define PRECISION 128

static uint32_t seed;

/* prints what failed and returns the step s */
static int fail(const char *file, const int s, const char *what)
{
    fprintf(stderr, "%s, seed %u: %s\n", file, seed, what);
    return s;
}

static data_gens_ff_t *read_gens(const char *file, int64_t *field_char)
{
    char path[256];
    int32_t nr_vars, nr_gens;

    snprintf(path, sizeof(path), "input_files/%s.ms", file);
    data_gens_ff_t *gens = allocate_data_gens();
    get_data_from_file(path, &nr_vars, field_char, &nr_gens, gens);
    return gens;
}

/* coefficient i of the linear form, as msolve prints it, see
 * mpz_param_out_str; *ok is 0 for a random linear form over Q, which msolve
 * prints with a denominator and which no input below leads to */
static int64_t cli_linear_form_coeff(const data_gens_ff_t *gens,
        const int32_t nvars, const int32_t i, int *ok)
{
    if (gens->rand_linear) {
        *ok = gens->field_char > 0;
        return gens->random_linear_form[i];
    }
    if (i == nvars - 1) {
        return 1;
    }
    if (gens->linear_form_base_coef > 0 && gens->sep_form != NULL) {
        return gens->sep_form[i];
    }
    if (gens->linear_form_base_coef > 0) {
        return (int64_t)pow(i + 1, gens->linear_form_base_coef - 1);
    }
    return 0;
}

/* whether coefficient i of the linear form returned by msolve_julia is c,
 * see export_julia_rational_parametrization: there is none if no linear form
 * was added, the parametrization is then with respect to the last variable */
static int julia_linear_form_coeff_equals(const void *linear_form,
        const int32_t nvars, const int32_t i, const int64_t field_char,
        const int64_t c)
{
    if (linear_form == NULL) {
        return c == (i == nvars - 1);
    }
    if (field_char == 0) {
        return mpz_cmp_si(((mpz_t *)linear_form)[i], c) == 0;
    }
    /* in [0, field_char) */
    const int64_t d = ((int32_t *)linear_form)[i];
    return d == (c < 0 ? c + field_char : c);
}

/* whether the len coefficients of cfs from pos on are those of p over Q, of
 * q over a prime field */
static int poly_equals(const void *cfs, const int64_t pos, const int32_t len,
        const int64_t field_char, const mpz_upoly_t p, const nmod_poly_t q)
{
    if (field_char == 0) {
        if (len != p->length) {
            return 0;
        }
        for (int32_t i = 0; i < len; ++i) {
            if (mpz_cmp(((mpz_t *)cfs)[pos + i], p->coeffs[i]) != 0) {
                return 0;
            }
        }
    } else {
        if (len != q->length) {
            return 0;
        }
        for (int32_t i = 0; i < len; ++i) {
            if ((uint64_t)((int32_t *)cfs)[pos + i] != q->coeffs[i]) {
                return 0;
            }
        }
    }
    return 1;
}

/* checks that msolve_julia_real_roots_param computes the nr_sols real roots
 * returned by msolve_julia, given by sols_num and sols_den, from the
 * parametrization over Q returned by msolve_julia, given by nvars, lens and
 * cfs. last_var_added is 1 if the last variable was added for a linear form,
 * 0 otherwise. */
static int check_real_roots_param(const char *file, const int32_t nvars,
        const int32_t *lens, mpz_t *cfs, const int32_t last_var_added,
        const int32_t nr_sols, mpz_t *sols_num, const int32_t *sols_den)
{
    int ret = 0;

    /* the coefficients are passed as pointers, as julia does */
    int64_t nterms = 0;
    for (int32_t i = 0; i < nvars + 1; ++i) {
        nterms += lens[i];
    }
    mpz_t **cf_ptrs = malloc(nterms * sizeof(mpz_t *));
    for (int64_t i = 0; i < nterms; ++i) {
        cf_ptrs[i] = &cfs[i];
    }

    int32_t nr_roots = 0;
    void *roots_num = NULL;
    int32_t *roots_den = NULL;
    const int32_t err = msolve_julia_real_roots_param(malloc, &nr_roots,
            &roots_num, &roots_den, nvars, lens, cf_ptrs, last_var_added,
            PRECISION, 1 /* nr_threads */, 0 /* info_level */);

    /* number of coordinates of each root, without an added variable */
    const int32_t nr_sol_vars = last_var_added ? nvars - 1 : nvars;

    if (err != 0) {
        ret = fail(file, 8, "msolve_julia_real_roots_param failed");
    } else if (nr_roots != nr_sols) {
        ret = fail(file, 8, "wrong number of real roots from the parametrization");
    } else {
        /* each coordinate has a lower and an upper bound */
        const int64_t nbounds = 2 * (int64_t)nr_roots * nr_sol_vars;
        for (int64_t k = 0; ret == 0 && k < nbounds; ++k) {
            if (mpz_cmp(((mpz_t *)roots_num)[k], sols_num[k]) != 0
                    || roots_den[k] != sols_den[k]) {
                ret = fail(file, 8, "wrong real roots from the parametrization");
            }
        }
    }

    free_msolve_julia_real_roots(free, &roots_num, &roots_den, nr_roots,
            nr_sol_vars);
    free(cf_ptrs);

    return ret;
}

static int check_param(const char *file)
{
    int64_t field_char;
    int ret = 0;

    /* core_msolve as msolve -P 1 -d 0 calls it, see main.c */
    data_gens_ff_t *gens = read_gens(file, &field_char);
    gens->random_linear_form = malloc(sizeof(int32_t) * gens->nvars);
    gens->split_global = 1;
    files_gb *files = calloc(1, sizeof(files_gb));
    files->out_file = OUT_FILE;

    param_t *param = NULL;
    mpz_param_t mpz_param;
    mpz_param_init(mpz_param);
    long nb_real_roots = 0;
    interval *real_roots = NULL;
    real_point_t *real_pts = NULL;

    srand(seed);
    core_msolve(2 /* la_option */, 0 /* use_signatures */,
            1 /* nr_threads */, 0 /* info_level */, 17 /* initial_hts */,
            0 /* max_pairs */, 0 /* elim_block_len */, 0 /* update_ht */,
            0 /* generate_pbm */, 1 /* reduce_gb */, 0 /* print_gb */,
            0 /* truncate_lifting */, 1 /* get_param */,
            2 /* genericity_handling */, 0 /* unstable_staircase */,
            0 /* saturate */, 0 /* colon */, 0 /* normal_form */,
            0 /* normal_form_matrix */, 0 /* is_gb */, 0 /* lift_matrix */,
            PRECISION, files, gens, &param, &mpz_param, &nb_real_roots,
            &real_roots, &real_pts);

    /* msolve_julia on the same input */
    data_gens_ff_t *jgens = read_gens(file, &field_char);
    int32_t ld = 0, nvars = 0, dim = 0, dquot = 0, nr_sols = 0;
    int32_t *lens = NULL, *sols_den = NULL;
    char **var_names = NULL;
    void *linear_form = NULL, *cfs = NULL, *sols_num = NULL;

    srand(seed);
    msolve_julia(malloc, &ld, &nvars, &dim, &dquot, &lens, &var_names,
            &linear_form, &cfs, &nr_sols, &sols_num, &sols_den,
            jgens->lens, jgens->exps,
            field_char == 0 ? (void *)jgens->mpz_cfs : (void *)jgens->cfs,
            jgens->vnames, OUT_FILE, field_char, 0 /* mon_order */,
            0 /* elim_block_len */, jgens->nvars, jgens->ngens,
            17 /* initial_hts */, 1 /* nr_threads */, 0 /* max_nr_pairs */,
            0 /* reset_ht */, 2 /* la_option */, 0 /* use_signatures */,
            0 /* print_gb */, 1 /* get_param */,
            2 /* genericity_handling */, PRECISION, 0 /* info_level */);

    if (mpz_param->dim < 0) {
        ret = fail(file, 1, "core_msolve failed");
    } else if (ld != mpz_param->nvars + 1 || dim != mpz_param->dim
            || dquot != mpz_param->dquot) {
        ret = fail(file, 2, "wrong dimension, degree or number of polynomials");
    } else if (dim > 0 || dquot == 0) {
        if (lens != NULL || cfs != NULL) {
            ret = fail(file, 3, "a parametrization without solutions");
        }
    } else if (nvars != gens->nvars || mpz_param->nvars != gens->nvars) {
        ret = fail(file, 4, "wrong number of variables");
    } else {
        for (int32_t i = 0; ret == 0 && i < nvars; ++i) {
            if (strcmp(var_names[i], gens->vnames[i]) != 0) {
                ret = fail(file, 4, "wrong variables");
            }
        }
        for (int32_t i = 0; ret == 0 && i < nvars; ++i) {
            int ok = 1;
            const int64_t c = cli_linear_form_coeff(gens, nvars, i, &ok);
            if (!ok) {
                ret = fail(file, 5, "random linear form over Q, not covered");
            } else if (!julia_linear_form_coeff_equals(linear_form, nvars, i,
                        field_char, c)) {
                ret = fail(file, 5, "wrong linear form");
            }
        }
        /* eliminating polynomial, denominator, then one polynomial per
         * remaining variable followed by a constant: its denominator over
         * Q, 1 over prime fields */
        int64_t pos = 0;
        if (ret == 0 && !(poly_equals(cfs, pos, lens[0], field_char,
                        mpz_param->elim, field_char ? param->elim : NULL)
                    && poly_equals(cfs, pos + lens[0], lens[1], field_char,
                        mpz_param->denom, field_char ? param->denom : NULL))) {
            ret = fail(file, 6, "wrong eliminating polynomial or denominator");
        }
        pos += lens[0] + lens[1];
        for (int32_t i = 0; ret == 0 && i < nvars - 1; ++i) {
            const int64_t c = pos + lens[i + 2] - 1;
            if (!poly_equals(cfs, pos, lens[i + 2] - 1, field_char,
                        mpz_param->coords[i],
                        field_char ? param->coords[i] : NULL)
                    || (field_char == 0
                        && mpz_cmp(((mpz_t *)cfs)[c], mpz_param->cfs[i]) != 0)
                    || (field_char > 0 && ((int32_t *)cfs)[c] != 1)) {
                ret = fail(file, 6, "wrong parametrization");
            }
            pos += lens[i + 2];
        }
        /* real roots over Q, isolating intervals: lower then upper bounds;
         * all the inputs over Q below have real roots, without any there
         * would be nothing to compare */
        if (ret == 0 && field_char == 0 && nb_real_roots == 0) {
            ret = fail(file, 8, "no real roots computed");
        }
        if (ret == 0 && nr_sols != nb_real_roots) {
            ret = fail(file, 8, "wrong number of real roots");
        }
        int64_t k = 0;
        for (long i = 0; ret == 0 && i < nb_real_roots; ++i) {
            for (long j = 0; ret == 0 && j < real_pts[i]->nvars; ++j) {
                const coord_struct *x = real_pts[i]->coords[j];
                if (mpz_cmp(((mpz_t *)sols_num)[k], x->val_do) != 0
                        || sols_den[k] != (int32_t)x->k_do
                        || mpz_cmp(((mpz_t *)sols_num)[k + 1], x->val_up) != 0
                        || sols_den[k + 1] != (int32_t)x->k_up) {
                    ret = fail(file, 8, "wrong real roots");
                }
                k += 2;
            }
        }
        /* msolve_julia returns a linear form if it added a variable */
        if (ret == 0 && field_char == 0) {
            ret = check_real_roots_param(file, nvars, lens, (mpz_t *)cfs,
                    linear_form != NULL, nr_sols, (mpz_t *)sols_num,
                    sols_den);
        }
    }

    if (ld >= 0) {
        free_msolve_julia_result_data(free, &lens, &cfs, &linear_form,
                &sols_num, &sols_den, ld, nvars, jgens->nvars, nr_sols,
                field_char);
    }
    for (int32_t i = 0; i < nvars; ++i) {
        free(var_names[i]);
    }
    free(var_names);
    free_data_gens(jgens);

    if (param != NULL && field_char > 0) {
        free_fglm_param(param);
    }
    mpz_param_clear(mpz_param);
    for (long i = 0; i < nb_real_roots; ++i) {
        real_point_clear(real_pts[i]);
        mpz_clear(real_roots[i].numer);
    }
    free(real_pts);
    free(real_roots);
    free_data_gens(gens);
    free(files);

    return ret;
}

/* msolve_julia returns no parametrization for the characteristic of file */
static int check_rejected(const char *file)
{
    int64_t field_char;
    data_gens_ff_t *gens = read_gens(file, &field_char);
    int32_t ld = 0, nvars = 0, dim = 0, dquot = 0, nr_sols = 0;
    int32_t *lens = NULL, *sols_den = NULL;
    char **var_names = NULL;
    void *linear_form = NULL, *cfs = NULL, *sols_num = NULL;

    srand(seed);
    msolve_julia(malloc, &ld, &nvars, &dim, &dquot, &lens, &var_names,
            &linear_form, &cfs, &nr_sols, &sols_num, &sols_den,
            gens->lens, gens->exps,
            field_char == 0 ? (void *)gens->mpz_cfs : (void *)gens->cfs,
            gens->vnames, OUT_FILE, field_char, 0 /* mon_order */,
            0 /* elim_block_len */, gens->nvars, gens->ngens,
            17 /* initial_hts */, 1 /* nr_threads */, 0 /* max_nr_pairs */,
            0 /* reset_ht */, 2 /* la_option */, 0 /* use_signatures */,
            0 /* print_gb */, 2 /* get_param */,
            2 /* genericity_handling */, PRECISION, 0 /* info_level */);
    free_data_gens(gens);

    if (ld != -1 || lens != NULL || cfs != NULL || var_names != NULL
            || linear_form != NULL) {
        return fail(file, 1, "not rejected");
    }
    return 0;
}

int main(void)
{
    /* the cases k = 1, 2, ..., in this order */
    static const char *params[] = {
        /* over Q, all with real roots */
        "eco6-qq",
        "nonradical-shape-qq",
        /* a linear form with zero coefficients is added */
        "separating-form-qq",
        /* over prime fields: shape position */
        "kat6-31",
        "nonradical-shape-31",
        /* the order of the variables is changed */
        "eco6-31",
        "eco6-16",
        /* a linear form is added */
        "cyclic5-16",
        /* a random linear form is added */
        "nonradical-radicalshape-no-square-31",
        /* one variable, no solution, positive dimension */
        "univariate-16",
        "one-16",
        "elim-31",
        /* smallest prime > 2^15 */
        "param-char-32771"
    };
    static const char *rejected[] = {
        /* largest prime < 2^15 */
        "param-char-32749",
        "one-8",
        "kat6-gf16",
        /* primes not supported by sparse-FGLM, and primes > 2^31 */
        "param-prime-limit",
        "kat6-32"
    };
    const int nparams = sizeof(params) / sizeof(params[0]);
    const int nrejected = sizeof(rejected) / sizeof(rejected[0]);

    const char *s = getenv("SEED");
    seed = (s != NULL && *s != '\0') ? (uint32_t)strtoul(s, NULL, 10)
        : (uint32_t)time(NULL);
    printf("SEED: %u\n", seed);

    int ret = 0;
    for (int k = 1; k <= nparams + nrejected; ++k) {
        const int r = k <= nparams ? check_param(params[k - 1])
            : check_rejected(rejected[k - nparams - 1]);
        if (ret == 0 && r != 0) {
            ret = 10 * k + r;
        }
    }

    remove(OUT_FILE);
    return ret;
}
