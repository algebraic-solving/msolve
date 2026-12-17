/* Checks export_groebner_zz, which returns reduced strong Groebner bases
 * over the integers to AlgebraicSolving.jl. On each input file below, it is
 * called, and so is core_msolve as msolve -g calls it, with the same random
 * seed. Over the integers, core_msolve only prints the basis: this output is
 * read back by the input reader of msolve, and the polynomials are compared
 * term by term with those returned by export_groebner_zz. The seed is the one
 * of the environment variable SEED, if any.
 * If a check fails, the exit code is 10 * k + s for the first case k which
 * fails, counted from 1 in main, and its first step s which fails:
 * 1  core_msolve failed;
 * 2  export_groebner_zz failed;
 * 3  the output of core_msolve cannot be read back;
 * 4  number of polynomials;
 * 5  number of terms of a polynomial;
 * 6  terms;
 * 8  number of terms returned by export_groebner_zz;
 * 7 and 9 are not used, so that 77 and 99 never mean skip or hard error. */

#include "../../src/msolve/libmsolve.c"

/* the basis printed by core_msolve, and the same as an input file; files of
 * the build directory, as /dev/null does not exist everywhere */
#define OUT_FILE "julia_zz.out"
#define MS_FILE "julia_zz.ms"

static uint32_t seed;

/* prints what failed and returns the step s */
static int fail(const char *file, const int32_t print_gb,
        const int32_t elim_block_len, const int32_t nr_threads, const int s,
        const char *what)
{
    fprintf(stderr, "%s -g %d -e %d -t %d, seed %u: %s\n", file, print_gb,
            elim_block_len, nr_threads, seed, what);
    return s;
}

static data_gens_ff_t *read_gens(const char *path)
{
    int32_t nr_vars, nr_gens;
    int64_t field_char;

    data_gens_ff_t *gens = allocate_data_gens();
    get_data_from_file((char *)path, &nr_vars, &field_char, &nr_gens, gens);
    return gens;
}

/* writes the basis printed in OUT_FILE as the input file MS_FILE over the
 * integers in the variables of gens: the comment lines, the opening bracket
 * and the closing "]:" are dropped */
static int basis_to_input_file(const data_gens_ff_t *gens)
{
    FILE *in = fopen(OUT_FILE, "r");
    FILE *out = fopen(MS_FILE, "w");
    if (in == NULL || out == NULL) {
        if (in != NULL) {
            fclose(in);
        }
        if (out != NULL) {
            fclose(out);
        }
        return 0;
    }
    for (int32_t i = 0; i < gens->nvars; ++i) {
        fprintf(out, i == 0 ? "%s" : ",%s", gens->vnames[i]);
    }
    fprintf(out, "\nZZ\n");

    int c, bol = 1, comment = 0;
    while ((c = fgetc(in)) != EOF) {
        if (bol) {
            comment = c == '#';
        }
        bol = c == '\n';
        if (!comment && c != '[' && c != ']' && c != ':') {
            fputc(c, out);
        }
    }
    fclose(in);
    fclose(out);
    return 1;
}

static int check_zz(const char *file, const int32_t print_gb,
        const int32_t elim_block_len, const int32_t nr_threads)
{
    char path[256];
    int ret = 0;

    snprintf(path, sizeof(path), "input_files/%s.ms", file);

    /* core_msolve as msolve -g print_gb -e elim_block_len -t nr_threads
     * calls it, see main.c */
    data_gens_ff_t *gens = read_gens(path);
    gens->random_linear_form = malloc(sizeof(int32_t) * gens->nvars);
    gens->elim = elim_block_len;
    gens->split_global = 0;
    files_gb *files = calloc(1, sizeof(files_gb));
    files->out_file = OUT_FILE;
    /* core_msolve appends to the output file */
    remove(OUT_FILE);

    param_t *param = NULL;
    mpz_param_t mpz_param;
    mpz_param_init(mpz_param);
    long nb_real_roots = 0;
    interval *real_roots = NULL;
    real_point_t *real_pts = NULL;

    srand(seed);
    const int b = core_msolve(2 /* la_option */, 0 /* use_signatures */,
            nr_threads, 0 /* info_level */, 17 /* initial_hts */,
            0 /* max_pairs */, elim_block_len, 0 /* update_ht */,
            0 /* generate_pbm */, 1 /* reduce_gb */, print_gb,
            0 /* truncate_lifting */, 0 /* get_param */,
            2 /* genericity_handling */, 2 /* unstable_staircase */,
            0 /* saturate */, 0 /* colon */, 0 /* normal_form */,
            0 /* normal_form_matrix */, 0 /* is_gb */, 0 /* lift_matrix */,
            64 /* precision */, files, gens, &param, &mpz_param,
            &nb_real_roots, &real_roots, &real_pts);
    mpz_param_clear(mpz_param);
    free(files);

    /* export_groebner_zz on the same input */
    data_gens_ff_t *jgens = read_gens(path);
    int32_t ld = 0;
    int32_t *lens = NULL, *exps = NULL;
    void *cfs = NULL;

    srand(seed);
    const int64_t nterms = export_groebner_zz(malloc, &ld, &lens, &exps,
            &cfs, jgens->lens, jgens->exps, jgens->mpz_cfs, elim_block_len,
            jgens->nvars, jgens->ngens, 17 /* ht_size */, nr_threads,
            0 /* max_nr_pairs */, 0 /* reset_ht */, 2 /* la_option */,
            print_gb, 0 /* info_level */);

    if (b != 0) {
        ret = fail(file, print_gb, elim_block_len, nr_threads, 1,
                "core_msolve failed");
    } else if (nterms == -1) {
        ret = fail(file, print_gb, elim_block_len, nr_threads, 2,
                "export_groebner_zz failed");
    } else if (!basis_to_input_file(gens)) {
        ret = fail(file, print_gb, elim_block_len, nr_threads, 3,
                "cannot read the output of core_msolve");
    } else {
        data_gens_ff_t *cli = read_gens(MS_FILE);
        if (cli->ngens != ld || cli->nvars != jgens->nvars) {
            ret = fail(file, print_gb, elim_block_len, nr_threads, 4,
                    "wrong number of polynomials");
        }
        int64_t term = 0;
        for (int32_t i = 0; ret == 0 && i < ld; ++i) {
            if (cli->lens[i] != lens[i]) {
                ret = fail(file, print_gb, elim_block_len, nr_threads, 5,
                        "wrong number of terms");
            }
            for (int32_t j = 0; ret == 0 && j < lens[i]; ++j) {
                /* the input reader stores numerators and denominators */
                if (mpz_cmp(*(cli->mpz_cfs[2 * term]),
                            ((mpz_t *)cfs)[term]) != 0
                        || mpz_cmp_ui(*(cli->mpz_cfs[2 * term + 1]), 1) != 0
                        || memcmp(cli->exps + term * cli->nvars,
                            exps + term * cli->nvars,
                            (size_t)cli->nvars * sizeof(int32_t)) != 0) {
                    ret = fail(file, print_gb, elim_block_len, nr_threads, 6,
                            "wrong term");
                }
                ++term;
            }
        }
        if (ret == 0 && term != nterms) {
            ret = fail(file, print_gb, elim_block_len, nr_threads, 8,
                    "wrong number of terms returned");
        }
        free_data_gens(cli);
    }

    if (nterms != -1) {
        free_f4_julia_result_data(free, &lens, &exps, &cfs, ld,
                0 /* field_char */);
    }
    free_data_gens(jgens);
    free_data_gens(gens);

    return ret;
}

int main(void)
{
    /* the cases k = 1, 2, ..., in this order: input file, print_gb,
     * elim_block_len and nr_threads */
    static const struct {
        const char *file;
        int32_t print_gb, elim_block_len, nr_threads;
    } cases[] = {
        /* the multi-modular computation succeeds */
        {"binomial7-zz", 2, 0, 1},
        {"binomial7-zz", 2, 0, 4},
        /* the basis is 1 */
        {"unit-zz", 2, 0, 1},
        /* the multi-modular computation stops after some rounds, F4 over
         * the integers starts with the basis lifted at this point */
        {"cyclic5-zz", 2, 0, 1},
        /* only F4 over the integers */
        {"quadrics3-zz", 2, 0, 1},
        /* leading terms */
        {"quadrics3-zz", 1, 0, 1},
        /* elimination orders */
        {"quadrics3-zz", 2, 1, 1},
        {"quadrics3-zz", 1, 1, 1},
        {"katsura4-zz", 2, 2, 1}
    };
    const int ncases = sizeof(cases) / sizeof(cases[0]);

    const char *s = getenv("SEED");
    seed = (s != NULL && *s != '\0') ? (uint32_t)strtoul(s, NULL, 10)
        : (uint32_t)time(NULL);
    printf("SEED: %u\n", seed);

    int ret = 0;
    for (int k = 1; k <= ncases; ++k) {
        const int r = check_zz(cases[k - 1].file, cases[k - 1].print_gb,
                cases[k - 1].elim_block_len, cases[k - 1].nr_threads);
        if (ret == 0 && r != 0) {
            ret = 10 * k + r;
        }
    }

    remove(OUT_FILE);
    remove(MS_FILE);
    return ret;
}
