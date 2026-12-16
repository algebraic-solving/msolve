/* Calls msolve_julia on the system of the file argv[1], with the random seed
 * argv[2], and prints the parametrization it returns, in the format of
 * msolve -P 2, or "rejected" if it returns none. The script
 * test/diff/diff_julia-param.sh compares both. */

#include "../../src/msolve/libmsolve.c"

/* prints cfs[i], of type mpz_t over Q and int32_t over prime fields */
static void print_coeff(const void *cfs, const int64_t i,
        const int64_t field_char)
{
    if (field_char == 0) {
        gmp_printf("%Zd", ((mpz_t *)cfs)[i]);
    } else {
        printf("%d", ((int32_t *)cfs)[i]);
    }
}

/* prints the polynomial with coefficients cfs[pos], ..., cfs[pos+len-1] */
static void print_poly(const void *cfs, const int64_t pos, const int32_t len,
        const int64_t field_char)
{
    printf("[%d, [", len - 1);
    if (len == 0) {
        printf("0");
    }
    for (int32_t i = 0; i < len; ++i) {
        if (i > 0) {
            printf(", ");
        }
        print_coeff(cfs, pos + i, field_char);
    }
    printf("]]");
}

/* prints the i-th coefficient of the linear form */
static void print_linear_form_coeff(const void *linear_form, const int32_t i,
        const int32_t nr_vars, const int64_t field_char)
{
    if (linear_form == NULL) {
        /* no linear form was added: it is the last variable */
        printf("%d", i == nr_vars - 1);
    } else if (field_char == 0) {
        print_coeff(linear_form, i, field_char);
    } else {
        /* msolve prints small coefficients, negative ones included, but
         * msolve_julia returns them in [0, field_char) */
        const int64_t c = ((int32_t *)linear_form)[i];
        printf("%" PRId64, c > field_char / 2 ? c - field_char : c);
    }
}

/* prints the variables, the linear form and the polynomials, see
 * export_julia_rational_parametrization for the layout of cfs */
static void print_param(const int32_t ld, const int32_t *lens,
        const void *cfs, const void *linear_form, const int32_t nr_vars,
        char **var_names, const int64_t field_char)
{
    int64_t pos = 0;

    printf("[");
    for (int32_t i = 0; i < nr_vars; ++i) {
        printf(i == 0 ? "'%s'" : ", '%s'", var_names[i]);
    }
    printf("], [");
    for (int32_t i = 0; i < nr_vars; ++i) {
        if (i > 0) {
            printf(", ");
        }
        print_linear_form_coeff(linear_form, i, nr_vars, field_char);
    }
    printf("], [1, [");

    /* elimination polynomial and denominator */
    print_poly(cfs, pos, lens[0], field_char);
    pos += lens[0];
    printf(", ");
    print_poly(cfs, pos, lens[1], field_char);
    pos += lens[1];

    /* one polynomial per remaining variable, followed by a constant, which
     * msolve only prints over Q */
    printf(", [");
    for (int32_t i = 2; i < ld; ++i) {
        printf(i == 2 ? "[" : ", [");
        print_poly(cfs, pos, lens[i] - 1, field_char);
        pos += lens[i];
        if (field_char == 0) {
            printf(", ");
            print_coeff(cfs, pos - 1, field_char);
        } else if (((int32_t *)cfs)[pos - 1] != 1) {
            printf(", wrong constant");
        }
        printf("]");
    }
    printf("]]]");
}

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr, "usage: %s input_file seed\n", argv[0]);
        return 1;
    }
    srand((uint32_t)strtoll(argv[2], NULL, 10));

    int32_t nr_vars, nr_gens;
    int64_t field_char;
    data_gens_ff_t *gens = allocate_data_gens();
    get_data_from_file(argv[1], &nr_vars, &field_char, &nr_gens, gens);

    /* results of msolve_julia */
    int32_t ld = 0, rp_nr_vars = 0, dim = 0, dquot = 0, nr_sols = 0;
    int32_t *lens = NULL, *sols_den = NULL;
    char **var_names = NULL;
    void *linear_form = NULL, *cfs = NULL, *sols_num = NULL;

    msolve_julia(malloc, &ld, &rp_nr_vars, &dim, &dquot, &lens, &var_names,
            &linear_form, &cfs, &nr_sols, &sols_num, &sols_den,
            gens->lens, gens->exps,
            field_char == 0 ? (void *)gens->mpz_cfs : (void *)gens->cfs,
            gens->vnames, "/dev/null", field_char, 0 /* mon_order */,
            0 /* elim_block_len */, gens->nvars, gens->ngens,
            17 /* initial_hts */, 1 /* nr_threads */, 0 /* max_nr_pairs */,
            0 /* reset_ht */, 2 /* la_option */, 0 /* use_signatures */,
            0 /* print_gb */, 2 /* get_param */,
            2 /* genericity_handling */, 128 /* precision */,
            0 /* info_level */);

    if (ld == -1) {
        printf("rejected\n");
    } else if (dim > 0) {
        printf("[1, %d, -1, []]:\n", gens->nvars);
    } else if (dquot == 0) {
        printf("[-1]:\n");
    } else {
        printf("[0, [%" PRId64 ", %d, %d, ", field_char, rp_nr_vars, dquot);
        print_param(ld, lens, cfs, linear_form, rp_nr_vars, var_names,
                field_char);
        printf("]]:\n");
    }

    free_msolve_julia_result_data(free, &lens, &cfs, &linear_form, &sols_num,
            &sols_den, ld, rp_nr_vars, gens->nvars, nr_sols, field_char);
    for (int32_t i = 0; i < rp_nr_vars; ++i) {
        free(var_names[i]);
    }
    free(var_names);
    free_data_gens(gens);
    return 0;
}
