/* Calls msolve_julia on the system of the file argv[1] and prints the
 * parametrization it returns, in the format of msolve -P 2. The script
 * test/diff/diff_julia-param.sh compares both. */

#include "../../src/msolve/libmsolve.c"

/* prints the polynomial with coefficients cfs[0], ..., cfs[len-1] */
static void print_poly(mpz_t *cfs, const int32_t len)
{
    printf("[%d, [", len - 1);
    if (len == 0) {
        printf("0");
    }
    for (int32_t i = 0; i < len; ++i) {
        gmp_printf(i == 0 ? "%Zd" : ", %Zd", cfs[i]);
    }
    printf("]]");
}

/* prints the variables, the linear form and the polynomials, see
 * export_julia_rational_parametrization_qq for the layout of cfs */
static void print_param(const int32_t ld, const int32_t *lens, mpz_t *cfs,
        mpz_t *linear_form, const int32_t nr_vars, char **var_names)
{
    printf("[");
    for (int32_t i = 0; i < nr_vars; ++i) {
        printf(i == 0 ? "'%s'" : ", '%s'", var_names[i]);
    }
    printf("], [");
    for (int32_t i = 0; i < nr_vars; ++i) {
        if (i > 0) {
            printf(", ");
        }
        if (linear_form != NULL) {
            gmp_printf("%Zd", linear_form[i]);
        } else {
            /* no linear form was added: it is the last variable */
            printf("%d", i == nr_vars - 1);
        }
    }
    printf("], [1, [");

    /* elimination polynomial and denominator */
    print_poly(cfs, lens[0]);
    cfs += lens[0];
    printf(", ");
    print_poly(cfs, lens[1]);
    cfs += lens[1];

    /* one polynomial per remaining variable, followed by an integer */
    printf(", [");
    for (int32_t i = 2; i < ld; ++i) {
        printf(i == 2 ? "[" : ", [");
        print_poly(cfs, lens[i] - 1);
        gmp_printf(", %Zd]", cfs[lens[i] - 1]);
        cfs += lens[i];
    }
    printf("]]]");
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s input_file\n", argv[0]);
        return 1;
    }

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
            gens->lens, gens->exps, gens->mpz_cfs, gens->vnames,
            "/dev/null", field_char, 0 /* mon_order */,
            0 /* elim_block_len */, gens->nvars, gens->ngens,
            17 /* initial_hts */, 1 /* nr_threads */, 0 /* max_nr_pairs */,
            0 /* reset_ht */, 2 /* la_option */, 0 /* use_signatures */,
            0 /* print_gb */, 2 /* get_param */,
            2 /* genericity_handling */, 128 /* precision */,
            0 /* info_level */);

    if (dim > 0) {
        printf("[1, %d, -1, []]:\n", gens->nvars);
    } else if (dquot == 0) {
        printf("[-1]:\n");
    } else {
        printf("[0, [%d, %d, %d, ", (int32_t)field_char, rp_nr_vars, dquot);
        print_param(ld, lens, cfs, linear_form, rp_nr_vars, var_names);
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
