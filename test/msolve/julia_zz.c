/* Calls export_groebner_zz on the system over the integers of the file
 * argv[1], with the random seed argv[2], print_gb = argv[3], argv[4]
 * eliminated variables and argv[5] threads. Prints the basis it returns in
 * the format of msolve -g, without the comment lines. The script
 * test/diff/diff_julia-zz.sh compares both. */

#include "../../src/msolve/libmsolve.c"

/* prints the basis, see export_groebner_zz for the layout of the arrays */
static void print_basis(const int32_t ld, const int32_t *lens,
        const int32_t *exps, mpz_t *cfs, const int32_t nr_vars,
        char **var_names)
{
    int64_t term = 0;

    printf("[");
    for (int32_t i = 0; i < ld; ++i) {
        for (int32_t j = 0; j < lens[i]; ++j) {
            if (j > 0 && mpz_sgn(cfs[term]) > 0) {
                printf("+");
            }
            gmp_printf("%Zd", cfs[term]);
            for (int32_t k = 0; k < nr_vars; ++k) {
                const int32_t e = exps[term * nr_vars + k];
                if (e > 0) {
                    printf("*%s^%d", var_names[k], e);
                }
            }
            ++term;
        }
        printf(i < ld - 1 ? ",\n" : "]:\n");
    }
}

int main(int argc, char **argv)
{
    if (argc != 6) {
        fprintf(stderr, "usage: %s input_file seed print_gb elim_block_len "
                "nr_threads\n", argv[0]);
        return 1;
    }
    srand((uint32_t)strtoll(argv[2], NULL, 10));
    const int32_t print_gb       = atoi(argv[3]);
    const int32_t elim_block_len = atoi(argv[4]);
    const int32_t nr_threads     = atoi(argv[5]);

    int32_t nr_vars, nr_gens;
    int64_t field_char;
    data_gens_ff_t *gens = allocate_data_gens();
    get_data_from_file(argv[1], &nr_vars, &field_char, &nr_gens, gens);

    /* results of export_groebner_zz */
    int32_t ld = 0;
    int32_t *lens = NULL, *exps = NULL;
    void *cfs = NULL;

    const int64_t nterms = export_groebner_zz(malloc, &ld, &lens, &exps, &cfs,
            gens->lens, gens->exps, gens->mpz_cfs, elim_block_len,
            gens->nvars, gens->ngens, 17 /* ht_size */, nr_threads,
            0 /* max_nr_pairs */, 0 /* reset_ht */, 2 /* la_option */,
            print_gb, 0 /* info_level */);

    int ret = 0;
    if (nterms == -1) {
        fprintf(stderr, "export_groebner_zz failed\n");
        ret = 1;
    } else {
        /* the return value is the number of terms */
        int64_t sum = 0;
        for (int32_t i = 0; i < ld; ++i) {
            sum += lens[i];
        }
        if (sum != nterms) {
            fprintf(stderr, "wrong number of terms\n");
            ret = 1;
        }
        print_basis(ld, lens, exps, (mpz_t *)cfs, gens->nvars, gens->vnames);
        free_f4_julia_result_data(free, &lens, &exps, &cfs, ld,
                0 /* field_char */);
    }

    free_data_gens(gens);
    return ret;
}
