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


#include "engine.h"
#include "../msolve/streams.h"

/* zz = 1: strong Groebner bases over the integers, the coefficients are
 * neither made primitive nor monic, the lead coefficients positive */
static int initialize_gba_input_data_internal(
        bs_t **bsp,
        ht_t **bhtp,
        md_t **stp,
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const void *cfs,
        uint64_t field_char,
        int32_t mon_order,
        int32_t elim_block_len,
        int32_t nr_vars,
        int32_t nr_gens,
        int32_t nr_nf,
        int32_t ht_size,
        int32_t nr_threads,
        int32_t max_nr_pairs,
        int32_t reset_ht,
        int32_t la_option,
        int32_t use_signatures,
        int32_t reduce_gb,
        int32_t pbm_file,
        int32_t truncate_lifting,
        int32_t info_level,
        const int32_t zz
        )
{
    bs_t *bs    = *bsp;
    md_t *st  = *stp;

    /* initialize stuff */
    st  = allocate_meta_data();

    int *invalid_gens   =   NULL;
    int res = validate_input_data_64(&invalid_gens, cfs, lens, &field_char, &mon_order,
            &elim_block_len, &nr_vars, &nr_gens, &nr_nf, &ht_size, &nr_threads,
            &max_nr_pairs, &reset_ht, &la_option, &use_signatures,
            &reduce_gb, &truncate_lifting, &info_level);

    /* not enough elements available for normal form computations resp. saturation */
    if (nr_gens <= nr_nf) {
        return 0;
    }
    /* all data is corrupt */
    if (res == -1) {
        free(invalid_gens);
        return res;
    }

    /* checks and set all meta data. if a nonzero value is returned then
     * some of the input data is corrupted. */
    if (check_and_set_meta_data(st, lens, exps, cfs, invalid_gens,
                field_char, mon_order, elim_block_len, nr_vars, nr_gens,
                nr_nf, ht_size, nr_threads, max_nr_pairs, reset_ht, la_option,
                use_signatures, reduce_gb, pbm_file, truncate_lifting, info_level)) {
        return 0;
    }
    st->zz = zz;


    /* initialize basis */
    bs  = initialize_basis(st, NULL);
    ht_t *bht = bs->ht;

    import_input_data(bs, st, 0, st->ngens_input, lens, exps, cfs, invalid_gens);

    print_initial_statistics(VERBSTREAM, st);

    /* for faster divisibility checks, needs to be done after we have
     * read some input data for applying heuristics */
    calculate_divmask(bht);

    /* the signature-based F4 takes the generators in their given order,
     * the order of the indices of the signatures follows the input as
     * read (gebauer-1988 §4.6: with the inputs ordered by decreasing
     * head term, an element is redundant exactly when a later one's head
     * term divides its own; the signature-based variant keeps the input
     * order to preserve the signature indices); the plain F4 sorts the
     * initial elements, smallest lead term first */
    {
        const int sig_run = (st->fc == 0)
            ? (st->use_signatures > 0)
            : (st->use_signatures != 0
                && st->fc > 2 && st->fc < ((uint64_t)1 << 31)
                && st->mo == 0 && st->nev == 0);
        if (!sig_run) {
            sort_r(bs->hm, (unsigned long)bs->ld, sizeof(hm_t *),
                    initial_input_cmp, bht);
        }
    }
    /* normalize input generators */
    if (st->fc > 0) {
        normalize_initial_basis(bs, st->fc);
    } else {
        /* over the integers the content is part of the ideal */
        if (st->fc == 0 && st->zz == 0) {
            remove_content_of_initial_basis(bs);
        }
        if (st->zz != 0) {
            make_lead_coefficients_positive(bs);
        }
    }

    *bsp  = bs;
    *bhtp = bht;
    *stp  = st;

    free(invalid_gens);

    return 1;
}

int initialize_gba_input_data(
        bs_t **bsp,
        ht_t **bhtp,
        md_t **stp,
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const void *cfs,
        uint64_t field_char,
        int32_t mon_order,
        int32_t elim_block_len,
        int32_t nr_vars,
        int32_t nr_gens,
        int32_t nr_nf,
        int32_t ht_size,
        int32_t nr_threads,
        int32_t max_nr_pairs,
        int32_t reset_ht,
        int32_t la_option,
        int32_t use_signatures,
        int32_t reduce_gb,
        int32_t pbm_file,
        int32_t truncate_lifting,
        int32_t info_level
        )
{
    MSOLVE_SIMD_DISPATCH(initialize_gba_input_data, (bsp, bhtp, stp, lens,
            exps, cfs, field_char, mon_order, elim_block_len, nr_vars,
            nr_gens, nr_nf, ht_size, nr_threads, max_nr_pairs, reset_ht,
            la_option, use_signatures, reduce_gb, pbm_file, truncate_lifting,
            info_level));
    return initialize_gba_input_data_internal(bsp, bhtp, stp, lens, exps,
            cfs, field_char, mon_order, elim_block_len, nr_vars, nr_gens,
            nr_nf, ht_size, nr_threads, max_nr_pairs, reset_ht, la_option,
            use_signatures, reduce_gb, pbm_file, truncate_lifting, info_level,
            0);
}

/* as initialize_gba_input_data() for strong Groebner bases over the
 * integers, the coefficients are given as for the rationals */
int initialize_gba_input_data_zz(
        bs_t **bsp,
        ht_t **bhtp,
        md_t **stp,
        /* input values */
        const int32_t *lens,
        const int32_t *exps,
        const void *cfs,
        uint64_t field_char,
        int32_t mon_order,
        int32_t elim_block_len,
        int32_t nr_vars,
        int32_t nr_gens,
        int32_t nr_nf,
        int32_t ht_size,
        int32_t nr_threads,
        int32_t max_nr_pairs,
        int32_t reset_ht,
        int32_t la_option,
        int32_t use_signatures,
        int32_t reduce_gb,
        int32_t pbm_file,
        int32_t truncate_lifting,
        int32_t info_level
        )
{
    MSOLVE_SIMD_DISPATCH(initialize_gba_input_data_zz, (bsp, bhtp, stp, lens,
            exps, cfs, field_char, mon_order, elim_block_len, nr_vars,
            nr_gens, nr_nf, ht_size, nr_threads, max_nr_pairs, reset_ht,
            la_option, use_signatures, reduce_gb, pbm_file, truncate_lifting,
            info_level));
    return initialize_gba_input_data_internal(bsp, bhtp, stp, lens, exps,
            cfs, field_char, mon_order, elim_block_len, nr_vars, nr_gens,
            nr_nf, ht_size, nr_threads, max_nr_pairs, reset_ht, la_option,
            use_signatures, reduce_gb, pbm_file, truncate_lifting, info_level,
            1);
}

bs_t *core_gba(
        bs_t *bs,
        md_t *md,
        int32_t *errp,
        const uint64_t fc
        )
{
    MSOLVE_SIMD_DISPATCH(core_gba, (bs, md, errp, fc));
    return core_f4(bs, md, errp, fc);
}

int64_t export_results_from_gba(
    /* return values */
    int32_t *bld,   /* basis load */
    int32_t **blen, /* length of each poly in basis */
    int32_t **bexp, /* basis exponent vectors */
    void **bcf,     /* coefficients of basis elements */
    void *(*mallocp) (size_t),
    bs_t **bsp,
    ht_t **bhtp,
    md_t **stp
    )
{
    if ((*stp)->use_signatures == 0) {
        return export_results_from_f4(bld, blen, bexp, bcf,
                mallocp, bsp, bhtp, stp);
    } else {
        exit(1);
    }
}

bs_t *gba_trace_learning_phase(
        trace_t *trace,           /* trace of the GB Algorithm */
        ht_t * tht,               /* trace hash table for multipliers */
        const bs_t * const ggb,   /* global basis */
        ht_t *gbht,               /* global basis hash table, generated
                                   * in this run, used in upcoming runs */
        md_t *gst,              /* global statistics */
        const int32_t fc          /* characteristic of field */
        )
{
    MSOLVE_SIMD_DISPATCH(gba_trace_learning_phase, (trace, tht, ggb, gbht,
            gst, fc));
    if (gst->use_signatures == 0) {
        return f4_trace_learning_phase(trace, tht, ggb, gbht, gst, fc);
    } else {
        exit(1);
    }
}

bs_t *gba_trace_application_phase(
        trace_t *trace,           /* trace of the GB Algorithm */
        ht_t * tht,               /* trace hash table for multipliers */
        const bs_t * const ggb,   /* global basis */
        ht_t *lbht,               /* global basis hash table, generated
                                   * in this run, used in upcoming runs */
        md_t *gst,              /* global statistics */
        const int32_t fc          /* characteristic of field */
        )
{
    MSOLVE_SIMD_DISPATCH(gba_trace_application_phase, (trace, tht, ggb, lbht,
            gst, fc));
    if (gst->use_signatures == 0) {
        return f4_trace_application_phase(trace, tht, ggb, lbht, gst, fc);
    } else {
        exit(1);
    }
}
