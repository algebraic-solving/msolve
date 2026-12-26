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


#ifndef GB_ENGINE_H
#define GB_ENGINE_H

#include "data.h"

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
        );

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
        );

bs_t *core_gba(
        bs_t *bs,
        md_t *md,
        int32_t *errp,
        const uint64_t fc
        );

/* applies the trace md->tr at up to 8 primes below 2^31 at once, see
 * multi.c; bit l of *und is set if the pass could not tell whether p[l]
 * is good, the trace is then to be applied at p[l] alone */
int core_f4_multi(
        bs_t *gbs,
        md_t *gmd,
        const uint64_t * const p,
        const len_t n,
        bs_t **out,
        uint32_t *und
        );

/* 1 if core_f4_multi() only reads the hash table of gbs, so that it can
 * be run at several sets of primes at the same time, see multi.c */
int core_f4_multi_read_only(
        const md_t * const gmd
        );

/* inserts the columns of all matrices of the traces of F4 of gmd into
 * the hash tables they are applied on, so that core_f4_multi() only reads
 * them: returns core_f4_multi_read_only() */
int core_f4_multi_store_columns(
        bs_t *gbs,
        md_t *gmd
        );

/* 1 if the traces learned for gmd are traces of F4, which core_f4_multi()
 * applies once all their matrices are stored, see multi.c */
int core_f4_multi_learned(
        const md_t * const gmd
        );

/* the times of the rounds of the traces of gmd in the passes so far, by
 * each way of eliminating them, see multi.c: returns the number of rounds
 * which the next pass eliminates the dense way for the first time */
len_t core_f4_multi_round_times(
        const md_t * const gmd,
        double *t
        );

/* the rows of the trace tr giving elements it does not need, see f4.c */
int64_t trace_dead_rows(
        const trace_t * const tr,
        const rl_t * const rl,
        const uint64_t fc,
        const uint8_t * const whole,
        uint64_t **wp,
        len_t *nwp,
        uint64_t **lp,
        len_t *nlp,
        double *gainp,
        uint64_t *ndrp
        );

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
    );

bs_t *gba_trace_learning_phase(
        trace_t *trace,           /* trace of the GB Algorithm */
        ht_t * tht,               /* trace hash table for multipliers */
        const bs_t * const ggb,   /* global basis */
        ht_t *gbht,               /* global basis hash table, generated
                                   * in this run, used in upcoming runs */
        md_t *gst,              /* global statistics */
        const int32_t fc          /* characteristic of field */
        );

bs_t *gba_trace_application_phase(
        trace_t *trace,           /* trace of the GB Algorithm */
        ht_t * tht,               /* trace hash table for multipliers */
        const bs_t * const ggb,   /* global basis */
        ht_t *lbht,               /* global basis hash table, generated
                                   * in this run, used in upcoming runs */
        md_t *gst,              /* global statistics */
        const int32_t fc          /* characteristic of field */
        );
#endif
