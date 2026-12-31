# Ideas for improving the bilinear implementation, and for visualizing F4 computations

Date: 2026-12-23. Branch: `pr-bilinear` (on top of `pr-commutative`). This document is a
pool of measured-or-measurable ideas for subagents. Nothing here is implemented yet.

## Current state (what exists today)

- `--bilinear-block=K` (`neogb_bilin_block`, used in `select_spairs_by_minimal_degree`
  in `src/neogb/symbol.c`): among the pairs of minimal degree, select those of highest
  degree in the first K variables.
- `--hilbert-dim=D` / `=auto` (`neogb_hilbert_dim`, `hilbert_count` in `src/neogb/f4.c`):
  stop when the leading ideal of the current basis has exactly D standard monomials
  (D must be exact). `auto` pays a full first run.
- `-l 44` (`zero_test_rows_gf2x` in `src/neogb/la_gf2_ext.c`, also GF(2) in the ff path):
  probabilistic block test that trailing rows reduce to zero, GF(16)/GF(256) too for
  matrices with >= `NEOGB_ZT_MIN_ROWS` (8192) rows. Failure probability per block
  <= (1/(q-1))^32.
- Inputs (in `/home/ederc/nc-work/bil/`): `blin_deg_1_p_3_n_{14..34}-*.ms` (bilinear in
  the 3 Lagrange variables l1..l3 and n x-variables, fields p65521, GF(16), GF(256),
  GF(p)), `lag_deg_2_p_3_n_*.ms` (quadratic in x plus linear). Master reference binary:
  `/home/ederc/repos/bilin-msolve/msolve`.
- Measured (t8, K=5 on p5 = n14): GF(16) `--bilinear-block=5 -l 44` 246 s / 11.1 GB vs
  master 866 s / 15.5 GB (identical output); GF(p) 249 s / 12.0 GB, master times out at
  900 s. n16 and all lag p5 runs time out at 900 s in every variant. p3/p4 inputs: 2-5x
  faster than master with K -l 44.

## Standing rules for every task

- Work in a fresh worktree/branch off `pr-bilinear`; never touch
  `/home/ederc/repos/bilin-msolve` master. Nothing is pushed.
- Output must stay byte-identical to master (`md5sum` of `-o` output) on all inputs in
  `/home/ederc/nc-work/bil/` and on the `make check` suite
  (`TMPDIR=/home/ederc/nc-work/tmpchk make check`).
- One change at a time; keep only wins >= 3% time or a real memory win, measured as
  medians of 3 interleaved runs, one benchmark at a time, pinned
  (`taskset -c 17` t1, `17-23` t8; cores 4-11 may be busy), `/usr/bin/time -f "%e %M"`,
  big outputs only under `/home/ederc/nc-work` (never /tmp, it is a RAM tmpfs).
- New features get tests in `test/diff/` + `Makefile.am`; regenerate Makefile.in/Makefile
  with automake. Commits: short lowercase verb-first title + trailer line
  `Assisted-by: Generative AI` exactly, no Co-authored-by.

## A. Exploitable matrix / ideal structure

1. **Tag the variable partition and the monomial classes.** At input time (or when
   `--bilinear-block=K` is given) record the split: first K variables = block A (the
   l's), rest = block B (the x's). Every monomial then has a class:
   A^2 / A·B / B^2 / A / B / 1 (degree <= 2 for the inputs at hand, but keep it general).
   Store the class in the top bits of the degree slot or a parallel array. Use it for
   (a) packed column-sort keys (class as most significant key part after the order —
   the wide-key sort from pr-commutative makes this cheap), (b) the reducer search, see
   B, (c) block-structure statistics per round (fill-in per class block).
2. **Linearity in the first block (biggest structural lever).** The blin inputs are
   linear in the l's: each equation is a row of a matrix M(x) times l plus b(x).
   The ideal is then computed much cheaper by linear algebra over F[x] in the l's
   (elimination of the l-block, i.e. a module/syzygy computation over the x's — the
   module GB machinery being built in the `modules-*` branches applies directly), or
   by a dedicated "linear-in-A" F4 variant that never forms monomials containing two
   A-variables. Experiment: measure on blin n14-n22 whether computing the x-elimination
   ideal first and lifting gives the full GB faster; the output GB must still be the
   degrevlex GB (byte-identical), so a conversion (FGLM for zero-dimensional, or a
   second F4 pass seeded with the elimination basis) is part of the task.
3. **Block order + FGLM.** Compute the GB in a block order (A before B, or A after B —
   whichever is faster) and convert to degrevlex with FGLM when the ideal is
   zero-dimensional (bilinear crypto systems usually are). fast does exactly this for
   elimination orders (`--elim-drl`). Measure the block-order GB time vs the degrevlex
   time on the same inputs first; only build if the win is large.
4. **Block-triangular echelon.** Check per round whether the matrix splits into
   independent class blocks (union-find over columns sharing a row, as in the module
   component-parts split, but by monomial class). If yes, run the echelon per block.
   Measure the part counts first on n14-n22 at -v 2; build only if > 1 part in the big
   rounds.

## B. Reducer search

5. **Class-aware divisor masks.** Extend the divisor masks (and the rarest-variable
   buckets from pr-commutative) with the monomial class: a lead of class c can only
   divide a monomial of class >= c componentwise. Precompute per-bucket class masks and
   skip buckets whose class cannot divide the column. Measure on the big rounds.
6. **Degree-bounded lead lists.** In bilinear inputs most leads have degree <= 2 (in
   the block sense). Keep per-degree lead lists so the reducer search for a degree-2
   column only scans degree-<=2 leads. (Watch out: after the first rounds, leads of
   higher degree appear; the lists must grow, just bucketed.)
7. **Reducer choice by new-monomial count.** For the bilinear block, prefer the reducer
   that introduces the fewest new monomials (fast's `ReducerIndex::find_reducer_ties`
   trick for elimination orders) instead of the shortest/newest one. Measure on
   jac/syz-style and blin inputs.

## C. Pair selection

8. **Selection variants, measured.** Current: highest degree in A among minimal total
   degree. Alternatives to try one at a time in `select_spairs_by_minimal_degree`:
   (a) lowest degree in B among minimal degree, (b) highest A-degree among minimal
   lcm-degree (no total-degree filter), (c) sugar = A-degree only, (d) prefer pairs
   whose lcm introduces fewest new columns. Each variant must keep the output
   byte-identical (selection order changes intermediate matrices but not the final GB)
   and is kept only if >= 3% faster on the p3/p4/p5 set.
9. **Install Gebauer-Möller updates restricted to the block.** When a new element
   arrives, its pairs with the l-leads are the productive ones; check whether the chain
   criterion can be applied more aggressively for pairs whose lcm has class B^2.

## D. Termination and trailing zero rounds

10. **Cheaper `--hilbert-dim=auto`.** Pass 1 currently costs a full run. Make pass 1
    run with aggressive `-l 44`-style zero tests and the bilinear selection (fast but
    probabilistic trailing rounds) just to obtain D, then pass 2 runs exact with D.
    The final output still comes from the exact pass. Must stay byte-identical.
11. **Incremental standard-monomial count.** `hilbert_count` re-enumerates the
    staircase every round (DFS, each standard monomial once, divisor test per lead).
    Keep the standard monomials of the current lead ideal incrementally: when a new
    lead arrives, remove the monomials it divides (descendants only) instead of a full
    re-enumeration; keep the count and the by-degree histogram (the Hilbert function),
    which also enables stopping when the count is stable AND equals a sound lower
    bound. Profile `hilbert_count` share first on p5 n14.
12. **Exact zero-round detection.** Instead of only the probabilistic `-l 44` block
    test, detect a whole round whose matrix reduces to zero exactly but cheaply: if
    the number of to-be-reduced rows exceeds the number of known pivot columns by a
    large factor and the first exact reduced rows are zero, finish the round exactly
    (the LA already produces the new rows; the question is skipping the reduction of
    the rest only when sound — currently only probabilistic, keep it that way, but
    shrink the tested block: test the rows most likely to be nonzero, e.g. those
    whose lead column is newest).

## E. Linear algebra kernels and memory

13. **GF(16) nibble-packed dense accumulators.** fast packs two GF(16) coefficients per
    byte in the dense phase and has nibble SIMD kernels (`gf_nibble_simd`). Port the
    idea to `src/neogb/la_gf2_ext.c` dense rows for q=16 (halves memory bandwidth of
    the accumulator); keep q=256 as is. Measure on the gf16 inputs (blin n14-n22).
14. **Shoup/Barrett kernels for 31-bit primes in the ff echelon.** Check which
    multiplication `la_ff.c` uses for p near 2^31 and compare with fast's
    Field64Small/Field64Large Barrett kernels; port the faster one if there is a gap
    (the module work found the 31-bit prime path was a real gap there too).
15. **Lazy reducer rows (memory).** For rounds whose reducer rows dwarf the rows to be
    reduced, do not materialize the multiplied reducer rows (fast's `LazyReducers`):
    the symbolic preprocessing only lists their monomials and lead columns, rows are
    rebuilt on demand in blocks. This is the main lever for the 11-12 GB peaks on p5
    n14 and for making n16 fit in memory. Big change; do it behind an env switch,
    default off until measured.
16. **Phase-2 variants.** fast runs a parallel CAS phase 2 with a dense accumulator per
    remainder only when the serial sparsity criterion holds for < half the rows.
    Compare msolve's phase-2 variants on the big trailing matrices at t8 and pick the
    better default for bilinear-sized matrices.

## F. Data representation

17. **Input as a matrix.** For blin inputs (linear in A), parse each equation directly
    into a K x n coefficient matrix + constant/linear-in-B part, skipping the generic
    polynomial machinery; feed the F4 with the structured form. Low priority, but it
    also validates the block detection for A.1.
18. **Low-degree exponent packing.** With degrees <= 2 per variable in the early
    rounds, exponents fit in 2 bits; a packed representation could shrink the hash
    table entries and speed up comparisons/insertion. Risky and invasive (exp_t is
    uint16 everywhere); only as a measured experiment on the hash-insertion profile.

## G. Parallelism

19. **t8 efficiency profile on p5.** p5 n14 GF(16) took 246 s at t8; measure the t1 time
    and the per-phase t8 scaling (symbolic preprocessing vs LA vs convert) with `-v 2`.
    If the trailing huge matrices scale poorly, look at the phase-2 parallelization and
    the pair sort (already parallel from pr-commutative) on those rounds only.

## H. Visualizing F4 computations (observability + a possible user feature)

Goal: make an F4 run inspectable at a glance — where the time, memory and fill-in go,
and how the basis evolves. Two deliverables: (1) a machine-readable profile output in
msolve, (2) a standalone plotting script that turns it into SVG/HTML (no external
deps, Python stdlib only) so it works everywhere.

20. **`--prof FILE` (JSON lines, one per round).** In `src/neogb/f4.c` emit per round:
    round number, pairs selected/total, matrix rows/cols/lead columns, new elements,
    time split (select / symbolic preprocessing / convert / LA phase 1+2 / final
    reduce / output), peak RSS and current RSS (mallinfo2), hash table size and load,
    number of reducer rows and their total nnz, component/class parts if any, sugar
    degree range, zero-test blocks used. Data sources: the existing `-v 2` round table
    plus timers around the phases in the F4 driver; keep the overhead < 1% (buffered
    writes, sampled RSS).
21. **Plot script `scripts/plot_f4.py`.** Reads the JSONL and writes a single
    self-contained HTML/SVG: (a) timeline stacked bar per round with the phase split,
    (b) memory curve (RSS + hash table), (c) pairs selected vs total and new elements
    per round (log scale), (d) matrix density (nnz/rows/cols) per round, (e) lead
    monomial degree histogram per round (shows the staircase growing), (f) for module
    inputs, the per-component part sizes. Also a `--staircase` dump: the standard
    monomials by degree at the end (from the lead ideal) drawn as a Young-diagram-like
    degree histogram, and optionally the border of the staircase.
22. **Matrix snapshots.** Optional `--dump-matrix=round[,format]`: write one round's
    matrix as MatrixMarket (or a sparse text) so fill-in can be inspected in external
    tools; plus a built-in ASCII/PNG sparsity heatmap per round in the HTML report
    (downsampled to <= 512x512).
23. **Flamegraph/perf integration.** Document `perf record -g ./msolve ...` +
    `perf script` into the HTML report page (link, not embed) for kernel-level views;
    provide `scripts/flame.sh` that runs perf and produces an SVG flamegraph when
    `perf` is available, degrading gracefully.
24. **Pair-set evolution.** Log per round the pair set size by degree and the number
    removed by chain criterion vs by reduction; plot as stacked bars — this shows
    whether the bilinear selection is doing its job (few residual pairs) and where.
25. **Comparison mode.** `plot_f4.py --compare runA.jsonl runB.jsonl` overlays two
    runs (e.g. master vs `--bilinear-block -l 44`) per round: time delta per phase,
    matrix size delta, memory delta. This is the main benchmarking visual for the
    bilinear work above.

Acceptance for H: `make check` green with a small test that runs a tiny input with
`--prof` and validates the JSONL schema; the HTML renders from the p3 n14 profile;
overhead of `--prof` measured < 1% on p4 n18; outputs byte-identical with and
without `--prof`.

## Suggested subagent task split (max 2 implementation + 1 review)

- Task 1 (structure): A.1 + A.4 measurement, then B.5/B.6 if the profile justifies;
  C.8 selection variants. Files: `symbol.c`, `hash.c`, `convert.c`, `iofiles.c`.
- Task 2 (termination + LA): D.10 + D.11, E.13, E.14 on the gf16/p31bit inputs.
  Files: `f4.c`, `la_gf2_ext.c`, `la_ff.c`, `main.c`.
- Task 3 (big lever, separate branch): A.2 linear-in-A elimination experiment (measure
  first, build only on a measured win) or E.15 lazy reducer rows.
- Task 4 (observability): H.20-H.25, `--prof` + `scripts/plot_f4.py`, independent of
  the speed tasks (own files: new `prof.c`/`prof.h`, `scripts/plot_f4.py`, tests).
- Review agent last over the merged result.

## Results (branch bilinear-abc, clusters A-C, partial)

Reference: this branch's HEAD before changes (`~/nc-work/bil/ref_msolve`), t8 on cores
17-23, `-l 44 --bilinear-block=K`. Single runs, not medians of 3.

- Profile (p4 n14 GF(16), 12.6 s): linear algebra 70%, symbolic prep 14%, select 11%.
  The degree-6 rounds (6.3 s) reduce every row to zero. Of `select`, the pair
  choice (min degree, bilinear key, sort) takes under 0.01 s per round. The time is row
  generation (`multiplied_polys_to_matrix_rows`, 0.7 s for 36313 pairs), i.e. hash
  insertion, so no pair-selection change can win there. p3 n26 GF(p) (227 s, 23 GB)
  shows the same split (LA 84%, select 11%).
- C.8 weighted selection (select pairs minimizing wa*Adeg + wb*Bdeg over all pairs,
  ties by total degree; env prototype, output md5 identical to reference), p4 n14-16:
  reference 13.9 s / 1.57 GB; (1,2) 18.9 s / 2.13 GB; (1,3) 112 s / 18.5 GB;
  (2,3) 15.4 s / 1.73 GB; (0,1) timeout at 120 s. All dropped, code reverted.
  (Variant "lowest B-degree among minimal degree" is the current rule: the total is fixed.)
- Not done: A.1 class tags, A.4 block-triangular split, B.5-B.7, C.8(d), C.9. The profile
  says the remaining time is in the zero-reduction rounds (LA) and hash insertion, which
  these ideas do not touch; they were not measured.

### Results, second pass (linear algebra and zero rounds)

All outputs byte-identical to `~/nc-work/bil/ref_msolve` (md5 of `-o`). Medians of 3 interleaved
runs unless noted; `-l 44 --bilinear-block=K`; the machine was shared (load up to 28), so
single digits are noise.

| idea | outcome | numbers (before -> after) |
|---|---|---|
| GF(p) `-l 44`: 16x larger blocks of the probabilistic echelon (`NEOGB_PB_NBDIV`, default 16) | **kept** (7fea647a) | p4 n14 GF(p) t8 16.7 -> 13.2 s; t1 104-112 -> 52-71 s (one rep at t1 gave 52, two others 62-71); lag p4 n14 t8 30.8 -> 26.5 s; blin p3 n22 t8 40.7 -> 30.5 s; lag p3 n22 t1 99.6 -> 84.8-91.5 s (1 rep); p5 n14 GF(p) t8 (one run each) 308 -> 235 s, 11.95 -> 11.90 GB. Reason: a block costs zs dense reductions when it reduces to zero, plus one per new pivot, whatever its size. |
| widen zero rounds: after a round of the same degree without new elements take all pairs (`NEOGB_BWIDEN=1`) | **kept as opt-in** (4448e75e), README | p4 n14 GF(p) 13.0 -> 10.6 s, memory +21% (1.71 -> 2.08 GB); GF(16) 13.3 -> 11.1 s, +21% memory; lag p4 n14 25.7 -> 22.0 s, +28%; blin p3 n22 unchanged. Not the default because of the memory. |
| GF(16)/GF(256) zero-test blocks: 2/4/16/32/128/512 groups instead of 8 | dropped | 8 is the optimum (2: +18%, 4: +5%, 16: +2%, 32: +20%, 128: +120%, 512: +36%, noisy) |
| hierarchical zero test (super block of 4/16/64 blocks tested whole first, `NEOGB_ZT_SUPER`) | dropped | 13.8/15.0/13.3 s against 14.2 s, within noise (<3%) |
| E.13/E.14 kernel work | not done | no profiler: perf is missing, valgrind rejects the AVX512 build (`-march=native`); the zero rounds of GF(16) are no longer LA bound after widening (select+symbolic 2.7 s of 10.4 s) |
| E.15 lazy reducer rows (p3 n26 23 GB) | not done | too large for this pass |
| A.1/A.4/B.5-B.7 | not done | profile: reducer search/symbolic prep is 11-18% (p4 n14), hash insertion dominates select, below the 10% reducer-search trigger |

### Results, third pass (memory, widening default, profile)

Same rules as above; t8 on cores 17-23, `-l 44`, outputs byte-identical to the reference.

| idea | outcome | numbers (before -> after) |
|---|---|---|
| E.15 rows to be reduced kept as headers and made again in the probabilistic echelon (GF(p), `NEOGB_LAZY_TBR`, default when the terms of these rows are >= 2^30) | **kept** (91d0de61) | p3 n26 p65521 (1 run each): 198 s / 23.3 GB -> 162 s / 16.2 GB (-30% memory, -18% time: less paging/allocation). p3 n22 (median of 3, forced at 100000 terms): 28.8 s / 5.95 GB -> 30.8 s / 4.75 GB (+7% time), so below 2^30 it stays off. p5 n14 p65521 (1 run each): 204 s / 11.95 GB -> 200 s / 8.86 GB with `NEOGB_LAZY_TBR=268435456` (opt-in, the 2^30 default does not engage there); p4 n14 forced: 13.0 s / 1.71 GB -> 13.4 s / 1.51 GB. The cost is the second pass over the hash table (about 17 ns per term). Reducer rows are not lazy (about a third of the matrix memory; next lever). Test: `diff_bilinear.sh` with `NEOGB_LAZY_TBR=1` at t1 and t4. |
| BWIDEN default auto: widen if the pairs' polynomials have <= `NEOGB_BWIDEN_NNZ` (2^28) terms | **kept** (f6b073bc) | p4 n14 p65521 12.8 -> 10.5 s, 1.71 -> 2.08 GB; GF(16) 13.2 -> 10.7 s, 1.57 -> 1.91 GB; lag p4 n14 24.8 -> 21.3 s, 1.55 -> 1.98 GB; p3 n22 and p5 n14 GF(16) are above the limit, unchanged (28.3 -> 28.1 s; 275 -> 282 s, 11.04 -> 11.07 GB, 1 run). The added memory is bounded by the limit (about 1 GB of column indices at most). |
| E.13/E.14 kernel work with gprof | not done | `-pg -fno-inline-functions --disable-shared` build works, but the TU `gb.c` includes all sources and the static kernels have no symbols, so gprof names the samples after the preceding symbol (`store_matrix_in_trace_cache` for the GF(16) lane reductions). Readable: GF(16) t1 (39 s): reduction of single dense rows by sparse pivots `reduce_dense_row_by_pivots_gf2x` 29% (scalar gather/scatter with table lookups, 10005 calls), the lane/zero-test reductions about 37%, `insert_multiplied_poly_in_hash_table_columns` 19%; GF(p) t1 (29 s after the block change): hash insertion about 28%. No kernel was changed. |

### Results, fourth pass (kernels, zero rounds, output; branch bilinear-opt2)

`-l 44 --bilinear-block=p`, t1 on core 4, t8 on cores 4-11, medians of 3 interleaved runs unless noted, outputs byte-identical (md5) to the reference 3f3e3a70. No profiler is available (no perf); measured with temporary rdtsc timers.

| idea | outcome | numbers (before -> after) |
|---|---|---|
| prefetch the hash slots of the multiplied terms of a row in chunks of 16 (port of b67adc89 of modules-mem2) | **kept** (26f3ae2c) | t1 p4 n14 GF(p) 27.7 -> 26.8 s, GF(16) 25.9 -> 24.5 s; t8 neutral |
| GF(16)/GF(256): zero test on growing ranges of row blocks (doubling on zero, halving on failure, threads take ranges from a shared counter); semi-reduction in the final step | **kept** (1077faa1) | p4 n14 GF(16) t1 38.8 -> 22-24 s (the degree-6 zero round was 14.4 s of zero tests per 512-row block) |
| format large bases over prime fields with several threads (double-buffered waves of chunks, `MSOLVE_OUT_CHUNK`) | **kept** (2f350a06), test `diff_parallel-output.sh` | output of p4 n14 GF(16) t8 1.19 -> 0.30 s |
| GF(p): interreduce the dense pivots on packed rows (only pivot-free columns plus the later pivot columns, column tiles of 512); the first final reduction uses only the known pivots | **kept** (eee818b7) | t1 p4 n14 GF(p) 30.6 -> 27.8 s; t8 blin p4 n14 8.69 -> 8.57 s, lag p4 n14 17.4 -> 16.8 s |
| GF(16)/GF(256): dense copies of the dense new pivots (len >= 64 and >= 1/4 of the remaining columns), reduction by `gf2x_mul_region` | **kept** (13b7616d) | t8 p4 n14 6.69 -> 6.03 s, lag p4 n14 15.7 -> 11.2 s, p3 n22 25.4 -> 18.8 s; t1 23.8 -> 20.1 s. Thresholds 1/8 and 1/32: same |
| GF(16)/GF(256): zero test also on small matrices after a round without new elements (`zt_prev_zero`) | **kept** (0ced43c8), test in `diff_bilinear.sh` | t8 p5 n14 GF(16) 128.8 -> 115.6 s (1 run), p4 n16 28.3 -> 26.9 s, p3 n22 18.8 -> 18.6 s; **loss** lag p4 n14 GF(16) 11.16 -> 11.64 s (+4%) |
| GF(p) `-l 44`: apply the new pivots found so far to the combinations in the lanes | **kept** (b691d882) | t8 p4 n16 32.5 -> 28.4 s, lag p4 n14 17.7 -> 17.0 s; t1 p4 n14 26.3 -> 24.2 s |
| GF(p) `-l 2`: the same in the exact echelon, only with a bilinear block | **kept** (503dd335) | t8 lag p4 n14 63.5 -> 47.9 s, blin p4 n14 38.8 -> 38.3 s; ungated kat14-31 10.5 -> 10.8 s (+2.6%), eco15-31 62.0 -> 60.9 s, so plain systems keep the old path |
| zero-test minimum of 512 / 2048 rows for all rounds | dropped | p4 n14 GF(16) +7%, lag +14% at 512 |
| `LA_NRP` 2/8/16, tiles 256/1024, interreduction block 32-256 | dropped | within noise, kept 4 / 512 / 64 |
| GF(p) semi-reduction of the probabilistic remainders | dropped | no change of the remainder time |
| GF(p) zero rounds on growing ranges as for GF(16) | not done | estimated 3-4% t1, 2% t8 (setup `reducer_rows_to_block` 0.3-0.5 s serial per round dominates) |

Overall, reference 3f3e3a70 -> 503dd335 (medians of 3; p5 one run each, t8):

| input | t1 | t8 |
|---|---|---|
| blin p4 n14 GF(p) | 29.6 -> 23.9 s | 9.47 -> 7.80 s |
| blin p4 n14 GF(16) | 43.0 -> 22.7 s | 9.89 -> 5.96 s |
| lag p4 n14 GF(p) | 61.1 -> 47.8 s | 18.8 -> 16.4 s |
| lag p4 n14 GF(16) | 90.2 -> 41.5 s | 19.5 -> 11.4 s |
| blin p5 n14 GF(16) | | 246.4 -> 117.5 s, 11.07 -> 11.00 GB |
| blin p5 n14 GF(p) | | 182.1 -> 143.0 s, 11.99 -> 11.98 GB |

Memory is unchanged (within 0.3%).

### Results, fifth pass (structure, GF(256); branch bilinear-opt3)

`-l 44 --bilinear-block=p`, t1 on core 4, t8 on cores 4-11, medians of 3 interleaved runs unless noted, outputs byte-identical (md5) to pr-bilinear 1524dc49 on every input and field (GF(p) p65521 and 2^31-1, GF(16), GF(256); the GF(256) p4/p5 and the 31 bit inputs were made with `mkgf.py` into `bil/pk/`).

Structure found (round profiles with temporary timers; p3 n22 GF(256) t8, 20.6 s):

- The time is in two kinds of rounds: the round with 34406 pairs and 1259 new elements spent 4.99 s in the sparse reduction of the 34406 rows (phase 1 of the ABCD path) plus 0.89 s in the dense echelon of D. The final zero round (148896 rows) cost 3.1 s of linear algebra and 3.5 s of making the rows (hashing the multiplied terms).
- The rows are multiples of few terms: in the zero round of p4 n14 GF(256), 263 million products of a basis term by a degree-1 multiplier hit only 137916 distinct (term, variable) pairs over 7786 distinct terms (clustered in 186 blocks of 64 term indices). Degree-1 multipliers carry about 90% of all terms. This is the multiplier (Kronecker-like) structure: the same products recur in every row and every round.
- Symbolic preprocessing: making the rows is almost all of it (0.35 of 0.36 s in a typical round); the reducer search is negligible.
- Gebauer-Möller already gives a minimal set of pairs here: 0 of 65926 pairs of the p4 n14 zero round can be removed by the longer-chain criterion.
- In the rounds with new elements most of the 64 random combinations of a block reduce to zero, the few that do not span the new pivots. Reducing the combinations instead of the rows works also outside the zero rounds.

| idea | outcome | numbers (before -> after) |
|---|---|---|
| GF(16)/GF(256) `-l 44`: reduce 64 random combinations of a block of rows by the known pivots, reduce the nonzero ones dense on D against the new pivots (CAS insert), done after 17 / 9 zero lanes (`2^-64`), `NEOGB_GF2X_PB=0` off | **kept** (4cb8d916), test in `diff_bilinear.sh` | t8 blin p3 n22 GF(16) 19.17 -> 13.04 s, GF(256) 20.50 -> 13.77 s; lag p3 n22 3.92 -> 3.32 / 3.95 -> 3.62 s; blin p4 n14 6.28 -> 5.35 / 6.71 -> 5.61 s; lag p4 n14 11.39 -> 9.93 / 12.38 -> 10.70 s; blin p4 n16 27.14 -> 24.91 / 29.49 -> 26.89 s; lag p4 n16 56.85 -> 48.21 / 60.70 -> 52.02 s; memory unchanged |
| blocks of gpb = clamp(rows/(2 threads 64), 1, 8) groups of 64 rows vs fixed 8/2/1 | adaptive kept | lag p4 n14 GF(256) 11.48 -> 10.8 s |
| first range of 4 blocks vs 1 or all | 4 kept | lag -3% |
| `NEOGB_ZT_MIN_ROWS` 1024 / 256 with the new path | dropped | p3 n22 GF(16) 13.28 -> 14.31 / 14.93 s |
| rescue of failed zero tests by the sparse path | dropped | 0 of 8 rescues succeeded (lag p4 n16 GF(16), blin p4 n16 GF(256), lag p3 n22 GF(16)) |
| collect the new columns of the symbolic preprocessing with several threads (CAS mark, per thread lists) from 2^24 terms | **kept** (6a3a1064) | t8 p3 n22 GF(p) 19.79 -> 18.00 s, blin p4 n14 GF(256) 5.49 -> 5.23 s; threshold 2^20 made kat14-31 t8 +2.5%, 2^24 neutral (10.18 / 10.19 s); kat13 t1, noon8 t8 neutral |
| table of the products of the basis terms by a variable (`bht->mvt`, blocks of 64 terms, atomic fill, `NEOGB_MVT=0` off) | **kept** (1e78cf37) | t8 blin p4 n14 GF(256) 5.30 -> 4.82 s, GF(p) 7.52 -> 6.99 s; t1 GF(16) 17.21 -> 15.41 s; noon8-31 2.17 -> 2.04 s; kat13 t1, kat14 t8 neutral; memory unchanged |
| drop the row cache `md->rc` while the mvt table is on, with several threads | **kept** (cb98c799), test `NEOGB_MVT=0/1` in `diff_bilinear.sh` | t8 blin p4 n14 GF(p) 7.11 s / 2.07 GB -> 6.60 s / 1.80 GB; lag p4 n14 GF(256) 9.21 s / 2.20 GB -> 8.28 s / 1.69 GB; t4 blin GF(p) 8.56 -> 8.30 s, lag GF(256) 11.9 -> 11.1 s; eco13-31 1.75 -> 1.59 s; kat14-31 t8 10.24 -> 10.33 s; grobx corpus (griffin, anemoi, biomdcl-147, biomd-200, mqod-18x36, minrank t1) within 1%; katsura-15 t8 67.9 -> 64.9 s, chandra-16 262 -> 265 s, mq-13 8.85 -> 8.70 s (1 run each) |
| the same with one thread | dropped | the kept rows win at t1: lag p4 n14 GF(p) 42 -> 48 s (+14%), blin p4 n14 GF(p) 21.4 -> 23.5 s, lag GF(256) 30.4 -> 33.3 s, blin GF(16) 14.0 -> 15.1 s, for 15-30% less memory |
| 3-stage prefetch pipeline in the find stage of the row making | dropped | 5.22 vs 5.27 s, 7.64 vs 7.56 s |
| removal of pairs by the longer-chain criterion | not done | 0 of 65926 pairs removable |
| GF(p) `-l 44`: dynamic ranges of 64 lanes as for GF(2^k) | not done | GF(p) uses 32 lanes (p65521) / 16 (31 bit) and static blocks; the gap to GF(2^k) remains the main lever |

Overall, pr-bilinear 1524dc49 -> cb98c799 (medians of 3 interleaved runs; p5 n14 and p3 n26 one run each; all md5 identical):

| input | GF(p) 65521 | GF(p) 2^31-1 | GF(16) | GF(256) |
|---|---|---|---|---|
| blin p4 n14 t1 | 25.67 -> 23.17 s, 2.01 GB = | | 21.09 -> 14.90 s, 1.88 GB = | 22.34 -> 15.71 s, 1.99 GB = |
| lag p4 n14 t1 | 47.87 -> 44.32 s, 1.81 GB = | | 39.86 -> 29.21 s, 2.00 GB = | 42.47 -> 30.75 s, 2.12 GB = |
| blin p4 n14 t8 | 8.09 -> 6.67 s, 2.07 -> 1.80 GB | 9.99 -> 8.50 s, 2.08 -> 1.84 GB | 6.07 -> 4.02 s, 1.91 -> 1.65 GB | 6.61 -> 4.30 s, 2.03 -> 1.76 GB |
| lag p4 n14 t8 | 16.48 -> 14.35 s, 1.98 -> 1.64 GB | 20.44 -> 19.14 s, 2.05 -> 1.72 GB | 11.49 -> 8.16 s, 2.08 -> 1.58 GB | 12.33 -> 8.56 s, 2.20 -> 1.70 GB |
| blin p4 n16 t8 | 27.67 -> 23.51 s, 5.15 -> 4.62 GB | | 27.39 -> 20.51 s, 4.68 -> 4.15 GB | 29.32 -> 22.75 s, 4.97 -> 4.40 GB |
| lag p4 n16 t8 | 59.36 -> 52.30 s, 4.17 -> 4.03 GB | | 56.27 -> 38.94 s, 4.15 -> 3.58 GB | 60.77 -> 41.80 s, 4.36 -> 3.79 GB |
| blin p3 n22 t8 | 19.40 -> 16.17 s, 5.96 -> 5.69 GB | | 19.06 -> 9.67 s, 5.62 -> 5.08 GB | 20.29 -> 10.34 s, 5.97 -> 5.39 GB |
| lag p3 n22 t8 | 9.93 -> 9.16 s, 0.77 -> 0.72 GB | | 3.67 -> 3.00 s, 0.43 -> 0.36 GB | 3.91 -> 3.16 s, 0.47 -> 0.39 GB |
| blin p5 n14 t8 | 142.1 -> 119.7 s, 11.98 -> 11.44 GB | | 112.2 -> 76.2 s, 11.03 -> 10.41 GB | 123.7 -> 81.5 s, 11.66 -> 10.97 GB |
| blin p3 n26 t8 | 98.5 -> 82.7 s, 16.01 -> 15.75 GB | | | |
| lag p3 n26 t8 | 38.8 -> 37.9 s, 1.79 -> 1.50 GB | | | |

Non-bilinear (`-l 2`): kat13-31 t1 5.39 -> 5.34 s, kat14-31 t8 10.33 -> 10.25 s, eco13-31 t8 1.72 -> 1.69 s, noon8-31 t8 2.12 -> 2.06 s, cyclic-9 p65521 t8 8.86 -> 8.01 s, 1.34 -> 0.80 GB. `make check`: 139 of 139 pass.

### Results, sixth pass (GF(p) zero test on growing ranges; branch bilinear-opt4)

`-l 44 --bilinear-block=p`, t1 on core 4, t8 on cores 4-11 (16 / 16-23 for the first measurements), outputs byte-identical (md5) to pr-bilinear a87223ab on all GF(p) inputs of `bil/` (n14-n26) and `bil/pk/` that finish in 400 s (p3/p4 n14/n16, p5 n14; lag p5 n14 and all p5 n16 time out in both), for p65521 (16 bit, `la_ff_16.c`), 2^31-1 (`la_ff_32.c`, borrow by comparison) and 1073741789 (30 bit, `la_ff_32.c` with entries in [0,2p); made with `sed` from the p65521 inputs into `~/nc-work/bilopt4/p30/`).

Profile before (t1, blin p4 n14 p65521, temporary timers): the round with 1754 new elements spent 4.6 s in the blocks: 55 reductions of 32 combinations by the 16709 known pivots (3.2 s) and making the combinations of 2339 rows per reduction (1.1 s); 1760 lanes for 1754 pivots, so the lanes were already used well there. The zero round (65413 rows) used 18 single combinations (1.5 s), since the rows are too sparse for the lanes. At t8 the rounds with fewer than 256 rows used one single combination per row (135, 84, 154 rows: 1.1 s wall together). A 16-lane reduction costs about two single ones, a 32-lane one about 1.6.

| idea | outcome | numbers (before -> after) |
|---|---|---|
| GF(p) `-l 44`: ranges of blocks (up to 64 rows, one block per thread for small matrices), first range 4 blocks, doubling; 32 (p < 2^16) / 16 combinations per reduction, nonzero multipliers uniform in [1,p-1] from a xorshift seeded by the run; done after z zero combinations, (p-1)^z >= 2^64 (z = 5 for 65521, 3 for 31 bit); no single combinations; `NEOGB_FF_PB=0` off | **kept** (118b92d8), test in `diff_bilinear.sh` | see the tables below |
| after a round without new elements one range per thread (`st->zt_prev_zero`, now also set by the GF(p) echelon) | kept | t8 blin p4 n14 p31 zero round 1.68 -> 0.40 s; without it the ranges lose at t8 (8.85 / 7.24 s vs 8.41 s before) |
| the even split by rows | replaced | rows are sorted by lead and their lengths differ a lot: blin p3 n26 zero round (352674 rows) 4.4 s to 25 s per thread, 25.2 -> 34.6 s; split by terms: 80.3 s overall vs 84.8 s |
| halving a range after many new pivots (as GF(2^k)) | dropped | t1 p31 38.3 vs 37.4 s; t8 within noise |
| split a range in halves when all combinations of a reduction gave new pivots and its rows have more than 1/32 of the terms of the known pivots (the halves keep the zero count) | kept | t1 blin p4 n14 p31 40.2 (even split, no splitting) -> 28.3-30.3 s (factor 4..2^17 all within 30.3 s; 2: 34.6, 4: 32.4); t8 neutral |
| first range 16 blocks, blocks of 256 rows, two ranges per thread after a zero round | dropped | within noise (t8 5.72-5.85 s p65521, 7.23-7.69 s p31) |
| rows kept as headers (`NEOGB_LAZY_TBR`): made while the combinations are formed and freed at once | kept | blin p3 n26 t8 89.8 s / 11.6 GB (rows of a range made at once: 92.2 s / 19.1 GB; before 85.5 s / 15.6 GB) |

Medians of 3 interleaved runs (before = pr-bilinear a87223ab binary, after = 118b92d8):

| input | t1 | t8 |
|---|---|---|
| blin p4 n14 p65521 | 21.89 -> 19.80 s (-10%) | 6.63 -> 5.77 s (-13%) |
| blin p4 n14 p 1073741789 | 32.62 -> 27.86 s (-15%) | 8.50 -> 7.32 s (-14%) |
| blin p4 n14 p 2^31-1 | 32.26 -> 29.21 s (-9%) | 8.49 -> 7.31 s (-14%) |
| lag p4 n14 p65521 | 41.35 -> 37.65 s (-9%) | 14.75 -> 11.99 s (-19%) |
| lag p4 n14 p 1073741789 | 66.88 -> 57.59 s (-14%) | 18.90 -> 15.91 s (-16%) |
| lag p4 n14 p 2^31-1 | 69.80 -> 58.96 s (-16%) | 18.97 -> 16.02 s (-16%) |

Memory of these unchanged (within 1%). One run each, t8:

| input | before | after |
|---|---|---|
| blin p4 n16 p65521 | 24.07 s, 4.39 GB | 22.37 s, 4.40 GB |
| blin p4 n16 2^31-1 | 32.60 s, 4.43 GB | 30.00 s, 4.43 GB |
| lag p4 n16 p65521 | 53.27 s, 3.58 GB | 41.89 s, 3.58 GB |
| blin p3 n22 p65521 | 16.28 s, 5.43 GB | 15.02 s, 5.43 GB |
| lag p3 n22 p65521 | 9.38 s, 0.68 GB | 5.39 s, 0.81 GB |
| blin p3 n26 p65521 | 86.94 s, 14.83 GB | 81.26 s, 11.07 GB |
| lag p3 n26 p65521 | 39.28 s, 1.39 GB | 15.94 s, 1.61 GB |
| blin p5 n14 p65521 | 120.55 s, 10.91 GB | 110.21 s, 10.91 GB |
| blin p5 n14 2^31-1 | 166.17 s, 10.67 GB | 151.83 s, 10.64 GB |

The lag p3 n22/n26 peaks grow by 0.13 / 0.22 GB. Analysis (t8, medians; old = pr-bilinear, C = 118b92d8): at t1 the peaks are equal (647 MB for old, new and `NEOGB_FF_PB=0`, while the time drops from 80.7 to 17.0 s), so the growth comes from the threads. In lag p3 n22 it starts in the round with 14537 rows, 122010 columns and 74482 D columns, which gives 3263 new elements. After it the live heap is the same in both (mallinfo2: 62 MB in use), but the arenas keep more freed memory (440 vs 323 MB free) and less is mapped (43 vs 169 MB). glibc raises its mapping threshold after each mapped block is freed; C made up to 32 remainder rows of ncr entries (149 KB, above the 128 KB threshold) per reduction in every thread. With `glibc.malloc.mmap_threshold=131072` old and C both peak at 600 MB, so the growth is retention, not live data. 7834cac3 keeps the remainders in the lanes (no rows are allocated): lag p3 n22 828 -> 802 MB, 5.35 -> 5.14 s (5 runs); lag p3 n26 1639 -> 1548 MB, 15.70 -> 15.30 s; blin p4 n14 p65521 t8 5.61 -> 5.60 s, t1 19.69 -> 19.98 s (noise); the other p4 n14 inputs and blin p3 n26 (82.5 -> 80.9 s, 11.36 -> 11.33 GB) unchanged; md5 identical, `make check` 139/139. What remains (old 637 / 1383 MB, with a spread of up to 1505 MB) is mostly the lane buffers: nthrds x ncols x 64 B, 62 MB in the round above, where the old code reduced single combinations (rows too sparse for its batch condition). The smallest lead column of the rows is 0 in every matrix, so the buffers cannot start later. Mapping these buffers directly (mmap) gave no memory gain (760 MB) and cost 7% (5.48 s), so it was dropped. The remaining increase is the price of the lanes, which make the round fast.

GF(16) / GF(256) (code path untouched), t8 medians: blin p4 n14 GF(16) 4.20 -> 4.15 s (5 runs), GF(256) 4.33 -> 4.40 s; lag p4 n14 GF(16) 8.07 -> 8.20 s, GF(256) 8.42 -> 8.79 s (5 runs; with `-v 2` the phases are equal, 7.97 / 8.01 and 7.97 / 8.14 s computation, `-v 1` overall 8.45-8.61 vs 8.31-8.89 s: layout noise).

Non-bilinear, t8, medians of 3: kat14-31 `-l 2` 10.51 -> 10.15 s, `-l 44` 17.06 -> 17.46 s (spread 16.6-18.1); cyc9-16 (p65521) `-l 2` 8.06 -> 8.06 s, `-l 44` 5.48 -> 5.41 s; katsura-15 (kat15-31) `-l 2` 62.1 -> 62.3 s (1 run), `-l 44` 108.3 -> 109.6 s (3 runs); kat14-31 t1 `-l 44` 40.30 -> 40.48 s.

Error bound (README "Error probability of `-l 44` over GF(p)", `msolve -h`, `LA_FF(pb_zero_lanes)`): per range at most (p-1)^-z <= 2^-64 (65521: < 2^-79, 31 bit: < 2^-92); `NEOGB_FF_PB=0` (and `-l 46` with one thread) keeps the blocks with at most about 2^-30 per block (zs = 2 zero combinations above 2^16 with multipliers below 2^15: (2^15-1)^-2; the old comment said 2^-31). A computation: the bound per range (block) times the ranges (blocks) tested.

`make check`: 139 of 139 pass (`diff_bilinear.sh` runs the GF(p) n10 inputs at 16, 30 and 31 bit primes with `NEOGB_FF_PB=0/1`, t1/t8, and `NEOGB_LAZY_TBR=1`; temporary counters showed ranges, the even split, the splitting and the lazy rows all taken there). The build with `--disable-openmp` works and gives the same output at t1 and t4.
