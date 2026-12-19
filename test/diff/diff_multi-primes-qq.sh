#!/usr/bin/env bash

# The traces, of F4 and of the signature-based F4, are applied at eight
# primes at once where this pays off, which the small inputs of the tests
# never reach. With NEOGB_MULTI_FORCE set they are applied this way
# wherever possible, by both liftings (--gb-lifting 1 and 2), the Groebner
# bases over Q must be the same. NEOGB_MULTI_DENSE set to 0 or 1 makes the
# passes eliminate the rows of each round one after the other or by the
# dense elimination with the pivots known from the trace (multi_dense.c);
# unset, the trial passes time both ways and the passes take the faster
# one for each round (row by row without AVX2). With two threads, the
# passes of a batch run at the same time.

source test/diff/diff_source.sh

for dense in 0 1 auto; do
    if [ $dense = auto ]; then
        unset NEOGB_MULTI_DENSE
    else
        export NEOGB_MULTI_DENSE=$dense
    fi
for thr in 1 2; do
for gbl in 1 2; do
for sig in -1 2; do
    for file in kat7-qq cyclic5-qq henrion5-qq bug-2nd-prime-bad; do
        NEOGB_MULTI_FORCE=1 $(pwd)/msolve -f input_files/$file.ms \
              -o test/diff/$file.mp.res \
              --random-seed $seed \
              --signature-f4 $sig \
              --gb-lifting $gbl \
              -g 2 -t $thr
        if [ $? -gt 0 ]; then
            rm -f test/diff/$file.mp.res
            print_exit 1
        fi
        diff test/diff/$file.mp.res output_files/$file.g2.res
        if [ $? -gt 0 ]; then
            rm -f test/diff/$file.mp.res
            print_exit 2
        fi
        rm test/diff/$file.mp.res
    done
done
done
done
done

normal_exit
