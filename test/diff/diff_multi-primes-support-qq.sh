#!/usr/bin/env bash

# A pass applying the trace at eight primes at once compares the supports
# of the new elements with those stored in the trace, which come from a
# single prime, the first one at which the trace is applied. Modulo that
# prime a coefficient of z^2 vanishes in an element of the trace of these
# inputs (on glibc, with --random-seed 1): 1177234424 - 21 for the lifting
# --gb-lifting 1, whose first prime is then 1177234403, and 1230182320 -
# 21 for --gb-lifting 2 with primes of 31 bits, whose first prime is then
# 1230182299. The other primes have a term outside of the stored support
# although they are good. The passes took them for bad primes and the
# lifting never ended; such primes are now applied alone. On other C
# libraries the walk of the primes differs and the test runs as an
# ordinary one. The rounds of the passes are eliminated row by row, by the
# dense elimination with the known pivots and the faster way for each
# round (NEOGB_MULTI_DENSE set to 0, 1 and unset).

source test/diff/diff_source.sh

code=1
for dense in 0 1 auto; do
    if [ $dense = auto ]; then
        unset NEOGB_MULTI_DENSE
    else
        export NEOGB_MULTI_DENSE=$dense
    fi
for gbl in 1 2; do
    if [ $gbl -eq 1 ]; then
        file=multi-primes-support-qq
        opts="--gb-lifting 1"
    else
        file=multi-primes-support2-qq
        opts="--gb-lifting 2 --gb-prime-bits 31"
    fi
    for sig in 0 -1; do
        for t in 1 2; do
            NEOGB_MULTI_FORCE=1 $(pwd)/msolve -f input_files/$file.ms \
                  -o test/diff/$file.res \
                  --random-seed 1 \
                  --signature-f4 $sig \
                  $opts -g 2 -t $t
            if [ $? -gt 0 ]; then
                rm -f test/diff/$file.res
                print_exit $code
            fi
            diff test/diff/$file.res output_files/$file.res
            if [ $? -gt 0 ]; then
                rm -f test/diff/$file.res
                print_exit $((code + 1))
            fi
            rm test/diff/$file.res
            code=$((code + 2))
        done
    done
done
done

normal_exit
