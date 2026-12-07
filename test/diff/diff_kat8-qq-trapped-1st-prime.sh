#!/usr/bin/env bash

file=kat8-qq-trapped-1st-prime

source test/diff/diff_source.sh

# kat8-qq-trapped-L with its linear equation multiplied by 3 and the
# constant term -3 + P, P the product of the first 14 primes drawn with
# --random-seed 7: modulo these primes the input is kat8-qq-truncate. When
# the first prime is one of them, the trace learned from it fails modulo
# the other primes, which are seen as bad, while the primes of P agree
# with it. The constant -3 is not a coefficient of the input, so that this
# first prime is not rejected by coefficients_collide_ui().
# Without -L, the bad primes end up outnumbering the good ones and the
# computation restarts with another first prime. With -L 1, the matrix
# lifted from the primes of P gave images which agreed with the trace, so
# that no bad prime was seen any more and, with one thread, the
# parametrization of kat8-qq-truncate was returned. Now -L is given up as
# soon as a prime which ran F4 is bad, and the computation restarts as
# without -L. The reference output is computed with -L 0. The seed is fixed
# since the trap depends on the primes (those of rand() of the GNU C
# library); the output does not depend on them.
code=1
for L in 0 1; do
    for t in 1 2; do
        $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.$code.res \
              -P 2 -L $L --random-seed 7 -t $t
        if [ $? -gt 0 ]; then
            print_exit $code
        fi

        diff test/diff/$file.$code.res output_files/$file.P2.res
        if [ $? -gt 0 ]; then
            print_exit $((code + 1))
        fi
        rm -f test/diff/$file.$code.res
        code=$((code + 2))
    done
    code=81
done

normal_exit
