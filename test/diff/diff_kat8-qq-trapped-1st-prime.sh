#!/usr/bin/env bash

file=kat8-qq-trapped-1st-prime

source test/diff/diff_source.sh

# kat8-qq-trapped-L with its linear equation multiplied by 3 and the
# constant term -3 + P, P the product of the first 14 primes drawn with
# --random-seed 7: modulo these primes the input is kat8-qq-truncate, whose
# trace fails modulo the other primes, so that these are seen as bad when
# the first prime is one of them. The constant -3 is not a coefficient of
# the input, so that this first prime is not rejected by
# coefficients_collide_ui(). The matrix lifted by -L 1 from these primes
# is the one of kat8-qq-truncate, and the images computed from it agreed
# with the trace: with one thread the real solutions of kat8-qq-truncate
# were returned. Now -L is given up when a bad prime is seen, and the
# computation restarts with another first prime. The input has no real
# solution. The seed is fixed since the trap depends on the primes (those
# of rand() of the GNU C library); the output does not depend on them.
code=1
for t in 1 2; do
    $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.res \
          -P 0 -L 1 --random-seed 7 -t $t
    if [ $? -gt 0 ]; then
        rm -f test/diff/$file.res
        print_exit $code
    fi

    diff test/diff/$file.res output_files/$file.res
    if [ $? -gt 0 ]; then
        rm -f test/diff/$file.res
        print_exit $((code + 1))
    fi
    rm -f test/diff/$file.res
    code=$((code + 2))
done

normal_exit
