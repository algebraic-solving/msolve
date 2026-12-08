#!/usr/bin/env bash

file=kat8-qq-trapped-L

source test/diff/diff_source.sh

# kat8-qq-truncate with the constant term -1 of its linear equation
# replaced by 3 + P, P the product of the first 14 primes drawn with
# --random-seed 7: modulo these primes the input is kat8-qq-truncate with
# 3 as constant term, so that the matrix lifted by -L 1 from them is
# wrong. When the lifting completes, a prime that is not one of them
# checks the lifted matrix, -L is given up, and the lifting terminates
# (it did not before). The constant is not -1: modulo these primes the
# input would then be kat8-qq-truncate, whose trace fails modulo the other
# primes, so that -L would be given up because these are seen as bad (see
# kat8-qq-trapped-1st-prime), and not by the check of the lifted matrix.
# The seed is fixed since the trap depends on the primes (those of rand()
# of the GNU C library); the output does not depend on them.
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
