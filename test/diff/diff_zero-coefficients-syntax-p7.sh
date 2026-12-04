#!/usr/bin/env bash

# terms whose coefficients are zero modulo the characteristic are left out
# of the input, but they are checked as the other terms: each of these
# inputs over GF(7) has a malformed term with such a coefficient, and
# msolve has to stop with an error (with "21*y^-2", the term "21*y^" was
# left out and "-2" read as a constant term)

file=zero-coefficients-syntax-p7

source test/diff/diff_source.sh

code=1
for term in "7*w" "21*y^-2" "14*x*x" "7*2*y"; do
    printf "x,y\n7\nx^2+%s,\ny^2-1\n" "$term" > test/diff/$file.ms
    $(pwd)/msolve -f test/diff/$file.ms -o test/diff/$file.res \
          -g 2 -t 1 > /dev/null 2>&1
    if [ $? -eq 0 ]; then
        rm -f test/diff/$file.ms test/diff/$file.res
        print_exit $code
    fi
    code=$((code + 1))
done
rm -f test/diff/$file.ms test/diff/$file.res

normal_exit
