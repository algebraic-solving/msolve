#!/usr/bin/env bash

# Groebner basis over QQ (-g 2) of Cyclic 7, truncated to its first 100
# elements (-N 100), with primes of 31 and 52 bits (option
# --gb-prime-bits): the output does not depend on the size of the primes.
# With both sizes, some coefficients are reconstructed by LLL, and some
# attempts of LLL find no candidate. Without AVX-512 IFMA the default is
# 31 bits, so that the primes of 52 bits are only tested here.

file=cyclic7-qq-truncate

source test/diff/diff_source.sh

run_prime_bits() {
    local ex=$1
    shift
    $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.pb$ex.res \
          --random-seed $seed \
          -g 2 -N 100 "$@"
    if [ $? -gt 0 ]; then
        print_exit $ex
    fi

    diff test/diff/$file.pb$ex.res output_files/$file.res
    if [ $? -gt 0 ]; then
        print_exit $((ex + 1))
    fi

    rm test/diff/$file.pb$ex.res
}

run_prime_bits 1 --gb-prime-bits 31 -t 1
run_prime_bits 3 --gb-prime-bits 31 -t 2
run_prime_bits 5 --gb-prime-bits 52 -t 1
run_prime_bits 7 --gb-prime-bits 52 -t 2

normal_exit
