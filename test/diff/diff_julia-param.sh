#!/usr/bin/env bash

source test/diff/diff_source.sh

# msolve_julia should return the parametrization printed by msolve -P 2; the
# program julia_param prints it in the same format, up to white space

# msolve_julia does not compute normal forms for nongeneric staircases, hence
# -d 0: with another value, msolve may choose another linear form
check_julia_param() {
    local file=$1
    local excode=$2

    $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.cli.res \
          --random-seed $seed -P 2 -d 0
    if [ $? -gt 0 ]; then
        print_exit $excode
    fi

    $(pwd)/julia_param input_files/$file.ms $seed > test/diff/$file.julia.res
    if [ $? -gt 0 ]; then
        print_exit $(($excode+1))
    fi

    diff <(tr -d ' \n' < test/diff/$file.cli.res) \
         <(tr -d ' \n' < test/diff/$file.julia.res)
    if [ $? -gt 0 ]; then
        print_exit $(($excode+2))
    fi

    rm test/diff/$file.cli.res test/diff/$file.julia.res
}

# characteristics for which msolve_julia computes no parametrization
check_rejected() {
    local file=$1
    local excode=$2

    local res=$($(pwd)/julia_param input_files/$file.ms $seed 2> /dev/null)
    if [ "$res" != "rejected" ]; then
        print_exit $excode
    fi
}

# over Q
check_julia_param eco6-qq 1
check_julia_param nonradical-shape-qq 4
# a linear form with zero coefficients is added
check_julia_param separating-form-qq 7

# over prime fields: shape position
check_julia_param kat6-31 11
check_julia_param nonradical-shape-31 14
# the order of the variables is changed
check_julia_param eco6-31 17
check_julia_param eco6-16 21
# a linear form is added
check_julia_param cyclic5-16 24
# a random linear form is added
check_julia_param nonradical-radicalshape-no-square-31 27
# one variable, no solution, positive dimension
check_julia_param univariate-16 31
check_julia_param one-16 34
check_julia_param elim-31 37
# smallest prime > 2^15
check_julia_param param-char-32771 41

# largest prime < 2^15
check_rejected param-char-32749 51
check_rejected one-8 52
check_rejected kat6-gf16 53
# primes not supported by sparse-FGLM, and primes > 2^31
check_rejected param-prime-limit 54
check_rejected kat6-32 55

normal_exit
