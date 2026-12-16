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

    $(pwd)/julia_param input_files/$file.ms > test/diff/$file.julia.res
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

check_julia_param eco6-qq 1
check_julia_param nonradical-shape-qq 4
# a linear form with zero coefficients is added
check_julia_param separating-form-qq 7

normal_exit
