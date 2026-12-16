#!/usr/bin/env bash

source test/diff/diff_source.sh

# export_groebner_zz should return the basis printed by msolve -g over the
# integers; the program julia_zz prints it in the same format, up to white
# space and the comment lines
check_julia_zz() {
    local file=$1
    local print_gb=$2
    local elim=$3
    local threads=$4
    local excode=$5

    $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.cli-zz.res \
          --random-seed $seed -g $print_gb -e $elim -t $threads
    if [ $? -gt 0 ]; then
        print_exit $excode
    fi

    $(pwd)/julia_zz input_files/$file.ms $seed $print_gb $elim $threads \
          > test/diff/$file.julia-zz.res
    if [ $? -gt 0 ]; then
        print_exit $(($excode+1))
    fi

    diff <(grep -v '^#' test/diff/$file.cli-zz.res | tr -d ' \n') \
         <(tr -d ' \n' < test/diff/$file.julia-zz.res)
    if [ $? -gt 0 ]; then
        print_exit $(($excode+2))
    fi

    rm test/diff/$file.cli-zz.res test/diff/$file.julia-zz.res
}

# the multi-modular computation succeeds
check_julia_zz binomial7-zz 2 0 1 1
check_julia_zz binomial7-zz 2 0 2 4
# the basis is 1
check_julia_zz unit-zz 2 0 1 7
# the multi-modular computation stops after some rounds, F4 over the integers
# starts with the basis lifted at this point
check_julia_zz cyclic5-zz 2 0 1 11
# only F4 over the integers
check_julia_zz quadrics3-zz 2 0 1 14
# leading terms
check_julia_zz quadrics3-zz 1 0 1 17
# elimination orders
check_julia_zz quadrics3-zz 2 1 1 21
check_julia_zz quadrics3-zz 1 1 1 24
check_julia_zz katsura4-zz 2 2 1 27

normal_exit
