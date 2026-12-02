#!/usr/bin/env bash

# The exact sparse-dense linear algebra (-l 1) records no trace, but the
# tracer used to be learned and applied with it over the rationals: the
# empty trace made F4 stop after the input generators for the next primes,
# then msolve read uninitialized basis elements and crashed (issue #378).

file=cyclic5-qq

source test/diff/diff_source.sh

run_la1() {
    local ex=$1 ref=$2
    shift 2
    $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.la1-$ex.res \
          --random-seed $seed -l 1 "$@"
    if [ $? -gt 0 ]; then
        print_exit $ex
    fi

    diff test/diff/$file.la1-$ex.res output_files/$ref
    if [ $? -gt 0 ]; then
        print_exit $((ex + 1))
    fi

    rm test/diff/$file.la1-$ex.res
}

run_la1 1 $file.g2.res -g 2 -t 1
run_la1 3 $file.g2.res -g 2 -t 2
run_la1 5 $file.P2.d4.res -P 2 -d 4 -L 0 -t 1
run_la1 7 $file.P2.d4.res -P 2 -d 4 -L 0 -t 2

normal_exit
