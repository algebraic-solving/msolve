#!/usr/bin/env bash

# the basis is formatted by several threads into buffers if it is large
# (MSOLVE_OUT_CHUNK terms per buffer, from four buffers on); the output is
# the one of a single thread, over prime fields of all sizes, GF(16) and
# GF(256)

source test/diff/diff_source.sh

for file in kat6-31 kat6-32 kat6-gf16 kat6-gf256 bilin-blin-n10-p65521; do
    $(pwd)/msolve -g 2 -t 1 -f input_files/$file.ms -o test/diff/$file.pout.ref
    if [ $? -gt 0 ]; then
        print_exit 1
    fi
    for c in 1 7 100; do
        for t in 2 4; do
            MSOLVE_OUT_CHUNK=$c $(pwd)/msolve -g 2 -t $t \
                -f input_files/$file.ms -o test/diff/$file.pout.res
            if [ $? -gt 0 ]; then
                print_exit 2
            fi
            diff test/diff/$file.pout.res test/diff/$file.pout.ref
            if [ $? -gt 0 ]; then
                print_exit 3
            fi
        done
    done
    # the leading ideal only
    $(pwd)/msolve -g 1 -t 1 -f input_files/$file.ms -o test/diff/$file.pout.ref
    MSOLVE_OUT_CHUNK=1 $(pwd)/msolve -g 1 -t 4 \
        -f input_files/$file.ms -o test/diff/$file.pout.res
    diff test/diff/$file.pout.res test/diff/$file.pout.ref
    if [ $? -gt 0 ]; then
        print_exit 4
    fi
    rm test/diff/$file.pout.res test/diff/$file.pout.ref
done

normal_exit
