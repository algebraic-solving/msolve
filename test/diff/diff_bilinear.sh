#!/usr/bin/env bash

# bilinear systems: the Groebner basis with the pair selection of
# --bilinear-block (F4, and the signature-based F4) is the one of the
# default computation, with 1 and 4 threads

source test/diff/diff_source.sh

for file in bilin-lag-n10-p65521 bilin-blin-n10-p65521; do
    $(pwd)/msolve -g 2 -t 1 -f input_files/$file.ms -o test/diff/$file.ref
    if [ $? -gt 0 ]; then
        print_exit 1
    fi
    for t in 1 4; do
        for s in 0 1; do
            $(pwd)/msolve -g 2 -t $t --bilinear-block=3 --signature-f4=$s \
                -f input_files/$file.ms -o test/diff/$file.res
            if [ $? -gt 0 ]; then
                print_exit 2
            fi
            diff test/diff/$file.res test/diff/$file.ref
            if [ $? -gt 0 ]; then
                print_exit 3
            fi
            rm test/diff/$file.res
        done
    done
    rm test/diff/$file.ref
done

normal_exit
