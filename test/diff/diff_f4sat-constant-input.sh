#!/usr/bin/env bash

# the input has a constant generator, so the ideal is the whole ring: the
# saturation must give [1] without any saturation step, which needs a
# basis element of positive degree (two generators with the same lead
# term left a pair to reduce, the round gave no new element and the
# saturation step then read outside of its data)

file=f4sat-constant-input

source test/diff/diff_source.sh

code=1
for t in 1 2; do
    for la in 2 44; do
        $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.res \
              -S -g 2 -t $t -l $la
        if [ $? -gt 0 ]; then
            rm -f test/diff/$file.res
            print_exit $code
        fi
        diff test/diff/$file.res output_files/$file.res
        if [ $? -gt 0 ]; then
            rm -f test/diff/$file.res
            print_exit $((code + 1))
        fi
        rm test/diff/$file.res
        code=$((code + 2))
    done
done

normal_exit
