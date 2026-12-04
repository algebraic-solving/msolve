#!/usr/bin/env bash

# the last input generator vanishes modulo the characteristic: it is left
# out of the input, but options -S, -C and -n use the last generators, so
# msolve has to stop with an error instead of using the generator before

file=zero-generator-last-p31

source test/diff/diff_source.sh

code=1
for opt in "-S -g 2" "-C" "-n 1"; do
    $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.res \
          --random-seed $seed $opt -t 1 > /dev/null 2> test/diff/$file.err
    if [ $? -eq 0 ]; then
        rm -f test/diff/$file.res test/diff/$file.err
        print_exit $code
    fi
    grep -q "vanishes modulo 1073741827" test/diff/$file.err
    if [ $? -gt 0 ]; then
        rm -f test/diff/$file.res test/diff/$file.err
        print_exit $((code + 1))
    fi
    code=$((code + 2))
done
rm -f test/diff/$file.res test/diff/$file.err

normal_exit
