#!/usr/bin/env bash

file=param-prime-limit

source test/diff/diff_source.sh

# Rational parametrizations are not available for a characteristic
# >= 1515531528 (sparse-FGLM): msolve has to stop with a nonzero status
# and write an empty output file, instead of changing coordinates forever.

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.1.res -t 1
if [ $? -eq 0 ]; then
    print_exit 1
fi

diff test/diff/$file.1.res output_files/$file.res
if [ $? -gt 0 ]; then
    print_exit 2
fi

rm test/diff/$file.1.res

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.21.res -t 2
if [ $? -eq 0 ]; then
    print_exit 21
fi

diff test/diff/$file.21.res output_files/$file.res
if [ $? -gt 0 ]; then
    print_exit 22
fi

rm test/diff/$file.21.res

normal_exit
