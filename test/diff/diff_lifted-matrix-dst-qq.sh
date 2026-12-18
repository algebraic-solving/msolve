#!/usr/bin/env bash

file=lifted-matrix-dst-qq

source test/diff/diff_source.sh

# henrion5-qq with the denominators cleared and two coefficients changed
# (issue #439). With --random-seed 5519373, the first prime is 1222424923
# (rand() of the GNU C library); it divides the last nonzero numerator of
# a dense row of the multiplication matrix over Q. Once this matrix is
# lifted by -L 1, the trailing zeros of the rows must be counted modulo
# each prime, not copied from the first one: otherwise the AVX2 and
# AVX-512 matrix-vector products drop entries and the lifting does not
# terminate. The output does not depend on the seed.
code=1
for t in 1 2; do
    $(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.$code.res \
          -P 2 -L 1 --random-seed 5519373 -t $t
    if [ $? -gt 0 ]; then
        print_exit $code
    fi

    diff test/diff/$file.$code.res output_files/$file.P2.res
    if [ $? -gt 0 ]; then
        print_exit $((code + 1))
    fi
    rm -f test/diff/$file.$code.res
    code=21
done

normal_exit
