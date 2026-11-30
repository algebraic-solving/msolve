#!/usr/bin/env bash

file=kat8-qq-trapped-L

source test/diff/diff_source.sh

# kat8-qq-truncate with the product of the first 14 primes drawn with
# --random-seed 7 added to a constant term: modulo these primes the input
# is kat8-qq-truncate, so that the matrix lifted by -L 1 from them is
# wrong. With 2 threads, the other prime of the batch in which the lifting
# completes ran F4: it is checked against the lifted matrix, -L is given
# up, and the lifting terminates (it did not before). The seed is fixed
# since the trap depends on the primes; the output does not depend on
# them.
$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.res \
      -P 2 -L 1 --random-seed 7 -t 2
if [ $? -gt 0 ]; then
    print_exit 1
fi

diff test/diff/$file.res output_files/$file.res
if [ $? -gt 0 ]; then
    print_exit 2
fi

rm test/diff/$file.res

normal_exit
