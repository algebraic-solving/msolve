#!/usr/bin/env bash

file=cyclic5-qq

source test/diff/diff_source.sh

source test/diff/diff_source-param-fullnf.sh

source test/diff/diff_source-param-fullnf-qq.sh

source test/diff/diff_source-gb-red.sh

source test/diff/diff_source-gb-elim-red.sh

# -g 2 with several threads applying the tracer to each prime
# (--local-threads), calls 5 to 7 with several threads (exit codes + 20)

# 2 primes in parallel, 2 threads each
$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.29.res \
      --random-seed $seed \
      -g 2 -t 4 --local-threads 2
if [ $? -gt 0 ]; then
    print_exit 29
fi

diff test/diff/$file.29.res output_files/$file.g2.res
if [ $? -gt 0 ]; then
    print_exit 30
fi

rm test/diff/$file.29.res

# 1 prime at a time, 4 threads
$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.31.res \
      --random-seed $seed \
      -g 2 -t 4 --local-threads 4
if [ $? -gt 0 ]; then
    print_exit 31
fi

diff test/diff/$file.31.res output_files/$file.g2.res
if [ $? -gt 0 ]; then
    print_exit 32
fi

rm test/diff/$file.31.res

# 3 does not divide 4: warning, one thread per prime
$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.33.res \
      --random-seed $seed \
      -g 2 -t 4 --local-threads 3 2> test/diff/$file.33.err
if [ $? -gt 0 ]; then
    print_exit 33
fi

grep -q "do not divide" test/diff/$file.33.err \
    && diff test/diff/$file.33.res output_files/$file.g2.res
if [ $? -gt 0 ]; then
    print_exit 34
fi

rm test/diff/$file.33.res test/diff/$file.33.err

normal_exit
