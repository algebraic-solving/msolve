#!/usr/bin/env bash

# A pass applying the trace at eight primes at once compares the supports
# of the new elements with those stored in the trace, which come from a
# single prime. Modulo the first prime of the lifting with --random-seed 1
# on glibc, 1177234403, the coefficient 1177234424 - 21 of z^2 vanishes in
# an element of the trace of this input, so the other primes have a term
# outside of the stored support although they are good. The passes took
# them for bad primes and the lifting never ended; such primes are now
# applied alone. On other C libraries the walk of the primes differs and
# the test runs as an ordinary one.

file=multi-primes-support-qq

source test/diff/diff_source.sh

code=1
for sig in 0 -1; do
    for t in 1 2; do
        NEOGB_MULTI_FORCE=1 $(pwd)/msolve -f input_files/$file.ms \
              -o test/diff/$file.res \
              --random-seed 1 \
              --signature-f4 $sig \
              -g 2 -t $t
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
