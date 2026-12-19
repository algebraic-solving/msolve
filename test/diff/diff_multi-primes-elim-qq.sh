#!/usr/bin/env bash

# With an elimination order the traces are applied at eight primes at once
# too, where this pays off, which the small inputs of the tests never
# reach: with NEOGB_MULTI_FORCE set they are applied this way wherever
# possible, for a direct computation (--elim-drl 0, and -e 1 by default)
# and via the DRL Groebner basis (--elim-drl 1, and -e 4 by default), whose
# two traces are then applied in one pass, also for the full Groebner
# basis (--elim-full-basis). The Groebner bases over Q must be the same,
# with the rounds of the passes eliminated row by row, by the dense
# elimination with the known pivots and the faster way for each round
# (NEOGB_MULTI_DENSE set to 0, 1 and unset).

source test/diff/diff_source.sh

code=1
for dense in 0 1 auto; do
    if [ $dense = auto ]; then
        unset NEOGB_MULTI_DENSE
    else
        export NEOGB_MULTI_DENSE=$dense
    fi
file=elim-drl-qq
for opts in "-e 1" "-e 1 --elim-drl 1" "-e 4" "-e 4 --elim-drl 0"; do
    elim=${opts#-e }
    elim=${elim%% *}
    NEOGB_MULTI_FORCE=1 $(pwd)/msolve -f input_files/$file.ms \
          -o test/diff/$file.mp.$code.res \
          --random-seed $seed \
          $opts -g 2 -t 1
    if [ $? -gt 0 ]; then
        rm -f test/diff/$file.mp.$code.res
        print_exit $code
    fi
    diff test/diff/$file.mp.$code.res output_files/$file.g2.e$elim.res
    if [ $? -gt 0 ]; then
        rm -f test/diff/$file.mp.$code.res
        print_exit $((code+1))
    fi
    rm test/diff/$file.mp.$code.res
    code=$((code+2))
done

file=elim-full-qq
for opts in "-e 1 --elim-drl 0" "-e 1 --elim-drl 1" "-e 2 --elim-drl 0" "-e 2 --elim-drl 1"; do
    elim=${opts#-e }
    elim=${elim%% *}
    NEOGB_MULTI_FORCE=1 $(pwd)/msolve -f input_files/$file.ms \
          -o test/diff/$file.mp.$code.res \
          --random-seed $seed \
          $opts --elim-full-basis -g 2 -t 1
    if [ $? -gt 0 ]; then
        rm -f test/diff/$file.mp.$code.res
        print_exit $code
    fi
    diff test/diff/$file.mp.$code.res output_files/$file.g2.e$elim.res
    if [ $? -gt 0 ]; then
        rm -f test/diff/$file.mp.$code.res
        print_exit $((code+1))
    fi
    rm test/diff/$file.mp.$code.res
    code=$((code+2))
done
done

normal_exit
