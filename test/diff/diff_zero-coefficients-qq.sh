#!/usr/bin/env bash

# over the rationals, a zero coefficient made the whole generator invalid,
# so that msolve silently computed without it: each of these inputs has a
# term with a zero coefficient, and msolve has to stop with an error

file=zero-coefficients-qq

source test/diff/diff_source.sh

code=1
for poly in "0*x+x*y-2" "x*y+0*y-2" "x*y-2+0" "x*y-0/3*x-2"; do
    printf "x,y\n0\n%s,\ny-3\n" "$poly" > test/diff/$file.ms
    $(pwd)/msolve -f test/diff/$file.ms -o test/diff/$file.res \
          -g 2 -t 1 > /dev/null 2>&1
    if [ $? -eq 0 ]; then
        rm -f test/diff/$file.ms test/diff/$file.res
        print_exit $code
    fi
    code=$((code + 1))
done
rm -f test/diff/$file.ms test/diff/$file.res

normal_exit
