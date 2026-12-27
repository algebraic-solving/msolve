#!/usr/bin/env bash

# bilinear systems: the Groebner basis with the pair selection of
# --bilinear-block (F4, and the signature-based F4) is the one of the
# default computation, with 1 and 4 threads

source test/diff/diff_source.sh

for file in bilin-lag-n10-p65521:288 bilin-blin-n10-p65521:286; do
    dim=${file#*:}
    file=${file%%:*}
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
    # F4 stops when the leading ideal has dim standard monomials
    $(pwd)/msolve -g 2 -t 2 -v 2 --bilinear-block=3 --hilbert-dim=$dim \
        -f input_files/$file.ms -o test/diff/$file.res > test/diff/$file.log
    if [ $? -gt 0 ]; then
        print_exit 4
    fi
    grep -q "Hilbert function reached" test/diff/$file.log
    if [ $? -gt 0 ]; then
        print_exit 5
    fi
    diff test/diff/$file.res test/diff/$file.ref
    if [ $? -gt 0 ]; then
        print_exit 6
    fi
    rm test/diff/$file.res test/diff/$file.log test/diff/$file.ref
done

# D=auto finds the dimension by a first run; -l 44 tests blocks of rows for
# being zero by random combinations (also over GF(16) and GF(256), with a
# small least number of rows so that the tests are done), the bases are
# the same
for file in bilin-lag-n10-p65521 bilin-blin-n10-gf16 bilin-lag-n10-gf256 bilin-blin-n10-p65521; do
    $(pwd)/msolve -g 2 -t 1 -f input_files/$file.ms -o test/diff/$file.ref
    if [ $? -gt 0 ]; then
        print_exit 7
    fi
    $(pwd)/msolve -g 2 -t 2 -v 2 --bilinear-block=3 --hilbert-dim=auto \
        -f input_files/$file.ms -o test/diff/$file.res > test/diff/$file.log
    if [ $? -gt 0 ]; then
        print_exit 8
    fi
    grep -q "Hilbert function reached" test/diff/$file.log
    if [ $? -gt 0 ]; then
        print_exit 9
    fi
    diff test/diff/$file.res test/diff/$file.ref
    if [ $? -gt 0 ]; then
        print_exit 10
    fi
    # NEOGB_PB_NBDIV: blocks of the probabilistic linear algebra over GF(p)
    for t in 2 4; do
        for dv in 1 16; do
            NEOGB_PB_NBDIV=$dv NEOGB_ZT_MIN_ROWS=1 $(pwd)/msolve -g 2 -t $t \
                -l 44 --bilinear-block=3 \
                -f input_files/$file.ms -o test/diff/$file.res
            if [ $? -gt 0 ]; then
                print_exit 11
            fi
            diff test/diff/$file.res test/diff/$file.ref
            if [ $? -gt 0 ]; then
                print_exit 12
            fi
        done
    done
    # only matrices after a round without new elements are tested for
    # zero (GF(16), GF(256)), with 1 and 3 threads
    for t in 1 3; do
        NEOGB_ZT_MIN_ROWS=100000000 $(pwd)/msolve -g 2 -t $t -l 44 \
            --bilinear-block=3 -f input_files/$file.ms -o test/diff/$file.res
        if [ $? -gt 0 ]; then
            print_exit 17
        fi
        diff test/diff/$file.res test/diff/$file.ref
        if [ $? -gt 0 ]; then
            print_exit 18
        fi
    done
    # GF(16), GF(256): -l 44 reduces random combinations of the rows dense
    # on the D part instead of the rows (NEOGB_GF2X_PB=0 turns it off),
    # with 1 and 8 threads
    for t in 1 8; do
        for pb in 0 1; do
            NEOGB_GF2X_PB=$pb $(pwd)/msolve -g 2 -t $t -l 44 \
                --bilinear-block=3 -f input_files/$file.ms -o test/diff/$file.res
            if [ $? -gt 0 ]; then
                print_exit 19
            fi
            diff test/diff/$file.res test/diff/$file.ref
            if [ $? -gt 0 ]; then
                print_exit 20
            fi
        done
    done
    # NEOGB_LAZY_TBR=1: the rows to be reduced are made again in the
    # linear algebra (GF(p), -l 44) in every round
    for t in 1 4; do
        NEOGB_LAZY_TBR=1 $(pwd)/msolve -g 2 -t $t -l 44 --bilinear-block=3 \
            -f input_files/$file.ms -o test/diff/$file.res
        if [ $? -gt 0 ]; then
            print_exit 15
        fi
        diff test/diff/$file.res test/diff/$file.ref
        if [ $? -gt 0 ]; then
            print_exit 16
        fi
    done
    # NEOGB_MVT=0: no table of the products of the basis terms by a
    # variable, the rows of the multiples are kept between the rounds instead
    for t in 1 4; do
        for mv in 0 1; do
            NEOGB_MVT=$mv $(pwd)/msolve -g 2 -t $t -l 2 --bilinear-block=3 \
                -f input_files/$file.ms -o test/diff/$file.res
            if [ $? -gt 0 ]; then
                print_exit 21
            fi
            diff test/diff/$file.res test/diff/$file.ref
            if [ $? -gt 0 ]; then
                print_exit 22
            fi
        done
    done
    # NEOGB_BWIDEN: all pairs of a degree after a round without new elements
    # (1: always, 0: never, unset: if they are few, here the default)
    for l in 2 44; do
        NEOGB_BWIDEN=$((l / 44)) NEOGB_ZT_MIN_ROWS=1 $(pwd)/msolve -g 2 -t 2 -l $l \
            --bilinear-block=3 -f input_files/$file.ms -o test/diff/$file.res
        if [ $? -gt 0 ]; then
            print_exit 13
        fi
        diff test/diff/$file.res test/diff/$file.ref
        if [ $? -gt 0 ]; then
            print_exit 14
        fi
    done
    rm test/diff/$file.res test/diff/$file.log test/diff/$file.ref
done

# GF(p), -l 44: random combinations of growing ranges of rows are reduced
# (NEOGB_FF_PB=0 turns it off), for primes of 16, 30 and 31 bits, with 1
# and 8 threads, also with the rows made again in the linear algebra
for file in bilin-lag-n10-p65521 bilin-blin-n10-p65521; do
    for p in 65521 1073741789 2147483647; do
        sed "2s/.*/$p/" input_files/$file.ms > test/diff/$file-$p.ms
        $(pwd)/msolve -g 2 -t 1 -f test/diff/$file-$p.ms -o test/diff/$file.ref
        if [ $? -gt 0 ]; then
            print_exit 23
        fi
        for t in 1 8; do
            for pb in 0 1; do
                NEOGB_FF_PB=$pb $(pwd)/msolve -g 2 -t $t -l 44 \
                    --bilinear-block=3 -f test/diff/$file-$p.ms \
                    -o test/diff/$file.res
                if [ $? -gt 0 ]; then
                    print_exit 24
                fi
                diff test/diff/$file.res test/diff/$file.ref
                if [ $? -gt 0 ]; then
                    print_exit 25
                fi
            done
            NEOGB_LAZY_TBR=1 $(pwd)/msolve -g 2 -t $t -l 44 \
                --bilinear-block=3 -f test/diff/$file-$p.ms \
                -o test/diff/$file.res
            if [ $? -gt 0 ]; then
                print_exit 26
            fi
            diff test/diff/$file.res test/diff/$file.ref
            if [ $? -gt 0 ]; then
                print_exit 27
            fi
        done
        rm test/diff/$file.res test/diff/$file.ref test/diff/$file-$p.ms
    done
done

normal_exit
