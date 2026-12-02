$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.87.res \
      --random-seed $seed \
      -x 2 -L 1 -l 2 -t 1
if [ $? -gt 0 ]; then
    print_exit 87
fi

diff test/diff/$file.87.res output_files/$file.x2.res
if [ $? -gt 0 ]; then
    print_exit 88
fi

rm test/diff/$file.87.res

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.107.res \
      --random-seed $seed \
      -x 2 -L 1 -l 2 -t 2
if [ $? -gt 0 ]; then
    print_exit 107
fi

diff test/diff/$file.107.res output_files/$file.x2.res
if [ $? -gt 0 ]; then
    print_exit 108
fi

rm test/diff/$file.107.res

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.127.res \
      --random-seed $seed \
      -x 2 -L 1 -l 44 -t 1
if [ $? -gt 0 ]; then
    print_exit 127
fi

diff test/diff/$file.127.res output_files/$file.x2.res
if [ $? -gt 0 ]; then
    print_exit 128
fi

rm test/diff/$file.127.res

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.147.res \
      --random-seed $seed \
      -x 2 -L 1 -l 44 -t 2
if [ $? -gt 0 ]; then
    print_exit 147
fi

diff test/diff/$file.147.res output_files/$file.x2.res
if [ $? -gt 0 ]; then
    print_exit 148
fi

rm test/diff/$file.147.res
