#!/usr/bin/env bash

# Over GF(2) the first run of F4 stops at a deadline on the CPU time of its
# rounds. Here the rounds take next to no time (one S-pair, from the last
# two generators), whereas the final reduction of the basis is large: the
# tail y^8*w^8 of the first generator is reduced by the second one, which
# builds every product of up to 8 of the u_i*u_j. The final reduction must
# not stop at the deadline of the rounds, else elements of the basis are
# lost (an empty basis was returned). Over GF(2) the 8th power of the sum
# of the u_i*u_j is the sum of the u_i^8*u_j^8, so the basis is small.

file=gf2-final-reduction

source test/diff/diff_source.sh

source test/diff/diff_source-gb-red.sh

normal_exit
