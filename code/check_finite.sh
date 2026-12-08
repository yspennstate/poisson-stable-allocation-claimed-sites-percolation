#!/bin/sh
# Compare certified radii (tiles, alpha = 9/10, B = 8, sigma = 4, KMAX = 384) with the
# reaches of the finite configuration computed on pixels of side 1/512 (finite_check).
# usage: sh check_finite.sh > ../data/finite_check.txt
cd "$(dirname "$0")"
for L in 3 4; do for t in 0 1 2 3 4; do
  echo "L=$L trial=$t key=fcheck"
  python3 -c "import sys; from bits import trial_bytes; sys.stdout.buffer.write(trial_bytes(b'fcheck', $t, $L))" \
    | ./tiles $L 8 4 384 9 10 1 dump | grep '^H' | ./finite_check 512 4 9 10 | tail -1
done; done
