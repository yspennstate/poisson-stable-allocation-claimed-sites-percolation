#!/bin/sh
# Regenerate data/xcheck.txt: comparison of tiles.c with the independent tiles_ref.py.
# usage: sh xcheck_all.sh > ../data/xcheck.txt
# Part 1: 16 small rectangles (key xcheck) with coarser tiles: B = 32, sigma = 16, KMAX = 96 (cap 1.5).
# Part 2: rectangles at the parameters of Theorem 1.2 except L (B = 8, sigma = 4, KMAX = 384,
#         alpha = 9/10), key xcheck-accept, including accepted ones (about 20 minutes in total).
cd "$(dirname "$0")"
fail=0
sh xcheck.sh 2 32 16 96 9 10 6 xcheck 0 || fail=1
sh xcheck.sh 3 32 16 96 9 10 5 xcheck 0 || fail=1
sh xcheck.sh 4 32 16 96 9 10 5 xcheck 0 || fail=1
sh xcheck.sh 2 8 4 384 9 10 1 xcheck-accept 18 || fail=1
sh xcheck.sh 3 8 4 384 9 10 2 xcheck-accept 0 || fail=1
sh xcheck.sh 4 8 4 384 9 10 6 xcheck-accept 0 || fail=1
sh xcheck.sh 4 8 4 384 9 10 1 xcheck-accept 13 || fail=1
exit $fail
