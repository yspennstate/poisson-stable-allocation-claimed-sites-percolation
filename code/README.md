# Programs for "Percolation of claimed sites in the planar Poisson stable allocation"

Requirements: a C compiler and Python 3 (standard library only).

    cc -O2 -o tiles tiles.c
    cc -O2 -o finite_check finite_check.c -lm

| file | what it does | paper |
|---|---|---|
| `exact_checks.py` | the integers T_k, 2^32 E[N - N'] = 6, N = 544 L^2, the root of the 3x3 renormalization polynomial of Balister, Bollobas and Walters and the bound g(0.1361) < 1, in exact rational arithmetic | Remark 5.3 |
| `tiles.c` | the predicate of Section 5 (integer arithmetic only); reads inputs on stdin, prints one line per rectangle, or every certified radius with `dump` | Section 5, Remark 5.4 |
| `bits.py` | SHA-256 counter-mode inputs and a reference decoder | Section 6 |
| `run_trials.py` | runs trials t0..t1-1 of a key and appends one CSV row per trial | Section 6, table, Remark 6.1 |
| `stats.py` | exact binomial tails and Clopper-Pearson intervals | Section 6, table, Remark 6.1 |
| `tiles_ref.py`, `xcheck.sh`, `xcheck_all.sh` | an independent slow implementation and the comparison with `tiles.c`; `sh xcheck_all.sh > ../data/xcheck.txt` regenerates the comparison (coarse tiles B = 32, sigma = 16, KMAX = 96, and the parameters B = 8, sigma = 4, KMAX = 384 of Theorem 1.2 with L = 2, 3, 4; each run records its parameters; about 20 minutes) | Remark 5.4 |
| `finite_check.c`, `check_finite.sh` | certified radii against a pixel computation of the finite stable allocation | Remark 5.4 |

Reproducing the held-out row (about 2 s per rectangle):

    python3 run_trials.py heldout-2026-12-08 0 500 48 8 4 384 9 10 ../data/heldout_a090_L48_part1.csv
    python3 run_trials.py heldout-2026-12-08 500 1000 48 8 4 384 9 10 ../data/heldout_a090_L48_part2.csv
    python3 stats.py ../data/heldout_a090_L48_part1.csv ../data/heldout_a090_L48_part2.csv

Arguments of `tiles`: L, tile side B and band width sigma in grid units of 1/1024, number of bands,
appetite as numerator and denominator, number of rectangles.
