"""Exact binomial statistics for the Monte Carlo runs.

python3 stats.py file1.csv [file2.csv ...]       (counts the column `good`)
python3 stats.py --counts K N                    (a single count)

For k successes in n trials prints the estimate, the two-sided 99% Clopper-Pearson
interval (each endpoint found by bisection on exact rational binomial tails, to 1e-12),
and the exact one-sided p-value P(X >= k) at p = 0.8639.
"""
import csv
import sys
from fractions import Fraction as F
from math import comb

P0 = F(8639, 10000)


def tail_ge(k, n, p):
    """P(Bin(n,p) >= k), exact for rational p."""
    return sum(comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(k, n + 1))


def tail_ge_float(k, n, p):
    # exact rational arithmetic with p = m / 2^50
    return tail_ge(k, n, F(p).limit_denominator(1 << 50))


def cp_interval(k, n, conf=F(99, 100)):
    a = (1 - conf) / 2
    # lower endpoint: P(X >= k | p) = a  (0 if k == 0)
    if k == 0:
        lo = 0.0
    else:
        x0, x1 = 0.0, 1.0
        while x1 - x0 > 1e-12:
            m = (x0 + x1) / 2
            if tail_ge_float(k, n, m) < a:
                x0 = m
            else:
                x1 = m
        lo = x0
    # upper endpoint: P(X <= k | p) = a  (1 if k == n)
    if k == n:
        hi = 1.0
    else:
        x0, x1 = 0.0, 1.0
        while x1 - x0 > 1e-12:
            m = (x0 + x1) / 2
            if 1 - tail_ge_float(k + 1, n, m) > a:
                x0 = m
            else:
                x1 = m
        hi = x1
    return lo, hi


def report(k, n, label=""):
    lo, hi = cp_interval(k, n)
    pv = tail_ge(k, n, P0)
    print("%s k=%d n=%d estimate=%.4f 99%%CP=[%.4f, %.4f] P(X>=k | p=0.8639)=%.3e" % (
        label, k, n, k / n, lo, hi, float(pv)))


if __name__ == "__main__":
    if sys.argv[1] == "--counts":
        report(int(sys.argv[2]), int(sys.argv[3]))
    else:
        k = n = 0
        for fn in sys.argv[1:]:
            with open(fn) as fh:
                for row in csv.DictReader(fh):
                    n += 1
                    k += int(row["good"])
        report(k, n, label=",".join(sys.argv[1:]))
