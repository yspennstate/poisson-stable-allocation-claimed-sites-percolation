"""Exact checks for the finite model (all arithmetic in integers or rationals).

Prints, and writes to data/exact_checks.txt:
  * the twelve thresholds T_k of the dyadic count coupling and the check
    T_k / 2^32 <= P(Poisson(1) >= k);
  * E[N - N'] * 2^32 (an integer, since E N = 1);
  * the number of bits N = 544 L^2 for the values of L used;
  * the 3x3 renormalization polynomial of Balister, Bollobas and Walters:
    g(q) = 57 q^2 - 21 q^3 - 11 q^4 - 4 q^5 + 3 q^6 < 1 at q = 0.1361,
    its root q*, and monotonicity of g on [0, 0.1361].
Usage: python3 exact_checks.py [outfile]
"""
import sys
from fractions import Fraction as F
from math import factorial

lines = []
def out(s=""):
    print(s)
    lines.append(s)

# U = sum_{j=0}^{20} (-1)^j / j!  (alternating partial sum ending on a positive term)
U = sum(F((-1) ** j, factorial(j)) for j in range(21))
# 1/e lies strictly between consecutive partial sums S_19 < 1/e < S_20 = U
S19 = sum(F((-1) ** j, factorial(j)) for j in range(20))
assert S19 < U
out("U = sum_{j<=20} (-1)^j/j!  ;  U - S_19 = 1/20! > 0, and S_19 < 1/e < U = S_20")
# a numerical value of U - 1/e with 40 digits, from the tail series
tail = sum(F((-1) ** (j + 1), factorial(j)) for j in range(21, 60))  # = U - 1/e up to 1/60!
out("U - 1/e = %.6e (from the tail series to j = 59)" % float(tail))

T = []
for k in range(1, 13):
    partial = sum(F(1, factorial(j)) for j in range(k))
    val = F(2 ** 32) * (1 - U * partial)
    Tk = val.numerator // val.denominator
    T.append(Tk)
out("T_k = floor(2^32 (1 - U sum_{j<k} 1/j!)), k = 1..12:")
out("  " + ", ".join(str(t) for t in T))
assert all(T[i] >= T[i + 1] for i in range(11)), "T_k must be nonincreasing"
assert T[-1] > 0
# check T_k/2^32 <= P(Poisson(1) >= k) using a lower bound for P(Poi >= k):
# P(Poi>=k) = 1 - e^{-1} sum_{j<k} 1/j! >= 1 - U sum_{j<k} 1/j!  since e^{-1} <= U.
# (This is exactly how T_k is defined, so the floor gives the inequality.)
# Independent check with a rational lower bound for e^{-1}: S_19 <= e^{-1}.
for k, Tk in enumerate(T, start=1):
    partial = sum(F(1, factorial(j)) for j in range(k))
    upper_tail = 1 - S19 * partial          # >= P(Poi >= k)  (uses e^{-1} >= S_19)
    lower_tail = 1 - U * partial            # <= P(Poi >= k)  (uses e^{-1} <= U)
    assert F(Tk, 2 ** 32) <= lower_tail <= upper_tail
    out("  k=%2d  T_k/2^32 = %.12f   P(Poi(1)>=k) in [%.12f, %.12f]" % (
        k, Tk / 2 ** 32, float(lower_tail), float(upper_tail)))

EN_prime_times = sum(T)          # 2^32 * E N'
deficit = 2 ** 32 - EN_prime_times
out("2^32 * E[N - N'] = 2^32 - sum T_k = %d" % deficit)
out("bits per unit square: 32 + 12*2*10 = %d" % (32 + 12 * 2 * 10))
for L in (8, 16, 24, 32, 40, 48):
    out("  L = %2d : N = 272 * 2 L^2 = %d" % (L, 272 * 2 * L * L))

# Balister-Bollobas-Walters 3x3 renormalization: q' <= f(q) = 57q^3-21q^4-11q^5-4q^6+3q^7
def g(q):
    return 57 * q ** 2 - 21 * q ** 3 - 11 * q ** 4 - 4 * q ** 5 + 3 * q ** 6
def dg(q):
    return 114 * q - 63 * q ** 2 - 44 * q ** 3 - 20 * q ** 4 + 18 * q ** 5
q0 = F(1361, 10000)
out("g(0.1361) = %s = %.10f < 1 : %s" % (g(q0), float(g(q0)), g(q0) < 1))
# g' > 0 on (0, 0.1361]: 114q - 63q^2 - 44q^3 - 20q^4 >= q(114 - 63*0.1361 - 44*0.1361^2 - 20*0.1361^3) > 0
c = 114 - 63 * q0 - 44 * q0 ** 2 - 20 * q0 ** 3
out("for 0 < q <= 0.1361: g'(q) >= q * %.6f > 0 (dropping the positive q^5 term)" % float(c))
assert c > 0
# root of g = 1 by bisection on rationals
lo, hi = F(0), F(1, 5)
for _ in range(80):
    mid = (lo + hi) / 2
    if g(mid) < 1:
        lo = mid
    else:
        hi = mid
out("root q* of g(q) = 1 in (0, 0.2): %.10f ; p* = 1 - q* = %.10f" % (float(lo), float(1 - lo)))
# f(q) <= 57 q^3 for q in [0, 0.1361] since -21q^4-11q^5-4q^6+3q^7 <= 0 there
assert -21 - 11 * q0 - 4 * q0 ** 2 + 3 * q0 ** 3 < 0
# iterate the recursion from q0 = 0.1361 to show how fast q_k -> 0
q = float(q0)   # floating point is enough for this illustration
seq = []
for k in range(8):
    seq.append(q)
    q = q * float(g(F(q)))
out("q_k for the 3x3 recursion started at 0.1361: " + ", ".join("%.3e" % float(x) for x in seq))

if len(sys.argv) > 1:
    with open(sys.argv[1], "w") as fh:
        fh.write("\n".join(lines) + "\n")
