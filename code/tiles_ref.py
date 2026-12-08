"""Slow reference implementation of the tile predicate (independent of tiles.c).

python3 tiles_ref.py KEY T L B SIGMA KMAX ANUM ADEN
Prints the certified radius of every center and the three crossing flags, in the
same format as `tiles ... dump`, so that the two outputs can be compared line by line.
Written directly from the definitions in Section 4 of the paper: tiles are closed
squares [Bp, Bp+B] x [Bq, Bq+B] (grid units), cells are closed unit squares, and the
bands are processed in lockstep.
"""
import sys
from math import isqrt

from bits import trial_bytes, decode

key = sys.argv[1].encode(); T = int(sys.argv[2])
L, B, SIG, KMAX, AN, AD = (int(x) for x in sys.argv[3:9])
pts = decode(trial_bytes(key, T, L), L)
cap = KMAX * SIG


def dist2_min(x, y, p, q):
    def g(c, lo):
        hi = lo + B
        return max(0, lo - (c + 1), c - hi)
    gx, gy = g(x, B * p), g(y, B * q)
    return gx * gx + gy * gy


def dist2_max(x, y, p, q):
    def f(c, lo):
        hi = lo + B
        return max(hi - c, c + 1 - lo)
    fx, fy = f(x, B * p), f(y, B * q)
    return fx * fx + fy * fy


def band_in(m2):          # k with k*SIG <= dist < (k+1)*SIG
    return isqrt(m2) // SIG


def band_out(M2):         # least k with k*SIG >= dist
    r = isqrt(M2)
    if r * r < M2:
        r += 1
    return -(-r // SIG)


# all tiles a center can see: those with min distance < cap
tiles_of = []
for (x, y, sq) in pts:
    lst = []
    p0, q0 = x // B, y // B
    R = cap // B + 2
    for p in range(p0 - R, p0 + R + 1):
        for q in range(q0 - R, q0 + R + 1):
            m2 = dist2_min(x, y, p, q)
            if m2 < cap * cap:
                lst.append(((p, q), band_in(m2), band_out(dist2_max(x, y, p, q))))
    tiles_of.append(lst)

marks = {}
count = [0] * len(pts)
stop = [None] * len(pts)
active = set(range(len(pts)))
for k in range(KMAX):
    if not active:
        break
    for i in sorted(active):
        for (tile, ki, ko) in tiles_of[i]:
            if ki == k and (tile not in marks or marks[tile] >= k):
                count[i] += 1
        if count[i] * B * B * AD >= AN * (1 << 20):
            stop[i] = k
    if k <= KMAX - 2:
        for j in sorted(active):
            for (tile, ki, ko) in tiles_of[j]:
                if ko <= k and tile not in marks:
                    marks[tile] = k
    active = {i for i in active if stop[i] is None}

h = [SIG * (KMAX if s is None else s) for s in stop]
for i, (x, y, sq) in enumerate(pts):
    print("H %d %d %d %d" % (T, x, y, h[i]))


def crossing(mode):
    n = len(pts)
    par = list(range(n + 2))
    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    def u(a, b):
        par[f(a)] = f(b)
    U = 1024
    sel = []
    for i, (x, y, sq) in enumerate(pts):
        a = sq % (2 * L)
        if mode == 1 and a >= L: continue
        if mode == 2 and a < L: continue
        sel.append(i)
    for i in sel:
        x, y, _ = pts[i]
        if mode == 0:
            if x + 1 < h[i]: u(i, n)
            if 2 * L * U - x < h[i]: u(i, n + 1)
        else:
            if y + 1 < h[i]: u(i, n)
            if L * U - y < h[i]: u(i, n + 1)
    for ii, i in enumerate(sel):
        for j in sel[ii + 1:]:
            dx = abs(pts[i][0] - pts[j][0]); dy = abs(pts[i][1] - pts[j][1])
            if (dx + 1) ** 2 + (dy + 1) ** 2 < (h[i] + h[j]) ** 2:
                u(i, j)
    return int(f(n) == f(n + 1))

r = [crossing(m) for m in range(3)]
print("R %d %d %d %d" % (int(all(r)), r[0], r[1], r[2]))
