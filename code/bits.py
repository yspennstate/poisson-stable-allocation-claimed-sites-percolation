"""Input bit strings for the tile predicate.

The bits of trial t under key K are the SHA-256 counter-mode stream
    SHA256(K || t (8 bytes, big-endian) || j (8 bytes, big-endian)),  j = 0, 1, 2, ...
concatenated and truncated to 34 * 2 L^2 bytes (272 bits per unit square).
"""
import hashlib
import struct


def trial_bytes(key: bytes, t: int, L: int) -> bytes:
    need = 34 * 2 * L * L
    out = bytearray()
    j = 0
    pre = key + struct.pack(">Q", t)
    while len(out) < need:
        out += hashlib.sha256(pre + struct.pack(">Q", j)).digest()
        j += 1
    return bytes(out[:need])


TK = [2714937127, 1134906958, 344891874, 81553512, 15718922, 2552004,
      357518, 44019, 4832, 478, 43, 3]


def decode(data: bytes, L: int):
    """Return the list of (X, Y, square index) of grid-cell corners, in grid units 1/1024."""
    pts = []
    for b in range(L):
        for a in range(2 * L):
            sq = b * 2 * L + a
            d = data[34 * sq: 34 * sq + 34]
            w = int.from_bytes(d[:4], "big")
            n = sum(1 for T in TK if w < T)
            bits = int.from_bytes(d[4:], "big")   # 240 bits, MSB first
            vals = [(bits >> (240 - 10 * (i + 1))) & 1023 for i in range(24)]
            for m in range(n):
                pts.append((1024 * a + vals[2 * m], 1024 * b + vals[2 * m + 1], sq))
    return pts
