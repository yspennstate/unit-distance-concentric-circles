"""Counts, for q = 1/10 and p = 1/5, the unordered pairs of arcs that are joined by an
edge of U(q, p) and get the same color under the coloring (1.2) with given k and phase.

Outer arcs are [j, j + 1)/L and inner arcs [i - phase, i + 1 - phase)/L with L = 10k.
Chords join x and x + q on the outer circle and y and y + p on the inner one; cross
edges join x on the outer circle and x + g/2 or x - g/2 on the inner one (all in turns).
"""
import json
import os
from fractions import Fraction as F

import mpmath as mp

mp.mp.dps = 40


def palette(n):
    m_minus = {0: 3, 1: 2, 2: 4}[n % 3]
    d = [1] * (n - m_minus) + [-1] * m_minus
    a = [0]
    for j in range(n - 1):
        a.append((a[-1] + d[j]) % 3)
    b = [(-a[j - 1] - a[j]) % 3 for j in range(n)]
    return a, b


def offsets(c):
    # [j, j + 1) + c meets [i, i + 1) in a set of positive length iff i - j lies in (c - 1, c + 1)
    lo = int(mp.floor(c - 1))
    return [m for m in range(lo, lo + 3) if c - 1 < m < c + 1]


def count(n, q, p, half_g, k, phase):
    L = n * k
    pa, pb = palette(n)
    outer = [pa[j % n] for j in range(L)]
    inner = [pb[j % n] for j in range(L)]
    chords, cross = set(), set()
    for name, col, step in (("outer", outer, q), ("inner", inner, p)):
        for m in offsets(mp.mpf(L * step.numerator) / step.denominator):
            for j in range(L):
                i = (j + m) % L
                if col[j] == col[i]:
                    chords.add((name, min(i, j), max(i, j)))
    for sign in (1, -1):
        for m in offsets(sign * L * half_g + mp.mpf(phase.numerator) / phase.denominator):
            for j in range(L):
                i = (j + m) % L
                if outer[j] == inner[i]:
                    cross.add((j, i))
    return {"k": k, "phase": str(phase), "chord_pairs": len(chords),
            "cross_pairs": len(cross), "total": len(chords) + len(cross)}


q, p = F(1, 10), F(1, 5)
r, s = 1 / (2 * mp.sin(mp.pi / 10)), 1 / (2 * mp.sin(mp.pi / 5))
half_g = mp.acos((r * r + s * s - 1) / (2 * r * s)) / mp.pi / 2
rows = [count(10, q, p, half_g, k, ph) for k, ph in ((11, F(0)), (11, F(1, 2)), (23, F(1, 2)), (2, F(1, 2)))]
for row in rows:
    print(row)
assert rows[1]["total"] == 0
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "count_pairs_output.json"), "w") as f:
    json.dump(rows, f, indent=1)
