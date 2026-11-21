"""Flexibility of the block chain of U(q, p) for small n.

A component of U(q, p) is a chain of blocks of n points, alternating between the outer
circle (A) and the inner circle (B). With the points of a block indexed so that the
rotation by q moves the index by 1, the edges inside an A-block are j ~ j + 1 and those
inside a B-block are j ~ j + 2 (indices mod n). Consecutive blocks are joined by a perfect
matching j -> j + c, where the shift c depends on the position of the block.

A colouring of a block is live if it lies on a proper 3-colouring of a bi-infinite chain.
The chain is flexible from length K if, for every k >= K and every choice of shifts, each
live colouring of block 0 extends to each live colouring of block k. Rotating the indices
of a block is an automorphism of every relation, so a word of shifts gives the relation of
the all-zero word followed by a rotation of the last block, and rotations preserve live
colourings. It therefore suffices to test the all-zero word. Lengths up to 30 are tested;
lengths beyond 30 follow, since a product of full relations between live sets is full.
"""
import itertools
import json
import os

import numpy as np

MAX_LEN = 30


def colourings(n, step):
    edges = {tuple(sorted((j, (j + step) % n))) for j in range(n) if (j + step) % n != j}
    rows = [c for c in itertools.product(range(3), repeat=n)
            if all(c[a] != c[b] for a, b in edges)]
    return np.array(rows, dtype=np.int8)


def matching(X, Y):
    ok = np.ones((len(X), len(Y)), dtype=bool)
    for j in range(X.shape[1]):
        ok &= X[:, j][:, None] != Y[:, j][None, :]
    return ok.astype(np.float32)


def products(R1, R2, length):
    out = [R1]
    for i in range(1, length):
        out.append(((out[-1] @ (R2 if i % 2 else R1)) > 0).astype(np.float32))
    return out


def analyse(n):
    A, B = colourings(n, 1), colourings(n, 2)
    rab, rba = matching(A, B), matching(B, A)
    fa, fb = products(rab, rba, MAX_LEN), products(rba, rab, MAX_LEN)
    odd = MAX_LEN - 1 if MAX_LEN % 2 else MAX_LEN - 2      # index of a product with an odd number of factors
    live_a = (fa[-1].sum(1) > 0) & (fb[odd].sum(0) > 0)
    live_b = (fb[-1].sum(1) > 0) & (fa[odd].sum(0) > 0)
    full_from = None
    for k in range(1, MAX_LEN + 1):
        end_a, end_b = (live_b, live_a) if k % 2 else (live_a, live_b)
        ok = fa[k - 1][np.ix_(live_a, end_a)].all() and fb[k - 1][np.ix_(live_b, end_b)].all()
        if ok and full_from is None:
            full_from = k
        elif not ok:
            full_from = None
    return {"n": n, "colourings_A": len(A), "colourings_B": len(B),
            "live_A": int(live_a.sum()), "live_B": int(live_b.sum()),
            "flexible_from_length": full_from}


if __name__ == "__main__":
    results = [analyse(n) for n in range(4, 12)]
    for r in results:
        print(r)
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "flexibility_output.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=1)
