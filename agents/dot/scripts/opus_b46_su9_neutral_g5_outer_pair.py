"""Exact outer W18 sewing weights and reduced genus-four moment counts."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product

from flint import ctx
from opus_b46_su9_neutral_g5_cubic_gram import gram
from opus_b46_su9_neutral_g5_local_pair import CASES, POINT, inputs
from opus_b46_su9_neutral_g5_radial import pinned_job

AXIAL = (11, 15)
CROSSED = ((16, 7), (17, 3))
ZERO_BRANCHES = ((1, 8, 12), (6, 10, 14))


def subsets(labels, low=0):
    for k in range(low, len(labels) + 1):
        for v in combinations(labels, k):
            yield frozenset(v)


def cuts():
    queries = set()
    for cut, (a, c), B in zip(CASES, CROSSED, ZERO_BRANCHES, strict=True):
        S = frozenset(cut)
        queries.update(S | V for V in subsets((a, c, *AXIAL)))
        queries.update(frozenset((c, b)) for b in B)
    D = pinned_job(probe=queries)

    def cut(V):
        return D[tuple(sorted(V))]

    jets = {}
    for S0, (a, c), B in zip(CASES, CROSSED, ZERO_BRANCHES, strict=True):
        S = frozenset(S0)
        assert cut(S) == (F(1, 2), F(3, 2))
        assert all(cut(frozenset((c, b))) == (F(13, 6), F(7, 6)) for b in B)
        labels = (a, c, *AXIAL)
        j = {}
        for V in subsets(labels, 1):
            pairs = {a, c} <= V
            k = len(V)
            h, r = cut(S | V)
            # Nodal exponents after clearing four half-powers and the Cauchy pole.
            left = h - F(1, 2) - F(k, 2) + int(pairs)
            right = r - F(3, 2) - F(k, 2)
            assert left.denominator == right.denominator == 1
            if k == 1:
                assert left == right == 0
            else:
                assert left == k - 1 + int(k == 4), (V, h, r, left)
            j[tuple(i for i, t in enumerate(labels) if t in V)] = int(left)
        assert jets in ({}, j)
        jets = j
        print("cut", S0, "nested jets", jets, "left C cubic", B, flush=True)
    return jets


def count_moments(jets):
    for C_degree in (7, 4):
        L_degrees = (4, C_degree, 6, 6)
        upper = range(4), range(7), range(7), range(7)
        left = [
            t
            for t in product(*(range(d + 1) for d in L_degrees))
            if all(sum(L_degrees[i] - t[i] for i in v) >= j for v, j in jets.items())
        ]
        # Only the part symmetric under axial interchange contributes.
        compressed_left = [t for t in left if t[2] <= t[3]]
        crossed = {t[:2] for t in left}
        assert len(crossed) == 5 * (C_degree + 1) - 1
        mids = {sum(t) for t in crossed}
        assert mids == set(range(4 + C_degree))
        print(
            "L degrees",
            L_degrees,
            "left slots",
            len(left),
            "symmetric",
            len(compressed_left),
            "right symmetric",
            sum(t[2] <= t[3] for t in product(*upper)),
            "crossed entries",
            len(crossed) * 28,
            "anchors",
            len(mids) * 28,
            flush=True,
        )


def verify_grams():
    ctx.dps = 44
    _, info = inputs()
    # Use x=40/u, so reciprocals of the rational fixture have moderate size.
    B = tuple(sorted(F(40, POINT[b]) for b in set(info["branch_indices"]) - set(CASES[0])))
    assert len(B) == 9
    for lam, d in ((F(1, 2), 3), (F(5, 6), 6)):
        G = gram(B, lam, d)
        # Exact Gram is positive by the area representation. Independently
        # verify that this enclosure is sufficiently tight to certify it.
        A = [row.copy() for row in G]
        for j in range(len(G)):
            assert A[j][j] > 0
            for u in range(j + 1, len(G)):
                for v in range(j + 1, len(G)):
                    A[u][v] -= A[u][j] * A[j][v] / A[j][j]
        print("Gram", lam, "G00", G[0][0], "last pivot", A[-1][-1], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gram-only", action="store_true")
    args = parser.parse_args()
    if not args.gram_only:
        count_moments(cuts())
    verify_grams()


if __name__ == "__main__":
    main()
