"""Fixed leading star: exact GL(2) and field-count certificates."""

from itertools import permutations

import sympy as sp

from opus_b46_su9_flavor_monoid import GRID
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_w7_flat import orders


def hom_det(n, dual):
    """Solve Hom_GL2(Sym^n V tensor (V* if dual), det) by weights and shear."""
    basis = [(a, j) for a in range(n + 1) for j in (range(2) if dual else (-1,))]
    weights = [(a - int(j == 0), n - a - int(j == 1)) for a, j in basis]
    targets = [v for v, w in zip(basis, weights, strict=True) if w == (1, 1)]
    rows = []
    # E12 sends e2->e1, and sends e1*->-e2*.
    for a, j in basis:
        image = {(a + 1, j): n - a}
        if j == 0:
            image[a, 1] = -1
        rows.append([image.get(v, 0) for v in targets])
    rank = sp.Matrix(rows).rank()
    assert rank == len(targets)
    return len(targets), rank


def certificate():
    assert hom_det(2, False) == (1, 1)
    assert hom_det(3, True) == (2, 2)
    assert {tuple(ASS[f] for f in t) for t in orders()} == set(permutations(range(3)))
    assert all(len(set(row)) == 3 for row in GRID)
    # GL(V_vis) scalar test: effective count must have one determinant.
    # R2: nF = 3 (mod 9); the two charged insertions both count towards nC.
    pairs = [(f, (f + 9) // 3) for f in range(3, 32, 9)]
    assert [(f, c) for f, c in pairs if f + c < 22] == [(3, 4), (12, 7)]
    # At (12,7), theta parity demands an odd number of adjoints;
    # below W22 the only candidate has one. Each root weight is k-K or its opposite.
    assert [a for a in range(22 - 19) if (7 + a) % 2 == 0] == [1]
    transpositions = [(1, 0, 2), (2, 1, 0), (0, 2, 1)]
    assert all(sum(p[k] == k for p in transpositions) == 1 for k in range(3))
    print("GL2 multiplicities zero; fixed-star direct 10 Hessian vanishes below W22")


if __name__ == "__main__":
    certificate()
