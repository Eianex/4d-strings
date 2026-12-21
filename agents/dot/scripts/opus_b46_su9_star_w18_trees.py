"""Leading projected neutral W18 tree sources with twelve fundamentals."""

from itertools import product

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f9 import dressed_wedge, sumw
from opus_b46_su9_star_f10_d2 import K, coeff, matrix_map, ring
from opus_b46_su9_star_quadratic import certificate, dm, simp
from opus_b46_su9_star_series import Series
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_star_w16_neutral import q5


def run():
    data = unequal_hessian()
    args = certificate(*data)
    Q, J = args[-2:]
    P = simp(dm(J.T).nullspace().to_Matrix() * Q.T)
    assert P.shape == (16, 72)
    R, *us = ring(",".join(f"x{i}" for i in range(16)), K)
    v = matrix_map(P.T, R)(us)
    S = Series(*data[:3], [v], 1, parameters=R)

    # Q5 at the point is zero, and its marked first derivative is
    # zero in *all four* components after projection/random hub pairing.
    for species in ("s", "t"):
        u = S.mv(S.Ai, q5(S, species))
        assert not any(coeff(S, u, 0))
        assert not any(coeff(S, u, 1)), species
    print("Both Q5 species: all four gradient components project into image J", flush=True)

    def invariant(C):
        z = S.R.zero
        for t in orders():
            s = (-1) ** sum(ASS[t[i]] > ASS[t[j]] for i in range(3) for j in range(i + 1, 3))
            z += S.cv(sp.Rational(s, 6)) * S.dot(C, S.wedge(*(S.fs[f] for f in t)))
        return S.tr(z)

    It, Is = invariant(S.C), invariant(S.Cs)
    sq = S.mul(Is, Is)
    h0 = [S.mul(x, S.mul(sq, Is)) for x in S.C]
    hv = [S.mul(y, S.mul(sq, It)) - x for x, y in zip(h0, S.Cs, strict=True)]
    count = 0
    for a in range(4):
        for b in range(4 - a):
            for letters in product((0, 1), repeat=3):
                w = letters[:a], letters[a : a + b], letters[a + b :]
                V = sumw([dressed_wedge(S, t, w) for t in orders()])
                g = S.mv(S.Ai, V)
                assert not coeff(S, g, 0)[0], w
                for h in (h0, hv):
                    z = S.dot(h, g)
                    assert not z.get((0,), R.zero) and not z.get((1,), R.zero), w
                    count += 1
    assert count == 160
    print("All 80 upgraded Q7 leaves with both neutral hub responses project to zero", flush=True)


if __name__ == "__main__":
    run()
