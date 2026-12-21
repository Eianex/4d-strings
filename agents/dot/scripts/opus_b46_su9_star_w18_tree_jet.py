"""Projected neutral W18 tree response to F19, on the two-root prefix."""

from itertools import product

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_f9 import sumw
from opus_b46_su9_star_f15_higher import exterior_frame, fast_wedge
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_star_w16_neutral import q5
from opus_b46_su9_star_w18_transfer import series, transfer


def run(data, args, T):
    S, R, _ = series(data, args, T)
    P = T[0]
    assert all(
        not args[0][4 * f + j] and not any(P[:, 4 * f + j]) for f, j in product(range(9), range(3))
    )
    _, L = exterior_frame(data[0])
    N = S.mat(L[:, :2])
    outside = S.mat(L.inv()[2:, :])

    def head(z, j):
        return z.get((j,), R.zero).const()

    def marked(z, j):
        return any(any(k[1:]) for k in z.get((j,), R.zero))

    for C in (S.C, S.Cs):
        v = S.mm([C], N)[0]
        assert all(not head(z, j) for z, j in product(v, (0, 1)))

    # Any covector multiplying a minimum leaf has no projected response:
    # both the primitive first gradient and its transferred next jet vanish.
    for species in ("s", "t"):
        g = S.mv(S.Ai, q5(S, species))
        assert all(
            not z.get((0,), R.zero) and not z.get((1,), R.zero) and not marked(z, 2) for z in g
        )
    print("Both minimum Q5 leaves: all four transferred responses vanish", flush=True)

    # Any minimum hub is reduced to these two representatives by Cartan
    # and GL shear covariance on the two independent axial C variables.
    sw = fast_wedge(S)
    tri = orders()

    def invariant(C):
        z = S.R.zero
        for t in tri:
            s = (-1) ** sum(ASS[t[i]] > ASS[t[j]] for i in range(3) for j in range(i + 1, 3))
            z += S.cv(sp.Rational(s, 6)) * S.dot(C, sw(((), (), ()), t))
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
                G = S.mv(S.Ai, sumw([sw(w, t) for t in tri]))
                assert all(not head(z, j) for z, j in product(S.mv(outside, G), (0, 1))), w
                for h in (h0, hv):
                    z = S.dot(h, G)
                    assert not marked(z, 1) and not marked(z, 2), (w, h is h0)
                    count += 1
    assert count == 160
    print("All 80 upgraded Q7 leaves against both covariant hub jets pass", flush=True)


if __name__ == "__main__":
    run(*transfer())
