"""Neutral twelve-F threshold: leading and first-jet response of a one-leaf tree."""

from itertools import product

import sympy as sp
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f9 import dressed_wedge, sumw
from opus_b46_su9_star_f10_d2 import K, coeff, ring
from opus_b46_su9_star_f12_channels import w6_rows
from opus_b46_su9_star_quadratic import certificate, dm, simp, solve
from opus_b46_su9_star_series import Series, terms5


def q5(S, species):
    return sumw(
        [
            [S.cv(c) * val for val in dressed_wedge(S, t, w)]
            for t, w, s, c in terms5()
            if s == species
        ]
    )


def pullback_jets(data, d):
    """Derivatives of A3^-1 Q5; d1 is marked by one auxiliary variable."""
    A, B, fs = data[:3]
    R, *v, z = ring(",".join([*(f"x{i}" for i in range(72)), "z"]), K)
    u = [x + K.from_sympy(a) * z for x, a in zip(v, d, strict=True)]
    S = Series(A, B, fs, [u], 2, parameters=R)
    T = Series(A, B, fs, [d], 1)
    dc = [T.extract(c, 1) for c in (T.C, T.Cs)]
    assert all(not d[4 * f + i] for f, i in product(range(9), range(3)))

    def linear(vals, order):
        M = sp.zeros(4, 72)
        for k, p in enumerate(vals):
            for key, a in p.items():
                assert sum(key) == order
                if key[-1] == order - 1:
                    M[k, key[:-1].index(1)] = K.to_sympy(a)
        return M

    assert not any(coeff(S, w6_rows(S), 1))
    out = []
    for species in ("s", "t"):
        b = S.mv(S.Ai, q5(S, species))
        assert not any(coeff(S, b, 0))
        M = linear(coeff(S, b, 1), 1)
        H = linear(coeff(S, b, 2), 2)
        assert not any(simp(M * d))
        # A first-jet neutral hub can change only via the two C's
        # (F_K would leave one uncompensated upper index K).
        # The axial part rescales g0, and the off-P parts give zero.
        assert all(not any(simp(c[1:4, 0].T * M[1:, :])) for c in dc)
        out.append((M[0, :].T, H[0, :].T))
    return out


def repair(data, args, pair):
    A, B, fs, H, null = data
    d, _, _, _, G, Q, J = args
    g, g1 = pair
    assert any(g) and not any(simp(null * g)) and not any(simp(G.T * g))
    a = solve(H, -g)

    def neutral_quadratic(v):
        S = Series(A, B, fs, [v], 2)
        return S.extract(S.gradient(terms5()), 2)

    b = simp(g1 + neutral_quadratic(d + a) - neutral_quadratic(d) - neutral_quadratic(a))
    assert not any(simp(G.T * b))
    p = simp(Q.T * b)
    r = dm(J).rank(), dm(J.row_join(p)).rank()
    print("Nonzero leading gradient in image H5; next J rank/augmented", r, flush=True)
    assert r == (4, 4)
    u = simp(Q * solve(J, -p))
    a = simp(a + u)
    rem = simp(g1 + neutral_quadratic(d + a) - neutral_quadratic(d) - neutral_quadratic(a))
    assert not any(simp(null * rem))

    # These are physical-sized corrections at d11 and d12, too late
    # to enter W8 and higher at F17. Bare W6's first derivative is zero.
    S = Series(A, B, fs, [a], 1)
    assert not any(coeff(S, w6_rows(S), 1))
    solve(H, -rem)
    return r


def run():
    data = unequal_hessian()
    args = certificate(*data)
    pairs = pullback_jets(data, args[0])
    for species, pair in zip(("s", "t"), pairs, strict=True):
        print(species, repair(data, args, pair), flush=True)


if __name__ == "__main__":
    run()
