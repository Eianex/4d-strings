"""Explicit period reduction for the W18 shape integral (issue #690)."""

from fractions import Fraction as F

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cubic_complex import (
    bubbles_at,
    equilateral_check,
    mapped_gram,
    rat,
)


def complex_beta(a, b):
    a, b = rat(a), rat(b)
    return (
        arb.pi()
        * a.gamma()
        * b.gamma()
        * (1 - a - b).gamma()
        / ((1 - a).gamma() * (1 - b).gamma() * (a + b).gamma())
    )


def legendre(t):
    half = rat(F(1, 2))
    t = acb(t)
    v = t.hypgeom_2f1(half, half, 1)
    w = (1 - t).hypgeom_2f1(half, half, 1)
    return 2 * arb.pi() ** 2 * (v * w.conjugate()).real


def c_period(t, a, b, d, power):
    a, b, d, power = map(rat, (a, b, d, power))
    u = t.hypgeom_2f1(a, b, d)
    du = a * b / d * t.hypgeom_2f1(a + 1, b + 1, d + 1)
    # D = 4/3 - 5t/3 - 2t(t-1) d/dt.
    return t**power * u, t**power * (
        ((4 - 5 * t) / 3 - 2 * (t - 1) * power) * u - 2 * t * (t - 1) * du
    )


def c_gram(t):
    t = acb(t)
    assert not t.contains(0) and not (1 - t).contains(0)
    assert not t.imag.contains(0) or (0 < t.real and t.real < 1)
    S = c_period(t, F(5, 6), F(1, 6), F(1, 3), F(-2, 3))
    R = c_period(t, F(3, 2), F(5, 6), F(5, 3), F(0))
    ks = complex_beta(F(1, 6), F(1, 6))
    kr = F(9, 16)
    br = complex_beta(F(1, 3), F(1, 6))
    H = [
        [ks * S[m] * S[n].conjugate() + rat(kr) * br * R[m] * R[n].conjugate() for n in range(2)]
        for m in range(2)
    ]
    det = H[0][0] * H[1][1] - H[0][1] * H[1][0]
    assert det.overlaps(ks * br * abs(t * (1 - t)) ** (-rat(F(4, 3))))
    return H


def shape_density(t):
    """The two exact complex densities to integrate against d²t."""
    t = acb(t)
    X, Y = bubbles_at(t, [[legendre(t)]], c_gram(t))
    w = abs(t * (1 - t)) ** (-rat(F(5, 3)))
    return w * X, w * (t - 1) * Y


def qmul(a, b):
    """Integer numerators of two Hurwitz unit quaternions (denominator 2)."""
    x, y, z, w = a
    u, v, s, t = b
    c = (
        x * u - y * v - z * s - w * t,
        x * v + y * u + z * t - w * s,
        x * s - y * t + z * u + w * v,
        x * t + y * s - z * v + w * u,
    )
    assert all(k % 2 == 0 for k in c)
    return tuple(k // 2 for k in c)


def check_monodromy():
    # Quaternion for omega times the monodromy matrix; scalar tag is the
    # compensating power of omega. Rank-one rotation axes have dot=-1/3.
    p, q = (-1, 1, 1, 1), (-1, 1, -1, -1)
    ident = ((2, 0, 0, 0), 0)
    todo = [ident]
    seen = {ident}
    while todo:
        a, j = todo.pop()
        for b in (p, q):
            k = (qmul(a, b), (j + 2) % 3)
            if k not in seen:
                seen.add(k)
                todo.append(k)
    assert len(seen) == 24
    assert {s for a, s in seen if not any(a[1:])} == {0}
    assert len({min(a, tuple(-k for k in a)) for a, _ in seen}) == 12


def main():
    ctx.dps = 48
    check_monodromy()
    t0 = acb(rat(F(4, 9)), rat(F(2, 9)))
    te = acb(rat(F(1, 2)), arb(3).sqrt() / 2)
    for t in (acb(rat(F(4, 9))), t0, t0.conjugate(), te, acb(rat(F(7, 5)), rat(F(2, 7)))):
        B = (0, 1, t)
        G, H = [[acb(legendre(t))]], c_gram(t)
        A = mapped_gram(B, F(1, 2), F(-1, 4))
        C = mapped_gram(B, F(5, 6), F(-1, 4))
        assert acb(G[0][0]).overlaps(A[0][0])
        assert all(H[m][n].overlaps(C[m][n]) for m in range(2) for n in range(2))
        if t == te or t.overlaps(te):
            equilateral_check(t, G, H, *bubbles_at(t, G, H))
        print(t, shape_density(t), flush=True)


if __name__ == "__main__":
    main()
