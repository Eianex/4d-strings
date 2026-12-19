"""Conjugate right A2+D4 Weyl rotations to torus phases; resolve right momenta."""

from fractions import Fraction as F

import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_su9_full_toral import proj
from opus_b46_su9_toral import toral

from strings4d import front_a3 as fa
from strings4d import front_b33 as b


def right_engines(sign=1):
    o, G, T, K, P, Tr, S, H, L1, L2, Z = toral()
    m, _, _, _, co, M, _, _ = setup(0)
    rb = sp.zeros(6, 24).row_join(sp.eye(6)) * M
    assert all(v.is_Integer for v in rb * P.inv())
    rg = -rb * G * rb.T
    assert rb * T == m.theta * rb
    v = sp.ones(1, 2) * rg[:2, :2].inv() / 3
    d = sp.ones(1, 4) * rg[2:, 2:].inv() / 6
    hr = sign * v.row_join(d) * rb
    assert (hr * G * hr.T)[0] == -sp.Rational(11, 18)
    pi = P.inv()
    gl = P * o.gram_l * P.T
    gr = P * o.gram_r * P.T
    assert all(x.is_Integer for x in 6 * hr * pi)
    # Right Coxeter bosonic conjugacy: fermion angles unchanged.
    es = []
    old = []
    for j, e in b.GENERATORS:
        a = j + 3 * e
        orb = fa.Orbifold(
            6,
            gl,
            gr,
            P * S**a * pi,
            list(a * H * pi),
            [F(a, 2) % 1] * 4,
            [],
            [j * v for v in fa.Z6II_V],
        )
        orb.h = list((a * H + j * hr) * pi)
        assert sp.Matrix([orb.h]) * orb.A == sp.Matrix([orb.h])
        es.append(orb)
        old.append(
            fa.Orbifold(
                6,
                gl,
                gr,
                P * Tr**j * S**e * pi,
                list(a * H * pi),
                [F(a, 2) % 1] * 4,
                [F(j * v % 1) for v in fa.Z6II_ANGLES],
                [j * v for v in fa.Z6II_V],
            )
        )
    es[0]._dot_hfull = (H + hr) * pi
    tau = -3 * hr * pi
    print("right frame ranks", [e.I.r for e in es], "det", [e.I.det for e in es], flush=True)
    return (o, G, P, L1, L2, Z, rb, hr), es, old, tau


def cyclic_compare(es, old):
    for i, (e, r) in enumerate(zip(es, old, strict=True)):
        c = e.closure_defect()
        print("right closure", i, c, flush=True)
        assert c < 1e-9
        # Right conjugation changes the Cartan in the right fixed plane.
        # Compare left charges only; for theta^2 k the two right
        # Cartans are not the same operators after conjugation.
        common = old[0].I.basis if i == 2 else r.I.basis
        C = common * e.I.basis.T * (e.I.basis * e.I.basis.T).inv()
        D = common * r.I.basis.T * (r.I.basis * r.I.basis.T).inv()
        assert C * e.I.basis == D * r.I.basis == common
        for j in range(6):
            a = proj(r.sector(j), D)
            b1 = proj(e.sector(j), C)
            print("match", i, j, sum(a.values()), sum(b1.values()), a == b1, flush=True)
            assert a == b1


if __name__ == "__main__":
    data, es, old, tau = right_engines()
    cyclic_compare(es, old)
