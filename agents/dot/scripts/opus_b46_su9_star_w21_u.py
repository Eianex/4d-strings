"""Leading factor ratios and hub support for the U sources of W19 at t²."""

import json
from itertools import combinations as cmb
from itertools import combinations_with_replacement as cwr
from itertools import product
from pathlib import Path

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_star_asymmetric import bg
from opus_b46_su9_star_f9 import dressed_wedge
from opus_b46_su9_star_f10_d2 import K, ring
from opus_b46_su9_star_f15_higher import exterior_frame
from opus_b46_su9_star_quadratic import explicit_witness
from opus_b46_su9_star_series import Series


def factor_ratios(T, R, m, A):
    x = A[:3, 3]
    f = [T.mv(T.mat(exterior_frame(A)[0].inv()), z) for z in T.fs]
    e = sp.eye(3)
    cases = [(2, ((), (), ()))]
    for i, a in product(range(2), range(2)):
        cases.append((1, tuple((a,) if k == i else () for k in range(3))))
        for b in range(2):
            cases.append((0, tuple((a, b) if k == i else () for k in range(3))))
    count = 0

    def val(c, t, w, n):
        z = T.dot(c, dressed_wedge(T, t, w))
        assert not any(z.get((k,), R.zero).rem(m) for k in range(n))
        return z.get((n,), R.zero).rem(m)

    for i in range(3):
        majors = [j for j in ASS if ASS[j] == i]
        minors = [j for j in ASS if ASS[j] != i]
        for a, b in cmb(majors, 2):
            v = T.mul(f[a][2], f[b][3]) - T.mul(f[a][3], f[b][2])
            assert not any(u.rem(m) for u in v.values())
        for (a, b), c, (n, w) in product(cwr(majors, 2), (T.C, T.Cs), cases):
            rr = set()
            for j in minors:
                z = val(c, (a, b, j), w, n)
                norm = sp.Matrix.hstack(e[:, i], x, e[:, ASS[j]]).det()
                rr.add(z * R(K.from_sympy(1 / norm)))
            assert len(rr) == 1, (i, a, b, n, w)
            count += 1
        for (a, b), j, c, k in product(cwr(majors, 2), minors, (T.C, T.Cs), (0, 1)):
            assert not val(c, (a, b, j), ((), (), (k,)), 1)
    assert count == 468
    print("All 468 ratios are independent of the minority recta and flavour", flush=True)


def support():
    """A minimum U hub with nine F has no second-jet X component."""
    e = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    z = (0,) * 4

    def d(a, b):
        return tuple(v - w for v, w in zip(e[a], e[b], strict=True))

    def add(*vs):
        return tuple(sum(a) for a in zip(*vs, strict=True))

    j1 = [z, *(d(3, i) for i in range(3)), *(d(i, 3) for i in range(3))]
    j2 = [*j1, *(d(i, j) for i, j in product(range(4), range(3)))]
    delta = set(j2) | {add(a, b) for a, b in cwr(j1, 2)}
    for i, j in product(range(3), range(4)):
        n = tuple((5 if a == i else 2) if a < 3 else 0 for a in range(4))
        X = tuple(int(a != j) for a in range(4))
        C = (-4, -4, -4, 0)
        assert all(add(n, X, C, v) != z for v in delta)
    print("No U hub X-coordinate is Cartan-balanced through its second jet", flush=True)


def run():
    A, B, _, fs = bg(4)
    A, B, fs = A[1:, 1:], B[1:, 1:], [f[1:, :] for f in fs]
    R, _ = ring("q", K)
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    seed = json.loads(file.read_text())

    def dec(v):
        return R.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    m = dec(seed["modulus"])
    ds = [[R(K.from_sympy(x)) for x in explicit_witness()], [dec(x) for x in seed["d2"]]]
    S = Series(A, B, fs, ds, 2, parameters=R, modulus=m)
    factor_ratios(S, R, m, A)
    support()


if __name__ == "__main__":
    run()
