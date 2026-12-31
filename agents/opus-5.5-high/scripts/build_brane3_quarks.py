# ruff: noqa: E501, E701, E702, E731, E741, UP031, B023
r"""BUILD-brane3, step 3: which cubic coupling of the three planes leaves ONE heavy quark?  (R17915 to R17919)

W = sum over a, b, c of f_abc Q_a H_b R_c, f = p (123 + 231 + 312) + q (132 + 213 + 321) + r (111 + 222 + 333).
p = -q, r = 0 is the point C^3/Z_3 (epsilon). |q/p| = 1 is discrete torsion. The quark matrix is M(H).
1. minors (exact): M(H) has rank one for some H only at 12 values of (p : q : r);
2. epsilon with different sizes (Kahler metrics) for Q, H and R: always one zero, the two others free;
3. at those 12 points and near them: how large can V_cb be, up and down sharing f?
Run: python build_brane3_quarks.py   (about a minute)
"""

import itertools
import sys

import numpy as np
import sympy as sp
from scipy.optimize import minimize

p, q, r, x, y, z = sp.symbols("p q r x y z")


def matrix(p, q, r, h):
    """Rows Q_a, columns R_c."""
    x, y, z = h
    return [[r * x, q * z, p * y], [p * z, r * y, q * x], [q * y, p * x, r * z]]


def rank_one():
    m = sp.Matrix(matrix(p, q, r, (x, y, z)))
    minors = [m.extract(list(i), list(j)).det() for i in itertools.combinations(range(3), 2) for j in itertools.combinations(range(3), 2)]
    print("det M =", sp.factor(m.det()))
    # The 9 minors are linear in the 6 monomials of degree two in H; H = 0 only means the ideal contains a power of (x, y, z).
    points = []
    for chart in ({z: 1}, {z: 0, y: 1}, {z: 0, y: 0, x: 1}):
        eqs = [sp.expand(e.subs(chart)) for e in minors]
        for c2 in ({r: 1}, {r: 0, p: 1}, {r: 0, p: 0, q: 1}):
            e2 = [e for e in {sp.expand(e.subs(c2)) for e in eqs} if e != 0]
            free = [s for s in (p, q, r, x, y) if s not in chart and s not in c2]
            if not e2:
                points.append((c2, chart, "any"))
                continue
            gb = sp.groebner(e2, *free, order="lex") if free else e2
            if free and gb.exprs == [1]:
                continue
            if not free:
                continue
            for s in sp.solve(gb.exprs, free, dict=True):
                val = [complex(sp.N(sp.sympify(t).subs(c2).subs(s))) for t in (p, q, r)]
                hv = [complex(sp.N(sp.sympify(t).subs(chart).subs(s))) for t in (x, y, z)]
                points.append((val, hv))
    out = {}
    for item in points:
        val = item[0] if isinstance(item[0], list) else [complex(item[0].get(t, 0)) for t in (p, q, r)]
        k = next(v for v in val if abs(v) > 1e-9)
        key = tuple(np.round(np.array(val) / k, 6) + 0.0)
        out.setdefault(key, 0)
        out[key] += 1
    print("points (p : q : r) with a rank-one M(H): %d; Higgs directions at each: %s" % (len(out), sorted(set(out.values()))))
    for k in out:
        print("   ", " ".join("%.3f%+.3fi" % (v.real, v.imag) for v in k))


def masses(f, h):
    return np.linalg.svd(np.array(matrix(*f, h), complex))


def ckm(v):
    """v = r fixed 1; p, q complex; two Higgs vectors."""
    pp, qq = v[0] + 1j * v[1], v[2] + 1j * v[3]
    hu, hd = v[4:7] + 1j * v[7:10], v[10:13] + 1j * v[13:16]
    uu, su, _ = masses((pp, qq, 1), hu)
    ud, sd, _ = masses((pp, qq, 1), hd)
    return np.abs(uu.conj().T @ ud), su / su[0], sd / sd[0]


CT, SB = 0.0036, 0.019  # rough ratios at high energy


def bound(starts=16):
    """Closest V_cb to 0.041 with c/t and s/b inside a factor 1.5; then the same with V_us as well."""
    rng = np.random.default_rng(3)

    def terms(v):
        k, su, sd = ckm(v)
        pen = sum(max(0, abs(np.log(t)) - np.log(1.5)) for t in (su[1] / CT, sd[1] / SB))
        return k, su, sd, pen

    found = []
    for t in range(starts):
        v = rng.normal(size=16)
        if t % 2:  # near one of the 12 points
            v[:4] *= CT
            v[4:7] *= [1e-3, 1e-2, 1]
            v[10:13] *= [1e-3, 2e-2, 1]
            v[7:10] *= 1e-3
            v[13:16] *= 1e-3
        for w in (3, 100):
            v = minimize(lambda v, w=w: abs(np.log(terms(v)[0][1, 0] / 0.041)) + w * terms(v)[3], v, method="Nelder-Mead", options={"maxiter": 1500, "adaptive": True}).x
        k, su, sd, pen = terms(v)
        if pen < 0.05:
            found.append((k[1, 0], k[2, 1], k[2, 0], su[1], sd[1]))
    found.sort()
    print("   accepted ends (V_cb, V_us, V_ub, c/t, s/b); wanted 0.041, 0.225, 0.0037")
    for f in found:
        print("    " + " ".join("%9.2e" % x for x in f))


if __name__ == "__main__":
    if "fast" not in sys.argv:
        print("1. rank one")
        rank_one()
    print("2. one Higgs direction (0,0,1): masses for q/p of modulus one and others, r = 0")
    for t in (-1, np.exp(2j * np.pi / 3), -np.exp(1j), 0.3, 0.0036):
        print("   q/p = %s: %s" % (np.round(t, 3), np.round(masses((1, t, 0), (0, 0, 1))[1], 4)))
    rng = np.random.default_rng(1)
    a, b = np.diag([1, 1 / 17, 1]), np.diag([1 / 17, 1, 1])
    g = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    h = rng.normal(size=3) + 1j * rng.normal(size=3)
    eps = np.array(matrix(1, -1, 0, h))
    print("   epsilon, same sizes for Q and R (any matrix): %s" % np.round((lambda s: s / s[0])(np.linalg.svd(g @ eps @ g.T)[1]), 6))
    print("   epsilon, Q and R squeezed 17 times in opposite planes: %s" % np.round(np.linalg.svd(a @ np.array(matrix(1, -1, 0, (0, 0, 1))) @ b)[1], 5))
    print("3. up and down share the coupling: how near can V_cb come to 0.041 (local searches, not a proof)")
    bound()
