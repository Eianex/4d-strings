# ruff: noqa: E501, E741
r"""core-share42: can M56 give the 42 per cent of the breaking of supersymmetry that its dilaton cannot carry?  (report core-share42.md, R12740 to R12759)

Units: gravitino mass 1, Planck mass 1.  Zero energy: the parts |F|^2 of all fields add up to 3.
sizes : symbolic.  Part of a size field when W does not depend on it: n of 3 with K = -n ln(T + T*); n = 1 plane, n = 2 one segment.  The same in the values: sum of |v|^2.  Table of the pair by size.
even  : symbolic.  Zero energy at rest with the dilaton and one segment only forces W = w0 (1 + e w)^2, which holds a term odd in w = sqrt(289 x 297).
point : numerical.  The 28-value point: W of the 39 stored terms, part that the values give if W is a constant, limit of every F equation, D = 0 with no F at all (linear programme), size of the first terms with every value on
Run: PYTHONPATH=../../../src:. CORE_DATA=<folder with the stored data> CORE_TMP=<scratch> python core_share42.py sizes | even | point      (point: about a minute the first time)
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

V1 = .0649                                                                                   # value / Planck mass = V1 sqrt(X) at 1/alpha = 19 (core-stop: X = 2.1 is 0.094)


def sizes():
    import sympy as sp
    T, t, n, r = sp.symbols("T t n r", positive=True)
    K = -n * sp.log(T + t)
    print("part of a size, of 3:", sp.simplify(sp.diff(K, T) * sp.diff(K, t) / sp.diff(K, T, t)))
    a, b, c, d = sp.symbols("a b c d")
    pair, trio = -sp.log(1 - a * c) - sp.log(1 - b * d), -sp.log(1 - a * c - b * d)
    for nm, k in (("two fields of a pair", pair), ("one plane, two of its fields", trio)):
        g = sp.Matrix(2, 2, lambda i, j, k=k: sp.diff(k, (a, b)[i], (c, d)[j]))
        s = (sp.Matrix([[sp.diff(k, a), sp.diff(k, b)]]) * g.inv().T * sp.Matrix([sp.diff(k, c), sp.diff(k, d)]))[0]
        print("  ", nm, "| part of 3 if W is constant in the fields:", sp.factor(sp.simplify(s)))
    # kinetic term of one direction of size e^s at fixed 4D strength: (ds)^2 / 2; of a plane, both directions together: (ds)^2
    s = sp.symbols("s")
    k = sp.diff(-n * sp.log(T + t), T, t).subs({T: sp.exp(s), t: sp.exp(s)}) * sp.exp(2 * s)
    k2 = sp.diff(-n * sp.log(T + t), T, t).subs({T: sp.exp(2 * s), t: sp.exp(2 * s)}) * (2 * sp.exp(2 * s))**2
    print("one direction, T = size: n =", sp.solve(k - sp.Rational(1, 2), n), "| plane, T = size^2: n =", sp.solve(k2 - 1, n))
    print("size of the segment (string units) | value r = (R - 1) / (R + 1) | X of each field | its part of the total, 2 r^2 / 3")
    for R in (1.2, 1.5, 2, 5, 8.8, 20, 100, 1e6):
        q = (R - 1) / (R + 1)
        print(f"   {R:9.4g} {q:6.3f} {(q / V1)**2:7.1f} {100 * 2 * q * q / 3:6.1f} %")
    p = 1 - 1 / 3**.5
    q = (1.5 * p)**.5
    print(f"missing part {p:.4f}: r = {q:.3f}, size {(1 + q) / (1 - q):.2f}, X = {(q / V1)**2:.0f} for each field")
    print("mean mass^2 = 2 - 6 (p_S^2 + p_T^2 / n):")
    for nm, S, l in (("dilaton 58, segment 42", 1 - p, [(p, 2)]), ("dilaton 1/3, segment 2/3", 1 / 3, [(2 / 3, 2)]), ("dilaton 2/3, one plane 1/3", 2 / 3, [(1 / 3, 1)]), ("dilaton and one plane, half and half (the best)", 1 / 2, [(1 / 2, 1)]), ("dilaton 1/3, two planes 1/3 each", 1 / 3, [(1 / 3, 1)] * 2), ("dilaton 1/4, three planes 1/4 each", 1 / 4, [(1 / 4, 1)] * 3)):
        print("  ", nm, round(2 - 6 * (S**2 + sum(x * x / m for x, m in l)), 3))


def even():
    """at the point w = 0 of the disc (any point can be moved there): K = -2 ln(1 - |w|^2) + dilaton, W = 1 + b w + c w^2 / 2 + ..., V = |D_w W|^2 / metric + 1 - 3"""
    import sympy as sp
    w, v, c, d = sp.symbols("w v c d")
    e = sp.symbols("e", nonzero=True)                                                        # phase: e* = 1 / e
    b, B = 2 * e, 2 / e
    W, U = 1 + b * w + c * w**2 / 2, 1 + B * v + d * v**2 / 2
    K = -2 * sp.log(1 - w * v)
    V = sp.exp(K) * ((sp.diff(W, w) + sp.diff(K, w) * W) * (sp.diff(U, v) + sp.diff(K, v) * U) / sp.diff(K, w, v) - 2 * W * U)
    print("V at the point", sp.simplify(V.subs({w: 0, v: 0})), "| V' = 0 gives c =", sp.solve(sp.simplify(sp.diff(V, w).subs({w: 0, v: 0})), c), "so W = (1 + e w)^2")
    W, U = (1 + e * w)**2, (1 + v / e)**2
    V = sp.exp(K) * ((sp.diff(W, w) + sp.diff(K, w) * W) * (sp.diff(U, v) + sp.diff(K, v) * U) / sp.diff(K, w, v) - 2 * W * U)
    print("with that W the energy at every size and phase:", sp.simplify(V))
    r = sp.symbols("r", positive=True)
    V = sp.exp(-2 * sp.log(1 - r * r)) * (2 * r * r + 1 - 3)
    print("W constant in the fields, dilaton + pair: energy", sp.factor(sp.simplify(V)), "(falls as the pair grows)")


def point():
    from core_push15 import data
    from scipy.optimize import linprog
    D = data()
    p = Path(__file__).resolve().parents[1] / "data" / "core_point56.json"
    q = json.loads((p if p.exists() else Path(os.environ["CORE_DATA"]) / p.name).read_text())
    W = q["superpotential of the 50 even neutral fields to six fields: every term that is not zero"]
    on = set(D.on)
    print("stored terms", len(W), "| with every field on:", sum(set(t) <= on for t in W), "so W = 0 there")
    z = np.array([D.z.get(f, 0) for f in D.E], complex)
    s = np.linalg.svd(D.H)
    N = s[2][s[1] < 1e-8 * s[1][0]].conj()                                                   # directions without supersymmetric mass, gauge ones included
    tot, fr = (abs(z)**2).sum(), np.linalg.norm(N.conj() @ z)**2                             # the slope of K is z*, so the free part of z counts
    pr = sum(abs(D.z[f])**2 for f in (289, 297))
    print(f"sum of X {tot:.1f}, inside the directions without mass {fr:.1f} | parts of 3 with a constant W: dilaton 1, values {fr * V1**2:.2f}, the pair alone {pr * V1**2:.3f}, missing {3 - 1 - fr * V1**2:.2f} | share of the values {100 * fr * V1**2 / 3:.1f} %, of the pair {100 * pr * V1**2 / 3:.1f} % | field of a simple metric for 42.3 %: value {(3 * .4226)**.5:.2f} Planck, X = {3 * .4226 / V1**2:.0f}")
    lone = {f: [t for t in W if f in t and set(t) - {f} <= on] for f in D.E}
    print("F equations with terms at the point:", {f: len(t) for f, t in lone.items() if t})
    # D = 0 on sets where no equation has any term: greedy over the products, linear programme on the charges
    A = D.P.sum(0) / 12

    def flat(F, c):
        r = linprog(c, A_eq=D.P[F].T, b_eq=-A, bounds=(0, None), method="highs")
        return r if r.status == 0 else None
    F = sorted(on)
    r = flat(F, np.ones(len(F)))
    ten = [f for f, x in zip(F, r.x, strict=True) if x > 1e-9]
    left = [t for t in W if len(set(t) - set(ten)) <= 1]
    dif = [(a, b) for a in ten for b in ten if a < b and np.abs(D.g - (D.P[a] - D.P[b])).max(1).min() < 1e-6]
    print("least set with D = 0:", {f: round(float(x), 2) for f, x in zip(F, r.x, strict=True) if x > 1e-9}, "| stored terms with one field off or none:", left, "| pairs joined by a root (none: D = 0 of the whole group):", dif)
    # first products with every value on
    from core_point56 import vanishes
    from core_stop import start
    C, _, o, E, _, _, _ = start()
    for nm, S in (("28 values", sorted(on)), ("ten values", ten)):
        T, seen = C.terms(o, S, 7), set()
        for f in S:
            for ms in T.coupled((f,), lo=1, top=7).values():
                seen |= {tuple(sorted((f, *m))) for m in ms}
        seen = [t for t in sorted(seen, key=len) if not vanishes(t, 6)]
        print(nm, "| products of W to eight fields with every field on, not found zero:", len(seen))
        X = {f: abs(D.z[f])**2 for f in S}
        for t in seen:
            v = sorted((X[i] for i in t), reverse=True)
            m = .813 * V1**3 * np.prod([x**.5 for x in v[:3]]) * np.prod([.29 * x**.5 for x in v[3:]])
            print("   ", t, f"rough size as a gravitino mass {m * 2.4e18:.0e} GeV, F over (gravitino x Planck) at least {1 / (V1 * max(v)**.5):.0f}")
        one = {f: [m for n, ms in T.coupled((f,), lo=1, top=7).items() for m in ms if not vanishes((f, *m), 6)] for f in E if f not in S}
        print("   fields that are off with a product of on fields, to eight fields:", {f: sorted(len(m) + 1 for m in v) for f, v in one.items() if v}, flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
