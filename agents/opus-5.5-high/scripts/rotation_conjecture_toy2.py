# ruff: noqa: E501
"""Second exact toy for the rotation conjecture: SU(2)_1 x SU(2)_2 x U(1)_A with two bidoublets.

Fields: P, Q in (2,2) neutral; x in (2,1) charge +1; y in (2,1) charge -1; z in (1,2) charge +2.
Discrete rule: Z_2 with Q -> -Q, x -> -x, W -> -W.  Fayet-Iliopoulos term xi < 0 for U(1)_A.
Question: at the point below (W = dW = 0, all D terms zero, exact rationals), is there any frame,
unitary or complex, in which every monomial of W is off?  Answer by a Groebner basis: no.

    python rotation_conjecture_toy2.py [max_degree] [seed] [nomass]
With "nomass" the two bilinear invariants are left out of W (as for massless string states).
"""
import itertools
import random
import sys

import sympy as sp

P = sp.Matrix(2, 2, sp.symbols("P11 P12 P21 P22"))
Q = sp.Matrix(2, 2, sp.symbols("Q11 Q12 Q21 Q22"))
x = sp.Matrix(sp.symbols("x1 x2"))
y = sp.Matrix(sp.symbols("y1 y2"))
z = sp.Matrix(sp.symbols("z1 z2"))
FIELDS = {"P": list(P), "Q": list(Q), "x": list(x), "y": list(y), "z": list(z)}
VARS = [v for f in FIELDS.values() for v in f]
CHARGE = {"P": 0, "Q": 0, "x": 1, "y": -1, "z": 2}
ODD = {"P": 0, "Q": 1, "x": 1, "y": 0, "z": 0}
# weights (T1, T2) of every component, and the two raising derivations (lower -> upper)
WT = {P[0, 0]: (1, 1), P[0, 1]: (1, -1), P[1, 0]: (-1, 1), P[1, 1]: (-1, -1),
      Q[0, 0]: (1, 1), Q[0, 1]: (1, -1), Q[1, 0]: (-1, 1), Q[1, 1]: (-1, -1),
      x[0]: (1, 0), x[1]: (-1, 0), y[0]: (1, 0), y[1]: (-1, 0), z[0]: (0, 1), z[1]: (0, -1)}
UP1 = {P[1, 0]: P[0, 0], P[1, 1]: P[0, 1], Q[1, 0]: Q[0, 0], Q[1, 1]: Q[0, 1], x[1]: x[0], y[1]: y[0]}
UP2 = {P[0, 1]: P[0, 0], P[1, 1]: P[1, 0], Q[0, 1]: Q[0, 0], Q[1, 1]: Q[1, 0], z[1]: z[0]}


def invariants(dmax):
    """All invariants of the gauge group with Z_2 weight -1, by linear algebra on monomials."""
    out = []
    names = list(FIELDS)
    for mult in itertools.product(range(dmax + 1), repeat=len(names)):
        deg = sum(mult)
        if not 2 <= deg <= dmax:
            continue
        if sum(m * CHARGE[n] for m, n in zip(mult, names, strict=True)) != 0:
            continue
        if sum(m * ODD[n] for m, n in zip(mult, names, strict=True)) % 2 != 1:
            continue
        per = [[sp.Mul(*c) for c in itertools.combinations_with_replacement(FIELDS[n], m)] for m, n in zip(mult, names, strict=True)]
        mons = []
        for combo in itertools.product(*per):
            m = sp.Mul(*combo)
            pw = m.as_powers_dict()
            if all(sum(WT[v][k] * e for v, e in pw.items() if v in WT) == 0 for k in (0, 1)):
                mons.append(m)
        if not mons:
            continue
        rows = {}
        for j, m in enumerate(mons):
            for tag, up in (("1", UP1), ("2", UP2)):
                r = sp.expand(sum(sp.diff(m, lo) * hi for lo, hi in up.items()))
                if r == 0:
                    continue
                pr = sp.Poly(r, *VARS)
                for mono, co in zip(pr.monoms(), pr.coeffs(), strict=True):
                    rows.setdefault((tag, mono), {})[j] = co
        mat = sp.zeros(len(rows), len(mons))
        for i, row in enumerate(rows.values()):
            for j, co in row.items():
                mat[i, j] = co
        for vec in (mat.nullspace() if rows else [sp.eye(len(mons))[:, j] for j in range(len(mons))]):
            vec = vec * sp.ilcm(*[sp.fraction(e)[1] for e in vec])
            out.append((mult, sp.expand(sum(c * m for c, m in zip(vec, mons, strict=True)))))
    return out


def main():
    dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    inv = invariants(dmax)
    if "nomass" in sys.argv:
        inv = [i for i in inv if sum(i[0]) > 2]
    print(f"invariants of W type up to degree {dmax}: {len(inv)}" + (" (bilinears left out)" if "nomass" in sys.argv else ""))
    for mult, p in inv:
        if sum(mult) <= 4:
            print("  degrees (P,Q,x,y,z) =", mult, ":", p)

    # the point: P, Q antidiagonal, x and y up, z down
    a, b, kap = sp.Integer(1), sp.Integer(3), sp.Integer(1)
    pt = {P[0, 0]: 0, P[0, 1]: a, P[1, 0]: b, P[1, 1]: 0,
          Q[0, 0]: 0, Q[0, 1]: kap * a, Q[1, 0]: -kap * b, Q[1, 1]: 0,
          x[0]: sp.Rational(12, 5), x[1]: 0, y[0]: sp.Rational(16, 5), y[1]: 0, z[0]: 0, z[1]: 4}
    Pm, Qm, xm, ym, zm = (m.subs(pt) for m in (P, Q, x, y, z))
    d1 = Pm * Pm.H + Qm * Qm.H + xm * xm.H + ym * ym.H
    d2 = Pm.T * Pm.conjugate() + Qm.T * Qm.conjugate() + zm * zm.H
    xi = -((xm.H * xm)[0] - (ym.H * ym)[0] + 2 * (zm.H * zm)[0])
    print("point:", {str(k): v for k, v in pt.items() if v != 0})
    print("  D of SU(2)_1 (traceless part):", (d1 - d1.trace() / 2 * sp.eye(2)).tolist())
    print("  D of SU(2)_2 (traceless part):", (d2 - d2.trace() / 2 * sp.eye(2)).tolist())
    print("  D of U(1)_A zero with xi =", xi)

    # generic coefficients, then the linear conditions dW = 0 at the point
    grad = sp.Matrix([[sp.diff(p, v).subs(pt) for _, p in inv] for v in VARS])
    vals = sp.Matrix([[p.subs(pt) for _, p in inv]])
    print("  every invariant of W type zero at the point:", all(v == 0 for v in vals))
    rank = grad.rank()
    print(f"  dW = 0 is {rank} linear conditions on the {len(inv)} coefficients")
    coef = sp.Matrix([sp.Rational(rng.randint(1, 97), rng.randint(1, 97)) * rng.choice([1, -1]) for _ in inv])
    _, piv = grad.rref()
    free = [j for j in range(len(inv)) if j not in piv]
    rows = [i for i in range(grad.rows)]
    sub = grad[:, list(piv)]
    rhs = -grad[:, free] * coef.extract(free, [0])
    sol = sub.gauss_jordan_solve(rhs)[0] if rank else sp.Matrix([])
    for k, j in enumerate(piv):
        coef[j] = sol[k]
    print("  coefficients fixed by the point: invariants number", list(piv), "(the other", len(free), "are random, seed", seed, ")")
    print("  fixed values:", [coef[j] for j in piv], " degrees:", [inv[j][0] for j in piv])
    W = sp.expand(sum(c * p for c, (_, p) in zip(coef, inv, strict=True)))
    poly = sp.Poly(W, *VARS)
    print("  W at the point:", W.subs(pt), "  dW all zero:", all(sp.diff(W, v).subs(pt) == 0 for v in VARS), " rows", len(rows))
    on = [m for m in poly.monoms() if all(pt[v] != 0 for v, e in zip(VARS, m, strict=True) if e)]
    print(f"  monomials of W: {len(poly.monoms())}, on at the point: {len(on)}")
    for m in on:
        print("    on:", sp.Mul(*[v**e for v, e in zip(VARS, m, strict=True)]), " coefficient", poly.coeff_monomial(m))

    # any frame: g1, g2 in SL(2, C).  U(1) factors only rescale fields and change nothing.
    g1 = sp.Matrix(2, 2, sp.symbols("p q r s"))
    g2 = sp.Matrix(2, 2, sp.symbols("t u v w"))
    gv = list(g1) + list(g2)
    new = {}
    for M, Mm in ((P, Pm), (Q, Qm)):
        R = g1 * Mm * g2.T
        for i in range(4):
            new[M[i]] = sp.expand(R[i])
    for vec, vm in ((x, xm), (y, ym)):
        R = g1 * vm
        new[vec[0]], new[vec[1]] = R[0], R[1]
    R = g2 * zm
    new[z[0]], new[z[1]] = R[0], R[1]
    lowest = min(sum(m) for m in poly.monoms())
    low = [m for m in poly.monoms() if sum(m) == lowest]
    print(f"frames: W has {len(low)} monomials of degree {lowest}")
    if lowest == 2:
        print("  they are", [sp.Mul(*[v**e for v, e in zip(VARS, m, strict=True)]) for m in low])
    gens = [sp.expand(sp.Mul(*[new[v] ** e for v, e in zip(VARS, m, strict=True)])) for m in low]
    gens += [g1.det() - 1, g2.det() - 1]
    G = sp.groebner(gens, *gv, order="grevlex")
    print("  Groebner basis of {these monomials off, det g1 = det g2 = 1}:", G.exprs[:3])
    print("  no frame (unitary or complex) switches them all off:", G.exprs == [1])


if __name__ == "__main__":
    main()
