# ruff: noqa: E501
"""Exact toy for the rotation conjecture (R7460): SU(2) x U(1)_A with a Fayet-Iliopoulos term.

Fields (all SU(2) doublets): a1, a2, b1, b2 neutral under U(1)_A, c with charge +1.
Discrete rule: Z_8 with a -> z a, b -> z^-1 b, c -> c (z = exp(2 pi i / 8)); W has weight z^4 = -1.
D terms: SU(2): sum_x x x^dagger proportional to 1.  U(1)_A: |c|^2 + xi = 0, xi = -|c|^2 < 0.

Everything is exact (sympy rationals / Gaussian rationals).  Usage:
    python rotation_conjecture_toy.py [max_degree] [seed]
"""
import itertools
import random
import sys

import sympy as sp

NAMES = ["a1", "a2", "b1", "b2", "c"]
ZW = {"a1": 1, "a2": 1, "b1": -1, "b2": -1, "c": 0}  # Z_8 exponents
QA = {"a1": 0, "a2": 0, "b1": 0, "b2": 0, "c": 1}  # U(1)_A charges
X = {n: sp.symbols(f"{n}_1 {n}_2") for n in NAMES}
VARS = [v for n in NAMES for v in X[n]]


def invariants(dmax):
    """All SU(2) x U(1)_A invariants of Z_8 weight 4, by linear algebra on monomials.

    A polynomial of T3 weight 0 killed by the raising operator is SU(2) invariant.
    The raising operator is the derivation x_2 -> x_1 on every doublet."""
    out = []
    for deg in range(2, dmax + 1, 2):
        for mult in itertools.product(range(deg + 1), repeat=len(NAMES)):
            if sum(mult) != deg:
                continue
            if sum(m * QA[n] for m, n in zip(mult, NAMES, strict=False)) != 0:
                continue
            if sum(m * ZW[n] for m, n in zip(mult, NAMES, strict=False)) % 8 != 4:
                continue
            # monomials with these field degrees and T3 weight 0
            per = []
            for m, n in zip(mult, NAMES, strict=False):
                per.append([X[n][0] ** k * X[n][1] ** (m - k) for k in range(m + 1)])
            mons = []
            for combo in itertools.product(*[range(m + 1) for m in mult]):
                if 2 * sum(combo) != deg:  # ups = downs
                    continue
                mons.append(sp.Mul(*[p[k] for p, k in zip(per, combo, strict=False)]))
            if not mons:
                continue
            raised = [sp.expand(sum(sp.diff(m, X[n][1]) * X[n][0] for n in NAMES)) for m in mons]
            targets = sorted({t for r in raised for t in sp.Add.make_args(r) if t != 0}
                             and {sp.Poly(t, *VARS).monoms()[0] for r in raised
                                  for t in sp.Add.make_args(r) if t != 0})
            mat = sp.zeros(len(targets), len(mons))
            for j, r in enumerate(raised):
                if r == 0:
                    continue
                p = sp.Poly(r, *VARS)
                for mono, co in zip(p.monoms(), p.coeffs(), strict=False):
                    mat[targets.index(mono), j] = co
            for vec in mat.nullspace():
                vec = vec * sp.ilcm(*[sp.fraction(e)[1] for e in vec])
                out.append((mult, sp.expand(sum(c * m for c, m in zip(vec, mons, strict=False)))))
    return out


def bracket(p, q):
    return p[0] * q[1] - p[1] * q[0]


def main():
    dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    inv = invariants(dmax)
    print(f"invariants of W type up to degree {dmax}: {len(inv)}")
    by_deg = {}
    for mult, _ in inv:
        by_deg[sum(mult)] = by_deg.get(sum(mult), 0) + 1
    print("  per degree:", dict(sorted(by_deg.items())))
    print("  any invariant containing c:", any(m[4] for m, _ in inv))
    coef = [sp.Rational(rng.randint(1, 97), rng.randint(1, 97)) * rng.choice([1, -1]) for _ in inv]
    W = sp.expand(sum(c * p for c, (_, p) in zip(coef, inv, strict=False)))
    poly = sp.Poly(W, *VARS)
    print(f"  W: {len(poly.monoms())} monomials, random rational coefficients, seed {seed}")

    # every invariant lies in the square of the ideal (A, B), A = [a1 a2], B = [b1 b2]
    A = bracket(X["a1"], X["a2"])
    B = bracket(X["b1"], X["b2"])
    G = sp.groebner([A**2, A * B, B**2], *VARS, order="grevlex")
    print("  every invariant in the ideal (A,B)^2:", all(G.contains(p) for _, p in inv))

    # the point: a_i = lam_i u, b_j = kap_j d, c fixed by D = 0.  Exact Gaussian rationals.
    u = sp.Matrix([1, 0])
    d = sp.Matrix([sp.Rational(3, 4), 1])  # not orthogonal to u, not parallel
    lam = [sp.Integer(1), sp.Rational(1, 2) + sp.I]
    kap = [sp.Rational(2, 3), sp.Integer(1) - sp.I / 2]
    M = sp.zeros(2, 2)
    pt = {}
    for n, s_, dirn in (("a1", lam[0], u), ("a2", lam[1], u), ("b1", kap[0], d), ("b2", kap[1], d)):
        vec = s_ * dirn
        pt[n] = vec
        M += vec * vec.H
    # c c^dagger = mmax * 1 - M, rank one: c along the eigenvector of the small eigenvalue
    tr, det = M.trace(), M.det()
    gap = sp.sqrt(sp.nsimplify(tr**2 - 4 * det))
    mmax = (tr + gap) / 2
    R = sp.simplify(mmax * sp.eye(2) - M)
    c1 = sp.sqrt(R[0, 0])
    cvec = sp.Matrix([c1, sp.simplify(R[1, 0] / c1)])
    pt["c"] = cvec
    M += cvec * cvec.H
    M = sp.simplify(M)
    xi = -sp.simplify((cvec.H * cvec)[0, 0])
    print("point:")
    for n in NAMES:
        print(f"  {n} = ({sp.nsimplify(pt[n][0])}, {sp.nsimplify(pt[n][1])})")
    print("  SU(2) D term, M - (tr M / 2) 1 =", sp.simplify(M - M.trace() / 2 * sp.eye(2)).tolist())
    print("  U(1)_A D term |c|^2 + xi = 0 with xi =", xi, "=", sp.N(xi, 20))
    sub = {X[n][k]: pt[n][k] for n in NAMES for k in range(2)}
    print("  W =", sp.simplify(W.subs(sub)))
    grads = [sp.simplify(sp.diff(W, v).subs(sub)) for v in VARS]
    print("  dW all zero:", all(g == 0 for g in grads))
    hom = [sp.simplify(p.subs(sub)) for _, p in inv]
    print("  every invariant zero at the point:", all(h == 0 for h in hom))
    print("  every invariant has zero gradient at the point:",
          all(sp.simplify(sp.diff(p, v).subs(sub)) == 0 for _, p in inv for v in VARS))
    on = [m for m in poly.monoms() if sp.simplify(sp.Mul(*[v**e for v, e in zip(VARS, m, strict=False)]).subs(sub)) != 0]
    print(f"  monomials of W on at the point: {len(on)} of {len(poly.monoms())}")

    # no unitary frame: the quartic invariants A^2 and B^2 contain (a1_1 a2_2)^2 and (b1_1 b2_2)^2
    cA = poly.coeff_monomial(X["a1"][0] ** 2 * X["a2"][1] ** 2)
    cB = poly.coeff_monomial(X["b1"][0] ** 2 * X["b2"][1] ** 2)
    print("unitary frames:")
    print("  coefficient of (a1_1 a2_2)^2:", cA, "  of (b1_1 b2_2)^2:", cB)
    print("  (a1_1 a2_2)^2 is off in frame k only if (k u)_1 (k u)_2 = 0; same for d.")
    print("  Both hold for a unitary k only if u is orthogonal or parallel to d.")
    print("  u^dagger d =", (u.H * d)[0, 0], "  [u d] =", bracket(u, d))
    th, ph = sp.symbols("theta phi", real=True)
    k = sp.Matrix([[sp.cos(th), sp.sin(th) * sp.exp(sp.I * ph)],
                   [-sp.sin(th) * sp.exp(-sp.I * ph), sp.cos(th)]])
    ku, kd = k * u, k * d
    e1 = sp.simplify(ku[0] * ku[1])
    e2 = sp.simplify(sp.expand(kd[0] * kd[1]))
    print("  (k u)_1 (k u)_2 =", e1)
    for t0 in (0, sp.pi / 2):
        print(f"    at theta = {t0}: (k d)_1 (k d)_2 =", sp.simplify(e2.subs(th, t0)), "(never zero)")
    # complex frame: h u = e1, h d = e2
    h = sp.Matrix.hstack(u, d).inv()
    h = h / sp.sqrt(h.det())
    sub2 = {}
    for n in NAMES:
        w = sp.simplify(h * pt[n])
        sub2[X[n][0]], sub2[X[n][1]] = w[0], w[1]
    on2 = [m for m in poly.monoms() if sp.simplify(sp.Mul(*[v**e for v, e in zip(VARS, m, strict=False)]).subs(sub2)) != 0]
    print(f"complex frame h (det 1): monomials of W on: {len(on2)}")
    print("  support:", [str(v) for v in VARS if sp.simplify(sub2[v]) != 0])


if __name__ == "__main__":
    main()
