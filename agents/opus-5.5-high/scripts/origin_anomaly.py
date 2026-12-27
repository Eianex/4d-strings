# ruff: noqa: E501
"""N observed families as chiral matter of a D-dimensional theory: is the anomaly cancelled by one two-form B coupled to X4 = p1 - sum k_i tr F_i^2 with k_i > 0? (task origin)

Weyl fermions: Q, L of one handedness, u, d, e (and nu) of the other, with their own charges, not the conjugate ones. I_{D+2} = [A-roof ch(F)]_{D+2}.
Generators: a = tr_2 F2^2, c = tr_3 F3^2, s = tr_3 F3^3, f = F_Y; p1, p2 of the gravitational part. Exact: characters expanded in Cartan variables and compared as polynomials.
Neutral fields and gravity can add any pure p-polynomial: those terms are free unknowns here. Run: python FILE
"""

import itertools

import sympy as sp

x, y1, y2, f = sp.symbols("x y1 y2 f")
p1, p2, p3 = sp.symbols("p1 p2 p3")
k3, k2, kY = sp.symbols("k3 k2 kY", positive=True)
R = sp.Rational
C3, C2 = (y1, y2, -y1 - y2), (x, -x)
FAMILY = [(1, C3, C2, R(1, 6)), (1, (0,), C2, R(-1, 2)), (-1, C3, (0,), R(2, 3)), (-1, C3, (0,), R(-1, 3)), (-1, (0,), (0,), R(-1))]
a, c, s = sum(z**2 for z in C2), sum(z**2 for z in C3), sum(z**3 for z in C3)
ROOF = {0: 1, 2: -p1 / 24, 4: (7 * p1**2 - 4 * p2) / 5760, 6: (-16 * p3 + 44 * p2 * p1 - 31 * p1**3) / 967680}
WEIGHT = {p1: 2, p2: 4, p3: 6}


QUARKS = [(1, C3, C2, 0), (-1, C3, (0,), 0), (-1, C3, (0,), 0)]  # colour and weak force only: neither hypercharge nor leptons


def ch(n, fam=FAMILY):
    return sp.expand(sum(h * (u + v + q * f) ** n for h, cu, cv, q in fam for u in cu for v in cv) / sp.factorial(n))


def polynomial(D, fam=FAMILY):
    n = D // 2 + 1
    return sp.expand(sum(ROOF[g] * ch(n - g, fam) for g in ROOF if n - g >= 0))


def quarks8():
    """I_10 of the quarks alone = coefficient * a * s: no c s and no p1 s, so X4 X6 = I needs k3 = 0 (X6 contains s, X4 cannot contain c or p1)."""
    return sp.cancel(polynomial(8, QUARKS) / (a * s))


def monomials(w):
    """Invariant gauge and gravitational polynomials of form degree 2 w."""
    gen = [(a, 2), (c, 2), (s, 3), (f, 1), (p1, 2), (p2, 4)]
    return [sp.prod([g**e for (g, _), e in zip(gen, ex, strict=True)]) for ex in itertools.product(*[range(w // d + 1) for _, d in gen]) if sum(e * d for (_, d), e in zip(gen, ex, strict=True)) == w]


def factorise(D):
    """Solutions (k3, k2, kY) and the other factor of I = X4 X_{D-2} + pure gravity."""
    n = D // 2 + 1
    x4 = p1 - k3 * c - k2 * a - kY / 2 * f**2
    base = monomials(n - 2) if n >= 2 else []
    co = sp.symbols(f"b0:{len(base)}")
    grav = [m for m in ([p1, p2, p1**2, p1 * p2, p1**3, p3]) if sum(WEIGHT[g] * e for g, e in sp.Poly(m, p1, p2, p3).as_dict() and zip((p1, p2, p3), sp.Poly(m, p1, p2, p3).monoms()[0], strict=True)) == n]
    gr = sp.symbols(f"g0:{len(grav)}")
    diff = sp.expand(polynomial(D) - x4 * sum(b * m for b, m in zip(co, base, strict=True)) - sum(b * m for b, m in zip(gr, grav, strict=True)))
    eq = sp.Poly(diff, x, y1, y2, f, p1, p2, p3).coeffs()
    sol = sp.solve([e for e in eq if e != 0], [*co, *gr, k3, k2, kY], dict=True) if eq and any(e != 0 for e in eq) else [{}]
    return [{str(k): v for k, v in z.items()} | {"X": sp.factor(sum(b * m for b, m in zip(co, [str_(m) for m in base], strict=True)).subs(z))} for z in sol]


def str_(m):
    names = {a: "a", c: "c", s: "s"}
    out = 1
    for g, e in ((b, e) for b, e in (z.as_base_exp() for z in sp.Mul.make_args(m))):
        out *= sp.Symbol(names.get(g, str(g))) ** e
    return out


def lemma8():
    """In D = 8: ch1 = ch3 = 0 (what D = 4 asks of the same charges) leaves I = ch5, without p1; X4 contains p1, so ch5 itself must vanish."""
    return ch(1), ch(3), sp.factor(ch(5))


if __name__ == "__main__":
    for D in (2, 4, 6, 8, 10):
        print("D =", D, "| I_{D+2} zero:", polynomial(D) == 0, "| cancelled by one B with positive levels:", factorise(D) or "no solution")
    print("quarks alone in D = 8, I_10 / (a s) =", quarks8())
    print("ch1, ch3, ch5 of a family:", *lemma8(), sep="\n  ")
