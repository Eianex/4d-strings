"""core-review43: exact control of the D = 8 payer (fractions only, seconds).

A. All on-shell joinings of one massless two-index string (e x f) with two equal
   forces (z1, z2): monomials linear in each polarisation, gauge invariance in each.
B. Which of them survive if the left index e is read only through the momentum.
C. Sums with any number of payers: tr C^3 tr C^2 and tr C^3 tr W^2.
D. Vertex of three gravitons, two powers of momentum: one, a square, symmetric in the legs.
E. A payment by b2 = -(i_q CS(W))/q^2 on tr C^3, with no particle behind: exact, but its pole
   at q^2 = 0 does not vanish (arithmetic modulo a prime, D = 8).
"""

import random
from itertools import combinations

import sympy as sp

# On shell, p1 + p2 + q = 0, all null: every p.p vanishes.
# Letters: e, f (two halves of the payer), z, w (the two forces).
# e.p1 = -e.p2 = Pe, f.p1 = -f.p2 = Pf, z.p2 = Pz (z.q = -Pz), w.p1 = Pw (w.q = -Pw).
P = {k: sp.Symbol("P" + k) for k in "efzw"}
D = {frozenset(c): sp.Symbol("D" + "".join(c)) for c in combinations("efzw", 2)}


def dot(a, b):
    return D[frozenset((a, b))]


def monomials():
    out = [sp.prod(P.values())]
    for a, b in combinations("efzw", 2):
        rest = [x for x in "efzw" if x not in (a, b)]
        out.append(dot(a, b) * P[rest[0]] * P[rest[1]])
        if a == "e":
            out.append(dot(a, b) * dot(*rest))
    return out


VAR = {  # polarisation -> its own momentum
    "e": {P["e"]: 0, dot("e", "f"): 0, dot("e", "z"): -P["z"], dot("e", "w"): -P["w"]},
    "f": {P["f"]: 0, dot("e", "f"): 0, dot("f", "z"): -P["z"], dot("f", "w"): -P["w"]},
    "z": {P["z"]: 0, dot("e", "z"): P["e"], dot("f", "z"): P["f"], dot("z", "w"): P["w"]},
    "w": {P["w"]: 0, dot("e", "w"): -P["e"], dot("f", "w"): -P["f"], dot("z", "w"): P["z"]},
}


def invariants(basis):
    cs = sp.symbols(f"c0:{len(basis)}")
    t = sum(c * m for c, m in zip(cs, basis, strict=True))
    gens = list(P.values()) + list(D.values())
    eqs = []
    for sub in VAR.values():
        v = sp.expand(t.subs(sub, simultaneous=True))
        if v != 0:
            eqs += sp.Poly(v, *gens).coeffs()
    m = sp.Matrix([[sp.diff(q, c) for c in cs] for q in eqs])
    return [sum(a * b for a, b in zip(v, basis, strict=True)) for v in m.nullspace()]


SWAP = {P["e"]: P["f"], P["f"]: P["e"], dot("e", "z"): dot("f", "z"), dot("f", "z"): dot("e", "z"),
        dot("e", "w"): dot("f", "w"), dot("f", "w"): dot("e", "w")}


def split(ts, sign):
    """Rank of the part even (graviton, scalar) or odd (B) under e <-> f."""
    gens = list(P.values()) + list(D.values())
    vs = [sp.expand(t + sign * t.subs(SWAP, simultaneous=True)) for t in ts]
    mons = sorted({m for v in vs if v != 0 for m in sp.Poly(v, *gens).monoms()})
    if not mons:
        return 0
    ps = [sp.Poly(v, *gens) for v in vs]
    return sp.Matrix([[p.coeff_monomial(m) for m in mons] for p in ps]).rank()


def sums(n, equal):
    """Can n payers (rules g_r, k_r; loop terms x_r) pay N and leave nothing in C^3 C^2?"""
    g, k, x = (sp.symbols(f"{s}0:{n}") for s in "gkx")
    kk = g if equal else k
    colour = sum(a * b for a, b in zip(g, x, strict=True))
    weak = sum(a * b for a, b in zip(kk, x, strict=True))
    return bool(sp.groebner([colour, weak - 1], *dict.fromkeys(g + kk + x)).exprs != [1])


def three_gravitons():
    y, z, t = sp.symbols("y1:4"), sp.symbols("z1:4"), sp.Symbol("t")
    pairs = [(i, j) for i in range(3) for j in range(i, 3)]
    cs = sp.symbols("c0:6")
    form = sum(c * y[i] * z[i] * y[j] * z[j] for c, (i, j) in zip(cs, pairs, strict=True))
    eqs = []
    for i in range(3):  # e_i -> e_i + t p_i; e_{k}.p_i = y_k, p_i.e_j = -y_j
        j, k = (i + 1) % 3, (i + 2) % 3
        new = {z[j]: z[j] + t * y[k], z[k]: z[k] - t * y[j]}
        eqs += sp.Poly(sp.expand(form.subs(new, simultaneous=True) - form), t, *y, *z).coeffs()
    print("D. three gravitons:", sp.factor(form.subs(sp.solve(eqs, cs))))


Q = 1000003  # prime, 3 mod 4: square roots by a power


def dt(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True)) % Q


def add(a, b, t=1):
    return [(x + t * y) % Q for x, y in zip(a, b, strict=True)]


def solve(rows, rhs):
    """A random solution of rows . x = rhs modulo Q."""
    m = [list(r) + [c] for r, c in zip(rows, rhs, strict=True)]
    piv = []
    for i in range(len(m)):
        c = next(c for c in range(8) if m[i][c] % Q)
        inv = pow(m[i][c], -1, Q)
        m[i] = [v * inv % Q for v in m[i]]
        m = [r if j == i else add(r, m[i], -r[c]) for j, r in enumerate(m)]
        piv.append(c)
    x = [random.randrange(Q) for _ in range(8)]
    for c in piv:
        x[c] = 0
    for r, c in zip(m, piv, strict=True):
        x[c] = (r[8] - dt(r[:8], x)) % Q
    return x


def null(rows, rhs):
    """A random null vector with rows . x = rhs."""
    while True:
        a, b = solve(rows, rhs), solve(rows, rhs)
        b = add(b, a, -1)
        aa, ab, bb = dt(b, b), 2 * dt(a, b), dt(a, a)
        disc = (ab * ab - 4 * aa * bb) % Q
        r = pow(disc, (Q + 1) // 4, Q)
        if r * r % Q == disc and aa:
            return add(a, b, (r - ab) * pow(2 * aa, -1, Q))


def det(m):
    m, d = [list(r) for r in m], 1
    for i in range(8):
        k = next((k for k in range(i, 8) if m[k][i] % Q), None)
        if k is None:
            return 0
        if k != i:
            m[i], m[k], d = m[k], m[i], -d
        d = d * m[i][i] % Q
        inv = pow(m[i][i], -1, Q)
        for j in range(i + 1, 8):
            m[j] = add(m[j], m[i], -m[j][i] * inv)
    return d % Q


def numerator(p1, p2, u, v, rest):
    """i_q (u ^ p2 ^ v + v ^ p1 ^ u) ^ rest, with q = p1 + p2."""
    q = add(p1, p2)

    def contracted(a, b, c):
        return (dt(q, a) * det([b, c, *rest]) - dt(q, b) * det([a, c, *rest])
                + dt(q, c) * det([a, b, *rest]))

    return (contracted(u, p2, v) + contracted(v, p1, u)) % Q


def pole_without_particle():
    """Numerator i_q CS(W1, W2) ^ F3 ^ F4 ^ F5, on and off q^2 = 0."""
    random.seed(43)
    half = pow(2, -1, Q)
    for s in (0, 12345):  # s = q^2
        p3, p4 = null([], []), null([], [])
        k = add(p3, p4)
        p5 = null([k], [(s * half - dt(p3, p4)) % Q])
        q = [-x % Q for x in add(k, p5)]  # q = p1 + p2
        p1 = null([q], [s * half % Q])
        p2 = add(q, p1, -1)
        assert dt(q, q) == s and dt(p2, p2) == 0
        z1, z2 = solve([p1], [0]), solve([p2], [0])
        rest = [v for p in (p3, p4, p5) for v in (p, solve([p], [0]))]
        change = numerator(p1, p2, p1, z2, rest)
        local = det([p2, z2, *rest])
        print(f"E. q^2 = {s}: numerator not zero {numerator(p1, p2, z1, z2, rest) != 0};",
              f"its change under z1 -> p1 is q^2 times the local failure {change == s * local % Q}")


def main():
    basis = monomials()
    a = invariants(basis)
    print("A. monomials", len(basis), "invariants", len(a))
    print("   even", split(a, 1), "odd", split(a, -1))
    for t in a:
        print("   ", sp.factor(t))
    b = invariants([m for m in basis if m.has(P["e"])])
    print("B. left index only through the momentum:", len(b))
    print("   even", split(b, 1), "odd", split(b, -1))
    for t in b:
        print("   ", sp.factor(t))
    for n in (1, 2, 3):
        print(f"C. {n} payers: payable with one rule {sums(n, True)}, free rules {sums(n, False)}")
    three_gravitons()
    pole_without_particle()


if __name__ == "__main__":
    main()
