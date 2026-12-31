"""core-review43: exact control of the D = 8 payer (fractions only, seconds).

A. All on-shell joinings of one massless two-index string (e x f) with two equal
   forces (z1, z2): monomials linear in each polarisation, gauge invariance in each.
B. Which of them survive if the left index e is read only through the momentum.
C. Sums with any number of payers: tr C^3 tr C^2 and tr C^3 tr W^2.
"""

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
    t = sum(c * m for c, m in zip(cs, basis))
    gens = list(P.values()) + list(D.values())
    eqs = []
    for sub in VAR.values():
        v = sp.expand(t.subs(sub, simultaneous=True))
        if v != 0:
            eqs += sp.Poly(v, *gens).coeffs()
    m = sp.Matrix([[sp.diff(q, c) for c in cs] for q in eqs])
    return [sum(a * b for a, b in zip(v, basis)) for v in m.nullspace()]


SWAP = {P["e"]: P["f"], P["f"]: P["e"], dot("e", "z"): dot("f", "z"), dot("f", "z"): dot("e", "z"),
        dot("e", "w"): dot("f", "w"), dot("f", "w"): dot("e", "w")}


def split(ts, sign):
    """Rank of the part even (graviton, scalar) or odd (B) under e <-> f."""
    gens = list(P.values()) + list(D.values())
    vs = [sp.expand(t + sign * t.subs(SWAP, simultaneous=True)) for t in ts]
    mons = sorted({m for v in vs if v != 0 for m in sp.Poly(v, *gens).monoms()})
    if not mons:
        return 0
    return sp.Matrix([[sp.Poly(v, *gens).coeff_monomial(m) if v != 0 else 0 for m in mons] for v in vs]).rank()


def sums(n, equal):
    """Can n payers with first rule (g_r, k_r) and loop term x_r pay N, with nothing left in C^3 C^2?"""
    g, k, x = (sp.symbols(f"{s}0:{n}") for s in "gkx")
    kk = g if equal else k
    colour = sum(a * b for a, b in zip(g, x))
    weak = sum(a * b for a, b in zip(kk, x))
    return bool(sp.groebner([colour, weak - 1], *dict.fromkeys(g + kk + x)).exprs != [1])


def main():
    basis = monomials()
    a = invariants(basis)
    print("A. monomials", len(basis), "invariants", len(a), "even", split(a, 1), "odd", split(a, -1))
    for t in a:
        print("   ", sp.factor(t))
    b = invariants([m for m in basis if m.has(P["e"])])
    print("B. left index only through the momentum:", len(b), "even", split(b, 1), "odd", split(b, -1))
    for t in b:
        print("   ", sp.factor(t))
    for n in (1, 2, 3):
        print(f"C. {n} payers: colour = weak rule: payable {sums(n, True)}; free rules: payable {sums(n, False)}")


if __name__ == "__main__":
    main()
