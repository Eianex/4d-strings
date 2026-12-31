"""core-blind6: exact checks of the push of a fast string (lemma 6 redone blind).

Part 1 lists, for d = 2, every field of total weight 3 with two units of turn that the joining
could contain, and applies the momentum test: with p the momentum, z = e.p, the vertex of order
epsilon has only terms z (...) and never a term without z.
Part 2 computes [E^1, E^2] exactly in the algebra (alpha, L^R, S^{ij} of so(d) level k, U of
level kappa), with
    E^i = sum_{n != 0} (1/n) alpha^i_{-n} L_n
          + i sum_{m != 0} (S^{ij}_{-m} + delta^{ij} U_{-m}) alpha^j_m,
and solves for the content c and the cost a.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product

import sympy as sp

c_r, k, kap, h, a, c = sp.symbols("c_r k kappa h a c")


# ---------------------------------------------------------------- part 1
def fields():
    """(X letters, remainder weights): letters are (side, derivatives, turn)."""
    letters = [(s, m, t) for s in "LR" for m in (1, 2, 3) for t in (1, -1)]
    for x in range(4):
        for mono in combinations_with_replacement(letters, x):
            wl = sum(m for s, m, _ in mono if s == "L")
            wr = sum(m for s, m, _ in mono if s == "R")
            rest = 3 - wl - wr
            if rest < 0:
                continue
            for two_h in range(2 * rest + 1):
                hh, bb = F(two_h, 2), rest - F(two_h, 2)
                if (hh - bb).denominator == 1:
                    yield mono, (hh, bb), 2 - sum(t for *_, t in mono)


def verdict(mono, weights, turn):
    """What the momentum test leaves. The remainder field R has weights (hh, bb)."""
    hh, bb = weights
    if weights == (0, 0) and turn != 0:
        return "no field (weight 0 is a number)"
    # single-letter total derivative on a side with nothing else has no zero mode
    for side, w in (("L", hh), ("R", bb)):
        own = [x for x in mono if x[0] == side]
        if w == 0 and len(own) == 1 and own[0][1] > 1:
            return "unseen (total derivative)"
    # part with no z: put every letter that can be e.dX (turn +1, one derivative) in an oscillator.
    # An oscillator of side s needs a partner on side s: another letter or a mode of R.
    good = [x for x in mono if x[1] == 1 and x[2] == 1]
    if not good:
        return "no z at all"
    seen_without_z = True
    for side, w in (("L", hh), ("R", bb)):
        own = [x for x in mono if x[0] == side]
        if len(own) == 1 and w == 0:
            seen_without_z = False  # a lone letter can only be momentum
    if seen_without_z:
        return "seen without z"
    # the lone letter must itself be e.dX, or the term goes with the other momentum
    for side, w in (("L", hh), ("R", bb)):
        own = [x for x in mono if x[0] == side]
        if len(own) == 1 and w == 0 and own[0][2] != 1:
            return "momentum other than z"
    return "SURVIVES"


# ---------------------------------------------------------------- part 2
def order(op):
    return (op[1], op[0], op[2:])  # creators (negative modes) to the left


def so_bracket(i, j, m, n):
    """[S^i_n1, S^j_n2] for hermitian so(d) generators: pairs i = (a, b), j = (c, d)."""
    (p, q), (r, s) = i, j
    out = []
    four = (
        (q == r, 1, (p, s)),
        (p == r, -1, (q, s)),
        (q == s, -1, (p, r)),
        (p == s, 1, (q, r)),
    )
    for cond, sign, pair in four:
        if cond and pair[0] != pair[1]:
            out.append((sp.I * sign, ("S", m + n, pair)))
    cen = 0
    if m + n == 0:
        cen = m * k * int((p == r) * (q == s) - (p == s) * (q == r))
    return out, cen


def bracket(x, y):
    t, u = x[0], y[0]
    m, n = x[1], y[1]
    if t == u == "x":
        return [], m * int(m + n == 0) * int(x[2] == y[2])
    if t == u == "U":
        return [], m * kap * int(m + n == 0)
    if t == u == "S":
        return so_bracket(x[2], y[2], m, n)
    if t == u == "L":
        return [(m - n, ("L", m + n))], sp.Rational(m**3 - m, 12) * c_r * int(m + n == 0)
    if t == "L" and u in "SU":
        return [(-n, (u, m + n) + y[2:])], 0
    if u == "L" and t in "SU":
        return [(m, (t, m + n) + x[2:])], 0
    return [], 0


@lru_cache(None)
def vev(word):
    """<v| word |v>, v of weight h in the remainder, no charges."""
    if not word:
        return sp.Integer(1)
    if sum(o[1] for o in word):
        return sp.Integer(0)
    last = word[-1]
    if last[1] > 0:
        return sp.Integer(0)
    if last[1] == 0:
        return h * vev(word[:-1]) if last[0] == "L" else sp.Integer(0)
    # move the last creator to the left end, where it kills <v|
    tot = sp.Integer(0)
    for pos in range(len(word) - 1):
        ops, cen = bracket(word[pos], last)
        left, right = word[:pos], word[pos + 1 : -1]
        if cen != 0:
            tot += cen * vev(left + right)
        for co, o in ops:
            tot += co * vev(left + (o,) + right)
    return sp.expand(tot)


def pair(i, j):
    """hermitian S^{ij} as (sign, ordered label)"""
    return (1, (i, j)) if i < j else (-1, (j, i))


def push(i, d, top):
    """E^i with all modes up to top, normal ordered."""
    terms = []
    for n in range(1, top + 1):
        # L_n = L^R_n + (1/2) sum alpha alpha
        terms.append((sp.Rational(1, n), (("x", -n, i), ("L", n))))
        terms.append((-sp.Rational(1, n), (("L", -n), ("x", n, i))))
        for j in range(1, d + 1):
            for q in range(-top, top + 1):
                r = n - q
                if q == 0 or r == 0 or abs(r) > top:
                    continue
                lo, hi = sorted((q, r))
                terms.append((sp.Rational(1, 2 * n), (("x", -n, i), ("x", lo, j), ("x", hi, j))))
                terms.append((-sp.Rational(1, 2 * n), (("x", -hi, j), ("x", -lo, j), ("x", n, i))))
        for s in (n, -n):
            terms.append((sp.I, tuple(sorted((("U", -s), ("x", s, i)), key=order))))
            for j in range(1, d + 1):
                if j != i:
                    sg, lab = pair(i, j)
                    word = tuple(sorted((("S", -s, lab), ("x", s, j)), key=order))
                    terms.append((sp.I * sg, word))
    return terms


def element(n, d):
    """<v| alpha^1_n [E^1, E^2] alpha^2_{-n} |v> / n"""
    e1, e2 = push(1, d, n), push(2, d, n)
    bra, ket = (("x", n, 1),), (("x", -n, 2),)
    tot = sp.Integer(0)
    for (x, u), (y, w) in product(e1, e2):
        tot += x * y * (vev(bra + u + w + ket) - vev(bra + w + u + ket))
    return sp.factor(sp.expand(tot / n))


def main():
    print("PART 1: fields of weight 3, turn 2, d = 2")
    count = {}
    for mono, w, turn in fields():
        v = verdict(mono, w, turn)
        count[v] = count.get(v, 0) + 1
        if v == "SURVIVES":
            name = " ".join(f"{'d' * m}X{s}{'+' if t > 0 else '-'}" for s, m, t in mono)
            print(f"   {name:14s} x R({w[0]},{w[1]}) of turn {turn}")
    print("  ", count)
    print("PART 2: <1_n|[E1,E2]|2_n>/n must be g (L0 - a), L0 = h + n, for all n and h")
    for d in (2, 3, 4):
        vals = {n: element(n, d) for n in range(1, 4)}
        g = sp.simplify(sp.diff(vals[1], h))
        eqs = [sp.expand(vals[n] - g * (h + n - a)) for n in vals]
        eqs = [sp.expand(e.subs(c_r, c - d)) for e in eqs]
        print(f"   d={d} g={g}", {n: str(sp.expand(v.subs(c_r, c - d))) for n, v in vals.items()})
        eqs = [co for e in eqs for co in sp.Poly(e, h).coeffs()]
        print("       solution:", sp.solve(eqs, [a, c], dict=True))


if __name__ == "__main__":
    main()
