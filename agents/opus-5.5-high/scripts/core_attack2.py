"""core-attack2: exact checks for the new classes against the premises of core-partner.

1. Independent engine: two transverse oscillators, a generic interior Virasoro algebra and an
   abelian own spin of level k. On the heavy states alpha^1_-n u the commutator of the two
   transverse boosts must equal 2 (L0 - a) times the turn. No search: a table of named strings.
2. Strings below the critical dimension: physical states = transverse modes times one longitudinal
   Virasoro module, level by level.
3. Green-Schwarz strings in D = 3, 4, 6, 10: content, cost and own spin level.
4. The opposite turn of the two sides (S - Sbar) is not conserved for three massless strings.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product

EPS = {(1, 2): 1, (2, 1): -1}


class Side:
    """Modes on the primary u (own spin 0, interior weight h). A state is {word: coefficient}.

    A word is a tuple of creators, leftmost first; names a1, a2, s, L (interior Virasoro).
    s is the antihermitian own spin: [s_m, s_n] = -k m delta.
    """

    def __init__(self, c_int, k, h):
        self.c, self.k, self.h = F(c_int), F(k), F(h)

    def comm(self, x, y):
        (p, m), (q, n) = x, y
        if p[0] == "a" or q[0] == "a":
            return [(F(m), None)] if p == q and m + n == 0 else []
        if p == q == "s":
            return [(-self.k * m, None)] if m + n == 0 else []
        if p == "L" and q == "s":
            return [(F(-n), ("s", m + n))]
        if p == "s" and q == "L":
            return [(F(m), ("s", m + n))]
        out = [(F(m - n), ("L", m + n))]
        if m + n == 0:
            out.append((self.c / 12 * (m**3 - m), None))
        return out

    def act(self, x, state):
        out = defaultdict(F)
        for w, v in state.items():
            for w2, v2 in self._one(x, w).items():
                out[w2] += v * v2
        return {w: v for w, v in out.items() if v}

    def _one(self, x, w):
        name, n = x
        if not w:
            if n > 0 or (n == 0 and name != "L"):
                return {}
            return {(): self.h} if n == 0 else {(x,): F(1)}
        if n < 0 and x <= w[0]:
            return {(x, *w): F(1)}
        # move x to the right of w[0]
        out = defaultdict(F)
        for w2, v2 in self._one(x, w[1:]).items():
            for w3, v3 in self._one(w[0], w2).items():
                out[w3] += v2 * v3
        for v, y in self.comm(x, w[0]):
            if y is None:
                out[w[1:]] += v
            else:
                for w2, v2 in self._one(y, w[1:]).items():
                    out[w2] += v * v2
        return {q: v for q, v in out.items() if v}


def add(*terms):
    out = defaultdict(F)
    for coef, state in terms:
        for w, v in state.items():
            out[w] += coef * v
    return {w: v for w, v in out.items() if v}


def vir(side, n, state, top):
    """Total transverse L_n at zero transverse momentum."""
    terms = [(1, side.act(("L", n), state))]
    for a in ("a1", "a2"):
        for m in range(-top, top + 1):
            if m and n - m:
                x, y = sorted((m, n - m))
                terms.append((F(1, 2), side.act((a, x), side.act((a, y), state))))
    return add(*terms)


def boost(side, i, state, top, lam):
    j = 3 - i
    terms = []
    for n in range(1, top + 1):
        terms.append((F(1, n), side.act((f"a{i}", -n), vir(side, n, state, top))))
        terms.append((-F(1, n), vir(side, -n, side.act((f"a{i}", n), state), top)))
        for m in (n, -n):
            terms.append((lam * EPS[i, j], side.act(("s", -m), side.act((f"a{j}", m), state))))
    return add(*terms)


def defect(c, a, k, n, lam=1):
    """Coefficient of alpha^2_-n u in [E1, E2] alpha^1_-n u, the relativistic one, the rest."""
    h = F(1)
    side = Side(F(c) - 2, k, h)
    st = {(("a1", -n),): F(1)}
    top = n + 1
    val = add(
        (1, boost(side, 1, boost(side, 2, st, top, lam), top, lam)),
        (-1, boost(side, 2, boost(side, 1, st, top, lam), top, lam)),
    )
    want = (("a2", -n),)
    target = 2 * (n + h - F(a))
    got = val.get(want, F(0))
    return got, target, {w: v for w, v in val.items() if w != want}


def series(factors, top):
    """Product of (1 - x^n)^(-e) for (n, e), and (1 + x^n)^e for (n, e, 'f')."""
    out = [1] + [0] * top
    for n, e, kind in factors:
        for _ in range(abs(e)):
            if (kind == "b") == (e > 0):
                for i in range(n, top + 1):  # bosonic tower, or removing a fermionic one
                    out[i] += out[i - n] if kind == "b" else -out[i - n]
            else:
                for i in range(top, n - 1, -1):
                    out[i] += out[i - n] if kind == "f" else -out[i - n]
    return out


def main():
    print("1. boosts on alpha^1_-n u: got, wanted, defect, for n = 1, 2, 3")
    print("   checked: defect = (c/12 + k - 2) n^2 - (c/12 - 2a), and no other piece")
    rows = [
        ("side of 24", 24, 1, 0),
        ("side of 12", 12, F(1, 2), 1),
        ("D = 4 below critical, 2 + 22 longitudinal", 2 + 22, 1, 0),
        ("D = 4 light cone, nothing added, cost 1", 2, 1, 0),
        ("D = 4 light cone, nothing added, cost 2/24", 2, F(1, 12), 0),
        ("Green-Schwarz D = 4", 3, F(1, 8), F(1, 4)),
        ("Green-Schwarz D = 6", 6, F(1, 4), F(1, 2)),
        ("Green-Schwarz D = 10", 12, F(1, 2), 1),
        ("cost 1/3, level 2 (weight 4/3 rule, critical)", 8, F(1, 3), 2),
        ("time-like dilaton, content 30, cost 1", 30, 1, 0),
    ]
    for name, c, a, k in rows:
        line = []
        for n in (1, 2, 3):
            got, target, rest = defect(c, a, k, n)
            formula = (F(c, 12) + k - 2) * n**2 - (F(c, 12) - 2 * F(a))
            assert got - target == formula and not rest
            line.append((str(got), str(target), str(got - target)))
        print("  ", name, line)

    print("2. below the critical dimension: covariant count = transverse x one longitudinal module")
    top = 12
    for d in (4, 10, 25):
        cov = series([(n, d - 1, "b") for n in range(1, top + 1)] + [(1, -1, "b")], top)
        lc = series(
            [(n, d - 2, "b") for n in range(1, top + 1)] + [(n, 1, "b") for n in range(2, top + 1)],
            top,
        )
        print("   bosonic D =", d, cov == lc, lc[:6], "content", d - 2, "+", 26 - d, "=", 24)
    for d in (4, 8):
        # levels in halves: X_n -> 2n, psi_r -> 2r; longitudinal L_n (n >= 2), G_r (r >= 3/2)
        x = [(2 * n, 1, "b") for n in range(1, top + 1)]
        p = [(2 * n - 1, 1, "f") for n in range(1, top + 1)]
        cov = series([(m, d - 1, t) for m, _, t in x + p] + [(2, -1, "b"), (1, -1, "f")], top)
        lc = series([(m, d - 2, t) for m, _, t in x + p] + x[1:] + p[1:], top)
        print(
            "   spinning D =",
            d,
            cov == lc,
            lc[:6],
            "content",
            F(3 * (d - 2), 2),
            "+",
            15 - F(3 * d, 2),
            "= 12",
        )

    print("3. Green-Schwarz side: D, content, cost, c = 24a, level, 2a + k, top own spin of a half")
    for d in (3, 4, 6, 10):
        c, a = F(3 * (d - 2), 2), F(d - 2, 16)
        k = F(d - 2, 8) if d > 3 else None
        print(
            "  ",
            d,
            c,
            a,
            c == 24 * a,
            k,
            None if k is None else 2 * a + k,
            None if k is None else F(d - 2, 8),
        )

    print("4. three massless strings (left factor x right factor): total opposite turn S - Sbar")
    eta = (1, 1, -1, -1)

    def dot(x, y):
        return sum(e * p * q for e, p, q in zip(eta, x, y, strict=True))

    ks = [(1, 0, 1, 0), (0, 1, 0, 1), (-1, -1, -1, -1)]

    def ym(e):
        return (
            dot(e[0], e[1]) * dot(e[2], ks[0])
            + dot(e[1], e[2]) * dot(e[0], ks[1])
            + dot(e[2], e[0]) * dot(e[1], ks[2])
        )

    def turned(e, m, n):  # derivative of ym when every polarisation turns in the plane (m, n)
        tot = 0
        for i in range(3):
            v = [0, 0, 0, 0]
            v[m], v[n] = eta[n] * e[i][n], -eta[m] * e[i][m]
            tot += ym([tuple(v) if j == i else e[j] for j in range(3)])
        return tot

    cand = [v for v in product((-1, 0, 1), repeat=4) if any(v)]
    found = None
    for e in product(*[[v for v in cand if dot(v, q) == 0] for q in ks]):
        if ym(e) and any(turned(e, m, n) for m in range(4) for n in range(m)):
            found = e
            break
    # second factor with another amplitude pattern
    for f in product(*[[v for v in cand if dot(v, q) == 0] for q in ks]):
        diffs = [
            turned(found, m, n) * ym(f) - ym(found) * turned(f, m, n)
            for m in range(4)
            for n in range(m)
        ]
        if ym(f) and any(diffs):
            print("   polarisations", found, f, "amplitudes", ym(found), ym(f), "S - Sbar", diffs)
            break


if __name__ == "__main__":
    main()
