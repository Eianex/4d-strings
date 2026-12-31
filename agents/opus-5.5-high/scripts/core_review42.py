"""core-review42: exact checks for the last step of the law (D = 8 excluded).

1. classes(): which changes of a field at one loop can cancel a failure of eight units
   (fields C, W and derivatives) that carries eight antisymmetric indices.
2. sums(): the three one-loop sums tr C^3 tr C^2, tr C^3 tr W^2, tr C^3 p1 for matter lists
   that obey F2 and F3, with colours beyond the triplet, and controls that break a fact.
3. shifts(): constant shifts s(e) of scalars allowed by closure are changes of origin.
Integers only. Run time: seconds.
"""

import random
from collections import Counter

import sympy as sp

DIM = 8


def classes():
    """E = equation of the field, d = its new rule; one holds the symbol, all units add to 8."""
    fields = {"scalar": 0, "vector": 1, "B": 2, "gravity": 2}
    found = []
    for name, r in fields.items():
        for side in ("d", "E"):  # the factor that holds the eight-index symbol
            for on in range(r + 1):  # free indices that sit on the symbol
                if name == "gravity" and on == 2:
                    continue  # symmetric against antisymmetric
                for eta in range(2):  # eta_{mu nu} on the plain factor (gravity only)
                    if eta and (name != "gravity" or on):
                        continue
                    for pairs in range(5):  # contracted pairs of units
                        with_symbol = (DIM - on) + (0 if eta else r - on)
                        plain = (0 if eta else r) + 2 * pairs
                        if with_symbol + plain == DIM:
                            found.append((name, side, on, bool(eta), plain))
    return found


def su3_weights(p, q):
    """Weights (in x1, x2, x3) of the SU(3) irrep (p, q), from semistandard tableaux."""
    out = Counter()
    top = [p + q, q, 0]
    for a in range(top[1], top[0] + 1):
        for b in range(top[2], top[1] + 1):
            for c in range(b, a + 1):
                out[(c, a + b - c, p + 2 * q - a - b)] += 1
    return out


def tr(rep, n, x):
    y = (*x, -x[0] - x[1])
    return sum(m * sum(w[i] * y[i] for i in range(3)) ** n for w, m in su3_weights(*rep).items())


def tr2(j2, n):
    """Trace of (2 T3)^n on the SU(2) irrep of dimension j2 + 1."""
    return sum(k**n for k in range(-j2, j2 + 1, 2))


def odd_sums(matter, x):
    """matter: list of (net number with one hand, SU(3) irrep, SU(2) spin * 2)."""
    c5 = sum(n * tr2(j, 0) * tr(r, 5, x) for n, r, j in matter)
    c3w2 = sum(n * tr2(j, 2) * tr(r, 3, x) for n, r, j in matter)
    c3 = sum(n * tr2(j, 0) * tr(r, 3, x) for n, r, j in matter)
    return c5, c3w2, c3


def sums(trials=300):
    rng = random.Random(42)
    pool = [(1, 0), (2, 0), (3, 0), (2, 1), (4, 0), (3, 1)]
    real = [(1, 1), (2, 2), (3, 3)]
    for _ in range(trials):
        n, j = rng.randint(1, 5), rng.randint(1, 3)
        matter = [(n, (1, 0), j), (n * (j + 1), (0, 1), 0)]  # quarks that feel W, and the balance
        for r in rng.sample(pool, 3):  # any colour: as many conjugates with the same hand (F3)
            k = rng.randint(1, 4)
            matter += [(k, r, 0), (k, r[::-1], 0)]
        matter += [(rng.randint(-4, 4), r, 0) for r in real]  # own conjugate: may stay massless
        x = (rng.randint(1, 9), rng.randint(1, 9))
        c5, c3w2, c3 = odd_sums(matter, x)
        assert c5 == 0 and c3 == 0 and c3w2 != 0
    x = (1, 1)
    # controls: the sextet list of core-sentence, which breaks F2, closes all; unbalanced colour too
    sextets = [(7, (1, 0), 1), (14, (0, 1), 0), (1, (0, 2), 1), (2, (2, 0), 0)]
    unbalanced = [(1, (1, 0), 1)]
    octet = [(3, (1, 1), 1)]
    return odd_sums(sextets, x), odd_sums(unbalanced, x), odd_sums(octet, x)


def shifts(gens):
    """dim of cocycles s([a,b]) = T_a s(b) - T_b s(a), and of the changes of origin T_a v."""
    n, d = len(gens), gens[0].shape[0]
    basis = sp.Matrix.hstack(*[g.reshape(d * d, 1) for g in gens])
    rows = []
    for a in range(n):
        for b in range(a):
            com = (gens[a] * gens[b] - gens[b] * gens[a]).reshape(d * d, 1)
            f = (basis.T * basis).LUsolve(basis.T * com)
            assert basis * f == com
            block = sp.zeros(d, n * d)
            for c in range(n):
                block[:, c * d : (c + 1) * d] += f[c] * sp.eye(d)
            block[:, b * d : (b + 1) * d] -= gens[a]
            block[:, a * d : (a + 1) * d] += gens[b]
            rows.append(block)
    cocycles = n * d - sp.Matrix.vstack(*rows).rank()
    return cocycles, sp.Matrix.vstack(*gens).rank()


def sl(n):
    out = []
    for i in range(n):
        for j in range(n):
            if i != j:
                m = sp.zeros(n)
                m[i, j] = 1
                out.append(m)
    for i in range(n - 1):
        m = sp.zeros(n)
        m[i, i], m[i + 1, i + 1] = 1, -1
        out.append(m)
    return out


def adjoint(gens):
    d = gens[0].shape[0]
    basis = sp.Matrix.hstack(*[g.reshape(d * d, 1) for g in gens])
    gram = (basis.T * basis).inv() * basis.T
    return [
        sp.Matrix.hstack(*[gram * (g * h - h * g).reshape(d * d, 1) for h in gens]) for g in gens
    ]


if __name__ == "__main__":
    print("classes (field, who holds the symbol, indices on it, eta, units of the plain factor):")
    for c in classes():
        print("  ", c)
    print("sums (C3C2, C3W2, C3p1): sextets, unbalanced, octet doublets:", sums())
    for name, g in (
        ("SU(2) doublet", sl(2)),
        ("SU(2) adjoint", adjoint(sl(2))),
        ("SU(3) triplet", sl(3)),
        ("SU(3) adjoint", adjoint(sl(3))),
    ):
        print("shifts", name, "cocycles, changes of origin:", shifts(g))
