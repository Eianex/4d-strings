"""core-oneway: the count 3, 2, 1 redone, with and without the dilaton and the axion.

Written apart from core_newidea.py: random rational momenta, both branches of D = 4,
all polarisation pairs of the two sides, then projections.  Side of cost 1: E + K.
Side of cost 1/2: E.  Tree level, flat space, massless, exact rationals.
"""

import random
from fractions import Fraction as F
from itertools import product


def dot(a, b):
    """x0 y1 + x1 y0 + x2 y3 + x3 y2, then unit directions."""
    s = a[0] * b[1] + a[1] * b[0] + a[2] * b[3] + a[3] * b[2]
    return s + sum(x * y for x, y in zip(a[4:], b[4:], strict=True))


def lin(*terms):
    return tuple(sum(c * v[i] for c, v in terms) for i in range(len(terms[0][1])))


def boost(vs, rng):
    """Random product of reflections, exact: keeps every scalar product."""
    d = len(vs[0])
    for _ in range(4):
        while True:
            n = tuple(F(rng.randint(-4, 4)) for _ in range(d))
            if dot(n, n):
                break
        vs = [lin((1, v), (-2 * dot(v, n) / dot(n, n), n)) for v in vs]
    return vs


def config(d, rng, flip=False):
    """Three null momenta adding to zero and bases of k-perp / k; flip = other D = 4 branch."""
    u = [tuple(F(int(i == j)) for j in range(d)) for i in range(d)]
    a, abar, b, bbar = u[0], u[1], u[2], u[3]  # a.abar = b.bbar = 1
    if flip:
        b, bbar = bbar, b
    s, t = F(rng.randint(1, 5)), F(rng.randint(1, 5))
    k = [lin((s, a)), lin((t, b)), lin((-s, a), (-t, b))]
    # second vector inside the plane of the momenta, first one outside it
    out = [bbar, abar, lin((1 / s, abar), (-1 / t, bbar))]
    inn = [b, a, lin((s, a), (-t, b))]
    still = u[4:]
    vs = boost(k + out + inn + still, rng)
    k, out, inn, still = vs[:3], vs[3:6], vs[6:9], vs[9:]
    bases = []
    for q, o, i in zip(k, out, inn, strict=True):
        i = lin((1 / dot(o, i), i))  # normalised pair o.i = 1
        o = lin((1, o), (-dot(o, o) / 2, i))
        base = [o, i, *still]
        base = [lin((1, v), (F(rng.randint(-3, 3)), q)) for v in base]  # gauge shift
        assert dot(q, q) == 0 and all(dot(q, v) == 0 for v in base)
        bases.append(base)
    assert not any(lin((1, k[0]), (1, k[1]), (1, k[2])))
    return k, bases


def side(e, k):
    (x, y, z), (p, q, r) = e, k
    ee = dot(x, y) * dot(z, p) + dot(y, z) * dot(x, q) + dot(z, x) * dot(y, r)
    return ee, dot(x, q) * dot(y, r) * dot(z, p)


def states(n):
    """Basis 0, 1 = null pair, 2.. unit. Gravity waves, trace and antisymmetric states."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    trace = {(0, 1): 1, (1, 0): 1, **{(i, i): 1 for i in range(2, n)}}
    waves = [{(0, 0): 1}, {(1, 1): 1}]
    waves += [{(i, j): 1, (j, i): 1} for i, j in pairs if (i, j) != (0, 1)]
    waves += [{(i, i): 2, (0, 1): -1, (1, 0): -1} for i in range(2, n)]
    axion = [{(i, j): 1, (j, i): -1} for i, j in pairs]
    assert len(waves) + 1 + len(axion) == n * n
    return {"wave": waves, "all": [*waves, trace, *axion]}


def rank(rows):
    rows, r = [list(x) for x in rows], 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            f = rows[i][c] / rows[r][c]
            rows[i] = [x - f * y for x, y in zip(rows[i], rows[r], strict=True)]
        r += 1
    return r


def count(d, kind, rng, flip=False):
    """Number of independent joinings (EE, EK, KE, KK): sides 24+24, 24+12, 12+12."""
    k, b = config(d, rng, flip)
    n = d - 2
    tab = {t: side([b[a][t[a]] for a in range(3)], k) for t in product(range(n), repeat=3)}
    tab = {t: v for t, v in tab.items() if any(v)}
    cols = []
    for w in product(states(n)[kind], repeat=3):
        s = [F(0)] * 4
        for c in product(*(x.items() for x in w)):
            le = tab.get(tuple(x[0][0] for x in c))
            ri = tab.get(tuple(x[0][1] for x in c))
            if le and ri:
                f = c[0][1] * c[1][1] * c[2][1]
                for m, (p, q) in enumerate(product(le, ri)):
                    s[m] += f * p * q
        if any(s):
            cols.append(s)
    ee, ek, ke, kk = zip(*cols, strict=True)
    both = [x + y for x, y in zip(ek, ke, strict=True)]
    return rank([ee, both, kk]), rank([ee, ke]), rank([ee]), any(ke)


def hands():
    """D = 4, one side: E and K by the hands of the three polarisations."""
    rng, seen = random.Random(3), {"E": set(), "K": set()}
    for flip in (False, True, False, True):
        k, b = config(4, rng, flip)
        hand = [(-1, 1), (-1, 1), (-1, 1)] if flip else [(1, -1)] * 3
        for t in product((0, 1), repeat=3):
            e, kk = side([b[a][t[a]] for a in range(3)], k)
            h = tuple(sorted(hand[a][t[a]] for a in range(3)))
            for name, v in (("E", e), ("K", kk)):
                if v:
                    seen[name].add(h)
    return seen


def shift(n):
    """24 + 12: the second term acts as H on the left index, H = second derivative of the pull.

    Returns the values of H, and whether it survives between gravity waves.
    """
    diag = [n - 1] + [-1] * (n - 1)
    units = [{(i, i): 1, (j, j): -1} for i in range(n) for j in range(i + 1, n)]
    units += [{(i, j): 1, (j, i): 1} for i in range(n) for j in range(i + 1, n)]
    ww = any(sum(diag[i] * v * y.get((i, j), 0) for (i, j), v in x.items())
             for x in units for y in units)
    return sorted(set(diag)), ww


def main():
    rng = random.Random(1)
    print("hands with E != 0, one side, D = 4:", sorted(hands()["E"]))
    print("hands with K != 0, one side, D = 4:", sorted(hands()["K"]))
    assert hands() == {"E": {(-1, 1, 1), (-1, -1, 1)}, "K": {(1, 1, 1), (-1, -1, -1)}}
    print("D | joining states | ways 24+24, 24+12, 12+12 | second way present in 24+12")
    for d, kind in ((4, "wave"), (4, "all"), (5, "wave"), (5, "all"), (6, "wave")):
        for flip in (False, True):
            res = count(d, kind, rng, flip)
            print(d, kind, *res, "branch", int(flip) + 1)
            assert res == ((2, 1, 1, False) if (d, kind) == (4, "wave") else (3, 2, 1, True))
    print("n = D - 2 | relative shift by second way | between gravity waves?")
    for n in range(2, 9):
        v, ww = shift(n)
        print(n, v, ww)
        assert ww == (n > 2)


if __name__ == "__main__":
    main()
