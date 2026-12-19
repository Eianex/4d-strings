"""Find an exact nonzero sphere coefficient for a-b in the last R474 extension."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd

from astra20_remaining_invariants import A, T, epsilon, full_singlets, sp, subset
from astra20_subtracted_sphere import check

AA = ((1, 4, 5), (1, 4, 6), (2, 3, 6))
BB = ((2, 3, 5), (1, 4, 6), (1, 4, 6))
AB = ((1, 2, 4), (1, 3, 6), (4, 5, 6))
COV = (4, 6, 1)


def profile(tensors, cov):
    out = Counter()
    for a, b, c in {tensors, (tensors[0], tensors[2], tensors[1])}:
        for u, v, w in product(permutations(a), permutations(b), permutations(c)):
            z = u + v + w
            sg = epsilon(u) * epsilon(v) * epsilon(w)
            pos = [tuple(i for i, k in enumerate(z) if k == x) for x in cov]
            for i, j, k in product(*pos):
                if len({i, j, k}) < 3:
                    continue
                sign = sg * epsilon(tuple(a for p, a in enumerate(z) if p not in (i, j, k)))
                if sign:
                    out[i, j, k] += sign
                    out[j, i, k] -= sign
    return {k: x for k, x in out.items() if x}


def normalized(row):
    if not row:
        return ()
    g = gcd(*row.values())
    if row[min(row)] < 0:
        g = -g
    return tuple((k, row[k] // g) for k in sorted(row))


def census():
    a, b, c = profile(AA, COV), profile(BB, COV), profile(AB, COV)
    keys = set(a) | set(b) | set(c)
    assert all(c.get(k, 0) == a.get(k, 0) - b.get(k, 0) for k in keys)
    wedges = list(combinations(range(1, 7), 3))
    normal_a = normalized(a)
    out = {}
    for cov in (COV, (4, 6, 4), (4, 6, 6)):
        candidates = set()
        for u in wedges:
            for x, y in combinations_with_replacement(wedges, 2):
                if Counter(u + x + y) != Counter(tuple(range(1, 7)) + cov):
                    continue
                if normalized(profile((u, x, y), cov)) == normal_a:
                    candidates.add((u, x, y))
        out[cov] = candidates
    # Relabeling the three spectators and exchanging the two identical
    # A legs generates all representatives of the profile a.
    orbit = set()
    for spectator in permutations((2, 3, 5)):
        for p, q in ((4, 6), (6, 4)):
            g = dict(zip((1, 2, 3, 4, 5, 6), (1, *spectator[:2], p, spectator[2], q), strict=True))
            u, x, y = (tuple(sorted(g[j] for j in w)) for w in AA)
            orbit.add((u, *sorted((x, y))))
    assert len(orbit) == 6 and out == {COV: orbit, (4, 6, 4): set(), (4, 6, 6): set()}
    print(
        "a-b verified as a tensor functional; the six pure-a readings form one orbit.", flush=True
    )


def check_spectrum(y, spec):
    census()
    v = sorted(spec)
    neutral = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    _, fs = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))
    f3, f6 = fs[3], fs[5]
    rs = sp.Matrix([list(map(int, r)) for f in (f3, f6) for r in f.simple]).T
    piv = list(rs.T.rref()[1])
    inv = rs[piv, :].inv()

    def find(ref, p, q):
        z, k0, h0 = neutral[ref]
        hits = []
        for i, (w, k, h) in enumerate(v):
            if (k, h) != (k0, h0):
                continue
            d = sp.Matrix([a - b for a, b in zip(w, z, strict=True)])
            x = inv * d[piv, :]
            if all(a.is_integer for a in x) and rs * x == d:
                if (subset(f3, w), subset(f6, w)) == (p, q):
                    assert spec[v[i]] == 1
                    hits.append(i)
        (i,) = hits
        return i

    ar = find(8, (1,), (1, 2, 3, 5, 6))
    br = find(8, (2,), (1, 2, 3, 4, 5))
    cr = find(62, (3,), (2, 3, 4, 5, 6))
    u = find(31, (), AB[0])
    x = find(51, (), AB[1])
    z = find(51, (), AB[2])
    assert len({ar, br, cr, u, x, z}) == 6
    ops = (ar, z, u, br, cr, x)
    check(v, ((ops, ops[:3], (z, ar, u, x, cr, br)),))


if __name__ == "__main__":
    check_spectrum(*full_singlets())
