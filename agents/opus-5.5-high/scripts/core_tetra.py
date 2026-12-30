"""Core-tetra: half turns and the round of the three planes as one group of twelve.

Exact parts use fractions and permutations; the mixing part draws random matrices that
respect the symmetry (fixed seed) and only checks identities. Runs in a few seconds.
"""

from fractions import Fraction as F
from itertools import combinations, permutations, product

import numpy as np


def mul(p, q):
    return tuple(p[i] for i in q)


def close(gens, n=4):
    group = {tuple(range(n))}
    while True:
        new = {mul(g, h) for g in group for h in gens} | group
        if new == group:
            return frozenset(group)
        group = new


def cycles(p):
    seen, out = set(), []
    for i in range(len(p)):
        k = 0
        while i not in seen:
            seen.add(i)
            i, k = p[i], k + 1
        if k:
            out.append(k)
    return sorted(out)


def sign(p):
    return (-1) ** sum(k - 1 for k in cycles(p))


def exterior(p, k):
    """Trace of a permutation of n planes on the k-th exterior power."""
    total = 0
    for s in combinations(range(len(p)), k):
        image = [p[i] for i in s]
        if set(image) == set(s):
            total += sign(tuple(s.index(x) for x in image))
    return total


def characters(group):
    """Homomorphisms e: G -> powers of i with e(g)^2 = det(g): the choices of spin lift."""
    elements = sorted(group)
    gens = []
    while close(gens or [tuple(range(4))]) != group:
        gens.append(next(g for g in elements if g not in close(gens or [tuple(range(4))])))
    found = []
    for values in product(range(4), repeat=len(gens)):
        e = {tuple(range(4)): 0}
        todo, good = [tuple(range(4))], True
        while todo:
            g = todo.pop()
            for x, v in zip(gens, values, strict=True):
                h, w = mul(g, x), (e[g] + v) % 4
                if h not in e:
                    e[h] = w
                    todo.append(h)
                elif e[h] != w:
                    good = False
        if good and all((-1) ** e[g] == sign(g) for g in group):
            found.append(e)
    return found


def four_planes():
    print("== groups that shuffle four planes and can take each to any place")
    all4 = list(permutations(range(4)))
    groups = {close([a, b]) for a in all4 for b in all4}
    kinds = {}
    for g in groups:
        if len({p[0] for p in g}) == 4:
            pairs = {(p[0], p[1]) for p in g}
            key = (len(g), tuple(sorted(str(cycles(p)) for p in g)), len(pairs) == 12)
            kinds[key] = g
    for (order, _, two), g in sorted(kinds.items(), key=lambda x: x[0][0]):
        still = F(sum(sum(p[i] == i for i in range(4)) for p in g), order)
        best = 0
        lifts = characters(g)
        for e in lifts:
            for half in (0, 1):
                inv = sum(
                    (1j ** (-e[p])) * sum(exterior(p, k) for k in range(half, 5, 2)) for p in g
                )
                best = max(best, round((inv / order).real))
        chiral = any(
            mul(p, q) == mul(q, p) and len({x[0] for x in close([p, q])}) == 4 for p in g for q in g
        )
        name = {4: "cycle of four" if [4] in map(cycles, g) else "two half turns"}.get(
            order, {8: "square", 12: "A4", 24: "S4"}.get(order)
        )
        print(
            f"{name:15s} order {order:2d}  still planes {still}  spin lifts {len(lifts)}"
            f"  supercharge states of 8 kept {best}  every pair alike {two}"
            f"  handed pair of operations {chiral}"
        )


def energies():
    print("== right NS start of each kind of operation (four planes, one is space)")
    group = close([(1, 0, 3, 2), (0, 2, 3, 1)])
    def boson(t):
        return -F(1, 24) + t * (1 - t) / 4  # one real direction
    def fermion(t):
        return -F(1, 48) + t * t / 4
    total = F(0)
    for kind in ([1, 1, 1, 1], [2, 2], [1, 3]):
        n = sum(cycles(p) == kind for p in group)
        angles = [min(F(j, k), 1 - F(j, k)) for k in kind for j in range(k)]
        start = 2 * sum(boson(t) + fermion(t) for t in angles)
        total += n * start
        costs = sorted({min(t, F(1, 2) - t) if t else F(1, 2) for t in angles})
        print(f"cycles {kind}: {n} operations, angles {list(map(str, angles))}, start {start},"
              f" cheapest quantum {costs[0]}")
    t = F(1, 3)
    print("terms of one direction, still:", boson(F(0)), fermion(F(0)), " third:", boson(t),
          fermion(t))
    print("sum over the twelve:", total)
    print("left start of r, only the six coordinates turned:", -1 + 2 * F(1, 9),
          " with three left pairs moved too:", -1 + 3 * F(1, 9))
    print("(a multiple of 1/3 is needed to divide by r)")


def counting():
    print("== families when r divides: only commuting pairs without a common still plane count")
    group = close([(1, 0, 3, 2), (0, 2, 3, 1)])
    pairs = [(p, q) for p in group for q in group if mul(p, q) == mul(q, p)]
    good = [x for x in pairs if len({y[0] for y in close(list(x))}) == 4]
    print("commuting pairs", len(pairs), " handed", len(good), " all made of half turns:",
          all(cycles(p) != [1, 3] and cycles(q) != [1, 3] for p, q in good))
    print("net after = net before x 4 / 12 = one third; 48 ->", F(48 * 4, 12))
    published = [(6, 4), (11, 3), (3, 3), (7, 7), (7, 3), (7, 3), (5, 5), (7, 3), (5, 5), (19, 3),
                 (3, 3), (11, 3), (3, 3), (7, 3), (7, 3)]
    print("published A4 geometries (arXiv:1304.7742):", len(published), "net",
          sorted({a - b for a, b in published}))


def flavour():
    print("== family group: signs of the classes and the round")
    r = np.roll(np.eye(3, dtype=int), 1, axis=0)
    a, b = np.diag([1, -1, -1]), np.diag([-1, 1, -1])
    group = {tuple(np.eye(3, dtype=int).ravel())}
    while True:
        new = {tuple((np.array(g).reshape(3, 3) @ x).ravel()) for g in group for x in (r, a, b)}
        if new <= group:
            break
        group |= new
    chi = sum(np.trace(np.array(g).reshape(3, 3)) ** 2 for g in group) / len(group)
    print("order", len(group), " families form one irreducible triplet:", chi == 1)
    rng = np.random.default_rng(144)
    def cplx(*s):
        return rng.normal(size=s) + 1j * rng.normal(size=s)
    def left(m):
        return np.linalg.eigh(m @ m.conj().T)[1]
    def ring():
        return sum(c * np.linalg.matrix_power(r, k) for k, c in enumerate(cplx(3)))
    w1 = w2 = w3 = 0.0
    split = []
    for _ in range(2000):
        ue = left(ring())
        s = cplx(3, 3)
        s = s + s.T
        keep2 = (s + a @ s @ a) / 2
        mix = np.abs(ue.conj().T @ left(keep2)) ** 2
        w1 = max(w1, min(np.abs(mix[:, k] - 1 / 3).max() for k in range(3)))
        q = np.abs(ue.conj().T @ left(ring())) ** 2
        w2 = max(w2, np.abs(np.sort(q, axis=1) - [0, 0, 1]).max())
        d1, d2 = (left(np.diag(cplx(3))) for _ in range(2))
        q = np.abs(d1.conj().T @ d2) ** 2
        w3 = max(w3, np.abs(np.sort(q, axis=1) - [0, 0, 1]).max())
        keep3 = (s + r @ s @ r.T + r.T @ s @ r) / 3
        m = np.linalg.svd(keep3, compute_uv=False)
        split.append(min(abs(m[0] - m[1]), abs(m[1] - m[2])))
    print(f"charged keep the round, neutrinos one sign: a column of thirds, worst error {w1:.0e}")
    print(f"both keep the round: no mixing, worst error {w2:.0e}")
    print(f"both keep the signs: no mixing, worst error {w3:.0e}")
    print(f"neutrinos keep the round: two equal masses, worst gap {max(split):.0e}")
    swap = np.array([[-1, 0, 0], [0, 0, 1], [0, 1, 0]])
    full = {tuple((np.array(g).reshape(3, 3) @ x).ravel()) for g in group for x in (a @ a, swap)}
    print("with the swaps of two planes: order", len(full), " columns when the charged keep the"
          " round and the neutrinos one operation of order two:")
    w = np.exp(2j * np.pi / 3)
    ring_basis = np.array([[1, w**k, w ** (2 * k)] for k in range(3)]) / 3**0.5
    seen = {}
    for g in full:
        m = np.array(g).reshape(3, 3)
        if np.trace(m) == -1 and (m @ m == np.eye(3)).all():
            axis = np.linalg.eigh(m)[1][:, -1]
            key = tuple(sorted(np.round(np.abs(ring_basis @ axis) ** 2, 6)))
            seen[key] = seen.get(key, 0) + 1
    for key, n in sorted(seen.items()):
        print("  ", [str(F(float(x)).limit_denominator(12)) for x in key], "from", n, "operations")
    s13 = 0.02215
    s12 = 1 / (3 * (1 - s13))
    print(f"sin2 th12 = 1/3/(1 - {s13}) = {s12:.4f}; JUNO 0.3092 +- 0.0087: "
          f"{(s12 - 0.3092) / 0.0087:.1f} sigma")
    s12 = 1 - 2 / (3 * (1 - s13))
    print(f"column 2/3, 1/6, 1/6 as the first: sin2 th12 = {s12:.4f}, "
          f"{(s12 - 0.3092) / 0.0087:.1f} sigma")
    x = 0.003
    print("equal planes, three-field terms: heavy h + 2t, light h - t twice; light/heavy ="
          f" {x} needs h/t = {(1 + 2 * x) / (1 - x):.4f}")


def house():
    print("== right lattice D6, three pairs of coordinates, left charges untouched")
    rnd = np.zeros((6, 6), int)
    for i in range(6):
        rnd[(i + 2) % 6, i] = 1
    a = np.diag([1, 1, -1, -1, -1, -1])
    half = np.full(6, F(1, 2))
    vec = np.array([F(int(i == 0)) for i in range(6)])
    def inside(v):
        return all(x.denominator == 1 for x in v) and sum(v) % 2 == 0
    fine = all(inside(g.dot(v) - v) for g in (rnd, a) for v in (half, vec, half - vec))
    print("classes of the dual lattice not moved:", fine, " turned part D4, det 4: copies",
          int((16 / 4) ** 0.5))


if __name__ == "__main__":
    four_planes()
    energies()
    counting()
    flavour()
    house()
