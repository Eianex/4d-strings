# ruff: noqa: E501, E741
"""CORE-53: one sentence for the three steps, and why 2 x 3 (report core-steps.md, R11740 to R11759)

  primes   turns (0, a, b, a + b) that an integer matrix can do, by the primes of their order; the lattice test for g AND for all its powers
  ways     version A: ceiling 24 / (ways to close) by the primes of the order; which orders with two different primes leave a plane
  bosons   an operation of order 2 on 24 right bosons: where the turned class starts, by the number of turned directions
  energy   the owner's third step term by term, for the three ways of writing the turn that joins 2 and 3
  copies   net number of copies of a charged type for the right-only turns of order 7, 8 and 12, next to order 6 (complete table of right states)

Exact fractions except in 'copies', which uses the table of core_short.py.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_steps.py [primes|ways|bosons|energy|copies]
"""
import sys
from collections import Counter
from fractions import Fraction as Q
from math import gcd

import numpy as np

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]


def prime_set(n):
    return tuple(p for p in range(2, n + 1) if n % p == 0 and all(p % d for d in range(2, p)))


def small(x):
    x = Q(x) % 1
    return min(x, 1 - x)


def det(angles):
    """det(1 - g) on the planes that turn"""
    return round(float(np.prod([4 * np.sin(np.pi * float(t)) ** 2 for t in angles if t % 1])), 6)


def turns(top=60):
    """{order: set of sorted angles} of (a, b, a + b) whose eigenvalues are closed under all units, up to sign, exchange and units"""
    out = {}
    for n in range(2, top + 1):
        units = [u for u in range(1, n) if gcd(u, n) == 1]
        for a in range(n):
            for b in range(a, n):
                t = [a, b, (-a - b) % n]
                g = [x for x in t if x]
                if len(g) < 2 or gcd(gcd(*g), n) != 1:
                    continue
                ev = Counter(x % n for y in g for x in (y, -y))
                if any(Counter({k * u % n: m for k, m in ev.items()}) != ev for u in units):
                    continue
                out.setdefault(n, set()).add(min(tuple(sorted(small(Q(x * u, n)) for x in t)) for u in units))
    return out


def lattice_ok(t, n):
    """right side alone: for every power, the pure right lattice of the planes it turns has a number of classes dividing det(1 - g^k);
    if that is 1 the lattice is even with one class and its rank must be a multiple of 8.  Returns the powers that fail."""
    bad = []
    for k in range(1, n):
        g = [k * x % 1 for x in t if k * x % 1]
        if g and det(g) == 1 and 2 * len(g) % 8:
            bad.append((k, 2 * len(g)))
    return bad


def primes():
    T = turns()
    print("orders up to 60 with a turn that keeps one charge of each kind and fits an integer matrix:", sorted(T))
    print("order | primes | angles | D | det(1 - g) | right side alone")
    left = Counter()
    for n, s in sorted(T.items()):
        for t in sorted(s):
            D = 4 + 2 * t.count(0)
            bad = lattice_ok(t, n)
            left[prime_set(n), D] += not bad
            print(f"  {n} | {prime_set(n)} | ({', '.join(map(str, t))}) | {D} | {det(t):.0f} | {'fits' if not bad else f'NO: power {bad[0][0]} has det 1 on a lattice of rank {bad[0][1]}'}")
    print("turns left by (primes, D):", {k: v for k, v in left.items() if v})
    assert {p for p, _ in left if len(p) > 1} == {(2, 3)}
    assert {D for (p, D), v in left.items() if v and len(p) > 1} == {4}


def psi(n):
    x = Q(n)
    for p in prime_set(n):
        x *= 1 + Q(1, p)
    return int(x)


def ways():
    print("one prime p: ceiling 24/(1 + p):", {p: str(Q(24, 1 + p)) for p in (2, 3, 5, 7, 11, 13)})
    two = {n: psi(n) for n in range(2, 200) if len(prime_set(n)) >= 2 and 2 * psi(n) <= 24}
    print("orders with two or more different primes that leave a plane (2 x ways <= 24):", two)
    four = [n for n in range(2, 200) if len(prime_set(n)) >= 2 and 4 * psi(n) <= 24]
    print("and with two planes:", four, "| smallest number of ways with two primes other than 2 x 3:", min((psi(n), n) for n in range(7, 200) if len(prime_set(n)) == 2), "| with three primes:", min((psi(n), n) for n in range(2, 400) if len(prime_set(n)) == 3), "ceiling", Q(24, 72))
    assert two == {6: 12} and not four
    best = [max(Q(24, psi(n)) for n in range(1, 400) if len(prime_set(n)) == k) for k in range(4)]
    print("most room for space with 0, 1, 2, 3 different primes:", [str(x) for x in best], "-> D at most", [str(2 + x) for x in best])


def bosons():
    print("k of the 24 right bosons turned by half a turn: start of the turned class -1 + k/16; still 24 - k; levels fit in halves only if k is a multiple of 8 (nothing done on the left)")
    for k in range(0, 25, 8):
        print(f"  k = {k}: start {-1 + Q(k, 16)}, still {24 - k}, D = {26 - k}, weight of the field that opens the class {Q(k, 16)}")


def energy():
    """one side, NS, free fields: a plane turned t gives -1/12 + t(1 - t)/2 (bosons) and -1/24 + t^2/2 (fermions)"""
    b = lambda t: -Q(1, 12) + t * (1 - t) / 2  # noqa: E731
    f = lambda t: -Q(1, 24) + t * t / 2  # noqa: E731
    for t in ((Q(1, 6), Q(1, 6), Q(1, 3)), (Q(1, 6), Q(1, 3), Q(1, 2)), (Q(1, 12), Q(1, 3), Q(5, 12))):
        rows = [(x, b(x), f(x)) for x in (Q(0), *t)]
        E = sum(x + y for _, x, y in rows)
        first = min(Q(1, 2) - x for x in t)
        print(f"turn ({', '.join(map(str, t))}): total {E}, first fermion mode {first}, lowest state kept {E + first}")
        for x, y, z in rows:
            print(f"     plane {x}: per direction boson {y / 2}, fermion {z / 2}; plane {y + z}")
        assert E + first == 0
    k = {"g": 6, "g^2": 3, "g^3": 2, "unturned": 1}
    print("left side, share of one space direction by class, ways/24/6:", {a: str(Q(n, 144)) for a, n in k.items()}, "sum", sum(Q(n, 144) for n in k.values()))
    for name, n in (("M54", (0, 0, 0)), ("M30", (2, 1, 0)), ("M43", (3, 1, 0)), ("M51", (3, 1, 1))):
        depth = 1 + sum(n)
        space = 2 * Q(12, 24)
        print(f"  {name}: depths 1 + {' + '.join(map(str, n))} = {depth}, zeros {depth - space}; (depths - zeros)/6 over 1/12 = {(depth - (depth - space)) / 6 / Q(1, 12)}; depths/6 over 1/12 = {Q(depth, 6) / Q(1, 12)}")


def copies():
    import core_short as cs
    old = cs.setting

    def setting(name):
        if name == "D6 (1,2,3)/8":
            return cs.blocks("D6")[0], np.array([4, 3, 2, 2, 1, 0]) / 8, (1, 2, 3), 8
        if name == "D5+A1 (1,3,4)/8":
            S, r = cs.blocks("D5", "A1")
            return S, np.array([4, 3, 2, 1, 0, 0, 0]) / 8 + r[1] / 2, (1, 3, 4), 8
        if name == "E6 (1,4,5)/12":
            S = old("E6 (1,1,2)/6")[0]
            return S, np.linalg.pinv(S) @ np.ones(6) / 12, (1, 4, 5), 12
        if name == "A5+A1 (1,2,3)/6":
            S, r = cs.blocks("A5", "A1")
            return S, r[0] / 6 + r[1] / 2, (1, 2, 3), 6
        return old(name)

    cs.setting = setting
    for name in ("E6 (1,1,2)/6", "A2+D4 (1,2,3)/6", "A5+A1 (1,2,3)/6", "E6 (1,4,5)/12", "A6 (1,2,4)/7", "D6 (1,2,3)/8", "D5+A1 (1,3,4)/8"):
        S, u, turn, n = setting(name)
        t = [small(Q(x, n)) for x in turn]
        assert abs(u @ u - float(sum(x * (1 - x) for x in t))) < 1e-9, name          # the shift has the energy of the turn
        # traces of g on the 6 + roots states of the first level: a turn without still direction and its shift must agree
        R = cs.Dual(S).root
        R = R[abs((R**2).sum(1) - 2) < 1e-6]
        tr = 6 + np.exp(2j * np.pi * R @ u).sum()
        w = sum(2 * np.cos(2 * np.pi * float(x)) for x in t)
        assert abs(tr - w) < 1e-6, (name, tr, w)
        tab, *_ = cs.table(name)
        by, g = {}, 0
        for (k, _, _), (a, b) in tab.items():
            by.setdefault(k, set()).add(abs(a - b))
            g = gcd(g, a - b)
        d, cl = det(t), round(np.linalg.det(S @ S.T))
        print(f"  {name:18s} classes of the lattice {cl}, det {d:.0f}, fixed points sqrt(det/classes) = {(d / cl) ** .5:.3f}; common divisor {g}; net copies by class " + "; ".join(f"{k}: {sorted(v)}" for k, v in sorted(by.items())))


if __name__ == "__main__":
    for x in ARGS or ["primes", "ways", "bosons", "energy", "copies"]:
        print(f"== {x}", flush=True)
        globals()[x]()
