# ruff: noqa: E501, E741
"""core-allways: is every way of closing the string as good as any other, and does that choose 2 x 3? (report core-allways.md)

  closings  orders N <= 24: families of ways to close, which are joined by exchanges, room for space under both rules
  groups    abelian groups G: does undoing any part H give an operation of the same type, (G/H) x H^ = G?
  halves    two half turns: the right side of the ways that use both of them, one spin structure at a time
  parity    even lattices of rank six with a third that leaves no direction still: 3 enters |R*/R| an odd number of times
  masses    denominators of the masses of all states in the lists of core-four (needs core_needs3.py, branch core-needs3)

Exact arithmetic (integers and fractions), except the inverse Gram matrices of 'masses', rounded with an assertion.
"""
import random
import sys
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import gcd, lcm, prod

ARGS = sys.argv[1:]


def primes(n):
    return [p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, p))]


def closings():
    print("N | ways psi | families | joined by exchanges | D - 2 if only the unturned class is below zero: 24/psi | if all families are alike: 24 x families/psi")
    for N in range(1, 25):
        psi = Fr(N)
        for p in primes(N):
            psi *= 1 + Fr(1, p)
        divs = [d for d in range(1, N + 1) if N % d == 0]
        fam = {d: sum(gcd(k, gcd(d, N // d)) == 1 for k in range(1, gcd(d, N // d) + 1)) for d in divs}
        assert sum(Fr(N, d * gcd(d, N // d)) * f for d, f in fam.items()) == psi  # widths add up to the ways
        Q = [q for q in divs if gcd(q, N // q) == 1]
        one = {prod(p ** (e if q % p else v - e) for p, v, e in [(p, val(N, p), val(N, p)) for p in primes(N)]) for q in Q}
        cusps = sum(fam.values())
        print(f"{N:2d} | {psi} | {cusps} | {len(one)}{'  ALL' if len(one) == cusps else ''} | {24 / psi} | {24 * cusps / psi}")


def val(n, p):
    k = 0
    while n % p == 0:
        n, k = n // p, k + 1
    return k


def kind(els, add, zero):
    """isomorphism type of a finite abelian group: number of elements of each order"""
    c = Counter()
    for x in els:
        y, k = x, 1
        while y != zero:
            y, k = add(y, x), k + 1
        c[k] += 1
    return c


def groups():
    for G in [(n,) for n in range(2, 13)] + [(2, 2), (2, 4), (3, 3), (2, 2, 2), (2, 6), (2, 2, 3, 3)]:
        els = list(product(*map(range, G)))
        add = lambda x, y: tuple((a + b) % n for a, b, n in zip(x, y, G, strict=True))  # noqa: E731, B023
        zero = (0,) * len(G)
        subs, todo = {frozenset([zero])}, [frozenset([zero])]
        while todo:
            H = todo.pop()
            for x in els:
                if x in H:
                    continue
                K, y = set(H), x
                while y not in H:
                    K |= {add(h, y) for h in H}
                    y = add(y, x)
                K = frozenset(K)
                if K not in subs:
                    subs.add(K)
                    todo.append(K)
        want, bad = kind(els, add, zero), []
        for H in subs:
            cos = {frozenset(add(h, x) for h in H) for x in els}
            of = {x: c for c in cos for x in c}
            plus = lambda a, b: (of[add(next(iter(a[0])), next(iter(b[0])))], add(a[1], b[1]))  # noqa: E731, B023
            if kind(list(product(cos, H)), plus, (of[zero], zero)) != want:  # H^ is isomorphic to H
                bad.append(len(H))
        print(" x ".join(f"Z{n}" for n in G), "| parts", len(subs), "|", "every part undone gives the same type" if not bad else f"fails when undoing a part of order {sorted(set(bad))}")


def halves():
    # theta function of a plane with characteristic (a, b) in halves; (1, 1) is odd and vanishes
    turn = {(0, 0): (0, 0, 0, 0), (1, 0): (0, 1, 1, 0), (0, 1): (0, 0, 1, 1), (1, 1): (0, 1, 0, 1)}
    zero = alive = 0
    for h, k in product(turn, repeat=2):
        span = h != (0, 0) and k != (0, 0) and h != k
        dead = all(any(((a + x) % 2, (b + y) % 2) == (1, 1) for x, y in zip(turn[h], turn[k], strict=True)) for a, b in product((0, 1), repeat=2))
        assert dead == span
        zero, alive = zero + dead, alive + (not dead)
    print(f"two half turns: {zero} pairs of 16 use both half turns; there each of the four spin structures has a vanishing plane, so any signs give zero; the other {alive} do not vanish term by term")


def det(M):
    M, d = [[Fr(x) for x in r] for r in M], Fr(1)
    for c in range(len(M)):
        p = next((r for r in range(c, len(M)) if M[r][c]), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p], d = M[p], M[c], -d
        d *= M[c][c]
        for r in range(c + 1, len(M)):
            f = M[r][c] / M[c][c]
            M[r] = [x - f * y for x, y in zip(M[r], M[c], strict=True)]
    return d


def parity():
    rng, seen = random.Random(1), Counter()
    for planes in (1, 2, 3):
        tried = 0
        while tried < 2000:
            # integral bilinear form invariant under w: (x_i, w^k y_j) from a_ij + b_ij w, average over the third
            n = 2 * planes
            A = [[0] * n for _ in range(n)]
            W = [[0] * n for _ in range(n)]
            for i in range(planes):  # w e = f, w f = -e - f
                W[2 * i + 1][2 * i], W[2 * i][2 * i + 1], W[2 * i + 1][2 * i + 1] = 1, -1, -1
            for i in range(planes):
                a = 2 * rng.randint(1, 4)
                A[2 * i][2 * i], A[2 * i + 1][2 * i + 1], A[2 * i][2 * i + 1], A[2 * i + 1][2 * i] = a, a, -a // 2, -a // 2
                for j in range(i):
                    p, q = rng.randint(-3, 3), rng.randint(-3, 3)
                    # (e_i, e_j) = p, (e_i, f_j) = q, (f_i, f_j) = p, (f_i, e_j) = -p - q
                    for (r, s), v in {(0, 0): p, (0, 1): q, (1, 1): p, (1, 0): -p - q}.items():
                        A[2 * i + r][2 * j + s] = A[2 * j + s][2 * i + r] = v
            WAW = [[sum(W[k][i] * A[k][l] * W[l][j] for k in range(n) for l in range(n)) for j in range(n)] for i in range(n)]
            assert WAW == A
            d = det(A)
            if d <= 0:
                continue
            tried += 1
            seen[planes, val(int(d), 3) % 2] += 1
    for (p, v), c in sorted(seen.items()):
        print(f"{p} planes turned by a third: {c} random even lattices, 3 enters the determinant an {'odd' if v else 'even'} number of times")


def masses():
    import numpy as np
    sys.argv = sys.argv[:1]
    import core_four as cf
    import core_needs3 as cn
    for name in cf.CASES:
        case, tab = cf.Case(name), Counter()
        for st in case.strings():
            N = cn.pure_one(case, st)
            G = np.round(N.N @ N.N.T)
            inv = np.linalg.inv(G) * N.det
            M = np.round(inv).astype(int)
            assert abs(inv - M).max() < 1e-4 and (M @ G.astype(int) == N.det * np.eye(len(G), dtype=int)).all()
            den = lcm(*[Fr(int(M[i, j]), N.det * (2 if i == j else 1)).denominator for i in range(len(M)) for j in range(i + 1)])
            tab[N.det, val(N.det, 3) % 2, den] += 1
        print(name, "|", "; ".join(f"{c} strings: |N*/N| = {d}, threes {'odd' if o else 'even'}, energies in units 1/{q}" for (d, o, q), c in sorted(tab.items())), flush=True)


if __name__ == "__main__":
    {"closings": closings, "groups": groups, "halves": halves, "parity": parity, "masses": masses}[ARGS[0]]()
