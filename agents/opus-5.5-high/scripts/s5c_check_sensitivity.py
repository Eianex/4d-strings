"""What the no-go and the 384 supports of S5c depend on.

`mirror`   the reflection P (left charge 12, right A2 along lambda_1) rebuilt from the table; which
           terms of the counts are mapped to themselves (only those can vanish by P).
`supports` the list of 384 against the stored one; conditions on the couplings that the F equations
           leave (Bernstein: |J| equations need |J| independent directions of the vevs).
`quartics` the nine terms of order 4 (stored coefficients) all on: F = 0, moduli included, asks for
           (a + t b) w = 0 with w1 - w2 + w3 = 0; smallest singular value over t / largest one.
`orders`   the same no-go if the terms of W of order 18, or 18 and 20, had coefficient zero.
Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE [stored e6_s5c_decision.json]
"""

import itertools
import json
import sys
from collections import Counter

import numpy as np
from s5c_check_census import E, matrix, rank, supports, terms
from s5c_check_exact import OUT, maximal, subset, table
from s5c_check_pairs import flat
from s5c_check_rules import DATA, E24, FIELDS, D, K, P, Q, R
from scipy.optimize import minimize

GI = np.array(D["gi"])


def mirror():
    e = np.eye(14)[12]
    q = np.round(Q - np.outer(2 * Q @ GI @ e / (e @ GI @ e), e)).astype(int)
    p = P.copy()
    p[:, 0] = -P[:, 0] - P[:, 1]
    at = {(int(k), *map(int, a), *map(int, b), *map(int, c)): i for i, (k, a, b, c) in enumerate(
        zip(K, Q, R, P, strict=True))}
    return [at[(int(k), *map(int, a), *map(int, b), *map(int, c))] for k, a, b, c in zip(
        K, q, R, p, strict=True)]


def quartics():
    d = json.loads((DATA / "e6_v21.json").read_text())["quartics"]
    v = {tuple(sorted(x["fields"])): np.array([complex(*y) for y in x["value"]]) for x in d}
    a, b = (np.array([v[tuple(sorted((*x, *y)))] for y in ((27, 40), (29, 38), (28, 39))]).T
            for x in ((5, 11), (6, 10)))
    line = np.array([[1, 0], [1, 1], [0, 1.]])

    def f(x):
        s = np.linalg.svd((a + (x[0] + 1j * x[1]) * b) @ line)[1]
        return s[-1] / s[0]
    return min(minimize(f, np.random.default_rng(i).normal(size=2) * 2, method="Nelder-Mead").fun
               for i in range(40))


def main(path):
    print("quartics:", quartics())
    part = mirror()
    assert all(part[part[i]] == i for i in range(len(FIELDS)))
    fixed = {j for j in range(24) if part[E[j]] == E[j]}
    print("E24 fields fixed by P:", [E24[j] for j in sorted(fixed)])
    t = json.loads(OUT.read_text())["strict, N=2 rule"]["terms"]
    w = [[E24.index(i) for i in x] for x in t]
    print("terms of W made of fixed fields only:", sum(set(x) <= fixed for x in w))
    blocks = json.loads((DATA / "s5c_check_pairs.json").read_text())["blocks"]
    hit = Counter()
    for a, c in blocks:
        for x, y in itertools.product(a, c):
            if sorted((part[x], part[y])) == sorted((x, y)):
                for d in range(9):
                    hit[d] += sum(set(z) <= fixed for z in terms((x, y), d, True))
    print("pair terms mapped to themselves, by order:", dict(hit))

    cen = json.loads((DATA / "s5c_check_census.json").read_text())
    sup = cen["strict"]["supports"]
    print("strict = classes:", sup == cen["classes"]["supports"])
    if path:
        old = json.loads(open(path, encoding="utf8").read())["census"]["supports"]
        print("same 384 as stored:", sorted(map(sorted, old)) == sorted(map(sorted, sup)))
    f = {i: [x for d in range(2, 10) for x in terms((int(E[i]),), d, True)] for i in range(24)}
    lack = Counter()
    for on in sup:
        s = {E24.index(i) for i in on}
        eqs = [[np.bincount(x, minlength=24) for x in f[i] if set(x) <= s] for i in range(24)]
        eqs = [np.array(x) for x in eqs if len(x)]
        worst = 0
        for r in range(1, len(eqs) + 1):
            for j in itertools.combinations(eqs, r):
                worst = max(worst, r - np.linalg.matrix_rank(np.concatenate(
                    [x[1:] - x[0] for x in j])))
        lack[len(eqs), worst] += 1
    print("(F equations, conditions on the couplings):", dict(lack))

    rng = np.random.default_rng(3)
    blk = [blocks[0], blocks[1], [[i for i in blocks[2][0] if i != 104], blocks[2][1]], blocks[3]]
    tabs = [{(x, y): supports((x, y), 8, True) for x in a for y in c} for a, c in blk]
    for name, drop in (("no terms of order 18 and 20", (18, 20)), ("no terms of order 20", (20,)),
                       ("no terms of order 18", (18,))):
        ms = [sum(1 << j for j in set(x)) for x in w if len(x) not in drop]
        sets, out = maximal(table(ms)), Counter()
        for b in sets:
            on, n = flat([E24[j] for j in subset(b)])
            if n < 8:
                out["no D-flat or extra U(1)"] += 1
                continue
            idx = np.array([sum(1 << E24.index(i) for i in on)])
            full = all(rank(matrix(a, c, tab, idx, rng))[0] == len(a)
                       for (a, c), tab in zip(blk, tabs, strict=True))
            out["all pairs heavy" if full else "some pair light"] += 1
        print(name, len(ms), "maximal", len(sets), dict(out), flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
