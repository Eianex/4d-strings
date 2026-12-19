"""Nonnegative neutral insertions, Cartan D-screen and sextic graph for R474."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import lcm

import numpy as np
import sympy as sp
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from astra20_mass_screen import T, charge_key, full_singlets, integral_screen, rank_bound
from strings4d.z6ii_flat import r_rule_allows


def positive_kernel(vevs):
    charges = sp.Matrix([v[0] for v in vevs]).T
    fit = linprog([1]*len(vevs), A_eq=np.array(charges, dtype=float),
                  b_eq=np.zeros(charges.rows), bounds=(1, None), method="highs")
    assert fit.success
    q = [F(x).limit_denominator(10000) for x in fit.x]
    den = lcm(*(x.denominator for x in q))
    certificate = [int(den*x) for x in q]
    assert min(certificate) > 0
    assert charges*sp.Matrix(certificate) == sp.zeros(charges.rows, 1)
    # Multiplication by six removes the twist phase without losing positivity.
    return certificate


def sextic_graph(pos, neg, vevs, *, baseline=True, max_insertions=4):
    # Signed base encoding is injective for any comparison here: the
    # difference in each coordinate is smaller than the base, so the
    # lowest nonzero digit cannot vanish modulo the base.
    digits = max(abs(v) for w, _, _ in pos+neg+vevs for v in w)
    base = (max_insertions+2)*digits+1

    def encode(w):
        return sum(q*base**i for i, q in enumerate(w))

    source = [(encode(w), t) for w, t, _ in vevs]
    attempted = defaultdict(list)
    for i, a in enumerate(pos):
        for j, b in enumerate(neg):
            w, t = charge_key(a, b)
            attempted[-encode(w), -t % 6].append((i, j))
    raw, selected = {}, {}
    idx = range(len(vevs))
    sizes = []
    for n in range(max_insertions+1):
        for batch in combinations_with_replacement(idx, n):
            key = sum(source[i][0] for i in batch), sum(source[i][1] for i in batch) % 6
            for i, j in attempted.get(key, ()):
                raw.setdefault((i, j), batch)
                if (i, j) not in selected and r_rule_allows(
                        [(1, r[1], r[2]) for r in (pos[i], neg[j], *(vevs[k] for k in batch))]):
                    selected[i, j] = batch
        sizes.append([])
        for graph in (raw, selected):
            edges = np.array([[(i, j) in graph for j in range(len(neg))]
                              for i in range(len(pos))])
            sizes[-1].append(rank_bound(edges))
    if baseline:
        assert sizes[3] == [(457, 32), (446, 31)]
    for graph in (raw, selected):
        edges = np.array([[(i, j) in graph for j in range(len(neg))]
                          for i in range(len(pos))])
        match = maximum_bipartite_matching(csr_matrix(edges), perm_type="column")
        degrees = Counter()
        for i, j in enumerate(match):
            if j < 0:
                continue
            batch = graph[i, j]
            ops = pos[i], neg[j], *(vevs[k] for k in batch)
            assert all(sum(a) == 0 for a in zip(*(r[0] for r in ops), strict=True))
            assert sum(r[1] for r in ops) % 6 == 0
            assert graph is raw or r_rule_allows([(1, r[1], r[2]) for r in ops])
            degrees[len(ops)] += 1
        print("matched operator degrees", dict(sorted(degrees.items())), flush=True)
    return sizes


def check():
    y, singlets = full_singlets()
    pos, neg, vevs = [sorted(k for k, n in singlets.items()
                            for _ in range(n) if T.charge(k[0], y) == charge)
                      for charge in (F(1, 2), -F(1, 2), 0)]
    assert tuple(map(len, (pos, neg, vevs))) == (41, 41, 73)
    certificate = positive_kernel(vevs)
    print("positive Cartan kernel: size, total", len(certificate), sum(certificate), flush=True)
    assert integral_screen(pos, neg, vevs) == (1681, 41)
    sizes = sextic_graph(pos, neg, vevs)
    print("graph sizes (edges, rank), through degree six:", sizes, flush=True)
    assert sizes[-1] == [(1108, 41), (1092, 41)]


if __name__ == "__main__":
    check()
