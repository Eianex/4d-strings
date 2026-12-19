"""Optimistic charge/twist bounds on the R474 half-charge singlet mass matrix."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp
from astra_line20_audit import A, cases
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from sympy.matrices.normalforms import hermite_normal_form

# isort: split
from strings4d import three_family_point as T

# isort: split
from strings4d.hidden_neutral_scan import (
    UntwistedData,
    chiral_weights_fast,
    net_spectrum_fast,
    weight_matrix,
)

# isort: split
from strings4d.hidden_shift_scan import shift_coordinates

# isort: split
from strings4d.niemeier_e6_shift import all_sectors

# isort: split
from strings4d.z6ii_flat import left_handed_with_r, r_rule_allows


def full_singlets():
    p = [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6]
    (case,) = [
        r for r in cases() if r["p"] == p and r["pair"] == [4, 2] and r["s1"] == [0, 0, 0, 1, 0, 0]
    ]
    mo = A._model()
    model, b, g, _ = mo
    ts, facs = A.setup_point(tuple(case["s1"]), tuple(map(tuple, p)))
    a = shift_coordinates(mo, ts)
    y = list(map(F, case["y"]))
    rows = left_handed_with_r(all_sectors(model, a))
    wm = weight_matrix(g, b)
    grouped = defaultdict(Counter)
    weights = Counter()
    for (q, t, rb), n in rows.items():
        w = [sum(F(x) * row[j] for x, row in zip(q, wm, strict=True)) * T.SCALE for j in range(24)]
        assert all(x.denominator == 1 for x in w)
        w = tuple(map(int, w))
        grouped[t, rb][w] += n
        weights[w] += n
    anti = Counter({w: weights[w] - weights[tuple(-i for i in w)] for w in weights})
    assert +anti == +chiral_weights_fast(net_spectrum_fast(mo, a, UntwistedData(mo)), wm)
    singlets = Counter()
    for (t, rb), wt in grouped.items():
        for w, n in T.decompose(wt, [facs[4], facs[2]]).items():
            if not any(facs[4].labels(w) + facs[2].labels(w)):
                assert n > 0
                singlets[w, t, rb] += n
    return y, singlets


def rank_bound(edges):
    match = maximum_bipartite_matching(csr_matrix(edges), perm_type="column")
    pairs = {(left_index, r) for left_index, r in enumerate(match) if r >= 0}
    assert len({r for _, r in pairs}) == len(pairs)
    assert all(edges[left_index, r] for left_index, r in pairs)
    # Independent upper witness: alternating reach gives a vertex cover.
    reverse = {r: left_index for left_index, r in pairs}
    seen_l, seen_r = {left_index for left_index, r in enumerate(match) if r < 0}, set()
    queue = list(seen_l)
    for left_index in queue:
        for r in np.flatnonzero(edges[left_index]):
            if r in seen_r or r == match[left_index]:
                continue
            seen_r.add(r)
            mate = reverse[r]  # no augmenting path
            if mate not in seen_l:
                seen_l.add(mate)
                queue.append(mate)
    assert all(
        left_index not in seen_l or r in seen_r
        for left_index, r in zip(*np.nonzero(edges), strict=True)
    )
    assert len(match) - len(seen_l) + len(seen_r) == len(pairs)
    return int(edges.sum()), len(pairs)


def charge_key(a, b):
    return tuple(x + y for x, y in zip(a[0], b[0], strict=True)), (a[1] + b[1]) % 6


def integral_screen(pos, neg, vevs):
    h = hermite_normal_form(sp.Matrix([w + (t,) for w, t, _ in vevs] + [(0,) * 24 + (6,)]).T)
    rs = list(h.T.rref()[1])
    inverse = h[rs, :].inv()

    @cache
    def belongs(vec):
        v = sp.Matrix(vec)
        d = inverse * v[rs, :]
        return all(q.is_integer for q in d) and h * d == v

    edges = np.array([[belongs(w + (t,)) for w, t in (charge_key(a, b) for b in neg)] for a in pos])
    assert len(rs) == 13
    return rank_bound(edges)


def finite_screen(pos, neg, vevs, cap):
    keys = defaultdict(list)
    for n in range(cap + 1):
        for batch in combinations_with_replacement(vevs, n):
            charges = tuple(-sum(w[j] for w, _, _ in batch) for j in range(24))
            twist = -sum(t for _, t, _ in batch) % 6
            keys[charges, twist].append(batch)
    raw = np.array([[charge_key(a, b) in keys for b in neg] for a in pos])
    selected = np.array(
        [
            [
                any(
                    r_rule_allows([(1, r[1], r[2]) for r in (a, b, *batch)])
                    for batch in keys.get(charge_key(a, b), ())
                )
                for b in neg
            ]
            for a in pos
        ]
    )
    return rank_bound(raw), rank_bound(selected)


def check():
    y, singlets = full_singlets()
    pos, neg, vevs = [
        sorted(k for k, n in singlets.items() for _ in range(n) if T.charge(k[0], y) == charge)
        for charge in (F(1, 2), -F(1, 2), 0)
    ]
    assert tuple(map(len, (pos, neg, vevs))) == (41, 41, 73)
    assert not any(any(w[18:]) for w, _, _ in vevs)
    result = integral_screen(pos, neg, vevs)
    assert result == (1681, 41)
    print("charge/twist group completion:", result, flush=True)
    for cap in range(4):
        raw, selected = finite_screen(pos, neg, vevs, cap)
        print(
            "insertions:", cap, "charge/twist:", raw, "with known R filters:", selected, flush=True
        )
        assert raw == ((4, 4), (31, 7), (203, 11), (457, 32))[cap]
        assert selected == ((0, 0), (20, 6), (182, 10), (446, 31))[cap]


if __name__ == "__main__":
    check()
