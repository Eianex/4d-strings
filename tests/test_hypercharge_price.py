"""R580-R582 (notes/price-budget.md): the hypercharge price, its monotonicity, the single-state
floors and the anatomy of the R474 k_Y = 2 hypercharge. Fast: the R474 data are read from
tests/data/price_budget_r474.json (made by scripts/price_budget_r474.py, about 1 min).
Author: opus-5.5-high (seat C, #529), 2026-12-16."""

import json
import random
from fractions import Fraction as Fr
from pathlib import Path

from strings4d.hypercharge_price import (
    equal_charge_bound,
    inverse,
    moment_bound,
    price,
    price_from_h,
    projected_gram,
    state_floor,
)

DATA = json.loads((Path(__file__).parent / "data" / "price_budget_r474.json").read_text())


def _rand_gram(rng, n):
    a = [[Fr(rng.randint(-2, 2)) for _ in range(n)] for _ in range(n)]
    return [[sum((a[k][i] * a[k][j] for k in range(n)), Fr(0)) + (2 if i == j else 0)
             for j in range(n)] for i in range(n)]


def test_inverse_and_price_one_state():
    g = [[2, 1], [1, 2]]
    gi = inverse(g)
    assert gi == [[Fr(2, 3), Fr(-1, 3)], [Fr(-1, 3), Fr(2, 3)]]
    # one electron of momentum p, p.y = 1: k = 2 / |p|^2 (astra-line15 example)
    assert price([[2, 1]], g, [1]) == Fr(2, 1) / projected_gram([[2, 1]], g)[0][0]


def test_su5_family_costs_five_thirds():
    """Standard SU(5) hypercharge diag(-1/3,-1/3,-1/3,1/2,1/2) in the A4 lattice frame: the
    minimum over the Cartan of SU(5) with the family charges is 5/3 (literature: GUT value)."""
    # orthonormal R^5 frame, Cartan = sum-zero vectors; basis u_i = e_i - e_{i+1}
    u = [[1 if k == i else -1 if k == i + 1 else 0 for k in range(5)] for i in range(4)]
    g = [[sum(a * b for a, b in zip(x, z, strict=True)) for z in u] for x in u]

    def row(p):   # charge row of a weight p (5-vector): p . u_j
        return [sum(Fr(a) * b for a, b in zip(p, x, strict=True)) for x in u]
    e = [Fr(0)] * 5
    d_c = list(e)
    d_c[0] = Fr(1)                 # 5bar weight (a component of d^c, Y = 1/3 on 5bar weights)
    lep = list(e)
    lep[3] = Fr(1)                 # component of L, Y = -1/2
    uc = [Fr(0), Fr(1), Fr(1), Fr(0), Fr(0)]      # 10 = e_i + e_j: u^c (i, j colour)
    ec = [Fr(0), Fr(0), Fr(0), Fr(1), Fr(1)]      # e^c
    q = [Fr(1), Fr(0), Fr(0), Fr(1), Fr(0)]       # Q
    # Y on fundamental weights: (-1/3,-1/3,-1/3,1/2,1/2) -> d^c in 5bar has +1/3 = -(-1/3)
    rows = [row([-x for x in d_c]), row([-x for x in lep]), row(uc), row(ec), row(q)]
    targets = [Fr(1, 3), Fr(-1, 2), Fr(-2, 3), Fr(1), Fr(1, 6)]
    assert price(rows, g, targets) == Fr(5, 3)


def test_monotonicity_random():
    """R580: adding conditions (states or vevs with mu . Y = 0) never lowers the price."""
    rng = random.Random(11)
    for _ in range(60):
        n = rng.randint(3, 6)
        g = _rand_gram(rng, n)
        rows = [[Fr(rng.randint(-2, 2)) for _ in range(n)] for _ in range(rng.randint(1, n - 1))]
        q = [Fr(rng.randint(-3, 3), rng.choice((1, 2, 3, 6))) for _ in rows]
        base = price(rows, g, q)
        vev = [[Fr(rng.randint(-2, 2)) for _ in range(n)]]
        more = price(rows, g, q, zero_rows=vev)
        if base is None:
            assert more is None
        elif more is not None:
            assert more >= base
            h = projected_gram(rows, g)
            assert moment_bound(h, q) <= base
            assert price_from_h(h, q) == base


def test_single_state_floors():
    """R581: k_Y >= 2 y^2 / (2 - colour norm - weak norm) for untwisted-budget states."""
    assert state_floor("e^c") == 1
    assert state_floor("u^c") == Fr(2, 3)
    assert state_floor("d^c") == Fr(1, 6)
    assert state_floor("L") == Fr(1, 3)
    assert state_floor("Q") == Fr(1, 15)
    fam = sum((state_floor(s) for s in ("e^c", "u^c", "d^c", "L", "Q")), Fr(0))
    assert fam == Fr(67, 30)      # one family with mutually orthogonal projected momenta
    assert equal_charge_bound(3, Fr(1), Fr(2), Fr(1)) == Fr(3, 2)


def test_r474_projected_norms_saturate_the_caps():
    """R581 at R474: every SM class sits exactly at the largest projected norm allowed."""
    caps = {"e^c": "2", "u^c": "4/3", "d^c": "4/3", "L": "3/2", "Q": "5/6"}
    assert {k: v for k, v in DATA["norms_by_label"].items()} == {k: [v] for k, v in caps.items()}


def test_r474_anatomy():
    """R582: the price of the SM conditions is k_Y = 2; no single label reaches 2."""
    assert DATA["k_Y"] == "2" and DATA["price_sm"] == "2" and DATA["price_all_classes"] == "2"
    h = [[Fr(v) for v in r] for r in DATA["sm_h"]]
    q = [Fr(v) for v in DATA["sm_q"]]
    assert price_from_h(h, q) == 2
    assert DATA["price_by_label"] == {"e^c": "15/8", "u^c": "26/27", "d^c": "13/8", "L": "1/2",
                                      "Q": "1/3"}
    for lab, p in DATA["price_by_label"].items():
        idx = [i for i, la in enumerate(DATA["sm_labels"]) if la == lab]
        assert price_from_h([[h[i][j] for j in idx] for i in idx], [q[i] for i in idx]) == Fr(p)
    assert DATA["cheapest_three_e"]["price"] == "39/31"
    assert DATA["cheapest_three_uc"]["price"] == "5/6"
    gram = [[Fr(v) for v in r] for r in DATA["cheapest_three_e"]["gram"]]
    assert price_from_h(gram, [1, 1, 1]) == Fr(39, 31)
    assert max(gram[0][1], gram[0][2], gram[1][2]) > 1      # overlaps above 1 occur


def test_r474_vacuum_ledger():
    """R580 at R474: each non-SM singlet is either Y-neutral at no cost or cannot be made
    neutral at all; there is no intermediate price."""
    c = DATA["ledger_counts"]
    assert c == {"singlets_not_sm": 139, "neutral_at_min": 65, "free": 65, "impossible": 74}
    assert DATA["ledger_extra_prices"] == []
