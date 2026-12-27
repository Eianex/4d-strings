# ruff: noqa: E501
"""Targeted test of origin-5: pytest -o addopts= FILE (PYTHONPATH as in the scripts)."""

import math
from fractions import Fraction as Fr

import numpy as np
import origin5_grow as g
import origin5_two_sides as o
import pytest


def test_space_algebra():
    assert max(o.map_error(n)[0] for n in range(5)) < 1e-12
    assert o.space_table() == [
        (10, "SO(16)", False, "E8", False),
        (8, "SO(14)", True, "E8", False),
        (6, "SO(12)", False, "E7", False),
        (4, "SO(10)", True, "E6", True),
        (2, "SO(8)", False, "SO(10)", True),
    ]


@pytest.mark.parametrize("m, group, net", [(1, "E8 x SO(14) x U(1)^1", 4), (2, "E8 x E7 x U(1)^1", 20), (3, "E8 x E6 x SU(3)", 36)])
def test_copy_exists_in_every_dimension(m, group, net):
    D, g, n, _, tachyons, law = o.exchange_row(m)
    assert (D, g, n) == (10 - 2 * m, group, net) and law < 1e-12
    assert (tachyons > 0) == (D == 8)
    chi = o.euler([[Fr(1, 3)], [Fr(1, 3), Fr(-1, 3)], [Fr(1, 3), Fr(1, 3), Fr(-2, 3)]][m - 1])
    assert n == (chi - 4 if D == 6 else chi / 2)


def test_number_is_free_only_in_four_dimensions():
    assert {o.euler([Fr(1, n), Fr(-1, n)]) for n in (2, 3, 4, 6)} == {24}
    got = [o.gepner_three(e) for e in ((), (o.CYCLE,), (o.PHASE,), (o.CYCLE, o.PHASE))]
    assert got == [(9, -27), (27, -9), (27, -9), (81, -3)]


def test_first_charge_sum():
    for r in (4, 5, 6, 7):
        q, p = o.spinor(r)
        s = o.sums(q)
        assert all(s[d] == 0 for d in s if d < r or r % 2 == 0)
        assert r % 2 == 0 or s[r] == math.factorial(r) * p / 2
    q, p = o.family()
    s = o.sums(q)
    assert s[1] == s[3] == 0 and s[5] == -60 * p != 0


@pytest.mark.parametrize(
    "name, levels",
    [("M1", [(2, 6, 2), (2, 6, 1), (1, 2, 2), (1, 2, 1)]), ("T3", [(4, 20, 1), (3, 12, 1), (3, 12, 1), (2, 6, 1)] + [(1, 2, 1)] * 5), ("SU(3)^7", [(2, 6, 2)] * 4 + [(2, 6, 1)] * 3)],
)
def test_matter_side_is_not_a_copy(name, levels):
    (_, after), (_, before) = o.sides(name)
    assert after == levels and not o.holds_space_algebra(after)
    assert not any(n == 240 for _, n, _ in before)  # no E8 in the parent lattice, so it is not (right lattice) + E8


def test_planes_of_t3_grow_through_twisted_fields():
    rows = {(r["sector"], r["r"]): r for r in g.study()}
    assert len(rows) == 13 and sum(r["fields"] for r in rows.values()) == 466
    a, b = rows[3, g.PAIR[2]], rows[2, g.TRIPLE[2]]
    assert (a["fields"], a["c"], a["neutral c"]) == (44, 7, 6)
    assert (b["fields"], b["c"], b["neutral c"]) == (65, 5, 1)
    assert all(r["neutral c"] == 0 for r in rows.values() if r["sector"] in (1, 4))
    norms, bad, product, h2 = g.checks()
    assert norms == {1.0} and bad < 1e-6 and abs(product) < 1e-12
    assert h2 == ["0", "1/3", "2/3"]  # W needs a sum of 1 mod 3 in plane 2: fields of sector 3 (h2 = 0) and one more field never reach it
    assert g.two_planes() == (6, 8, 20, True)
    assert g.vacuum_x() == (54, 28, 14, 6)


def test_same_count_on_an_untwisted_plane():
    """Control: the untwisted field of the symmetric Z3 in D = 6 and 8 of origin-4, counted with the code used for twisted fields."""
    alg, maps, phases, _ = o.pl.d8()
    q = alg.eu
    ph = np.array([np.angle(maps[0][alg.rank + i, alg.rank + i]) / (2 * np.pi) for i in range(len(q))])
    v, g0 = q[np.abs(ph - phases[0][0]) < 1e-6], q[np.abs(ph) < 1e-6]
    assert len(v) == 171 and g.flat(v, g0)[0] == 9
