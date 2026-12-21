"""Fast checks of core-44 (R790-R793), from stored data plus one live modular transformation."""

import json
from pathlib import Path

from strings4d.core_fortyfour import (
    SUSY_TWISTS,
    Fr,
    dot,
    kac_labels,
    level_matched,
    sector_exponents,
    shift_u,
    sum_squares,
    swap_left_factor,
    swap_obstruction_table,
    unbroken_roots,
    untwisted_u3,
)

DATA = json.loads((Path(__file__).parent / "data" / "core44.json").read_text())


def test_r790_local_lemma():
    table = swap_obstruction_table(max_norm=400)
    assert set(table) == set(SUSY_TWISTS)
    for _name, (s_mod4, ok) in table.items():
        assert s_mod4 == 2 and not ok
    # every supersymmetric (n1, n2, -n1-n2) with n1, n2 not both even has S = 2 mod 4
    for n1 in range(-7, 8):
        for n2 in range(-7, 8):
            if n1 % 2 == 0 and n2 % 2 == 0:
                continue
            assert sum_squares((n1, n2, -n1 - n2)) % 4 == 2


def test_r791_kac_shifts_never_level_matched():
    ks = kac_labels()
    assert len(ks) == 27
    for s in ks:
        u = shift_u(s)
        assert (36 * dot(u, u)).denominator == 1 and int(36 * dot(u, u)) % 2 == 0
        assert not level_matched(u)


def test_r792_modular_transformation_data():
    rows = DATA["swap_shifts"]
    assert len(rows) == 27
    for r in rows:
        assert r["right36"] == [3]
        assert all(x % 2 == 0 for x in r["left36"])      # never 3: no level matching
    c = DATA["controls"]
    assert c["std_embedding V=(1/6,1/3,-1/2,0^13)"]["left"] == [3]
    assert c["bad V=(1/3,0^15)"]["left"] != [3]


def test_r792_live_one_shift():
    s = (0, 0, 0, 0, 1, 0, 0, 0, 0)
    out = sector_exponents(swap_left_factor(shift_u(s)))
    row = next(r for r in DATA["swap_shifts"] if tuple(r["kac"]) == s)
    assert out["left"] == row["left36"] == [2] and out["right"] == [3]


def test_r793_u3_adjoint():
    u = shift_u((1, 0, 0, 0, 0, 1, 0, 0, 0))      # would-be su(5)_2 x su(4)_2 x u(1)
    assert len(unbroken_roots(u)) == 20 + 12      # A4 + A3 roots
    assert untwisted_u3(u)["adjoint"] == 24 + 15 + 1
    assert not level_matched(u) and int(36 * dot(u, u)) == 20
    assert Fr(10, 3) / 2 == Fr(5, 3)               # k_Y / k2 at level-2 SU(5) (R770 ladder)
