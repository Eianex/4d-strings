"""Targeted test of origin-4: pytest -o addopts= FILE (PYTHONPATH as in the scripts)."""

import numpy as np
import origin4_charges as ch
import origin4_frozen8 as f8
import origin4_planes as pl
import origin4_table as tb
import pytest


def count(name):
    alg, maps, phases, sm = pl.MODELS[name]()
    rng = np.random.default_rng(7)
    x, y = (rng.normal(size=alg.n) for _ in range(2))
    for g in maps:
        assert np.abs(g @ (alg.ad(x) @ y) - alg.ad(g @ x) @ (g @ y)).max() < 1e-9
    g0 = pl.eigenspace(maps, [0] * len(maps))
    vs = [pl.eigenspace(maps, p) for p in phases]
    out = [pl.flat(alg, g0, v, rng) for v in vs]
    if sm:
        k0 = pl.commutant(alg, g0, sm)
        return g0.shape[1], out, [pl.flat(alg, k0, pl.commutant(alg, v, sm), rng) for v in vs]
    return g0.shape[1], out, None


@pytest.mark.parametrize(
    "name, want",
    [
        ("T3", (82, [(0, 0)] * 3, [(0, 0)] * 3)),
        ("SU(3)^7", (56, [(27, 3), (27, 3), (54, 6)], [(6, 0), (6, 0), (9, 0)])),
        ("M1", (34, [(9, 0), (9, 0), (3, 0)], [(9, 0), (6, 0), (2, 0)])),
        ("D=8 SU(9)^2 U(1)^2", (162, [(171, 9)], None)),
        ("D=6 E7 E8 U(1)", (386, [(63, 3)] * 2, None)),
    ],
)
def test_directions_in_which_a_plane_can_grow(name, want):
    assert count(name) == want


def test_frozen_plane_in_eight_dimensions():
    m = f8.model()
    assert m["(dim V, c)"] == [(48, 0), (48, 0)] and m["gauge roots"] == 120 and m["tachyons"] == 66
    assert m["t1"] < 1e-10 and m["t5 - x t3"] < 1e-10 and m["t3"] > 0.1


def test_wound_states_are_not_protected():
    assert (ch.t3(), ch.su3_seven(), ch.m1()) == ([3], [3], [])


def test_table():
    t = tb.linear()
    assert t["T3"] < 1e-9 and t["SU(3)^7"] < 1e-9 and t["M1"] > 1e-2
    r = {D: tb.row(D) for D in range(2, 11, 2)}
    assert tb.cpt() and [D for D in r if r[D]["C violation possible"]] == [4, 8]
    assert [D for D in r if r[D]["C violation with spacetime supersymmetry"]] == [4]
    assert [D for D in r if r[D]["anomalous"] == 1] == [D for D in r if r[D]["dual"] == 0] == [4]
    assert tb.cyclic_rule() == {1: 26, 2: 10, 3: 8, 6: 4}
