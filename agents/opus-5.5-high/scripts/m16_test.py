# ruff: noqa: E501
"""Targeted checks of m16.md on the stored data (run this file alone)."""

import json
from pathlib import Path

import a2cubed_rank_tests as rt
import numpy as np
from m16_point import B

DATA = Path(__file__).resolve().parents[1] / "data"
load = lambda k: json.load(open(DATA / f"m16_{k}.json"))  # noqa: E731


def test_two_force_equations():
    """The combinations without the common coupling: coefficients of S by kind, and of l."""
    g = np.array([[1, 1, -1, -1, -2, 3], [1, 0, -1, 1, -1, 4]])              # d, u, L, Q, W, 8; second: minus half of the one in the text, with e = -1
    b = np.array([B[k] for k in ("d", "u", "L", "Q", "W", "8")])
    n = np.linalg.svd(np.array(rt.K)[None])[2][1:]                           # both directions with K . n = 0
    for row, e in zip(g, (0, -1), strict=True):
        w = np.linalg.lstsq(np.vstack([b, B["e"][None]]) @ n.T, np.r_[row, e], rcond=None)
        assert np.abs(np.vstack([b, B["e"][None]]) @ n.T @ w[0] - np.r_[row, e]).max() < 1e-9


def test_count_is_one_mod_three():
    rows = load("count")
    assert len({r["key"] for r in rows}) >= 16
    ex = {}
    for r in rows:
        v = r["all on: directions - equations"]
        assert v[0] == v[1]["directions"] - v[1]["equations"] + v[1]["relations"] and (v[0] + v[1]["equations"] - r["class t"]) % 3 == 1      # every class-t field counted
        ex.setdefault(r["key"], []).append(v[0])
    assert max(ex["B5D572C08D8E"]) == max(ex["A2875013B181"]) == -2 and max(ex["3D9BBDB6B447"]) == max(ex["9099763C47ED"]) == 10 and max(ex["774B35277CC6"]) == 4


def test_every_partner_is_reached_by_both():
    for r in load("pairs"):
        for c in ("c = 0", "c = 2"):
            if not isinstance(r[c], str):
                assert r[c]["partners reached by both"] == r[c]["partners"]


def test_points():
    for r in load("points"):
        assert float(r["V"]) < 1e-50 and r["real free directions, rank, broken generators inside the set, all broken"][0] > 0


def test_proton_and_forces_never_together():
    rows = load("zeros")
    ok = [r["least largest error"] for r in rows if min(r["log10 life / limit"].values()) > 0]
    assert len(rows) == 38 and len(ok) >= 15 and 1.3 < min(ok) < 1.4         # best point with every life above its limit
    assert 0.8 < min(r["least largest error"] for r in rows) < 0.9           # best point of all: there the proton fails


def test_window_needs_a_high_scale():
    """Best error allowed by charges alone, floors 1e-2: above 1 at 3 TeV for all, below 0.5 at 1e8 GeV for all."""
    for r in load("window")["window"]:
        v = next(w for k, w in r["miss by m_S"].items() if k == "others above 1e-02, dangerous above 1e-02")
        assert v["3e+03"] > 1 and v["1e+08"] < 0.5


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("ok", k)
