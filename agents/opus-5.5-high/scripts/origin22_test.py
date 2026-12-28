# ruff: noqa: E501, E741
"""Directed tests of origin-22:  python -m pytest -o addopts= agents/opus-5.5-high/scripts/origin22_test.py"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from origin22_half import anomaly, net, summary  # noqa: E402
from origin22_mass import Mass, scalars, vacuum  # noqa: E402
from origin22_scan import load  # noqa: E402
from origin22_turns import table  # noqa: E402

DATA = Path(__file__).parents[1] / "data" / "origin22_half.json"


def test_only_three_turns_forbid_twisted_tachyons_from_the_right_alone():
    ok = {tuple(str(x) for x in r[0]): r[2] for r in table() if r[4] and r[2] >= 1}
    assert {k: str(x) for k, x in ok.items()} == {("1/4", "1/4", "1/2"): "1", ("1/3", "1/3", "1/3"): "1", ("1/2", "1/2", "1/2"): "3/2"}


def test_half_turn_with_four_families_and_every_scalar_massive():
    r = next(x for x in json.loads(DATA.read_text())["strings"] if x["group"] == "A5+A5+A4+A4" and min((m[2] for m in x["masses"]), default=0) > 20)
    M = load(r)
    s = summary(M)
    F = s["fermions"]
    assert not s["tachyons"] and s["neutral"] == [0, 0] and len(F) == 736 and len(s["scalars"]) == 240
    assert set(net(F).values()) == {4} and sum(net(F).values()) == 736 and anomaly(F)[0] < 1e-9
    m = Mass(M)
    rows = scalars(M, m)
    assert {round(x[2], 1) for x in rows} <= {25.9, 26.0, 101.9, 102.0} and max(x[-1] for x in rows) < 1e-10
    V, n, cov = vacuum(M, m)
    assert abs(V - .0659) < 5e-4 and abs(n + 984) < 1 and cov < 1e-9


def test_all_spectra_of_the_scan_come_in_fours():
    D = [x for x in json.loads(DATA.read_text())["strings"] if x["net"]]
    assert len(D) == 185 and all(a % 4 == 0 for x in D for a, _ in x["copies"]) and np.max([x["anomaly"] for x in D]) < 1e-6


def test_half_turn_with_net_three_families_at_the_point_a1_6():
    from origin21_quarter import niemeier
    from origin22_half import Left, factors
    from origin22_points import model
    r = next(x for x in json.loads((DATA.parent / "origin22_points.json").read_text()) if 3 in x["families"].get("SU(5)", []))
    s = summary(model(Left(niemeier(r["lattice"])[0], np.array(r["frame"])), np.array(r["v"]), [np.array(x) for x in r["T"]]))
    assert not s["tachyons"] and s["neutral"] == [0, 0] and anomaly(s["fermions"])[0] < 1e-5  # the shift is stored with 9 digits
    S = next(S for n, S in factors(np.unique(np.round(np.array([x for _, x in s["vec"]]), 6), axis=0)) if n == "A4")
    d = np.round(np.array([x for _, x in s["fermions"]]) @ S.T).astype(int)
    n = [int((d == lab).all(1).sum()) for lab in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0])]
    assert n[0] - n[1] == n[2] - n[3] and abs(n[0] - n[1]) == 3, n      # the sign depends on the end of the Dynkin chain
