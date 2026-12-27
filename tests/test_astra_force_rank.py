"""Numerical controls on the historical walk, not a test of vacuum selection."""

import json
from pathlib import Path

import numpy as np


def test_log_pairs_exclude_constant_power_product():
    data = Path(__file__).resolve().parents[1] / "agents/astra/force_walk.json"
    logs = np.array(json.loads(data.read_text()))
    assert logs.shape == (298, 2)
    assert np.isfinite(logs).all()
    # ln(J1^a J2^b) constant would give a common normal (a,b).
    # Two disjoint triples already rule it out, even with 1e-5 log errors.
    for block in np.split(logs, 2):
        delta = block[1:3] - block[0]
        assert np.linalg.svd(delta, compute_uv=False)[-1] > 0.1
    assert np.linalg.svd(logs - logs.mean(0), compute_uv=False)[-1] > 93


def test_restored_sources_at_historical_point():
    agents = Path(__file__).resolve().parents[1] / "agents"
    data = json.loads((agents / "astra/force_terms.json").read_text())
    points = json.loads((agents / "opus-5.5-high/data/b565_vacua.json").read_text())
    row = points["B565D9970A05 class 23, seed 1, degree 8"]
    v = [complex(*z) for z in row["v"]]
    assert len(v) == len(data["ids"]) == 69
    old, added = (set(map(tuple, data[k])) for k in ("old", "added"))
    assert not old & added and (len(old), len(added)) == (1438, 74)
    live = [r for r in added if sum(v[i] == 0 for i in r) <= 1]
    assert len(live) == 30
    for i, j in [(66, 31), (67, 30)]:
        assert v[i] == 0
        assert [r for r in live if i in r] == [(1, 29, j, 33, 38, 58, i)]
        assert abs(v[1] * v[29] * v[j] * v[33] * v[38] * v[58]) > 3e-7
    # Two external fields, plus the nonzero background factors.
    for mass in data["masses"].values():
        assert len(mass) == 629
        assert [len(r) + 2 for r in mass if all(v[i] for i in r)] == [9] * 8


def test_unique_degree_nine_source_and_limits():
    root = Path(__file__).resolve().parents[1] / "agents/astra"
    terms = json.loads((root / "force_source.json").read_text())
    assert all(terms[str(k)] == [] for k in range(3, 9))
    assert terms["9"] == [[11, 13, 20, 35, 35, 53, 54, 55]]
    assert len(terms["10"]) == 22 and len(terms["11"]) == 40
    assert all({53, 54} <= set(row) for rows in terms.values() for row in rows)
    data = json.loads((root / "force_terms.json").read_text())
    assert data["ids"][15] == 46
    assert all(15 not in row for row in terms["9"])
    agents = root.parent
    points = json.loads((agents / "opus-5.5-high/data/b565_vacua.json").read_text())
    point = points["B565D9970A05 class 23, seed 1, degree 8"]
    active = set(point["fields on"])
    for rows in data["masses"].values():
        live = [r for r in rows if set(r) <= active]
        assert set.intersection(*map(set, live)) == {20}
