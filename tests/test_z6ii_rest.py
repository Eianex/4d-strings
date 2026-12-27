"""Stored three-family contents of Z2 x Z6-II (agents/opus-5.5-high/reports/local-z6ii-rest.md)."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

BASE = Path(__file__).parents[1] / "agents/opus-5.5-high"
sys.path.insert(0, str(BASE / "scripts"))
sc = pytest.importorskip("e6_z6i_scan")
zr = pytest.importorskip("z6ii_rest_index")

ROWS = json.loads((BASE / "data/z6ii_rest_models.json").read_text(encoding="utf8"))


@pytest.mark.parametrize("i", [3, 8, 16])
def test_three_families_and_forced_pair(i):
    row = ROWS[i]["row"]
    d, h = (np.array(row[k]) / 216 for k in ("216 d", "216 h"))
    delta = None if row["216 delta"] is None else np.array(row["216 delta"]) / 216
    m = zr.Model(row["case"], d, h, row["k"], delta)
    frame = tuple(np.array(x) for x in row["frame"])
    assert m.rank_kept() and not m.extra_gravitini()
    r, extra = m.vectors()
    assert extra == 0 and sc.roots_in_span(r, [frame])[0] == 8
    q, n = m.net()
    assert np.abs(sc.weight_counts(q, n, [frame])).tolist() == [[3] * 5]
    phases = []  # F / 2 is a root of the quotient by x with eta phase 1/2: one pair (3, 2, -5/6)
    for a in (0, 1):
        q, _, ph, w = m.left(a, 0)
        hit = (np.abs(sc.euclid(q) - frame[3] / 2).max(1) < 1e-5) & (w > 0)
        phases += (ph[hit] % 1).tolist()
    assert phases and np.allclose(phases, 0.5)
    m = zr.Model(row["case"], np.zeros(24), h, 0, delta) if i == 3 else None
    assert m is None or not m.rank_kept()  # x without its own shift: rank 22
