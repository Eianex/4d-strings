# ruff: noqa: E501
"""a2cubed_hexality_scan.py on known symmetries and on a small invented model that has proton hexality."""

import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/scripts"
sys.path.insert(0, str(SCRIPTS))
pytest.importorskip("scipy")
import a2cubed_hexality_scan as hs  # noqa: E402
import a2cubed_proton_sym as ps  # noqa: E402


def model(extra=()):
    """Labels (B - L + 2 T3R-free part, third colour label): one field per component, free group Z^2, W = 0."""
    six = {ps.Q: 0, ps.U: 1, ps.D: 5, ps.L: 4, ps.E: 1}
    f = [(t, (c % 2, c % 3)) for t, c in six.items() for _ in range(3)] + [(ps.HU, (1, 2)), (ps.L, (1, 1))] + list(extra)
    g = ps.Group.__new__(ps.Group)
    g.f, g.eat, g.eat_type, g.div = None, np.zeros((0, 2), object), [], [0, 0]
    g.type, g.co, g.w = [t for t, _ in f], np.array([c for _, c in f], dtype=object), np.array([0, 0], dtype=object)
    g.set = {}
    for i, t in enumerate(g.type):
        g.set.setdefault(t, []).append(i)
    return hs.Net(g, ps)


def test_table():
    t = hs.table(range(2, 7))
    assert t[2] == t[3] == []                     # no order 2 or 3
    assert (2, 0, 1, 0) in t[4]                   # the known Z4 R symmetry: W has charge 2, H_u H_d has charge 0
    assert t[6] == [(0, 0, 3, 2), (0, 0, 3, 4), (2, 4, 1, 0), (4, 2, 5, 0)]  # hexality and one R symmetry, with conjugates


@pytest.mark.parametrize(("extra", "want"), [
    ((), True),
    (((ps.D, (1, 2)), (ps.bar(ps.D), (1, 1))), True),    # an extra pair that may get a mass
    (((ps.D, (1, 2)), (ps.bar(ps.D), (1, 2))), False),   # one that may not
])
def test_scan_finds_hexality(extra, want):
    net = model(extra)
    two, three = net.scan(2)[0], net.scan(3)[0]
    net.prepare(6)
    got = []
    for (a, _), (b, _) in ((x, y) for x in two for y in three):
        z = net.nets((3 * a + 2 * b)[None] % 6, 6)
        got += [c for _, c in z if hs.good(c, 6)]
    assert bool(got) == want
    assert all((c["w"], c["m"], c["x"]) == (0, 0, 3) and c["t"] in (2, 4) for c in got)
