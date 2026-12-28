# ruff: noqa: E501, E741
"""Focused checks of the task asym-planes.  Run: pytest asym_planes_test.py (needs cypari2 for nothing: the stored model is read from data/asym_planes.json)."""
import json
import pathlib

import numpy as np
from asym_planes_anomaly import anomalies
from asym_planes_lattice import algebra, choices, states
from asym_planes_local import nets
from asym_planes_scan import SM, colour, content, net

DATA = json.loads((pathlib.Path(__file__).parents[1] / "data" / "asym_planes.json").read_text())
MODEL = DATA["model k_Y 5/3, vacuum of the rule"]


def model():
    x = [np.array(v) for v in MODEL["x"]]
    return x, states("A5^4D4", 1, x), np.array(MODEL["w"])


def test_local_theorem():
    """Colour and weak SU(2) simple with three plane Q (order 3): only A_n with n >= 4; D5 gives six; E6, E7, E8 none."""
    kinds = {t: set(nets(t, 3)[0]) - {0} for t in ("A3", "A4", "A5", "D4", "D5", "E6", "E7", "E8")}
    assert kinds == {"A3": set(), "A4": {1}, "A5": {1}, "D4": set(), "D5": {2}, "E6": set(), "E7": set(), "E8": set()}


def test_model_families_and_level():
    x, (r, k, T), w = model()
    c, w2 = colour("A5^4D4")
    assert {q: n for q, n in net(content(r, k, T, c, w2, w)).items()} == SM
    assert abs(2 * w @ w - 7 / 3 - 5 / 3) < 1e-3
    assert all(abs(p @ p - 2) < 1e-6 for p in T)
    assert sorted(n for n, _ in algebra(r[k == 0])) == ["A1"] * 6 + ["A2", "A3", "A3"]


def test_model_abelian_anomalies():
    """Hypercharge has no anomaly with anything; every U(1) direction y has tr y^3 : tr y = 1 : 24 for y^2 = 2 k (Green-Schwarz, one axion)."""
    _, (r, k, T), w = model()
    P = np.vstack([r[k == 1], T])
    c, w2 = colour("A5^4D4")
    Y = w - (c[0] + 2 * c[1]) / 3 - w2 / 2
    A = P.sum(0)
    assert abs(A @ Y) < 1e-3
    C = np.einsum("ia,ib,ic->abc", P, P, P)                            # sum p_a p_b p_c = (A_a g_bc + ...) / 12 on the span
    _, sv, vt = np.linalg.svd(P, full_matrices=False)
    B = vt[sv > 1e-6]
    C, A, g = np.einsum("abc,ia,jb,kc->ijk", C, B, B, B), B @ A, np.eye(len(B))
    G = np.einsum("a,bc->abc", A, g)
    G = G + G.transpose(1, 0, 2) + G.transpose(1, 2, 0)
    assert np.abs(C - (C * G).sum() / (G * G).sum() * G).max() < 1e-3
    assert abs((C * G).sum() / (G * G).sum() - 1 / 12) < 1e-4


def test_sign_of_the_half_turn():
    """The mixed anomalies of the half turn agree with the points in classes (0, 0, 1) and not with (1, 1, 0)."""
    x, _, w = model()
    good = {v % 2 for q in anomalies("A5^4D4 a", x, w).values() for v in q}
    bad = {v % 2 for q in anomalies("A5^4D4 a", x, w, (1, 1, 0)).values() for v in q}
    assert len(good) == 1 < len(bad)


def test_model_parity():
    """The Z2 of the vacuum: matter odd, Higgs even (up to the centre of weak SU(2)), and the first terms."""
    m = MODEL
    assert m["Q u H_u"]["least"] == 0 and m["Q d H_d"]["least"] == 4 and m["e L H_d"]["least"] == 1
    assert all(m[t]["least"] is None for t in ("u d d", "Q d L", "L L e", "L H_u"))


def test_second_model():
    """A5^4 D4 b 14: k_Y = 8/3, three families, whole charges only three d pairs and three Higgs pairs."""
    m = DATA["model k_Y 8/3, vacuum of the rule"]
    x, w = [np.array(v) for v in m["x"]], np.array(m["w"])
    r, k, T = states("A5^4D4", 4, x)
    c, w2 = colour("A5^4D4")
    cont = content(r, k, T, c, w2, w)
    assert dict(net(cont)) == SM and abs(2 * w @ w - 5) < 1e-3
    assert m["Q u H_u"]["least"] == 0 and m["e L H_d"]["least"] == 0 and m["u d d"]["least"] is None
    assert sum(len(v) for a, v in m["sectors:classes"].items() if "(" not in a) == 9


def test_number_of_vectors():
    assert len(choices("A5^4D4 a")[2]) == 144
