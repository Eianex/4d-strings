# ruff: noqa: E501
"""Directed tests of relations-15 (stored points, no search)."""
import json
import pathlib

import numpy as np
import pytest
from relations15_flat import Gauge
from relations15_masses import Couplings, Fields, directions
from relations15_size import UNIT2, programme
from relations15_strings import Neutral
from relations15_vacuum import System, W, spectrum

DATA = pathlib.Path(__file__).parents[1] / "data"
PTS = json.loads((DATA / "relations15_points.json").read_text())


def build(p):
    N = Neutral(p["case"], p["x"], p["w"], p["case"].endswith("c") and p["kind"] == 36)
    g = Gauge(N)
    return N, g, W(N, g), np.array(p["re"]) + 1j * np.array(p["im"])


def find(kind, conf):
    return next(p for p in PTS if p["kind"] == kind and p["confining"] == conf)


@pytest.mark.parametrize("p", PTS, ids=lambda p: f"{p['case']} {p['kind']} {p['confining']}")
def test_points_are_vacua(p):
    N, g, w, v = build(p)
    assert g.check() < 1e-9 and w.error < 1e-9
    assert np.abs(System(w, g)(v)).max() < 1e-10
    d = np.eye(v.size)[7].reshape(v.shape) * 1e-6
    f = (w.F(v + d) - w.F(v - d)) / 2e-6
    assert np.abs(f.ravel() - w.H(v)[:, 7]).max() < 1e-7                # second derivatives


@pytest.mark.parametrize("kind,conf,dim", [(36, "A1+A1+A1+A1+A3", 76), (66, "A1", 62), (38, "A1", 62)])
def test_dimension(kind, conf, dim):
    _, g, w, v = build(find(kind, conf))
    a, b, _, _ = spectrum(w, g, v)
    assert a - b == dim


def test_forced_triplet_c28():
    N, g, _, v = build(find(28, "A1+A1"))
    n = len(N.p)
    low = np.array([programme(N.p, N.A, e) for e in np.eye(n)])
    (k,) = np.flatnonzero(low > 1e-9)
    assert abs(low[k] / UNIT2 - 36) < 1e-6
    assert (np.abs(v[k])**2).sum() > low[k] - 1e-9
    K = Couplings(Fields(N, g), "d", "~d", top=1)
    assert k in {t[0] for _, _, t in K.mon}
    s = np.linalg.svd(K.matrix(v), compute_uv=False)
    assert s[1] > low[k]**.5 - 1e-6


def test_no_d_flat_is_a_charge():
    """a 66 has D = 0; the family with one sector off needs C(., n, n', n'') = 0, checked inside directions."""
    for sec in ([0, 1, 2], [-1, 1, 2], [-1, 0, 2], [-1, 0, 1]):
        directions(sec, np.random.default_rng(3))
