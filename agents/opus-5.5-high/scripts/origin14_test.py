# ruff: noqa: E501
"""Directed test of origin-14 (about one minute).  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python -m pytest -o addopts= FILE"""
import numpy as np
import origin14_copies as oc
import origin14_four as o4
import origin14_inversion as oi
import origin14_split as os_


def test_planes():
    h, t = 1 / 2, 1 / 3
    assert [oc.planes(p)[0][1] for p in [(), (t,), (h, h), (t, t, -2 * t), (h, h, h)]] == [1, 1, 2, 3, 4]
    assert oc.planes((t, t, -2 * t))[3] and not oc.planes((h, h, h))[3]
    # with supersymmetry (sum of phi zero) and phases of order up to 12: three equal turns only at order 3
    for n in range(2, 13):
        for a in range(1, n):
            for b in range(1, n):
                p = (a / n, b / n, -(a + b) / n)
                c = max(oc.planes(p)[2], 0)
                assert c < 3 or (np.abs(np.array(p) * 3 - np.round(np.array(p) * 3)) < 1e-9).all()


def test_letters():
    for k in (1, 2, 3):
        f, b = oc.letters(k)
        assert len(f) == len(b) == k


def test_four():
    r = o4.model(np.array([-2, -1, -1, -1, -1, 0, 0, 0]) / 4, np.array([-3, -1, -1, -1, 0, 0, 0, 0]) / 4)[2]
    assert r["tachyons"] == 0 and r["roots"] == 108 and len(r["sector 0"]) == len(r["sector 2"]) == 128
    z = np.random.default_rng(3).normal(size=16)
    d, _, s3 = o4.anomaly(o4.matter(r, -1, 1), z)
    assert abs(d) < 1e-9 * max(1, abs(s3)) and abs(s3) > 1


def test_split():
    ab = {(a, b) for a, b, _, _ in os_.split()[0]}
    assert {(1, 0), (0, 3)} <= ab and {b for _, b in ab} == {0, 1, 3, 9, 27} and max(a for a, _ in ab) == 3


def test_inversion():
    r = oi.report()
    assert r["16, 16bar per plane"] == (0, 1) and r["16, 16bar at fixed points"] == [(0, 0)] * 3
    assert r["anomaly residual by twisted sign"][1] < 1e-8 and r["w V = V + a, w a = -a"] == (True, True)
    assert r["w maps fixed points n to 1 - n"] and r["w keeps U"] and r["w fixes the 16s"] and r["pairs of family charges with p.p' = -1"] == 0
