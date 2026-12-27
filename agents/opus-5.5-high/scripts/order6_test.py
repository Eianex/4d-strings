# ruff: noqa: E402, E501
"""Targeted test of task order6: python -m pytest -o addopts= agents/opus-5.5-high/scripts/order6_test.py"""

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).parent)]

import order6_class as cl
import order6_full as full
import order6_more as more
import order6_residual as residual
import order6_z3z3 as z33
import order6_z36_end as end
from origin8_twist import law

LIVE = json.loads((Path(__file__).parents[1] / "data" / "order6_live.json").read_text())
DATA = json.loads((Path(__file__).parents[1] / "data" / "order6.json").read_text())
T = np.array([np.r_[x, np.zeros(8)] for x in full.embed()[:3]])


def spectrum36(e, plane=1):
    P, A = np.array(e["P x2"]) / 2, np.array(e["A x2"]) / 2
    m = (round(P @ A) - 1) // 3
    return [P, 2 * A], more.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * e["torsion"], pl=plane)


def test_z36_three_families_triplet_and_class_failure():
    for e in DATA["z36_exact_general_Y"][:3]:
        for plane in (1, 2):
            S, (w, info, c) = spectrum36(e, plane)
            assert law(3, w / 6, info[:, 6]) < 1e-9
            Y = np.array([float(Fraction(y)) for y in e["Y"]])
            d, y = np.rint(w @ T.T / 6).astype(int), w @ Y
            for k, want in {(1, 0, 1, 1): 3, (0, 1, 0, -4): 3, (0, 1, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}.items():
                a = (d == k[:3]).all(1) & (abs(y - k[3]) < 1e-6)
                b = (d == (k[1], k[0], k[2])).all(1) & (abs(y + k[3]) < 1e-6)
                assert ((a * 1 - b * 1) * info[:, 6]).sum() == want
            v = w @ Y
            den = next(q for q in range(1, 2000) if np.abs(v * q - np.rint(v * q)).max() < 1e-7)
            assert not cl.solve(*end.prep(w, info, c, S, Y * den, den), e_last=True)[0]


def test_z33_passing_model_has_no_flat_direction():
    e = DATA["z33_passing"]
    P = [np.array(p) / 2 for p in e["P1,P2,A x2"]]
    w, info = z33.chiral(*P, *e["torsion"])
    assert law(3, w / 6, info[:, 2] * info[:, 6]) < 1e-9
    w, info, c = z33.half_turn(w, info)
    S = [2 * p for p in P]
    rows, sing, base = cl.prepare(w, info, c, S, e["Y index"])
    s, _ = cl.solve(rows, sing, base)
    assert len(s["G"]) == len(cl.solve(rows, sing, base, e_last=True)[0]["G"]) == 768
    assert {tuple(int(s["cls"][k][0]) for k in "QudLe")} and all((s["cls"]["Q"] + s["cls"]["u"] + s["cls"]["Hu"]) % 4 == 2)
    G, Ks = s["G"], s["Ks"]
    while G.shape[1] < Ks.shape[1]:
        G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
    v, k = np.array([x[0] for x in sing]), np.array([x[1] for x in sing])
    pat = np.unique((k + G @ Ks.T) % 4 == 0, axis=0)
    t = np.rint(2 * (w * (info[:, 2] * info[:, 6])[:, None]).sum(0)).astype(int)
    F = np.array(e["functionals"])
    assert (F @ t > 0).all() and len(pat) == 96
    assert all(any((v[on] @ f >= 0).all() for f in F) for on in pat)
    assert len({x[1] for x in full.r_anomaly(w, info, c, S)}) == 1


def test_live_models():
    for e in LIVE:
        P = [np.array(p) / 2 for p in e["P1,P2,A x2"]]
        w, J, c, S, Y, den = residual.model(P, *e["torsion"], e["Y"])
        assert law(3, w / 6, J[:, 6]) < 1e-9
        d, y = np.rint(w @ T.T / 6).astype(int), w @ Y
        assert abs(2 * Y @ Y - float(Fraction(e["k_Y"]))) < 1e-9
        count = {}
        for k, m in zip(map(tuple, np.c_[d, np.rint(y).astype(int)].tolist()), J[:, 6].tolist(), strict=True):
            count[k] = count.get(k, 0) + m
        net = {k: m - count.get((k[1], k[0], k[2], -k[3]), 0) for k, m in count.items() if min(k[:3]) >= 0}
        assert {k: m for k, m in net.items() if m > 0} == {(1, 0, 1, 1): 3, (0, 1, 0, -4): 3, (0, 1, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}
        # D = 0 in whole numbers with states that exist
        have = {tuple(x) for x in np.rint(2 * w).astype(int).tolist()}
        on = np.array(e["states switched on (12 p)"])
        assert all(tuple(x) in have for x in on.tolist())
        s = np.array(e["powers"][:-1]) @ on                      # the last number is the anomalous term
        t = np.rint(2 * (w * J[:, 6][:, None]).sum(0)).astype(int)
        k = np.nonzero(t)[0][0]
        assert s[k] * t[k] < 0 and (s * t[k] == t * s[k]).all()
        assert e["operators"] == ["Q u Hu", "Q d Hd", "L e Hd", "L L Hu Hu"]


def test_live_model_masses_and_operators():
    e = next(x for x in LIVE if x["id"] == [314, 1424, 0, 1, 0])
    assert all(v == {"points": 3} for v in e["net matter by place"].values())
    P = [np.array(p) / 2 for p in e["P1,P2,A x2"]]
    w, J, c, S, Y, den = residual.model(P, *e["torsion"], e["Y"])
    rows, sing, base = end.prep(w, J, c, S, Y * den, den)
    sol, _ = cl.solve(rows, sing, base, e_last=True)
    m = residual.massless(w, J, c, S, Y, den, sol, sing)
    assert [(k[1:], v) for k, v in m.items()] == [((True, 0, ("Q u Hu", "Q d Hd", "L e Hd", "L L Hu Hu")), 28)]
