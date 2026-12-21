"""astra-line24 (R700-R704): full massless spectrum, vector-like pairs and two-loop su(6)
unification at the su(6)_1 k_Y = 5/3 point.

Fast (~15 s): the weights of every sigma class come from tests/data/astra_line24.json
(scripts/astra_line24.py --rebuild, ~2-10 min); the anomaly scan, irreps, vector-like counts
and betas are recomputed here; the running is checked at one point and against stored tables.
"""
from __future__ import annotations

import json
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import astra_line24 as A  # noqa: E402

from strings4d import gauge_running as gr  # noqa: E402

DATA = json.loads((ROOT / "tests" / "data" / "astra_line24.json").read_text())
AN = DATA["analysis"]
RUN = AN["running"]


def _spectrum():
    sect = A.assemble(DATA)
    return sect, A.full_irreps(sect)["total"]


def test_r700_helicity_fixed_by_anomalies():
    dims = {k: {j: len(v) for j, v in DATA["classes"][k].items()} for k in ("2", "3")}
    assert sum(dims["2"].values()) == 81 and sum(dims["3"].values()) == 128
    assert {j: n for j, n in dims["2"].items() if n} == {"2": 39, "5": 42}
    assert {j: n for j, n in dims["3"].items() if n} == {"1": 44, "3": 42, "5": 42}
    scan = A.helicity_scan(DATA)
    assert len(scan) == 12
    ok = [s for s in scan if s["consistent"]]
    assert len(ok) == 1 and (ok[0]["theta2_L"], ok[0]["theta2_R"], ok[0]["theta3_L"]) == (2, 5, 3)
    # the theta^3 right class is the CPT image of the left one
    neg5 = Counter(map(tuple, A.neg(DATA["classes"]["3"]["5"])))
    assert Counter(map(tuple, DATA["classes"]["3"]["3"])) == neg5
    sect = A.assemble(DATA)
    rows = [r for s in A.SECTORS for r in sect[s]]
    raw = json.loads(A.RAW.read_text())
    assert Counter(map(tuple, rows)) == Counter(map(tuple, raw["q12"]))   # the frozen 403
    assert A.gs_exact(rows, A._exact()[0])                                 # exact GS + gravity


def test_r701_su6_content_and_pairs():
    sect, tot = _spectrum()
    su6 = A.project(tot, (0,))
    names = {A.SU6_NAMES[k[0]]: v for k, v in su6.items()}
    assert names == {"1": 218, "6": 7, "6b": 13, "15": 3, "20": 1}
    vl = A.vector_like(su6, (0,))
    assert {A.SU6_NAMES[k[0]]: v for k, v in vl["net"].items()} == {"6b": 6, "15": 3}
    assert {A.SU6_NAMES[k[0]]: v for k, v in vl["pairs"].items()} == {"1": 218, "6b": 7, "20": 1}
    vlg = A.vector_like(tot, tuple(range(6)))
    assert sum(tot.values()) == 65
    assert (sum(vlg["pairs"].values()), sum(vlg["net"].values())) == (24, 34)
    # R555's "anomalous su(6)" is reversed-label conjugation in the 4-1-0-2-3 chain
    assert AN["r555_wrong_conjugation"] == {"6b": 10, "6": 6}


def test_r702_betas():
    _, tot = _spectrum()
    b = A.n1_betas(tot)
    assert [str(x) for x in b["b"]] == ["1", "23", "4", "4", "19", "19"]
    assert b["bb"][0][0] == F(911, 3)
    assert AN["b6_net_only"] == "-9" and AN["b6_min_su6_completion"] == "-8"
    sect, _ = _spectrum()
    y = [F(x) for x in AN["hypercharge"]]
    sm = A.sm_content(sect, y)
    net = A.sm_vector_like(sm)["net"]
    assert sorted(net.values()) == [3, 3, 3, 3, 3] and len(net) == 5       # three families
    b_full = gr.susy_betas(A.chiral_list(sm))[0]
    assert [round(x, 9) for x in b_full] == [19.0, 13.0, 10.0]            # universal 19 + gauge
    b_ext = gr.susy_betas(A.extras_list(sm))[0] + 3 * gr.np.array(gr.CASIMIR_G)
    assert [round(x, 9) for x in b_ext] == [12.4, 12.0, 13.0]


def test_r703_two_loop_running():
    r = A.low_energy(1.5e16, True, True)
    assert abs(r["sin2"] - 0.2314) < 3e-4 and abs(r["alpha_s"] - 0.1202) < 1e-3
    s2 = RUN["susy_2l"]
    assert 1.0e16 < s2["window_3pc"][0] < 1.2e16 and 1.5e16 < s2["window_3pc"][1] < 1.7e16
    assert abs(s2["best_v_sin2"]["alpha_s"] - 0.121) < 2e-3
    assert abs(RUN["above_full_2l"]["alpha_str_inv"] - 23.9) < 0.2
    assert RUN["above_full_2l"]["min_alpha_inv"] > 20
    assert RUN["b6_max"]["alpha_str_inv_10"] > 20                          # b_6 = 1 is far below
    # extras below ~1e12 GeV: Landau pole; at 1e15 GeV still a fit
    ex = {x["m_x"]: x for x in RUN["extras_scan"]}
    assert math.isnan(ex[1e9]["alpha_u_inv"]) and ex[1e15]["alpha_u_inv"] > 15


def test_r704_no_susy():
    for k in ("nosusy_1l", "nosusy_2l"):
        assert RUN[k]["window_5pc"] == [] and RUN[k]["window_3pc"] == []
        assert RUN[k]["best_v_sin2"]["v"] < 2e13 and RUN[k]["best_v_sin2"]["alpha_s"] < 0.08
