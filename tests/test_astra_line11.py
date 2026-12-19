"""R225-: gauge-coupling running for the P2 vacuum (astra's line, #130; opus-5.5-high, 2026-12-16).

Note: notes/astra-line11.md. Module: strings4d.gauge_running. Data:
tests/data/astra_line11_p2_edges.json (scripts/astra_line11_edges.py) and
tests/data/astra_line11_running.json (scripts/astra_line11_running.py).
"""

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import strings4d.gauge_running as G

ROOT = Path(__file__).resolve().parents[1]
EDGES = ROOT / "tests" / "data" / "astra_line11_p2_edges.json"
RUNNING = ROOT / "tests" / "data" / "astra_line11_running.json"


def test_mssm_betas():
    """One- and two-loop MSSM coefficients (GUT normalisation): b = (33/5, 1, -3) and the
    textbook two-loop matrix."""
    b, bb = G.susy_betas(G.MSSM)
    assert np.allclose(b, [33 / 5, 1, -3])
    assert np.allclose(bb, [[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])


def test_q_pair_betas():
    """The extra vector-like Q + Qbar pair adds Delta b = (1/5, 3, 2): it is not a complete
    SU(5) multiplet, so it changes the differences b_2 - b_1 (+14/5) and b_3 - b_2 (-1)."""
    b0 = G.susy_betas(G.MSSM)[0]
    b1 = G.susy_betas(G.MSSM + G.Q_PAIR)[0]
    assert np.allclose(b1 - b0, [1 / 5, 3, 2])


def test_mssm_string_mismatch():
    """The classic mismatch: MSSM couplings equal at M_string = g 5.27e17 GeV, alpha_string
    fixed by alpha_em(M_Z): sin^2 theta_W ~ 0.216 and alpha_s ~ 0.21 at one loop, 0.218 and
    0.235 at two loops (M_SUSY = 1 TeV); measured 0.2312 and 0.118."""
    r1 = G.one_loop_prediction([], 1e3)
    assert abs(r1["sin2"] - 0.2155) < 5e-4 and abs(r1["alpha_s"] - 0.2102) < 2e-3
    assert 3.8e17 < r1["m_string"] < 3.9e17
    r2 = G.string_prediction(G.Setup(m_susy=1e3))
    assert abs(r2["sin2"] - 0.2178) < 5e-4 and abs(r2["alpha_s"] - 0.2353) < 3e-3
    assert abs(r2["yt_mz"] - G.YT_MZ) < 1e-3


def test_one_loop_matches_closed_form():
    """The RK4 integrator agrees with the closed one-loop form (no two-loop terms), also with
    a threshold."""
    th = [G.Threshold(1e12, G.Q_PAIR)]
    for ths in ([], th):
        r1 = G.one_loop_prediction(ths, 2e3)
        r2 = G.string_prediction(G.Setup(m_susy=2e3, thresholds=ths, two_loop=False))
        assert abs(r1["sin2"] - r2["sin2"]) < 2e-4 and abs(r1["alpha_s"] - r2["alpha_s"]) < 2e-3


def test_q_pair_alone_cannot_fit():
    """With only the Q pair (any mass between M_SUSY and M_string) sin^2 theta_W and alpha_s
    cannot both be right: a light pair fixes alpha_s but gives sin^2 ~ 0.29; the pair near
    1e14-1e15 GeV fixes sin^2 but leaves alpha_s ~ 0.19 (one loop, M_SUSY 1 and 10 TeV)."""
    for ms in (1e3, 1e4):
        best = min(math.hypot((r["sin2"] - G.SIN2_MZ) / 0.002, (r["alpha_s"] - 0.118) / 0.005)
                   for r in (G.one_loop_prediction([G.Threshold(10 ** lm, G.Q_PAIR)], ms)
                             for lm in np.linspace(math.log10(ms), 17.5, 60)))
        assert best > 5


def test_tropical_singular_values():
    """The tropical rule against an exact SVD: entries eps^a_ij with random O(1) coefficients;
    log sigma_k / log eps agrees with the tropical valuations within 0.15 at eps = 1e-6."""
    rng = np.random.default_rng(3)
    eps = 1e-6
    a = np.array([[0, 1, 3], [1, 2, 4], [2, 5, 2]], dtype=float)
    m = rng.uniform(0.5, 2, size=(3, 3)) * eps ** a
    sv = np.sort(np.linalg.svd(m, compute_uv=False))[::-1]
    costs = {(i, j): -a[i, j] * math.log(eps) for i in range(3) for j in range(3)}
    trop = G.tropical_singular_values(3, 3, costs)
    assert np.allclose(np.log(sv) / math.log(eps), np.array(trop) / -math.log(eps), atol=0.15)
    assert [round(t / -math.log(eps)) for t in trop] == [0, 2, 2]   # D_k = 0, 2, 4


def test_fi_normalisation():
    """|<phi>|^2 / M^2 = a w with a = (M_Pl / 5.27e17 GeV)^2 / (192 pi^2 lambda) for M = M_string
    (lambda = 2 in the stored vacuum): eps = <phi>/M_string between 0.106 (w = 2) and 0.71
    (w = 90); Tr Q_A drops out (the D-flat weights carry it)."""
    a = math.exp(G.fi_log_a("string"))
    assert abs(a - 5.633e-3) < 1e-5
    assert abs(math.sqrt(2 * a) - 0.106) < 1e-3 and abs(math.sqrt(90 * a) - 0.712) < 1e-3
    data = G.load_edges(EDGES)
    w = data["weights"]
    u1 = [[Fraction(x) for x in r] for r in data["u1"]]
    an = [Fraction(x) for x in data["an"]]
    for j in range(24):
        assert sum(wi * r[j] for wi, r in zip(w, u1, strict=False)) + w[-1] * an[j] == 0
    # Tr Q_A = an.an (LEFT_FORM) is 5184 at P2; stored for reference in the note


def test_edges_reproduce_r175_ranks():
    """Every rule-passing mass monomial up to degree 8 of the R175 vacuum: the tropical rank of
    each class equals R175's generic rank (72, 9, 8, 4, 32; the Q class has no monomial)."""
    data = G.load_edges(EDGES)
    logw = [math.log(x) for x in data["weights"][:-1]]
    la = G.fi_log_a("string")
    got = {}
    for cl in data["classes"]:
        got[(tuple(cl["colour"]), cl["weak"], cl["y"])] = (
            len(cl["edges"]), len(G.class_masses(cl, logw, la)))
    assert got == {((0, 0), 0, "-1/2"): (710, 72), ((0, 0), 0, "1"): (0, 0),
                   ((0, 1), 0, "-1/3"): (67, 9), ((0, 1), 0, "1/6"): (14, 8),
                   ((1, 0), 0, "-2/3"): (0, 0), ((0, 0), 1, "-1/2"): (12, 4),
                   ((0, 0), 1, "0"): (69, 32), ((0, 1), 1, "1/6"): (0, 0)}
    assert all(len(m) >= 1 for cl in data["classes"] for _, _, m in cl["edges"])
    assert max(len(ms) for cl in data["classes"] for _, _, m in cl["edges"] for ms in m) <= 6


def test_vacuum_thresholds_wrong_direction():
    """The heavy vector-like states of the stored vacuum (M = M_string normalisation) shift
    alpha_i^-1(M_Z) by about (16.9, 17.2, 11.5): mostly universal (it only makes the string
    coupling stronger), but Delta_3 - Delta_2 ~ -5.7 has the wrong sign (the measured alpha_s
    needs about +2.5): the 32 weak doublets (1,2)_0 dominate."""
    data = G.load_edges(EDGES)
    ths = G.vacuum_thresholds(data, G.fi_log_a("string"), 4.4e17)
    assert len(ths) == 72 + 9 + 8 + 4 + 32
    s = G.one_loop_shift(ths, 4.4e17)
    assert np.allclose(s, [16.9, 17.2, 11.5], atol=0.15)
    assert s[2] - s[1] < -5
    x, y = G.needed_shift(1e3)
    assert y > 1.5 and x > 3
    # and with these masses there is no perturbative solution at all: alpha_string^-1 ~ 3-5
    # and alpha_3^-1(M_Z) <= 0 (QCD Landau pole), with the Q pair light or heavy
    for mq in (1e3, 4e17):
        r = G.one_loop_prediction(ths + [G.Threshold(mq, G.Q_PAIR)], 1e3)
        assert not r["perturbative"]


def test_dflat_cone_sample():
    data = G.load_edges(EDGES)
    w = G.dflat_cone_sample(data, np.random.default_rng(0))
    assert len(w) == 34 and min(w) > 0


@pytest.mark.skipif(not RUNNING.exists(), reason="run scripts/astra_line11_running.py")
def test_running_summary():
    """The pinned summary of scripts/astra_line11_running.py: no sample of the scan (D-flat
    weights, O(1) coefficients, vev normalisation, overall mass shift, M_SUSY 1-10 TeV, M_Q
    optimised) reaches the measured (sin^2, alpha_s) within (0.002, 0.005); Delta_3 - Delta_2
    from the exotics is negative in every sample; most samples have no perturbative solution;
    the perturbative ones give alpha_s > 0.2 and sin^2 > 0.24; the stored vacuum has none."""
    r = json.loads(RUNNING.read_text())
    sc = r["scan"]
    assert sc["fits"] == 0 and sc["best"]["chi"] > 20
    assert sc["y_range"][1] < 0
    assert sc["no_perturbative_solution"] > sc["samples"] // 2
    assert sc["alpha_s_range"][0] > 0.2 and sc["sin2_range"][0] > 0.24
    assert all(not v.get("perturbative", True) for k, v in r["vacuum"]["string"].items()
               if k.startswith("two_loop"))


def test_dkl_plane_one_not_universal():
    """R228: with the geometric modular weights read off r_B (n = r_B - 1 on twisted planes,
    -r_B on untwisted ones), b'_a = -C(G_a) + sum T_a(R)(1 + 2 n_R) on plane 1 (no N = 2 sector
    in Z6-II) should be the same for every group; at P2 it is not. The one-loop b_a of the full
    massless spectrum are recovered with the same group theory (SU(3): -9 + 25 = 16)."""
    from test_astra_line9 import p2
    d = p2()
    fa, facs = d["fa"], d["facs"]
    b1 = G.dkl_coefficients(fa, facs, 0)
    assert b1 == [-6, -5, -5, -2, -2, -5, -5]
    assert len(set(b1)) > 1
    assert G.dkl_coefficients(fa, facs, 2)[1:4] == [15, 15, 15]
    from strings4d.three_family_point import LF
    su3 = facs[d["colour"]]
    top = max(su3.pos, key=lambda x: int(x @ LF @ su3.rho))
    assert G.quadratic_casimir(su3, top) == 3
    b3 = -3 * 3 + sum(Fraction(f.dims[d["colour"]]) * G.quadratic_casimir(su3, f.hw) / 8
                      * int(np.prod([x for i, x in enumerate(f.dims) if i != d["colour"]]))
                      * f.n for f in fa if f.dims[d["colour"]] > 1)
    assert b3 == 16
