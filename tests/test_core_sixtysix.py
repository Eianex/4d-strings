"""Fast tests for core-66 (R1010-R1016): local versus global 6A frames. Note: notes/core-66.md."""

from __future__ import annotations

import itertools
import json
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import pytest

from strings4d import core_sixtysix as c66

DATA = json.loads((Path(__file__).parent / "data" / "core66.json").read_text())


@pytest.fixture(scope="module")
def wit():
    return c66.witnesses()


def test_r1010_local_twists_are_one_class(wit):
    """theta^_h = theta^ e(V_h - V): V_h - V in Lambda_A*, same twisted cosets, for every
    witness (the 12 local twists are conjugate in Aut(V_Gamma(A)))."""
    for m in wit.values():
        r = c66.local_twists_conjugate(m)
        assert r["diff_in_lambda_dual"] and r["same_twisted_cosets"]


def test_r1011_reflections_fix_lines_and_common_type(wit):
    """Reflections in R_A move each line by a D16 vector; the common-type test (necessary for
    a frame reached inside G_A) holds for V* and the 12/12 witness, fails for the 6/12 ones."""
    for m in wit.values():
        assert c66.reflections_fix_lines(m)
    assert c66.common_type_test(wit["vstar"])["common"] >= 1
    assert c66.common_type_test(wit["twelve"])["common"] >= 1
    for name in ("six", "six_full", "near_miss"):
        assert c66.common_type_test(wit[name])["common"] == 0


def test_r1012_extended_frames_include_su2_squared():
    """At the su(2)^2 point of plane 3, -1 = s_a s_b is inner: new torus shape 1^2 2^-1 6."""
    frames = c66.extended_geometric_frames()
    new = c56_shape({1: 2, 2: -1, 6: 1})
    assert new in frames[("generic", "generic", "su2^2")]
    assert c66.c56.GEOM_Z6II in frames[("generic", "generic", "generic")]


def c56_shape(m):
    return c66.c56.Shape(m)


def test_r1012_nowl_r960_classes_not_6a():
    """Without Wilson lines: of the 6 P1 classes passing R960 only V* has a 6A frame at some
    theta-invariant point; one more fails R960*, four pass both (E_L(theta^3) = 0)."""
    rows = c66.nowl_rows(DATA["nowl_r960"][:3] + DATA["nowl_r960"][4:5])
    assert all(r["R960"] for r in rows)
    sixa = [r for r in rows if r["points"]]
    assert len(sixa) == 1 and sixa[0]["V"] == c66.VSTAR and len(sixa[0]["points"]) == 16
    assert [r["R960*"] for r in rows] == [False, True, True, True]
    assert [r["E_L"][2] for r in rows if r["V"] != c66.VSTAR and r["R960*"]] == [0, 0]


def test_r1013_vstar_explicit_frame_and_dual():
    """V*: an explicit w of shape 1^2 2 3^2 6 with Theta_{(D16+)^w} = G, and T / 12 equal to
    the theta series of K* (det K = 108), checked by direct enumeration up to q^2."""
    fr = c66.explicit_frame(c66.VSTAR)
    assert fr is not None and fr["type"]["shape"] == c66.c56.gauge_target()
    assert c66.fixed_lattice_theta(fr["cycles"], 3) == [1, 12, 42, 84]
    ds = [c[0] for c in fr["cycles"] if c[1] == 1]
    assert sorted(ds) == [1, 1, 1, 3, 3, 3]
    # K = {sum a_c u_c : sum d_c a_c even}; K* = D^-1 (Z^6 + Z h), h = 1/2 on odd-d cycles
    nmax, L = 2, c66.U * 2 + 1
    th = np.zeros(L, np.int64)
    d = np.array(ds)
    grid = np.array(list(itertools.product(range(-4, 5), repeat=6)))
    for eps in (0, 1):
        y = 2 * grid + eps * (d % 2)                    # y = 2 (n + h)
        e = (36 * y * y // d).sum(axis=1)              # 288 * (n + h)^2 / (2 d)
        e = e[e < L]
        np.add.at(th, e, 1)
    T = c66.sdual_series(c66.model(), nmax)
    assert T[0] == 12 and np.array_equal(T // 12, th) and not np.any(T % 12)
    assert c66.sdual_test(c66.model())["detK"] == 108


def test_r1013_witness_table(wit):
    """R960 and R960* on the witnesses: N0, det K = 15552 / N0^2."""
    exp = {"vstar": (True, 12, Fr(108)), "twelve": (True, 4, Fr(972)),
           "six": (False, 30, Fr(432, 25)), "six_full": (False, 20, Fr(972, 25)),
           "near_miss": (True, 18, Fr(48))}
    for name, (ok, n0, det) in exp.items():
        s = c66.sdual_test(wit[name])
        assert (s["ok"], s["N0"], s["detK"]) == (ok, n0, det), name
    assert c66.witness_row(wit["near_miss"], types=False)["R960"] is False
    assert c66.witness_row(wit["six"], types=False)["local_6a"] == 6


def test_r1013_twelve_trace_frame(wit):
    """The 12/12 witness: a class of W(R_A) (R_A = D4 + D9 + A2) of shape 1^2 2 3^2 6 whose
    fixed lattice has theta series G; none for the 6/12 witness."""
    c = c66.trace_frame_candidates(wit["twelve"], 2)
    assert [x["shape"] for x in c] == ["1²2¹3²6¹"]
    assert c66.trace_frame_candidates(wit["six"], 2) == []


def test_r1014_mixing_cosets(wit):
    """Roots mixing gauge and torus bosons can appear (cosets of norm < 2) in the 6/12 witness;
    never without Wilson lines."""
    assert c66.mixing_cosets(wit["vstar"]) == []
    six = c66.mixing_cosets(wit["six"])
    assert {r["min_norm"] for r in six} == {1} and all(r["mixing_possible"] for r in six)


def test_r1015_scan_summary():
    """R1015 scan (scripts/core66_scan.py): 6998 R960 models, 296 pass R960*; by local count."""
    s = DATA["scan"]
    assert s["models"] == 6998 and s["sdual_pass"] == 296
    assert s["by_local"]["12"] == [82, 80]
    assert sum(v[1] for v in s["by_local"].values()) == 296
    assert all(int(k) * int(k) and 15552 % (int(k) ** 2) == 0 for k in s["N0_pass"])
    assert s["common_of_pass"] == 80 and s["common_local"] == {"12": 80}


def test_r1015_frames_summary():
    """Generic-frame trace search on the 296: 76 of the 80 12/12 models have w in W(R_A) with
    Theta_{Lambda_A^w} = G; 13 models with 8/12 also do, without a common type (so the trace on
    V_{Lambda_A} alone is not sufficient); 60 index-3 models of R964 all fail R960*."""
    f = DATA["scan"]["frames"]
    assert f["12/1/1"] == 76 and f["12/1/0"] == 4 and f["8/0/1"] == 13
    assert sum(f.values()) == 296
    assert not any(k.split("/")[1] == "0" and k.startswith("12/") for k in f)
    assert DATA["scan"]["q3_models_pass"] == 0
    assert max(int(k) for k in DATA["scan"]["q_bound_pass"]) == 2
