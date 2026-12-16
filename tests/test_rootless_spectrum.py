"""Tests for src/strings4d/rootless_spectrum.py (notes/rootless-spectrum.md, R195-R199)."""

from collections import Counter
from fractions import Fraction as F

import numpy as np
import sympy as sp

from strings4d import rootless_spectrum as rs
from strings4d.rootless_six_a import signature

TOL = 1e-8


def _fingerprint(z):
    ls = rs.left_series(z, F(1))
    r = rs.right_series(z, True, F(1))
    out = {}
    for i in np.nonzero(np.abs(z.A) > 1e-9)[0]:
        for h1, c1 in ls.t.items():
            for h2, c2 in r.t.items():
                if h1 <= F(1, 2) and h2 <= F(1, 2):
                    out[(int(i), h1, h2)] = z.const * z.A[i] * c1 * c2
    return out


def test_g1_contains_two_hyperbolic_planes():
    # D4 + U(3)^2 and U + U + D4(3): same discriminant form (Z2^2 + Z3^4, same q profile)
    assert rs.g1_splits_two_hyperbolic_planes()
    assert rs.isotropic_profile(rs.g1_4d())["order"] == 324


def test_traces_do_not_depend_on_the_modular_word():
    gk = rs.gram_key(rs.g1_4d())
    rs.set_lattice(gk)
    for (s1, w1), (s2, w2) in [
        ((1, "STTTS"), (1, "StttS")),  # Z(3,5)
        ((1, "STTTS"), (5, "StSTTS")),
        ((1, "STTSt"), (5, "SttST")),  # Z(2,3)
        ((1, "STTSt"), (1, "STTSTT")),
        ((5, "STTStS"), (1, "STTTST")),  # Z(3,2)
    ]:
        a, b = rs.run(w1, s1, gk), rs.run(w2, s2, gk)
        assert (a.k % 6, a.l % 6) == (b.k % 6, b.l % 6)
        fa, fb = _fingerprint(a), _fingerprint(b)
        assert max(abs(fa.get(k, 0) - fb.get(k, 0)) for k in set(fa) | set(fb)) < TOL
    # T acts trivially on the untwisted Z(0,1)
    z = rs.run("", 1, gk)
    fa, fb = _fingerprint(z), _fingerprint(rs.T(z, gk))
    assert max(abs(fa.get(k, 0) - fb.get(k, 0)) for k in set(fa) | set(fb)) < TOL


def test_massless_traces_4d_and_supersymmetry():
    gk = rs.gram_key(rs.g1_4d())
    tab = rs.massless_table(gk)
    expect = {(0, 1): 12, (1, 0): 8, (1, 3): 8, (3, 5): 8, (3, 1): 8, (3, 2): 8, (3, 4): 8,
              (2, 3): -4, (4, 3): -4, (5, 0): 8, (5, 3): 8, (1, 2): 8, (0, 5): 12}
    for v in tab.values():
        assert abs(v["NS"] - expect[(v["k"], v["l"])]) < TOL
        assert abs(v["NS"] + v["R"]) < TOL  # bosons = fermions (N = 2)


def test_spectrum_4d():
    s = rs.spectrum_4d()
    h = s["hypers"]
    assert abs(h["theta1+5"] - 4) < TOL and abs(h["theta2+4"] - 14) < TOL
    assert abs(h["theta3"] - 12) < TOL
    assert abs(s["n_H"] - 32) < TOL and s["n_V"] == 7


def test_6d_lattice_and_enhanced_so8():
    m = rs.model_6d()
    g = m["gram"]
    assert g.det() == 1 and signature(g) == (20, 4)
    assert all(g[i, i] % 2 == 0 for i in range(24)) and m["g"] * g * m["g"].T == g
    ro = rs.root_orbits_6d()
    assert ro["lift_trivial_on_fixed"]
    assert ro["roots"] == 72 and ro["orbit_sizes"] == [3] * 24 and ro["phases"] == [1]
    allp = ro["projections"] + [-p for p in ro["projections"]]
    pg = sp.Matrix(24, 24, lambda i, j: (allp[i] * g * allp[j].T)[0])
    assert len({tuple(p) for p in allp}) == 24 and pg[0, 0] == F(2, 3)  # level 3
    assert rs.is_d4_root_system(pg)
    prof = {k: sorted(Counter(rs.short_with_charge(k, b)).items())
            for k, b in (("theta2", F(2, 3)), ("theta3", F(1)))}
    assert prof["theta2"] == [((F(2, 3), 0), 24), ((F(2, 3), F(1, 3)), 192),
                              ((F(2, 3), F(2, 3)), 24)]
    assert prof["theta3"] == [((F(1), F(1, 3)), 72)]


def test_6d_anomaly_cancels():
    s = rs.spectrum_6d()
    h = s["hypers"]
    assert s["N0"] == {1: 104, 2: 492, 3: 1280}
    assert abs(h["theta1+5"] - 52) < TOL and abs(h["theta2+4"] - 110) < TOL
    assert abs(h["theta3"] - 108) < TOL
    assert abs(s["values"]["Z23"] + 52) < TOL  # -4 neutral, -48 from the 24 root charges
    assert s["n_V"] == 28 and abs(s["n_H"] - 272) < TOL
    assert abs(s["n_H"] - s["n_V"] + 29 * s["n_T"] - 273) < TOL
    a = rs.so8_anomaly(10)  # 10 x (8v + 8s + 8c) charged hypers, 32 singlets
    assert a["irreducible"] == 0 and a["integral_b"]
