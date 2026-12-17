"""core-56 (R910-R915): is P47 inside the 6A framework of the D = 4 chain? (< 20 s)."""

from collections import Counter
from fractions import Fraction as Fr

import numpy as np

from strings4d import core_fifty as c50
from strings4d import core_fiftysix as m
from strings4d import core_fortyseven as c47

S = m.Shape


def test_r910_frame_arithmetic():
    assert m.SIXA.dim() == 24 and m.SIXA.eig() == (8, 4, 4, 2)
    assert m.GEOM_Z6II == S({1: -2, 2: 1, 6: 1}) and m.GEOM_Z6II.dim() == 6
    # canonical left frame of a symmetric Z6-II shift orbifold vs the 6A target
    assert m.z6ii_left_canonical() == S({1: 16, 2: 1, 6: 1})
    assert m.gauge_target() == S({1: 2, 2: 1, 3: 2, 6: 1})
    assert m.gauge_target(m.BALANCED) == S({1: 7, 2: -6, 3: -5, 6: 6})
    # oscillator vacua: 6A gives -1/6, -1/3, -1/2; balanced has the same P1 value
    assert m.sixa_bounds() == {1: Fr(-1, 6), 2: Fr(-1, 3), 3: Fr(-1, 2)}
    assert m.BALANCED.vacuum(1) == Fr(-1, 6)
    assert [m.z6ii_left_canonical().vacuum(k) for k in (1, 2, 3)] == [Fr(-25, 36), Fr(-7, 9),
                                                                       Fr(-3, 4)]
    # geometric part of E_L: -1 + delta_k equals the canonical frame vacuum (gauge h = 0)
    for k in (1, 2, 3):
        assert -1 + m.delta(k) == m.z6ii_left_canonical().vacuum(k)


def test_r911_invariant_energies_p47_p50():
    assert [m.left_energy(m.p47(), k) for k in (1, 2, 3)] == [Fr(-1, 6), Fr(-1, 3), Fr(0)]
    rows = Counter()
    for hit in m.scan_models():
        rows[(hit["name"], tuple(m.left_energy(hit["model"], k) for k in (1, 2, 3)))] += 1
    assert rows == {("P47", (Fr(-1, 6), Fr(-1, 3), Fr(0))): 46,
                    ("P50a", (Fr(-1, 6), Fr(-2, 3), Fr(0))): 4,
                    ("P50a", (Fr(-1, 6), Fr(-1, 3), Fr(0))): 2,
                    ("P50b", (Fr(-1, 6), Fr(-2, 3), Fr(0))): 1}


def _real(Mc):
    d = Mc.shape[0]
    R = np.zeros((2 * d, 2 * d))
    R[0::2, 0::2], R[1::2, 1::2] = Mc.real, Mc.real
    R[0::2, 1::2], R[1::2, 0::2] = -Mc.imag, Mc.imag
    return R


def _exps(R):
    ang = np.angle(np.linalg.eigvals(R)) / (2 * np.pi) % 1
    return sorted(round(min(a, 1 - a) * 12) % 12 for a in ang)


def test_r912_vector_dictionary_numeric():
    # positive 6-cycle of planes with phases phi_k: exponents theta + j/6, theta = sum(phi)/6
    phi = [0.05, 0.11, -0.02, 0.3, 0.0, 0.06]
    Mc = np.zeros((6, 6), complex)
    for k in range(6):
        Mc[(k + 1) % 6, k] = np.exp(2j * np.pi * phi[k])
    th = sum(phi) / 6
    ev = sorted(np.angle(np.linalg.eigvals(Mc)) / (2 * np.pi) % 1)
    assert np.allclose(ev, sorted((th + j / 6) % 1 for j in range(6)))
    # negative 1-cycle + negative 3-cycle (4 planes): exponents {0, 1/2, 1/3, 1/6} (units 1/12)
    R = np.zeros((8, 8))
    R[0:2, 0:2] = np.diag([1, -1])
    P = np.zeros((3, 3))
    P[1, 0] = P[2, 1] = P[0, 2] = 1
    R3 = np.kron(P, np.eye(2))
    R3[:, 0:2] = R3[:, 0:2] @ np.diag([1, -1])
    R[2:, 2:] = R3
    got = _exps(R)
    pred = sorted(m._neg_entries(1, 1) * 2)      # each plane exponent appears for +- pair
    assert got == pred
    assert abs(np.linalg.det(R) - 1) < 1e-9      # two negative cycles: in SO(8)


def test_r912_p47_gauge_twist_is_not_a_6a_frame():
    V = c47.V47
    shapes = m.reachable_shapes(V)
    assert len(shapes) == 31 and S({1: 16}) in shapes
    assert m.gauge_target() not in shapes
    # every local shift of the theta sector, P47 and the P50 hits
    for hit in m.scan_models():
        for c in hit["model"].classes(1):
            assert not m.shape_reaches(c["Vh"], m.gauge_target())


def test_r913_su3_points_and_niemeier_d16e8():
    targets = m.sixa_gauge_targets("su3^3")
    assert len(m.geometric_frames("su3^3")) == 10 and len(targets) == 10
    shapes = m.reachable_shapes(c47.V47)
    assert not (shapes & targets)
    # N(D16 E8): 6A = (gauge shape) x (8-dim shape); no P47 gauge shape leaves a valid 8-dim one
    comp = [m.SIXA / s for s in shapes]
    assert not any(q.dim() == 8 and q.valid() and q.eig()[0] >= 2 for q in comp)


def test_r914_shift_class_census():
    cen = m.shift_class_census()
    assert cen["n"] == 75
    rows = cen["rows"]
    tally = Counter((r["energy_ok"], r["p1"], r["sixa_generic"], r["sixa_su3"]) for r in rows)
    assert tally == {(False, False, False, False): 33, (True, True, False, False): 25,
                     (True, False, False, False): 8, (True, False, True, True): 6,
                     (False, True, False, False): 2, (True, True, True, True): 1}
    # consistency: a 6A frame never violates the energy bound
    assert all(r["energy_ok"] for r in rows if r["sixa_generic"] or r["sixa_su3"])
    star = [r for r in rows if r["p1"] and r["sixa_generic"]]
    assert len(star) == 1
    vstar = tuple(Fr(x) for x in ["0"] * 7 + ["1/6"] + ["1/3"] * 7 + ["1/2"])
    assert star[0]["canon"] == c50.canonical_shift(vstar)
    assert star[0]["E"] == m.sixa_bounds()
    p47 = [r for r in rows if r["canon"] == c50.canonical_shift(c47.V47)][0]
    assert (p47["energy_ok"], p47["p1"], p47["sixa_generic"]) == (True, True, False)
