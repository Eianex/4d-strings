"""Finite charge tests and projective intersection for A29. See R2307–12."""

import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from strings4d.tri_cycle_vacua import (
    BALANCED,
    FUNDAMENTAL,
    METRIC,
    ORIGINAL,
    FrameScreen,
    Spectrum,
    Support,
    independent_supports,
)

DATA = Path(__file__).parent / "data"


def rows(name):
    return json.loads((DATA / f"tri_cycle_{name}.json").read_text())


def spectrum(name):
    return Spectrum(rows("boost"), rows(name))


def test_boosted_support_and_light_columns():
    s = spectrum("boost")
    vac = Support(s, ORIGINAL)
    assert vac.balance() == (6, 6, 18, 6, 6, 6)
    assert vac.masses("U") == {(58, 33): (0, 0, 0, 0, 1, 0)}
    assert vac.masses("L").keys() == {(107, 61), (119, 61)}
    vertices = vac.allowed(s.yukawas(True))
    assert {ijk for ijk, n in vertices.items() if not any(n)} == {(51, 20, 100), (51, 39, 94)}
    assert {ijk for ijk, n in vertices.items() if sum(n) == 4} == {(51, 39, 61), (51, 40, 61)}
    assert len(vertices) == 4
    # The U mass removes one of the A copies and one mirror, not either Z column.
    assert s.n[[58, 33, 20, 39, 51, 94, 100]].tolist() == [3, 1, 1, 1, 3, 3, 3]


def test_pointed_support_ingredients():
    s = spectrum("boost")
    assert len(s.neutral) == 48
    # The only singlets of negative z are the two B orientations.
    neg = [i for i in s.neutral if s.reduced[i, 5] < 0]
    assert neg == [90, 96]
    assert (s.reduced[neg] // 12).tolist() == [[0, 0, 0, 0, -1, -1], [0, 0, 0, 0, 1, -1]]
    (p, m) = s.pairs("U")
    assert p == (16, 17, 35, 36, 58) and m == (14, 15, 33, 34)
    # Each t sign has one X and one Z, with unit multiplicity and identical charges.
    for a, b in ((16, 17), (35, 36), (14, 15), (33, 34)):
        assert np.array_equal(s.q[a], s.q[b]) and s.n[a] == s.n[b] == 1
        assert s.h[a].tolist() == [0, 0, 6] and s.h[b].tolist() == [6, 0, 0]
    for i, j in product(p[:-1], m):
        charge = s.reduced[[i, j]].sum(axis=0) // 12
        assert not any(charge[:4]) and charge[5] == 0
        assert charge[4] == (-1 if i < 35 else 1) + (-1 if j < 33 else 1)
    for j in m:
        v = 96 if j < 33 else 90
        assert not s.q[[58, j, v]].sum(axis=0).any()
        assert bool((s.h[[58, j, v]].sum(axis=0) == 6).all()) == (j in (14, 33))


def test_all_independent_fi_frames():
    s = spectrum("boost")
    tested, ids = independent_supports(s)
    assert tested == 992447 and ids.shape == (2935, 6)
    assert len(set(map(tuple, ids))) == len(ids)
    assert tuple(ORIGINAL) in set(map(tuple, ids))
    batch = FrameScreen(s, ids)
    u, d, leptons = (batch.mass_bound(name) for name in ("U", "D", "L"))
    assert np.array_equal(d, leptons)
    assert Counter(zip(u, d, strict=True)) == {
        (1, 3): 1068, (1, 6): 312, (2, 3): 45, (2, 6): 64,
        (3, 3): 606, (3, 6): 696, (3, 9): 144,
    }
    # Project onto the sector-two U field that survives the second deformation.
    triples = [v for v in s.yukawas(True) if v[1] == 60]
    assert triples == [(51, 60, i) for i in (61, 94, 100)]
    y = batch.degrees(triples)
    f = batch.degrees([(i,) for i in s.neutral])
    assert np.array_equal(y.any(axis=1), f[:, 0] > 0)
    assert np.array_equal(y[:, 0] > 0, f[:, 0] > 0)
    assert np.count_nonzero(y[:, 0]) == 1911
    assert np.count_nonzero(y[:, 1:].any(axis=1)) == 1328
    assert (y[y > 0].min(), y.max()) == (6, 38)
    assert np.all(y[:, 0][f[:, 0] > 0] == f[:, 0][f[:, 0] > 0] + 2)
    assert (f[y.any(axis=1)] > 0).sum(axis=1).min() == 4
    # Cross-check the reduced/batched solver against direct ten-charge inverses.
    for sample in (ORIGINAL, BALANCED):
        j, = np.flatnonzero((ids == sample).all(axis=1))
        vac = Support(s, sample)
        for k, ext in enumerate(triples):
            n = vac.selected(ext)
            assert y[j, k] == (0 if n is None else 3 + sum(n))


@pytest.mark.parametrize("stage,total,spin", [("split", 224, 0), ("mixed", 190, 2)])
def test_two_cartan_cuts(stage, total, spin):
    s = spectrum(stage)
    active = list(s.active)
    assert s.n[active].sum() == total
    assert s.trace.tolist() == [-144, 72, -72, -72, 0, 0, 0, 0, 0, 0]
    assert {i for i in range(len(s.q)) if i not in s.active and s.k[i] != 0} == (
        {i for i in range(65, 89) if abs(s.reduced[i, 4]) == 12} if spin else set())
    assert s.pairs("U") == ((58,), ())
    assert {name: tuple(sum(int(s.n[i]) for i in w) for w in s.pairs(name))
            for name in ("Q", "U", "D", "L", "E")} == {
                "Q": (3, 0), "U": (3, 0), "D": (12, 9), "L": (12, 9), "E": (3, 0)}
    direction = np.array([0, 5, -1, 1, -1, -1]) + spin*METRIC[0]
    assert (FUNDAMENTAL @ direction).tolist() == [12, 12, 12, -18, -18, 0]
    assert (sp.Matrix([direction]) * (3*sp.Matrix(METRIC).inv()) *
            sp.Matrix(direction))[0] == 3*(30 + 2*spin**2)
    assert set(map(tuple, FUNDAMENTAL)) == {
        tuple(q[4:]) for k, q, _, _, _ in rows(stage) if k == 5}
    expected = {(0,)*10: 10}
    for group in ((0, 1, 2), (3, 4)):
        for i, j in product(group, repeat=2):
            if i != j:
                expected[(0,)*4 + tuple(FUNDAMENTAL[i] - FUNDAMENTAL[j])] = 1
    if not spin:
        expected.update({(0,)*4 + (v,) + (0,)*5: 1 for v in (-6, 6)})
    assert {tuple(q): n for q, n in rows(stage + "_vectors")} == expected
    # Directly check the predicted losses on the entire untwisted matter table.
    keep = [r for r in rows("full") if r[0] == 0 and not (direction @ r[1][4:])]
    # Cartan oscillators retain their multiplicity in this toral basis.
    assert keep == [r for r in rows(stage) if r[0] == 0]


def test_split_without_a_doublet_shift():
    s = spectrum("split")
    vac = Support(s, ORIGINAL)
    assert vac.balance() == (6, 6, 18, 6, 6, 6)
    assert vac.allowed((i,) for i in s.neutral) == {(79,): (0, 0, 0, 0, 1, 1)}
    assert not vac.allowed(s.yukawas(True))
    # The only charge solution lacks the third-plane momentum.
    assert vac.completion((51, 60, 100)) == (0, 0, 0, 0, 1, 0)
    assert s.h[[51, 60, 100, 90]].sum(axis=0).tolist() == [12, 12, 0]


def test_balanced_sources_and_light_doublet():
    s = spectrum("mixed")
    vac = Support(s, BALANCED)
    assert vac.balance() == (12, 12, 12, 24, 24, 48)
    assert s.n[list(BALANCED)].tolist() == [1, 1, 1, 3, 3, 3]
    assert vac.columns.rank() == 6
    # The SM ladders annihilate every VEV, even for the full multiplicity spaces.
    for q, _ in rows("mixed_vectors"):
        if not any(q):
            continue
        for i in BALANCED:
            target = s.q[i] + q
            assert not any(s.k[j] == s.k[i] and np.array_equal(s.h[i], s.h[j]) and
                           np.array_equal(s.q[j], target) for j in s.active)
    sources = {i: n for i in s.active if (n := vac.completion((i,))) is not None}
    assert {i: sum(n) for i, n in sources.items() if sum(n) < 2} == {5: 1, 6: 1, 25: 0, 43: 1}
    expected = {0: (1, 1, 1, 2, 2, 4), 1: (0, 1, 1, 1, 1, 2), 2: (1, 0, 1, 1, 1, 2),
                3: (1, 1, 0, 1, 1, 2), 4: (0, 0, 0, 1, 1, 2)}
    assert {i: n for i, n in sources.items() if sum(n) >= 2} == expected
    assert all(vac.selected((i,)) == n and s.n[i] == 1 for i, n in expected.items())
    assert vac.masses("D") == {(102, 57): (1, 1, 1, 1, 1, 3)}
    assert vac.masses("L") == {(101, 61): (1, 1, 1, 1, 1, 3)}
    assert s.n[[101, 61, 102, 57]].tolist() == [3, 3, 3, 3]
    assert vac.allowed(s.yukawas(True)) == {(51, 60, 61): expected[0]}
    assert Counter(3+sum(n) for n in vac.allowed(s.yukawas(False)).values()) == {8: 3, 10: 1}


def test_projective_intersection():
    s = spectrum("mixed")
    vac = Support(s, BALANCED)
    x, y, z = sp.symbols("x y z")
    classes = [sum(a*b for a, b in zip(n[-3:], (x, y, z), strict=True))
               for n in vac.allowed((i,) for i in s.neutral).values()]
    assert Counter(classes) == {x+y+2*z: 4, 2*x+2*y+4*z: 1}
    degree, = vac.masses("L").values()
    det = 3*sum(a*b for a, b in zip(degree[-3:], (x, y, z), strict=True))
    assert det == 3*x+3*y+9*z
    polynomial = sp.Poly(sp.prod(classes) * det, x, y, z)
    assert polynomial.coeff_monomial(x**2*y**2*z**2) == 2520


def test_mixed_census_minimum():
    s = spectrum("mixed")
    tested, ids = independent_supports(s)
    assert (tested, len(ids)) == (102857, 605)
    batch = FrameScreen(s, ids)
    y = batch.degrees(s.yukawas(True))
    assert y.shape == (605, 3)
    assert np.count_nonzero(y.any(axis=1)) == 213
    assert y[y > 0].min() == 7
    assert np.count_nonzero((y == 7).any(axis=1)) == 64
    assert Counter(batch.mass_bound("D")) == {3: 557, 6: 48}


def test_seven_field_support():
    s = spectrum("mixed")
    indices = (43, 80, 90, 105, 111, 117)
    vac = Support(s, indices)
    assert vac.balance() == (12, 24, 72, 24, 24, 24)
    assert s.n[list(indices)].tolist() == [1, 1, 3, 3, 3, 3]
    assert vac.columns.rank() == 6
    for q, _ in rows("mixed_vectors"):
        if any(q):
            for i in indices:
                assert not any(s.k[j] == s.k[i] and np.array_equal(s.h[i], s.h[j]) and
                               np.array_equal(s.q[i]+q, s.q[j]) for j in s.active)

    # Check every row before twist or H selection and retain all source equations.
    sources = {i: n for i in s.active if (n := vac.completion((i,))) is not None}
    assert {i: sum(n) for i, n in sources.items() if sum(n) < 2} == {7: 1, 25: 0}
    expected = {
        0: (1, 2, 6, 2, 2, 2),
        2: (0, 1, 3, 1, 0, 2), 3: (0, 1, 3, 1, 2, 0), 4: (0, 1, 3, 3, 0, 0),
        65: (1, 2, 3, 1, 1, 1),
        69: (0, 2, 3, 2, 0, 1), 73: (0, 2, 3, 2, 1, 0), 77: (0, 2, 3, 3, 0, 0),
    }
    assert {i: n for i, n in sources.items() if sum(n) >= 2} == expected
    assert all(vac.selected((i,)) == n and s.n[i] == 1 for i, n in expected.items())

    for name, partner in (("L", 61), ("D", 57)):
        all_pairs = {e for e in product(*s.pairs(name)) if vac.completion(e) is not None}
        assert all_pairs == vac.masses(name).keys() == {(i, partner) for i in s.pairs(name)[0]}
    assert vac.allowed(s.yukawas(True)) == {
        (51, 60, 61): expected[0],
        (51, 60, 94): (0, 1, 2, 1, 0, 0),
    }
    allowed = [51, 60, 94, 80, 90, 90, 105]
    assert not s.q[allowed].sum(axis=0).any()
    assert s.h[allowed].sum(axis=0).tolist() == [18, 18, 6]
    assert s.k[allowed].sum() == 24


def test_seven_field_intersection():
    s = spectrum("mixed")
    vac = Support(s, (43, 80, 90, 105, 111, 117))
    blocks = sp.symbols("b x y z")
    classes = [sum(a*b for a, b in zip(n[-4:], blocks, strict=True))
               for n in vac.allowed((i,) for i in s.neutral).values()]
    assert len(classes) == 8
    polynomial = sp.Poly(sp.prod(classes), *blocks)
    assert polynomial.coeff_monomial(sp.prod(blocks)**2) == 25488
