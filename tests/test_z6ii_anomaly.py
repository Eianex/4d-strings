"""Tests for notes/z6ii-full-anomaly.md (src/strings4d/z6ii_anomaly.py).

The full anomaly polynomials are slow (about 3 min per model) and run with STRINGS4D_SLOW=1."""

import os

import pytest
import sympy as sp

from strings4d.niemeier_a1 import a2_2_planes, model
from strings4d.z6ii_chirality import invariant_basis

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
A_15_16 = (0, 0, 0, 0, 2, 0)     # a 15-state chiral coset (unbroken A1,1 A1,3^2 A1,6)


@pytest.fixture(scope="module")
def nie():
    u, w = a2_2_planes()[(1, 1, 2, 3, 3, 6)][0]
    return model(u, w)


def test_g2_sector_massless_states_are_found(nie):
    """The g^2 boson factor starts at -1/36: the massless g^2 states (three g-fixed momenta of
    norm 2/3 for this shift) are only seen if the right factors are cut after multiplication.
    Tr g = Tr g^3 = Tr g^5 there (g is an involution on the massless g^2 fibre, D2 = 3)."""
    from strings4d.z6ii_anomaly import sector_traces
    from strings4d.z6ii_chirality import fixed_massless

    assert fixed_massless(nie, 2, A_15_16) == [sp.Rational(2, 3)] * 3
    t = sector_traces(nie, A_15_16, -2, (1, 3))
    assert t[1] and set(t[1]) == set(t[3])
    assert all(abs(t[1][k] - t[3][k]) < 1e-8 for k in t[1])
    assert {abs(round(v.real)) for v in t[1].values()} == {3}  # odd, as for an involution on D2 = 3
    assert len({q for q, _ in t[1]}) == 3


def test_untwisted_phase_convention_on_fixed_roots(nie):
    """The 1-cycle roots are g-fixed, so Z(0, 1) itself gives Tr g' on |alpha> x |r>:
    -exp(2 pi i (h.alpha - r.v)) (spacetime fermion sign), as used in untwisted_net."""
    import cmath
    from fractions import Fraction as Fr

    import numpy as np

    from strings4d.z6ii_anomaly import r_states_untwisted, strand_roots
    from strings4d.z6ii_chirality import TWIST_V
    from strings4d.z6ii_g3 import MASSLESS, boson_factor, fermion_factor, left_factor

    b1, _ = invariant_basis(nie, 1)
    v = [Fr(int(t.p), int(t.q)) for t in TWIST_V]
    g = (1, 0, 0, 1)
    zl = left_factor(nie, A_15_16).at(g, MASSLESS)
    zf, zb = fermion_factor().at(g, Fr(1, 2)), boson_factor().at(g, Fr(1, 2))
    tr = {}
    for (el, cl), vl in zl.items():
        for (ef, cf), vf in zf.items():
            for (eb, _), vb in zb.items():
                if el == MASSLESS and ef + eb == MASSLESS:
                    k = (tuple(cl), tuple(Fr(t) for t in cf))
                    tr[k] = tr.get(k, 0) + vl * np.conj(vf * vb)
    h = sp.Matrix([A_15_16]) * b1 / 6
    n = 0
    for al, d in strand_roots(nie):
        if d != 1:
            continue
        x = sp.Matrix([list(al) + [0] * 6])
        q, phi = tuple(b1 * nie.form * x.T), (h * nie.form * x.T)[0]
        for r in r_states_untwisted():
            rv = sum(s * t for s, t in zip(r, v, strict=True))
            ph = float(phi - sp.Rational(rv.numerator, rv.denominator))
            pred = -cmath.exp(2j * cmath.pi * ph)
            assert abs(tr[q, r] - pred) < 1e-8
            n += 1
    assert n == 32


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_leech_chiral_model_is_anomaly_free():
    from strings4d.z6ii_anomaly import anomaly_forms, total_net
    from strings4d.z6ii_chirality import model as leech_model
    from strings4d.z6ii_chirality import shift_cosets

    m = leech_model(1728)
    a = next(a for key, a in shift_cosets(m).items() if any(key))
    _, g1 = invariant_basis(m, 1)
    f = anomaly_forms(total_net(m, a)["total"], g1)
    assert f["L"] == 0 and f["T"] == 0


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_niemeier_chiral_model_has_universal_green_schwarz_anomaly(nie):
    from strings4d.z6ii_anomaly import anomaly_forms, strand_roots, total_net

    _, g1 = invariant_basis(nie, 1)
    res = total_net(nie, A_15_16, strand_roots(nie))
    f = anomaly_forms(res["total"], g1)
    x = sp.symbols("x0:6")
    assert f["L"] == 12 * x[4]          # one anomalous U(1), Tr Q_A = 12 sqrt(2) at unit norm
    assert f["GS"] == 0                 # T(x) = L(x) |x|^2 / 4: universal Green-Schwarz form
    assert f["T"] != 0


def test_sector_trace_keeps_g2_states(nie):
    """Regression for the per-factor cut in strings4d.z6ii_g3.sector_trace (now fixed)."""
    from strings4d.z6ii_g3 import MASSLESS, boson_factor, fermion_factor, left_factor, sector_trace

    z, ll, _ = sector_trace(left_factor(nie, A_15_16), fermion_factor(), boson_factor(),
                            (1, 0, -2, 1), MASSLESS, MASSLESS)
    assert tuple(ll) == (-2, 1)
    assert sum(1 for k, v in z.items() if k[0] == k[2] == MASSLESS and abs(v) > 1e-9) == 12
