"""Tests for notes/z6ii-chirality.md §5 (src/strings4d/z6ii_g3.py): the g^3 projection from the
modular transformation of Z(1, g), compared with the anomaly-cancellation requirement."""

from collections import Counter

import pytest
import sympy as sp

from strings4d.z6ii_chirality import model, required_g3_charges, shift_cosets
from strings4d.z6ii_g3 import (
    MASSLESS,
    boson_factor,
    fermion_factor,
    g3_massless_spectrum,
    left_factor,
    sector_trace,
)


@pytest.fixture(scope="module")
def chiral():
    m = model(1728)
    a = next(a for key, a in shift_cosets(m).items() if any(key))
    return m, a


def test_g_sector_has_three_fixed_points(chiral):
    m, a = chiral
    z, ll, _ = sector_trace(left_factor(m, a), fermion_factor(), boson_factor(), (0, -1, 1, 0),
                            MASSLESS, MASSLESS)
    assert ll == (-1, 0)                         # the g^-1 sector: CPT image of the g sector
    massless = [v for k, v in z.items() if k[0] == k[2] == MASSLESS and abs(v) > 1e-9]
    assert len(massless) == 2 * 27               # 27 charges x (scalar, fermion)
    assert all(abs(abs(v) - 3) < 1e-9 for v in massless)


def test_g3_projection_matches_anomaly_cancellation(chiral):
    m, a = chiral
    req = {tuple(v) for v in required_g3_charges(m, a, d1=3)}
    zero = tuple([sp.Integer(0)] * 6)
    # fibre dimension: D3 = 2 fixed points; at p = 0 also the 8 oscillators of frequency 1/2
    spec0 = g3_massless_spectrum(m, a, dims={zero: 16, **{p: 2 for p in req},
                                             **{tuple(-x for x in p): 2 for p in req}})
    tally = Counter()
    for (p, r), n in spec0.items():
        assert abs(n - round(n)) < 1e-6
        kind = "0" if p == zero else ("req" if p in req else "-req")
        tally[kind, str(r[0]), round(n)] += 1
    half = "1/2"
    assert tally == {("req", half, 1): 9, ("req", "-1/2", 0): 9, ("req", "0", 1): 9,
                     ("req", "0", 0): 9, ("-req", "-1/2", 1): 9, ("-req", half, 0): 9,
                     ("-req", "0", 1): 9, ("-req", "0", 0): 9,
                     ("0", half, 6): 1, ("0", "-1/2", 6): 1, ("0", "0", 6): 2}
