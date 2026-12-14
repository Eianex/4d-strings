"""Strong colour dynamics in Astra's A8^3 vacuum (#186, #188): opus-5.5-high, 2026-12-13.

The unbroken non-abelian group is SU(3) x SU(2) x SU(2)' (no hidden non-abelian factor). The
massless coloured chiral matter is exactly (3,1,2') + (3b,2,1) (untwisted) + (3,1,1) + (3b,1,1)
(sector g^4): three flavours of SU(3). The twisted pair cannot get a mass from the four singlet
vevs (its charge is outside their span), so N_f = N_c = 3: quantum-deformed moduli space, no
Affleck-Dine-Seiberg runaway. The baryons B, Bbar exist, are neutral under SU(2) x SU(2)' and both
hypercharges, B + Bbar = T/12 (the Green-Schwarz direction), and no perturbative W = B S^n exists.
See notes/a8-colour-dynamics.md.
"""

import itertools
import sys
from pathlib import Path

import sympy as sp

from strings4d.a8_family import FIRST, SECOND, singlet_momenta
from strings4d.niemeier_a8 import ComponentCycle, FrameAction
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8, roots_orthogonal
from strings4d.niemeier_e6_shift import shift_counts
from strings4d.z6ii_anomaly import r_states_untwisted
from strings4d.z6ii_chirality import TWIST_V, invariant_basis
from strings4d.z6ii_flat import left_handed_with_r

E = sp.eye(27)
COLOUR = sp.Matrix.vstack(E.row(9) - E.row(12), E.row(12) - E.row(16))
WEAK1, WEAK2 = E.row(13) - E.row(17), E.row(14) - E.row(15)
TRIPLET = {(1, 0), (-1, 1), (0, -1)}
ANTI = {(-1, 0), (1, -1), (0, 1)}


def _model():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_niemeier_a8_model as a8

    cap = {}
    saved = a8._check_full_cartan_anomaly
    a8._check_full_cartan_anomaly = lambda sf, v, w, s: cap.update(sf=sf, v=v)
    try:
        a8.test_hidden_abelian_chirality_without_three_plus_six()
    finally:
        a8._check_full_cartan_anomaly = saved
    return cap["sf"], cap["v"]


def _kind(p):
    c = tuple(COLOUR * p.T)
    return "3" if c in TRIPLET else "3b" if c in ANTI else "1" if c == (0, 0) else "adj"


def _in_span(rows, x):
    try:
        rows.T.gauss_jordan_solve(x.T)
        return True
    except ValueError:
        return False


def test_colour_has_three_flavours_and_confines_on_the_baryonic_branch():
    sf, v = _model()
    model = sf.m
    roots = roots_orthogonal(model.ku, model.kw)
    unbroken = [(i, j) for i, j in roots if (v[i] - v[j]) % 1 == 0]
    assert unbroken == [(9, 12), (9, 16), (12, 16), (13, 17), (14, 15)]

    # untwisted left-handed matter (helicity r0 > 0, excluding vector multiplets)
    unt = {"3": [], "3b": []}
    for i, j in roots:
        for sign in (-1, 1):
            for r in r_states_untwisted():
                rv = sum(x * y for x, y in zip(r, TWIST_V, strict=True))
                if (sign * (v[i] - v[j]) - rv) % 1 == 0 and r[0] > 0 and len(set(r)) > 1:
                    p = sign * (E.row(i) - E.row(j))
                    k = _kind(p)
                    if k in unt:
                        unt[k].append(p)
    assert len(unt["3"]) == len(unt["3b"]) == 6
    assert all((WEAK2 * p.T)[0] != 0 and (WEAK1 * p.T)[0] == 0 for p in unt["3"])
    assert all((WEAK1 * p.T)[0] != 0 and (WEAK2 * p.T)[0] == 0 for p in unt["3b"])

    # twisted coloured matter (shift picture, all sectors g..g^5)
    class InnerModel(GluedModelA8):
        @property
        def element(self):
            return self.action()[:24, :24]

    shifted = InnerModel(model.ku, model.kw, FrameAction(1, (ComponentCycle(1, (1,) * 9),) * 3))
    b1, gram = invariant_basis(shifted, 1)
    basis = b1[:, :24] * ORTHO
    a = 6 * v * basis.T * gram.inv()
    sectors = {k: shift_counts(shifted, tuple(map(int, a)), k) for k in (1, 2, 3)}
    fields = left_handed_with_r(sectors)
    to_mom = (basis * basis.T).inv() * basis
    tw = {"3": [], "3b": []}
    for q, t, _ in fields:
        p = sp.Matrix([q]) * to_mom
        k = _kind(p)
        assert k != "adj"
        if k in tw:
            tw[k].append((t, p))
    assert {t for t, _ in tw["3"] + tw["3b"]} == {4}
    t3 = [p for _, p in tw["3"]]
    t3b = [p for _, p in tw["3b"]]
    assert len(t3) == len(t3b) == 3
    assert all((WEAK1 * p.T)[0] == (WEAK2 * p.T)[0] == 0 for p in t3 + t3b)

    vevs = singlet_momenta()
    # the twisted pair has no mass term 3 3b S^n: its charge is outside the span of the vevs
    pair = next(x + y for x in t3 for y in t3b if tuple(COLOUR * (x + y).T) == (0, 0))
    assert not _in_span(vevs, pair)

    def baryon(trip2, trip1):
        for x, y, z in itertools.product(trip2, trip2, trip1):
            s = x + y + z
            neutral = (WEAK1 * s.T)[0] == (WEAK2 * s.T)[0] == 0
            if x != y and tuple(COLOUR * s.T) == (0, 0) and neutral:
                return s
        return None

    b, bb = baryon(unt["3"], t3), baryon(unt["3b"], t3b)
    assert b is not None and bb is not None
    y1, y2 = sp.Matrix([FIRST]) / 18, sp.Matrix([SECOND]) / 18
    assert all((y * x.T)[0] == 0 for y in (y1, y2) for x in (b, bb))
    trace = -12 * sp.ones(1, 4) * vevs          # 12 (p1+...+p4) = -T  (Astra)
    assert b + bb == trace / 12
    assert not _in_span(vevs, b) and not _in_span(vevs, bb)
