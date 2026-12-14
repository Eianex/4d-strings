"""Singlet Fayet–Iliopoulos cancellation, F selection and colour chirality."""

from collections import Counter

import sympy as sp

from strings4d.niemeier_a5d4 import LEFT_FORM
from strings4d.niemeier_a5d4_spectrum import colour_model, colour_spectrum, gauge_labels
from strings4d.niemeier_a5d4_vacuum import (
    VEV_H_MOMENTA,
    VEV_NUMERATORS,
    VEV_TWISTS,
    chiral_colour_weights,
    colour_mass_candidates,
    f_term_candidates,
    vacuum_charges,
)
from strings4d.z6ii_flat import left_handed_with_r
from strings4d.z6ii_spectrum import left_handed


def test_singlet_vacuum_preserves_colour_chirality_and_has_no_allowed_f_term():
    model, phase = colour_model()
    sectors = colour_spectrum(model, phase)
    matter = left_handed(sectors)
    fields = left_handed_with_r(sectors)
    charges = vacuum_charges(model)
    momenta = sp.Matrix(VEV_NUMERATORS) / 3

    assert charges.rank() == 3
    for momentum, q, t, h in zip(
        (momenta.row(i) for i in range(3)), charges.tolist(), VEV_TWISTS, VEV_H_MOMENTA, strict=True
    ):
        assert fields[tuple(q), t, h] > 0
        # A nonzero root step from a zero-weight norm-two state has norm four,
        # so each VEV is a singlet and preserves all the simple gauge groups.
        assert (momentum * LEFT_FORM * momentum.T)[0] == 2
        assert gauge_labels(momentum) == ((0, 0), (0, 0), 0)

    trace = sum((n * sp.Matrix([q]) for q, n in matter.items()), sp.zeros(1, 22))
    assert trace != sp.zeros(1, 22)
    assert sp.Matrix([[12, 12, 12]]) * charges == -trace

    # At any degree the gauge equations give at most one vector of powers
    # per outside field. The only candidate is a cubic with the wrong H sum.
    dangerous = f_term_candidates(charges, fields)
    assert [(t, powers, h) for _, t, powers, h in dangerous] == [(2, (0, 1, 1), (1, 2, 0))]
    assert chiral_colour_weights(model, charges, fields) == Counter({
        ((1, 0), (0, 0), 0): 2,
        ((-1, 1), (0, 0), 0): 2,
        ((0, -1), (0, 0), 0): 2,
        ((-1, 0), (0, 0), 0): 2,
        ((1, -1), (0, 0), 0): 2,
        ((0, 1), (0, 0), 0): 2,
    })
    # Three entries per triplet–antitriplet pair. The two allowed cubics
    # use a t=2 VEV and one t=4 state together with an untwisted field.
    assert colour_mass_candidates(model, charges, fields) == {
        ((0, 4), (0, 1, 0)): 3,
        ((0, 4), (0, 0, 1)): 3,
    }
