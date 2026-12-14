"""Electric-charge quantisation versus the level of hypercharge in Astra's A8^3 model.

opus-5.5-high, 2026-12-13; notes/a8-charge-quantisation.md. With either of Astra's hypercharges
(k_Y = 5/3), 134 of the 220 massless colour-singlet weights have fractional electric charge. Every
hypercharge of the model that quantises all massless charges (orthogonal to colour, SU(2)_L and the
anomalous trace, quark doublet 1/6) has k_Y >= 17/3; at 17/3 there are 66 of them, 64 of which
give exactly one net Standard-Model family.
"""

import sys
from collections import Counter
from pathlib import Path

import sympy as sp

from strings4d.a8_charge_quantisation import (
    COLOUR,
    charge_defects,
    massless_states,
    quantised_hypercharges,
)
from strings4d.a8_family import FIRST, SECOND, singlet_momenta

E = sp.eye(27)
WEAK1, WEAK2 = E.row(13) - E.row(17), E.row(14) - E.row(15)


def _model():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_a8_colour_dynamics as cd

    return cd._model()


def _family(conj):
    s = -1 if conj else 1
    trip = [(1, 0), (-1, 1), (0, -1)]
    f = [(s * a, s * c, t, 1) for a, c in trip for t in (-1, 1)]
    f += [(-s * a, -s * c, 0, h) for a, c in trip for h in (-4, 2)]
    f += [(0, 0, 1, -3), (0, 0, -1, -3), (0, 0, 0, 6)]
    e = Counter(f)
    for x in f:
        e[tuple(-y for y in x)] -= 1
    return {k: n for k, n in e.items() if n}


def test_fractional_charges_and_the_level_of_a_quantising_hypercharge():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_niemeier_a8_model as a8

    sf, v = _model()
    states, basis = massless_states(sf, v)
    assert len(states) == 238
    singlets = [p for p in states if tuple(COLOUR * p.T) == (0, 0)]
    assert len(singlets) == 220
    readings = ((sp.Matrix([FIRST]) / 18, WEAK1, "3b"), (sp.Matrix([SECOND]) / 18, WEAK2, "3"))
    for y, w, quark in readings:
        bad = charge_defects(states, y, w, quark)
        assert all(k == "1" for k, _ in bad) and len(bad) == 134
        r = sp.Rational
        assert Counter(abs(q) for _, q in bad) == {r(1, 6): 64, r(1, 3): 54, r(1, 2): 8, r(2, 3): 8}

    # the anomalous trace, from Astra's singlets: 12 (p1 + ... + p4) = -T
    trace = -12 * sp.ones(1, 4) * singlet_momenta()
    found = quantised_hypercharges(states, basis, trace, WEAK1, sp.Rational(17, 3))
    assert len(found) == 66 and {k for k, _ in found} == {sp.Rational(17, 3)}
    assert quantised_hypercharges(states, basis, trace, WEAK1, sp.Rational(16, 3)) == []

    # net index of the minimal ones (Astra's capture of the signed net spectrum)
    cap = {}
    saved = a8._check_family, a8._check_twisted_channels
    a8._check_family = lambda b, g, net, tr, ch: cap.update(b=b, g=g, net=net)
    a8._check_twisted_channels = lambda *a, **k: None
    try:
        a8.test_hidden_abelian_chirality_without_three_plus_six()
    finally:
        a8._check_family, a8._check_twisted_channels = saved
    gi = cap["g"].inv()
    net = {tuple(sp.Matrix([q]) * gi * cap["b"]): n for q, n in cap["net"].items()}

    def index(y):
        cnt = Counter()
        for p, n in net.items():
            pm = sp.Matrix([p])
            lab = tuple(COLOUR * pm.T) + ((WEAK1 * pm.T)[0], 6 * (y * pm.T)[0])
            cnt[lab] += n
            cnt[tuple(-x for x in lab)] -= n
        return {k: n for k, n in cnt.items() if n}

    families = sum(index(y) in (_family(False), _family(True)) for _, y in found)
    assert families == 64
