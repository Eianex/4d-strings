"""Tests for notes/z6ii-multiplets.md (src/strings4d/z6ii_spectrum.py).

The full spectrum needs all twisted traces (about 2.5 min) and runs with STRINGS4D_SLOW=1."""

import os
from collections import Counter

import pytest
import sympy as sp

from strings4d.niemeier_a1 import a2_2_planes, model

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
A_15_16 = (0, 0, 0, 0, 2, 0)     # the 15-state chiral coset of tests/test_z6ii_anomaly.py


@pytest.fixture(scope="module")
def nie():
    u, w = a2_2_planes()[(1, 1, 2, 3, 3, 6)][0]
    return model(u, w)


def test_oscillator_counts():
    from strings4d.z6ii_spectrum import oscillators

    # 6A^2 = 1^6 3^6: six eigenvalues exp(2 pi i/3); 6A^3 = 1^8 2^8: eight eigenvalues -1
    assert oscillators(2, sp.Rational(1, 3)) == 6
    assert oscillators(3, sp.Rational(1, 2)) == 8


def test_fibre_dimensions(nie):
    """D2 = 3, D3 = 4. g^2: 3 g-fixed momenta (dim 3) and 7 g-orbits of length 2 (dim 6); p = 0 is
    not in (Gamma^{g^2})* - 2h, so no oscillator states. g^3: 10 fixed momenta (dim 4) and 10
    orbits of length 3 (dim 12), plus 8 oscillators x 4 at p = 0 (3h is in the dual lattice)."""
    from strings4d.z6ii_spectrum import fibre_dims

    zero = tuple([sp.Integer(0)] * 6)
    d2, d3 = fibre_dims(nie, A_15_16, 2), fibre_dims(nie, A_15_16, 3)
    assert zero not in d2 and Counter(d2.values()) == {3: 3, 6: 7}
    assert d3.pop(zero) == 32 and Counter(d3.values()) == {4: 10, 12: 10}


def test_unbroken_su2_and_untwisted_adjoints(nie):
    """SU(2) at levels 3, 1, 3, 6 survive (d h.alpha in Z). Untwisted fermions per helicity: one
    invariant state per root orbit and R state, so the adjoint multiplicities are
    1 + (number of adjoint chiral multiplets): 2, 1, 2, 4 (the 6-cycle has h.alpha = 0 and keeps
    every R state)."""
    from strings4d.z6ii_anomaly import strand_roots
    from strings4d.z6ii_spectrum import multiplets, unbroken_su2, untwisted_counts

    su2 = unbroken_su2(nie, A_15_16)
    assert [d for d, _ in su2] == [3, 1, 3, 6]
    cnt = untwisted_counts(nie, A_15_16, strand_roots(nie))
    mt = multiplets(cnt, su2, [])
    adj = {dims: n for (dims, hel), n in mt[()].items() if hel > 0 and 3 in dims}
    assert adj == {(3, 1, 1, 1): 2, (1, 3, 1, 1): 1, (1, 1, 3, 1): 2, (1, 1, 1, 3): 4}


def test_decompose():
    from strings4d.z6ii_spectrum import decompose

    w = Counter({(1, 0): 2, (-1, 0): 2, (2, 0): 1, (0, 0): 1, (-2, 0): 1})
    assert decompose(w) == {(2, 1): 2, (3, 1): 1}
    assert decompose(Counter({(2,): 1, (-2,): 1})) == {(3,): 1, (1,): -1}


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_full_spectrum_15_state_coset(nie):
    """Every (charge, R state) count is a non-negative integer (asserted inside twisted_counts);
    no SU(2) has a global (Witten) anomaly; Tr Q_A = 24 for Q_A = p.alpha (|alpha|^2 = 2), i.e.
    12 sqrt(2) at unit norm as in notes/z6ii-full-anomaly.md A3; and there are SU(2)^4-singlet
    fields with Q_A < 0 whose vevs give a D-flat direction for the non-anomalous U(1) (the
    monomial phi^3 chi), able to absorb the Fayet-Iliopoulos term."""
    from strings4d.z6ii_anomaly import strand_roots
    from strings4d.z6ii_chirality import invariant_basis
    from strings4d.z6ii_spectrum import (
        chiral_multiplets,
        doublet_parity,
        twisted_counts,
        unbroken_su2,
        untwisted_counts,
    )

    secs = {0: untwisted_counts(nie, A_15_16, strand_roots(nie))}
    for k in (1, 2, 3):
        secs[k] = twisted_counts(nie, A_15_16, k)
    su2 = unbroken_su2(nie, A_15_16)
    assert doublet_parity(secs, su2) == [0, 0, 0, 0]
    b1, g1 = invariant_basis(nie, 1)
    gi = g1.inv()
    from strings4d.niemeier_a1 import cycles

    h = sp.Matrix([A_15_16]) * b1 / 6
    xa = None  # Q_A = p.alpha, alpha the root of the broken fixed strand
    for al_idx in range(24):
        al = sp.Matrix([[4 if j == al_idx else 0 for j in range(24)] + [0] * 6])
        if (nie.ku * al[:, :24].T)[0] or (nie.kw * al[:, :24].T)[0]:
            continue
        cyc = next(c for c in cycles() if al_idx in c)
        if len(cyc) == 1 and not (h * nie.form * al.T)[0].is_integer:
            xa = gi * (b1 * nie.form * al.T)
    xb = sp.Matrix([0, 0, 0, 1, 0, 0])
    assert (xa.T * g1 * xb)[0] == 0
    assert all((xa.T * g1 * x)[0] == 0 and (xb.T * g1 * x)[0] == 0 for _, x in su2)
    cm = chiral_multiplets(secs, su2, [xa, xb])
    assert sum(n * sp.prod(d) for (d, _), n in cm[1].items()) == 90
    assert sum(n * sp.prod(d) for (d, _), n in cm[2].items()) == 51
    assert sum(n * sp.prod(d) for (d, _), n in cm[3].items()) == 62
    tr = sum(n * sp.prod(d) * u[0] for c in cm.values() for (d, u), n in c.items())
    assert tr == 24
    one = (1, 1, 1, 1)
    third = sp.Rational(2, 3)
    assert cm[1][one, (-third, third)] == 6 and cm[2][one, (-third, third)] == 3
    assert cm[0][one, (0, -2)] == 1 and cm[3][one, (0, -2)] == 2


def _broken_fixed_strands(nie, a):
    """[(h.alpha, x-vector of p.alpha)] for the roots alpha of the fixed strands (1-cycles
    orthogonal to F) whose SU(2) the shift breaks, and the Gram matrix of I."""
    from strings4d.niemeier_a1 import cycles
    from strings4d.z6ii_chirality import invariant_basis

    b1, g1 = invariant_basis(nie, 1)
    h = sp.Matrix([a]) * b1 / 6
    out = []
    for c in cycles():
        al = sp.Matrix([[4 if j == c[0] else 0 for j in range(24)] + [0] * 6])
        if len(c) == 1 and not (nie.ku * al[:, :24].T)[0] and not (nie.kw * al[:, :24].T)[0]:
            ha = (h * nie.form * al.T)[0]
            if not ha.is_integer:
                out.append((ha, g1.inv() * (b1 * nie.form * al.T)))
    return out, g1


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_12_state_coset_keeps_a_chiral_su2_u1_after_fi(nie):
    """12-state coset (only SU(2)_6 unbroken): integral spectrum, no Witten anomaly, Tr Q_A = 24,
    and an SU(2)-singlet D-flat direction that cancels the FI term and leaves U(1)_B
    (x_B = (0,0,0,1,0,0)) unbroken. Under SU(2)_6 x U(1)_B the left-handed spectrum stays chiral:
    net 24 doublets at Q_B = 1/3, 3 triplets and 21 singlets at -2/3, 3 singlets at 4/3, which
    is free of all SU(2)_6 x U(1)_B anomalies."""
    from strings4d.z6ii_anomaly import strand_roots
    from strings4d.z6ii_spectrum import (
        doublet_parity,
        fi_singlet_direction,
        left_handed,
        multiplets,
        twisted_counts,
        unbroken_su2,
        untwisted_counts,
    )

    a = (0, 0, 0, 0, 1, 0)
    secs = {0: untwisted_counts(nie, a, strand_roots(nie))}
    for k in (1, 2, 3):
        secs[k] = twisted_counts(nie, a, k)
    su2 = unbroken_su2(nie, a)
    assert [d for d, _ in su2] == [6] and doublet_parity(secs, su2) == [0]
    # both fixed strands are broken here (h.alpha = -1/2, 1/6); only the one with h.alpha = 1/6
    # carries the anomaly (Tr over the other is 0)
    strands, g1 = _broken_fixed_strands(nie, a)
    traces = {ha: fi_singlet_direction(secs, su2, x, g1)[0] for ha, x in strands}
    assert traces == {sp.Rational(-1, 2): 0, sp.Rational(1, 6): 24}
    xa = dict(strands)[sp.Rational(1, 6)]
    xb = sp.Matrix([0, 0, 0, 1, 0, 0])
    tr, w = fi_singlet_direction(secs, su2, xa, g1, keep=[xb])
    assert tr == 24 and w
    q = sp.Matrix([list(k) for k in w])
    assert (q * xb).is_zero_matrix and (q * xa).rank() == 1
    unbroken = q.col_join(su2[0][1].T * g1).nullspace()
    assert len(unbroken) == 1 and unbroken[0] / unbroken[0][3] == xb
    lh = left_handed(secs)
    mt = multiplets({(k, (sp.Rational(1, 2),)): n for k, n in lh.items()}, su2, [xb])
    c = Counter()
    for u, d in mt.items():
        for (dims, _), n in d.items():
            c[dims, u[0]] += n
    asym = {k: c[k] - c[k[0], -k[1]] for k in list(c) if k[1] > 0}
    asym.update({(k[0], -k[1]): -c[k] for k in list(c) if k[1] < 0 and (k[0], -k[1]) not in c})
    third = sp.Rational(1, 3)
    assert {k: v for k, v in asym.items() if v} == {((2,), third): 24, ((1,), 2 * third): -21,
                                                     ((3,), 2 * third): -3, ((1,), 4 * third): 3}
