"""Tests for notes/z6ii-flat-directions.md (src/strings4d/z6ii_flat.py).

The scans need the full spectrum (about 2.5 min per coset) and run with STRINGS4D_SLOW=1."""

import itertools
import os
from collections import Counter

import pytest
import sympy as sp

from strings4d.niemeier_a1 import a2_2_planes, model

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


@pytest.fixture(scope="module")
def nie():
    u, w = a2_2_planes()[(1, 1, 2, 3, 3, 6)][0]
    return model(u, w)


def _spectrum(nie, a):
    from strings4d.z6ii_anomaly import strand_roots
    from strings4d.z6ii_spectrum import twisted_counts, untwisted_counts

    secs = {0: untwisted_counts(nie, a, strand_roots(nie))}
    for k in (1, 2, 3):
        secs[k] = twisted_counts(nie, a, k)
    return secs


def _anomalous(nie, a, secs):
    from strings4d.niemeier_a1 import cycles
    from strings4d.z6ii_chirality import invariant_basis
    from strings4d.z6ii_spectrum import fi_singlet_direction, unbroken_su2

    b1, g1 = invariant_basis(nie, 1)
    su2 = unbroken_su2(nie, a)
    for c in cycles():
        al = sp.Matrix([[4 if j == c[0] else 0 for j in range(24)] + [0] * 6])
        if len(c) == 1 and not (nie.ku * al[:, :24].T)[0] and not (nie.kw * al[:, :24].T)[0]:
            x = g1.inv() * (b1 * nie.form * al.T)
            if fi_singlet_direction(secs, su2, x, g1)[0] != 0:
                return x, g1
    raise AssertionError


def test_monomial_rules_on_a_toy_spectrum():
    """psi * phi^n is dangerous iff gauge invariant, Z6 invariant and of degree >= 3."""
    from strings4d.z6ii_flat import dangerous_monomials

    phi, chi = (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)
    psi = (-3, -1, 0, 0, 0, 0)                          # psi phi^3 chi: degree 5
    lh = Counter({(phi, 1): 1, (chi, 0): 1, (psi, 0): 1, (psi, 3): 1, ((-1, 0, 0, 0, 0, 0), 5): 1})
    d = {phi: 1, chi: 1}
    bad = dangerous_monomials(d, {phi: 1, chi: 0}, lh, [])
    assert bad == [(psi, 3, (3, 1))]                    # 3 + 3*1 + 0 = 6; the twist-0 psi fails
    assert dangerous_monomials(d, {phi: 1, chi: 3}, lh, []) == [(psi, 0, (3, 1))]


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_15_state_coset_has_an_all_orders_flat_direction(nie):
    """15-1-6: one vertex direction (phi^3 chi); it is F-flat to all orders under gauge
    invariance and the Z6 quantum symmetry for phi from the 1/6 sector and chi untwisted (and for
    phi from the 1/3 sector with chi from g^3); it breaks both U(1)'s and leaves SU(2)^4."""
    from strings4d.z6ii_flat import scan

    a = (0, 0, 0, 0, 2, 0)
    secs = _spectrum(nie, a)
    xa, g1 = _anomalous(nie, a, secs)
    res = scan(secs, nie, a, xa, g1)
    assert len(res) == 1
    r = res[0]
    assert sorted(r["direction"].values()) == [1, 3]
    assert sorted(r["f_flat_twists"]) == [(0, 1), (3, 4)]     # (chi, phi) twists
    assert r["n_u1"] == 0 and not r["chiral"]


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_12_state_coset_flat_versus_chiral(nie):
    """12-6: 417 vertex directions. 14 are F-flat under gauge + Z6 rules, none of them keeps a
    chiral U(1). The 40 directions that keep a chiral U(1) all admit a dangerous monomial; the
    best ones (over the choice of sectors for the vev fields) first appear at degree 6 (14 of
    them): for the 6 three-field directions psi is the untwisted singlet of charge (0,0,0,0,1,0),
    for the 8 four-field directions psi is a singlet of the 1/2 (g^3) sector (t = 3)."""
    from strings4d.z6ii_flat import dangerous_monomials, left_handed_with_twist, scan
    from strings4d.z6ii_spectrum import unbroken_su2

    a = (0, 0, 0, 0, 1, 0)
    secs = _spectrum(nie, a)
    xa, g1 = _anomalous(nie, a, secs)
    res = scan(secs, nie, a, xa, g1)
    assert len(res) == 417
    flat = [r for r in res if r["f_flat_twists"]]
    assert len(flat) == 14 and not any(r["chiral"] for r in flat)
    chiral = [r for r in res if r["chiral"]]
    assert len(chiral) == 40
    su2, lh = unbroken_su2(nie, a), left_handed_with_twist(secs)
    degs, psis = Counter(), Counter()
    for r in chiral:
        d = r["direction"]
        opts = [sorted({t for (q, t), n in lh.items() if q == v and n > 0}) for v in d]
        top = 0
        for ch in itertools.product(*opts):
            bad = dangerous_monomials(d, dict(zip(d, ch, strict=True)), lh, su2)
            deg = min(1 + sum(b[2]) for b in bad)
            if deg > top:
                top, worst = deg, bad
        degs[top] += 1
        if top == 6:
            six = [b for b in worst if 1 + sum(b[2]) == 6]
            assert len(six) == 1
            psis[len(d), six[0][1], six[0][0] == a] += 1
    assert max(degs) == 6 and degs == Counter({4: 24, 6: 14, 5: 1, 3: 1})
    assert psis == Counter({(3, 0, True): 6, (4, 3, False): 8})


# ------------------------------------------------------------------ R-symmetry rule

def test_right_symmetries_are_z3_times_z6():
    """Right-only automorphisms of A2 + D4 commuting with theta, trivial on the glue: Z3 x Z6,
    the powers of theta on each block."""
    from strings4d.leech_plane import right_lattice
    from strings4d.z6ii_flat import right_symmetries

    a2, d4 = right_symmetries()
    _, th = right_lattice()
    assert sorted(map(str, a2)) == sorted(str(th[:2, :2] ** i) for i in range(3))
    assert sorted(map(str, d4)) == sorted(str(th[2:, 2:] ** i) for i in range(6))


def test_fibre_scalar_pattern(nie):
    """rho_b = theta on A2 is a scalar on the g^3 fibre only; rho_a^2 = theta^2 on D4 on the g and
    g^2 fibres only."""
    from strings4d.z6ii_flat import fibre_scalar

    th = nie.theta
    rho_b = sp.diag(th[:2, :2], sp.eye(4))
    rho_a2 = sp.diag(sp.eye(2), th[2:, 2:] ** 2)
    assert [fibre_scalar(nie, rho_b, k) for k in (1, 2, 3)] == [False, False, True]
    assert [fibre_scalar(nie, rho_a2, k) for k in (1, 2, 3)] == [True, True, False]


def test_r_rule_on_standard_couplings():
    """Calibration: U1 U2 U3, T1 T2 T3 (theta theta^2 theta^3), T4 T1 T1 and T3 T3 U2 are allowed;
    T3 T3 U1 and U1 U1 U3 are not."""
    from strings4d.z6ii_flat import r_rule_allows

    h, t3, o = sp.Rational(1, 2), sp.Rational(1, 3), sp.Integer(0)
    u1, u2, u3 = (0, (1, 0, 0)), (0, (0, 1, 0)), (0, (0, 0, 1))
    t1, t2 = (1, (t3 / 2, t3, h)), (2, (t3, 2 * t3, o))
    t3_, t4 = (3, (h, o, h)), (4, (2 * t3, t3, o))
    ok = lambda *fs: r_rule_allows([(1, t, r) for t, r in fs])  # noqa: E731
    assert ok(u1, u2, u3) and ok(t1, t2, t3_) and ok(t4, t1, t1) and ok(t3_, t3_, u2)
    assert not ok(t3_, t3_, u1) and not ok(u1, u1, u3)


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_12_state_chiral_directions_are_r_protected(nie):
    """12-6 with the R rules: 39 of the 40 chiral-preserving vertex directions are F-flat to all
    orders (gauge + Z6 + R rules), with all vev fields in the untwisted and 1/2 sectors; the
    remaining one has a dangerous cubic. 29 of the protected ones keep SU(2)_6 x U(1)_B with the
    chiral content of notes/z6ii-multiplets.md R6 (hypercharge Y = -3/2 Q_B: 24 (2, -1/2),
    21 (1, 1), 3 (3, 1), 3 (1, -2)); 10 keep SU(2)_6 x U(1)^2. The 29 share one minimal light
    spectrum: all 12 vector-like doublets are lifted."""
    from strings4d.z6ii_flat import (
        best_r_degree,
        left_handed_with_r,
        light_spectrum,
        scan,
        su2_multiplets,
        unbroken_u1s,
    )
    from strings4d.z6ii_spectrum import chiral_multiplets, unbroken_su2

    a = (0, 0, 0, 0, 1, 0)
    secs = _spectrum(nie, a)
    xa, g1 = _anomalous(nie, a, secs)
    res = scan(secs, nie, a, xa, g1)
    su2, lh = unbroken_su2(nie, a), left_handed_with_r(secs)
    degs, sectors, groups, lights = Counter(), Counter(), Counter(), Counter()
    mults = su2_multiplets(secs, su2)
    ub = sp.Matrix([0, 0, 0, 1, 0, 0])
    for r in res:
        if r["chiral"]:
            deg, ch = best_r_degree(r["direction"], lh, su2)
            degs[deg] += 1
            if deg != 99:
                continue
            sectors[tuple(sorted(t for t, _ in ch))] += 1
            u1 = unbroken_u1s(r["direction"], su2, g1)
            groups[len(u1)] += 1
            if len(u1) == 1:
                assert sp.Matrix.hstack(u1[0], ub).rank() == 1
                tot: Counter = Counter()
                for c in chiral_multiplets(secs, su2, [ub]).values():
                    tot.update(c)
                net = {(d[0], -sp.Rational(3, 2) * y[0]): tot[d, y] - tot.get((d, (-y[0],)), 0)
                       for d, y in tot}
                net = {k: n for k, n in net.items() if n > 0}
                h = sp.Rational(1, 2)
                assert net == {(2, -h): 24, (1, 1): 21, (3, 1): 3, (1, -2): 3}
                choice = dict(zip(r["direction"], ch, strict=True))
                light = light_spectrum(mults, r["direction"], choice, -sp.Rational(3, 2) * ub)
                lights[tuple(sorted(light.items(), key=str))] += 1
    assert degs == Counter({99: 39, 3: 1})
    assert all(set(s) <= {0, 3} for s in sectors)
    assert groups == Counter({1: 29, 2: 10})
    assert len(lights) == 1
    assert dict(next(iter(lights))) == {
        (2, -h): 24, (1, 1): 24, (1, -1): 3, (3, 1): 3, (3, 0): 3, (1, -2): 3, (1, 3): 1,
        (1, -3): 1, (1, 0): 47}


def test_chiral_cosets_form_two_orbits(nie):
    """768 left symmetries (|C_M24(6A)| = 24 permutations x 2^8 cycle signs, those fixing F)
    plus h -> -h act transitively on the 16 cosets of the 12-state class and on the 8 cosets of
    the 15-state class: every coset of a class gives an isomorphic model."""
    from strings4d.niemeier_a1 import chiral_coset_orbits, left_symmetries_fixing_plane

    assert len(left_symmetries_fixing_plane(nie)) == 768
    orbits = sorted(chiral_coset_orbits(nie), key=len)
    assert [len(o) for o in orbits] == [8, 16]
    assert (0, 0, 0, 0, 1, 0) in orbits[1] and (0, 0, 1, 1, 3, 2) in orbits[1]
    assert (0, 0, 0, 0, 2, 0) in orbits[0]
