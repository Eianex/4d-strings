"""Infrared gap and right cut periods for the optional A S1 n1 source."""

import mpmath as mp
from sympy import Matrix
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_complement import atlas, cartan
from test_mixed_six_a24_phi6_elliptic_fi import (
    MODES,
    SUPPORT,
    VAC,
    census,
    chiral,
    fermions,
    marked_fibers,
)
from test_mixed_six_a24_phi6_elliptic_intermediates import character_pairing
from test_mixed_six_a24_phi6_elliptic_meson_pairing import pairing_data


def test_a24_optional_quartic_all_massless_residues_absent():
    g, lattice, f, pl, pr, (r2, _, _) = chiral()
    _, _, _, _, p2, _, _ = cartan(1)
    c = atlas(p2-r2, lattice).row_join(atlas(r2, lattice))
    p, q, a = marked_fibers()
    s, = [Matrix(v) for v, (ch, orbit, degree, count) in census(1).items()
          if ch == SUPPORT[0] and orbit == count == 1 and degree == 0]
    entries, _ = pairing_data()
    n = []
    for sector, charge in entries[9, 9]:
        assert sector == 4
        v, = [-Matrix(v) for v, (ch, orbit, degree, count) in census(2).items()
              if ch == tuple(-x for x in charge) and orbit == count == 1 and degree == 0]
        n.append(v)
        assert not any(p2*v)
    assert not any(p2*(a+s))
    assert not any(v % 1 for v in character_pairing(g, lattice, 1, c)*(s-p))
    assert not any(v % 2 for v in c.T*G*q)

    def fixed_weight(v):
        assert not any(pr*v)
        return (v.T*G*pl*v)[0]/2

    assert fixed_weight(f*(a+s)) + VAC[2] == R(4, 3)
    assert [fixed_weight(f*(a+v)) + VAC[1] for v in n] == [1, 1]
    assert min(mode for mode, _ in MODES[1]) == R(1, 3)

    # Pick the two chiral fermions at A and S1, and both k=4 scalars.
    # Any crossed massless intermediate is Ramond in the conjugate k=5 sector.
    spin_a, = [r for r in fermions(-3) if r[0] < 0]
    spin_n, = [r for r in fermions(-4) if r[0] < 0]
    crossed = fermions(-5)
    assert len(crossed) == 1
    assert [tuple(x+y+z-R(1, 2) for x, y, z in
                  zip(spin_a[1:], spin_n[1:], r[1:], strict=True))
            for r in crossed] == [(-1, 0, 0)]


def test_a24_optional_real_slice_period_matrix():
    with mp.workdps(80):
        def q(a, b):
            return mp.mpf(a)/b
        for x in (q(1, 10), q(1, 2), q(7, 8)):
            columns = []
            for a, b, c in ((q(1, 2), q(1, 6), q(2, 3)), (q(1, 2), q(5, 6), q(1, 3))):
                p0 = x**(a+b-1)*mp.beta(a, b)*mp.hyp2f1(1-c, a, a+b, x)
                p1 = (1-x)**(b+c-1)*mp.beta(c, b)*mp.hyp2f1(1-a, c, b+c, 1-x)
                def direct(t, first, last, b=b):
                    return mp.quad(
                        lambda u: u**(first-1)*(1-u)**(b-1)*(1-t*u)**(last-1),
                        [0, q(1, 2), 1],
                    )
                assert abs(x**(a+b-1)*direct(x, a, c)/p0-1) < q(1, 10**12)
                assert abs((1-x)**(b+c-1)*direct(1-x, c, a)/p1-1) < q(1, 10**12)
                columns.append((p0, p1, mp.expjpi(b+c-2), mp.expjpi(c-1)))
            p0, p1, phase0, phase1 = columns[0]
            r0, r1, conj0, conj1 = columns[1]
            det = p0*r1*phase0*conj1.conjugate() - p1*r0*phase1*conj0.conjugate()
            assert abs(abs(det)/(p0*r1+p1*r0)-1) < q(1, 10**70)
