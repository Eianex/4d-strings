"""Left sign-plane Ward filter and restored marked oscillator at the massive pole."""

from sympy import Matrix, zeros
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram
from test_mixed_six_a24_phi6_elliptic_fi import MODES, SUPPORT, VAC, census, chiral, marked_fibers
from test_mixed_six_a24_phi6_elliptic_meson_pairing import pairing_data


def ground_with_charge(k, charge):
    sign = -1 if k == 4 else 1
    v, = [sign*Matrix(v) for v, (ch, orbit, degree, count) in
          census(2 if k == 4 else 1).items()
          if ch == tuple(sign*x for x in charge) and orbit == count == 1 and degree == 0]
    return v


def test_a24_a_s1_n1_mismatched_left_sign_weights():
    g, lattice, f, pl, pr, _ = chiral()
    p2 = cartan(1)[4]
    sign = pl*p2
    basis = atlas(sign, lattice)
    assert basis.cols == 2 and g*basis == -basis
    _, _, a = marked_fibers()
    s = ground_with_charge(1, SUPPORT[0])
    rows = pairing_data()[0][9, 9]
    assert tuple(k for k, _ in rows) == (4, 4)
    n1, n2 = (ground_with_charge(k, charge) for k, charge in rows)
    assert f*(a+s+n1+n2) == zeros(g.rows, 1)
    assert all(not any(sign*v) for v in (a, s, n1, n2))
    assert not any(pr*a)
    # The momentum of A is NOT an oscillator-free physical state in this Cartan.
    h_a = (a.T*G*a)[0]/2+VAC[3]
    assert h_a == R(1, 2)
    assert MODES[3] == ((R(1, 2), 2),)
    assert g**3*basis == -basis and g**4*basis == basis
    assert (s.T*G*s)[0]/2+VAC[1] == 1
    assert all((v.T*G*v)[0]/2+VAC[2] == 1 for v in (n1, n2))
    reflected_vacuum = R(basis.cols, 16)
    assert reflected_vacuum+(1-h_a) == R(5, 8)
    assert reflected_vacuum == R(1, 8)


def test_a24_marked_sign_oscillator_changes_residue_ratio():
    _, lattice, _, pl, pr, _ = chiral()
    p2 = cartan(1)[4]
    left = atlas(p2*pl, lattice)*Matrix([[1, 2], [-513, -1025]])
    right = atlas(p2*pr, lattice)*Matrix([[1, 0], [261, 1]])
    axes = left.row_join(right)
    assert gram(axes) == Matrix.diag(6, 12, -4, -6)
    _, q, _ = marked_fibers()
    assert coordinates(axes, p2*q) == Matrix([0, R(1, 6), 0, 0])
    for i in (-1, 1):
        for j in (-1, 1):
            ground = axes*Matrix([R(i, 6), R(j, 4), R(j, 4), -R(i, 6)])
            excited = axes*Matrix([R(i, 6), -R(j, 12), R(j, 4), -R(i, 6)])
            # Contraction of A's left mode with the untwisted sign exponent.
            h_ground, h_excited = ((left[:, 1].T*G*v)[0] for v in (ground, excited))
            assert h_ground == 3*j and h_excited == -j
            assert h_excited/h_ground == -R(1, 3)
            assert pr*ground == pr*excited
