"""Full homogeneous period lattice for the optional four-twist source."""

from math import lcm

from sympy import Matrix, eye, zeros
from sympy import Rational as R

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, smith
from test_mixed_six_a24_phi6_elliptic_fi import chiral, reduce_basis


def same_lattice(a, b):
    return abs(coordinates(a, b).det()) == 1 and all(
        x.q == 1 for x in coordinates(a, b)
    )


def test_a24_optional_homogeneous_doubled_periods_and_b_pairing():
    g, lattice, _, _, _, (_, r3, n) = chiral()
    _, _, _, _, _, p3, _ = cartan(1)
    i = eye(g.rows)
    s_a, s_s, s_n = g**3, g**5, g**2
    assert s_a*s_s*s_n*s_n == i

    nlat = reduce_basis(atlas(n, lattice))
    llat = reduce_basis(atlas(p3-r3, lattice))
    rlat = reduce_basis(atlas(r3, lattice))
    u = atlas(p3+n, lattice)

    m_a, m_n = (ibasis((i-s)*lattice) for s in (s_a, s_n))
    # Gauge away the homogeneous translation at S1. The closure condition
    # then says exactly that the A translation is also in the n image.
    joint = kernel(coordinates(lattice, m_a.row_join(-m_n)))
    shared = ibasis(m_a*joint[:m_a.cols, :])
    assert same_lattice(shared, nlat)
    assert same_lattice(m_n, u)

    d0 = ibasis((i-s_s)*shared)
    d1 = ibasis(-(i-s_s)*m_n)
    assert same_lattice(d0, nlat)
    assert abs(coordinates(u, d1).det()) == 9
    assert smith(gram(d1)) == (6, [3, 3, 3, 9, 9])
    assert same_lattice(ibasis(n*d1), nlat/2)
    assert same_lattice(d1*kernel((i-n)*d1), nlat)
    assert all(x.q == 1 for x in coordinates(rlat, r3*d1))

    # Modulo the pure sublattices the right N half-steps are glued to
    # left order-three half-steps, not to the right order-three plane.
    joint = coordinates(nlat, n*d1).col_join(coordinates(llat, (p3-r3)*d1))
    residues = {
        tuple((joint*Matrix([(mask >> j) & 1 for j in range(6)]))[k] % 1
              for k in range(4))
        for mask in range(64)
    }
    assert residues == {
        (R(a, 2), R(b, 2), R(b, 2), R((a+b) % 2, 2))
        for a in range(2) for b in range(2)
    }

    reflect_n = i-2*n
    assert lcm(*(x.q for x in coordinates(lattice, reflect_n*lattice))) == 3
    assert same_lattice(d1, reflect_n*d1)

    # In the B gauge of the doubled-period construction, the remaining
    # K term vanishes on U. This is a bilinear evaluation, not a sewn phase.
    bform = G*(g**2-g**-2)/2
    eps = Matrix([[0, 1], [-1, 0]])
    assert nlat.T*bform*nlat == 3*eps
    assert nlat.T*bform*d1 == 3*eps*coordinates(nlat, n*d1)
    assert (reflect_n.T*bform*reflect_n-bform)*u == zeros(g.rows, u.cols)
    for a in (0, 1):
        for b in (0, 1):
            m = Matrix([a, b])
            pair = (3*eps*m/2).applyfunc(lambda x: x % 1)
            assert pair == Matrix([R(b, 2), R(a, 2)])
