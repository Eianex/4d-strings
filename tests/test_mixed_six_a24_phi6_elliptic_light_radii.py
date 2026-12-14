"""Finite charge-preserving radius locus: exact lattice inputs to its rank bound."""

from math import lcm

from sympy import Matrix, eye, kronecker_product, simplify, symbols
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, projector
from test_mixed_six_a24_phi6_elliptic_fi import chiral, marked_fibers


def sign_plane(lattice, pl, pr, p2):
    left_sign = atlas(pl*p2, lattice)*Matrix([[1, 2], [-513, -1025]])
    right_sign = atlas(pr*p2, lattice)*Matrix([[1, 0], [261, 1]])
    return left_sign[:, 0].row_join(right_sign), left_sign[:, 1]


def test_a24_elliptic_charge_preserving_radius_locus():
    g, lattice, f, pl, pr, (_, r3, n) = chiral()
    left, right = atlas(pl, lattice), atlas(pr, lattice)
    gl, gr = coordinates(left, g*left), coordinates(right, g*right)
    kron = kronecker_product
    constraints = kron(eye(left.cols), gr)-kron(gl.T, eye(right.cols))
    moduli = Matrix.hstack(*constraints.nullspace())
    assert moduli.cols == 6

    p, q, a = marked_fibers()
    p2, p3 = cartan(1)[4:6]
    assert f*p == p and (f+p2)*q == q and (f+p3-r3)*a == a
    assert any(p2*q) and any((p3-r3)*a)
    # Both allowed A charge representatives differ only in the fixed b direction.
    w, other_left = sign_plane(lattice, pl, pr, p2)
    assert p2*q == other_left/6
    cut = projector(w)
    assert gram(w) == Matrix.diag(6, -4, -6)
    assert g*w == -w
    assert not any(cut*Matrix.hstack(p, q, a))
    assert pr*p3 == r3 and pr*(eye(g.rows)-f-p2-p3) == n
    assert p3.rank() == 4 and (p3-r3).rank() == 2

    effect = [kron(coordinates(left, v).T, eye(right.cols))*moduli for v in (p, q, a)]
    assert [mat.rank() for mat in effect] == [0, 2, 2]
    surviving = Matrix.vstack(*effect)
    assert surviving.rank() == 4
    for v in surviving.nullspace():
        mode = moduli*v
        boost = Matrix(right.cols, left.cols, lambda i, j, mode=mode: mode[j*right.cols+i])
        assert (right*boost).rank() == 1
        assert p2*right*boost == right*boost
        assert boost*coordinates(left, (pl-cut)*left) == Matrix.zeros(right.cols, left.cols)

    # E of the orthogonal complement is fixed at every point of the locus.
    # Therefore any nonzero frozen projection costs at least 1/12 in E.
    frozen = (eye(g.rows)-cut)*lattice
    metric = frozen.T*G*(pl-pr)*frozen
    assert lcm(*((metric[i, j]*(2 if i != j else 1)).q
                 for i in range(metric.rows) for j in range(i+1))) == 12

    # A null ray of the mutable W is integral and exchanged with its negative.
    d = (w[:, 0]-w[:, 2])/3
    assert all(x.q == 1 for x in coordinates(lattice, d))
    assert gram(d)[0] == 0 and g*d == -d
    assert (d.T*G*(pl-pr)*d)[0] == R(4, 3)

    # The unboosted right direction b1 pairs integrally with the full lattice.
    # Thus a null charge in W with any b1 component costs at least 1/6 in E.
    b1 = w[:, 2]
    assert all(x.q == 1 for x in coordinates(lattice, b1))
    assert pr*b1 == b1 and gram(b1)[0] == -6
    assert all(x.q == 1 for x in b1.T*G*lattice)

    # In the other two directions no nonzero rational null vector exists:
    # modulo four both integer coordinates must be even, enabling descent.
    assert {(x % 2, y % 2) for x in range(4) for y in range(4)
            if (3*x*x - 2*y*y) % 4 == 0} == {(0, 0)}

    # Rational null lines of W, including the opposite cusp at v = 0.
    u, v = symbols("u v")
    ray = Matrix([2*u*u + 3*v*v, 6*u*v, 2*u*u - 3*v*v])
    assert simplify((ray.T*gram(w)*ray)[0]) == 0
    assert ray.subs({u: 1, v: 1}) == Matrix([5, 6, -1])


def test_a24_elliptic_pell_return():
    g, lattice, f, pl, pr, _ = chiral()
    p2 = cartan(1)[4]
    w, _ = sign_plane(lattice, pl, pr, p2)
    plane = w[:, :2]
    h = gram(plane)
    assert h == Matrix.diag(6, -4)
    assert all(x.q == 1 for x in coordinates(lattice, plane))
    identity = eye(g.rows)
    ell = gram(lattice)
    gi = coordinates(lattice, g*lattice)
    t = Matrix([[5, 4], [6, 5]])
    assert t.T*h*t == h and t.det() == 1 and t.trace() == 10
    on_plane = h.inv()*plane.T*G
    fixed = Matrix.hstack(f*lattice, *marked_fibers())
    for power, congruence in ((2, 2), (4, 4), (12, 12)):
        u = identity + plane*(t**power-eye(2))*on_plane
        ui = coordinates(lattice, u*lattice)
        assert ui.T*ell*ui == ell and ui.det() == 1
        assert ui*gi == gi*ui and u*fixed == fixed
        assert all((x/congruence).q == 1 for x in ui-eye(lattice.cols))
        if power == 2:
            certificate = Matrix([[8, -10], [10, -12]])*plane.T*G
            assert (u-identity)*lattice == plane*certificate*lattice
        # The right frame transported by a boost sees the same twist.
        assert (u*pr*u.inv())*g == g*(u*pr*u.inv())
        for k in range(1, 6):
            if k % 2:
                # The correction belongs to (1-g^k)Gamma in reflected sectors.
                half = (u-identity)*lattice/2
                assert all(x.q == 1 for x in coordinates(lattice, half))
                assert (identity-g**k)*half == (u-identity)*lattice
            else:
                # In the other sectors the boost plane is pointwise fixed by the twist.
                assert (identity-g**k)*(u-identity) == Matrix.zeros(g.rows)
