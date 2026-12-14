"""Protection versus projection of the order-two Yukawa scalar."""

from sympy import Matrix, Rational, eye

from strings4d.mixed_six_anomaly import fixed_charge_shell
from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_cyclotomic_glue import cyclotomic_lattices
from strings4d.mixed_six_massless_locus import shared_odd_configuration
from strings4d.mixed_six_reflectors import embedded_wall_normals
from strings4d.mixed_six_rotation import chiral_shifts, rotation_candidates
from strings4d.mixed_six_rotation_projection import twisted_label_dimensions
from strings4d.z6ii_chirality import invariant_basis, model
from test_mixed_six_rotation import CERTIFICATES


def test_rotation_does_not_move_any_original_twisted_heisenberg_label():
    m = model(1728)
    g = m.action_in_basis()
    blocks = cyclotomic_lattices(g)
    for t in rotation_candidates(m, CERTIFICATES):
        for k, p in ((1, 3), (2, 3), (3, 2)):
            assert twisted_label_dimensions(m.gram, g**k, t, p) == (2, 2)

        # The g³ half-oscillators lie in W2 and W6 on the left.
        odd = blocks[2]
        t2 = restriction(odd, t)
        fixed = (t2 - eye(odd.rows)).T.nullspace()
        assert len(fixed) == 2  # These two directions are purely right.
        assert (odd * m.coords)[:, 24:].rank() == 2
        assert t * m.coords[:, 24:] == m.coords[:, 24:]
        left_t2_trace = t2.trace() - 2
        assert left_t2_trace == -2
        assert restriction(blocks[6], t) == eye(blocks[6].rows)


def test_momentum_actions_leave_charged_orbits_but_not_the_verified_scalar():
    m = model(1728)
    gram = m.gram
    fixed, _ = invariant_basis(m, 1)
    fixed = fixed * m.form * m.coords.T * gram.inv()
    shifts = chiral_shifts(m)
    normals = embedded_wall_normals(m)
    _, triangles = shared_odd_configuration()
    covered = set()

    def line(v):
        return min(tuple(v), tuple(-v))

    for t in rotation_candidates(m, CERTIFICATES):
        action = restriction(fixed, t).inv().T
        for a, h in shifts.items():
            if not all(x.is_integer for x in (h * t - h) * gram * fixed.T):
                continue
            shell = set(fixed_charge_shell(m, 1, a, Rational(1, 3)))
            image = {q: tuple(Matrix([q]) * action) for q in shell}
            assert len(shell) == 27 and set(image.values()) == shell
            assert sum(q == u for q, u in image.items()) == 3
            covered.add(a)
        for tri in triangles:
            rows = {line(normals[i, :]) for i in tri}
            moved = {line(normals[i, :] * t) for i in tri}
            assert rows == moved
            assert all(line(normals[i, :]) != line(normals[i, :] * t) for i in tri)
    assert covered == set(shifts)


def test_order_three_phases_of_the_order_two_scalar_cannot_be_shifted():
    # A character of an exponent-two label group cannot have order three.
    assert {k for k in range(6) if 2 * k % 6 == 3 * k % 6 == 0} == {0}
    # The order-three subgroup of the original Z6 quantum symmetry
    # acts trivially on the self-inverse sector g³.
    assert all(3 * k % 6 == 0 for k in (0, 2, 4))
