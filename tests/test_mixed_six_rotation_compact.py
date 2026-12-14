"""Small exact compact block with a half-integral mixed two-form."""

from sympy import Matrix, Rational, diag, eye, zeros

from strings4d.mixed_six_cover import winding_obstruction_order
from strings4d.mixed_six_cusp import root_components, root_rows
from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_modular import discriminant_factors
from strings4d.mixed_six_modules import fixed_lattice, kernel_rows
from strings4d.mixed_six_rotation import (
    chiral_shifts,
    commuting_lift_phases,
    rotation_candidates,
)
from strings4d.mixed_six_rotation_compact import (
    compact_cusp_split,
    compact_geometric_frame,
    half_turn_geometric_labels,
    twisted_compact_data,
)
from strings4d.mixed_six_rotation_cusp import joint_rank_four_cusp, reduced_cusp_frame
from strings4d.mixed_six_rotation_level import fixed_character
from strings4d.z6ii_chirality import _reduced, model
from test_mixed_six_rotation import CERTIFICATES


def test_compact_cusp_has_only_one_half_turn_ground_state_per_fixed_momentum():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    positive = m.coords * diag(m.form[:24, :24], -m.form[24:, 24:]) * m.coords.T
    fixedg = fixed_lattice(g)
    certs = list(rotation_candidates(m, CERTIFICATES))
    for j, t in enumerate(certs):
        mom, _ = joint_rank_four_cusp(gram, positive, g, t)
        mom, q, _ = reduced_cusp_frame(gram, positive, mom)
        phases = [
            commuting_lift_phases(gram, g, t, h)
            for h in chiral_shifts(m).values()
            if all(x.is_integer for x in (h * t - h) * gram * fixedg.T)
        ]
        assert len(phases) == 2
        for b in (1, 2):
            c = g * t**b
            k, y = compact_cusp_split(gram, positive, mom, q, c)
            assert abs(Matrix.vstack(k, y).det()) == 1
            assert k * gram * y.T == zeros(8, 20)
            h, a, r = k * gram * k.T, restriction(k, c), restriction(y, c)
            lk = mom * k.T * (k * k.T).inv()
            assert lk * k == mom and all(x.is_integer for x in lk)
            u, w, bb, theta = compact_geometric_frame(h, a, lk)
            assert w * h * w.T == zeros(4) and w * h * lk.T == eye(4)
            assert w * a == theta * w
            assert winding_obstruction_order(h, a, lk, u, zeros(1, 8)) == 2
            assert (2 * bb).det() % 2 == 1
            cross, labels = half_turn_geometric_labels(theta, bb)
            assert (2 * cross).det() % 2 == 1
            assert set(labels.values()) == {
                (0, 0),
                (0, Rational(1, 2)),
                (Rational(1, 2), 0),
                (Rational(1, 2), Rational(1, 2)),
            }
            assert labels[(0, 0)] == (0, 0)
            if j == 0:
                assert theta == diag(Matrix([[0, 1], [-1, -1]]), Matrix([[0, 1], [-1, 1]]))
            assert [(eye(4) - theta**n).rank() for n in (1, 2, 3)] == [4, 4, 2]
            compact = [twisted_compact_data(h, a**n) for n in (1, 2, 3)]
            residual = [twisted_compact_data(y * gram * y.T, r**n) for n in (1, 2, 3)]
            assert [v[2] for v in compact] == [3, 9, 1]
            assert [v[2] for v in residual] == [1, 3, 2]
            z = kernel_rows(r**2 - r + eye(20))
            change, hz = _reduced(z * (y * gram * y.T) * z.T)
            rz = restriction(change * z, r)
            roots = root_rows(hz)
            assert root_components(hz, roots) == ((24, 4),)
            assert hz.det() == 48 and discriminant_factors(hz) == (2, 2, 2, 6)
            assert hz[4:, 4:] == Matrix([[4, -2], [-2, 4]]) and hz[:4, 4:] == zeros(4, 2)
            assert rz[:4, 4:] == zeros(4, 2)
            assert rz[:4, :4] ** 2 - rz[:4, :4] + eye(4) == zeros(4)
            f, h3, _ = compact[2]
            assert f.rows == 4 and h3.det() == 16
            assert discriminant_factors(h3) == (2, 2, 2, 2)
            for pg, pt in phases:
                assert fixed_character(f * k, g, t, 3, 0, pg, pt) == zeros(1, 4)
