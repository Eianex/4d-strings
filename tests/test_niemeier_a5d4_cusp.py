"""The diagonal graph yields an E8 times E8 cusp with mixed integral action."""

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d.leech_plane import D4_BASIS
from strings4d.mixed_six_cover import cover_windings
from strings4d.mixed_six_modules import kernel_rows
from strings4d.niemeier_a5d4 import (
    A5_BASIS,
    LEFT_FORM,
    GluedA5D4,
    block_action,
    colour_example_shift,
    d4_plane,
    pure_left_roots,
)
from strings4d.niemeier_a5d4_chiral_radii import (
    both_colours_five_radii,
    chiral_four_radii,
    chiral_four_radius_rotation,
    chiral_four_radius_shift,
)
from strings4d.niemeier_a5d4_colour_cusp import (
    colour_five_radius_embedding,
    colour_invariant_shift,
    colour_right_embedding,
    colour_rotation,
    radius_independent_roots,
)
from strings4d.niemeier_a5d4_colour_six import (
    chiral_six_radius_embedding,
    chiral_six_radius_rotation,
    chiral_six_radius_shift,
    colour_six_radius_embedding,
    colour_six_radius_rotation,
    colour_six_radius_shift,
)
from strings4d.niemeier_a5d4_cusp import (
    cusp_extension_order,
    diagonal_right_embedding,
    gauge_root_components,
    isotropic_cusp,
    primitive_isotropic_graph,
)
from strings4d.niemeier_a5d4_cusp_wilson import winding_components
from strings4d.niemeier_a5d4_elliptic_cover import (
    cover_twisted_translations,
    primitive_slope_lattice,
    slope_label_kernel,
    winding_action,
)
from strings4d.niemeier_a5d4_shifts import diagonal_rotation


def test_diagonal_cusp_has_six_radii_but_a_nonsplit_integral_action():
    model = diagonal_rotation()
    embedding = diagonal_right_embedding()
    cusp = isotropic_cusp(model, embedding)
    assert cusp.momentum.shape == (6, 28)
    assert cusp.perpendicular.shape == (22, 28)
    assert (cusp.perpendicular * model.gram * cusp.momentum.T).is_zero_matrix
    assert (cusp.momentum * model.coords[:, 24:]).det() in (-4, 4)
    assert cusp.gauge_gram.det() == 1
    assert sorted(gauge_root_components(cusp), key=lambda x: x[1].get(6, 0)) == [
        (240, {1: 2, 3: 3}),
        (240, {1: 4, 2: 2, 6: 1}),
    ]
    assert [cusp_extension_order(cusp, k) for k in (1, 2, 3)] == [6, 3, 2]

    action = cusp.momentum_action
    identity = sp.eye(6)
    split = sp.Matrix.vstack(*map(kernel_rows, (
        action + identity,
        action**2 + action + identity,
        action**2 - action + identity,
    )))
    assert abs(split.det()) == 3
    assert [tuple(abs(x) for x in smith_normal_form(action**k - identity, domain=sp.ZZ)
                  .diagonal()) for k in (1, 2, 3)] == [
        (1, 1, 1, 1, 2, 6),
        (1, 1, 1, 3, 0, 0),
        (2, 2, 2, 2, 0, 0),
    ]


def test_repaired_colour_cusp_has_a_single_d16_component_and_uncharged_graph():
    model = colour_rotation()
    embedding = colour_right_embedding()
    repair = colour_invariant_shift()
    cusp = isotropic_cusp(model, embedding)
    assert (cusp.perpendicular * model.gram * cusp.momentum.T).is_zero_matrix
    assert abs((cusp.momentum * model.coords[:, 24:]).det()) == 8
    assert cusp.gauge_gram.det() == 1
    assert gauge_root_components(cusp) == ((480, {1: 6, 2: 2, 3: 3, 6: 1}),)
    assert [cusp_extension_order(cusp, k) for k in (1, 2, 3)] == [6, 3, 2]
    assert repair * model.element == repair
    assert (repair * LEFT_FORM * embedding.T).is_zero_matrix
    assert (repair * LEFT_FORM * repair.T)[0] == sp.Rational(1, 3)

    roots = radius_independent_roots()
    a3 = [r for r in roots if r[:, 20:].is_zero_matrix]
    a2 = [r for r in roots if r[:, :20].is_zero_matrix]
    assert len(a3) == 12 and len(a2) == 6
    assert all(r[:, :15].is_zero_matrix for r in a3)
    assert all((r[:, 15:20] * A5_BASIS)[3:5] == [0, 0] for r in a3)
    phase = colour_example_shift()
    assert sum((r * LEFT_FORM * phase.T)[0].is_integer for r in a3) == 2
    assert sum((r * LEFT_FORM * phase.T)[0].is_integer for r in a2) == 2


def test_five_radius_graphs_preserve_one_colour_block_in_the_rotating_cartan():
    model = colour_rotation()
    phase = colour_example_shift()
    repair = colour_invariant_shift()
    for kept in (0, 1):
        right, left = colour_five_radius_embedding(kept)
        gram = right * model.gn * right.T
        assert gram.rank() == 5
        assert gram == left * LEFT_FORM * left.T
        rotation = right * model.theta * model.gn * right.T * gram.inv()
        assert rotation * right == right * model.theta
        assert rotation * left == left * model.element
        assert (repair * LEFT_FORM * left.T).is_zero_matrix
        assert (left * LEFT_FORM * d4_plane().T).is_zero_matrix

        momentum = primitive_isotropic_graph(model, left, right)
        assert momentum.shape == (5, 28)
        assert (momentum * model.gram * momentum.T).is_zero_matrix

        # Two six-cycles and the unprotected A5 half-turn are the remaining
        # left sign directions if all motion vanishes in the kept block.
        keep_offset = 10 + 5 * kept
        sign = sp.eye(24)[:, keep_offset:keep_offset + 5]
        sign_basis = kernel_rows((model.element + sp.eye(24)).row_join(sign))
        assert sign_basis * LEFT_FORM * sign_basis.T == sp.diag(6, 6, 2)

        # Before the phase projection the untouched A5, the three stationary
        # coordinates in the active A5 and the D4 slice contribute all roots.
        roots = [sp.Matrix([p]) for p, _ in pure_left_roots(d4_plane())]
        roots = [r for r in roots if (r * LEFT_FORM * left.T).is_zero_matrix]
        assert len(roots) == 42
        projected = [r for r in roots if (r * LEFT_FORM * phase.T)[0].is_integer]
        assert len(projected) == 10
        assert sum(not r[:, keep_offset:keep_offset + 5].is_zero_matrix for r in projected) == 6


def test_six_radii_in_another_cartan_preserve_one_colour_and_give_e8_squared():
    phase = colour_example_shift()
    root_list = [sp.Matrix([p]) for p, _ in pure_left_roots(d4_plane())]
    for kept in (0, 1):
        model = colour_six_radius_rotation(kept)
        left = colour_six_radius_embedding(kept)
        offset = 10 + 5 * kept
        assert left[:, offset:offset + 5].is_zero_matrix
        shift = colour_six_radius_shift(kept)
        assert shift * model.element == shift
        assert (shift * LEFT_FORM * left.T).is_zero_matrix
        assert (shift * LEFT_FORM * shift.T)[0] == sp.Rational(5, 9)

        # A determinant-one transposition has eigenphases ±3 twelfths.
        original_phases = 12 * phase[:, 20:] * D4_BASIS
        rotating_means = 12 * shift[:, 20:] * D4_BASIS
        assert rotating_means + sp.Matrix([[0, 3, -3, 0]]) == original_phases
        assert shift[:, offset:offset + 5] == phase[:, offset:offset + 5]

        cusp = isotropic_cusp(model, left)
        assert abs((cusp.momentum * model.coords[:, 24:]).det()) == 8
        assert cusp.gauge_gram.det() == 1
        assert sorted(gauge_root_components(cusp), key=lambda x: x[1].get(6, 0)) == [
            (240, {1: 6, 3: 1}),
            (240, {1: 2, 2: 2, 3: 1, 6: 1}),
        ]
        assert [cusp_extension_order(cusp, k) for k in (1, 2, 3)] == [6, 3, 2]
        roots = [r for r in root_list if (r * LEFT_FORM * left.T).is_zero_matrix]
        assert len(roots) == 30
        assert all(r[:, offset:offset + 5].rank() == 1 for r in roots)
        assert sum((r * LEFT_FORM * phase.T)[0].is_integer for r in roots) == 6


def test_four_and_five_radii_have_saturated_graphs_leaving_both_colours_intact():
    cases = (
        (4, chiral_four_radius_rotation(), chiral_four_radii(), chiral_four_radius_shift()),
        (5, colour_rotation(), both_colours_five_radii(), colour_invariant_shift()),
    )
    for rank, model, (right, left), shift in cases:
        moving_gram = right * model.gn * right.T
        assert moving_gram.rank() == rank
        assert moving_gram == left * LEFT_FORM * left.T
        rotation = right * model.theta * model.gn * right.T * moving_gram.inv()
        assert rotation * right == right * model.theta
        assert rotation * left == left * model.element
        assert left[:, 10:].is_zero_matrix
        assert shift * model.element == shift
        assert (shift * LEFT_FORM * left.T).is_zero_matrix
        momentum = primitive_isotropic_graph(model, left, right)
        assert momentum.shape == (rank, 28)
        assert (momentum * model.gram * momentum.T).is_zero_matrix

    model, (_, left), shift = cases[0][1:]
    roots = [sp.Matrix([p]) for p, _ in pure_left_roots(d4_plane())]
    perpendicular = [r for r in roots if (r * LEFT_FORM * left.T).is_zero_matrix]
    assert len(perpendicular) == 72
    assert sum((r * LEFT_FORM * shift.T)[0].is_integer for r in perpendicular) == 14


def test_chiral_six_radius_paths_have_different_gauge_lattice_cusps():
    expected = (
        [(480, {1: 10, 2: 2, 3: 1, 6: 1})],
        [(240, {1: 6, 3: 1}), (240, {1: 4, 2: 2, 6: 1})],
    )
    phases = colour_example_shift()
    root_list = [sp.Matrix([p]) for p, _ in pure_left_roots(d4_plane())]
    for kept in (0, 1):
        model = chiral_six_radius_rotation(kept)
        embedding = chiral_six_radius_embedding(kept)
        shift = chiral_six_radius_shift(kept)
        assert shift * model.element == shift
        assert (shift * LEFT_FORM * shift.T)[0] == sp.Rational(7, 9)
        assert (shift * LEFT_FORM * embedding.T).is_zero_matrix
        roots = [r for r in root_list if (r * LEFT_FORM * embedding.T).is_zero_matrix]
        assert len(roots) == 42
        assert sum((r * LEFT_FORM * phases.T)[0].is_integer for r in roots) == 8
        cusp = isotropic_cusp(model, embedding)
        assert abs((cusp.momentum * model.coords[:, 24:]).det()) == 8
        assert cusp.gauge_gram.det() == 1
        assert sorted(gauge_root_components(cusp), key=lambda x: x[1].get(6, 0)) == expected[kept]
        assert [cusp_extension_order(cusp, k) for k in (1, 2, 3)] == [6, 3, 2]

    both_kept = GluedA5D4(
        d4_plane(),
        block_action(((6,), (6,), (1,) * 6, (1,) * 6), ((1, 1), (2, 1), (1, 1))),
    )
    sign_basis = kernel_rows(both_kept.element + sp.eye(24))
    assert sign_basis * LEFT_FORM * sign_basis.T == sp.diag(6, 6, 2)


def test_diagonal_elliptic_slopes_change_only_the_order_two_label_modulo_two():
    model = diagonal_rotation()
    cusp = isotropic_cusp(model, diagonal_right_embedding())
    action = winding_action(cusp)
    slope = primitive_slope_lattice(action)
    assert slope.shape == (2, 6)
    order_three = slope_label_kernel(action, slope, 2)
    order_two = slope_label_kernel(action, slope, 3)
    assert abs(order_three.det()) == 1
    assert abs(order_two.det()) == 4
    assert all(x % 2 == 0 for x in order_two)

    identity = sp.eye(action.rows)
    for first in identity.tolist():
        six = sp.Matrix([first])
        for row in slope.tolist():
            three, two = cover_twisted_translations(action, six, sp.Matrix([row]))
            assert (three * (identity + action**2 + action**4)).is_zero_matrix
            assert (two * (identity + action**3)).is_zero_matrix
            assert (six + three * action + two * action**3).is_zero_matrix


def test_diagonal_elliptic_slope_glue_distinguishes_the_opposite_winding_lifts():
    model = diagonal_rotation()
    embedding = diagonal_right_embedding()
    cusp = isotropic_cusp(model, embedding)
    action = winding_action(cusp)
    slopes = primitive_slope_lattice(action)
    gauge, momentum, pure = winding_components(model, cusp, embedding)
    assert (pure * model.gram * pure.T).is_zero_matrix
    assert pure * model.gram * cusp.momentum.T == sp.eye(6)
    assert pure * model.action_in_basis() == action * pure
    assert all(x.is_integer for x in action * gauge - gauge * cusp.gauge_action)
    assert smith_normal_form(cover_windings(gauge), domain=sp.ZZ).diagonal() == sp.Matrix([
        [1, 1, 2, 2, 2, 6],
    ])
    assert smith_normal_form(cover_windings(pure), domain=sp.ZZ).diagonal() == sp.Matrix([
        [2, 2, 4, 4, 8, 24],
    ])
    assert cover_windings(slopes * gauge) == 2 * sp.eye(2)
    assert cover_windings(slopes * pure) == 8 * sp.eye(2)

    periods = (slopes * pure * model.coords)[:, 24:]
    assert 16 * periods * model.gn * periods.T == sp.Matrix([[2, -1], [-1, 2]])

    doubled = 2 * slopes * momentum
    assert cover_windings(doubled) == 4 * sp.eye(2)
    residues = (doubled * slopes.T).applyfunc(lambda x: x % 1)
    assert residues == sp.Matrix([
        [sp.Rational(1, 2), sp.Rational(1, 4)],
        [sp.Rational(1, 4), sp.Rational(1, 2)],
    ])
    for a, b in ((0, 0), (1, 0), (0, 1), (1, 1)):
        period = sp.Matrix([[a, b]])
        assert (period * residues * period.T)[0] % 1 == sp.Rational(int(bool(a or b)), 2)
