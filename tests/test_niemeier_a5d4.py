"""Finite shell, gluing and projected spectrum checks for N(A5^4 D4)."""

from collections import Counter
from math import inf

import numpy as np
import pytest
import sympy as sp

from strings4d.leech_plane import nsv_degeneracy
from strings4d.niemeier_a5d4 import (
    A5_BASIS,
    COLOUR_CYCLES,
    DIAGONAL_CYCLES,
    LEFT_FORM,
    GluedA5D4,
    block_action,
    colour_example_shift,
    colour_primitive_shell,
    d4_plane,
    d4_plane_census,
    diagonal_example_shift,
    diagonal_plane,
    frame_profiles,
    glue_code,
    glue_minimum,
    niemeier_basis,
    pure_left_roots,
)
from strings4d.niemeier_a5d4_chiral_radii import (
    both_colours_cartan,
    chiral_four_radius_cartan,
    joint_fi_singlet_momentum,
)
from strings4d.niemeier_a5d4_colour_cusp import (
    _a5_cartan,
    five_radius_cartan,
    five_radius_fi_singlet,
    restricted_colour_matter,
    surviving_cartan,
    surviving_cartan_map,
)
from strings4d.niemeier_a5d4_colour_six import chiral_six_radius_cartan, colour_six_radius_cartan
from strings4d.niemeier_a5d4_spectrum import (
    colour_model,
    colour_spectrum,
    gauge_labels,
    simple_gauge_roots,
)
from strings4d.niemeier_a5d4_vacuum import (
    VEV_H_MOMENTA,
    VEV_NUMERATORS,
    VEV_TWISTS,
    f_term_candidates,
    vacuum_charges,
)
from strings4d.niemeier_e6 import cyclotomic_profile
from strings4d.z6ii_chirality import g_sector_charges, invariant_basis
from strings4d.z6ii_flat import left_handed_with_r
from strings4d.z6ii_spectrum import left_handed


def test_glue_and_all_internal_cycle_profiles():
    assert Counter(map(glue_minimum, glue_code())) == {0: 1, 4: 46, 6: 25}
    basis = niemeier_basis()
    gram = basis * LEFT_FORM * basis.T
    assert all(x.is_integer for x in gram) and all(gram[i, i] % 2 == 0 for i in range(24))
    assert gram.det() == 1

    profiles = frame_profiles()
    assert len(profiles) == 13
    inverse = basis.inv()
    for a5, d4 in profiles:
        action = block_action(a5, d4)
        assert cyclotomic_profile(action) == {1: 8, 2: 4, 3: 4, 6: 2}
        assert all(x.is_integer for x in basis * action * inverse)
        assert action * LEFT_FORM * action.T == LEFT_FORM


def test_standard_diagonal_plane_and_the_nonstandard_colour_lift():
    standard = GluedA5D4(
        diagonal_plane(), block_action(DIAGONAL_CYCLES, ((1, -1),) * 2 + ((1, 1),) * 2)
    )
    ordinary_colour = GluedA5D4(d4_plane(), block_action(COLOUR_CYCLES))
    repaired, _ = colour_model()
    for model in (standard, ordinary_colour, repaired):
        assert model.gk == sp.Matrix([[4, -2], [-2, 4]])
        assert model.gram.det() == 1
        assert all(model.gram[i, i] % 2 == 0 for i in range(28))
        assert all(x.is_integer for x in model.action_in_basis())
    assert standard.g_cubed_even()
    assert not ordinary_colour.g_cubed_even()
    assert repaired.g_cubed_even()
    assert all(standard.spin_quantised(k) and repaired.spin_quantised(k) for k in (1, 2, 3))
    assert [nsv_degeneracy(standard, k) for k in (1, 2, 3)] == [36, 9, 16]
    assert len(g_sector_charges(standard)) == 10  # plus two 1/6 oscillator ascents per fibre

    for plane, shift, mass in (
        (diagonal_plane(), diagonal_example_shift(), sp.Rational(5, 3)),
        (d4_plane(), colour_example_shift(), 2),
    ):
        assert (shift * LEFT_FORM * plane.T).is_zero_matrix
        assert all(x.is_integer for x in 6 * shift * niemeier_basis().inv())
        assert (shift * LEFT_FORM * shift.T)[0] == mass


def test_d4_plane_has_a_universal_gap_to_any_fundamental_colour_weight():
    counts = d4_plane_census()
    assert len(counts) == 6
    total = sum(counts.values(), Counter())
    assert total == {(288, 336): 342, (288, inf): 45}
    shell = colour_primitive_shell()
    assert len(shell) == 64
    assert all(norm == 288 and p[12] == p[15] == p[17] and p[18] == p[21] == p[23]
               for p, norm in shell)


@pytest.fixture(scope="module")
def spectrum():
    model, phase = colour_model()
    return model, colour_spectrum(model, phase)


def test_colour_is_chiral_under_full_charges_and_has_universal_anomalies(spectrum):
    model, sectors = spectrum
    basis, gram = invariant_basis(model, 1)
    left = gram.inv() * basis[:, :24]
    phase = colour_example_shift()
    plane = sp.Matrix.vstack(model.ku, model.kw)
    roots = [sp.Matrix([p]) for p, _ in pure_left_roots(plane)]
    surviving = [p for p in roots if (p * LEFT_FORM * phase.T)[0].is_integer]
    assert len(surviving) == 14
    assert all(p in surviving for p in simple_gauge_roots())

    def has_colour(q):
        first, second, _ = gauge_labels(sp.Matrix([q]) * left)
        return any(first + second)

    fields = [left_handed({k: sectors[k]}) for k in range(4)]
    assert [sum(f.values()) for f in fields] == [84, 64, 48, 32]
    assert [sum(n for q, n in f.items() if has_colour(q)) for f in fields] == [36, 0, 12, 0]
    matter = left_handed(sectors)
    net = {q: n - matter[tuple(-x for x in q)] for q, n in matter.items()}
    assert sum(n for q, n in net.items() if n > 0 and has_colour(q)) == 24

    # Compare every coefficient of the anomaly tensor after clearing denominators.
    raw = sp.Matrix([list(q) for q in matter])
    scale = int(sp.ilcm(*(x.q for x in raw)))
    q = np.array((scale * raw).tolist(), dtype=np.int64)
    g = np.array(gram.tolist(), dtype=np.int64)
    numbers = np.array(list(matter.values()), dtype=np.int64)
    max_charge = int(np.max(abs(q)))
    bound = sum(map(int, numbers))
    assert 12 * bound * max_charge**3 < 2**63
    assert 3 * scale**2 * bound * max_charge * int(np.max(abs(g))) < 2**63
    trace = numbers @ q
    cubic = np.einsum("a,ai,aj,ak->ijk", numbers, q, q, q, optimize=True)
    universal = np.einsum("i,jk->ijk", trace, g)
    assert np.any(trace)
    assert np.array_equal(
        12 * cubic, scale**2 * (universal + universal.transpose(1, 0, 2)
                                + universal.transpose(1, 2, 0))
    )


def unpaired(counts):
    return Counter(
        {q: n - counts[tuple(-x for x in q)] for q, n in counts.items()
         if n > counts[tuple(-x for x in q)]}
    )


def test_colour_cusp_fi_and_chiral_index(spectrum):
    model, sectors = spectrum
    cartan = surviving_cartan()
    assert cartan.rank() == 8
    assert (cartan.row(3) * LEFT_FORM * cartan.row(3).T)[0] == 2

    matter = restricted_colour_matter(model, sectors)
    vev = tuple((vacuum_charges(model) * surviving_cartan_map(model)).row(0))
    trace = tuple(sum(n * q[j] for q, n in matter.items()) for j in range(8))
    assert trace == (0, 0, 0, 16, 0, 0, 0, 0)
    assert all(t + 8*v == 0 for t, v in zip(trace, vev, strict=True))
    assert max(abs(q[3]) for q in matter) == 2

    net = unpaired(matter)
    assert sum(net.values()) == 85
    assert sum(n for q, n in net.items() if q[2] == 1) == 4
    assert sum(n for q, n in net.items() if q[6] == 1) == 2
    invariant = Counter()
    for q, n in matter.items():
        invariant[q[:3] + q[4:]] += n
    assert not unpaired(invariant)


@pytest.mark.parametrize("kept", (0, 1))
@pytest.mark.parametrize(
    ("cartan_basis", "rank", "unpaired_count"),
    ((five_radius_cartan, 10, 97), (colour_six_radius_cartan, 8, 89)),
)
def test_large_radius_fi_singlet_removes_the_protected_colour_index(
    spectrum, kept, cartan_basis, rank, unpaired_count,
):
    model, sectors = spectrum
    fields = left_handed_with_r(sectors)
    basis, _ = invariant_basis(model, 1)
    cartan = cartan_basis(kept)
    assert cartan.rank() == rank
    matter = restricted_colour_matter(model, sectors, cartan)
    singlet = five_radius_fi_singlet(kept)
    full_charge = tuple(singlet * LEFT_FORM * basis[:, :24].T)
    assert fields[full_charge, 0, (0, 1, 0)] == 1
    assert (singlet * LEFT_FORM * singlet.T)[0] == 2
    assert gauge_labels(singlet) == ((0, 0), (0, 0), 0)

    q_vev = singlet * LEFT_FORM * cartan.T
    trace = sum((n * sp.Matrix([q]) for q, n in matter.items()), sp.zeros(1, cartan.rows))
    assert trace == sp.Matrix([[-8, 16, -8] + [0] * (rank - 3)])
    assert trace + 8 * q_vev == sp.zeros(1, cartan.rows)
    assert max(abs((sp.Matrix([q]) * cartan.T.gauss_jordan_solve(singlet.T)[0])[0])
               for q in matter) == 2

    simple = sp.Matrix.vstack(*simple_gauge_roots()[2 * kept:2 * kept + 2])
    colour_coords = cartan.T.gauss_jordan_solve(simple.T)[0]
    net = unpaired(matter)
    assert sum(net.values()) == unpaired_count
    assert sum(n for q, n in net.items() if any(sp.Matrix([q]) * colour_coords)) == 12

    preserving = sp.Matrix.hstack(*trace.nullspace())
    neutral = Counter()
    for q, n in matter.items():
        neutral[tuple(sp.Matrix([q]) * preserving)] += n
    assert not unpaired(neutral)


@pytest.mark.parametrize(
    ("cartan_basis", "rank", "index"),
    ((chiral_four_radius_cartan, 17, (103, 12)), (both_colours_cartan, 12, (0, 0))),
)
def test_three_singlet_vacuum_along_two_colour_paths(spectrum, cartan_basis, rank, index):
    model, sectors = spectrum
    fields = left_handed_with_r(sectors)
    cartan = cartan_basis()
    assert cartan.rank() == rank
    charge_map = surviving_cartan_map(model, cartan)
    vevs = vacuum_charges(model)
    assert all(
        fields[tuple(q), t, h] > 0
        for q, t, h in zip(vevs.tolist(), VEV_TWISTS, VEV_H_MOMENTA, strict=True)
    )

    # In the order-three sector all pairs (i, i+3) have equal momenta.
    # The corresponding norm-two currents of g² have zero modes which
    # annihilate the norm-two fields and hence any Fourier rotation of them.
    for offset in (0, 5):
        on_six_cycle = sp.Matrix(VEV_NUMERATORS)[1:, offset:offset + 5] * A5_BASIS
        assert on_six_cycle[:, :3] == on_six_cycle[:, 3:]

    vevs *= charge_map
    assert vevs.rank() == 3
    matter = restricted_colour_matter(model, sectors, cartan)
    trace = sum((n * sp.Matrix([q]) for q, n in matter.items()), sp.zeros(1, cartan.rows))
    assert trace + sp.Matrix([[12, 12, 12]]) * vevs == sp.zeros(1, cartan.rows)

    persistent_fields = Counter()
    for (q, twist, h), n in fields.items():
        persistent_fields[tuple(sp.Matrix([q]) * charge_map), twist, h] += n
    candidates = f_term_candidates(vevs, persistent_fields)
    assert [(t, powers, h) for _, t, powers, h in candidates] == [(2, (0, 1, 1), (1, 2, 0))]

    unbroken = sp.Matrix.hstack(*vevs.nullspace())
    colours = sp.Matrix.vstack(*simple_gauge_roots()[:4])
    colour_coords = (unbroken.T * cartan).T.gauss_jordan_solve(colours.T)[0]
    collected = Counter()
    for q, n in matter.items():
        collected[tuple(sp.Matrix([q]) * unbroken)] += n
    net = unpaired(collected)
    coloured = {q: n for q, n in net.items() if any(sp.Matrix([q]) * colour_coords)}
    assert (sum(net.values()), sum(coloured.values())) == index
    assert all(not any((sp.Matrix([q]) * colour_coords)[:, 2:]) for q in coloured)


def test_five_radius_two_colour_index_depends_on_actual_fi_support(spectrum):
    model, sectors = spectrum
    cartan = both_colours_cartan()
    matter = restricted_colour_matter(model, sectors, cartan)
    roots = sp.Matrix.vstack(*simple_gauge_roots()[:4])
    trace = sum((n * sp.Matrix([q]) for q, n in matter.items()), sp.zeros(1, cartan.rows))
    copies = sp.Matrix.vstack(*(five_radius_fi_singlet(i) for i in (0, 1)))
    singlet_charges = copies * LEFT_FORM * cartan.T
    assert copies * LEFT_FORM * copies.T == 2 * sp.eye(2)
    assert trace + sp.Matrix([[8, 8]]) * singlet_charges == sp.zeros(1, cartan.rows)

    for constraint, expected in ((trace, (64, 24)), (singlet_charges, (0, 0))):
        unbroken = sp.Matrix.hstack(*constraint.nullspace())
        colour_coords = (unbroken.T * cartan).T.gauss_jordan_solve(roots.T)[0]
        reduced = Counter()
        for q, n in matter.items():
            reduced[tuple(sp.Matrix([q]) * unbroken)] += n
        net = unpaired(reduced)
        coloured = sum(n for q, n in net.items() if any(sp.Matrix([q]) * colour_coords))
        assert (sum(net.values()), coloured) == expected


def test_order_three_singlet_cancels_fi_and_preserves_both_colour_indices(spectrum):
    model, sectors = spectrum
    fields = left_handed_with_r(sectors)
    basis, _ = invariant_basis(model, 1)
    cartan = both_colours_cartan()
    root = joint_fi_singlet_momentum()
    charge = root * LEFT_FORM * cartan.T
    assert (root * LEFT_FORM * root.T)[0] == sp.Rational(4, 9)

    p = sp.Matrix([[
        -2, -3, -3, -2, 0, -1, -1, 0, -1, -1, 0, -1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0,
    ]]) / 3
    alpha = _a5_cartan(0, (1, 0, 0, -1, 0, 0))
    beta = _a5_cartan(0, (0, 1, 0, 0, -1, 0))
    assert p * LEFT_FORM * sp.Matrix.vstack(alpha, beta).T == sp.Matrix([[-1, -1]])
    assert (alpha * LEFT_FORM * beta.T).is_zero_matrix
    assert (p[:, 5:10] * A5_BASIS)[:, :3] == (p[:, 5:10] * A5_BASIS)[:, 3:]

    # The two diagonal weights survive the g projection. The intermediate
    # weights belong to the same g² module with opposite temporal phase.
    h = (sp.Rational(1, 3), sp.Rational(2, 3), 0)
    for row, count in ((p, 1), (p + alpha, 0), (p + beta, 0), (p + alpha + beta, 1)):
        full = tuple(row * LEFT_FORM * basis[:, :24].T)
        assert fields[full, 2, h] == count
        assert (row * LEFT_FORM * row.T)[0] == 2
        assert row * LEFT_FORM * cartan.T == charge

    flip = sp.Matrix([[0, 1], [1, 0]])
    sign_current = sp.kronecker_product(flip, sp.eye(2)) + sp.kronecker_product(sp.eye(2), flip)
    assert (sign_current * sp.Matrix([1, 0, 0, -1])).is_zero_matrix

    charge_map = surviving_cartan_map(model, cartan)
    matter = restricted_colour_matter(model, sectors, cartan)
    colours = sp.Matrix.vstack(*simple_gauge_roots()[:4])
    colour_coords = cartan.T.gauss_jordan_solve(colours.T)[0]
    scalar_charges = {tuple(sp.Matrix([q]) * charge_map) for q, _, _ in fields}
    zero_colour_weights = sp.Matrix([
        q for q in scalar_charges if any(q) and not any(sp.Matrix([q]) * colour_coords)
    ])
    assert zero_colour_weights.shape == (72, 12)
    assert zero_colour_weights.rank() == 8
    trace = sum((n * sp.Matrix([q]) for q, n in matter.items()), sp.zeros(1, cartan.rows))
    assert trace + 24 * charge == sp.zeros(1, cartan.rows)
    # At least three powers would already force squared norm >= 4.
    # No field has the opposite double charge needed for two powers.
    assert tuple(-2 * charge) not in scalar_charges

    unbroken = sp.Matrix.hstack(*charge.nullspace())
    coords = (unbroken.T * cartan).T.gauss_jordan_solve(colours.T)[0]
    restricted = Counter()
    for q, n in matter.items():
        restricted[tuple(sp.Matrix([q]) * unbroken)] += n
    net = unpaired(restricted)
    assert sum(net.values()) == 64
    for offset in (0, 2):
        generators = coords[:, offset:offset + 2]
        assert sum(n for q, n in net.items() if any(sp.Matrix([q]) * generators)) == 12


@pytest.mark.parametrize("kept", (0, 1))
def test_six_radius_joint_fi_preserves_a_chiral_colour_and_doublets(spectrum, kept):
    model, sectors = spectrum
    cartan = chiral_six_radius_cartan(kept)
    assert cartan.rank() == 10
    momentum = joint_fi_singlet_momentum()
    active_pair = _a5_cartan(15 - 5 * kept, (0, 0, 0, 1, -1, 0))
    d4_pair = sp.eye(24).row(21)
    pairs = sp.Matrix.vstack(active_pair, d4_pair)
    assert (momentum * LEFT_FORM * pairs.T).is_zero_matrix
    assert (cartan * LEFT_FORM * pairs.T).is_zero_matrix
    assert (momentum * LEFT_FORM * momentum.T)[0] == sp.Rational(4, 9)

    charge_map = surviving_cartan_map(model, cartan)
    charge = momentum * LEFT_FORM * cartan.T
    matter = restricted_colour_matter(model, sectors, cartan)
    trace = sum((n * sp.Matrix([q]) for q, n in matter.items()), sp.zeros(1, cartan.rows))
    assert trace + 24 * charge == sp.zeros(1, cartan.rows)
    scalar_charges = {
        tuple(sp.Matrix([q]) * charge_map) for q, _, _ in left_handed_with_r(sectors)
    }
    assert tuple(-2 * charge) not in scalar_charges
    assert sum(unpaired(matter).values()) == 94

    preserving = sp.Matrix.hstack(*charge.nullspace())
    colour = sp.Matrix.vstack(*simple_gauge_roots()[2 * kept:2 * kept + 2])
    doublet = _a5_cartan(15 - 5 * kept, (1, 0, 0, 0, 0, -1))
    coords = (preserving.T * cartan).T.gauss_jordan_solve(colour.T.row_join(doublet.T))[0]
    restricted = Counter()
    for q, n in matter.items():
        restricted[tuple(sp.Matrix([q]) * preserving)] += n
    net = unpaired(restricted)
    labels = Counter()
    for q, n in net.items():
        a, b, j = tuple(sp.Matrix([q]) * coords)
        labels[bool(a or b), abs(j)] += n
    assert labels == {(False, 0): 36, (True, 0): 12, (False, 1): 8}
