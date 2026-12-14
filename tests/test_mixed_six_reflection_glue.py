"""A reflection cannot even extend to the fixed lattice of g²."""

from sympy import eye

from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_cyclotomic_glue import cyclotomic_lattices
from strings4d.mixed_six_massless_locus import shared_odd_configuration
from strings4d.mixed_six_reflection_glue import (
    fixed_triangles,
    generated_group,
    over_two,
    triangle_permutation,
    wall_actions_on_fixed_disc,
)
from strings4d.mixed_six_reflectors import (
    discriminant_p_rows,
    embedded_wall_normals,
    reflection_matrix,
)
from strings4d.mixed_six_translations import rank_mod_three
from strings4d.z6ii_chirality import model


def test_order_two_gluing_rules_out_every_wall_reflection():
    m = model(1728)
    blocks = cyclotomic_lattices(m.action_in_basis())
    fixed = fixed_triangles(blocks[1], m.gram)
    refs = wall_actions_on_fixed_disc(m, fixed, blocks[2])
    unit = over_two(eye(6))
    fixed_disc = discriminant_p_rows(fixed * m.gram * fixed.T, 3)
    assert fixed_disc.rows == 3
    l3 = blocks[3]
    disc3 = discriminant_p_rows(l3 * m.gram * l3.T, 3)
    assert disc3.rows == 3
    assert rank_mod_three(disc3 * (restriction(l3, m.action_in_basis()) - eye(l3.rows))) == 0
    for r in refs:
        assert r**2 == unit
        assert (r - unit).rank() == 1
        assert triangle_permutation(r) is None

    group = generated_group(refs)
    # This is the full A2 × A2 Weyl group, not a proper quotient:
    # already its action on the order-two discriminant has order 36.
    assert len(group) == 36
    surviving = [r for r in group.values() if triangle_permutation(r) is not None]
    assert len(surviving) == 3
    assert {triangle_permutation(r) for r in surviving} == {(0, 1, 2), (1, 2, 0), (2, 0, 1)}
    _, parts = shared_odd_configuration()
    for r in surviving:
        assert r**3 == unit
        if r == unit:
            continue
        perm = tuple(refs.index(r.inv() * ref * r) for ref in refs)
        for part in parts:
            assert {perm[i] for i in part} == set(part)
            assert all(perm[i] != i for i in part)


def test_surviving_rotation_needs_no_compensator_on_the_six_block_at_three():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    blocks = cyclotomic_lattices(g)
    a = eye(g.rows)
    normals = embedded_wall_normals(m)
    for i in (0, 1, 2, 4):
        a *= reflection_matrix(normals[i, :], gram)
    assert a**3 == eye(g.rows)
    odd = blocks[2]
    action2 = restriction(odd, a)
    disc2 = discriminant_p_rows(odd * gram * odd.T, 3)
    assert rank_mod_three(disc2 * (action2 - eye(odd.rows))) == 0
    fixed = fixed_triangles(blocks[1], gram)
    refs = wall_actions_on_fixed_disc(m, fixed, odd)
    image = refs[0] * refs[1] * refs[2] * refs[4]
    assert triangle_permutation(image) in {(1, 2, 0), (2, 0, 1)}
