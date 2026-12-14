"""Copy-swapping automorphisms of N(E6^4) (S1, S2): consistency and the S2 order-3 model with
F4 -> SU(3) x SU(3)_2 and no visible anomalous U(1) (exact charges; twisted traces in float)."""

import sympy as sp

from strings4d.niemeier_e6_swap import (
    anomalous_direction,
    consistency,
    is_lattice_automorphism,
    outer_profiles,
    simple_system,
    su3_decomposition,
    su3_pairs,
    swap_element,
    swap_model,
    virtual_character,
    visible_roots,
)
from strings4d.z6ii_chirality import invariant_basis


def test_swap_elements_are_consistent_automorphisms():
    assert {2: 2, 3: 2} not in outer_profiles()      # no untouched copy is possible
    for name, nsv in (("S1", [144, 9, 64]), ("S2", [1296, 81, 64])):
        g, _, _ = swap_element(name)
        assert is_lattice_automorphism(g)
        prof, g3, spin, d2, signs = consistency(swap_model(name))
        assert prof == {1: 8, 2: 4, 3: 4, 6: 2} and g3 and all(spin) and signs
        assert d2 == nsv


def test_s2_order_three_model_f4_to_su3_su3_level_two():
    m = swap_model("S2")
    a = (0, 0, 0, 0, 2, 4)
    b1, g1 = invariant_basis(m, 1)
    simple, cart = simple_system(m, visible_roots(m, a))
    assert sorted(sorted(int(x) for x in row) for row in cart) == sorted(
        [[-3, 0, 0, 0, 0, 2], [-1, 0, 0, 0, 0, 2]] + [[-1, 0, 0, 0, 0, 2]] * 4)  # G2 + A2 + A2
    pairs = su3_pairs(cart)
    gi = g1.inv()
    norms = sorted((sp.Matrix([simple[i]]) * gi * sp.Matrix([simple[i]]).T)[0] for i, _ in pairs)
    assert norms == [1, 2]                               # one SU(3) from short F4 roots: level 2
    virt = virtual_character(m, a)
    dec = su3_decomposition(m, virt, simple, pairs)
    if norms != [(sp.Matrix([simple[i]]) * gi * sp.Matrix([simple[i]]).T)[0] for i, _ in pairs]:
        dec = {(k[1], k[0]): v for k, v in dec.items()}  # order: (level 1, level 2)
    lh = {k: v for k, v in dec.items() if v > 0}
    # net left-handed multiplets, in the labels of the module (second factor = level 2 or 1 as
    # sorted above); conjugate pairs carry the opposite sign
    assert sorted(lh.values()) == [1, 5, 9, 36]
    assert all(dec.get((tuple(reversed(x)), tuple(reversed(y))), 0) == -v
               for (x, y), v in dec.items())
    # cubic anomaly of each SU(3): A(3) = 1, A(6) = 7
    def anom(f):
        tot = 0
        for lab, v in dec.items():
            a_f = {(1, 0): 1, (0, 1): -1, (2, 0): 7, (0, 2): -7, (0, 0): 0}[lab[f]]
            other = lab[1 - f]
            dim = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (2, 0): 6, (0, 2): 6}[other]
            tot += v * a_f * dim
        return tot
    assert anom(0) == 0 and anom(1) == 0
    assert not any(anomalous_direction(m, a))            # no visible anomalous U(1)


def test_s2_order_six_puts_the_anomaly_in_the_visible_sector():
    m = swap_model("S2")
    for a in ((0, 0, 0, 3, 1, 2), (0, 1, 0, 1, 0, 0)):   # the two order-6 orbits
        assert any(anomalous_direction(m, a)[6:12])


def test_three_cycle_element_f4_level_three():
    from collections import Counter

    import numpy as np

    from strings4d.niemeier_e6 import E6_CARTAN, GluedModelE6
    from strings4d.niemeier_e6_orbits import _profile, weyl_group_e6
    from strings4d.niemeier_e6_swap import cycle_element
    from strings4d.z6ii_chirality import shift_cosets

    # an inner 2A1 element on copy 0 can never give g^3 even: x . w x odd for a simple root
    c = np.array(E6_CARTAN.tolist(), dtype=int)
    w = next(w for w in weyl_group_e6() if _profile(w) == ((1, 4), (2, 2)))
    assert any(int(np.eye(6, dtype=int)[i] @ c @ (np.eye(6, dtype=int)[i] @ w)) % 2
               for i in range(6))
    g, ku, kw = cycle_element()
    assert is_lattice_automorphism(g)
    m = GluedModelE6(ku, kw, g)
    prof, g3, spin, d2, signs = consistency(m)
    assert prof == {1: 8, 2: 4, 3: 4, 6: 2} and g3 and all(spin) and signs and d2 == [16, 1, 64]
    assert len(shift_cosets(m)) == 10                    # orders 1 and 2 only
    _, g1 = invariant_basis(m, 1)
    gi = g1.inv()
    norms = Counter((sp.Matrix([q]) * gi * sp.Matrix([q]).T)[0]
                    for q in visible_roots(m, (0,) * 6))
    # copy-0 SU(3) (norm 2) and the diagonal F4 at level 3 (long 2/3, short 1/3)
    assert norms == {2: 6, sp.Rational(2, 3): 24, sp.Rational(1, 3): 24}
