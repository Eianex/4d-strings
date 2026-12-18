"""Tests for notes/front-b-12.md (R1310-R1316). All fast (about 30 s in total, one CPU)."""
import sympy as sp

from strings4d import front_b12 as f


def test_r1310_fixed_point_translation_commutes_with_theta():
    """delta_w = (0; w), w in A2* \\ A2, satisfies (1 - theta) delta_w in Gamma (so T_w commutes
    with every lift of theta and with the shift), 3 delta_w in Gamma and delta_w not in Gamma: an
    order-3 symmetry. Its own twisted sector has spin delta^2/2 = -1/3, so 3 delta^2/2 is an integer
    (no anomaly of T_w alone)."""
    for det in (f.CHIRAL, f.NON_CHIRAL):
        m = f.leech_model(det)
        d = f.delta_w()
        assert f.is_theta_commuting_translation(m, d)
        assert f.in_gamma(m, 3 * d) and not f.in_gamma(m, d)
        spin = (d * m.form * d.T)[0] / 2
        assert spin == sp.Rational(-1, 3) and (3 * spin).is_integer


def test_r1311_heisenberg_commutator_reproduces_the_degeneracies():
    """The commutator c_k(q, q') = -<(1 - theta^k)^{-1} q, q'> is antisymmetric mod 1 and
    |Gamma_k / rad c_k| = D_k^2: 9, 9, 4 in the chiral class (D = 3, 3, 2) and 1, 1, 4 in the
    non-chiral class (D_1 = 1). The k = 3 value (4, not 1) checks the normalisation of c."""
    expect = {f.CHIRAL: (9, 9, 4), f.NON_CHIRAL: (1, 1, 4)}
    for det, orders in expect.items():
        for k, order in zip((1, 2, 3), orders, strict=True):
            c = f.heisenberg_pairing(det, k)
            assert f.is_antisymmetric_mod1(c)
            assert f.quotient_by_radical(c) == order


def test_r1311_lift_phases_are_not_needed():
    """In the 1/6 and 1/3 sectors theta acts trivially on A_k and the theta-commuting translations
    generate all of A_k (index 1). So every symmetry of the ground states commutes with theta up to
    a scalar and the projection keeps whole Heisenberg multiplets: no lift phase enters. In the 1/2
    sector neither holds (theta acts on (Z2)^2, translations give nothing)."""
    for k in (1, 2):
        assert f.theta_trivial_on_ground_group(f.CHIRAL, k)
        assert f.translation_image_index(f.CHIRAL, k) == 1
    assert not f.theta_trivial_on_ground_group(f.CHIRAL, 3)
    assert f.translation_image_index(f.CHIRAL, 3) == 4


def test_r1312_family_z3_is_free_exactly_when_the_third_plane_survives():
    """T_w has zero trace on the whole theta^k sector iff <delta_w, Gamma_k> is not integral,
    iff the A2 image of Gamma_k is Z3 (the three 1/3-plane fixed points survive the glue).
    Chiral class: free on k = 1, 2 (hence 4, 5), not on k = 3. Non-chiral class: never."""
    d = f.delta_w()
    for k, free in ((1, True), (2, True), (3, False)):
        assert f.translation_free(f.CHIRAL, d, k) is free
    for k in (1, 2):
        assert f.a2_component_of_moving_lattice(f.CHIRAL, k) == 3
        assert f.a2_component_of_moving_lattice(f.NON_CHIRAL, k) == 1
        assert not f.translation_free(f.NON_CHIRAL, d, k)


def test_r1312_geometric_picture_is_the_same_cyclic_permutation():
    """Symmetric A2 torus (the E torus of K3 x T2): translation by w permutes the three fixed points
    of R and R^2 cyclically and has no fixed point; R^3 = 1 fixes the plane."""
    assert f.geometric_fixed_point_permutation(1) == (1, 2, 0)
    assert f.geometric_fixed_point_permutation(2) == (1, 2, 0)
    assert f.geometric_fixed_point_permutation(3) is None


def test_r1313_yukawa_channels_with_right_mover_rules():
    """Chiral Leech model: (i) H-momentum allows the superpotential types (1,1,4) and (1,2,3) and
    forbids (2,2,2); (ii) left charge conservation leaves 48 ordered (24 unordered) family pairs
    coupling to a 2/3-sector Higgs, all at <p1, p2> = -1/6 (Hamming distance 3 in the (3,3,3)
    pattern), through 6 Higgs charges with 4 pairs each; 24 of the 27 family charges take part;
    (iii) the 1/3 sector has 12 massless momenta, none theta-fixed (vector-like: both chiralities
    of every Higgs exist, so the holomorphic one is there)."""
    h = f.h_momentum_channels()
    assert h[(1, 1, 4)] == [((1, 1), 4), ((1, 4), 1)]
    assert ((1, 2), 3) in h[(1, 2, 3)] and h[(2, 2, 2)] == []
    s2 = f.sector_states(2)
    assert len(s2) == 12 and not any(fx for _, _, fx in s2)
    assert {nn for _, nn, _ in s2} == {sp.Rational(2, 3)}
    pairs = f.family_family_channels()
    assert len(pairs) == 48
    from strings4d import z6ii_chirality as zc
    gi = zc.invariant_basis(f.leech_model(), 1)[1].inv()
    ips = {(sp.Matrix([p]) * gi * sp.Matrix([q]).T)[0] for p, q in pairs}
    assert ips == {sp.Rational(-1, 6)}
    by_higgs = {}
    for p, q in pairs:
        by_higgs.setdefault(f._add(p, q), set()).add(frozenset((p, q)))
    assert len(by_higgs) == 6 and all(len(v) == 4 for v in by_higgs.values())
    assert len({p for pr in pairs for p in pr}) == 24
    assert f.one_two_three_channels() == {"orbit": 36, "fixed": 6}


def test_r1314_heisenberg_invariants_and_textures():
    """Invariants of H(3): three triplets with central characters adding to 0 mod 3 give 3
    couplings (Delta(27): (1,1,4) and (2,2,2) type); triplet x antitriplet x singlet gives 1; a
    mismatch gives 0. Localised Higgs vev: M = permutation x diag(y0, y1, y2), one mass per
    invariant. T_w-invariant vev: M is circulant, masses |y0 + y1 w^j + y2 w^2j|; rank one iff
    y0 = y1 = y2 (democratic)."""
    assert f.heisenberg_invariants((1, 1, 1)) == 3
    assert f.heisenberg_invariants((2, 2, 2)) == 3
    assert f.heisenberg_invariants((1, 2, 0)) == 1
    assert f.heisenberg_invariants((1, 1, 0)) == 0
    y = sp.symbols("y0:3")
    loc = f.localized_higgs_mass_matrix(y)
    assert [loc[0, 0], loc[1, 2], loc[2, 1]] == list(y)
    assert sum(1 for x in loc if x != 0) == 3
    circ = f.symmetric_higgs_mass_matrix(y)
    assert circ.subs({y[0]: 1, y[1]: 1, y[2]: 1}).rank() == 1
    assert circ.subs({y[0]: 1, y[1]: 0, y[2]: 0}).rank() == 3
    p = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    assert p * circ * p.T == circ                      # T_w covariance
