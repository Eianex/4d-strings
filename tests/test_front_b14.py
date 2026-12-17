"""Tests for notes/front-b-14.md (R1320-R1326). All fast (one CPU)."""
import mpmath as mp
import sympy as sp

from strings4d import front_b12 as f12
from strings4d import front_b14 as b


def test_r1320_omega_block_carries_the_whole_family_heisenberg_group():
    """L_omega = Gamma ∩ ker(theta^2 + theta + 1) has rank 10, signature (8, 2) and Smith
    invariants (1^6, 2, 6, 6, 6). Its theta-commuting translations
    (1 - theta)^{-1} L_omega / L_omega (order 3^5) reach all 9 classes of
    A_1/rad = F_3^2, and every class has representatives with spin delta^2/2 = 0, 1/3, 2/3
    mod 1. All of them commute with theta and have no mixed anomaly."""
    g = b.omega_gram()
    assert g.rows == 10 and b.signature(g) == (8, 2)
    assert sp.Matrix(sp.matrices.normalforms.smith_normal_form(g, domain=sp.ZZ)).diagonal() \
        .tolist()[0] == [1, 1, 1, 1, 1, 1, 2, 6, 6, 6]
    grp = b.omega_translation_group()
    assert len(grp) == 243
    classes = b.omega_translation_classes()
    assert len(classes) == 9
    thirds = {sp.Integer(0), sp.Rational(1, 3), sp.Rational(2, 3)}
    assert all(v == thirds for v in classes.values())
    for d in grp[:30]:
        assert b.is_theta_commuting(d) and b.mixed_anomaly_free(d)
        assert f12.in_gamma(f12.leech_model(b.CHIRAL), 3 * d)


def test_r1321_offset_is_zero_and_centre_is_the_quantum_z3():
    """With X = T_w and an honest Z (omega-block, spin 0), the commutator on the theta^k ground
    states is omega^{±k} (chi_k = k chi_1, chi_1 = ±1/3; trivial for k = 3). So the centre of
    Delta(27) is the quantum Z3 of the orbifold, and in every allowed channel
    (1,1,4), (1,2,3), (2,2,2) the central characters add to 0. Labels = Z eigenvalue exponents;
    the only remaining freedom (a character a_k = n k of the orbifold group) leaves the offset
    unchanged, so charge conservation gives s = 0.
    Arbitrary per-sector normalisations would move s at will (that was the ambiguity)."""
    dx, dz = f12.delta_w(), b.z_generator()
    chi = [b.sector_commutator(dx, dz, k) for k in range(1, 6)]
    assert chi[0] in (sp.Rational(1, 3), sp.Rational(2, 3))
    assert chi == [(k * chi[0]) % 1 for k in range(1, 6)]
    assert all((chi[a - 1] + chi[c - 1] + chi[e - 1]) % 1 == 0
               for a, c, e in ((1, 1, 4), (1, 2, 3), (2, 2, 2)))
    assert all(b.quantum_relabelling_keeps_offset(s) for s in range(3))
    assert {b.relabel_offset(0, 0, a4) for a4 in range(3)} == {0, 1, 2}


def test_r1322_textures_do_not_depend_on_the_offset():
    """For any s the localized-Higgs matrix has singular values |y0|, |y1|, |y2| and the symmetric
    one is the same circulant: the mass spectrum never sees s."""
    y = (sp.Rational(7, 5), sp.Rational(-2, 3), sp.Rational(1, 4) + sp.I / 3)
    loc = [b.singular_values(f12.localized_higgs_mass_matrix(y, s)) for s in range(3)]
    assert all(mp.almosteq(a, c, 1e-12) for row in loc for a, c in zip(row, loc[0], strict=True))
    assert mp.almosteq(sorted(abs(complex(v)) for v in y)[0], loc[0][0], 1e-12)
    assert len({tuple(f12.symmetric_higgs_mass_matrix(y, s)) for s in range(3)}) == 1


def test_r1323_omega_block_moduli_are_a_complex_four_ball():
    """6A has omega with complex multiplicity 4 on the left, Z6-II with multiplicity 1 on the right
    (the 1/3 plane): the theta-invariant majorants of the omega block form U(4,1)/U(4)xU(1),
    4 complex moduli. These play the role of the E-torus area."""
    assert b.eigen_multiplicities() == {"left": 4, "right": 1}
    assert b.omega_ball_dimension() == 4


def test_r1324_no_block_reflection_of_the_omega_block():
    """No automorphism of Gamma of the form P_fix ± P_{-1} ± theta^j P_zeta6 ± theta^i P_omega acts
    with sign -1 on the omega block (12 automorphisms, all with s_omega = +1). So |y1| = |y2| is not
    forced by these maps (it is in the symmetric Z3 plane)."""
    found = b.block_sign_automorphisms()
    assert len(found) == 12
    assert all(so == 1 for _, _, (so, _) in found)


def test_r1325_z3_plane_benchmark_rank_one_only_at_cusps():
    """Benchmark y_j = Theta_{A2+jw}(tau): Theta_{A2+w} = 3 eta(3tau)^3/eta(tau) (never zero in the
    upper half plane), S exchanges the localized and symmetric spectra, and the light/heavy ratio
    is (sqrt3 - 1)/2 at tau = i, 1/2 at tau = rho, 2^(-1/3) (localized) at the Fricke point i/sqrt3,
    and about 3 e^{-2 pi t/3} at tau = i t, t large.
    T multiplies y1, y2 by e^{2 pi i/3} = e^{2 pi i q(w)}."""
    mp.mp.dps = 20
    rho = mp.exp(2j * mp.pi / 3)
    for tau in (1j, rho, 1j / mp.sqrt(3), 0.3 + 0.8j):
        y = b.benchmark_couplings(tau)
        assert mp.almosteq(y[1], 3 * b.eta(3 * tau) ** 3 / b.eta(tau), 1e-12)
        assert mp.almosteq(y[1], y[2], 1e-12)
        ys = b.benchmark_couplings(-1 / tau)
        assert mp.almosteq(b.light_over_heavy(b.symmetric_masses(y)),
                           b.light_over_heavy(b.localized_masses(ys)), 1e-10)
    t0 = 0.2 + 0.9j
    assert mp.almosteq(b.benchmark_couplings(t0 + 1)[1],
                       mp.exp(2j * mp.pi / 3) * b.benchmark_couplings(t0)[1], 1e-12)
    r = lambda tau: b.light_over_heavy(b.localized_masses(b.benchmark_couplings(tau)))  # noqa: E731
    assert mp.almosteq(r(1j), (mp.sqrt(3) - 1) / 2, 1e-10)
    assert mp.almosteq(r(rho), mp.mpf(1) / 2, 1e-10)
    assert mp.almosteq(r(1j / mp.sqrt(3)), mp.mpf(2) ** (-mp.mpf(1) / 3), 1e-10)
    assert mp.almosteq(r(4j) / (3 * mp.exp(-2 * mp.pi * 4 / 3)), 1, 1e-3)
