"""R280-R284: independent verification of the P2 unification claims R225, R230, R231, R241
(opus-5.5-high, 2026-12-16). Note: notes/verify-unif.md. Module: strings4d.verify_unif (own
two-loop RGEs and own root-system code; gauge_running and string_thresholds are not used except
for the cross-check of the sector sum rule)."""

from fractions import Fraction

import numpy as np
import pytest

import strings4d.verify_unif as V


def test_textbook_coefficients():
    """R280: the general SUSY formula reproduces the textbook MSSM b and b_ij
    (Martin-Vaughn hep-ph/9311340) and the Q + Qbar pair adds (1/5, 3, 2)."""
    b, bb = V.susy_coefficients(V.mssm_chirals())
    assert b == [Fraction(33, 5), 1, -3]
    assert bb == [[Fraction(199, 25), Fraction(27, 5), Fraction(88, 5)],
                  [Fraction(9, 5), 25, 24], [Fraction(11, 5), 9, 14]]
    bq, _ = V.susy_coefficients(V.mssm_chirals() + V.Q_PAIR)
    assert [x - y for x, y in zip(bq, b, strict=True)] == [Fraction(1, 5), 3, 2]


def test_mssm_string_mismatch_reproduced():
    """R280: with M_string = g 5.27e17 GeV and alpha_em fixed, the MSSM predicts
    (sin^2, alpha_s) = (0.2155, 0.210) at one loop and (0.2177, 0.235) at two loops
    (M_SUSY = 1 TeV), as R225 says."""
    s1, a1, _, m1 = V.predict(1e3, two_loop=False)
    s2, a2, _, m2 = V.predict(1e3)
    assert abs(s1 - 0.2155) < 5e-4 and abs(a1 - 0.210) < 2e-3
    assert abs(s2 - 0.2178) < 5e-4 and abs(a2 - 0.235) < 2e-3
    assert 3.5e17 < m1 < 4.3e17 and 3.5e17 < m2 < 4.3e17


def test_q_pair_cannot_fit():
    """R280: no Q + Qbar mass between 1 TeV and 1e17 GeV puts both predictions within
    (0.002, 0.005) of (0.2312, 0.118); alpha_s is within tolerance only for M_Q ~ 1 TeV,
    where sin^2 = 0.294; sin^2 is right only near 1e15 GeV, where alpha_s ~ 0.20."""
    scan = V.q_scan(1e3, n=15)
    ok = [r for r in scan if abs(r[1] - 0.2312) < 0.002 and abs(r[2] - 0.118) < 0.005]
    assert not ok
    assert abs(scan[0][1] - 0.294) < 1e-3 and abs(scan[0][2] - 0.116) < 1e-3
    s15 = next(r for r in scan if abs(np.log10(r[0]) - 15) < 1e-6)
    assert abs(s15[1] - 0.2312) < 1e-3 and s15[2] > 0.19
    # monotonic trade-off: sin^2 falls and alpha_s rises with M_Q
    assert all(a[1] > b[1] and a[2] < b[2] for a, b in zip(scan[:-1], scan[1:], strict=True))


def test_needed_shifts():
    """R283: needed (x, y) = (Delta_2 - Delta_1, Delta_3 - Delta_2). As shifts of alpha^-1(M_Z):
    (3.21, 1.71) at one loop and (2.75, 2.50) at two loops (M_SUSY = 1 TeV), as claimed. As
    shifts of alpha^-1(M_string) at two loops: (2.86, 2.31)."""
    x1, y1 = V.needed_shift_low(1e3, two_loop=False)
    x2, y2 = V.needed_shift_low(1e3)
    assert abs(x1 - 3.21) < 0.03 and abs(y1 - 1.71) < 0.03
    assert abs(x2 - 2.75) < 0.03 and abs(y2 - 2.50) < 0.03
    xs, ys, _ = V.needed_shift(1e3)
    assert abs(xs - 2.86) < 0.03 and abs(ys - 2.31) < 0.03


@pytest.fixture(scope="module")
def p2():
    from test_astra_line9 import p2 as load
    return load()


def test_p2_beta_from_spectrum(p2):
    """R281: b_a = -3 C(G_a) + sum T(R) over the 110 massless multiplets of P2 with own
    Dynkin-index tables: (SO(8), SU(2)_s, SU(3), SU(2)_t, SU(2)_h, SU(4), SU(4)', Y) =
    (-15, 24, 16, 22, 22, 11, 11, 176/5); visible (b_3, b_2, b_Y) = (16, 24, 176/5)."""
    names = [V.factor_name(f.rank, len(f.pos)) for f in p2["facs"]]
    assert names == ["SO(8)", "SU(2)", "SU(3)", "SU(2)", "SU(2)", "SU(4)", "SU(4)"]
    assert (p2["colour"], p2["weak"]) == (2, 1)
    b = V.b_from_fields(p2["fa"], names)
    assert b == [-15, 24, 16, 22, 22, 11, 11, Fraction(176, 5)]


def test_g3_sector_so10(p2):
    """R282: own root-system code on the 240 roots of the left lattice. k = 1 gives back the
    seven N = 1 factors; in the <g^3> theory (3 V.alpha integral) colour SU(3), weak SU(2)_s and
    SU(2)_t lie, with all their roots, in one D5 = SO(10) (45 generators), carrying 1/6 of k_Y."""
    from strings4d.niemeier_e6_shift import untwisted_roots
    from strings4d.three_family_point import LF
    from test_astra_line9 import P2
    from test_copy0_shift_scan import total_shift
    lf = LF.astype(float)
    sh = np.array([float(x) for x in (total_shift(*P2) / 6)[:24]])
    roots = [np.array([float(x) for x in r]) for r, _ in untwisted_roots(p2["m"])]
    assert len(roots) == 240
    facs = p2["facs"]
    yv = np.array([float(x) for x in p2["y"]])

    def inside(f, c):
        return all(any(np.allclose(p / 6, u) for u in c) for p in f.pos)

    g1 = V.sector_gauge(roots, lf, sh, 1)
    assert sorted(t for t, _, _ in g1) == ["A1", "A1", "A1", "A2", "A3", "A3", "D4"]
    g3 = V.sector_gauge(roots, lf, sh, 3)
    assert sorted(t for t, _, _ in g3) == ["D4", "D5", "D5", "D5"]
    so10 = [c for t, _, c in g3 if inside(facs[p2["colour"]], c)]
    assert len(so10) == 1 and len(so10[0]) == 40
    assert inside(facs[p2["weak"]], so10[0]) and inside(facs[3], so10[0])
    arr = np.array(so10[0])
    yp = np.linalg.lstsq(arr @ lf @ arr.T, arr @ lf @ yv, rcond=None)[0] @ arr
    assert abs(2 * yp @ lf @ yp - 1 / 6) < 1e-9


def test_sector_sum_rule_and_planes(p2):
    """R281: (1/6) sum of the 35 sector supertraces (string_thresholds.sector_betas) equals the
    b_a computed here from the spectrum; the planes fixed by g^k for v = (1/6, 1/3, -1/2) are
    plane 2 <- (0,3), (3,0), (3,3) and plane 3 <- the 8 sectors with h, g in {0, 2, 4}; their b'
    are (0, ..., 0, 48/5) and (-6, 15, 15, 15, 6, 6, 6, 15)."""
    from fractions import Fraction as F

    import strings4d.string_thresholds as T
    from strings4d.hidden_shift_scan import shift_coordinates
    from test_astra_line9 import P2
    from test_copy0_shift_scan import total_shift
    from test_three_family_shift import model
    a = shift_coordinates(model(), total_shift(*P2))
    sb = T.sector_betas(p2["m"], a, p2["facs"], p2["y"])
    names = [V.factor_name(f.rank, len(f.pos)) for f in p2["facs"]]
    mine = [float(x) for x in V.b_from_fields(p2["fa"], names)]
    assert np.allclose(sum(sb.values()) / 6, mine, atol=1e-9)
    v = [F(1, 6), F(1, 3), F(-1, 2)]
    fixed = {i: [k for k in sb if all((x * v[i]).denominator == 1 for x in k)] for i in range(3)}
    assert fixed[0] == [] and sorted(fixed[1]) == [(0, 3), (3, 0), (3, 3)]
    assert sorted(fixed[2]) == [(h, g) for h in (0, 2, 4) for g in (0, 2, 4) if (h, g) != (0, 0)]
    bp2 = sum(sb[k] for k in fixed[1]) / 6
    bp3 = sum(sb[k] for k in fixed[2]) / 6
    assert np.allclose(bp2, [0, 0, 0, 0, 0, 0, 0, 9.6], atol=1e-9)
    assert np.allclose(bp3, [-6, 15, 15, 15, 6, 6, 6, 15], atol=1e-9)
