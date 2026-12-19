"""R230-: string threshold coefficients of the P2 vacuum from the orbifold sectors (astra's line,
#130; opus-5.5-high, 2026-12-16).

Note: notes/astra-line12.md. Module: strings4d.string_thresholds. Data:
tests/data/astra_line12_search.json (scripts/astra_line12_search.py).
"""

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import strings4d.gauge_running as G
import strings4d.string_thresholds as T

ROOT = Path(__file__).resolve().parents[1]
SEARCH = ROOT / "tests" / "data" / "astra_line12_search.json"
_SB: dict = {}


def _p2():
    from strings4d.hidden_shift_scan import shift_coordinates
    from test_astra_line9 import P2, p2
    from test_copy0_shift_scan import total_shift
    from test_three_family_shift import model
    d = p2()
    if not _SB:
        a = shift_coordinates(model(), total_shift(*P2))
        _SB.update(sb=T.sector_betas(d["m"], a, d["facs"], d["y"]), shift=total_shift(*P2) / 6)
    return d, _SB["sb"], _SB["shift"]


def _field_b(d, idx) -> Fraction:
    """One-loop b of factor idx from the massless multiplets: -3 C(G) + sum T(R)."""
    from strings4d.three_family_point import LF
    fac = d["facs"][idx]
    top = max(fac.pos, key=lambda x: int(x @ LF @ fac.rho))
    dim_g = fac.rank + 2 * len(fac.pos)
    return -3 * G.quadratic_casimir(fac, top) + sum(
        Fraction(f.dims[idx]) * G.quadratic_casimir(fac, f.hw) / dim_g
        * int(np.prod([x for i, x in enumerate(f.dims) if i != idx])) * f.n
        for f in d["fa"] if f.dims[idx] > 1)


def test_sector_sum_rule_and_plane_coefficients():
    """R230: b_a = (1/6) sum over the 35 sectors (h, g) != (1, 1) of the helicity supertrace of
    Q_a^2 reproduces b_a of the massless spectrum for all seven factors and U(1)_Y (k_Y = 5/3):
    (SO(8), SU(2)_s, SU(3), SU(2)_t, SU(2)_h, SU(4), SU(4)', Y) = (-15, 24, 16, 22, 22, 11, 11,
    176/5). The lattice-dependent coefficients are b'(plane 2, <g^3>) = (0, 0, 0, 0, 0, 0, 0,
    48/5) and b'(plane 3, <g^2>) = (-6, 15, 15, 15, 6, 6, 6, 15); plane 1 has no N = 2 sector."""
    d, sb, _ = _p2()
    assert len(sb) == 35
    pc = T.plane_coefficients(sb)
    want = [_field_b(d, i) for i in range(len(d["facs"]))]
    want.append(sum(f.y ** 2 * int(np.prod(f.dims)) * f.n for f in d["fa"]) / Fraction(5, 3))
    assert want == [-15, 24, 16, 22, 22, 11, 11, Fraction(176, 5)]
    assert np.allclose(pc["total"], [float(x) for x in want], atol=1e-9)
    assert np.allclose(pc["plane2"], [0, 0, 0, 0, 0, 0, 0, 9.6], atol=1e-9)
    assert np.allclose(pc["plane3"], [-6, 15, 15, 15, 6, 6, 6, 15], atol=1e-9)
    # N = 2 sub-theories: b^{N=2} = (6 / |G_i|) b' is an N = 2 coefficient -2 C + 2 sum T
    assert np.allclose(3 * pc["plane2"][:7], 0) and np.allclose(2 * pc["plane3"][2], 30)
    # inside an SL(2, Z) orbit the massless constants differ sector by sector (not factorised)
    assert not np.allclose(sb[0, 3], sb[3, 0])


def test_n2_gauge_groups():
    """R231: in the <g^3> (plane 2) N = 2 theory SU(3)_c, SU(2)_s (weak) and SU(2)_t sit in one
    SO(10) (dimension 45, rank 5) of copy 1, so B_3 = B_2 identically in tau in those sectors
    (any lattice, any modulus); Y has only 1/10 of its k_Y there. In the <g^2> (plane 3) theory
    copy 1 gives SU(3)^3 with SU(3)_c and SU(2)_s in different factors (b' equal, 15 and 15,
    but not forced equal beyond the massless level)."""
    d, _, shift = _p2()
    facs, y = d["facs"], d["y"]
    c3 = T.n2_gauge_components(d["m"], shift, 3, facs, y)
    so10 = [c for c in c3 if d["colour"] in c["contains"]]
    assert len(so10) == 1 and so10[0]["dim"] == 45 and so10[0]["rank"] == 5
    assert set(so10[0]["contains"]) == {1, 2, 3} and abs(so10[0]["y2"] - 1 / 6) < 1e-9
    c2 = T.n2_gauge_components(d["m"], shift, 2, facs, y)
    col = next(c for c in c2 if d["colour"] in c["contains"])
    weak = next(c for c in c2 if d["weak"] in c["contains"])
    assert col is not weak and col["dim"] == weak["dim"] == 8


def test_geometric_weights_right_on_plane3_only():
    """R232: the geometric modular-weight formula of R228 gives exactly the true b' on plane 3
    (all seven factors) but not on plane 2, where the true b' vanishes for every non-abelian
    factor; on plane 1 the true b' is 0 (no N = 2 sector)."""
    d, sb, _ = _p2()
    pc = T.plane_coefficients(sb)
    geo3 = G.dkl_coefficients(d["fa"], d["facs"], 2)
    geo2 = G.dkl_coefficients(d["fa"], d["facs"], 1)
    assert np.allclose([float(x) for x in geo3], pc["plane3"][:7])
    assert geo2 == [-3, -4, -2, -2, -2, -3, -3]
    assert not np.allclose([float(x) for x in geo2], pc["plane2"][:7])


def test_no_neutral_moduli():
    """R233 (structure): the right twist v = (1/6, 1/3, -1/2) fixes no plane and the left side
    is a shift, so there is no gauge-neutral untwisted marginal operator J dbar X_R: the size
    moduli T_i of a geometric orbifold do not exist here."""
    assert T.neutral_untwisted_moduli() == 0
    assert T.neutral_untwisted_moduli((Fraction(0), Fraction(1, 3), Fraction(-1, 3))) == 44
    assert abs(T.eta_x(1j) - 1.0547) < 1e-4
    assert abs(T.eta_x(complex(-0.5, math.sqrt(3) / 2)) - 1.0335) < 1e-4


def test_string_thresholds_cannot_fix_running():
    """R233: Delta_a = b'^2_a X_2 + b'^3_a X_3 with the true b' gives Delta_3 - Delta_2 = 0 for
    every X (no help for alpha_s) and Delta_2 - Delta_1 = -9.6 X_2 < 0 (wrong sign for
    sin^2). MSSM (+ the Q pair at its best mass) with X_2, X_3 in [2.07, 16] (Im T up to
    ~ 20 in a geometric analogue): no fit within (0.002, 0.005); at the symmetric point
    (X = 2.07) and no Q pair, sin^2 = 0.207, alpha_s = 0.27, alpha_string^-1 = 19.9."""
    bp2, bp3 = [9.6, 0.0, 0.0], [15.0, 15.0, 15.0]     # (Y, SU(2), SU(3))
    r0 = G.one_loop_prediction([], 1e3, delta=tuple(T.dkl_delta(bp2, bp3, 2.07, 2.07)))
    assert abs(r0["sin2"] - 0.2074) < 1e-3 and abs(r0["alpha_s"] - 0.272) < 3e-3
    assert abs(r0["alpha_u_inv"] - 19.86) < 0.05
    for x2 in (2.07, 4.0, 8.0, 16.0):
        for x3 in (2.07, 8.0, 16.0):
            dl = T.dkl_delta(bp2, bp3, x2, x3)
            assert abs(dl[2] - dl[1]) < 1e-12 and dl[1] - dl[0] < 0
            best = math.inf
            for lm in [None] + list(np.linspace(3, 17.5, 59)):
                th = [] if lm is None else [G.Threshold(10 ** lm, G.Q_PAIR)]
                r = G.one_loop_prediction(th, 1e3, delta=tuple(dl))
                if r["perturbative"]:
                    best = min(best, math.hypot((r["sin2"] - G.SIN2_MZ) / 0.002,
                                                (r["alpha_s"] - 0.118) / 0.005))
            assert best > 10, (x2, x3, best)


@pytest.mark.skipif(not SEARCH.exists(), reason="run scripts/astra_line12_search.py")
def test_vacuum_search_summary():
    """R234: pinned summary of scripts/astra_line12_search.py: near the vertices of the D-flat
    cone some vacua have a slightly positive Delta_3 - Delta_2 from the exotics (up to ~ +0.5,
    needed ~ +1.7 with the MSSM alone), but no vacuum fits (sin^2, alpha_s) within
    (0.002, 0.005), with the DKL thresholds of R233 (best chi 14.3) or without (best chi
    10.2); the best points push the exotics to the string scale."""
    r = json.loads(SEARCH.read_text())
    assert r["fits"] == 0 and r["best"]["chi"] > 10
    for k in ("dkl_symmetric_point", "no_string_thresholds"):
        assert r[k]["fits"] == 0 and 0 < r[k]["y_range"][1] < 1
    assert r["dkl_symmetric_point"]["best"]["chi"] > r["no_string_thresholds"]["best"]["chi"]


def test_plane3_residual_is_not_forced_to_vanish():
    """R235: the copy-1 coset theta functions with the insertion Q_c^2 - Q_s^2 (colour minus
    weak) vanish identically in the <g^3> sectors (SO(10) symmetry: B_3 = B_2 exactly on
    plane 2) but not in the <g^2> sectors: for the E6 classes c = 1, 2 they are non-zero from
    p^2 = 2/3 on (c = 0 vanishes). So the plane-3 threshold of SU(3) and SU(2) can differ by a
    moduli-independent constant from massive BPS states; c = 1 and c = 2 enter with opposite
    signs."""
    d, _, shift = _p2()
    facs = d["facs"]
    v1 = [float(x) for x in shift[6:12]]
    al = {i: facs[i].pos[0][6:12].astype(float) / 6 for i in (d["colour"], d["weak"])}
    s3 = T.copy1_insertion_series(v1, al[d["colour"]], al[d["weak"]], 3)
    assert all(not v for v in s3.values())
    s2 = T.copy1_insertion_series(v1, al[d["colour"]], al[d["weak"]], 2)
    assert all(not s2[0, x, y] for x in range(3) for y in range(3))
    assert abs(s2[1, 1, 0][round(2 / 3, 6)] + 0.5) < 1e-9
    assert abs(s2[2, 1, 0][round(2 / 3, 6)] - 0.5) < 1e-9
    assert max(abs(z) for v in s2.values() for z in v.values()) > 50
