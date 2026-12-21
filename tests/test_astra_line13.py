"""R240-: the 48 k_Y = 5/3 points of R116 form one content class; unification screen (astra's
line, #130; opus-5.5-high, 2026-12-16).

Note: notes/astra-line13.md. Script: scripts/astra_line13_classify.py. Data:
tests/data/astra_line13_classes.json (one record per point with its class key, and the full
canonical content of each class).
"""

import importlib.util
import json
import math
from fractions import Fraction
from pathlib import Path

import sympy as sp

import strings4d.gauge_running as G

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "tests" / "data" / "astra_line13_classes.json").read_text())
MINUSCULE = ("0006", "0060", "6000")


def _script():
    spec = importlib.util.spec_from_file_location(
        "astra_line13_classify", ROOT / "scripts" / "astra_line13_classify.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _role(arr, name):
    return [v for lab, v in arr[:-1] if lab[0] == name]


def test_k53_points_are_one_class():
    """R240: the 48 k_Y = 5/3 readings of R116 (12 with copy 0 unshifted, 36 with the copy-0
    D4 Kac labels 0006, 0060, 6000) have one and the same content: unbroken group, multiplets by
    (sector, dimension, multiplicity), SM-charged fractional exotics by dimension, every
    multiplet by (sector, dims per factor role, Y, anomalous charge / a.a), Tr Q_A = a.a = 5184
    (lattice form), the minimal broken set of R119, the mass classes of the kept group, the 123
    vev candidates, the massless b_a and the b' of both N = 2 planes. Each shifted point has an
    unshifted partner with the same (copy 2, copy 3, weak SU(2))."""
    pts = DATA["points"]
    assert len(pts) == 48 and len(DATA["classes"]) == 1
    assert len({p["class"] for p in pts}) == 1
    y0 = [p["point"][0] for p in pts]
    assert {y: y0.count(y) for y in set(y0)} == {"0000": 12, **{m: 12 for m in MINUSCULE}}
    base = {(p["point"][1], p["point"][2], p["weak"]) for p in pts if p["point"][0] == "0000"}
    for m in MINUSCULE:
        assert {(p["point"][1], p["point"][2], p["weak"])
                for p in pts if p["point"][0] == m} == base
    c = next(iter(DATA["classes"].values()))
    assert c["trQA"] == "5184" and c["vev_candidates"] == 123 and c["n_broken"] == [4]
    assert c["frac"] == [[4, 20], [8, 14], [12, 4], [16, 1]]


def test_k53_class_unification_screen():
    """R241: in the single class SU(3)_c and the weak SU(2) sit in one SO(10) (dim 45, rank 5) of
    the <g^3> N = 2 theory at all 48 points, so plane 2 gives Delta_3 - Delta_2 = 0 exactly
    everywhere; plane-3 b' = 15 for colour, weak and Y; massless b = (16, 24, 176/5) for
    (SU(3), SU(2), Y). The P2 conclusions (R226, R233, R234) hold for every k_Y = 5/3 point."""
    assert all(p["colour_with_weak_g3"] for p in DATA["points"])
    c = next(iter(DATA["classes"].values()))
    g3, g2 = c["n2"]
    assert (g3["colour_dim"], g3["colour_rank"], g3["colour_with_weak"]) == (45, 5, True)
    assert abs(g3["colour_y2"] - 1 / 6) < 1e-6
    assert (g2["colour_dim"], g2["colour_with_weak"]) == (8, False)
    assert _role(c["b"], "colour") == [16.0] and _role(c["b"], "weak") == [24.0]
    assert c["b"][-1] == ["Y", 35.2]
    assert all(v == 0 for _, v in c["bp2"][:-1]) and c["bp2"][-1] == ["Y", 9.6]
    assert _role(c["bp3"], "colour") == _role(c["bp3"], "weak") == [15.0]
    assert c["bp3"][-1] == ["Y", 15.0]


def test_minuscule_copy0_shift_is_dual_vector():
    """R240 (structure): the copy-0 shift of the 36 points is y0 = a minuscule D4 weight omega:
    omega is not in Gamma^g but is in its dual (integral products with every basis vector of
    Gamma^g), with omega^2 = 1. The order-2 shift (0,3,0,0) of R117, which changes the spectrum,
    is not in the dual."""
    from strings4d.niemeier_e6 import E6_CARTAN
    from test_copy0_shift_scan import total_shift
    from test_three_family_shift import model
    _, b1, _, _ = model()
    y2, y3 = (0, 0, 2, 0, 0, 1), (0, 1, 0, 0, 1, 1)

    def omega(s0):
        return ((total_shift(s0, y2, y3) - total_shift((0,) * 4, y2, y3)) / 6)[:, :6]

    for s0 in ((0, 0, 0, 6), (0, 0, 6, 0), (6, 0, 0, 0)):
        w = omega(s0)
        prods = [(w * E6_CARTAN * b1[i, :6].T)[0] for i in range(b1.rows)]
        assert all(sp.Rational(x).q == 1 for x in prods)
        assert (w * E6_CARTAN * w.T)[0] == 1
        full = sp.zeros(1, 30)
        full[:, :6] = w
        sol = full * b1.T * (b1 * b1.T).inv()
        assert not all(x.is_integer for x in sol)
    w = omega((0, 3, 0, 0))
    assert any(sp.Rational((w * E6_CARTAN * b1[i, :6].T)[0]).q != 1 for i in range(b1.rows))


def test_shifted_point_recomputed():
    """R240: recompute a shifted point from scratch (y0 = 0060, the copy 2 / copy 3 shifts and
    weak SU(2) of P2): spectrum, hypercharge, mass classes, the 35 orbifold sectors and the
    N = 2 gauge groups give the stored class key (about 70 s)."""
    s = _script()
    rec = s.analyse("0060", "002001", "010011", "s")
    assert s.class_key(rec) == next(iter(DATA["classes"]))


def test_hypercharge_level_screen():
    """R242: with MSSM content and no thresholds (one loop, M_SUSY = 1 TeV, M_string = g 5.27e17
    GeV), sin^2 theta_W(M_Z) falls as k_Y grows: 0.2155 at 5/3, below 0.20 at 2, 3, 17/3 and
    35/3. The measured 0.2312 needs k_Y = 1.458, below the smallest k_Y of any R116 hypercharge
    (5/3). So no other hypercharge reading of R116 helps; the 17/3 hypercharge of these same 48
    points is much worse."""
    ky = [Fraction(5, 3), Fraction(2), Fraction(3), Fraction(17, 3), Fraction(35, 3)]
    s2 = [G.ky_prediction(float(k))["sin2"] for k in ky]
    assert abs(s2[0] - G.one_loop_prediction([], 1e3)["sin2"]) < 1e-9
    assert abs(s2[0] - 0.2155) < 5e-4
    assert all(a > b for a, b in zip(s2, s2[1:], strict=False)) and max(s2[1:]) < 0.20
    lo, hi = 1.0, 3.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if G.ky_prediction(mid)["sin2"] > G.SIN2_MZ else (lo, mid)
    assert abs(lo - 1.458) < 2e-3
    assert not math.isnan(G.ky_prediction(lo)["alpha_s"])
    assert abs(G.ky_prediction(lo)["alpha_s"] - 0.147) < 2e-3


def test_r116_smallest_level():
    """R242: the k_Y values of every hypercharge reading of R116 are 5/3, 2, 3, 17/3, 35/3
    (k_Y = 2 y.y in the lattice form); none is below 5/3."""
    vals = set()
    for ln in (ROOT / "tests" / "data" / "r116_candidates.txt").read_text().splitlines():
        if ln.startswith("#"):
            continue
        for tok in ln.split()[5:]:
            vals |= {Fraction(k) for k in tok.split("=")[1].split(",") if k != "-"}
    assert vals == {Fraction(5, 3), Fraction(2), Fraction(3), Fraction(17, 3), Fraction(35, 3)}
    assert min(vals) == Fraction(5, 3)
