"""R352-R353: rigid plane-2 and plane-3 string thresholds of the line-15 k_Y = 5/3 candidate.

Usage: python scripts/astra_line16_thresholds.py OUT.json [LMAX]

The point s1 = 100100, s0 = 0000, s2 = 000013, s3 = 001003 (R327) with its k_Y = 5/3
hypercharge (copy-3 factor 6 broken), colour = factor 3, weak = factor 2. For plane 2 (<g^3>)
and plane 3 (<g^2>): the exact b' (string_thresholds.plane_betas) and the rigid threshold
integral (strings4d.plane_threshold) of U(1)_Y, SU(2) and SU(3), in the DKL regularisation and
in Kaplunovsky's convention. Also P2's plane 3 as a cross-check of R256.
Author: opus-5.5-high (2026-12-16), astra's line (#130).
"""

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "tests"), str(ROOT / "scripts")]

HIT5 = ((1, 0, 0, 1, 0, 0), ((0, 0, 0, 0), (0, 0, 0, 0, 1, 3), (0, 0, 1, 0, 0, 3)))
COLOUR, WEAK, KY = 3, 2, Fraction(5, 3)


def candidate_y() -> list[Fraction]:
    d = json.loads((ROOT / "tests" / "data" / "astra_line15.json").read_text())
    sol = next(s for r in d["stage2"] for s in r["sols"] if s["ky"] == "5/3")
    return [Fraction(x) for x in sol["y"]]


def forms_of(facs, y, colour, weak):
    import strings4d.three_family_point as TFP
    f = np.zeros((3, 30))
    f[0, :24] = [float(t) for t in y]
    f[1, :24] = facs[weak].pos[0].astype(float) / TFP.SCALE
    f[2, :24] = facs[colour].pos[0].astype(float) / TFP.SCALE
    return f


def run(lmax: float = 3.0) -> dict:
    import astra_line16_plane3 as P

    import strings4d.plane_threshold as PT
    import strings4d.string_thresholds as T
    t0 = time.time()
    mo, a, facs, _ = P.point_setup(HIT5[0], HIT5[1])
    y = candidate_y()
    pb = T.plane_betas(mo[0], a, facs, y)
    out = {"point": [list(HIT5[0])] + [list(x) for x in HIT5[1]], "lmax": lmax}
    forms = forms_of(facs, y, COLOUR, WEAK)
    norms = [float(KY), 4.0, 4.0]
    for name, k in (("plane2", 3), ("plane3", 2)):
        bp = [float(pb[name][-1]), float(pb[name][WEAK]), float(pb[name][COLOUR])]
        r = PT.plane_threshold(mo[0], a, k, forms, norms, bp, lmax=lmax)
        out[name] = {"bprime": [round(x, 6) for x in bp],
                     "delta_dkl": [round(float(x), 5) for x in r["delta_dkl"]],
                     "delta_kap": [round(float(x), 5) for x in r["delta_kap"]],
                     "kappa": [round(r["kappa"].real, 9), round(r["kappa"].imag, 9)],
                     "c": [round(r["c"].real, 9), round(r["c"].imag, 9)], "det": r["det"],
                     "cosets": [r["n_untwisted"], r["n_twisted"]]}
    out["seconds"] = round(time.time() - t0, 1)
    return out


def running(res: dict, m_susy: float = 1.0e3) -> dict:
    """sin^2 theta_W and alpha_s(M_Z) with the rigid thresholds of both planes (Kaplunovsky
    convention, M_string = g_string 5.27e17 GeV), MSSM content, M_SUSY = 1 TeV: one loop
    (gauge_running.ky_prediction) and two loops with the top Yukawa (string_prediction, R201
    machinery). k_Y = 5/3, so the GUT-normalised alpha_1 is the unit-normalised Y coupling.
    The massive N = 1 sector constants are not included (not computed)."""
    import strings4d.gauge_running as G
    d = [res["plane2"]["delta_kap"][i] + res["plane3"]["delta_kap"][i] for i in range(3)]
    one = G.ky_prediction(float(KY), m_susy, delta=tuple(d))
    two = G.string_prediction(G.Setup(m_susy=m_susy, delta=tuple(d), two_loop=True))
    none2 = G.string_prediction(G.Setup(m_susy=m_susy, two_loop=True))
    return {"delta_total": [round(x, 4) for x in d],
            "x": round((d[1] - d[0]) / (4 * np.pi), 4), "y": round((d[2] - d[1]) / (4 * np.pi), 4),
            "needed_xy": [round(t, 4) for t in G.ky_needed(float(KY), m_susy)],
            "one_loop": {k: round(float(one[k]), 5) for k in ("sin2", "alpha_s", "alpha_u_inv")},
            "two_loop": {k: round(float(two[k]), 5) for k in ("sin2", "alpha_s", "alpha_u_inv")},
            "two_loop_no_thresholds": {k: round(float(none2[k]), 5)
                                       for k in ("sin2", "alpha_s", "alpha_u_inv")}}


if __name__ == "__main__":
    res = run(float(sys.argv[2]) if len(sys.argv) > 2 else 3.0)
    res["running"] = running(res)
    Path(sys.argv[1]).write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


def pair_thresholds(s1, p, colour: int, weak: int, lmax: float = 2.0) -> dict:
    """Rigid plane-2 and plane-3 thresholds of a (colour, weak) pair (no hypercharge), with the
    exact b' and y = (Delta_3 - Delta_2)/4 pi in Kaplunovsky's convention (R355)."""
    import astra_line16_plane3 as P

    import strings4d.plane_threshold as PT
    import strings4d.string_thresholds as T
    mo, a, facs, _ = P.point_setup(s1, p)
    pb = T.plane_betas(mo[0], a, facs, [Fraction(0)] * 24)
    forms = forms_of(facs, [Fraction(0)] * 24, colour, weak)[1:]
    out = {"s1": list(s1), "p": [list(x) for x in p], "pair": [colour, weak], "lmax": lmax}
    y = 0.0
    for name, k in (("plane2", 3), ("plane3", 2)):
        bp = [float(pb[name][weak]), float(pb[name][colour])]
        r = PT.plane_threshold(mo[0], a, k, forms, [4.0, 4.0], bp, lmax=lmax)
        out[name] = {"bprime": bp, "delta_kap": [round(float(x), 5) for x in r["delta_kap"]]}
        y += (r["delta_kap"][1] - r["delta_kap"][0]) / (4 * np.pi)
    out["y"] = round(float(y), 4)
    return out


POS_Y = ((3, 0, 0, 1, 0, 0), ((4, 1, 0, 0), (1, 0, 1, 0, 0, 3), (0, 1, 0, 0, 0, 3)))


def positive_y_point(lmax: float = 2.0) -> dict:
    """R356: the pair (5, 3) at POS_Y (three families, plane 3 unprotected, y > 0) with its
    stage-2 hypercharge (k_Y = 17/3, copy-3 factor 6 broken; astra_line15_stage2): rigid
    thresholds of (Y, weak, colour) in both planes and the one-loop prediction for that k_Y
    (gauge_running.ky_prediction; the two-loop code assumes k_Y = 5/3)."""
    import astra_line16_plane3 as P

    import strings4d.gauge_running as G
    import strings4d.plane_threshold as PT
    d = json.loads((ROOT / "tests" / "data" / "astra_line16.json").read_text())
    rec = next(r for r in d["stage2_new"] if r["p"] == [list(x) for x in POS_Y[1]]
               and r["pair"] == [5, 3])
    sol = rec["sols"][0]
    y = [Fraction(t) for t in sol["y"]]
    ky = Fraction(sol["ky"])
    mo, a, facs, _ = P.point_setup(*POS_Y)
    forms = forms_of(facs, y, 5, 3)
    out = {"ky": str(ky)}
    tot = np.zeros(3)
    for name, k in (("plane2", 3), ("plane3", 2)):
        # (Y, SU(2), SU(3)); stored to 6 decimals, exact values have small denominators
        bp = [float(Fraction(x).limit_denominator(200)) for x in sol["bp2" if k == 3 else "bp3"]]
        r = PT.plane_threshold(mo[0], a, k, forms, [float(ky), 4.0, 4.0], bp, lmax=lmax)
        out[name] = {"bprime": [round(x, 6) for x in bp],
                     "delta_kap": [round(float(x), 5) for x in r["delta_kap"]]}
        tot += r["delta_kap"]
    out["x"] = round(float((tot[1] - tot[0]) / (4 * np.pi)), 4)
    out["y"] = round(float((tot[2] - tot[1]) / (4 * np.pi)), 4)
    out["needed_xy"] = [round(t, 4) for t in G.ky_needed(float(ky))]
    one = G.ky_prediction(float(ky), delta=tuple(tot))
    none = G.ky_prediction(float(ky))
    out["one_loop"] = {k: round(float(one[k]), 5) for k in ("sin2", "alpha_s", "alpha_u_inv")}
    out["one_loop_no_thresholds"] = {k: round(float(none[k]), 5)
                                     for k in ("sin2", "alpha_s", "alpha_u_inv")}
    return out
