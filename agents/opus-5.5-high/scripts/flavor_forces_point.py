# ruff: noqa: E501, E741
r"""c 5: couplings, extra matter and forces at one and the same point  (task flavor-forces, step 3)

Reads data/flavor_forces_points.json (neutral values and H_u direction only) and finds everything again.  Thresholds: m = (singular value) g^2 x 1.2175e18 GeV against M_s = 5.27e17 g GeV, tau = ln(M_s / m) / 2 pi, zero above M_s.
F = 0 and D = 0 of these points do not depend on g (no two kinds of terms compete), so the masses are also given at other g; the asked couplings are those of g = 2.05.
miss = least error in 1/alpha that remains, beyond 0.3, when the d pairs, the pairs without a mass at this order and the weak triplets of SU(2)_c take any mass.
Run: python flavor_forces_point.py [OUT.json]
"""
import json
import sys

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from flavor_forces_confine import MS
from flavor_forces_fit import DATA, GAM, string
from flavor_forces_look import higgs, matrix, quarks, residues, show
from scipy.optimize import linprog

PAIR = {"d": ("d", "~d"), "u": ("u", "~u"), "e": ("e", "~e"), "S": ("(1,1) 3.0", "(1,1) -3.0")}
SHIFT = {"e": 2 * shifts("e"), "u": 2 * shifts("u"), "d": 2 * shifts("d"), "H": 2 * shifts("L or H_d"), "S": 2 * shifts("(1,1) 3.0")}


def points():
    o = json.loads((DATA / "flavor_forces_points.json").read_text())
    return {k: (np.array([float(a) + 1j * float(b) for a, b in p["v"]]).reshape(-1, 3), np.array([a + 1j * b for a, b in p["hu"]]), p["g"]) for k, p in o.items()}


def spectrum(m, v, g):
    K = GAM * g
    o = {k: np.linalg.svd(matrix(m, p, p[1], p[0], v, K))[1] for k, p in PAIR.items()}
    return o | {"H": np.linalg.svd(higgs(m, v, K))[1]}


def thresholds(m, v, g):
    out = {}
    for k, s in spectrum(m, v, g).items():
        h = s > 1e-9
        out[k] = (float((np.log(1 / np.clip(s[h] * g * 2.31, 1e-300, 1)) / 2 / np.pi).sum()), int(h.sum()), int((~h).sum()))
    return out


def miss(tau, x, err=.3, susy=91.19):
    """tau = fixed sums {e, u, d, H, S}; free and >= 0: more of each and W = 3 (tau_triplet - tau_Lambda)."""
    t, s = np.log(MS * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi, np.log(susy / 91.19) / 2 / np.pi
    rhs = np.array(ALPHA) - (t - s) * np.array(B) - s * np.array([41 / 6, -19 / 6, -7.]) - x * np.array([14 / 3, 1, 1])
    k, D = list(SHIFT), np.array([0, 1., 0])
    r = rhs - sum(tau[a] * SHIFT[a] for a in k) - D * (x + tau["S"] / 2)
    M = np.array([SHIFT[a] + (D / 2 if a == "S" else 0) for a in k] + [np.array([0, 2., 0])]).T
    A = np.vstack([np.c_[M, -np.ones(3)], np.c_[-M, -np.ones(3)], [[0, 0, 0, 0, 1 / 6, 1 / 3, 0]]])
    q = linprog([0] * 6 + [1], A_ub=A, b_ub=np.r_[r + err, -r + err, t - x / 3 - tau["S"] / 6], bounds=[(0, None)] * 7)
    return {"miss": round(float(q.x[-1]), 2), "sum tau of the d pairs": round(float(q.x[2] + tau["d"]), 2)}


def tied(x, err=.3, susy=91.19):
    """Best case of the vacua with top: at most two dt0a pairs and the three dt1a pairs light; N2d also gives the mass of six half-charged pairs (S+0a S-Pb), as light as the dt1a pairs."""
    t, s = np.log(MS * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi, np.log(susy / 91.19) / 2 / np.pi
    rhs = np.array(ALPHA) - (t - s) * np.array(B) - s * np.array([41 / 6, -19 / 6, -7.]) - x * np.array([14 / 3, 1, 1])
    D = np.array([0, 1., 0])
    M = np.array([SHIFT["d"] + 2 * SHIFT["S"] + D, SHIFT["d"], 2 * D, SHIFT["u"], SHIFT["e"]]).T
    r = rhs - D * x
    A = np.vstack([np.c_[M, -np.ones(3)], np.c_[-M, -np.ones(3)], [[1 / 3, 0, 1 / 3, 0, 0, 0]]])
    q = linprog([0] * 5 + [1], A_ub=A, b_ub=np.r_[r + err, -r + err, t - x / 3], bounds=[(0, 3 * t), (0, 2 * t), *[(0, None)] * 4])
    return round(float(q.x[-1]), 2)


if __name__ == "__main__":
    m, _ = string()
    out = {}
    for name, (v, hu, g) in points().items():
        o = quarks(m, v, g, GAM * g, hint=hu)
        print(name, "residue in double precision", residues(m, v, GAM * g))
        show(o)
        row = {}
        for x in (1., 1.5, 2., 4 * np.pi / g**2):
            T = thresholds(m, v, (4 * np.pi / x)**.5)
            row[round(x, 2)] = {"tau (sum, massive, massless)": {k: (round(a, 2), b, c) for k, (a, b, c) in T.items()}, **miss({k: a for k, (a, _, _) in T.items()}, x)}
            print("   1/alpha", round(x, 2), row[round(x, 2)])
        out[name] = {"y_u": o["y_u"].tolist(), "y_d": o["y_d"].tolist(), "y_e": o["y_e"].tolist(), "V": o["V"].tolist(), "J": o["J"], "light": {k: o[k] for k in ("light d", "light u", "light e", "light H_u")}, "masses": {k: s[s > 1e-9].tolist() for k, s in spectrum(m, v, g).items()}, "forces": row}
    best = {x: (tied(x), tied(x, susy=3000.)) for x in (1., 2., 3., 4.)}
    print("best case with the top kept (miss beyond 0.3; superpartners at M_Z, 3 TeV):", best)
    out["best case with the top kept"] = best
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"))
