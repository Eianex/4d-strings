"""S5c, point 3 of s5c-joint: the three forces as a function of the leftover masses.

`rebuild`  the stored results of s5c-joint do not keep the pair masses. They enter only through
           s_D = sum ln(M/m) of the D-d^c pairs, s_H of the H_u-L pairs and the hidden 3 3bar mass.
           The three are fitted to six stored numbers of each draw.
`patterns` the 27 patterns of octets, triplets and (3,2) pair at 1/3, 1, 3 of m_S.
`table`    misses of 1/alpha_1, 1/alpha_3 and m_S on a grid of c = shift of (1/alpha_1, 1/alpha_2,
           1/alpha_3) at m_S; any set of masses near m_S acts through c alone. Saved for `Forces`.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE JOINT.json     (JOINT.json:
     data/e6_s5c_joint.json of s5c-joint 3c518d02)
"""

import itertools
import json
import math
import sys
from pathlib import Path

import e6_high_scale as hs
import e6_v18_forces as vf
import numpy as np
from e6_six_couplings import FACTORS, balance
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_s5c_soft_forces.json"
UNIT = 5.27 / 12.2
OCTETS = (3, 3**.5, 1, 3**-.5, 1 / 3)
CORNER = {"octet 1": 1., "octet 2": 1., "triplet 1": 1 / 3, "triplet 2": 1 / 3, "(3,2) pair": 3.}


def state(x):
    """Stand-in for the pair masses: one D and one H_u-L pair with the same logarithms."""
    return {"masses": {"D": [UNIT * math.exp(-x[0])], "H": [UNIT * math.exp(-x[1])]},
            "hidden 3 3bar": math.exp(x[2])}


def rebuild(draw, d):
    """Three unknowns, six stored numbers: two misses with equal masses; m_S, g_st and two misses
    at the best corner (octets one of OCTETS, not stored: the best fit tells)."""
    best = None
    for a in OCTETS:
        corner = CORNER | {"octet 1": a, "octet 2": a}

        def f(x, corner=corner):
            r, s = balance(state(x), d), balance(state(x), d, corner)
            if r is None or s is None:
                return np.full(6, 9.)
            return np.array([
                r["miss 1/alpha_1"] - draw["misses, equal masses"][0],
                r["miss 1/alpha_3"] - draw["misses, equal masses"][1],
                s["miss 1/alpha_1"] - draw["misses, best corner"][0],
                s["miss 1/alpha_3"] - draw["misses, best corner"][1],
                math.log(s["m_S"] / draw["m_S"]), 10 * math.log(s["g_st"] / draw["g_st"])])
        s = least_squares(f, [20., 20., -6.], diff_step=1e-2, x_scale=[3, 3, 1], xtol=1e-5,
                          max_nfev=12)
        if best is None or s.cost < best[2]:
            best = s.x, s.fun, s.cost, a
        if s.cost < 1e-7:
            break
    return best


class Forces:
    """Misses and m_S from the masses of the particles over m_3/2 (one-loop logarithms at m_S)."""

    def __init__(self, path=OUT):
        d = json.loads(Path(path).read_text())
        self.grid = [np.array(x) for x in d["grid"]]
        self.f = [RegularGridInterpolator(self.grid, np.array(t, float), bounds_error=False,
                                          fill_value=None) for t in d["table"]]

    def __call__(self, c):
        """c (..., 3) -> (draws, ..., 3): miss 1/alpha_1, miss 1/alpha_3, m_S / 1e10 GeV."""
        return np.array([f(c) for f in self.f])


def main(path):
    c3 = json.loads(Path(path).read_text())["candidate 3"]
    d, out = c3["thresholds"], {"thresholds": c3["thresholds"], "draws": [], "patterns": []}
    vf.content(0)
    xs = []
    for draw in c3["verdict"]["draws"]:
        x, err, _, octets = rebuild(draw, d)
        xs.append(x)
        now = balance(state(x), d, CORNER)
        rows = []
        for y in FACTORS:
            r = balance(state(x), d, y)
            rows.append([*list(y.values())[::2], r["miss 1/alpha_1"], r["miss 1/alpha_3"],
                         r["m_S"]])
        ok = [r[:3] for r in rows if max(abs(r[3]), abs(r[4])) < 2]
        corner = min(rows, key=lambda r: max(abs(r[3]), abs(r[4])))
        out["draws"].append({"s_D, s_H, ln hidden mass": x, "residuals": err,
                             "octets there": octets, "m_S": draw["m_S"],
                             "stored best corner": draw["misses, best corner"],
                             "best of the 27 here": corner, "triplets 1/3, pair 3": [
                                 now["miss 1/alpha_1"], now["miss 1/alpha_3"]],
                             "pass": len(ok), "which": ok})
        out["patterns"].append(rows)
        print(json.dumps(out["draws"][-1], default=lambda y: np.asarray(y).tolist()), flush=True)
    a = np.array([[hs.PART[k] for k in ("octet 1", "triplet 1", "(3,2) pair")]])[0]
    print("shift of 1/alpha per e-fold:", (a * [[2], [2], [1]] / 2 / math.pi).round(4).tolist())
    # c_3 moves only 1/alpha_3; c_1 and c_2 also m_S
    out["grid"] = [np.linspace(-4, 2, 7), np.linspace(-4, 2, 7), np.linspace(-6, 3, 7)]
    out["table"] = []
    names = ("squarks, sleptons", "octet 1", "triplet 1")
    m = np.array([hs.PART[k] for k in names]).T / 2 / math.pi
    for x in xs:
        t = np.full((7, 7, 7, 3), np.nan)
        for i in itertools.product(range(7), repeat=3):
            c = np.array([out["grid"][k][i[k]] for k in range(3)])
            f = dict(zip(names, np.exp(np.linalg.solve(m, c)), strict=True))
            if r := balance(state(x), d, f):
                t[i] = r["miss 1/alpha_1"], r["miss 1/alpha_3"], r["m_S"] / 1e10
        out["table"].append(np.round(t, 5))
        print("table", np.isnan(t).mean(), flush=True)
    text = json.dumps(out, default=lambda y: np.asarray(y).tolist())
    OUT.write_text(text.replace("NaN", "null") + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
