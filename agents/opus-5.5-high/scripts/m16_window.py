# ruff: noqa: E501
r"""The window between forces and proton, before any vacuum (task m16).

One loop, light: three families, Higgs pair, one Q pair and the superpartners at m_S (one common scale).  Unknown: ln(1 / m) of every pair, in string scales.  Linear programme of m15_physics_floor.py with m_S up to 1e14 GeV, which that table did not try.
window    for each content: least largest error of 1/alpha, dangerous d pairs above FLOOR_D, every other pair above FLOOR
points    at solved points (m16_joint.py files): what S_d still lacks, S_X = sum ln(1 / m), and what the life of the proton still allows on the dangerous pairs, n ln(life / limit) / 4  (amplitude ~ 1 / M^2, life ~ M^4)
Run: python FILE FLOOR.json OUT.json [JOINT.json ...]      FLOOR.json = data/m15_physics_floor.json
"""

import json
import sys

import numpy as np
from m15_physics_floor import PAIRS, miss

LIMIT = {"p to e pi0": 2.4e34, "p to nu K": 5.9e33}
SCALES = (3e3, 1e4, 1e6, 1e8, 1e10, 1e12, 1e14)


def lacks(o):
    """At a point of m16_joint.py: needed S_d from  S_d + S_u - S_L - S_Q - 2 S_W + 3 S_8 = 1.167 l + 8.08, the S, and the room of the proton."""
    r = o["report"]
    s = {k: float(-np.log(np.array(v)).sum()) for k, v in r["masses"].items() if v}
    ell = np.log(5.27e17 * np.sqrt(4 * np.pi / o["x"]) / o["m_S"])
    g = lambda k: s.get(k, 0.0)  # noqa: E731
    need = 1.167 * ell + 8.08 - g("u") + g("L") + g("Q") + 2 * g("W") - 3 * g("8")
    worst = {c: min(v["years"][k] / LIMIT[k] for k in v["years"]) for c, v in r["proton"].items()}
    room = sum(len(r["proton"][c]["masses"]) * np.log(w) / 4 for c, w in worst.items())
    w = lambda z: round(float(z), 1)  # noqa: E731
    return {"start": o["start"], "F and D": o["F and D"], "miss": w(np.abs(o["forces"]).max()), "m_S": float(f"{o['m_S']:.1e}"), "S_d": w(g("d")), "S_L": w(g("L")), "S_e": w(g("e")), "S_e wanted if only d, L, e": w(3.333 * ell - 69.8), "S_d wanted": w(need), "S_d lacks": w(need - g("d")), "proton allows": w(room), "life / limit": {c: float(f"{v:.1e}") for c, v in worst.items()}, "yukawas": r["yukawas"], "largest vev": round(r["largest vev"], 2)}


def main(floor, out, *joint):
    res = {"window": [], "points": {}}
    d = json.load(open(floor))
    rows = d if isinstance(d, list) else next(v for v in d.values() if isinstance(v, list) and v and "dangerous d pairs" in v[0])
    for r in rows:
        ps = [("d", r["dangerous d pairs"], True)] + [(k, n, False) for k, n in r["other pairs"].items()]
        o = {"key": r["key"], "pairs": ps, "miss by m_S": {}}
        for f, g in ((1e-3, 1e-2), (1e-3, 1e-3), (1e-2, 1e-2)):
            o["miss by m_S"][f"others above {f:.0e}, dangerous above {g:.0e}"] = {f"{m:.0e}": float(f"{np.ravel(miss(f, g, m, ps))[0]:.2g}") for m in SCALES}
        res["window"].append(o)
        print(r["key"], ps, o["miss by m_S"], flush=True)
    for f in joint:
        q = json.load(open(f))
        res["points"][f.split("/")[-1]] = [lacks(o) for o in q["points"] if "report" in o]
        for o in res["points"][f.split("/")[-1]]:
            print(q["key"], o)
    json.dump(res, open(out, "w"), indent=0)


assert PAIRS
if __name__ == "__main__":
    main(*sys.argv[1:])
