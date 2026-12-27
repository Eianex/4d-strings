# ruff: noqa: E501
r"""Forces of M15 = 3D9BBDB6B447 when the d pairs that exchange protons for leptons must stay heavy (task m15-physics).

By classes five of the six d pairs with mass from W couple to baryon and lepton number at once (class 0 with 2, or 2 with 0); one (class 1 with 1) does not.  Mass bound from p -> nu K+: M > sqrt(l l') 2.3e15 GeV.
Linear programme, one loop, no string thresholds: logarithms of all pair masses free between FLOOR and 1 string scale, the five dangerous ones between their own floor and 1; least largest error of 1/alpha.
Light: three families, Higgs pair, one Q pair at m_S.  Free masses: this is what charges allow, not what the vevs of a zero give.
With CACHE and PAIR (data/m15_physics_pair.json): the same for every content of pattern {Q} that keeps the light spectrum.
Run: python FILE OUT.json [CACHE.jsonl PAIR.json]
"""

import json
import sys

import numpy as np
from relations3_forces import INV, KIND, LEVEL, MZ, SM, SUSY, slope
from scipy.optimize import linprog

PAIRS = [("d", 5, True), ("d", 1, False), ("L", 4, False), ("e", 4, False), ("W", 1, False)]


def miss(floor, danger, ms, PAIRS=PAIRS):  # noqa: N803
    b = {k: np.array([float(z) for z in slope(k)]) / 2 / np.pi for k in KIND}
    best = (99.0,)
    for x in np.arange(1, 16.01, 0.1):
        big = 5.27e17 * np.sqrt(4 * np.pi / x)
        r = INV - SM * np.log(big / MZ) / 2 / np.pi - (SUSY / 2 / np.pi + b["Q"]) * np.log(big / ms) - x * LEVEL
        a = np.array([n * b[k] for k, n, _ in PAIRS]).T                         # error = r - sum n b log(1 / m)
        A = np.block([[-a, -np.ones((3, 1))], [a, -np.ones((3, 1))]])
        s = linprog(np.r_[np.zeros(len(PAIRS)), 1], A_ub=A, b_ub=np.r_[-r, r], bounds=[(0, -np.log(danger if d else floor)) for *_, d in PAIRS] + [(0, None)], method="highs")
        if s.status == 0 and s.fun < best[0]:
            best = round(float(s.fun), 3), round(float(x), 1), {f"{n} {k}{' (dangerous)' if d else ''}": float(f"{np.exp(-v):.1e}") for (k, n, d), v in zip(PAIRS, s.x, strict=False)}
    return best


def contents(cache, pair):
    from relations3_follow import pairs
    from relations3_order9 import D, E, L, Q, U

    name = {Q: "Q", U: "u", D: "d", L: "L", E: "e", (0, 0, 2, 0): "W", (1, 1, 0, 0): "8"}
    cs, out = {r["key"]: r for r in map(json.loads, open(cache))}, []
    for c in json.load(open(pair))["contents"]:
        key = "pattern, verdict, light states beyond the MSSM by class (fields minus partners)"
        if not any(k[1] == "light spectrum kept" and '"Q"' in k[0] for k in c[key]):
            continue
        n = {name[t]: v for t, v in pairs(cs[c["key"]]).items() if t in name}
        other = {str(t): v for t, v in pairs(cs[c["key"]]).items() if t not in name}
        n["Q"] = n.get("Q", 0) - 1
        bad = min(c["d pairs that couple to baryon and lepton number at once"])
        ps = [("d", bad, True), ("d", n.pop("d", 0) - bad, False), *((k, v, False) for k, v in n.items())]
        ps = [z for z in ps if z[1] > 0]
        out.append({"key": c["key"], "dangerous d pairs": bad, "other pairs": {k: v for k, v, d in ps if not d}, "not counted": other, "miss at 3 TeV, floors 1e-4, 1e-3, 1e-2, 1e-1": [miss(1e-4, f, 3e3, ps)[:2] for f in (1e-4, 1e-3, 1e-2, 1e-1)], "at 10 TeV": [miss(1e-4, f, 1e4, ps)[:2] for f in (1e-4, 1e-3, 1e-2, 1e-1)]})
        print(out[-1], flush=True)
    return out


def main(out, *files):
    res, rows = [], contents(*files) if files else []
    for ms in (3e3, 1e4, 1e6):
        for danger in (1e-4, 1e-3, 1e-2, 1e-1, 1.0):
            m = miss(1e-4, danger, ms)
            res.append({"m_S": ms, "floor of the five": danger, "miss": m[0], "x": m[1], "masses": m[2]})
            print(res[-1], flush=True)
    json.dump({"M15": res, "contents of pattern {Q}": rows}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
