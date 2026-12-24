# ruff: noqa: E501
"""Forces with superpartners at 1e3, 1e10 and 1e12 GeV, copy by copy (task wide-tests, last table).

One loop, no string thresholds, k = (2, 2, 10/3), inputs of a2cubed_rank_tests.py (712eb02b). A natural copy weighs UNIT eps^k, with UNIT = 1/sqrt(alpha') = 1.4e18 GeV
(correction of the units, a2cubed-28-qqql 1b8f1657; the unification scale M_s = 5.27e17 g_st GeV stays), one eps in [EMIN, 0.5]; above M_s it counts for nothing. It stays above
their floor and above the superpartners; a chosen or massless copy takes any mass above its floor: fermions at that mass, scalars not below the superpartners.
Least number of chosen copies (massless ones included) for a miss <= 0.5 in 1/alpha, 5 <= 1/alpha_st <= 25.
"""

import itertools
import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

UNIT = 1.4e18  # GeV
TYPE = {v: k for k, v in rt.NAME.items()} | {"6": (2, 0, 0, -2)}


def miss(orders, chosen, ms_susy, emin=0.05, cells=np.arange(6.0, 25, 2.0), low=(), unit=UNIT):
    """(least miss, point). orders: natural copies {type: [k]}; chosen: tuple of types; ms_susy: a number or several to choose from."""
    if not np.isscalar(ms_susy):
        return min((miss(orders, chosen, m, emin, cells, low, unit) for m in ms_susy), key=lambda b: b[0])
    best = (99.0, None)
    for x0, small in itertools.product(cells, (False, True)):
        ms = 5.27e17 * sqrt(4 * pi / x0)
        ls, de = log(ms / ms_susy), log((unit or ms) / ms)  # a natural copy has log(M_s / M) = k E - de, or 0
        r = rt.INV - rt.SM * log(ms / rt.MZ) / 2 / pi - rt.SUSY * ls / 2 / pi
        top = min([log(1 / emin), *((min(ls, log(ms / dict(low).get(t, rt.floor(t, False)))) + de) / max(ks) for t, ks in orders.items() if ks)])
        lo = log(2) if small else max(log(2), de)
        if small:  # copies of order 1 above M_s
            top = min(top, de)
        if top < lo or (small and de <= log(2)):
            continue
        for light in itertools.product((0, 1), repeat=len(chosen)):  # 1: fermions below the superpartners
            n = len(chosen)
            a, b, bnd = np.zeros((3, n + 3)), r.copy(), []
            for i, (t, u) in enumerate(zip(chosen, light, strict=True)):
                cap = log(ms / dict(low).get(t, rt.floor(t, False)))
                if u:
                    if cap <= ls:
                        break
                    a[:, i] = 2 / 3 * rt.db(t) / 2 / pi
                    b = b - rt.db(t) / 3 * ls / 2 / pi
                    bnd.append((ls, cap))
                else:
                    a[:, i] = rt.db(t) / 2 / pi
                    bnd.append((0, min(cap, ls)))
            else:
                for t, ks in orders.items():
                    ks = [k for k in ks if not (small and k == 1)]
                    a[:, n] += rt.db(t) * sum(ks) / 2 / pi
                    b = b + rt.db(t) * de * len(ks) / 2 / pi
                a[:, n + 1] = rt.K
                m = np.zeros((3, n + 3))
                m[:, -1] = 1
                s = linprog(np.eye(n + 3)[-1], np.vstack([a - m, -a - m]), np.r_[b, -b], bounds=[*bnd, (lo, top), (x0 - 1, x0 + 1), (0, None)], method="highs")
                if s.status == 0 and s.x[-1] < best[0] - 1e-9:
                    best = float(s.x[-1]), {"1/alpha_st": round(float(s.x[n + 1]), 2), "eps": round(float(np.exp(-s.x[n])), 3), "superpartners": f"{ms_susy:.0e}",
                                            "chosen (GeV)": [f"{rt.name(t)} {ms * np.exp(-v):.1e}" for t, v in zip(chosen, s.x, strict=False)]}  # fmt: skip
    return best


def least(orders, ms_susy, most=4, goal=0.5, **kw):
    """orders: {type: [k or None]}. Best miss for each number of chosen copies, up to the first that reaches the goal."""
    light = tuple(t for t, ks in orders.items() for k in ks if k is None)
    nat = {t: [k for k in ks if k is not None] for t, ks in orders.items()}
    out = {}
    for n in range(len(light), most + 1):
        copies = sorted({(t, k) for t, ks in nat.items() for k in ks})
        best = (99.0, None)
        for c in itertools.combinations_with_replacement(copies, n - len(light)):
            if any(nat[t].count(k) < c.count((t, k)) for t, k in c):
                continue
            o = {t: list(ks) for t, ks in nat.items()}
            for t, k in c:
                o[t].remove(k)
            best = min(best, miss(o, (*light, *(t for t, _ in c)), ms_susy, **kw), key=lambda b: b[0])
        out[n] = round(best[0], 2), best[1]
        if best[0] <= goal:
            break
    return out


SETS28 = {
    "28, light_higgs_46": {"d": [1, 1, 1, 1, 2, 2, 3, 3, 4], "L": [1, 1, 1, 1, 1, 2, 3, 5], "e": [1, 1, 2, 2, 2, 3, 3], "6": [5], "W": [6]},
    "28, parity_light_higgs_31": {"d": [1, 1, 2, 2, 3, 3, 5, 5, 8], "L": [1, 1, 1, 3, 3, 3, 4, 5], "e": [1, 1, 2, 2, 3, 3, 5], "6": [5], "W": [8]},
}


def main(out, *files):
    todo = dict(SETS28)
    for f in files:
        with open(f, encoding="utf8") as fo:
            for r in map(json.loads, fo):
                for n, e in enumerate(r.get("sets", [])):
                    todo[f"{f.split('/')[-1]} {r['model']} set {n}"] = e["orders"]
    res = {}
    for name, o in todo.items():
        o = {TYPE.get(t) or tuple(int(v) for v in t.strip("()").split(",")): ks for t, ks in o.items()}
        res[name] = {f"{m:.0e}": least(o, m, 3) for m in (1e3, 1e10, 1e12)} | {"1e3 to 1e4": least(o, (1e3, 3e3, 1e4), 3)}
        print(name, json.dumps(res[name]), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=0)
            fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
