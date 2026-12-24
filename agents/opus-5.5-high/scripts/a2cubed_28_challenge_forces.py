# ruff: noqa: E501
"""Content 28: how heavy can the superpartners be if the three forces meet? One loop plus string thresholds.

At one loop only the sum of the logarithms of the copies of a type enters, so "one mass per copy" is a linear
programme in the sums S_t = sum over copies of ln(M_s / M) / 2 pi, 0 <= S_t <= n_t ln(M_s / floor) / 2 pi.
Data: e6_dot_three_forces.py; thresholds Delta / k of local-a2cubed-thresholds (c855de88).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import json
from math import log, pi

import a2cubed_28_challenge_rules as ru
import e6_dot_three_forces as f
import numpy as np
from scipy.optimize import linprog

K = np.array([2, 2, 10 / 3])
DELTA = K * np.array([-7.20075, -7.66285, -6.89058])
SUSY = np.array([float(sum(d[i] for d in f.SPART.values())) for i in range(3)])
# per copy: (db3, db2, dbY), copies. Under the matter parity 2 of the 9 colour-triplet pairs are odd (like the families)
# and 7 even (like a Higgs triplet: they couple to Q Q and to Q L, and exchange of one gives Q Q Q L).
TYPES = {"d odd": ((1, 0, 2 / 3), 2), "d even": ((1, 0, 2 / 3), 7), "six": ((5, 0, 4 / 3), 1), "W3": ((0, 2, 0), 1),
         "L": ((0, 1, 1), 8), "e": ((0, 0, 2), 7)}


ORDERS = (2, 20)  # d odd, d even: least total order of a full pairing among the parity-even fields


def target(x, m_s):
    m = f.ms(x)
    return f.INV - DELTA / 4 / pi - f.SM * log(m / f.MZ) / 2 / pi - K * x - SUSY * log(m / m_s) / 2 / pi


def fit(x, m_s, floor, cost=None):
    """Exact solution (sums S_t) with the least cost, or None."""
    m, r = f.ms(x), target(x, m_s)
    a = np.array([d for d, _ in TYPES.values()], float).T
    hi = [n * log(m / max(min(floor[t], m), 1e3)) / 2 / pi for t, (_, n) in TYPES.items()]
    s = linprog(np.zeros(len(TYPES)) if cost is None else cost, A_eq=a, b_eq=r, bounds=[(0, h) for h in hi], method="highs")
    return s.x if s.status == 0 else None


def window(floor, least=None):
    """Range of log10 m_S over exact fits with 1e3 <= m_S <= M_s, and x where the top is reached. m_S is a variable."""
    out, low = [], [0.0] * len(TYPES) if least is None else [least[t] for t in TYPES]
    for x in np.arange(4, 25, 0.05):
        m = f.ms(x)
        a = np.array([d for d, _ in TYPES.values()] + [SUSY], float).T
        top = log(m / 1e3) / 2 / pi
        hi = [n * log(m / max(min(floor[t], m), 1e3)) / 2 / pi for t, (_, n) in TYPES.items()]
        c = np.r_[np.zeros(len(TYPES)), 1.0]
        s = [linprog(z * c, A_eq=a, b_eq=target(x, m), bounds=[*((a, h) for a, h in zip(low, hi, strict=True)), (0, top)],
                     method="highs") for z in (1, -1)] if all(h >= a for a, h in zip(low, hi, strict=True)) else []
        if not s:
            continue
        if s[0].status == 0:
            out += [((log(m) - 2 * pi * y.x[-1]) / log(10), x) for y in s]
    return out


def natural(lowest=1e15):
    """Exact fits with every type at or below M_s v^k: geometric mean of the masses of each type, least extra logs."""
    k = {"d odd": ORDERS[0], "d even": ORDERS[1], "six": 3, "W3": 5, "L": 17, "e": 14}
    a, out = np.array([d for d, _ in TYPES.values()], float).T, {}
    for v in (.3, .2):
        low = [k[t] * log(1 / v) / 2 / pi for t in TYPES]
        for g in (3.4, 6, 9, 10, 11, 12):
            best = None
            for x in np.arange(3, 25, .1):
                m = f.ms(x)
                hi = [n * log(m / (lowest if t == "d even" else 1e3)) / 2 / pi for t, (_, n) in TYPES.items()]
                if any(h < b for h, b in zip(hi, low, strict=True)):
                    continue
                s = linprog(np.ones(len(TYPES)), A_eq=a, b_eq=target(x, 10**g), bounds=[*zip(low, hi, strict=True)])
                if s.status == 0 and (best is None or s.fun < best[0]):
                    best = s.fun, x, s.x
            out[f"v {v}, m_S 1e{g}"] = best and {"x": round(float(best[1]), 1)} | {
                t: f"{f.ms(best[1]) * np.exp(-2 * pi * z / TYPES[t][1]):.1e}" for t, z in zip(TYPES, best[2], strict=True)}
            print("with orders", v, g, out[f"v {v}, m_S 1e{g}"], flush=True)
    return out


def main():
    out = {}
    all_ = dict.fromkeys(TYPES, 1e3)
    cases = {
        "colour >= 1e16 (as published)": all_ | {"d odd": 1e16, "d even": 1e16, "six": 1e16},
        "d odd free, d even and sextet >= 1e16": all_ | {"d even": 1e16, "six": 1e16},
        "d odd and sextet free, d even >= 1e16": all_ | {"d even": 1e16},
        "all >= 1e12 but d even >= 1e16": dict.fromkeys(TYPES, 1e12) | {"d even": 1e16},
        "all >= 1e10 but d even >= 1e16": dict.fromkeys(TYPES, 1e10) | {"d even": 1e16},
        "no floor": all_,
        "colour >= 1e16, sextet free": all_ | {"d even": 1e16, "d odd": 1e16},
    }
    for name, fl in cases.items():
        ok = window(fl)
        if not ok:
            out[name] = None
            print(name, "no fit")
            continue
        g = max(a for a, _ in ok)
        xs = [x for a, x in ok if a > g - 0.01]
        out[name] = {"log10 m_S": [round(float(min(a for a, _ in ok)), 2), round(float(g), 2)], "x at the top": round(float(xs[0]), 2)}
        print(name, out[name], flush=True)
    # every copy at or below M_s v^k, k = its order inside the 67 parity-even fields (least total order of a full pairing)
    k = {"d odd": ORDERS[0], "d even": ORDERS[1], "six": 3, "W3": 5, "L": 17, "e": 14}
    for v in (.3, .4, .5, .6, .7, .8):
        for tag, fl in (("d even >= 1e15", 1e15), ("d even >= 1e13", 1e13), ("no floor", 1e3)):
            ok = window(all_ | {"d even": fl}, least={t: n * log(1 / v) / 2 / pi for t, n in k.items()})
            r = [round(float(z([a for a, _ in ok])), 2) for z in (min, max)] if ok else None
            out[f"orders, v = {v}, {tag}"] = r
            print("masses at most M_s v^k, v =", v, tag, "log10 m_S", r, flush=True)
    # least total amount of light matter for each m_S
    rows = []
    for g in (4, 6, 8, 9, 10, 11, 12):
        best = None
        for x in np.arange(4, 25, 0.1):
            s = fit(x, 10.0**g, cases["d odd and sextet free, d even >= 1e16"], np.ones(len(TYPES)))
            if s is not None and (best is None or s.sum() < best[0]):
                m = f.ms(x)
                best = s.sum(), x, {t: [round(float(v), 3), f"{m * np.exp(-2 * pi * v):.1e}"]
                                    for t, v in zip(TYPES, s, strict=True) if v > 1e-6}
        rows.append([g, best and [round(float(best[1]), 2), best[2]]])
        print(f"m_S 1e{g}: least light matter (sum of logs / 2 pi, mass if one copy carries it all):", rows[-1][1])
    out["least matter"] = rows
    out["masses with orders"] = natural()
    ru.DATA.joinpath("a2cubed_28_challenge_forces.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
