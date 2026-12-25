# ruff: noqa: E501
"""One-loop forces with an SU(2)_R x U(1)_X broken at v_R (task light-vector). Data and M_s of a2cubed_rank_tests.py.

Below v_R: Standard Model + superpartners. Above: SU(3) x SU(2) x SU(2)_R x U(1)_X with full doublets, 1/alpha_Y = 1/alpha_R + 1/alpha_X, levels 2 and
k_Y - 2 = 4/3. Only that sum enters, and the step at v_R is Delta b_Y = -6 (vectors) + 2 (the e pair inside chi, chi'). Copies weigh g_st 1.22e18 GeV eps^k (one eps
for all, never more than M_s) or v_R eps^k. Linear program in the logarithms on a grid of 1/alpha_st and eps. Run: python FILE  (table of the report)
"""

import itertools
import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import light_vector_lib as lv
import numpy as np
from scipy.optimize import linprog

T = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6), "8": (1, 1, 0, 0), "W": (0, 0, 2, 0), "6": (2, 0, 0, -2)}
VEC = {"e": -2 * rt.db(T["e"]), "u": -2 * rt.db(T["u"])}
EPS = (0.05, 0.5)


def fit(pairs, vector=None, low=(), tuned=(), susy=(1e3, 1e4), vr=None, floor=1e3, eps=EPS, xs=None, string=1.22e18):
    """(least miss, x, eps, v_R, tuned masses, susy). pairs: [(type, k)] with mass min(M_s, g_st string eps^k): vevs are in units of 1/sqrt(alpha'),
    unification at M_s; low: [(type, k)] at v_R eps^k; tuned: indices of pairs with a free mass. eps on a grid of 12 values."""
    best = (99.0,)
    n = 3 + len(tuned)  # L_susy, L_vR, miss, tuned
    for x in np.arange(6, 25, 0.5) if xs is None else xs:
        ms = 5.27e17 * sqrt(4 * pi / x)
        top = log(ms / max(floor, susy[0]))
        if vector and vr is not None and not susy[0] <= vr <= ms:
            continue
        for e in np.geomspace(*eps, 12):
            r = rt.INV - rt.K * x - rt.SM * log(ms / rt.MZ) / 2 / pi
            a = np.zeros((3, n))
            a[:, 0] = rt.SUSY / 2 / pi
            ok = True
            for j, (t, k) in enumerate(pairs):
                if j in tuned:
                    a[:, 3 + tuned.index(j)] = rt.db(T[t]) / 2 / pi
                else:
                    m = max(0.0, k * log(1 / e) - log(string * sqrt(4 * pi / x) / ms))
                    ok &= m <= top
                    r = r - m * rt.db(T[t]) / 2 / pi
            if not ok:
                continue
            if vector:
                a[:, 1] += VEC[vector] / 2 / pi
            deep = 0.0
            for t, k in low:
                a[:, 1] += rt.db(T[t]) / 2 / pi
                r = r - k * log(1 / e) * rt.db(T[t]) / 2 / pi
                deep = max(deep, k * log(1 / e))
            up, dn = a.copy(), -a
            up[:, 2] = dn[:, 2] = -1
            bd = [(log(ms / susy[1]), log(ms / susy[0])), ((0, top - deep) if vr is None else (log(ms / vr),) * 2) if vector else (0, 0), (0, None)] + [(0, top)] * len(tuned)
            if vector and (bd[1][1] < bd[1][0] or bd[1][0] > top - deep):
                continue
            s = linprog([0, 0, 1] + [0] * len(tuned), A_ub=np.vstack([up, dn]), b_ub=[*r, *(-r)], bounds=bd, method="highs")
            if s.status == 0 and s.fun < best[0]:
                m = [float(f"{ms * np.exp(-v):.2e}") for v in s.x]
                best = float(round(s.fun, 3)), float(x), round(float(e), 3), m[1] if vector else None, dict(zip([f"{pairs[j][0]}{pairs[j][1]}" for j in tuned], m[3:], strict=True)), m[0]
    return best


def window(goal=0.5, **kw):
    """Range of v_R with a miss below the goal, on a grid of half a decade."""
    ok = [v for v in 10 ** np.arange(8, 15, 0.5) if fit(vr=v, xs=np.arange(8, 18, 1.0), **kw)[0] <= goal]
    return (float(f"{min(ok):.1e}"), float(f"{max(ok):.1e}")) if ok else None


def least_tuned(pairs, most=2, goal=0.5, **kw):
    """Least number of copies with a free mass, besides v_R."""
    out = {}
    for n in range(most + 1):
        seen, best = set(), (99.0,)
        for c in itertools.combinations(range(len(pairs)), n):
            key = tuple(sorted(pairs[i] for i in c))
            if key in seen:
                continue
            seen.add(key)
            f = fit(pairs, tuned=c, xs=np.arange(6, 20, 2.0), **kw)
            best = min(best, f, key=lambda z: z[0])
        out[n] = best
        if best[0] <= goal:
            break
    return out


def expand(**kw):
    return [(t, k) for t, ks in kw.items() for k in ks]


C28 = expand(d=[1, 1, 2, 2, 3, 3, 5, 5, 8], L=[1, 1, 1, 3, 3, 3, 4, 5], e=[1, 1, 2, 2, 3, 3, 5]) + [("6", 5), ("W", 8)]


def main(path):
    with open(path, encoding="utf8") as fo:
        sets = json.load(fo)
    for s in (("1 to 10 TeV", (1e3, 1e4)), ("1e10", (1e10, 1e10)), ("1e12", (1e12, 1e12))):
        for r in sets:
            p, w = [tuple(v) for v in r["pairs"]], [tuple(v) for v in r["low"]]
            kw = {"pairs": p, "vector": r["vector"], "low": w, "susy": s[1]}
            print(s[0], r["name"], "| v_R at M_s:", fit(p, None, [], susy=s[1])[0], "| v_R free:", fit(**kw), "| window of v_R:", window(**kw), flush=True)


if __name__ == "__main__":
    lv.guard()
    main(*sys.argv[1:])
