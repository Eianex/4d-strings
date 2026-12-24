# ruff: noqa: E501
"""One-loop forces with an SU(2)_R x U(1)_X broken at v_R (task light-vector). Data and M_s of a2cubed_rank_tests.py.

Below v_R: Standard Model + superpartners. Above: SU(3) x SU(2) x SU(2)_R x U(1)_X with full doublets, 1/alpha_Y = 1/alpha_R + 1/alpha_X, levels 2 and
k_Y - 2 = 4/3. Only that sum enters, and the step at v_R is Delta b_Y = -6 (vectors) + 2 (the e pair inside chi, chi'). Copies weigh M_s eps^k (one eps for all) or
v_R eps^k. Linear program in the logarithms on a grid of 1/alpha_st. Run: python FILE  (table of the report)
"""

import itertools
import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

T = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6), "8": (1, 1, 0, 0), "W": (0, 0, 2, 0), "6": (2, 0, 0, -2)}
VEC = {"e": -2 * rt.db(T["e"]), "u": -2 * rt.db(T["u"])}
EPS = (0.05, 0.5)


def fit(pairs, vector=None, low=(), tuned=(), susy=(1e3, 1e4), vr=None, floor=1e3, eps=EPS, xs=None):
    """(least miss, x, eps, v_R, tuned masses, susy). pairs: [(type, k)]; low: [(type, k)] at v_R eps^k; tuned: indices of pairs with a free mass."""
    best = (99.0,)
    n = 4 + len(tuned)  # L_susy, log 1/eps, L_vR, miss, tuned
    for x in np.arange(5.5, 25, 0.25) if xs is None else xs:
        ms = 5.27e17 * sqrt(4 * pi / x)
        r = rt.INV - rt.K * x - rt.SM * log(ms / rt.MZ) / 2 / pi
        a = np.zeros((3, n))
        a[:, 0] = rt.SUSY / 2 / pi
        for j, (t, k) in enumerate(pairs):
            if j in tuned:
                a[:, 4 + tuned.index(j)] = rt.db(T[t]) / 2 / pi
            else:
                a[:, 1] += k * rt.db(T[t]) / 2 / pi
        if vector:
            a[:, 2] += VEC[vector] / 2 / pi
        for t, k in low:
            a[:, 2] += rt.db(T[t]) / 2 / pi
            a[:, 1] += k * rt.db(T[t]) / 2 / pi
        up, dn = a.copy(), -a
        up[:, 3] = dn[:, 3] = -1
        A, b = [*up, *dn], [*r, *(-r)]
        top = log(ms / max(floor, susy[0]))
        rows = [(1, k) for j, (_, k) in enumerate(pairs) if j not in tuned]
        for _, k in rows:  # a heavy copy stays above the superpartners
            v = np.zeros(n)
            v[1] = k
            A.append(v)
            b.append(top)
        for _, k in low:
            v = np.zeros(n)
            v[1], v[2] = k, 1
            A.append(v)
            b.append(top)
        bd = [(log(ms / susy[1]), log(ms / susy[0])), (log(1 / eps[1]), log(1 / eps[0])),
              ((0, top) if vr is None else (log(ms / vr),) * 2) if vector else (0, 0), (0, None)] + [(0, top)] * len(tuned)
        if vector and vr is not None and vr > ms:
            continue
        s = linprog([0, 0, 0, 1] + [0] * len(tuned), A_ub=np.array(A), b_ub=b, bounds=bd, method="highs")
        if s.status == 0 and s.fun < best[0]:
            m = [float(f"{ms * np.exp(-v):.2e}") for v in s.x]
            best = float(round(s.fun, 3)), float(x), round(float(np.exp(-s.x[1])), 3), m[2] if vector else None, dict(zip([f"{pairs[j][0]}{pairs[j][1]}" for j in tuned], m[4:], strict=True)), m[0]
    return best


def window(goal=0.5, **kw):
    """Range of v_R with a miss below the goal, on a grid of a quarter of a decade."""
    ok = [v for v in 10 ** np.arange(3, 18, 0.25) if fit(vr=v, **kw)[0] <= goal]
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
            f = fit(pairs, tuned=c, xs=np.arange(6, 20, 1.0), **kw)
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
    main(*sys.argv[1:])
