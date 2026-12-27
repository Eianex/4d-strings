# ruff: noqa: E501
r"""Superpartner scale of every hidden group that the axion allows, against the forces and the Higgs mass, before any content (task hidden-index, question 2).

Condensate.  Level k, dual Coxeter number C, n_j pairs of mass c_j M_s (m / M_s)^j with m = m_3/2 = m_S:
    m = F(x) prod_j (c_j (m / M_s)^j)^(n_j / C),   F = C0 (C / 2) exp(-2 pi k x / C) M_P / sqrt(x / 2 pi)      (hidden_condense_min.single without the constant W0, which class 0 forbids)
    ->  m / M_s = (F / M_s)^(C / C_eff) prod c_j^(n_j / C_eff),   C_eff = C - sum j n_j :  the exponent is 2 pi x / r with r = C_eff / k, the number that the axion fixes modulo (order of t) / k.
Forces.  At given (x, m_S) the heavy pairs must supply the three missing numbers.  `need`: least sum of ln(M_s / m) over heavy pairs of the kinds Q, u, d, L, e (any number), error EPS allowed in every
1/alpha, divided by ln 100: the number of pairs at 0.01 M_s.  No content is used.  Then the 838 stored lists of pairs, floors 1e-2 and 1e-3, with the closed form of high_scale_forces.
Race.  Two condensates balance only if they are equal in size, so m_S lies on the curve of the smaller r; `ratio` gives the product of hidden masses that the slower group must have.
Run: python FILE OUT.json
"""

import json
import sys
from math import log, log10, pi

import high_scale_forces as f
import numpy as np
from hidden_condense_min import single
from scipy.optimize import linprog

f.SETS |= {"WW": {"(0, 0, 2, 0)": 1}, "ud": {"u": 1, "d": 1}}
XS = np.round(np.arange(3, 16.01, 0.1), 2)
HEAVY, EPS = ("Q", "u", "d", "L", "e"), 0.3
HIGGS = (3.3, 11.7)                                                             # log10 m_S for some tan(beta) >= 1 (high-scale)
# orders of t that keep mu out of W, and C_eff of colour, by pattern
big_scale = f.big
CASES = {"Q": (3,), "ud": (3,), "Le": (2, 3, 6), "WW": (2, 3, 6), "none": (2, 4)}
C3 = {"Q": 1, "ud": 1, "Le": 3, "WW": 3, "none": 3}


def scale(x, k, cox, n=0, c=1.0, j=1, p=1.0):
    """m_S in GeV; n pairs of mass c M_s (m / M_s)^j; p multiplies F (heavy hidden masses, power 1/C included)."""
    eff, M = cox - j * n, f.big(x)
    assert eff > 0
    return M * (single(x, k, cox)[1] / (4 * pi * k * x / cox) * p / M) ** (cox / eff) * c ** (n / eff)


def beta_all():
    return np.array([f.beta(h) for h in HEAVY]).T


def need(x, ms, light, eps=EPS):
    """(sum of logarithms / ln 100, {kind: pairs at 0.01}) or None."""
    i, j = int(np.argmin(abs(f.X - x))), log10(ms)
    if not f.LOGS[0] <= j <= f.LOGS[-1]:
        return None
    q = f.left(light)[:, i]
    q = np.array([np.interp(j, f.LOGS, q[:, a]) for a in range(3)])
    a = beta_all() / 2 / pi * log(100)
    s = linprog(np.ones(len(HEAVY)), A_ub=np.r_[a, -a], b_ub=np.r_[q + eps, eps - q], bounds=[(0, None)] * len(HEAVY), method="highs")
    return None if s.status else (s.fun, {h: round(float(v), 1) for h, v in zip(HEAVY, s.x, strict=True) if v > 0.05})


def curve(light, k, cox, n=0, c=1.0, p=1.0):
    """Cheapest point of the curve m_S(x), inside the Higgs window: {x, log10 m_S, pairs at 0.01}."""
    best = None
    for x in XS:
        m = scale(x, k, cox, n, c, p=p)
        if HIGGS[0] <= log10(m) <= HIGGS[1] and (z := need(x, m, light)) and (best is None or z[0] < best["pairs at 0.01"]):
            best = {"x": float(x), "log10 m_S": round(log10(m), 1), "pairs at 0.01": round(z[0], 1), "which": z[1]}
    return best


def stored(light, k, cox, n=0, c=1.0, cs=None, floors=(1e-2, 1e-3)):
    """How many stored lists of pairs meet the forces on the curve, inside the Higgs window; for each floor (number, of, range of log10 m_S)."""
    pts = [(int(np.argmin(abs(f.X - x))), m) for x in XS if HIGGS[0] <= (m := log10(scale(x, k, cox, n, c))) <= HIGGS[1]]
    q = np.array([[np.interp(m, f.LOGS, f.left(light)[:, i, a]) for a in range(3)] for i, m in pts])
    out = {}
    for fl in floors:
        ok, of, ms = [], 0, []
        for key, pairs in cs.items():
            p = dict(pairs)
            if light == "WW":
                p = {("(0, 0, 2, 0)" if z == "W" else z): v for z, v in p.items()}
            g = take(p, light, fl)
            if g is None:
                continue
            of += 1
            if not len(q):
                continue
            nn = f.normals(sorted({z for z, *_ in g}))
            v = q @ nn.T
            for z, m, w in g:
                v = v - np.maximum(0, nn @ f.beta(z)) * m * -log(w) / 2 / pi
            good = np.flatnonzero(v.max(1) <= EPS)
            if len(good):
                ok.append(key)
                ms += [pts[i][1] for i in good]
        out[f"{fl:g}"] = {"contents": len(ok), "of": of, "log10 m_S": [round(min(ms), 1), round(max(ms), 1)] if ms else None, "keys": ok if len(ok) <= 40 else None}
    return out


def take(p, light, fl):
    p = dict(p)
    for z, n in f.SETS[light].items():
        p[z] = p.get(z, 0) - n
        if p[z] < 0:
            return None
    return [(z, n, fl) for z, n in p.items() if n]


def ratio(x, one, two):
    """F_two / F_one at x for (k, C) pairs: how much smaller than one the product of hidden masses (power 1/C) of the slower group must be; log10."""
    return round(log10(single(x, *two)[1] * two[1] / two[0] / (single(x, *one)[1] * one[1] / one[0])), 1)


def main(out):
    res, cs = {"note": __doc__, "sensitivity": {}, "table": [], "race": {}}, f.contents()
    for r in (0.5, 1.5, 2, 2.5, 3, 3.5, 5, 6, 8):
        res["sensitivity"][str(r)] = round(2 * pi / r / log(10), 2)
    print("decades of m_S per unit of x", res["sensitivity"])
    for light, orders in CASES.items():
        for k in (1, 2, 3, 4):
            for eff in range(1, 13):
                good = [n for n in orders if (n % 2 == 1 or k % 2 == 0) and ((eff - k // 2 * C3[light]) % n == 0 if k % 2 == 0 else (2 * eff - k * C3[light]) % n == 0)]
                if not good or eff / k > 8:
                    continue
                pts = {str(x): round(log10(scale(x, k, eff)), 1) for x in (4, 6, 8, 10, 12, 14)}
                row = {"light": light, "level": k, "C_eff": eff, "r": eff / k, "orders of t": good, "log10 m_S of the pure group at x": pts, "cheapest": curve(light, k, eff)}
                if row["cheapest"]:
                    row["stored lists"] = stored(light, k, eff, cs=cs)
                    if eff + 1 < 13:
                        row["one more light pair, c = 0.1, 1, 10"] = [curve(light, k, eff + 1, 1, c) for c in (0.1, 1.0, 10.0)]
                res["table"].append(row)
                print({a: b for a, b in row.items() if a != "stored lists"}, {a: {q: z for q, z in b.items() if q != "keys"} for a, b in row.get("stored lists", {}).items()}, flush=True)
    for x in (4, 6, 8, 10, 12):
        res["race"][str(x)] = {"SU(2)_1 with SU(5)_1": ratio(x, (1, 2), (1, 5)), "SU(5)_1 with SU(8)_1": ratio(x, (1, 5), (1, 8)), "SU(3)_1 with SU(6)_1": ratio(x, (1, 3), (1, 6)), "SU(3)_2 with SU(5)_2": ratio(x, (2, 3), (2, 5)), "SU(3)_2 with SU(7)_2": ratio(x, (2, 3), (2, 7))}
    print(res["race"])
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(sys.argv[1])
