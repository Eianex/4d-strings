# ruff: noqa: B023, E501, E741
r"""Which hidden groups fix the dilaton with a useful coupling and gravitino mass?  Backwards, on paper  (task dilaton-target)

Conventions of hidden_condense_min: x = 1/alpha of a level-one group at the string scale = 4 pi Re S, K = -ln(S + S*), Planck units.
Factor a: Coxeter number C, level k, r = C_eff / k; W_a = P_a C0 (C/2) exp(-2 pi x / r); P_a = prod (m / M_s)^(T/C), T = sum of the indices of its matter (a pair N + Nbar of SU(N): T = 1).
Race, r1 < r2: D_S W = 0 with opposite signs.  Two unknowns, two conditions: m_3/2 gives x, and x gives P2/P1.
Constant: D_S W = 0 with W0; |W0| in string units, and the number n of vevs of size eps with eps^n = |W0|.
Everything with an order-one prefactor is an order of magnitude.
Run: python FILE OUT.json
"""
import json
import sys
from math import exp, log, pi, sqrt

import numpy as np
from hidden_condense_min import MP, Dilaton, lifted, term
from hidden_scale_window import INV, MSSM, MZ, SM, miss, ms
from scipy.optimize import brentq

WINDOW = (1e9, 1e13)
WS = 5e17   # m_3/2 in GeV of |W| = 1 in string units, the translation of hidden-condense (order of magnitude)


def terms(g, P=1.0):
    C, k = g
    return term(P, k, C)


def needed(x, g1, g2):
    """P2 / P1 that puts the supersymmetric extremum of the race at x."""
    s = x / 4 / pi
    (A1, a1), (A2, a2) = terms(g1), terms(g2)
    return A1 * exp(-(a1 - a2) * s) * (2 * a1 * s + 1) / (A2 * (2 * a2 * s + 1))


def race(x, g1, g2, P1=1.0):
    """gravitino mass in GeV at that extremum."""
    s = x / 4 / pi
    (A1, a1), (_, a2) = terms(g1, P1), terms(g2)
    return A1 * exp(-a1 * s) * (a1 - a2) * 2 * s / (2 * a2 * s + 1) / sqrt(2 * s) * MP


def constant(x, g, P=1.0):
    """(gravitino mass in GeV, |W0| in string units)."""
    s = x / 4 / pi
    A, a = terms(g, P)
    return A * exp(-a * s) * 2 * a * s / sqrt(2 * s) * MP, A * exp(-a * s) * (1 + 2 * a * s) / sqrt(2 * s) * MP / WS


def solve(f, m, upper=1.0):
    return brentq(lambda x: log(f(x) / m), 0.5, 100 * upper)


def strong(x, g, P):
    """Lambda / M_s of the pure group left: exp(-2 pi x / (3 r)) P^(1/3)."""
    return exp(-2 * pi * x * g[1] / g[0] / 3) * P ** (1 / 3)


def light(x, g, P, T):
    """Common mass (units of M_s) of matter of index T that gives P, and whether it lies above the strong scale."""
    m = P ** (g[0] / T)
    return m, m > strong(x, g, P)


def least_index(x, g1, g2, P1=1.0, unknown=1.0):
    """Least index T2 of the slow group's matter with mass above its own strong scale, and that mass at T2 = the next whole number; unknown: extra factor of P2 from order-one coefficients."""
    q = needed(x, g1, g2) * P1 * unknown
    if q >= 1:
        return 0.0
    L = log(strong(x, g2, q))
    return g2[0] * log(q) / L


def z4r_levels():
    """Level k and Coxeter number C mod 2 of a pure hidden group allowed by Z4R (t = 1/2, matter 1/4, Higgs 0) when k3 = k2 = K:  K delta = 1/2, C / 2 = k delta (mod 1)."""
    from fractions import Fraction as F
    o = {}
    for K in (1, 2, 3, 4):
        ds = [(F(1, 2) + j) / K for j in range(K)]
        o[K] = {k: sorted({c for d in ds for c in (0, 1) if (F(c, 2) - k * d).denominator == 1}) for k in range(1, 5)}
    return o


def central(kind, n, k):
    dim, C = {"SU": (n * n - 1, n), "SO": (n * (n - 1) // 2, n - 2), "E": ({6: 78, 7: 133, 8: 248}[n] if kind == "E" else 0, {6: 12, 7: 18, 8: 30}[n] if kind == "E" else 0)}[kind]
    return C, k * dim / (k + C)


GROUPS = {"SU(2)": (2, 1), "SU(3)": (3, 1), "SU(4)": (4, 1), "SU(5)": (5, 1), "SU(6)": (6, 1), "SU(7)": (7, 1), "SU(8)": (8, 1), "SU(9)": (9, 1), "SU(10)": (10, 1), "SU(11)": (11, 1), "SU(12)": (12, 1), "SO(8)": (6, 1), "SO(10)": (8, 1), "SO(12)": (10, 1), "E6": (12, 1), "E7": (18, 1)}
RANK = {**{f"SU({n})": n - 1 for n in range(2, 20)}, "SO(8)": 4, "SO(10)": 5, "SO(12)": 6, "E6": 6, "E7": 7, "E8": 8}


def forces(levels, pairs, m, e=0.3):
    """Range of x that joins the three forces with superpartners at m and free masses of the extra pairs."""
    v = [x for x in np.arange(1, 45.01, 0.25) if ms(x) >= m and miss(x, m, levels, pairs)[0] <= e]
    return [float(min(v)), float(max(v))] if v else None


def nopairs(m):
    """x from colour and weak force alone (k = 1), nothing but the superpartners at m: (mean, half difference)."""
    x = 25.0
    for _ in range(60):
        r = INV - SM / 2 / pi * log(m / MZ) - MSSM / 2 / pi * log(ms(x) / m)
        x = (r[1] + r[2]) / 2
    return round(x, 1), round(abs(r[1] - r[2]) / 2, 1)


def main(out):
    res = {"note": __doc__}
    res["x at which the race or the constant gives m_3/2 = 1e13 and 1e9 GeV, prefactor of the fast group P1 = 1 and 0.01"] = t = {}
    for r in range(2, 13):
        g = (r, 1)
        row = {}
        for P in (1.0, 0.01):
            row[f"constant, P {P:g}"] = [round(solve(lambda x: constant(x, g, P)[0], m), 1) for m in WINDOW[::-1]]
            row[f"race with r2 = 1.5 r, P1 {P:g}"] = [round(solve(lambda x: race(x, g, (1.5 * r, 1), P), m), 1) for m in WINDOW[::-1]]
        w = [constant(solve(lambda x: constant(x, g)[0], m), g)[1] for m in WINDOW[::-1]]
        row["|W0| in string units"] = w
        row["number of vevs n for eps 0.1, 0.2, 0.3"] = [[round(log(v) / log(e), 1) for v in w] for e in (0.1, 0.2, 0.3)]
        t[str(r)] = row
        print(r, row)
    res["pairs of level-one groups"] = p = []
    for a, g1 in GROUPS.items():
        for b, g2 in GROUPS.items():
            if g1[0] >= g2[0] or RANK[a] + RANK[b] > 18:
                continue
            xs = [solve(lambda x: race(x, g1, g2), m) for m in WINDOW[::-1]]
            q = [needed(x, g1, g2) for x in xs]
            p.append({"fast": a, "slow": b, "r": [g1[0], g2[0]], "rank": RANK[a] + RANK[b], "x at 1e13, 1e9": [round(x, 1) for x in xs], "P2/P1": q, "m/M_s of the slow matter, T = C2": [light(x, g2, z, g2[0])[0] for x, z in zip(xs, q, strict=True)], "above its strong scale": [light(x, g2, z, g2[0])[1] for x, z in zip(xs, q, strict=True)], "Z4R (both C odd)": bool(g1[0] % 2 and g2[0] % 2)})
            print(p[-1])
    res["window of P2/P1 inside x = 20 to 30"] = q = {}
    for w in p:
        g1, g2 = GROUPS[w["fast"]], GROUPS[w["slow"]]
        lo, hi = max(20, w["x at 1e13, 1e9"][0]), min(30, w["x at 1e13, 1e9"][1])
        if lo < hi:
            q[w["fast"] + " x " + w["slow"]] = {"x": [lo, hi], "m_3/2": [race(lo, g1, g2), race(hi, g1, g2)], "P2/P1": [needed(lo, g1, g2), needed(hi, g1, g2)], "Z4R": w["Z4R (both C odd)"]}
    print(json.dumps(q, indent=0))
    P30 = {"(3,2) 1": 2, "(3,1) -2": 13, "(3,1) 4": 7, "(1,2) 3": 17, "(1,1) 6": 28}
    res["x that the forces ask"] = f = {}
    for e in (9, 10, 11, 11.7, 13):
        f[f"m_S 1e{e}"] = {"no extra pair, k3 = k2 = 1: x, half difference": nopairs(10**e), "M30 content, free masses": forces((3, 1, 1), P30, 10**e), "same content at k_Y 5/3": forces((5 / 3, 1, 1), P30, 10**e), "same at k_Y 11/3": forces((11 / 3, 1, 1), P30, 10**e)}
        print(e, f[f"m_S 1e{e}"])
    # the filter: pairs that work for each kind of visible level, with the Higgs limit on m_3/2
    res["filter"] = fl = {}
    for name, xmax in (("k_Y 3, k3 = k2 = 1 (M30 content)", 13.3), ("k_Y 5/3, k3 = k2 = 1", 27.5)):
        for w in p:
            g1, g2 = GROUPS[w["fast"]], GROUPS[w["slow"]]
            lo, hi = solve(lambda x: race(x, g1, g2), 5e11), min(xmax, solve(lambda x: race(x, g1, g2), 1e9))
            if lo < hi:
                fl.setdefault(name, []).append({"fast": w["fast"], "slow": w["slow"], "rank": w["rank"], "x": [round(lo, 1), round(hi, 1)], "m_3/2": [race(lo, g1, g2), race(hi, g1, g2)], "P2/P1": [needed(lo, g1, g2), needed(hi, g1, g2)], "least T2": [round(least_index(z, g1, g2), 2) for z in (lo, hi)], "least T2, order-one factor 1/3 and 3": [round(least_index((lo + hi) / 2, g1, g2, unknown=u), 2) for u in (1 / 3, 3)], "m/M_s with T2 = 1.5 times the least": [needed(z, g1, g2) ** (g2[0] / (4.5 * (g2[0] - g1[0]))) for z in (lo, hi)], "3 (C2 - C1)": 3 * (g2[0] - g1[0]), "Z4R": w["Z4R (both C odd)"]})
        for v in fl.get(name, []):
            print(name, v)
        fl[name + ", constant"] = [{"r": r, "x": [round(a, 1), round(b, 1)]} for r in range(2, 13) for a, b in [(solve(lambda x: constant(x, (r, 1))[0], 5e11), min(xmax, solve(lambda x: constant(x, (r, 1))[0], 1e9)))] if a < b]
        print(fl[name + ", constant"])
    fl["Z4R: C mod 2 allowed, by visible level and hidden level"] = z4r_levels()
    print(z4r_levels())
    res["stored strings"] = st = {}
    st["M30, M31, E6 pure, x at most 13.3: m_3/2 with a constant"] = constant(13.3, (12, 1))[0]
    st["M30 with SU(3)^3, constant, x = 8, 10"] = [constant(x, (3, 1), 3)[0] for x in (8, 10)]
    st["M30 with SU(5), constant, x = 13.3"] = constant(13.3, (5, 1))[0]
    st["56, SU(3), P = 0.12^(2/3), constant, x = 4.3, 5.5"] = [constant(x, (3, 1), 0.12 ** (2 / 3))[0] for x in (4.3, 5.5)]
    st["S2, S4, SO(10) alone, constant, x = 10.5"] = constant(10.5, (8, 1))[0]
    st["S2: least T2 of SO(10) against its SU(5), x = 10"] = least_index(10, (5, 1), (8, 1))
    print(json.dumps(st, indent=0))
    # minimum: sign, stability, small uplift
    res["checks of the minimum"] = c = {}
    for g1, g2, x in (((3, 1), (5, 1), 9.0), ((5, 1), (8, 1), 13.0), ((5, 1), (7, 1), 13.0), ((7, 1), (9, 1), 20.0), ((8, 1), (9, 1), 20.0), ((8, 1), (12, 1), 25.0)):
        z = needed(x, g1, g2)
        (A1, a1), (A2, a2) = terms(g1), terms(g2, z)
        d = Dilaton([(A1, a1), (-A2, a2)], x0=x)
        s = complex(x / 4 / pi)
        M = 4 * s.real**2 * a1 * a2 + 2 * s.real * (a1 + a2)
        v = d.v(s)
        grid = [d.v(complex(y / 4 / pi)) for y in np.linspace(x, 3 * x, 4000)]
        row = {"x": x, "m_3/2": d.m32(s), "V / m_3/2^2 M_P^2": v / (d.m32(s) / MP) ** 2, "D_S W / W": abs(2 * s.real * d.w(s, 1) - d.w(s)) / abs(d.w(s)), "masses of S / m_3/2": [m / d.m32(s) for m in d.masses(s, 1e-3)], "formula M -+ m": [sqrt((M - 1) * (M + 2)), sqrt((M + 1) * (M - 2))], "barrier / |V_min|": max(grid) / abs(v)}
        d.up = 0
        u = lifted(d, s.real)
        if u:
            y = complex(u["x"] / 4 / pi)
            row["lifted to V = 0"] = {"x": u["x"], "masses / m_3/2": [m / u["m_3/2"] for m in u["masses of S"]], "gaugino mass / m_3/2 from F_S": abs(2 * y.real * d.w(y, 1) - d.w(y)) / abs(d.w(y))}
        c[f"r {g1[0]}, {g2[0]}"] = row
        print(g1, g2, json.dumps(row, default=float))
    json.dump(res, open(out, "w"), indent=0, default=float)


if __name__ == "__main__":
    main(sys.argv[1])
