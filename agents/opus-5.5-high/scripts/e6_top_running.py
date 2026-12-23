"""Model S5c: from the string couplings to M_Z (one loop) and to the top mass.

`unify`     alpha_s(M_Z), sin^2(theta_W) and g_st when the levels (2, 2, 10/3) hold exactly at the
            heterotic scale M_s = 5.27e17 GeV g_st (g_st^2 = k_a g_a^2; the factor of Kaplunovsky,
            2 e^((1-gamma)/2) 3^(-3/4) / sqrt(2 pi alpha'), with 1/sqrt(alpha') = g_st M_P / 2).
`split`     mass of the light octets and triplets that makes the measured couplings meet.
`top`       pole mass of the top for y_t(M_s) = c g_st^3 alpha' |s s'| (c from e6_top_s5c.py).
Assumptions: one loop, common thresholds, no string threshold corrections, Kahler metric = 1.
Inputs at M_Z: 1/alpha = 127.93, sin^2 = 0.23122, alpha_s = 0.118; v = 174.1 GeV.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [--save]
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_top_running.json"
MZ, AEM, S2, A3, VEV, MP = 91.19, 1 / 127.93, .23122, .118, 174.1, 2.435e18
K = np.array([5 / 3, 1., 1.])                                 # k_a / k_2 of (Y, 2, 3)
SM, MSSM = np.array([41 / 10, -19 / 6, -7]), np.array([33 / 5, 1., -3])      # b of g1 (5/3), g2, g3
OCTET, TRIPLET = np.array([0, 0, 3.]), np.array([0, 2., 0])
XY = np.array([5., 3., 2.])                                   # (3, 2)_{-5/6} + conjugate
FIVE = np.array([1., 1., 1.])                                 # 5 + 5bar
C5 = 1.9828                                                   # e6_top_s5c.py
VACUA = {"V": .05066, "V, y x 0.7": .7 * .05066, "V, y x 1.3": 1.3 * .05066,
         "smallest of the sample": .00844, "largest of the sample": .12409,
         "smallest with all D-d heavy": .02533, "largest with all D-d heavy": .06205}


def measured(s2=S2, a3=A3):
    return np.array([3 / 5 * (1 - s2) / AEM, s2 / AEM, 1 / a3])                # 1/alpha at M_Z


def drop(steps, ms):
    """1/alpha(M_Z) - 1/alpha(M_s); steps: [(mass, extra b above it)]; SM below the first one."""
    out = SM * np.log(ms / MZ)
    for m, b in steps:
        out = out + b * np.log(ms / m)
    return out / (2 * np.pi)


def scale(inverse):
    """(g_st, M_s) of 1/alpha_2(M_s)."""
    g = np.sqrt(2 * 4 * np.pi / inverse)
    return g, 5.27e17 * g


def unify(steps):
    """alpha_s and sin^2 predicted from alpha_em."""
    def f(x):
        ms = 5.27e17 * np.sqrt(8 * np.pi / x)
        d = drop(steps(ms), ms)
        return 5 / 3 * (x + d[0]) + x + d[1] - 1 / AEM
    x = brentq(f, 1., 80.)
    g, ms = scale(x)
    z = x + drop(steps(ms), ms)
    return {"1/alpha at M_s": x, "g_st": g, "M_s": ms, "sin^2": z[1] * AEM, "alpha_s": 1 / z[2]}


def mismatch(steps):
    """Measured couplings run up: where alpha_1 = alpha_2, and the three of them at M_s."""
    def f(log):
        z = measured() - drop(steps(np.exp(log)), np.exp(log))
        return z[0] - z[1]
    gut = np.exp(brentq(f, np.log(1e12), np.log(1e19)))
    ms = 5.27e17
    for _ in range(50):
        z = measured() - drop(steps(ms), ms)
        ms = scale(z[1])[1]
    g = np.sqrt(8 * np.pi / (measured() - drop(steps(gut), gut))[1])
    return {"alpha_1 = alpha_2 at": gut, "M_s for the g found there": 5.27e17 * g,
            "ratio": 5.27e17 * g / gut, "1/alpha_(1,2,3) at M_s": z.tolist(), "M_s": ms}


def split(msusy, extra=lambda m8, m3: []):
    """Masses of n octets and triplets for exact unification at the heterotic M_s."""
    def f(p):
        m8, m3 = np.exp(p)
        ms = 5.27e17 * np.sqrt(8 * np.pi / abs(self_z(m8, m3)[1]))
        z = measured() - drop([(msusy, MSSM - SM), (m8, OCTET), (m3, TRIPLET), *extra(m8, m3)], ms)
        return [z[0] - z[1], z[1] - z[2]]

    def self_z(m8, m3):
        ms = 7e17
        for _ in range(60):
            z = measured() - drop([(msusy, MSSM - SM), (m8, OCTET), (m3, TRIPLET),
                                   *extra(m8, m3)], ms)
            ms = 5.27e17 * np.sqrt(8 * np.pi / max(z[1], .5))
        return z
    p, _, ok, _ = fsolve(f, np.log([1e13, 1e14]), full_output=True)
    g, ms = scale(self_z(*np.exp(p))[1])
    return {"found": ok == 1, "octet": np.exp(p[0]), "triplet": np.exp(p[1]), "g_st": g, "M_s": ms}


def top(y, steps, ms, tanb=10., mt=163.):
    """(y_t(m_t), pole mass) of y_t(M_s) = y, gauge couplings from M_Z upwards."""
    up = measured()
    b0 = [(np.log(m), b) for m, b in steps]
    msusy = b0[0][0]

    def inv(t):
        return up - SM * (t - np.log(MZ)) / (2 * np.pi) - sum(
            b * max(0., t - m) for m, b in b0) / (2 * np.pi)

    def rhs(t, z):
        g = 4 * np.pi / inv(t)
        if t > msusy:
            r = 6 * z[0]**2 - 16 / 3 * g[2] - 3 * g[1] - 13 / 15 * g[0]
        else:
            r = 4.5 * z[0]**2 - 8 * g[2] - 9 / 4 * g[1] - 17 / 20 * g[0]
        return [z[0] * r / (16 * np.pi**2)]
    s = solve_ivp(rhs, (np.log(ms), msusy), [y], rtol=1e-8, max_step=.5)
    z = s.y[0, -1] * np.sin(np.arctan(tanb))
    s = solve_ivp(rhs, (msusy, np.log(mt)), [z], rtol=1e-8, max_step=.5)
    z = s.y[0, -1]
    return z, z * VEV * (1 + 4 / 3 * .1085 / np.pi + 10.9 * (.1085 / np.pi) ** 2)


def main(save):
    out = {}
    cases = {
        "SM only": lambda ms: [], "MSSM, 1 TeV": lambda ms: [(1e3, MSSM - SM)],
        "MSSM, 10 TeV": lambda ms: [(1e4, MSSM - SM)],
        "MSSM, 1 TeV, seven 5 + 5bar at 1e-2 M_s": lambda ms: [
            (1e3, MSSM - SM), (1e-2 * ms, 7 * FIVE)],
        "MSSM, 1 TeV, seven 5 + 5bar at 1e-3 M_s": lambda ms: [
            (1e3, MSSM - SM), (1e-3 * ms, 7 * FIVE)],
        "MSSM, 1 TeV, V: 2 octets, 2 triplets, (3,2) at 3e12": lambda ms: [
            (1e3, MSSM - SM), (3e12, 2 * OCTET + 2 * TRIPLET + XY)]}
    for k, f in cases.items():
        out[k] = {"predicted": unify(f), "measured": mismatch(f)}
    one = {str(m): split(m) for m in (1e3, 1e4)}
    out["one octet, one triplet free"] = one
    x24 = {str(m): split(m, lambda a, b: [(a, OCTET + TRIPLET + XY)]) for m in (1e3, 1e4)}
    out["and a complete 24 at the octet mass"] = x24
    runs = {}
    for m in (1e3, 1e4):
        base = [(m, MSSM - SM)]
        a, b = one[str(m)], x24[str(m)]
        runs[f"MSSM, {m:.0e}"] = base
        if a["found"]:
            runs[f"MSSM, {m:.0e}, octet and triplet"] = [*base, (a["octet"], OCTET),
                                                       (a["triplet"], TRIPLET)]
        if b["found"]:
            runs[f"MSSM, {m:.0e}, V with its adjoints"] = [
                *base, (b["octet"], 2 * OCTET + TRIPLET + XY), (b["triplet"], TRIPLET)]
            runs[f"MSSM, {m:.0e}, V with its adjoints, one 5 + 5bar at 1e15"] = [
                *runs[f"MSSM, {m:.0e}, V with its adjoints"], (1e15, FIVE)]
    out["top"] = {"columns": "y_t(M_s); m_t (pole, GeV) for tan beta = 2, 10, 50"}
    for k, st in runs.items():
        ms = 5.27e17
        for _ in range(60):
            g, ms = scale((measured() - drop(st, ms))[1])
        row = out["top"][k] = {"g_st": g, "M_s": ms}
        for name, vv in VACUA.items():
            y = C5 * g**3 * vv
            row[name] = [y, *(top(y, st, ms, t)[1] for t in (2., 10., 50.))]
        need = brentq(lambda y, st=st, ms=ms: top(y, st, ms)[1] - 172.6, .01, 3.)
        row["y_t(M_s) for 172.6 GeV"] = need
        row["alpha' |s s'| needed"] = need / C5 / g**3
    out = json.loads(json.dumps(out, default=float), parse_float=lambda x: float(f"{float(x):.4g}"))
    print(json.dumps(out, indent=1))
    if save:
        DATA.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
