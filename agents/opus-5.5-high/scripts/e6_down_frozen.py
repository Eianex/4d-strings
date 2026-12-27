"""Frozen input of the blind test down-leptons-s5c: measured Yukawas run to M_s.

Written and committed before any down or lepton coupling with the theta^4 Higgs is computed.
Inputs at M_Z: MS-bar Standard Model Yukawas of arXiv:1306.6879, table 1. Up to m_S: Standard Model
(gauge, y_t of e6_high_scale.standard, the light Yukawas at one loop). Above m_S: MSSM and the
exotics of e6_high_scale.high_rhs, light Yukawas at one loop; tan(beta) from m_h, no mixing.
`data`   y_f(M_s) for one row (A, m_S, mass case, delta_1 - delta_2, delta_3 - delta_2).
`ROWS`   the three points of e6_large_torus_s5c.json with l = 0.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [--save]
"""

import json
import sys
from pathlib import Path

import e6_high_scale as hs
import numpy as np
from scipy.integrate import solve_ivp

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_down_frozen.json"
MZ = 91.1876
YUK = {"c": 3.60e-3, "s": 3.12e-4, "b": 1.639e-2, "mu": 5.899863e-4, "tau": 1.002950e-2}
L = hs.L
ROWS = [(22.6, 5.655e9, "equal", -1.158, -.7246), (25., 6.677e9, "equal", -1.26, -.8738),
        (29.5, 7.573e9, "one", -1.445, -1.161)]


def low(t, y, z):
    """Standard Model, one loop; y = c, s, b, mu, tau."""
    g1, g2, g3, yt = z[:4]
    a, b, c, y2 = g1 * g1, g2 * g2, g3 * g3, yt * yt
    trace = 3 * y2 + 3 * y[2] ** 2 + y[4] ** 2
    up, down = 17 / 20 * a + 9 / 4 * b + 8 * c, a / 4 + 9 / 4 * b + 8 * c
    lep = 9 / 4 * (a + b)
    return y * L * np.array([trace - up, trace - down, trace - down + 1.5 * (y[2] ** 2 - y2),
                             trace - lep, trace - lep + 1.5 * y[4] ** 2])


def data(ms, case, d12, d32):
    ex = ["octet 1", "octet 2", "triplet 1", "triplet 2", "(3,2) pair"]
    fac = {} if case == "one" else dict(zip(ex, hs.running_masses(1e10)[[0, 0, 1, 1, 2]],
                                            strict=True))
    shift = np.array([-d12, 0, -d32])
    tb = hs.higgs(ms)["no mixing"][1]
    s = hs.standard()
    y = solve_ivp(lambda t, y: low(t, y, s(max(t, np.log(hs.MT)))), (np.log(MZ), np.log(ms)),
                  list(YUK.values()), rtol=1e-8, atol=1e-12).y[:, -1]
    r = hs.run(ms, tb, fac, shift=shift)
    z = s(np.log(ms))
    cos, sin = np.cos(np.arctan(tb)), np.sin(np.arctan(tb))
    y = y / np.array([sin, cos, cos, cos, cos])
    start = np.r_[4 * np.pi / z[:3] ** 2 + hs.content(fac) + shift, z[3] / sin, y]

    def rhs(t, v):
        d = hs.high_rhs(t, v[:4])
        g, yt, (c, s, b, m, ta) = 4 * np.pi / v[:3], v[3], v[4:]
        up, down = np.array([13 / 15, 3, 16 / 3]) @ g, np.array([7 / 15, 3, 16 / 3]) @ g
        lep, tr = np.array([9 / 5, 3, 0]) @ g, 3 * b * b + ta * ta
        return np.r_[d, L * c * (3 * yt * yt - up), L * s * (tr - down),
                     L * b * (tr + 3 * b * b + yt * yt - down), L * m * (tr - lep),
                     L * ta * (tr + 3 * ta * ta - lep)]
    v = solve_ivp(rhs, (np.log(ms), np.log(r["M_s"])), start, rtol=1e-8, atol=1e-12).y[:, -1]
    y = dict(zip(YUK, v[4:].tolist(), strict=True)) | {"t": float(v[3])}
    return {"m_S": ms, "g_st": r["g_st"], "M_s": r["M_s"], "tan beta": tb, "y(M_s)": y,
            "b/t": y["b"] / y["t"], "tau/t": y["tau"] / y["t"], "b/tau": y["b"] / y["tau"],
            "s/b": y["s"] / y["b"], "mu/tau": y["mu"] / y["tau"], "c/t": y["c"] / y["t"]}


def main(args):
    out = {f"A = {a}": data(*x) for a, *x in ROWS}
    out = json.loads(json.dumps(out, default=float), parse_float=lambda x: float(f"{float(x):.4g}"))
    print(json.dumps(out, indent=1))
    if "--save" in args:
        DATA.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
