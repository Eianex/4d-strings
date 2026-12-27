# ruff: noqa: E501
"""m_S and tan beta of content 28 from m_t and m_h, with y_t(M_s) = 2^(1/6) g_2 cos(theta).

Rule, inputs and decision: "Tercer añadido" of local-a2cubed-two-loops.md, written before running.
Quartic matching: arXiv:1407.4081, eqs. (8)-(11), all superpartners at m_S, terms proportional to lambda dropped;
there V = lambda |H|^4 / 2, so lambda = 2 lambda_B with the lambda_B of 1307.3536 used in `quartic`.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE OUT.json
"""

import json
import sys
from math import log, pi
from pathlib import Path

import numpy as np
from a2cubed_two_loops import Model, inputs
from a2cubed_two_loops_heavy import FLOORS, Heavy, quartic
from scipy.optimize import brentq

GRID = 10 ** np.arange(7, 13.1, 0.5)
Y = 2 ** (1 / 6)


def matched(tb, g2sq, gysq, y, mix):
    """lambda_B(m_S) wanted by supersymmetry; y: Standard Model y_t at m_S; mix: X (1 - X / 12)."""
    g1 = 5 / 3 * gysq
    c2 = ((1 - tb**2) / (1 + tb**2)) ** 2
    s4 = 4 * c2 * (1 - c2)
    tree = (g2sq + gysq) * c2 / 4
    reg = -(9 / 100 * g1**2 + 3 / 10 * g1 * g2sq + (3 / 4 - c2 / 6) * g2sq**2)
    ang = -3 / 16 * (g2sq + gysq) ** 2 * s4
    cb, sb = 1 / np.sqrt(1 + tb**2), tb / np.sqrt(1 + tb**2)
    d1, u1, d2, u2 = (np.sqrt(v) for v in (gysq * cb**2, gysq * sb**2, g2sq * cb**2, g2sq * sb**2))
    ino = (-7 / 12 * (d1**4 + u1**4) - 9 / 4 * (d2**4 + u2**4) - 3 / 2 * d1**2 * u1**2 - 7 / 2 * d2**2 * u2**2
           - 8 / 3 * d1 * u1 * d2 * u2 - 7 / 6 * (d1**2 * d2**2 + u1**2 * u2**2)
           - 1 / 6 * (d1**2 * u2**2 + u1**2 * d2**2) - 4 / 3 * (d1 * u2 + u1 * d2) * (d1 * d2 + u1 * u2)
           - 4 / 3 * d1 * u1 * (d1**2 + u1**2) - 4 * d2 * u2 * (d2**2 + u2**2))  # fmt: skip
    x = 6 - np.sqrt(36 - 12 * mix)
    top = 6 * y**4 * mix + 3 / 4 * y**2 * x * np.sign(1 - tb) * np.sqrt(c2) * (gysq + g2sq) - y**2 * x * c2 / 4 * (gysq + g2sq)  # fmt: skip
    return (tree + (reg + ang + ino + top) / 16 / pi**2) / 2


def points(ms):
    """Fits: (a) two light copies, (b) vertices of window D with g_st <= 1.5."""
    m = Heavy(ms, content={"6": 1, "T": 1}, floors=FLOORS["D"])
    v, z = m.solve()
    out = [("a", m, z, v)]
    m = Heavy(ms, floors=FLOORS["D"])
    m.xmin = 4 * pi / 1.5**2
    v, z = m.solve()
    if v < 1e-3:
        for c in np.eye(7):
            for s in (1, -1):
                q = m.solve(s * c, z)
                if q and c[1] == 0:
                    out.append(("b", m, q[1], 0.0))
    return out


def ratio(tb, m, z, start):
    """y_t / g_2 at M_s when y_t(m_t) is the measured one."""
    keep = m.tanb, m.y0
    m.tanb, m.y0 = tb, np.array(start[1], float)
    y = m.state(z)[0]
    m.tanb, m.y0 = keep
    r = y[3] / np.sqrt(4 * pi / y[1])
    return r if np.isfinite(r) and r > 0 else 1e3


def tan_beta(m, z, start, want):
    lo, hi = 0.3, 50.0
    if ratio(lo, m, z, start) < want:
        return lo
    if ratio(hi, m, z, start) > want:
        return hi
    return float(np.exp(brentq(lambda u: ratio(np.exp(u), m, z, start) - want, log(lo), log(hi), xtol=1e-4)))


def standard(a3, mt, mh):
    ts = np.log(GRID)
    lam, g = quartic(ts, mt, mh, a3)
    m = Model(content={}, susy=False, start=inputs(a3, mt))
    y = m.run(ts, np.zeros((len(ts), 0)))  # plain Standard Model, MS scheme
    g2, gy = 4 * pi / y[:, 1], 4 * pi / y[:, 2]
    assert np.allclose(g2 + gy, g, rtol=1e-4)
    return lam, g2, gy, y[:, 3]


def cross(diff):
    """m_S where lambda_SM - lambda_wanted changes sign, by linear interpolation in the logarithm."""
    t = np.log10(GRID)
    return [round(float(t[i] - diff[i] * (t[i + 1] - t[i]) / (diff[i + 1] - diff[i])), 2)
            for i in range(len(t) - 1) if diff[i] * diff[i + 1] < 0]  # fmt: skip


def main(path):
    fits = [points(ms) for ms in GRID]
    file = Path(path)
    out = {"tan beta from y_t": {}, "m_S": {}, "tan beta free": {}}
    if file.exists():
        out = json.loads(file.read_text(encoding="utf8"))
    base = (0.118, 172.6, 125.2)
    cases = {"central": (*base, 0.0, 1.0), "stop mixing 1.5": (*base, 1.5, 1.0), "stop mixing 3": (*base, 3.0, 1.0)}
    cases |= {f"alpha_3 {s:+.4f}": (0.118 + s, *base[1:], 0.0, 1.0) for s in (-0.0009, 0.0009)}
    cases |= {f"M_t {s:+.1f}": (0.118, 172.6 + s, 125.2, 0.0, 1.0) for s in (-0.6, 0.6)}
    cases |= {f"M_h {s:+.2f}": (0.118, 172.6, 125.2 + s, 0.0, 1.0) for s in (-0.11, 0.11)}
    cases |= {f"y_t {s:.2f}": (*base, 0.0, s) for s in (0.99, 1.01)}
    cases["all errors towards high m_S"] = (0.1189, 172.0, 125.31, 0.0, None)
    cases["all errors towards low m_S"] = (0.1171, 173.2, 125.09, 3.0, None)
    cases |= {f"cos theta {c}": (*base, 0.0, c) for c in (0.95, 0.9, 0.8, 0.7, 0.6)}
    for name, (a3, mt, mh, mix, f) in cases.items():
        if name in out["m_S"]:
            continue
        lam, g2, gy, yt = standard(a3, mt, mh)
        start = inputs(a3, mt)
        res = {}
        for fac in (0.99, 1.01) if f is None else (f,):
            rows = {"a": [], "b": []}
            for i, fit in enumerate(fits):
                for fam in "ab":
                    tb = [tan_beta(m, z, start, Y * fac) for t, m, z, _ in fit if t == fam]
                    tb = tb or [np.nan]
                    rows[fam].append((min(tb), max(tb)))
                    if name == "central" and fam == "b":
                        out["tan beta from y_t"][f"{GRID[i]:.1e}"] = {
                            "a": np.round(rows["a"][i], 3).tolist(), "miss a": round(fit[0][3], 3),
                            "b": np.round(rows["b"][i], 3).tolist(), "lambda": round(float(lam[i]), 5),
                            "y_t Standard Model": round(float(yt[i]), 4)}  # fmt: skip
            for fam in "ab":
                for k, end in enumerate(("least tan beta", "largest tan beta")):
                    tb = np.array([r[k] for r in rows[fam]])
                    d = np.array([lam[i] - matched(tb[i], g2[i], gy[i], yt[i], mix) for i in range(len(GRID))])
                    res[f"{fam}, {end}, factor {fac}"] = cross(d)
        out["m_S"][name] = res
        print(name, json.dumps(res), flush=True)
        if name in ("central", "stop mixing 3", "M_t -0.6", "M_t +0.6"):
            out["tan beta free"][name] = {
                str(tb): cross(np.array([lam[i] - matched(tb, g2[i], gy[i], yt[i], mix) for i in range(len(GRID))]))
                for tb in (1.0001, 1.1, 1.2, 1.5, 2, 3, 10, 50)}  # fmt: skip
            print(" free", out["tan beta free"][name])
        file.write_text(json.dumps(out, indent=1) + "\n", encoding="utf8", newline="\n")
    for k, v in out["tan beta from y_t"].items():
        print(k, v)


if __name__ == "__main__":
    main(sys.argv[1])
