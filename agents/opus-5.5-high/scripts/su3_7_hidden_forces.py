# ruff: noqa: E501
"""Forces of the SU(3)^7 model when its extra states get mass only from the hidden SU(3)_Z (task su3-7-condensate).

One loop.  x = 1/alpha of colour, weak and SU(3)_Z at the string scale (all level 2, hypercharge 10/3), M = 5.27e17 GeV sqrt(8 pi / x).
Lambda = M exp(-2 pi x / b), b = 6 with the massless adjoint (9 = pure SU(3), comparison only).  A pair of order p weighs at most K M (Lambda/M)^p.
Orders: data/su3_7_hidden.json with the eaten pairs taken out by hand (report, section 3).
r_i = 1/alpha_i(M) from the measured forces - x: zero when the force fits; threshold corrections would have to supply r_i.
 fixed  every pair at its largest mass (K = 1)
 free   every pair anywhere between the superpartner scale and its largest mass, K = 1 or 10: least max |r_i| (linear program)
Run: python FILE     (writes data/su3_7_hidden_forces.json)
"""

import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

A0 = np.array([8.475, 29.587, 59.01])  # 1/alpha_3, 1/alpha_2, 1/alpha_1 (5/3) at M_Z = 91.19 GeV: 0.1180, sin^2 = 0.23122, 1/127.95
MZ = 91.19
SM, MSSM = np.array([-7, -19 / 6, 4.1]), np.array([-3, 1, 6.6])
B = {"Q": (2, 3, 0.2), "u": (1, 0, 1.6), "d": (1, 0, 0.4), "e": (0, 0, 1.2), "L": (0, 1, 0.6), "8": (3, 0, 0), "W": (0, 2, 0)}
# {order: {pair: number}}; order None = massless while the sector parity holds; one doublet pair is the Higgs and is left out
PHASE = {
    "parity kept": {2: {"Q": 1, "u": 1, "d": 5, "e": 3, "L": 10, "W": 1}, 4: {"d": 1, "L": 2, "8": 2}, None: {"e": 3, "L": 2}},
    "parity broken": {1: {"e": 5, "L": 6}, 2: {"Q": 1, "u": 1, "d": 5, "e": 1, "L": 1, "W": 1}, 3: {"d": 1, "L": 3}, 4: {"L": 4, "8": 2}},
}
for _p in PHASE.values():
    assert {t: sum(o.get(t, 0) for o in _p.values()) for t in B} == {"Q": 1, "u": 1, "d": 6, "e": 6, "L": 14, "8": 2, "W": 1}


def scale(x):
    return 5.27e17 * sqrt(8 * pi / x)


def base(x, ms):
    return A0 - SM * log(ms / MZ) / 2 / pi - MSSM * log(scale(x) / ms) / 2 / pi


def groups(phase):
    return [(p, t, n) for p, o in PHASE[phase].items() for t, n in o.items()]


def least(x, ms, phase, k, b=6, protected=None):
    """Least max |r| with free masses; protected = largest mass of the massless pairs (default: the superpartner scale)."""
    g, big = groups(phase), scale(x)
    top = [log(big / ms) if p is not None else 0 for p, _, _ in g]
    lo = [min(top[i], max(0.0, 2 * pi * x * p / b - log(k))) if p is not None else log(big / (protected or ms)) for i, (p, _, _) in enumerate(g)]
    hi = [t if p is not None else log(big / ms) for t, (p, _, _) in zip(top, g, strict=True)]
    m = np.array([[n * B[t][i] for _, t, n in g] for i in range(3)]) / 2 / pi
    r0 = base(x, ms) - x
    a = np.block([[-m, -np.ones((3, 1))], [m, -np.ones((3, 1))]])
    r = linprog(np.r_[np.zeros(len(g)), 1], A_ub=a, b_ub=np.r_[-r0, r0], bounds=[*zip(lo, hi, strict=True), (0, None)])
    return r.fun, (r0 - m @ r.x[:-1]).tolist(), {f"{p} {t}": big * exp(-v) for (p, t, _), v in zip(g, r.x, strict=False)}


def fixed(x, ms, phase, b=6):
    r = base(x, ms) - x
    big = scale(x)
    for p, t, n in groups(phase):
        mass = ms if p is None else max(ms, big * exp(-2 * pi * x * p / b))
        r = r - n * np.array(B[t]) * log(big / mass) / 2 / pi
    return r


def main():
    out = {"table": [], "fixed": {}, "free": {}}
    print("1/alpha  g_string  M        Lambda/M   order 1, 2, 3, 4 (GeV)          b = 9, order 2")
    for x in (25, 20, 15, 10, 8, 6, 5, 4, 3, 2.5, 2, 1.5, 1):
        big, e = scale(x), exp(-2 * pi * x / 6)
        row = [x, sqrt(8 * pi / x), big, e, *[big * e**p for p in (1, 2, 3, 4)], big * exp(-2 * pi * x / 9) ** 2]
        out["table"].append(row)
        print(" ".join(f"{v:.3g}" for v in row))
    xs = np.arange(0.5, 30, 0.02)
    for ph in PHASE:
        for ms in (1e3, 1e4, 1e6, 1e8, 1e10, 1e12):
            for b in (6, 9):
                v = [np.abs(fixed(x, ms, ph, b)).max() for x in xs]
                i = int(np.argmin(v))
                out["fixed"][f"{ph}, partners {ms:.0e}, b {b}"] = [float(xs[i]), float(v[i]), fixed(xs[i], ms, ph, b).tolist()]
                print("fixed", ph, f"{ms:.0e} b {b}: 1/alpha {xs[i]:.2f} least max |r| {v[i]:.2f}", np.round(fixed(xs[i], ms, ph, b), 2))
    xs = np.arange(0.5, 30, 0.1)
    for ph in PHASE:
        for ms in (1e3, 1e6, 1e10, 1e12):
            for k in (1, 10, 100):
                v = [least(x, ms, ph, k)[0] for x in xs]
                i = int(np.argmin(v))
                f, r, m = least(xs[i], ms, ph, k)
                good = xs[np.array(v) <= 0.5]
                out["free"][f"{ph}, partners {ms:.0e}, K {k}"] = {"1/alpha": float(xs[i]), "miss": f, "r": r, "window of 1/alpha with miss <= 0.5": [float(good.min()), float(good.max())] if len(good) else None, "masses": m}
                print("free ", ph, f"{ms:.0e} K {k}: 1/alpha {xs[i]:.2f} miss {f:.2f}", np.round(r, 2), "window", out["free"][f"{ph}, partners {ms:.0e}, K {k}"]["window of 1/alpha with miss <= 0.5"], {a: f"{q:.1e}" for a, q in m.items()} if k == 1 else "")
    out["at fixed coupling"] = {}
    for ph in PHASE:
        for x in (3, 4, 5, 6, 8, 10):
            v = [min((least(x, ms, ph, k)[0], ms) for ms in (1e3, 1e4, 1e6, 1e8, 1e10, 1e12)) for k in (1, 10, 100)]
            out["at fixed coupling"][f"{ph}, 1/alpha {x}"] = v
            print("fixed coupling", ph, x, "least miss for K = 1, 10, 100 (partner scale):", [(round(a, 2), f"{b:.0e}") for a, b in v])
    for p in (1, 2, 3, 4):
        for k in (1, 10, 100):
            xs2 = np.arange(0.3, 30, 0.001)
            ok = [x for x in xs2 if k * scale(x) * exp(-2 * pi * x * p / 6) >= 2e15]
            out[f"largest 1/alpha with order {p} above 2e15 GeV, K {k}"] = float(max(ok))
            print("order", p, "K", k, "above 2e15 GeV for 1/alpha <=", round(max(ok), 2))
    for pr in (1e6, 1e10, 1e14, 1e16, 1e17):
        v = [(least(x, 1e3, "parity kept", 1, protected=pr)[0], x) for x in xs]
        print("parity kept, protected pairs allowed up to", f"{pr:.0e}", "least miss", np.round(min(v), 2))
        out["free"][f"parity kept, partners 1e3, K 1, protected pairs up to {pr:.0e}"] = list(map(float, min(v)))
    Path(__file__).parent.parent.joinpath("data/su3_7_hidden_forces.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
