# ruff: noqa: E501
r"""From zeros of m16_joint.py, along the exact zeros of F = D = 0, towards forces AND proton AND Yukawas together (task m16).  Chart: tangent space of the zeros at the start, Newton back; least squares in the chart, new chart after each round.
Residuals: errors of 1/alpha / 0.3 (x and m_S free up to LAST), one-sided: every life above twice its limit, top between 0.3 and 1.2, bottom and tau below 0.7, largest vev below ROOF.  All free directions are CHOSEN by this fit.
Run: M13_SIZES=KEY python FILE LABELS.pkl JOINT.json OUT.json VEVS_IN_MASSES VEVS_IN_COUPLINGS ROUNDS ROOF LAST [START,START]
"""

import json
import sys
import time

import numpy as np
from m16_fit import Fit, best_forces
from m16_point import LIMIT
from scipy.optimize import least_squares

FAR = 1e2


def residual(f, y):
    z = y[: f.n] + 1j * y[f.n :]
    r, x, ms = best_forces(f.a.values(z), f.last)
    pr, _ = f.a.proton(z, x)
    life = [np.log10(v["years"][c] / LIMIT[c]) for v in pr.values() for c in v["years"]]
    _, yu, yd, ye = f.a.flavour(z)
    top, bot, tau = (np.log(np.linalg.svd(a, compute_uv=False)[0]) for a in (yu, yd, ye))
    up = lambda v: max(0.0, v)  # noqa: E731
    return np.r_[r / 0.3, [up(0.3 - v) for v in life], 2 * up(np.log(0.3) - top), 2 * up(top - np.log(1.2)), 2 * up(bot - np.log(0.7)), 2 * up(tau - np.log(0.7)), 5 * up(y[: f.n].max() - np.log(f.roof))], {"miss": float(np.abs(r).max()), "x": x, "m_S": ms, "log10 life / limit": [round(float(v), 2) for v in life], "top, bottom, tau": [round(float(np.exp(v)), 3) for v in (top, bot, tau)], "largest vev": float(np.exp(y[: f.n].max()))}


def slide(f, y, rounds):
    r, i = residual(f, y)
    for _ in range(rounds):
        t = f.tangent(y)
        t = t / np.abs(t).max(1, keepdims=True)

        def go(c, y=y, t=t, r=r):
            u = f.p.newton(y + c @ t)
            return (np.full(len(r), FAR), None, None) if u is None else (*residual(f, u), u)
        s = least_squares(lambda c, go=go: go(c)[0], np.zeros(len(t)), method="trf", diff_step=1e-6, x_scale=1.0, bounds=(-1.0, 1.0), max_nfev=25)
        r2, i2, u = go(s.x)
        if u is None or r2 @ r2 > 0.99 * (r @ r):
            break
        y, r, i = u, r2, i2
        if r @ r < 1e-6:
            break
    return y, float(r @ r), i


def main(labels, joint, out, nm, ny, rounds, roof, last, starts=""):
    q = json.load(open(joint))
    want = [int(s) for s in starts.split(",") if s]
    f, res = Fit(labels, q, int(nm), int(ny), float(roof), float(last)), {k: v for k, v in q.items() if k != "points"} | {"points": []}
    arrays = [a for v in f.a.mass.values() for *_, a in v] + [a for _, a in f.a.tensors]
    base = [(a.i, a.c, a.e) for a in arrays]
    for o in q["points"]:
        if "report" not in o or want and o["start"] not in want:
            continue
        t0 = time.time()
        for a, b in zip(arrays, base, strict=True):
            a.i, a.c, a.e = b
        y = np.array(o["y"])
        f.a.late(y[: f.n] + 1j * y[f.n :])
        _, i0 = residual(f, y)
        y, c, i = slide(f, y, int(rounds))
        rep = f.a.report(y[: f.n] + 1j * y[f.n :], (3e3, 1e6, i["m_S"]))
        res["points"].append({"start": o["start"], "before": i0, "cost": c, "after": i, "free": len(f.tangent(y)), "F and D": float(np.abs(f.p.every(y)[0]).max()), "report": rep, "y": y.tolist()})
        print(o["start"], "before", i0, "\n   after", round(c, 3), i, json.dumps(rep["masses"]), json.dumps(rep["yukawas"]), f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
