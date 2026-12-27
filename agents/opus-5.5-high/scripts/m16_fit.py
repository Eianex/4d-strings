# ruff: noqa: E501
r"""Along the zeros of F = D = 0 with all class-0 fields on, towards the three forces with the proton safe (task m16).  The free directions and m_S are CHOSEN here.

Tangent space of the zeros at the point, finite differences of the physics along it, damped least squares, Newton back to F = D = 0.
Residuals: the three errors of 1/alpha / 0.3 (common coupling and m_S free, m_S between 3 TeV and LAST), and one-sided ones: life of the proton above the limits, top above 0.3, largest vev below ROOF.
Run: M13_SIZES=KEY python FILE LABELS.pkl POINT.json[@START] OUT.json VEVS_IN_MASSES VEVS_IN_COUPLINGS STEPS [ROOF] [LAST]
"""

import json
import sys
import time

import m13_zero
import numpy as np
from m16_point import LIMIT, B, Matter, rt


def best_forces(ms, last):
    s = sum((B[k] * -np.log(min(max(w, 1e-15), 1)) for k, v in ms.items() for w in v), np.zeros(3))
    sm, su, x = -rt.SM / 2 / np.pi, rt.SUSY / 2 / np.pi + B["Q"], 5.0
    for _ in range(25):                                                      # the string scale moves little with x: fixed point, linear in x and log m_S
        big = np.log(5.27e17 * np.sqrt(4 * np.pi / x))
        r0 = rt.INV + sm * (big - np.log(rt.MZ)) - su * big - s
        t = -np.linalg.lstsq(np.c_[-rt.K, su], r0, rcond=None)[0][1]
        t = min(max(t, np.log(3e3)), np.log(last))
        new = min(max(rt.K @ (r0 + su * t) / (rt.K @ rt.K), 1.5), 20.0)
        if abs(new - x) < 1e-12:
            break
        x = new
    return r0 + su * t - x * rt.K, float(x), float(np.exp(t))


class Fit:
    def __init__(self, labels, q, nm, ny, roof=0.4, last=1e6):
        self.p = m13_zero.Zero(labels, q["on"], q["degree"], q["seed"], use=False)
        self.a, self.n, self.roof, self.last = Matter(self.p, nm, ny), self.p.t.n, roof, last

    def residual(self, y):
        z = y[: self.n] + 1j * y[self.n :]
        f, x, ms = best_forces(self.a.values(z), self.last)
        pr, _ = self.a.proton(z, x)
        up = np.linalg.svd(self.a.flavour(z)[1], compute_uv=False)[0]
        life = [max(0.0, 1 + np.log10(LIMIT[c] / v["years"][c])) for v in pr.values() for c in v["years"]]
        return np.r_[f / 0.3, life, 2 * max(0.0, np.log(0.3 / up)), 5 * max(0.0, y[: self.n].max() - np.log(self.roof))], (float(np.abs(f).max()), x, ms, min(np.log10(v["years"][c] / LIMIT[c]) for v in pr.values() for c in v["years"]), up)

    def tangent(self, y):
        _, s, w = np.linalg.svd(self.p.every(y)[1])
        r = int((s > 1e-8 * s[0]).sum())
        t = w[r:]
        # phases of the gauge group do nothing: taken out
        g = np.c_[np.zeros((len(self.p.q), self.n)), self.p.q]
        g = g[np.abs(g).max(1) > 1e-9]
        u, d, v = np.linalg.svd(g @ t.T)
        return v[int((d > 1e-8).sum()) :] @ t

    def run(self, y, steps, log=True):
        r, info = self.residual(y)
        lam, t0 = 1.0, time.time()
        for k in range(steps):
            t = self.tangent(y)
            t = t / np.abs(t).max(1, keepdims=True)
            j = np.array([(self.residual(y + 1e-5 * v)[0] - r) / 1e-5 for v in t]).T
            ok = False
            for _ in range(12):
                c = np.linalg.solve(j.T @ j + lam * np.eye(len(t)), -j.T @ r)
                d = c @ t
                d *= min(1.0, 0.5 / np.abs(d).max())
                new = self.p.newton(y + d)
                if new is not None:
                    r2, i2 = self.residual(new)
                    if r2 @ r2 < r @ r * (1 - 1e-4):
                        ok = True
                        break
                lam *= 4
            if not ok:
                break
            y, r, info, lam = new, r2, i2, max(lam / 5, 1e-6)
            if log and k % 5 == 0:
                print("  step", k, "free", len(t), f"cost {r @ r:.3g} miss {info[0]:.2f} x {info[1]:.1f} m_S {info[2]:.0e} log life/limit {info[3]:.1f} top {info[4]:.2g} vev {np.exp(y[: self.n].max()):.2f} {np.exp(y[: self.n].min()):.0e}", f"{time.time() - t0:.0f} s", flush=True)
        return y, float(r @ r), info


def main(labels, point, out, nm, ny, steps, roof="0.4", last="1e6"):
    point, _, start = point.partition("@")                                  # JOINT.json@START: a point of m16_joint.py
    q = json.load(open(point))
    if start:
        q = {k: v for k, v in q.items() if k != "points"} | {"start": int(start), "y": next(o["y"] for o in q["points"] if o["start"] == int(start))}
    f, y = Fit(labels, q, int(nm), int(ny), float(roof), float(last)), np.array(q["y"])
    z = y[: f.n] + 1j * y[f.n :]
    late = f.a.late(z)
    print("later masses", late, "start", f.residual(y)[1], flush=True)
    y, c, info = f.run(y, int(steps))
    z = y[: f.n] + 1j * y[f.n :]
    r = f.a.report(z)
    print("end", c, info, json.dumps(r), flush=True)
    json.dump(q | {"y": y.tolist(), "later masses": late, "miss, x, m_S, log10 life/limit, top": info, "report": r}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
