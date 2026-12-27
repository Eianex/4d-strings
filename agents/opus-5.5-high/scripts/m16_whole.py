# ruff: noqa: E501
r"""F = D = 0, the three forces, the life of the proton through the heavy d pairs and the top, all in ONE least squares with every vev free (task m16).  Like m16_joint.py, but with the lives themselves instead of a floor on the masses.
Residuals: 10 (F, D); errors of 1/alpha / 0.3; one-sided: 0.5 - log10(life / limit) of each channel, 2 ln of top outside (0.3, 1.2), bottom and tau above 0.7.  Gradient: exact for F, D and ln det; differences for the one-sided ones.
Starts: random (first a zero, then all) or the points of another file.  Vevs, x and m_S are CHOSEN by the fit; a success would say that the vacuum allows it, not that it predicts it.
Run: M13_SIZES=KEY python FILE LABELS.pkl HIDDEN.jsonl ORBIT DEGREE SEED STARTS OUT.json BOUND VEVS_IN_MASSES VEVS_IN_COUPLINGS LAST FIRST
"""

import json
import os
import sys
import time

import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count
from m16_fit import Fit
from m16_joint import HARD, Joint
from m16_point import LIMIT
from m16_scan import orbits, solve


class Whole(Joint):
    def soft(self, y):
        z = y[: self.n] + 1j * y[self.n : 2 * self.n]
        pr, _ = self.f.a.proton(z, y[-2])
        _, yu, yd, ye = self.f.a.flavour(z)
        top, bot, tau = (np.log(np.linalg.svd(a, compute_uv=False)[0]) for a in (yu, yd, ye))
        life = [np.log10(max(v["life"][c], 1e-300) / LIMIT[c]) for v in pr.values() for c in v["life"]]
        return np.maximum(0.0, np.r_[0.5 - np.array(life), 2 * (np.log(0.3) - top), 2 * (top - np.log(1.2)), 2 * (bot - np.log(0.7)), 2 * (tau - np.log(0.7))]), life

    def physics(self, y):
        self.bad, bad = [], self.bad
        r, j = super().physics(y)
        self.bad = bad
        s, _ = self.soft(y)
        d = np.zeros((len(s), len(y)))
        for i in range(2 * self.n):
            e = np.zeros(len(y))
            e[i] = 1e-6
            d[:, i] = (self.soft(y + e)[0] - s) / 1e-6
        return np.r_[r, s], np.vstack([j, d])


def main(labels, hidden, orbit, degree, seed, starts, out, bound, nm, ny, last, first="0", nfev="60"):
    key, t0 = os.environ["M13_SIZES"], time.time()
    ct = Count(Model(labels))
    x = orbits(ct, hidden, key)[int(orbit)]
    q = {"key": key, "orbit": int(orbit), "on": [ct.m.c.name[j] for j in x["zero"]], "degree": int(degree), "seed": int(seed), "class t": len(x["class t"]), "bound": float(bound)}
    f = Fit(labels, q, int(nm), int(ny), float(bound), float(last))
    n, res = f.n, q | {"points": []}
    arrays = [a for v in f.a.mass.values() for *_, a in v] + [a for _, a in f.a.tensors]
    base = [(a.i, a.c, a.e) for a in arrays]
    jo = Whole(f, float(bound), 0.0, float(last))
    print(key, orbit, "vevs", n, "equations", f.p.ne, "of", len(x["class t"]), f"{time.time() - t0:.0f} s", flush=True)
    for s in range(int(first), int(first) + int(starts)):
        rng = np.random.default_rng(1000 * int(seed) + s)
        c, u = solve(f.p, np.r_[np.log(rng.uniform(0.1, 0.9, n) * float(bound)), rng.uniform(-np.pi, np.pi, n)], float(bound))
        if c > 1e-6:
            print(s, f"no zero {c:.0e}", f"{time.time() - t0:.0f} s", flush=True)
            continue
        y = np.r_[u, 9.0, np.log(1e4 if float(last) <= 1e6 else 3e7)]
        for _ in range(3):                                                   # the largest late terms change with the point
            for a, b in zip(arrays, base, strict=True):
                a.i, a.c, a.e = b
            late = f.a.late(y[:n] + 1j * y[n : 2 * n])
            c, y = jo.solve(y, int(nfev))
        u = f.p.newton(y[:-2])
        ok = u is not None
        if ok:
            y = np.r_[u, y[-2:]]
        w = jo.every(y)[0]
        k = len(w) - len(jo.soft(y)[0]) - 3
        o = {"start": s, "cost": c, "zero": ok, "F and D": float(np.abs(w[:k]).max()) / HARD, "forces": (w[k : k + 3] * jo.force).tolist(), "log10 life / limit": [round(float(v), 2) for v in jo.soft(y)[1]], "x": float(y[-2]), "m_S": float(np.exp(y[-1])), "y": y[:-2].tolist(), "later masses": late}
        o["report"] = r = f.a.report(y[:n] + 1j * y[n : 2 * n], (3e3, 1e6, o["m_S"]))
        print(s, f"cost {c:.2e} zero {ok} F, D {o['F and D']:.0e} miss {np.abs(o['forces']).max():.2f} x {o['x']:.1f} m_S {o['m_S']:.0e} life {o['log10 life / limit']} vev {r['largest vev']:.2f}", json.dumps(r["masses"]), json.dumps(r["yukawas"]), f"{time.time() - t0:.0f} s", flush=True)
        res["points"].append(o)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
