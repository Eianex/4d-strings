# ruff: noqa: E501
r"""F = D = 0 with ALL class-0 fields on AND the three forces, solved together from random starts (task m16).

One loop: the forces see the pair masses only through one number per kind, sum of ln(1/m) = -ln|det M|, so the residual is smooth.  Unknowns: log vevs, common 1/alpha x, log m_S (between 3 TeV and LAST): one real condition is left on the vacuum.
One-sided: least mass of the d pairs that couple to QL and ud (or QQ and ue) above FLOOR; largest vev below BOUND.  Afterwards everything is measured by m16_point.py at the point: nothing else is asked for.
The free directions, m_S and x are CHOSEN by this; forces are fitted, not predicted.
Run: M13_SIZES=KEY python FILE LABELS.pkl HIDDEN.jsonl ORBIT DEGREE SEED STARTS OUT.json BOUND FLOOR VEVS_IN_MASSES VEVS_IN_COUPLINGS [LAST] [FIRST_START]
M16_OFF="NAME NAME": class-0 fields switched off (their own equations then leave the list only if nothing of class 0 feeds them: W has no term without a field of class t).
"""

import json
import os
import sys
import time

import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count
from m16_fit import Fit
from m16_point import B, rt
from m16_scan import orbits, solve
from scipy.optimize import least_squares

HARD = 10                                                                  # weight of F and D against the forces


def slope(a, z, left):
    """d/dz of  sum_t c_t exp(e_t z) left[entry t]."""
    return ((a.c * np.exp(a.e @ z)) * left.ravel()[a.i]) @ a.e


def logdet(a, z):
    """ln of the product of the singular values, and its gradient in z (holomorphic)."""
    m = a(z)
    s = np.linalg.svd(m, compute_uv=False)
    return float(np.log(np.maximum(s, 1e-250)).sum()), slope(a, z, np.linalg.pinv(m, rcond=1e-30).T), s


def least(a, z):
    """ln of the least singular value and its gradient."""
    u, s, v = np.linalg.svd(a(z), full_matrices=False)
    return float(np.log(max(s[-1], 1e-250))), slope(a, z, np.outer(u[:, -1].conj(), v[-1].conj()) / max(s[-1], 1e-250))


class Joint:
    def __init__(self, f, bound, floor, last, force=0.3):
        self.f, self.p, self.n, self.bound, self.floor, self.last, self.force = f, f.p, f.n, bound, floor, last, force
        self.bad = []
        for df, dk, *_ in f.a.dangerous.values():
            self.bad.append(next(a for q, k, a in f.a.mass["d"] if {q, k} == {df, dk}))

    def physics(self, y):
        n = self.n
        z, x, t = y[:n] + 1j * y[n : 2 * n], y[-2], y[-1]
        big = np.log(5.27e17 * np.sqrt(4 * np.pi / x))
        su = rt.SUSY / 2 / np.pi + B["Q"]
        r = rt.INV - rt.SM * (big - np.log(rt.MZ)) / 2 / np.pi - su * (big - t) - x * rt.K
        j = np.zeros((3, len(y)))
        db = -0.5 / x
        j[:, -2], j[:, -1] = (-rt.SM / 2 / np.pi - su) * db - rt.K, su
        for k, bl in self.f.a.mass.items():
            for *_, a in bl:
                v, g, _ = logdet(a, z)
                r = r + B[k] * v
                j[:, :n] += np.outer(B[k], g.real)
                j[:, n : 2 * n] += np.outer(B[k], -g.imag)
        out, jac = [r / self.force], [j / self.force]
        for a in self.bad:
            v, g = least(a, z)
            h = np.zeros(len(y))
            if v < np.log(self.floor):
                h[:n], h[n : 2 * n] = -g.real, g.imag
            out.append([max(0.0, np.log(self.floor) - v)])
            jac.append(h[None])
        return np.concatenate(out), np.vstack(jac)

    def every(self, y):
        a, b = self.p.every(y[:-2])
        c, d = self.physics(y)
        return np.r_[HARD * a, c], np.vstack([HARD * np.c_[b, np.zeros((len(a), 2))], d])

    def solve(self, y, nfev):
        n = self.n
        lo = np.r_[np.full(n, -20), np.full(n, -60), 2, np.log(3e3)]
        hi = np.r_[np.full(n, np.log(self.bound)), np.full(n, 60), 16, np.log(self.last)]
        r = least_squares(lambda v: self.every(v)[0], np.clip(y, lo + 1e-6, hi - 1e-6), lambda v: self.every(v)[1], xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=nfev, bounds=(lo, hi))
        return 2 * r.cost, r.x


def main(labels, hidden, orbit, degree, seed, starts, out, bound, floor, nm, ny, last="1e6", first="0"):
    key, t0 = os.environ["M13_SIZES"], time.time()
    ct = Count(Model(labels))
    x = orbits(ct, hidden, key)[int(orbit)]
    q = {"key": key, "orbit": int(orbit), "on": [ct.m.c.name[j] for j in x["zero"] if ct.m.c.name[j] not in os.environ.get("M16_OFF", "").split()], "degree": int(degree), "seed": int(seed), "class t": len(x["class t"]), "bound": float(bound), "floor": float(floor)}
    f = Fit(labels, q, int(nm), int(ny), float(bound), float(last))
    n, res = f.n, q | {"points": []}
    arrays = [a for v in f.a.mass.values() for *_, a in v] + [a for _, a in f.a.tensors]
    base = [(a.i, a.c, a.e) for a in arrays]
    jo = Joint(f, float(bound), float(floor), float(last))
    print(key, orbit, "vevs", n, "equations", f.p.ne, "of", len(x["class t"]), "terms", len(f.p.k), f"{time.time() - t0:.0f} s", flush=True)
    for s in range(int(first), int(first) + int(starts)):
        rng = np.random.default_rng(1000 * int(seed) + s)
        y = np.r_[np.log(rng.uniform(0.1, 0.9, n) * float(bound)), rng.uniform(-np.pi, np.pi, n), 6.0, np.log(1e4 if float(last) <= 1e6 else 1e8)]
        c, u = solve(f.p, y[:-2], float(bound))                              # first a zero, then the forces along the zeros
        if c > 1e-12:
            print(s, f"no zero {c:.0e}", f"{time.time() - t0:.0f} s", flush=True)
            res["points"].append({"start": s, "no zero": c})
            continue
        for a, b in zip(arrays, base, strict=True):
            a.i, a.c, a.e = b
        f.a.late(u[:n] + 1j * u[n:])
        y = np.r_[u, y[-2:]]
        c0 = float(np.abs(jo.physics(y)[0][:3]).max() * jo.force)
        c, y = jo.solve(y, 150)
        for a, b in zip(arrays, base, strict=True):                          # largest late terms at the new point
            a.i, a.c, a.e = b
        late = f.a.late(y[:n] + 1j * y[n : 2 * n])
        c, y = jo.solve(y, 150)
        u = f.p.newton(y[:-2])                                               # back to F = D = 0 exactly
        if u is not None:
            y = np.r_[u, y[-2:]]
        v = jo.every(y)[0]
        o = {"start": s, "cost": c, "zero": u is not None, "F and D": float(np.abs(v[: -3 - len(jo.bad)]).max()) / HARD, "forces": (v[-3 - len(jo.bad) :][:3] * jo.force).tolist(), "floor missed by": v[len(v) - len(jo.bad) :].tolist(), "x": float(y[-2]), "m_S": float(np.exp(y[-1])), "y": y[:-2].tolist(), "later masses": late}
        if o["F and D"] < 1e-3:
            o["report"] = r = f.a.report(y[:n] + 1j * y[n : 2 * n], (3e3, 1e4, 1e5, 1e6))
        print(s, f"forces at the zero {c0:.1f}, then cost {c:.1e} F, D {o['F and D']:.0e} forces {np.abs(o['forces']).max():.2f} x {o['x']:.1f} m_S {o['m_S']:.0e} floor {np.round(o['floor missed by'], 1)}", f"vevs {np.exp(y[:n].min()):.0e} {np.exp(np.median(y[:n])):.2g} {np.exp(y[:n].max()):.2f}", (json.dumps({k: r[k] for k in ("masses", "yukawas", "proton")}) if "report" in o else ""), f"{time.time() - t0:.0f} s", flush=True)
        res["points"].append(o)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
