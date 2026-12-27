# ruff: noqa: E501
r"""F = D = 0 with every class-0 SINGLET of the hidden SU(3) on, and at the zero the scale of the superpartners from its own condensate (task hidden-su3, questions 2 and 3).

Coefficients as in m16_whole.py: cubic sizes exact (one per hidden invariant), phases and all higher terms drawn, growth 2.5 per degree; no closed degree-6 value is used.
The hidden triplets are one more mass block T.  m_S is not a variable: m_S = m_3/2 of SU(3) with its measured heavy pairs, P = prod (m_i / M_s)^(1/3), and its one light pair of mass c m_3/2 (hidden_su3_condensate.gravitino).
W = 0 exactly on class-0 vevs, so no constant W0: the value of m_3/2 is that of the condensate alone (HIDDEN_W0=1: with a constant put by hand at the minimum of the dilaton).
FREE = 0: only a zero.  1: vevs moved along the zeros towards the forces, the proton and the Yukawas (CHOSEN, then); the three errors of the forces have x as only common unknown.  2: towards the forces alone.
Run: M13_SIZES=KEY python FILE LABELS.pkl COUNT.json SET DEGREE SEED STARTS OUT.json BOUND VEVS_IN_MASSES VEVS_IN_COUPLINGS FREE [C] [FIRST]
"""

import json
import os
import sys
import time

import m13_zero
import numpy as np
from generic_count_lib import inside
from hidden_su3_condensate import gravitino, meson
from hidden_su3_count import su3
from m16_fit import Fit
from m16_joint import HARD, Joint, logdet
from m16_point import LIMIT, rt
from m16_scan import solve

W0 = os.environ.get("HIDDEN_W0") == "1"                                   # a constant in W by hand; the exact Z3 forbids it, so the default is the value without it


class Hidden(Joint):
    def __init__(self, f, bound, c):
        super().__init__(f, bound, 0.0, 1e12)
        a, m, self.c = f.a, f.a.m, c
        lab = su3(a.p.ct)
        up, dn = ([j for j, t in enumerate(m.type) if tuple(lab[j]) == w] for w in ((1, 0), (-1, 0)))
        cls = lambda s: list(dict.fromkeys(tuple(j for j in s if inside(a.b, m.x[j] - m.x[i])) for i in s))  # noqa: E731
        got = [(p, q) for p in cls(up) for q in cls(dn) if m.type[p[0]] == "1" and a.w(p[0], q[0])]
        self.pairs = sum(min(len(p), len(q)) for p, q in got), len(up), len(dn)
        self.t = [(p, q, a.build((p, q), a.nm)) for p, q in got]             # both classes of a pair of classes appear once, by the weight of SU(3)

    def triplets(self, z):
        return np.sort(np.concatenate([np.linalg.svd(a(z), compute_uv=False)[: min(a.shape)] for *_, a in self.t]))[::-1]

    def scale(self, x, z):
        """(m_S in GeV, P)."""
        p = float(np.exp(np.log(np.minimum(self.triplets(z), 1)).sum() / 3))
        return gravitino(x, 3, 1, self.c, W0, p), p

    def physics(self, y):
        n = self.n
        z, x = y[:n] + 1j * y[n : 2 * n], y[-1]
        big, db = np.log(5.27e17 * np.sqrt(4 * np.pi / x)), -0.5 / x
        t = np.log(self.scale(x, z)[0])
        dt = (np.log(self.scale(x + 1e-5, z)[0]) - t) / 1e-5
        su = rt.SUSY / 2 / np.pi + self.f.a_q
        r = rt.INV - rt.SM * (big - np.log(rt.MZ)) / 2 / np.pi - su * (big - t) - x * rt.K
        j = np.zeros((3, len(y)))
        j[:, -1] = (-rt.SM / 2 / np.pi - su) * db - rt.K + su * dt
        for *_, a in self.t:                                                 # d ln m_S / d ln det = 3/2 . 1/3
            _, g, _ = logdet(a, z)
            j[:, :n] += np.outer(su, 0.5 * g.real)
            j[:, n : 2 * n] += np.outer(su, -0.5 * g.imag)
        from m16_point import B
        for k, bl in self.f.a.mass.items():
            for *_, a in bl:
                v, g, _ = logdet(a, z)
                r = r + B[k] * v
                j[:, :n] += np.outer(B[k], g.real)
                j[:, n : 2 * n] += np.outer(B[k], -g.imag)
        if self.only:                                                        # FREE = 2: the forces alone
            return r / self.force, j / self.force
        s = self.soft(z, x)[0]
        d = np.zeros((len(s), len(y)))
        for i in range(2 * n):
            e = np.zeros(n, complex)
            e[i % n] = 1e-6 if i < n else 1e-6j
            d[:, i] = (self.soft(z + e, x)[0] - s) / 1e-6
        return np.r_[r / self.force, s], np.vstack([j / self.force, d])

    def soft(self, z, x):
        pr, _ = self.f.a.proton(z, x)
        _, yu, yd, ye = self.f.a.flavour(z)
        top, bot, tau = (np.log(np.linalg.svd(a, compute_uv=False)[0]) for a in (yu, yd, ye))
        life = [np.log10(max(v["life"][c], 1e-300) / LIMIT[c]) for v in pr.values() for c in v["life"]]
        return np.maximum(0.0, np.r_[0.5 - np.array(life), 2 * (np.log(0.3) - top), 2 * (top - np.log(1.2)), bot - np.log(0.1), tau - np.log(0.1)]), life

    def every(self, y):
        a, b = self.p.every(y[:-1])
        c, d = self.physics(y)
        return np.r_[HARD * a, c], np.vstack([HARD * np.c_[b, np.zeros((len(a), 1))], d])

    def solve(self, y, nfev):
        from scipy.optimize import least_squares
        n = self.n
        lo, hi = np.r_[np.full(n, -20), np.full(n, -60), 2], np.r_[np.full(n, np.log(self.bound)), np.full(n, 60), 15.9]
        r = least_squares(lambda v: self.every(v)[0], np.clip(y, lo + 1e-6, hi - 1e-6), lambda v: self.every(v)[1], xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=nfev, bounds=(lo, hi))
        return 2 * r.cost, r.x

    def best(self, z):
        """(largest error of 1/alpha, x, m_S, P, the three errors) at a point, x the only unknown."""
        ms = self.f.a.values(z)
        s = sum((b * -np.log(min(w, 1)) for k, v in ms.items() for w in v for b in [self.B[k]]), np.zeros(3))
        out = (99.0,)
        for x in np.arange(1.5, 16, 0.02):
            big, (m, p) = 5.27e17 * np.sqrt(4 * np.pi / x), self.scale(x, z)
            if not 1e2 < m < 0.3 * big:
                continue
            r = rt.INV - rt.SM * np.log(big / rt.MZ) / 2 / np.pi - (rt.SUSY / 2 / np.pi + self.f.a_q) * np.log(big / m) - x * rt.K - s
            if (v := float(np.abs(r).max())) < out[0]:
                out = v, float(x), float(m), p, r.tolist()
        return out


def main(labels, count, which, degree, seed, starts, out, bound, nm, ny, free, c="1", first="0"):
    from m16_point import B
    key, t0 = os.environ["M13_SIZES"], time.time()
    r = next(r for r in json.load(open(count)) if r["key"] == key and r["set"] == int(which))
    q = {"key": key, "set": int(which), "on": r["on"], "degree": int(degree), "seed": int(seed), "bound": float(bound), "c": float(c)}
    f = Fit(labels, q, int(nm), int(ny), float(bound), 1e12)
    f.a_q, n, res = B["Q"], f.n, q | {"points": []}
    h = Hidden(f, float(bound), float(c))
    h.B, h.only = B, free == "2"
    arrays = [a for v in f.a.mass.values() for *_, a in v] + [a for _, a in f.a.tensors]
    base = [(a.i, a.c, a.e) for a in arrays]
    print(key, "vevs", n, "equations", f.p.ne, "of", r["F"], "terms", len(f.p.k), "triplet pairs massive, 3, 3bar", h.pairs, "least vevs", [a.least().min(1).tolist() for *_, a in h.t], f"{time.time() - t0:.0f} s", flush=True)
    for s in range(int(first), int(first) + int(starts)):
        rng = np.random.default_rng(1000 * int(seed) + s)
        cost, u = solve(f.p, np.r_[np.log(rng.uniform(0.1, 0.9, n) * float(bound)), rng.uniform(-np.pi, np.pi, n)], float(bound))
        if cost > (1e-12 if free == "0" else 1e-6):
            print(s, f"no zero {cost:.0e}", f"{time.time() - t0:.0f} s", flush=True)
            res["points"].append({"start": s, "no zero": cost})
            continue
        y = np.r_[u, 8.0]
        for _ in range(3 if free != "0" else 1):                             # the largest late terms change with the point
            for a, b in zip(arrays, base, strict=True):
                a.i, a.c, a.e = b
            late = f.a.late(y[:n] + 1j * y[n : 2 * n])
            if free != "0":
                cost, y = h.solve(y, 60 if free == "1" else 400)
        u = f.p.newton(y[:-1])
        if u is None:
            print(s, "zero lost", f"{time.time() - t0:.0f} s", flush=True)
            continue
        z = u[:n] + 1j * u[n:]
        w = f.p.every(u)[0]
        e, x, m, p, err = h.best(z)
        _, life = h.soft(z, x)
        o = {"start": s, "y": u.tolist(), "F and D": float(np.abs(w).max()), "error of 1/alpha": e, "errors 3 2 Y": err, "x": x, "m_S": m, "P": p, "hidden triplet masses": h.triplets(z).tolist(), "sqrt(meson)/M_s": meson(x, float(c), W0), "log10 life / limit": [round(v, 2) for v in life],
             "forces with m_S free (chosen)": {f"{v:.0e}": round(f.a.forces(f.a.values(z), v)[0], 2) for v in (3e3, 1e5, 1e7, 1e9)}, "later masses": late, "report": f.a.report(z, (3e3, 1e6, m))}
        rep = o["report"]
        print(s, f"F, D {o['F and D']:.0e} miss {e:.2f} x {x:.2f} m_S {m:.1e} P {p:.1e} T", [f"{v:.0e}" for v in o["hidden triplet masses"]], "life", o["log10 life / limit"], f"vev {rep['largest vev']:.2f}", json.dumps(rep["masses"]), json.dumps(rep["yukawas"]), o["forces with m_S free (chosen)"], f"{time.time() - t0:.0f} s", flush=True)
        res["points"].append(o)
        json.dump(res, open(out, "w"))
    json.dump(res, open(out, "w"))


assert m13_zero.Zero

if __name__ == "__main__":
    main(*sys.argv[1:])
