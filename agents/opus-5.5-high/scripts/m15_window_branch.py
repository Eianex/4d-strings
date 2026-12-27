# ruff: noqa: E501
r"""Complete zeros of M15 at small vevs, and their walk towards the window (task m15-window).

On the 42 vevs of relations-3, 17 of the 28 equations start only at degree 13 to 37 and every one of their terms below that contains one of the nine other vevs of class 0.  Those nine are switched on: small, of the
size of the late terms over the first coefficient.  W here: every term to DEG, plus, for every equation and every mass, the largest terms of any degree at the point (whole numbers, m15_window_tropical.product), renewed until
no new one comes within a factor e^NEAR of the largest: all 28 equations are closed with their leading terms.
start   three stored zeros -> complete zeros                                   -> OUT.pkl
walk    from a zero of OUT.pkl along the zeros: least miss of the forces with p -> nu K+, e+ pi0 above the limits, dressings below DRESS (and y_t above 0.4 with TOP 1, also y_b and y_tau below 0.03 with TOP 2, families within a factor FAM of the measured ratios if FAM > 0)
Run: python FILE start LABELS.pkl OUT.pkl SEED DEG [ROOF] [DRESS]
     python FILE walk LABELS.pkl IN.pkl I OUT.pkl SEED DEG M_S|LOW-HIGH ROOF DRESS SECONDS [TOP 0/1/2] [FAM] [RANDOM] [CONTROL] [SLACK]
"""

import json
import pickle
import sys
import time
from fractions import Fraction

import m15_window as mw
import m15_window_tropical as tr
import mpmath as mp
import numpy as np


def scaled(p):
    """The zeros of P with every D of a hidden generator over the sum of its moduli (as the F are) and Newton that also stops when the step is null: an equation that is an identity of larger ones only closes to rounding."""
    g = np.array(p.g)

    def every(y):
        n = len(y) // 2
        f, j = type(p).every(p, y)
        x = np.exp(y[:n])
        m = np.array([x @ np.abs(e) @ x for e in g]) * 30
        q = 2 * p.ne + len(p.d0)
        # gradient of 1/m left out would only matter away from the zeros: kept exactly
        dm = np.array([x * (np.abs(e) @ x) + (x @ np.abs(e)) * x for e in g]) * 30
        for b in (q, q + len(g)):
            v = f[b : b + len(g)] / m
            j[b : b + len(g)] = j[b : b + len(g)] / m[:, None] - np.c_[v[:, None] * dm / m[:, None], 0 * dm]
            f[b : b + len(g)] = v
        return f, j

    def newton(y, steps=60):
        for _ in range(steps):
            f, j = every(y)
            if np.abs(f).max() < 1e-13:
                return y
            d = np.linalg.lstsq(j, -f, rcond=RANK)[0]
            m = np.abs(d).max()
            if not np.isfinite(m):
                return None
            y = y + d * min(1, 0.7 / max(m, 1e-300))
            if m < 1e-10:
                return y if np.abs(every(y)[0]).max() < 1e-7 else None
        return None

    p.every, p.newton = every, newton


def sharp(p, y, digits=70, steps=14):
    """Newton in many digits for a scaled P: (V, y).  As m1_m4_vacuum.Zero.sharp, with the D of the generators over the same sums of moduli as in the Jacobian."""
    mp.mp.dps, n = digits, len(y) // 2
    z = [mp.mpc(a, b) for a, b in zip(y[:n], y[n:], strict=True)]
    u = float(p.ct.m.c.d["U"])
    q = np.rint(p.q * u).astype(int)
    tr = [Fraction(float(v)).limit_denominator(10**4) for v in p.ct.m.c.d["trace"]]
    d0 = [-mp.mpf(a.numerator) / a.denominator / (48 * mp.pi**2) for a in tr]
    c = [mp.fsum(mp.mpc(a) * f.numerator / f.denominator for a, f in v) for v in p.c]
    terms = [[(i, int(e)) for i, e in enumerate(r) if e] for r in p.e]
    inv, best = np.linalg.pinv(p.every(y)[1], rcond=RANK), None
    for _ in range(steps + 1):
        f, s = [mp.mpc(0)] * p.ne, [mp.mpf(0)] * p.ne
        for v, r, k in zip(c, p.r, terms, strict=True):
            w = v * mp.exp(sum(e * z[i] for i, e in k))
            f[r] += w
            s[r] += abs(w)
        x = [mp.exp(a) for a in z]
        d = [mp.fsum(int(a) * abs(b) ** 2 for a, b in zip(row, x, strict=True) if a) / int(u) - t / int(u) for row, t in zip(q, d0, strict=True)]
        o = [mp.fsum(int(e[i, j]) * mp.conj(x[i]) * x[j] for i, j in np.argwhere(e)) for e in p.g]
        m = [mp.fsum(abs(int(e[i, j]) * x[i] * x[j]) for i, j in np.argwhere(e)) for e in p.g]
        v = mp.fsum(abs(a) ** 2 for a in [*f, *d, *o])
        if best is None or v < best[0]:
            best = v, z
        if v < mp.mpf(10) ** (-2 * digits + 25):
            break
        res = [a / b for a, b in zip(f, s, strict=True)]
        rel = [a / b for a, b in zip(o, m, strict=True)]
        res = [mp.re(a) for a in res] + [mp.im(a) for a in res] + [30 * a for a in d] + [mp.re(a) for a in rel] + [mp.im(a) for a in rel]
        big = max(abs(a) for a in res)
        dy = inv @ np.array([float(a / big) for a in res])
        z = [a - big * mp.mpc(dy[i], dy[n + i]) for i, a in enumerate(z)]
    return best[0], np.r_[[float(mp.re(a)) for a in best[1]], [float(mp.im(a)) for a in best[1]]]


RANK = 1e-9                                                                    # singular values below RANK x largest are null


class Branch:
    def __init__(self, labels, degree, seed, ms, roof, dress=0.5, top=False, families=0):
        self.J = mw.Joint(labels, degree, seed, ms, {}, roof, proton=True, top=top, families=families)
        scaled(self.J.p)
        self.T = tr.Tropical(labels, degree, degree)
        self.n, self.rec, self.deep = self.J.n, [], True                       # DEEP False: W cut at DEG, no larger terms looked for (all vevs of a size)
        nm = self.T.nm
        self.J.dress = np.array([np.bincount([nm.index(v) for v in e.split()], minlength=self.n) for e in tr.DRESS], float)
        self.J.dress_max = dress

    def load(self, rec):
        for r in rec:
            es = self.T.F[r[0]] if len(r) == 2 else self.T.E[r[0], r[1], r[2]]
            if r[-1] not in es:
                es.append(r[-1])
        self.rec += rec
        return self.J.columns([r for r in rec if len(r) == 2], [r for r in rec if len(r) == 4])

    def renew(self, y, near=3.0):
        """New leading terms at Y: number for F, number for the masses."""
        rec = []
        if not self.deep:
            return 0, 0
        self.T.deeper(y[: self.n], near=near, record=rec)
        try:
            self.J.columns([r for r in rec if len(r) == 2], [r for r in rec if len(r) == 4])
        except MemoryError:                                                    # invariants of a term with too many hidden components: the point is given up, the terms are forgotten so that they are found again
            for r in rec:
                (self.T.F[r[0]] if len(r) == 2 else self.T.E[r[0], r[1], r[2]]).remove(r[-1])
            raise
        self.rec += rec
        return sum(len(r) == 2 for r in rec), sum(len(r) == 4 for r in rec)

    def good(self, u):
        d = self.J.dress
        if u is None or self.deep and d is not None and np.exp(d @ u[: self.n] + d.sum(1) * np.log(mw.GST * mw.mv.LAM)).sum() > 1.05 * self.J.dress_max:
            return False
        return u[: self.n].max() < np.log(self.J.roof) + 0.02 and u[: self.n].min() > -45

    def settle(self, y, rounds=10, log=False, nfev=300):
        """Newton (or least squares) and new terms in turn until nothing changes: y or None."""
        for it in range(rounds):
            try:
                a = self.renew(y, 3.0 if it == 0 else 2.0)
            except MemoryError:
                return None
            u = self.J.p.newton(y)
            if not self.good(u):
                r = self.J.solve(0, y, nfev=nfev, forces=False, wh=0.1, low=1e-18)
                u = self.J.p.newton(r.x) if 2 * r.cost < 1e-2 else None
                u = u if self.good(u) else None
                if log:
                    print("   solve", f"{2 * r.cost:.1e}", r.nfev, a, flush=True)
                if u is None and 2 * r.cost > 1e-3 and it > 2:
                    return None
            if log:
                print("   terms", a, "newton" if u is not None else "", flush=True)
            y = u if u is not None else r.x
            if u is not None and not a[0] and it:
                return y
        return None


def points(labels, out, seed, degree):
    """The five complete zeros of relations-4 (A to E, other drawn coefficients) as starts for the W of this task, all vevs on."""
    t0, res = time.time(), []
    raw = open(mw.DATA / "relations4_full.json").read()
    raw = json.loads(raw)
    for name, d in enumerate(raw):
        if "tuned" not in d or d["key"] != "3D9BBDB6B447":
            continue
        b = Branch(labels, int(degree), int(seed), 1e6, 0.55, 9.0)
        b.deep = False
        v = dict(zip(d["on"], d["tuned"]["vevs"], strict=True))
        y0 = np.array([v[a] for a in b.T.nm]).T.ravel()
        a = b.J.matter.all(y0)
        print(name, "as stored (sizes only):", {k: float(f"{mw.years(v) / mw.LIMIT[k]:.1e}") for k, v in a["amplitude"].items()}, {m: [round(x, 2) for x in mw.balance(mw.logs(b.J.mass, y0), m)[1:]] for m in (3e3, 1e4, 1e6, 1e8, 1e9)}, flush=True)
        y = b.settle(y0, nfev=1500)
        print(name, "none" if y is None else (round(float(np.exp(np.abs(y - y0)[: b.n].max())), 2), b.J.report(y)), f"{time.time() - t0:.0f} s", flush=True)
        if y is not None:
            res.append((y, b.rec, name, False))
            pickle.dump(res, open(out, "wb"))


def start(labels, out, seed, degree, roof="0.45", dress="9"):
    t0, res = time.time(), []
    z = json.load(open(mw.DATA / "relations3_zero3d.json"))
    for i, d in enumerate(z["draws"]):
        b = Branch(labels, int(degree), int(seed), 1e4, float(roof), float(dress))
        v = dict(zip(z["on"], d["then"][-1]["vevs"], strict=True))
        rng = np.random.default_rng([int(seed), i])
        for j in range(8):                                                     # the nine new vevs from 1e-13 to 1e-4, drawn: eight tries
            y = b.settle(np.array([v[a] if a in v else [rng.uniform(-30, -9), rng.uniform(-3, 3)] for a in b.T.nm]).T.ravel(), log=True)
            print("  try", j, y is not None, f"{time.time() - t0:.0f} s", flush=True)
            if y is not None:
                print("  sum of the dressings", round(float(np.exp(b.J.dress @ y[: b.n] + b.J.dress.sum(1) * np.log(mw.GST * mw.mv.LAM)).sum()), 3))
                break
        print(i, "none" if y is None else b.J.report(y), f"{time.time() - t0:.0f} s", flush=True)
        if y is not None:
            res.append((y, b.rec, i))
            pickle.dump(res, open(out, "wb"))


def walk(labels, inp, i, out, seed, degree, ms, roof, dress, seconds, top="0", fam="0", rs="1", wc="0", slack="0"):
    t0 = time.time()
    y, rec, *o = pickle.load(open(inp, "rb"))[int(i)]
    b = Branch(labels, int(degree), int(seed), 1e5 if "-" in ms else float(ms), float(roof), float(dress), int(top), float(fam))
    if "-" in ms:
        b.J.free = tuple(map(float, ms.split("-")))                           # m_S chosen by the fit inside an interval, written 1e4-1e9
    b.deep = b.J.deep = not (len(o) > 1 and o[1] is False)
    b.load(rec)
    y = b.settle(y, nfev=1000)
    if not b.deep:
        b.J.dress = None
    kw = {"wc": float(wc), "slack": float(slack)}
    rng, J, n = np.random.default_rng(int(rs)), b.J, b.n
    now = best = (*J.total(y, **kw), y)
    print("start", now[:2], f"{time.time() - t0:.0f} s", flush=True)
    it = 0
    while time.time() - t0 < float(seconds) and (best[0] > 0.02 or wc != "0"):
        it += 1
        z = now[2]
        if it > 1:                                                             # random step along the zeros
            v = rng.normal(size=2 * n)
            for _ in range(int(rng.integers(1, 9))):
                _, s, w = np.linalg.svd(J.p.every(z)[1])
                null = w[int((s > 1e-9 * s[0]).sum()) :]
                u = null.T @ (null @ v)
                new = J.p.newton(z + 0.6 * u / np.abs(u).max())
                if new is None or new[:n].max() > np.log(J.roof) + 0.3:
                    break
                z = new
        for _ in range(6):                                                     # tune and new terms in turn
            r = J.tune(z, 12, low=1e-16, **kw)
            z1 = b.settle(r[1], 4)
            if z1 is None:
                break
            z, v = z1, J.total(z1, **kw)
            if len(r[3]) < 12:
                break
        if z1 is None:
            continue
        v = (*J.total(z, **kw), z)
        if v[0] < now[0] + 0.5 * rng.exponential() * min(1, now[0]) * (1 - (time.time() - t0) / float(seconds)):
            now = v
        if v[0] < best[0] - 1e-3:
            best = v
            print(it, round(v[0], 3), round(v[1], 3), len(J.p.k), f"{time.time() - t0:.0f} s", flush=True)
            pickle.dump([(best[2], b.rec, best[:2], b.deep)], open(out, "wb"))
    e = J.excess(best[2])
    print("best", best[:2], J.report(best[2]), "excess", np.round(e, 2), "rounds", it, "share of the last two degrees", round(float(np.exp(J.control(best[2])[0])), 3))
    print({k: float(f"{np.exp(v):.1e}") for k, v in zip(b.T.nm, best[2][:n], strict=True)})


if __name__ == "__main__":
    {"start": start, "points": points, "walk": walk}[sys.argv[1]](*sys.argv[2:])
