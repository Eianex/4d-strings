# ruff: noqa: E501
r"""Complete zeros of M15 at small vevs, and their walk towards the window (task m15-window).

On the 42 vevs of relations-3, 17 of the 28 equations start only at degree 13 to 37 and every one of their terms below that contains one of the nine other vevs of class 0.  Those nine are switched on: small, of the
size of the late terms over the first coefficient.  W here: every term to DEG, plus, for every equation and every mass, the largest terms of any degree at the point (whole numbers, m15_window_tropical.product), renewed until
no new one comes within a factor e^NEAR of the largest: all 28 equations are closed with their leading terms.
start   three stored zeros -> complete zeros                                   -> OUT.pkl
walk    from a zero of OUT.pkl along the zeros: least miss of the forces with p -> nu K+, e+ pi0 above the limits, dressings below DRESS (and y_t above 0.4, families within a factor FAM of the measured ratios if FAM > 0)
Run: python FILE start LABELS.pkl OUT.pkl SEED DEG
     python FILE walk LABELS.pkl IN.pkl I OUT.pkl SEED DEG M_S ROOF DRESS SECONDS [TOP 0/1] [FAM] [RANDOM]
"""

import json
import pickle
import sys
import time

import m15_window as mw
import m15_window_tropical as tr
import numpy as np


class Branch:
    def __init__(self, labels, degree, seed, ms, roof, dress=0.5, top=False, families=0):
        self.J = mw.Joint(labels, degree, seed, ms, {}, roof, proton=True, top=top, families=families)
        self.T = tr.Tropical(labels, degree, degree)
        self.n, self.rec = self.J.n, []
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
        self.T.deeper(y[: self.n], near=near, record=rec)
        self.rec += rec
        self.J.columns([r for r in rec if len(r) == 2], [r for r in rec if len(r) == 4])
        return sum(len(r) == 2 for r in rec), sum(len(r) == 4 for r in rec)

    def settle(self, y, rounds=10, log=False):
        """Newton (or least squares) and new terms in turn until nothing changes: y or None."""
        for it in range(rounds):
            a = self.renew(y, 3.0 if it == 0 else 2.0)
            u = self.J.p.newton(y)
            if u is None or np.abs(u - y).max() > 3:
                r = self.J.solve(0, y, nfev=1500, forces=False, wh=0, low=1e-16)
                u = self.J.p.newton(r.x) if 2 * r.cost < 1e-16 else None
                if log:
                    print("   solve", f"{2 * r.cost:.1e}", r.nfev, a, flush=True)
                if u is None and 2 * r.cost > 1e-3 and it > 2:
                    return None
            y = u if u is not None else r.x
            if u is not None and not a[0] and it:
                return y
        return None


def start(labels, out, seed, degree):
    t0, res = time.time(), []
    z = json.load(open(mw.DATA / "relations3_zero3d.json"))
    for i, d in enumerate(z["draws"]):
        b = Branch(labels, int(degree), int(seed), 1e4, 0.45)
        v = dict(zip(z["on"], d["then"][-1]["vevs"], strict=True))
        y = b.settle(np.array([v.get(a, [-22.0, 0.0]) for a in b.T.nm]).T.ravel(), log=True)
        print(i, "none" if y is None else b.J.report(y), f"{time.time() - t0:.0f} s", flush=True)
        if y is not None:
            res.append((y, b.rec, i))
            pickle.dump(res, open(out, "wb"))


def walk(labels, inp, i, out, seed, degree, ms, roof, dress, seconds, top="0", fam="0", rs="1"):
    t0 = time.time()
    y, rec, *_ = pickle.load(open(inp, "rb"))[int(i)]
    b = Branch(labels, int(degree), int(seed), float(ms), float(roof), float(dress), top == "1", float(fam))
    b.load(rec)
    y = b.settle(y)
    rng, J, n = np.random.default_rng(int(rs)), b.J, b.n
    now = best = (*J.total(y), y)
    print("start", now[:2], f"{time.time() - t0:.0f} s", flush=True)
    it = 0
    while time.time() - t0 < float(seconds) and best[0] > 0.02:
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
            r = J.tune(z, 12, low=1e-16)
            z1 = b.settle(r[1], 4)
            if z1 is None:
                break
            z, v = z1, J.total(z1)
            if len(r[3]) < 12:
                break
        if z1 is None:
            continue
        v = (*J.total(z), z)
        if v[0] < now[0] + 0.5 * rng.exponential() * min(1, now[0]) * (1 - (time.time() - t0) / float(seconds)):
            now = v
        if v[0] < best[0] - 1e-3:
            best = v
            print(it, round(v[0], 3), round(v[1], 3), len(J.p.k), f"{time.time() - t0:.0f} s", flush=True)
            pickle.dump([(best[2], b.rec, best[:2])], open(out, "wb"))
    e = J.excess(best[2])
    print("best", best[:2], J.report(best[2]), "excess", np.round(e, 2), "rounds", it)
    print({k: float(f"{np.exp(v):.1e}") for k, v in zip(b.T.nm, best[2][:n], strict=True)})


if __name__ == "__main__":
    {"start": start, "walk": walk}[sys.argv[1]](*sys.argv[2:])
