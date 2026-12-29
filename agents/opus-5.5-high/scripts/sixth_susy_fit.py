# ruff: noqa: E501, E741
r"""One vacuum with every mass fixed by the sizes of the neutral values: forces, light Yukawas and mu together  (task sixth-susy, step 4)

Which products exist: exact at any order (sixth_susy_orders.exact).  Coefficients beyond three fields: fixed numbers of size 0.7-1.3 with random sign (assumed, not computed).  So a fit here says "compatible" and never "predicted".
All masses, at many points at once (batches), so that gradients are finite differences in one call.
Run: python FILE VACUA.pkl NUMBER SECONDS OUT.pkl [forces]
"""
import pickle
import sys
import time

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from scipy.optimize import minimize
from sixth_susy_look import parities
from sixth_susy_point import UNIT, Full
from sixth_susy_signs import Cocycle
from sixth_susy_yukawa import Model

GOAL = {"top": .4, "c/t": .006, "s/b": .03, "m/t": .08, "b/tau": (.4, 1.5), "V": .06}


class Fit:
    def __init__(self, P, kY, light=True, draws=1):
        M, a, odd = P.M, P.M.at, P.odd
        self.P, self.kY, self.R = P, kY, np.maximum(P.R, 0)
        self.S = np.maximum(P.corner, 0)
        self.B = [(nm, y, q, *e, na, nb, shifts(f"{nm} {y}") * 2) for nm, y, q, e, na, nb in P.blocks]
        g = np.random.default_rng(7)                                    # further sets of assumed coefficients: a point must not live on one accidental cancellation
        self.D = [self.B] + [[(nm, y, q, r, c, E, np.where(E.sum(1) > 1.5, g.choice([-1, 1], len(s)) * g.uniform(.7, 1.3, len(s)), s), na, nb, b) for nm, y, q, r, c, E, s, na, nb, b in self.B] for _ in range(draws - 1)]
        if not light:
            return
        pick = lambda k, o: a[k][odd[a[k]] == o]                        # noqa: E731
        Hu, Hd = pick("Hu+", False), pick("L-", False)
        root = np.r_[M.w[0], np.zeros(11)]
        find = lambda i, z: int(np.flatnonzero(np.abs(M.X - (M.X[i] + z * root)).max(1) < 1e-6)[0])   # noqa: E731
        Hum, Hdp = [find(i, -1) for i in Hu], [find(i, 1) for i in Hd]
        P.W, P.deepest = P.W[:3], 9                                     # Yukawas: products of up to nine values
        self.H = (P.fixed(Hu, Hd), len(Hu), len(Hd))
        self.heavy = {k: (P.fixed(pick(m, True), pick(k, True)), len(pick(m, True)), len(pick(k, True))) for k, m in (("u", "~u"), ("d", "~d"), ("e", "~e"), ("L-", "Hu+"))}
        self.Y = {}
        for n, A, C, hs in (("up", "Q+", "u", Hum), ("down", "Q-", "d", Hdp), ("lepton", "L-", "e", Hdp)):
            A, C = pick(A, True), pick(C, True)
            e = [P.fixed(A, C, (h,)) for h in hs]
            l = np.concatenate([np.full(len(x[0]), i) for i, x in enumerate(e)]).astype(int)
            self.Y[n] = (l, *(np.concatenate([x[k] for x in e]) for k in range(4)), len(hs), len(A), len(C))

    def mat(self, e, na, nb, L):
        r, c, E, s = e
        Z = np.zeros((len(L), na, nb))
        if len(s):
            np.add.at(Z, (slice(None), r, c), s * np.exp(np.clip(L @ E.T / 2, -300, 50)))
        return Z

    def sizes(self, z):
        z = np.atleast_2d(z)
        k = len(self.S)
        w = np.exp(z[:, 1:1 + k] - z[:, 1:1 + k].max(1)[:, None])
        return np.log(np.maximum(w / w.sum(1)[:, None] @ self.S + np.exp(z[:, 1 + k:]) @ self.R, 1e-40)), 1 + 9 / (1 + np.exp(-z[:, 0]))

    def all(self, z, light=True):
        L, x = self.sizes(z)
        g = (4 * np.pi / x)**.5
        t = np.log(5.27e17 * g / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - t[:, None] * np.array(B) - x[:, None] * np.array([self.kY, 1, 1])
        mass = {}
        for nm, y, q, r, c, E, s, na, nb, b in sum(self.D, []):
            m = np.linalg.svd(self.mat((r, c, E, s), na, nb, L), compute_uv=False) * UNIT * g[:, None]
            if (nm, y, q) == ("(1,2)", 3., False):
                m = m[:, :-1]
            mass.setdefault(f"{nm} {y:g} {'odd' if q else 'even'}", m)
            rhs = rhs - 1 / len(self.D) * np.clip(-np.log(np.maximum(m, 1e-300)) / 2 / np.pi, 0, t[:, None]).sum(1)[:, None] * b
        out = {"rhs": rhs, "mass": mass, "g": g, "x": x, "X": np.exp(L)}
        if not light:
            return out
        U, s, V = np.linalg.svd(self.mat(*self.H, L))
        hu, hd = U[:, :, -1], V[:, self.H[1] - 1] if self.H[1] == self.H[2] else V[:, -1]
        l = {}
        for k, (e, na, nb) in self.heavy.items():
            l[k] = np.linalg.svd(self.mat(e, na, nb, L))[2][:, -3:]
        Ys = {}
        for n, (h, r, c, E, s2, nh, na, nb) in self.Y.items():
            Z = np.zeros((len(L), nh, na, nb))
            np.add.at(Z, (slice(None), h, r, c), s2 * np.exp(np.clip(L @ E.T / 2, -300, 50)))
            Z = np.einsum("bh,bhij->bij", hu if n == "up" else hd, Z)
            Ys[n] = Z @ np.swapaxes(l[{"up": "u", "down": "d", "lepton": "e"}[n]], 1, 2)
        Ys["lepton"] = l["L-"] @ Ys["lepton"]
        su, sd, sl = (np.linalg.svd(Ys[n]) for n in ("up", "down", "lepton"))
        return out | {"mu": s[:, -1] * UNIT * g, "next": s[:, -2] * UNIT * g, "up": su[1], "down": sd[1], "lepton": sl[1], "V": np.abs(np.swapaxes(su[0], 1, 2) @ sd[0])}

    def terms(self, z, only=False):
        o = self.all(z, not only)
        up = lambda v, b: np.maximum(0, np.log(np.maximum(v, 1e-30) / b))**2    # noqa: E731
        dn = lambda v, b: np.maximum(0, np.log(b / np.maximum(v, 1e-30)))**2    # noqa: E731
        T = {"forces": 4 * (o["rhs"]**2).sum(1), "X": 50 * up(o["X"].max(1), 1.)}
        if only:
            return T
        u, d, l, G = o["up"], o["down"], o["lepton"], GOAL
        return T | {"top": 4 * dn(u[:, 0], G["top"]), "c/t": up(u[:, 1] / u[:, 0], G["c/t"]), "s/b": up(d[:, 1] / d[:, 0], G["s/b"]), "m/t": up(l[:, 1] / l[:, 0], G["m/t"]),
                    "b/tau": up(d[:, 0] / l[:, 0], G["b/tau"][1]) + dn(d[:, 0] / l[:, 0], G["b/tau"][0]), "V": up(np.sqrt(np.maximum(0, 1 - o["V"][:, 0, 0]**2)), G["V"])}

    def cost(self, z, only=False):
        return sum(self.terms(z, only).values())

    def run(self, seconds, only=False, seed=0, low=-14):
        t0, res, s = time.time(), [], seed
        n, h = len(self.R) + len(self.S) + 1, 1e-5
        bounds = [(-6, 6)] + [(-30, 1)] * (n - 1)

        def f(z):
            c = self.cost(z + np.vstack([np.zeros(n), h * np.eye(n)]), only)
            return c[0], (c[1:] - c[0]) / h
        while time.time() - t0 < seconds:
            r = np.random.default_rng(s)
            Z = np.c_[r.normal(size=300), r.uniform(low, 0, (300, n - 1))]
            z = Z[np.argmin(self.cost(Z, only))]
            for _ in range(2):
                b = minimize(f, z, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": 300})
                z = b.x + r.normal(scale=.3, size=n)
            res.append((float(b.fun), s, b.x))
            s += 1
            if b.fun < .05:
                break
        return sorted(res, key=lambda t: t[0])

    def show(self, z):
        o = self.all(z)
        f = lambda v: [f"{x:.1e}" for x in v]                           # noqa: E731
        s = 5.27e17 * o["g"][0]
        print(f"  1/alpha {o['x'][0]:.2f}  misses {o['rhs'][0].round(2).tolist()}  X {o['X'].min():.1e}..{o['X'].max():.2f}  terms", {k: round(float(v[0]), 2) for k, v in self.terms(z).items() if v[0] > .01})
        print("  up", f(o["up"][0]), "down", f(o["down"][0]), "lepton", f(o["lepton"][0]), "|V| row of top", o["V"][0][0].round(3).tolist(), f"mu {o['mu'][0] * s:.1e} GeV, next {o['next'][0] * s:.1e}")
        print("  lightest pairs (GeV):", {k: f(np.sort(m[0])[:3] * s) for k, m in o["mass"].items()}, flush=True)


def load(d, r, tag="e6", light=True, draws=1):
    """r: (parity record with z, _, vacuum)."""
    M = Model(tag, d["V"], d["c"], d["w"], d["Y"])
    _, X, _ = parities(M)
    odd = (X @ np.array(r[0]["z"]) % 2).astype(bool)
    return Fit(Full(M, odd, r[2]["on"], Cocycle(M), 4), d["kY"], light, draws)


if __name__ == "__main__":
    import json
    D = [d for d in json.load(open(sys.argv[5])) if d["V"][:3] == [0, 23, 37] and d["kY"] == 3][0]
    t0 = time.time()
    F = load(D, pickle.load(open(sys.argv[1], "rb"))[int(sys.argv[2])])
    print("moduli", np.linalg.matrix_rank(F.R), "of", len(F.R), "rays; built", round(time.time() - t0), "s", flush=True)
    for only in (True, False):
        r = F.run(float(sys.argv[3]), only)
        print("only forces" if only else "all together", len(r), "starts, best", [round(x[0], 2) for x in r[:6]])
        F.show(r[0][2])
        pickle.dump(r, open(f"{sys.argv[4]}_{int(only)}.pkl", "wb"))
