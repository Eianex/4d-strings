# ruff: noqa: E501
"""Content 51: can L H_u N be absent at EVERY order of W? Search over functionals y (a2cubed-51-neutrinos).

If y.q >= 0 for every vev, an operator O with y(O) > 0 never appears in W, at any order. For each y the largest set is
S(y) = {X = 0 singlets with y.q >= 0}. The light neutrinos are massless in W when no matching of the operators with y(O) <= 0
gives mass to the 42 pairs of heavy neutral fields and to one neutrino. Pair masses, bottom and tau: real terms with at most 6
vevs. y = projection of a random vector on the complement of a few charges, so that opposite charges can stay in S.
Run: python FILE STEPS SEEDS FIRST OUT.jsonl [WARM.jsonl]
"""

import json
import sys
import time

import a2cubed_51_neutrinos_search as se
import numpy as np

BIG = se.BIG


class Cone:
    def __init__(self):
        t = self.t = se.Tables(6)
        c = t.c
        u, sv, _ = np.linalg.svd((c.q.astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))).T, full_matrices=False)
        q = c.q.astype(float) / 432 @ np.linalg.cholesky(c.g.astype(float))
        a = q[t.ids]
        u, sv, _ = np.linalg.svd(a.T, full_matrices=False)
        self.u = u[:, sv > 1e-8 * sv[0]]                               # 14 directions of the vevs
        self.q = q @ self.u                                           # projection: enough for the functional y
        self.v = self.q[t.ids]
        g = t.g["H L"]
        hu = c.comp((se.HU, 0), 0, 0, -1)
        self.hu = self.q[hu]
        self.h = self.q[[i for _, i in g[0]]]
        self.l = self.q[[i for _, i in g[1]]]
        self.top = next(i for i, (k, _) in enumerate(g[0]) if k[0] == se.HU)
        self.nb = self.q[[i for _, i in t.nb]]
        self.nn = self.q[[i for _, i in t.nn]]

    def graph(self, y):
        """0 where the operator may exist at some order, BIG where y forbids it."""
        def g(a, b, s=0.0):
            return np.where((a @ y)[:, None] + (b @ y)[None] + s > 1e-7, BIG, 0)
        t = self.t
        return g(self.h, self.l), g(self.nb, self.nn), g(self.l[t.lx[2]], self.nn, float(self.hu @ y))

    def cost(self, y):
        t = self.t
        s = sum(1 << b for b in np.flatnonzero(self.v @ y > -1e-7))
        for v in t.twin:                                              # one component of a hidden doublet: keep the first allowed
            if all(s >> b & 1 for b in v):
                s &= ~(1 << v[1])
        f = t.flat(s)
        if not f:
            return 80.0 - bin(s).count("1") * 0.3, None, 0
        r = se.evaluate(t, f)
        hl, nn, nu = self.graph(y)
        p = [i for i in t.hx[2] if i != self.top]
        five = hl[np.ix_([*p, self.top], t.lx[1])]
        r["mu at some order"] = bool(se.weight(five) < BIG / 2)
        w = se.neutrino(nn, hl[np.ix_(t.hx[1], t.lx[2])], nu)[0]
        r["neutrinos with mass in W at some order"] = int(sum(x < BIG / 2 for x in w))
        z = 6 * r["massless pairs"] + 3 * max(0, 7 - r["mu entries"]) + 2 * r["mu at some order"]
        z += 60 * (r["up"][0] > 0) + 5 * r["neutrinos with mass in W at some order"]
        z += sum(2 * min(12, max(0, r[o][0] - 4)) for o in ("down", "lepton")) + 1.5 * (r["Q of the bottom"] != 59)
        return z, r, f

    def y(self, g, z):
        if z:
            q, _ = np.linalg.qr(self.v[z].T)
            g = g - q @ (q.T @ g)
        n = np.linalg.norm(g)
        return g / n if n > 1e-6 else g

    def anneal(self, steps, seed, start=None):
        rng = np.random.default_rng(seed)
        g, z = (rng.normal(size=self.v.shape[1]), []) if start is None else start
        c, r, f = self.cost(self.y(g, z))
        best = c, r, f, self.y(g, z)
        for n in range(steps):
            temp = 6 * (1 - n / steps) + 0.3
            g2, z2 = g / np.linalg.norm(g), list(z)
            k = rng.random()
            if k < 0.65:
                g2 = g2 + rng.normal(size=len(g)) * rng.choice([0.02, 0.05, 0.12, 0.3])
            elif k < 0.85 and len(z2) < 9:
                y = self.y(g2, z2)
                near = np.argsort(np.abs(self.v @ y))
                near = [i for i in near if abs(self.v[i] @ y) > 1e-7][:12]
                if near:
                    z2.append(int(rng.choice(near)))
            elif z2:
                z2.pop(int(rng.integers(len(z2))))
            c2, r, f = self.cost(self.y(g2, z2))
            if c2 <= c or rng.random() < np.exp((c - c2) / temp):
                g, z, c = g2, z2, c2
            if c2 < best[0]:
                best = c2, r, f, self.y(g2, z2)
        return best


def main(steps, seeds, first, out):
    t0 = time.time()
    k = Cone()
    with open(out, "a", encoding="utf8") as fo:
        for seed in range(int(first), int(first) + int(seeds)):
            c, r, f, y = k.anneal(int(steps), seed)
            print(seed, round(c, 1), bin(f).count("1"), r, f"{time.time() - t0:.0f} s", flush=True)
            fo.write(json.dumps({"seed": seed, "cost": c, "set": [k.t.keys[b] for b in range(50) if f >> b & 1], **(r or {}), "y": y.tolist()}) + "\n")
            fo.flush()


if __name__ == "__main__":
    main(*sys.argv[1:])
