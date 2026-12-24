"""Auxiliary-field directions lam for a minimum held by the Fayet-Iliopoulos term (a2cubed-28-susybreak).

lam = vector of the 11 broken D fields; mass^2 of scalar j is lam.Q_j. A lam is a candidate if
  lam.Tr q > 0 (forced by D = 0);  lam.Q >= 0 on the three Q, the three u and H_u(121);
  the even neutral fields with lam.Q <= 0 (the only ones that may have a vev) solve D = 0, rank 11;
  every odd neutral or charged field with lam.Q < 0 has a mass partner through vevs of those fields.
Random walk on extreme lam: 10 independent fields with lam.Q = 0, one exchanged at a time.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KM KM0 SECONDS SEED
"""

import sys
import time

import a2cubed_28_susybreak_lib as L
import a2cubed_28_susybreak_search as S
import a2cubed_vacua as av
import networkx as nx
import numpy as np
from scipy.optimize import linprog


class Rays:
    def __init__(self, km=5, km0=5, b=None, e=None):
        self.b = b or L.Base(half=1)
        self.e = e or av.Parity(3, km)
        b, e, g = self.b, self.e, self.e.m.sets()
        self.Q = b.Q
        name = {t: (g[a], g[c]) for t, (a, c) in L.sy.PAIRS.items() if t != "Hu L"}
        name["H H"] = [g["Hu+"][i] for i in e.hu], [g["L-"][j] for j in e.hd]
        name["h l"] = ([x for i, x in enumerate(g["Hu+"]) if i not in e.hu],
                       [x for j, x in enumerate(g["L-"]) if j not in e.hd])
        self.name = name
        sup, ent = [], []
        for t, (_, tab) in e.tab.items():
            for (i, j), ss in tab.items():
                sup += [sorted(x) for x in ss]
                ent += [(("r", name[t][0][i]), ("c", name[t][1][j]))] * len(ss)
        for (i, j), ss in S.neutral_table(e, b.odd, km0).items():
            i, j = b.odd[i], b.odd[j]
            for y in {(i, j), (j, i)}:
                sup += [sorted(x) for x in ss]
                ent += [(("r", y[0]), ("c", y[1]))] * len(ss)
        self.sup = np.zeros((len(sup), len(e.ids)), bool)
        for k, x in enumerate(sup):
            self.sup[k, x] = True
        self.ent = ent
        self.rows = [f for t in name for f in name[t][0]] + b.odd
        self.cols = [f for t in name for f in name[t][1]]
        self.must = [*g["Q"], *g["u"], 121]
        self.unit = -b.xi / np.linalg.norm(b.xi)

    def heavy(self, on):
        """Graph of the mass terms made of the vevs `on` (mask over the even fields)."""
        g = nx.Graph()
        ok = ~(self.sup & ~on).any(1)
        g.add_edges_from({self.ent[k] for k in np.flatnonzero(ok)})
        return g

    def tachyons(self, x, on):
        """Fields with x = lam.Q < 0 that no matching can make heavy (rows and columns separately)."""
        g, bad = self.heavy(on), []
        for s, fs in (("r", self.rows), ("c", self.cols)):
            neg = [f for f in fs if x[f] < -1e-7]
            w = nx.Graph()
            w.add_edges_from((u, v) for f in neg if (s, f) in g for u, v in ((((s, f), n)) for n in g[s, f]))
            m = nx.max_weight_matching(w, maxcardinality=True)
            got = {n for y in m for n in y}
            bad += [f for f in neg if (s, f) not in got]
        return bad

    def flat(self, on):
        idx = [self.e.ids[i] for i in np.flatnonzero(on)]
        q = self.Q[idx]
        if len(idx) < 11:
            return False
        r = linprog(np.zeros(len(idx)), A_eq=q.T, b_eq=self.b.xi / np.linalg.norm(self.b.xi), bounds=(0, None), method="highs")
        return r.status == 0

    def cost(self, lam):
        x = self.Q @ lam
        neg = np.maximum(-x[self.must], 0)
        c = 3 * int((neg > 1e-7).sum())
        if lam @ self.unit < 1e-6:
            c += 5
        on = x[self.e.ids] < 1e-7
        bad = self.tachyons(x, on)
        c += len(bad)
        if c < 4 and not self.flat(on):
            c += 4
        return c, bad, on

    def lam(self, zero):
        q = self.Q[zero]
        s, vt = np.linalg.svd(q)[1:]
        if s[-1] < 1e-7:
            return None
        v = vt[-1]
        v = v if v @ self.unit > 0 else -v
        x = np.abs(self.Q @ v)
        return v / x[x > 1e-7].min()


def walk(r, seconds=60, seed=0, temp=0.7):
    rng, end = np.random.default_rng(seed), time.time() + seconds
    pool = np.array([f for f in range(len(r.Q)) if np.abs(r.Q[f]).max() > 1e-9])
    found, n = {}, 0
    while time.time() < end:
        z = None
        while z is None:
            zero = [101, 85, *rng.choice(pool, 8, replace=False)]
            z = r.lam(zero)
        c = r.cost(z)
        for _ in range(400):
            if time.time() > end:
                break
            y = list(zero)
            y[rng.integers(2, 10)] = int(rng.choice(pool))
            v = r.lam(y)
            if v is None:
                continue
            d = r.cost(v)
            n += 1
            if d[0] <= c[0] - temp * np.log(rng.random()):
                zero, z, c = y, v, d
                if c[0] == 0:
                    found[tuple(np.round(r.Q @ z, 3).tolist())] = z
    return found, n


if __name__ == "__main__":
    km, km0, sec, seed = map(int, sys.argv[1:5])
    r = Rays(km, km0)
    f, n = walk(r, sec, seed)
    print("tried", n, "candidates", len(f))
    for x, z in list(f.items())[:20]:
        x = np.array(x)
        on = x[r.e.ids] < 1e-7
        print("on allowed", int(on.sum()), "values", np.unique(x[r.e.ids]).tolist()[:12], "negative odd", int((x[r.b.odd] < 0).sum()),
              "Q", x[r.must].tolist())
    np.save(f"/tmp/sb_rays_{seed}.npy", np.array(list(f.values())))
