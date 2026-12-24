"""Corners of the D-flat polytope of content 28 as minima of V = sum |F|^2 (a2cubed-28-susybreak).

One unremovable term of W makes log V concave in the |v|^2, so V has its minima at corners: 11 even neutral
fields with independent charges and |v|^2 > 0 fixed by the Fayet-Iliopoulos term. There every charge is reached
by at most one product of vevs, of any degree, so all orders are covered: X has an F term if - Q_X = sum w_i Q_i
with integers w_i >= 0 and the finite rules and the H-momentum rule hold (necessary conditions; coefficients 1).
lam solves lam.Q_i = - dV/d|v_i|^2; a scalar j is a tachyon if lam.Q_j < 0 and no mass term M v^w with
M^2 > |lam.Q_j| pairs it. Random walk by simplex pivots, cost = number of tachyons.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE SECONDS SEED [TEMPERATURE] [MASSES 0/1/2]
MASSES = 2 looks for corners with F = 0 at every order and as many heavy pairs as possible (of 27, one Higgs light).
"""

import json
import sys
import time
from collections import Counter

import a2cubed_28_susybreak_lib as L
import networkx as nx
import numpy as np
from scipy.optimize import linprog

MS, MP = 5e17, 2.435e18


class Corners:
    def __init__(self, masses=0):
        b = self.b = L.Base(half=1)
        m, g = b.m, b.m.sets()
        self.masses = masses
        self.even, self.q = np.array(b.even), b.Q[b.even]
        self.tors, self.wt, self.mods, self.r = m.tors, m.wt, m.mods, m.r
        x, hp = b.x, None
        hp = (-x[g["Q"][0]] - x[g["u"][0]]) % 2
        blocks = {t: (g[a], g[c]) for t, (a, c) in L.sy.PAIRS.items()}
        self.kind = {**blocks, "NN": (b.odd, b.odd), "even": (b.even, b.even)}
        assert hp in (0, 1)
        self.pairs = {t: [(i, j) for i in r for j in c if (x[i] + x[j]) % 2 == 0] for t, (r, c) in self.kind.items()}
        self.must = [*g["Q"], *g["u"]]
        self.clash = {(b.even.index(i), b.even.index(j)) for i, j in m.doublets if i in set(b.even) and j in set(b.even)}

    def products(self, base, qi, fields):
        """w (or None) for rows of `fields`: the product of vevs that completes them, of any degree."""
        f = np.array(fields)
        w = -self.b.Q[f].sum(1) @ qi
        n = np.round(w)
        ok = (np.abs(w - n) < 1e-6).all(1) & (n > -0.5).all(1) & (n.sum(1) + f.shape[1] >= 3)
        n = n.astype(int)
        e = self.even[base]
        ok &= ~((self.tors[f].sum(1) + n @ self.tors[e] - self.wt) % self.mods).any(1)
        ok &= (self.r[f].sum(1) + n @ self.r[e] >= 6).all(1)
        return [tuple(a) if o else None for a, o in zip(n.tolist(), ok, strict=True)]

    def corner(self, base):
        q = self.q[base]
        if abs(np.linalg.det(q)) < 1e-9:
            return None
        qi = np.linalg.inv(q)
        x = self.b.xi @ qi
        return (x, qi) if x.min() > 1e-7 else None

    def study(self, base, full=False):
        x, qi = self.corner(base)
        lv = 0.5 * np.log(x)
        on = set(self.even[base].tolist())
        off = [i for i in self.even.tolist() if i not in on]
        f = {i: w for i, w in zip(off, self.products(base, qi, [[i] for i in off]), strict=True) if w}
        if not f and self.masses < 2:
            return {"cost": 99, "F": {}, "x": x}
        if f and self.masses == 2:
            return {"cost": 28 + min(len(f), 20) / 4, "F": f, "x": x, "tachyons": {}, "V": 0.0}
        n = np.array(list(f.values())).reshape(-1, 11)
        v2 = np.exp(2 * n @ lv)                                             # |F_X|^2
        lam = qi @ (-(v2[:, None] * n).sum(0) / x)
        s = self.b.Q @ lam
        u = np.abs(s).max() or 1.0
        bad, heavy = {}, {}
        for t, ps in self.pairs.items():
            ps = [p for p in ps if p[0] not in on and p[1] not in on]
            g = nx.Graph()
            for (i, j), w in zip(ps, self.products(base, qi, ps), strict=True):
                if w:
                    k = np.exp(2 * np.dot(w, lv))
                    if k > max(-s[i], -s[j], 0):
                        g.add_edge(("r", i), ("c", j))
            sides = [("r", self.kind[t][0]), ("c", self.kind[t][1])][: 1 if t in ("NN", "even") else 2]
            for a, fs in sides:
                neg = [i for i in fs if s[i] < -1e-6 * u and i not in on]
                h = nx.Graph()
                h.add_edges_from(((a, i), y) for i in neg if (a, i) in g for y in g[a, i])
                got = {z for e in nx.max_weight_matching(h, maxcardinality=True) for z in e}
                bad.setdefault(t, []).extend(i for i in neg if (a, i) not in got)
            if full or self.masses:
                heavy[t] = len(nx.max_weight_matching(g, maxcardinality=True)) if t not in ("NN", "even") else None
        bad["Q, u"] = [i for i in self.must if s[i] < -1e-6 * u]
        cost = sum(map(len, bad.values()))
        lack = {"D d": 10, "E e": 7, "six": 1, "W3": 1, "Hu L": 8}
        if self.masses:
            cost += (0.3 if f else 1) * sum(max(k - heavy[t], 0) for t, k in lack.items())
        return {"cost": cost, "tachyons": {t: v for t, v in bad.items() if v}, "F": {i: sum(w) for i, w in f.items()},
                "V": float(v2.sum()), "x": x, "lam": lam, "m2": s, "heavy": heavy,
                "clash": sum((a in base and c in base) for a, c in self.clash)}

    def first(self, rng):
        r = linprog(rng.random(len(self.q)), A_eq=self.q.T, b_eq=self.b.xi, bounds=(0, None), method="highs-ds")
        b = np.flatnonzero(r.x > 1e-9)
        return b if r.status == 0 and len(b) == 11 and self.corner(b) else None

    def pivot(self, base, rng):
        x, qi = self.corner(base)
        j = int(rng.integers(len(self.q)))
        if j in base:
            return None
        d = self.q[j] @ qi                                                  # x_base decreases by t d
        ok = d > 1e-9
        if not ok.any():
            return None
        t = np.where(ok, x / np.where(ok, d, 1), np.inf)
        b = base.copy()
        b[int(np.argmin(t))] = j
        return np.sort(b) if self.corner(np.sort(b)) else None


def walk(c, seconds, seed, temp=0.6):
    rng, end, seen, n = np.random.default_rng(seed), time.time() + seconds, {}, 0
    while time.time() < end:
        base = None
        while base is None:
            base = c.first(rng)
        r = c.study(base)
        for _ in range(1500):
            if time.time() > end:
                break
            b = c.pivot(base, rng)
            if b is None:
                continue
            k = tuple(b.tolist())
            if k not in seen:
                seen[k] = s = c.study(b)
                n += 1
            s = seen[k]
            if s["cost"] <= r["cost"] - temp * np.log(rng.random()):
                base, r = b, s
    return seen, n


def main(seconds=60, seed=0, temp=0.6, masses=0):
    c = Corners(int(masses))
    seen, n = walk(c, float(seconds), int(seed), float(temp))
    if c.masses == 2:
        ok = sorted(((s["cost"], k) for k, s in seen.items() if not s["F"]))
        print("corners", n, "F = 0 at every order", len(ok), Counter(27 - round(a) for a, _ in ok))
        best = [{"set": list(map(int, k)), "heavy": seen[k]["heavy"], "|v|": np.sqrt(seen[k]["x"]).round(3).tolist(),
                 "hidden doublets doubled": seen[k]["clash"]} for _, k in ok[:12]]
        for r in best:
            print(r)
        return {"corners": n, "F = 0 at every order": len(ok), "best": best}
    flat = [k for k, s in seen.items() if s["cost"] == 99]
    live = {k: s for k, s in seen.items() if s["cost"] < 99}
    print("corners", n, "with F = 0 at every order", len(flat), "with an F term", len(live))
    print("tachyons: corners", dict(sorted(Counter(sum(map(len, s["tachyons"].values())) for s in live.values()).items())))
    print("lowest order of F (vevs): corners", dict(sorted(Counter(min(s["F"].values()) for s in live.values()).items())))
    out = []
    for k, s in sorted(live.items(), key=lambda y: (y[1]["cost"], y[1]["V"]))[:12]:
        s = c.study(np.array(k), True)
        ms = np.sqrt(np.abs(s["m2"]).max()) * MS
        rec = {"set": list(map(int, k)), "tachyons": s["tachyons"], "F": s["F"], "sqrt V": np.sqrt(s["V"]),
               "|v|": np.sqrt(s["x"]).round(3).tolist(), "largest soft mass GeV": float(ms),
               "gravitino GeV": float(np.sqrt(s["V"] / 3) * MS**2 / MP), "heavy": s["heavy"], "hidden doublets doubled": s["clash"]}
        out.append(rec)
        print(rec)
    return {"corners": n, "F = 0 at every order": len(flat), "best": out,
            "tachyons": dict(Counter(sum(map(len, s["tachyons"].values())) for s in live.values()))}


if __name__ == "__main__":
    res = main(*sys.argv[1:])
    p = L.DATA / "a2cubed_28_susybreak_vertices.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[" ".join(sys.argv[1:])] = res
    p.write_text(json.dumps(old, separators=(",", ":"), default=float) + "\n")
