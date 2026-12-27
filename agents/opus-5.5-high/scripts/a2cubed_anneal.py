# ruff: noqa: E501
"""Vacuum sets of content 28 by annealing, with the exact solvability test of F = 0 (a2cubed-28).

A = set of even neutral components with a vev, at most one member of each hidden doublet. Conditions, counted as
penalties: D = 0 with the Fayet-Iliopoulos term and every vev of A non-zero (linear program), rank 11, no term of W
made of A up to degree KW, F equations of the fields outside A solvable with every vev non-zero for generic
coefficients (generic rank of the ratios of terms = number of equations), no mass term for H_u(121) up to KH vevs (MU > 0: at any order, by charge). Only terms of an
F equation with at most one vev more than its lowest one count, so that vevs of one size can balance them.
Gain: heavy pairs by matching (upper bounds of ranks) up to KM vevs. A set with penalty 0 is a proof of existence of
the vacuum to that degree for generic coefficients; the best value found is NOT an upper bound (it is a search).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KW KM SECONDS SEED [START as "[...]"]
"""

import itertools
import json
import sys
import time

import a2cubed_orders as ao
import a2cubed_vacua as av
import numpy as np
from scipy.optimize import linprog, nnls

# criteria added on 24 December: the sextet and the weak triplet should stay light to high order, the up matrix of
# H_u(121) should have rank 3; down and lepton matrices with any H_d (upper bounds, up to 4 vevs)
GAIN = {"D d": 1.0, "E e": 1.0, "six": -0.4, "W3": -0.4, "H H": 3.0, "h l": 1.0, "up": 0.5, "down": 0.2,
        "lep": 0.1}


KH = 6                                              # no mass term for H_u(121) up to this number of vevs
MU = 0.0                                            # price of each H_d that H_u(121) may pair with


class Score:
    def __init__(self, kw, km, seed=0):
        self.e = e = av.Parity(kw, km)
        self.n, mo = len(e.ids), e.mo
        self.rng = np.random.default_rng(seed)
        rows = [r for d in range(3, kw + 1) for r in mo.find((), d).tolist() if mo.present((), r)]
        self.w = np.array([np.bincount(r, minlength=self.n) for r in rows])
        self.ws = self.w > 0
        i, f = np.nonzero(self.ws)                                       # term i derived by field f
        self.d = self.w[i].copy()
        self.d[np.arange(len(i)), f] -= 1
        lone = self.d[np.arange(len(i)), f] == 0                         # f itself may stay off
        self.d, self.df = self.d[lone], f[lone]
        self.ds = self.d > 0
        self.dr = self.rng.normal(size=len(self.d))
        self.clash = [(e.ids.index(a), e.ids.index(b)) for a, b in e.m.x.clash]
        q, t = e.m.x.system(e.ids)
        self.q, self.t = q, t
        self.sup, self.ent = [], []
        self.top = [e.m.sets()["Hu-"][i] for i in e.hu].index(121)
        self.free = e.m.free[e.ids].astype(float)
        gs = e.m.sets()
        self.higgs = [(e.m.free[gs["Hu+"][gs["Hu-"].index(121)]] + e.m.free[gs["L-"][j]]).astype(float) for j in e.hd]
        for t, (_, ent) in e.tab.items():
            for (a, b), ss in ent.items():
                for x in ss:
                    y = np.zeros(self.n, bool)
                    y[list(x)] = True
                    self.sup.append(y)
                    self.ent.append((t, a, b))
        g = e.m.sets()
        lep = [x for j, x in enumerate(g["L+"]) if j not in e.hd]
        for name, rows, cols in (("down", g["Q"], g["d"]), ("lep", lep, g["e"])):
            for (i, x), (j, y), h, k in itertools.product(enumerate(rows), enumerate(cols), e.hd, range(min(km, 4) + 1)):
                z = x, y, g["L-"][h]
                for r in mo.find(z, k).tolist():
                    if mo.present(z, r):
                        z1 = np.zeros(self.n, bool)
                        z1[r] = True
                        self.sup.append(z1)
                        self.ent.append((name, i, j))
        for (i, x), (j, y), k in itertools.product(enumerate(g["Q"]), enumerate(g["u"]), range(km + 1)):
            for r in mo.find((x, y, 121), k).tolist():
                if mo.present((x, y, 121), r):
                    z = np.zeros(self.n, bool)
                    z[r] = True
                    self.sup.append(z)
                    self.ent.append(("up", i, j))
        top, mo = g["Hu+"][e.hu[self.top]], ao.Monomials(e.m, (KH + 1) // 2, e.ids)
        for (j, y), k in itertools.product(enumerate(e.hd), range(km + 1, KH + 1)):
            for r in mo.find((top, g["L-"][y]), k).tolist():
                if mo.present((top, g["L-"][y]), r):
                    z = np.zeros(self.n, bool)
                    z[r] = True
                    self.sup.append(z)
                    self.ent.append(("H H", self.top, j))
        self.sup = np.array(self.sup)

    def cheap(self, a):
        off = ~a
        pen = {"clash": sum(a[i] and a[j] for i, j in self.clash)}
        pen["W"] = int((~(self.ws & off).any(1)).sum())
        k = ~(self.ds & off).any(1) & off[self.df]
        if k.any():
            num, d, r = self.df[k], self.d[k], self.dr[k]
            names, num = np.unique(num, return_inverse=True)
            deg = d.sum(1)
            low = np.full(len(names), 99)
            np.minimum.at(low, num, deg)
            z = deg <= low[num] + 1                                      # only terms that vevs of one size can balance
            num, d, r = num[z], d[z], r[z]
            m = np.zeros((len(names), self.n))
            np.add.at(m, num, r[:, None] * d)                            # sum of random x exponents ...
            z = np.zeros(len(names))
            np.add.at(z, num, r)
            _, first = np.unique(num, return_index=True)
            m -= z[:, None] * d[first]                                   # ... minus the first term: ratios
            pen["F"] = len(names) - int(np.linalg.matrix_rank(m, 1e-7))
            self.neq = len(names)
        else:
            pen["F"], self.neq = 0, 0
        ent = {self.ent[i] for i in np.nonzero(~(self.sup & off).any(1))[0]}
        pen["Hu"] = sum(t == "H H" and i == self.top for t, i, _ in ent)
        rk = {t: ao.matching([(("r", i), ("c", j)) for u, i, j in ent if u == t and not (t == "H H" and i == self.top)])
              for t in GAIN}
        return pen, rk

    def mu(self, a):
        """Number of H_d whose mass term with H_u(121) some order of vevs of A allows by charge (15 U(1) charges)."""
        return sum(nnls(self.free[a].T, -h)[1] < 1e-7 for h in self.higgs)

    def flat(self, a):
        """(gauge rank missing, 1 if D = 0 has no solution with every vev of A non-zero)."""
        on = np.nonzero(a)[0]
        q = self.q[:, on]
        miss = 11 - int(np.linalg.matrix_rank(q, 1e-7)) if len(on) else 11
        c = np.zeros(len(on) + 1)
        c[-1] = -1
        r = linprog(c, A_eq=np.c_[q, np.zeros(len(q))], b_eq=self.t, bounds=[(0, None)] * len(on) + [(0, 1)],
                    A_ub=np.c_[-np.eye(len(on)), np.ones(len(on))], b_ub=np.zeros(len(on)), method="highs")
        return miss, int(not (r.status == 0 and r.x[-1] > 1e-6))


def run(kw=7, km=6, seconds=300, seed=0, start=None):
    t0, s = time.time(), Score(int(kw), int(km), int(seed))
    rng = s.rng
    print("even", s.n, "terms of W", len(s.w), "terms of dW", len(s.d), "H_u rows", sum(t == "H H" and i == s.top for t, i, _ in s.ent), "mass supports", len(s.sup), "clash", len(s.clash),
          round(time.time() - t0), "s", flush=True)
    a = np.zeros(s.n, bool)
    a[json.loads(start) if start else rng.permutation(s.n)[:28]] = True
    price = {"clash": 3.0, "W": 1.0, "F": 1.0, "Hu": 1.5}

    def total(x, need=-np.inf):
        pen, rk = s.cheap(x)
        v = sum(GAIN[t] * r for t, r in rk.items()) - sum(price[k] * min(p, 12) for k, p in pen.items())
        if v < need:
            return v, None
        miss, bad = s.flat(x)
        pen["mu"] = s.mu(x) if MU else 0
        return v - 1.5 * miss - 3 * bad - MU * pen["mu"], (pen, rk, miss, bad, s.neq)

    v, info = total(a)
    best, count, end, found = -99, 0, time.time() + float(seconds), {}
    print("start", v, info, flush=True)
    while time.time() < end:
        temp = 0.25 + 0.75 * (0.5 + 0.5 * np.cos(2 * np.pi * (time.time() - t0) / 60))
        b = a.copy()
        b[rng.integers(s.n)] ^= True
        if rng.random() < 0.6:
            b[rng.integers(s.n)] ^= True
        need = v + temp * np.log(rng.random() + 1e-300)
        w, i = total(b, need)
        count += 1
        if i is None or w < need:
            continue
        a, v, info = b, w, i
        pen, rk, miss, bad, neq = i
        if not any(pen.values()) and not miss and not bad:
            on = tuple(np.nonzero(a)[0].tolist())
            if v > best:
                best = v
                print("valid:", round(v, 1), rk, "|A|", len(on), "F equations", neq, "moduli", len(on) - 11, "A", list(on),
                      count, round(time.time() - t0), "s", flush=True)
            found[on] = v
    print("evaluations", count, "valid sets", len(found), "best", best, "last", v, info, flush=True)
    p = ao.ru.DATA / "a2cubed_28_annealed.json" if hasattr(ao, "ru") else None
    if p:
        old = json.loads(p.read_text()) if p.exists() else {}
        old.setdefault(f"{kw} {km}", []).extend([v, list(on)] for on, v in sorted(found.items(), key=lambda x: -x[1])[:12])
        old[f"{kw} {km}"] = sorted(old[f"{kw} {km}"], reverse=True)[:40]
        p.write_text(json.dumps(old, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    run(*sys.argv[1:])
