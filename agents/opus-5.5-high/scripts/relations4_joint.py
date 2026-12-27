# ruff: noqa: E501
r"""Forces, families, D = 0 and the balance of F at one point, sizes only (task relations-4, parts 2 and 3).

Same sizes as relations4_sizes.py: a product of k vevs is 2.5^(k-1) |v1|..|vk| in a mass or a Yukawa and 2.5^(k-2) .. in F; u = -log |v| between -log ROOF and 9.2.  From random points with D = 0 (charges, anomalous term) a chain of
linear programmes lowers   error of the forces + (excess of the Yukawas over their targets)/2 + (imbalance of every F)/2:
forces    one loop, 1/alpha >= 4, superpartners and the pair from K at 1 to 10 TeV
Yukawas   -log of the eigenvalues, mixing with the heavy pairs and the light Higgs included, at most TARGET (up 0.7, 6, 12; down 5, 7, 11; leptons 5, 7, 12: orders of magnitude at the string scale, tan beta not fixed)
F         log of (largest product / second largest) at most log DELTA, products to TOP vevs, unless the largest is below 1e-7
It finds points, it does not prove that none exists.  Sizes only: phases, nonabelian D and the solution of F are not solved here.
Run: python FILE DEFS CACHE HIDDEN SCRATCH KEYS OUT.jsonl TOP ROOF DELTA STARTS STEPS SECONDS ['forces' to leave the families and F out, 'noF' to leave out F]
"""

import itertools
import json
import sys
import time
from math import log, pi, sqrt

import generic_count_rank as gr
import numpy as np
from relations3_forces import INV, LEVEL, MZ, SM, SUSY
from relations3_hidden import load
from relations3_order9 import HU, Content, L
from relations3_sets import FI
from relations4_forces import B
from relations4_light import judge, left
from relations4_minors import BIG, PEN, SECT, Degrees
from relations4_sizes import PAIR, error
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp

G = log(2.5)
TARGET = {"up": (0.7, 6, 12), "down": (5, 7, 11), "lepton": (5, 7, 12)}
NEVER = 200.0


class Sizes:
    """Least cost of a product with given fields, and its exponents."""

    def __init__(self, m, on):
        self.g, self.m, self.pool, self.full, self.n = Degrees(m, on), m, {}, True, len(on)
        self.memo = {}

    def at(self, u, full):
        self.u, self.full, self.memo = np.asarray(u), full, {}

    def __call__(self, f, bilinear=True):
        k = (tuple(self.m.x[f].sum(0).tolist()), tuple(self.m.c.r[f].sum(0).tolist()))
        if k not in self.memo:
            if k not in self.pool:
                self.pool[k] = [] if self.g(*f) < BIG else None
            p = self.pool[k]
            if p is None:
                self.memo[k] = BIG, None
            else:
                if self.full or not p:
                    e = self.milp(k)
                    if e is not None and not any(np.array_equal(e, q) for q in p):
                        p.append(e)
                # 2.5^(k-1) for a mass (two fields), and the same for a Yukawa (three fields): one power more, of order one
                self.memo[k] = min(((float(e @ self.u) - G * max(e.sum() - 1, 0), i) for i, e in enumerate(p)), default=(BIG, None))
                if self.memo[k][1] is not None:
                    self.memo[k] = self.memo[k][0], p[self.memo[k][1]].astype(float)
        return self.memo[k]

    def milp(self, k):
        g = self.g
        h, c = (self.m.t - np.array(k[0])).astype(float), np.maximum(self.u - G, 1e-2)
        s = milp(np.r_[c, np.zeros(len(g.k))], constraints=LinearConstraint(g.a, np.r_[h, np.full(3, -np.inf)], np.r_[h, -6 - np.array(k[1])]), integrality=np.ones(g.n + len(g.k)),
                 bounds=Bounds(np.r_[np.zeros(g.n), np.full(len(g.k), -1e4)], np.r_[np.full(g.n, 40), np.full(len(g.k), 1e4)]), options={"time_limit": 5})
        return None if s.x is None else np.rint(s.x[: g.n]).astype(int)


def match(c, s):
    """(cost, edges) of the least matching of s rows; None."""
    n, m = c.shape
    if s > min(n, m):
        return None
    p = np.zeros((n + m - s, n + m - s))
    p[:n, :m] = c
    p[n:, m:] = BIG
    i, j = linear_sum_assignment(p)
    v = p[i, j].sum()
    return None if v >= BIG else (float(v), [(a, b) for a, b in zip(i, j, strict=True) if a < n and b < m])


class Point:
    def __init__(self, ct, lab, z, light, ud, top):
        self.ct, self.m, self.on, self.light, self.ud = ct, ct.m, z["zero"], light, ud
        self.n, neu = len(self.on), [int(j) for j in ct.neu]
        self.pos = [neu.index(j) for j in self.on]
        a, b = self.ct.dq[self.pos].T, self.ct.dt * FI
        k = np.abs(a).max(1) > 1e-12
        self.q, self.d0 = a[k], b[k]
        self.s, self.st = Sizes(self.m, self.on), {}
        for j, y in enumerate(self.m.type):
            self.st.setdefault(y, []).append(j)
        self.F = []
        if top:
            t = gr.Terms(lab, 0, [ct.m.c.name[j] for j in self.on])
            for j in z["class t"]:
                e = [np.bincount(np.asarray(w, int), minlength=self.n) for d in range(1, top + 1) for w in t.rows([j], d)]
                if e:
                    self.F.append((ct.m.c.name[j], np.unique(np.array(e), axis=0).astype(float)))
        self.rk = {}

    def matrix(self, a, b, f=None):
        c, e = np.full((len(a), len(b)), BIG), {}
        for p, i in enumerate(a):
            for q, j in enumerate(b):
                v = self.s([i, j]) if f is None else self.yukawa(i, j, f)
                if v and v[-1] is not None:
                    c[p, q], e[p, q] = v[0], v[-1]
        return c, e

    def yukawa(self, i, j, f):
        best = None
        for k, (x, y) in f.items():
            w = self.s([i, j, k]) if k not in (i, j) else (BIG, None)
            if w[1] is not None and (best is None or w[0] + x < best[0]):
                best = w[0] + x, w[1] + y
        return best

    def rank(self, name, c):
        if name not in self.rk:
            r = 0
            while match(c, r + 1):
                r += 1
            self.rk[name] = r
        return self.rk[name]

    def total(self, m, e):
        return sum((e[k] for k in m[1] if k in e), np.zeros(self.n))

    def masses(self):
        out = []
        for k, (a, b) in PAIR.items():
            if a in self.st and b in self.st:
                c, e = self.matrix(self.st[a], self.st[b])
                r = self.rank(k, c)
                if r:
                    out += [(k, c[p], e[p]) for p in match(c, r)[1]]
        return out

    def higgs(self, name, mine, x):
        c, e = self.matrix(self.st[x], mine)
        r = min(self.rank(name, c), len(mine) - 1)
        w = {}
        for s in itertools.combinations(range(len(mine)), len(mine) - r):
            keep = [i for i in range(len(mine)) if i not in s]
            v = match(c[:, keep], r)
            if v:
                g = sum((e[a, keep[b]] for a, b in v[1]), np.zeros(self.n))
                for i in s:
                    if mine[i] not in w or v[0] < w[mine[i]][0]:
                        w[mine[i]] = v[0], g
        lo = min(w.values(), key=lambda v: v[0])
        return {j: (v - lo[0], g - lo[1]) for j, (v, g) in w.items()}

    def yukawas(self):
        hu, hd = self.higgs("hu", self.ud[0], "L"), self.higgs("hd", self.ud[1], "H")
        out = {}
        for name, (a, b, c, d, _) in SECT.items():
            A, B_, C, D = (self.st.get(k, []) for k in (a, b, c, d))
            (y, ey), (mq, eq), (mu, eu) = self.matrix(A, C, hu if name == "up" else hd), self.matrix(A, D), self.matrix(B_, C)
            o = lambda z: np.full(z, BIG)  # noqa: E731
            r = self.rank("h" + name, np.block([[o(y.shape), mq], [mu, o((len(B_), len(D)))]]))
            full = np.block([[y + PEN, mq], [mu, o((len(B_), len(D)))]])
            e = ey | {(p, q + len(C)): v for (p, q), v in eq.items()} | {(p + len(A), q): v for (p, q), v in eu.items()}
            w = [match(full, r + k) for k in range(4)]
            w = [None if v is None else (v[0] - k * PEN, self.total(v, e)) for k, v in enumerate(w)]
            out[name] = [None if w[k + 1] is None or w[k] is None else (w[k + 1][0] - w[k][0], w[k + 1][1] - w[k][1]) for k in range(3)]
        return out

    def balance(self, u, slack):
        """(imbalance, gradient) of every F: second least cost - least cost."""
        out = []
        for name, e in self.F:
            c = e @ u - G * (e.sum(1) - 2)
            k = np.argsort(c)[:2]
            if c[k[0]] < 16:
                out.append((name, float((c[k[1]] if len(k) > 1 else 16) - c[k[0]]) - slack, (e[k[1]] if len(k) > 1 else 0) - e[k[0]]))
        return out

    def onto_d(self, u, lo, hi=9.2):
        """Nearest point with D = 0 of the charges, or None."""
        for _ in range(60):
            p = np.exp(-2 * u)
            r = self.q @ p - self.d0
            if np.abs(r).max() < 1e-12:
                return u
            j = -2 * self.q * p
            s = linprog(np.r_[np.zeros(self.n), 1], A_eq=np.c_[j, np.zeros(len(j))], b_eq=-r, A_ub=np.r_[np.c_[np.eye(self.n), -np.ones(self.n)], np.c_[-np.eye(self.n), -np.ones(self.n)]], b_ub=np.zeros(2 * self.n),
                        bounds=[(a - x, b - x) for a, b, x in zip(np.full(self.n, lo), np.full(self.n, hi), u, strict=True)] + [(0, 2.0)], method="highs")
            if s.x is None:
                return None
            u = np.clip(u + s.x[: self.n], lo, hi)
        return None

    def start(self, rng, lo, hi=9.2):
        """|v|^2 from a random linear programme with D = 0, then moved inside."""
        for _ in range(20):
            s = linprog(rng.exponential(size=self.n), A_eq=self.q, b_eq=self.d0, bounds=[(np.exp(-2 * rng.uniform(2, 5)), np.exp(-2 * lo)) for _ in range(self.n)], method="highs")
            if s.x is not None:
                return np.clip(-np.log(s.x) / 2, lo, hi)
        return None

    def value(self, u, full, slack, mode):
        self.s.at(u, full)
        ms = self.masses()
        by = {}
        for k, w, _ in ms:
            by.setdefault(k, []).append(w)
        e = error(by, self.light)
        y = self.yukawas() if mode != "forces" else {}
        bad = [(v[0] - t, v[1]) if v else (99.0, np.zeros(self.n)) for s, z in y.items() for v, t in zip(z, TARGET[s], strict=True)]
        f = self.balance(u, slack) if mode == "" else []
        return {"error": e, "masses": by, "ms": ms, "y": y, "bad": bad, "F": f, "goal": e[0] + sum(max(v, 0) for v, _ in bad if v < 90) / 2 + sum(max(v, 0) for _, v, _ in f) / 2}

    def step(self, u, o, lo, width, hi=9.2):
        n = self.n
        x, ms = o["error"][1:]
        big = log(5.27e17 * sqrt(4 * pi / x))
        ls = SUSY / 2 / pi + sum((v * B[k] for k, v in self.light.items()), np.zeros(3))
        act = [(k, w, e) for k, w, e in o["ms"] if w > 0]
        r0 = INV - SM * (big - log(MZ)) / 2 / pi - ls * (big - log(ms)) - x * LEVEL - sum((B[k] * w for k, w, _ in act), np.zeros(3))
        a = -sum((np.outer(B[k], e) for k, _, e in act), np.zeros((3, n)))
        soft = [(v, g) for v, g in o["bad"] if v < 90] + [(v, g) for _, v, g in o["F"]]
        nv = n + 3 + len(soft)                                               # du, dx, dlog m_S, miss, slacks
        rows, rhs = [], []
        for sg in (1, -1):
            for q in range(3):
                z = np.zeros(nv)
                z[:n], z[n], z[n + 1], z[n + 2] = sg * a[q], sg * (-LEVEL[q] + (SM[q] / 2 / pi + ls[q]) / 2 / x), sg * ls[q], -1
                rows.append(z)
                rhs.append(-sg * r0[q])
        for i, (v, g) in enumerate(soft):
            z = np.zeros(nv)
            z[:n], z[n + 3 + i] = g, -1
            rows.append(z)
            rhs.append(-v)
        p = np.exp(-2 * u)
        s = linprog(np.r_[np.zeros(n + 2), 1, np.full(len(soft), 0.5)], A_ub=np.array(rows), b_ub=rhs, A_eq=np.c_[-2 * self.q * p, np.zeros((len(self.q), nv - n))], b_eq=self.d0 - self.q @ p,
                    bounds=[(max(lo - w, -width), min(hi - w, width)) for w in u] + [(max(4 - x, -1), 1), (log(1e3) - log(ms), log(1e4) - log(ms)), (0, None)] + [(0, None)] * len(soft), method="highs")
        return None if s.x is None else u + s.x[:n]


def main(defs, cache, hidden, tmp, keys, out, top, roof, delta, starts, steps, seconds, mode=""):
    cs, hs = {r["key"]: r for r in map(json.loads, open(cache))}, {r["key"]: r for r in map(json.loads, open(hidden))}
    top, lo, slack = int(top), -log(float(roof)), log(float(delta))
    for key in keys.split(","):
        h, c = hs[key], Content(cs[key])
        ct = load(defs, key, tmp)
        name = [f"{i}.{x}" for i, x in cs[key]["comp"]]
        assert name == [ct.m.c.name[i] for i in range(len(name))]
        xs = sorted((z for z in h["kept"] if z["D"] == "every charge broken" and z["free"] >= len(z["class t"]) and judge(left(c, np.array(z["x"])), z["classes"])[0] == "kept"), key=lambda z: len(z["class t"]) - z["free"])
        z, t0 = xs[0], time.time()
        v = c.co[:, c.free] @ np.array(z["x"]) + 3 * c.s * c.co[:, c.tors[0]]
        ud = [[i for i, t in enumerate(c.type) if t == q and (v[i] - k) % 9 == 0] for q, k in ((HU, z["classes"][5]), (L, z["classes"][6]))]
        P = Point(ct, f"{tmp}/L_{key}.pkl", z, z["from K"], ud, 0 if mode else top)
        best, ends = None, []
        for s in range(int(starts)):
            if time.time() - t0 > float(seconds):
                break
            u = P.start(np.random.default_rng(s), lo)
            if u is None:
                ends.append(None)
                continue
            o, width, u0 = P.value(u, True, slack, mode), 0.6, u
            for i in range(int(steps)):
                w = P.step(u, o, lo, width)
                w = None if w is None else P.onto_d(w, lo)
                q = None if w is None else P.value(w, i % 3 == 2, slack, mode)
                if q is not None and q["goal"] < o["goal"] - 1e-3:
                    u, o, width = w, q, min(1.2, width * 1.5)
                else:
                    width /= 2
                    o = P.value(u, True, slack, mode)
                    if width < 0.03:
                        break
                if time.time() - t0 > float(seconds):
                    break
            o = P.value(u, True, slack, mode)
            ends.append([round(o["goal"], 2), o["error"][0]])
            if best is None or o["goal"] < best[0]["goal"]:
                best = o, u
            del u0
        rec = {"key": key, "from K": z["from K"], "vevs": P.n, "TOP": top, "roof": float(roof), "delta": float(delta), "mode": mode or "forces, families, F", "ends [goal, error of the forces]": ends, "seconds": round(time.time() - t0)}
        if best:
            o, u = best
            rec |= {"goal": round(o["goal"], 3), "forces": o["error"], "-log masses": {k: sorted(round(w, 1) for w in v) for k, v in o["masses"].items()}, "-log Yukawas": {k: [None if w is None else round(w[0], 1) for w in v] for k, v in o["y"].items()}, "F out of balance by more than DELTA": {k: round(v, 1) for k, v, _ in o["F"] if v > 0.05}, "F that count": len(o["F"]), "on": [ct.m.c.name[j] for j in P.on], "u": [round(float(w), 4) for w in u]}
        print({k: v for k, v in rec.items() if k not in ("on", "u")}, flush=True)
        open(out, "a").write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
