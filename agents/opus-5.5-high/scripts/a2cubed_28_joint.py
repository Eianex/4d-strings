# ruff: noqa: E501
"""One set of vevs of content 28 against all twelve points at once: evaluation and annealing (a2cubed-28-joint).

A = positions among the 67 even neutral fields. Gates: at most one member of each hidden doublet, D = 0 with every vev on, charge
rank 11, no term of W up to degree 7, F = 0 solvable for the equations with a term of at most 5 vevs (generic rank of the ratios of
terms = number of equations; only terms with at most one vev more than the lowest count).
Numbers: vevs at a D-flat point (|v|^2 = y0 exp(q.l), the closest one to equal vevs) or at a solution of F = D = 0; coefficients of
unknown terms of modulus 0.5 to 1.5 with random phase, cubic ones exact. Masses, Yukawas, triplet exchange (a2cubed_28_qqql.py),
forces: one loop with scalars at m_S or the fermion mass, plus the two-loop shift of the content without extras; miss = least
over x and m_S of the largest |error of 1/alpha|.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl anneal SECONDS SEED OUT.json [START "[...]"]
     python FILE TABLE.pkl score "[A]" [DRAWS]
"""

import itertools
import json
import pickle
import sys
import time
from math import log, pi
from pathlib import Path

import a2cubed_28_qqql as qq
import a2cubed_solve as so
import a2cubed_two_loops as tl
import networkx as nx
import numpy as np
from scipy.optimize import least_squares

MS = 1.12 * 1.217e18                                                # 1 / sqrt(alpha') in GeV: the unit of the vevs (a2cubed-28-qqql)
TYPES = {"d": ("M", "mo", 9), "e": ("mE",), "L": ("mL", "mH")}
# Yukawas relative to the top (down and lepton relative to the up-type top): target log10 and half width that costs nothing
WANT = {"yu": ((-5.2, 1.3), (-2.5, 0.9), (0, 9)), "yd": ((-4.7, 1.2), (-3.4, 1.1), (-1.9, 0.9)), "ye": ((-5.0, 1.2), (-2.7, 1.1), (-1.7, 0.9))}


FMS = 10 ** np.arange(3.4, 12.01, 0.4)


class Forces:
    """min over x of max |F_a|, by m_S (FMS); pairs = {type: masses in GeV}. Largest error against the two-loop code 0.4."""

    def __init__(self):
        self.x = np.arange(5.6, 14.01, 0.2)
        m = tl.Model(content={})
        z = np.array([[x, log(s)] for x in self.x for s in FMS])
        self.f0 = m.miss(z).reshape(len(self.x), len(FMS), 3)
        self.end = m.end(self.x)
        self.b = {t: tuple(tl.piece(*tl.EXTRA[t], k)[0] / 2 / pi for k in "fs") for t in tl.EXTRA}
        self.free = np.log(10 ** np.arange(3, 11.1, 1.0))
        self.one = {t: self.shift(t, self.free[:, None]) for t in "6T"}

    def shift(self, t, m):
        """Effect of copies of type t with ln masses m (..., copies): (..., x, m_S, 3)."""
        s = np.maximum(self.end[:, None] - m[..., None, :], 0).sum(-1)
        r = np.maximum(self.end[:, None, None] - np.maximum(m[..., None, None, :], np.log(FMS)[:, None]), 0).sum(-1)
        return s[..., None, None] * self.b[t][0] + r[..., None] * self.b[t][1]

    def __call__(self, pairs):
        """A sextet or weak triplet without a mass term in the table (0) has a free mass from 1 TeV to 1e11 GeV."""
        lack = [t for t in "6T" if pairs[t][0] < 1e3]
        f = self.f0 - sum(self.shift(t, np.log(np.maximum(m, 1.0))) for t, m in pairs.items() if t not in lack)
        f = f[None]
        for t in lack:
            f = (f[:, None] - self.one[t][None]).reshape(-1, *self.f0.shape)
        return np.abs(f).max(3).min((0, 1))


class Joint:
    def __init__(self, table, seed=0, y0=0.01, quick=False):
        with open(table, "rb") as fh:
            d = pickle.load(fh)
        if quick:                                                        # leave out most of the terms of the highest order
            dg = (d["pos"] < d["n"]).sum(1)
            t = [d["names"].index(x) for x in ("M", "mo", "mE", "mL")]
            k = ~(((dg == 8) & np.isin(d["ten"], t)) | (dg == 9))
            d |= {x: d[x][k] for x in ("ten", "ent", "pos", "size")}
        self.d, self.n, self.names, self.y0 = d, d["n"], d["names"], y0
        self.w = np.array([1 << i for i in range(64)], np.uint64)
        p = d["pos"].astype(int)
        self.pos = p
        self.m1, self.m2 = np.zeros(len(p), np.uint64), np.zeros(len(p), np.uint64)
        for c in p.T:
            lo, hi = c < 40, (c >= 40) & (c < self.n)
            self.m1[lo] |= self.w[c[lo]]
            self.m2[hi] |= self.w[c[hi] - 40]
        self.deg = (p < self.n).sum(1)
        self.q, self.t = d["Dq"], d["Dt"]
        self.forces = Forces()
        self.rng = np.random.default_rng(seed)
        self.draw(np.random.default_rng(1000 + seed))
        self.dr = np.random.default_rng(5).normal(size=len(p))
        self.iw, self.iF = self.names.index("W"), self.names.index("dW")
        # row of H_u(top) in mH
        nd = d["shape"]["mH"][1]
        self.murow = (d["ten"] == self.names.index("mH")) & (d["ent"] // nd == d["top"])
        z = np.random.default_rng(6).normal(size=d["shape"]["mH"])       # picks H_u(top) if several pairs are massless
        z[d["top"]] = 0
        self.tiny = 1e-14 * z
        self.tinye = 1e-14 * np.random.default_rng(7).normal(size=d["shape"]["mE"])   # and any three massless e

    def draw(self, rng):
        n, s = len(self.pos), self.d["size"]
        r = np.where(s != 0, s, rng.uniform(.5, 1.5, n))
        self.c = r * np.exp(2j * pi * rng.random(n))

    def active(self, a):
        o1, o2 = (sum(1 << i for i in range(40) if not a[i]), sum(1 << (i - 40) for i in range(40, self.n) if not a[i]))
        return np.flatnonzero(((self.m1 & np.uint64(o1)) | (self.m2 & np.uint64(o2))) == 0)

    def flat(self, on, y0=None):
        """|v|^2 of the D-flat point closest to y0 (equal vevs), or None."""
        y0 = np.full(len(on), self.y0) if y0 is None else y0
        q, t = self.q[on], self.t
        u, s, vt = np.linalg.svd(q, full_matrices=False)
        if s[-1] < 1e-7 * s[0]:
            return None
        x = u * s                                                        # same row space, orthogonal charges
        b, lam = vt @ -t, np.zeros(len(s))
        f = lambda y, z: y.sum() - z @ b  # noqa: E731
        y = y0.copy()
        for _ in range(60):
            g = y @ x - b
            if np.abs(g).max() < 1e-12:
                return y
            h = x.T @ (y[:, None] * x)
            try:
                st = -np.linalg.solve(h + 1e-15 * np.eye(len(h)), g)
            except np.linalg.LinAlgError:
                return None
            k, f0 = 1.0, f(y, lam)
            while k > 1e-6:
                y1 = y0 * np.exp(np.minimum(x @ (lam + k * st), 60))
                if f(y1, lam + k * st) <= f0 + 1e-4 * k * (g @ st):
                    break
                k /= 2
            lam, y = lam + k * st, y1
            if y.max() > 4 or y.min() < 1e-9:
                return None
        return y if np.abs(y @ x - b).max() < 1e-9 else None

    def fterms(self, a, act):
        """[(field, lowest vevs, solvable up to here)] : least number of vevs n such that the equations with a term of <= n vevs
        have no common solution; also the number of equations of <= 5 vevs that are too many."""
        k = act[self.d["ten"][act] == self.iF]
        k = k[~a[self.d["ent"][k]]]
        if not len(k):
            self.left = np.zeros(0, int), np.zeros(0, int)
            return 99, 0, 0, {}, None
        eq, num = np.unique(self.d["ent"][k], return_inverse=True)
        deg = self.deg[k]
        low = np.full(len(eq), 99)
        np.minimum.at(low, num, deg)
        z = deg <= low[num] + 1
        k, num = k[z], num[z]
        e = np.zeros((len(k), self.n + 1))
        np.add.at(e, (np.repeat(np.arange(len(k)), self.pos.shape[1]), self.pos[k].ravel()), 1)
        e, r = e[:, :-1], self.dr[k]
        m, s = np.zeros((len(eq), self.n)), np.zeros(len(eq))
        np.add.at(m, num, r[:, None] * e)
        np.add.at(s, num, r)
        _, first = np.unique(num, return_index=True)
        m -= s[:, None] * e[first]
        info = {int(f): (int(o), int((num == i).sum())) for i, (f, o) in enumerate(zip(eq, low, strict=True))}
        fail, short = 99, 0
        for n in sorted(set(low.tolist())):
            q = m[low <= n]
            miss = len(q) - int(np.linalg.matrix_rank(q, 1e-7))
            if n <= 5:
                short = miss
            if miss:
                fail = min(fail, n)
        many = (np.bincount(num) > 1) & (low < fail)
        z, bad = many[num], (low >= fail)[num]
        self.left = k[bad], np.unique(num[bad], return_inverse=True)[1]   # equations that the set does not solve
        return fail, short, len(eq), info, (k[z], np.unique(num[z], return_inverse=True)[1], int(many.sum()), low[many])

    def balance(self, eqs, v):
        """Decades by which the largest term of each F equation exceeds the second one beyond a factor 3 (coefficients of order 1)."""
        if eqs is None or not eqs[2]:
            return np.zeros(1)
        k, num, n, _ = eqs
        t = np.log10(np.abs(self.c[k])) + np.log10(np.abs(v))[self.pos[k]].sum(1)
        o = np.lexsort((-t, num))
        i = np.searchsorted(num[o], np.arange(n))
        return np.maximum(0, t[o][i] - t[o][i + 1] - 0.5)

    def rest(self, left, v):
        """Largest F term, units M_s^2, of the equations that the set leaves unsolved."""
        k, num = left
        t = np.bincount(num, (self.c[k] * v[self.pos[k]].prod(1)).real) + 1j * np.bincount(num, (self.c[k] * v[self.pos[k]].prod(1)).imag) if len(k) else np.zeros(1)
        return float(np.abs(t).max())

    def tensors(self, act, v):
        """All tensors at the vevs v (n + 1 entries, the last one 1)."""
        ten, out = self.d["ten"][act], {}
        val = self.c[act] * v[self.pos[act]].prod(1)
        for i, name in enumerate(self.names):
            if name in ("W", "dW"):
                continue
            k = ten == i
            s = self.d["shape"][name]
            n, e = int(np.prod(s)), self.d["ent"][act[k]]
            x = (np.bincount(e, val[k].real, n) + 1j * np.bincount(e, val[k].imag, n)).reshape(s)
            if name in ("A", "F"):
                i0, i1 = np.triu_indices(3, 1)
                x[i1, i0] = x[i0, i1]
            out[name] = x
        return out

    def orders(self, act):
        """{type: {entry: least number of vevs}}"""
        out = {}
        for i, name in enumerate(self.names):
            k = act[self.d["ten"][act] == i]
            a = np.full(int(np.prod(self.d["shape"][name])), 99)
            np.minimum.at(a, self.d["ent"][k], self.deg[k])
            out[name] = a.reshape(self.d["shape"][name])
        return out

    def physics(self, x):
        """Masses, Yukawas over g, proton, forces."""
        r, sv = {}, lambda m: np.linalg.svd(m, compute_uv=False)
        mass = {k: sv(x[k]) for k in ("M", "mE", "mL")}
        mass["mo"] = sv(x["mo"][1:])                                     # row 0 only meets column 4: both belong to the sextet
        mh = sv(x["mH"])
        x = x | {"mH": x["mH"] + self.tiny, "mE": x["mE"] + self.tinye}
        r["d"] = np.r_[mass["M"], mass["mo"]]                            # nine pairs
        r["e"], r["L"], r["mu"] = mass["mE"], np.r_[mass["mL"], mh[:-1]], float(mh[-1])
        r["next H"] = float(mh[-2])                                      # lightest Higgs pair besides the one of the top
        r["six"], r["W3"], r["even d"] = abs(x["six"][0, 0]), abs(x["W3"][0, 0]), mass["M"]
        u = np.linalg.svd(x["mH"])[0]
        r["top weight"] = float(abs(u[self.d["top"], -1]) ** 2)
        z = qq.light(x)
        r["z"] = z
        for k, n in (("yu", "u"), ("yd", "d"), ("ye", "e")):
            r[k] = z["y"][n]                                             # light to heavy
        r["pairs"] = {"6": MS * np.array([r["six"]]), "T": MS * np.array([r["W3"]]), "d": MS * r["d"], "L": MS * r["L"], "e": MS * r["e"]}
        r["forces"] = self.forces(r["pairs"])
        return r


def rounded(f):
    """Memory for the running factors of a2cubed_28_qqql.py: the scale is rounded to 0.05 in log10 (error below 1 per cent)."""
    mem = {}

    def g(*a):
        k = tuple(id(x) if isinstance(x, qq.Setup) else round(20 * np.log10(x)) if isinstance(x, float) else x for x in a)
        if k not in mem:
            mem[k] = f(*(10 ** (round(20 * np.log10(x)) / 20) if isinstance(x, float) else x for x in a))
        return mem[k]
    return g


qq.field, qq.four_fermi = rounded(qq.field), rounded(qq.four_fermi)
FIVE, SIX = qq.Setup("seen", parts=("wino", "higgsino")), qq.Setup("seen", parts=("six",))


def proton(z, ms=1e10):
    """log10 of the worst rate over its limit at m_S = ms, dimension 5 and dimension 6 (amplitude: half of it)."""
    out = []
    for s in (FIVE, SIX):
        r = qq.rates(z, ms, s)
        out.append(float(np.log10(max(max(w / qq.width(qq.LIMIT[k][0]) for k, w in r.items()), 1e-30))))
    return out


WEIGHT = {"clash": 3.0, "W": 2.0, "F short": 2.0, "n_F": 1.0, "mu": 1.0, "massless": 1.5, "forces": 0.5, "dim5": 0.7, "dim6": 0.5, "flavour": 0.4, "size": 15.0, "balance": 0.4, "F left": 0.6, "margin": 0.6}


GATES = ("clash", "W", "mu", "F short", "n_F", "flat")


def gates(J, a):
    """(penalties, record, active terms, F equations) of the conditions that do not depend on the size of the vevs."""
    w, c = WEIGHT, {}
    c["clash"] = w["clash"] * sum(a[i] and a[j] for i, j in J.d["clash"])
    act = J.active(a)
    c["W"] = w["W"] * min(int(((J.d["ten"][act] == J.iw) & (J.deg[act] <= 7)).sum()), 6)
    m = act[J.murow[act]]
    mu = int(J.deg[m].min()) if len(m) else 99
    c["mu"] = w["mu"] * max(0, 8 - mu)
    fail, short, neq, info, eqs = J.fterms(a, act)
    c["F short"], c["n_F"] = w["F short"] * short, w["n_F"] * max(0, 8 - max(fail, 6))
    return c, {"n_F": fail, "mu order": mu, "equations": neq, "F": info}, act, (eqs, J.left)


def cost(J, a, y0=None, limit=np.inf, least=0.0, gate=None):
    """(total, parts, record): the sum of penalties; stops early above `limit`, taking `least` for the part from the numbers.
    Zero would be a set that passes everything. y0: |v|^2 of all fields before the projection on D = 0."""
    on = np.flatnonzero(a).tolist()
    if len(on) < 12:
        return np.inf, {}, None
    c, rec, act, (eqs, left) = gate or gates(J, a)
    c = dict(c)
    if sum(c.values()) + least > limit:
        return np.inf, c, None
    y = J.flat(on, None if y0 is None else y0[on])
    if y is None:
        c["flat"] = 3.0 + 1.5 * (11 - np.linalg.matrix_rank(J.q[on], 1e-7))
        y = np.full(len(on), J.y0)
        if sum(c.values()) + least > limit:
            return np.inf, c, None
    c["size"] = WEIGHT["size"] * max(0, np.sqrt(y.max()) - 0.3) + max(0, -2.5 - np.log10(y.min()) / 2)
    v = np.ones(J.n + 1, complex)
    v[on] = np.sqrt(y)
    c["balance"] = WEIGHT["balance"] * float(np.minimum(J.balance(eqs, v), 4).sum())
    c["F left"] = WEIGHT["F left"] * max(0, np.log10(J.rest(left, v) + 1e-30) + 7.5)
    if sum(c.values()) + least > limit:
        return np.inf, c, None
    more, num = judge(J.physics(J.tensors(act, v)))
    c |= more
    return sum(c.values()), c, num | rec | {"|v|^2": y}


def judge(r):
    """Penalties and numbers of one point in field space."""
    w, c = WEIGHT, {}
    light = {k: int((np.array(r[k]) < 1e-12).sum()) for k in ("d", "e", "L")}
    c["massless"] = w["massless"] * sum(light.values())
    p5, p6 = proton(r["z"])
    need = 10 + p5 / 2
    f = r["forces"]
    lm = np.log10(FMS)
    tot = w["forces"] * np.minimum(f, 25) + w["dim5"] * np.maximum(0, need - lm)
    k = int(tot.argmin())
    c["forces and dim5"] = float(tot[k]) + w["dim5"] * min(max(0, need - 10.3), 4)
    c["dim6"] = w["dim6"] * min(max(0, p6 / 2), 6)
    c["margin"] = w["margin"] * min(max(0, -4.5 - np.log10(r["next H"] + 1e-30)), 6)
    fl, top = 0.0, max(r["yu"][2], 1e-3)
    for t, s in WANT.items():
        for x, (g, h) in zip(r[t], s, strict=True):
            fl += min(max(0, abs(np.log10(max(x, 1e-30) / top) - g) - h), 7)
    c["flavour"] = w["flavour"] * fl + 3 * max(0, 0.9 - r["top weight"])
    return c, {"light": light, "p5, p6": (p5, p6), "need": need, "forces": float(f.min()), "forces at": float(FMS[f.argmin()]),
               "forces above need": float(f[lm >= min(need, 11.9) - 0.21].min()), **{t: [float(f"{x:.2g}") for x in r[t]] for t in WANT},
               "six, W3": (float(r["six"]), float(r["W3"])), "mu": r["mu"], "next H": r["next H"], "top weight": r["top weight"], "d": np.sort(r["d"]).tolist(), "e": np.sort(r["e"]).tolist(), "L": np.sort(r["L"]).tolist()}


def points(c, r):
    """2 = passes, 1 = nearly, 0 = fails, for the twelve points of the report (one draw)."""
    up, dn, le = (np.array(r[k]) for k in WANT)
    rk = lambda y: y[0] > 1e-12  # noqa: E731
    d6 = r["p5, p6"][1] <= 0
    ok = [(r["n_F"] >= 8, r["n_F"] >= 6), (r["mu order"] >= 8, r["mu order"] >= 7), (r["top weight"] >= .9, r["top weight"] >= .3),
          *[(r["light"][k] == 0, r["light"][k] <= 1) for k in "deL"], (r["forces"] <= .5, r["forces"] <= 1.5),
          (r["need"] <= 10, r["need"] <= 11.3), (d6, d6), (rk(up) and up[1] <= .03 * up[2] and up[0] <= 1e-3 * up[2], rk(up)),
          (rk(dn) and 1e-3 <= dn[2] / up[2] <= .1, rk(dn)), (rk(le) and .1 <= le[2] / max(dn[2], 1e-30) <= 10, rk(le))]
    return [2 if x else int(y) for x, y in ok]


def anneal(J, seconds, seed, out, start=None, temps=(0.08, 1.0), period=240.0):
    """State: the set and a D-flat point. Restarts from the pool of good sets (or the start) every `period` seconds."""
    rng, t0 = np.random.default_rng(int(seed)), time.time()
    twin = {i: j for p in J.d["clash"] for i, j in (p, p[::-1])}
    begin = []
    if start and Path(start).exists():                                   # a pool written before
        for q in json.loads(Path(start).read_text())[:40]:
            y = np.full(J.n, J.y0)
            y[q[1]] = q[3]
            begin.append((np.isin(np.arange(J.n), q[1]), y))
    elif start:
        begin.append((np.isin(np.arange(J.n), json.loads(start)), np.full(J.n, J.y0)))
    else:
        a = np.zeros(J.n, bool)
        for i in rng.permutation(J.n)[:34]:
            a[i] = not (i in twin and a[twin[i]])
        begin.append((a, np.full(J.n, J.y0)))
    pool, best, n = [], np.inf, 0
    a, y = begin[0]
    gate = gates(J, a)
    v, c, _ = cost(J, a, y, gate=gate)
    num, cycle = 0.0, 0
    print("start", round(v, 2), {k: round(float(z), 2) for k, z in c.items() if z}, flush=True)
    while time.time() - t0 < float(seconds):
        ph = (time.time() - t0) / period
        if int(ph) > cycle:
            cycle = int(ph)
            store(out, pool)
            a, y = pool[int(rng.integers(min(len(pool), 15)))][1:3] if pool and rng.random() < .7 else begin[int(rng.integers(len(begin)))]
            gate = gates(J, a)
            v, num = cost(J, a, y, gate=gate)[0], 0.0
        temp = temps[0] + temps[1] * (1 - ph % 1) ** 2
        b, z, g = a, y.copy(), gate
        if rng.random() < .55:
            b = a.copy()
            for _ in range(1 + int(rng.random() < .55) + int(rng.random() < .15)):
                i = int(rng.integers(J.n))
                b[i] ^= True
                z[i] = J.y0 * np.exp(1.5 * rng.normal())
                if b[i] and i in twin and b[twin[i]]:
                    b[twin[i]] = False
            g = None
        else:
            on = np.flatnonzero(a)
            k = rng.choice(on, int(rng.integers(1, 4)), replace=False)
            z[k] *= np.exp(rng.choice([.3, 1.0, 2.0]) * rng.normal(size=len(k)))
            if rng.random() < .15:
                z[on] *= np.exp(.5 * rng.normal())
        need = v - temp * np.log(rng.random() + 1e-300)
        if g is None:
            g = gates(J, b)
        x, c, r = cost(J, b, z, need, max(0, num - 3), g)
        n += 1
        if x > need or r is None:
            continue
        z[np.flatnonzero(b)] = np.minimum(r["|v|^2"], 0.25)
        a, y, v, gate, num = b, z, x, g, x - sum(c.get(k, 0) for k in GATES)
        if not (c["W"] or c["F short"] or c["clash"] or "flat" in c) and (len(pool) < 60 or x < pool[-1][0]):
            same = [q for q in pool if (b == q[1]).all()]
            if same and same[0][0] <= x:
                continue
            pool = [q for q in pool if not (b == q[1]).all()] + [(x, b, z.copy(), points(c, r))]
            pool.sort(key=lambda q: q[0])
            del pool[60:]
            if x < best - 0.02:
                best = x
                print(round(x, 2), {k: round(float(z), 2) for k, z in c.items() if z}, points(c, r), "n_F", r["n_F"], "mu", r["mu order"], "F miss", round(r["forces"], 1),
                      np.flatnonzero(b).tolist(), n, round(time.time() - t0), "s", flush=True)
    print("evaluations", n, round(time.time() - t0), "s; best", best)
    store(out, pool)


def store(out, pool):
    """Merge the pool into a file: [cost, set, points, |v|^2]; one entry for each set."""
    p = Path(out)
    old = json.loads(p.read_text()) if p.exists() else []
    new = [[round(float(x), 3), np.flatnonzero(b).tolist(), q, [float(f"{t:.4g}") for t in y[b]]] for x, b, y, q in pool]
    seen, res = set(), []
    for q in sorted(old + new, key=lambda q: q[0]):
        if tuple(q[1]) not in seen:
            seen.add(tuple(q[1]))
            res.append(q)
    p.write_text(json.dumps(res[:400]) + "\n")


def score(J, on, draws=20):
    a, y = np.zeros(J.n, bool), None
    if Path(on).exists():
        q = json.loads(Path(on).read_text())[0]
        on, y = q[1], np.full(J.n, J.y0)
        y[on] = q[3]
    a[json.loads(on) if isinstance(on, str) else on] = True
    for s in range(int(draws)):
        J.draw(np.random.default_rng(s))
        v, c, r = cost(J, a, y)
        print(s, round(v, 2), {k: round(float(z), 2) for k, z in c.items() if z}, points(c, r) if r else "")
        if s == 0:
            print({k: z for k, z in r.items() if k != "|v|"})


def blocks_of_invariants(rows, up, whole=so.invariants):
    """so.invariants, one connected set of monomials at a time (fast for thousands of rows)."""
    g, where = nx.Graph(), {r: k for k, r in enumerate(rows)}
    g.add_nodes_from(rows)
    for r in rows:
        for i in set(r):
            if i in up:
                y = list(r)
                y.remove(i)
                g.add_edge(r, ("up", tuple(sorted([*y, up[i]]))))
    out = []
    for c in nx.connected_components(g):
        c = [r for r in c if r in where]
        for v in whole(c, up) if len(c) > 1 or any(i in up for i in c[0]) else np.eye(1):
            w = np.zeros(len(rows))
            w[[where[r] for r in c]] = v
            out.append(w)
    return np.array(out) if out else np.zeros((0, len(rows)))


class Vacuum(so.Vacuum):
    """Keeps the F equations whose lowest term has fewer than `top` vevs, with all their terms up to degree kw."""

    top = 99

    def equations(self, x, c):
        names, num, co, ex = super().equations(x, c)
        low = np.full(len(names), 99)
        np.minimum.at(low, num, ex.sum(1).astype(int))
        k = (low < self.top)[num]
        new = np.cumsum(low < self.top) - 1
        self.dropped = {i: int(d) for i, d in zip(names, low, strict=True) if d >= self.top}
        return [i for i, d in zip(names, low, strict=True) if d < self.top], new[num[k]], co[k], ex[k]


    def near(self, rng, v0, drawn, tries=6, pull=0.5, tol=1e-9):
        """Solution of F = D = 0 close to the moduli v0. Each F equation is divided by the root of the sum of |term|^2, so that small
        vevs do not count as a solution; `pull` holds log |v| near log |v0| in a first pass."""
        n, q = len(self.on), self.q[self.on]
        _, num, co, ex = self.equations(*drawn)
        m, best = int(num.max()) + 1 if len(num) else 0, None
        l0, lc = np.log(v0), np.log(np.abs(co))
        ph = np.angle(co)

        def fun(z, hold):
            lt = lc + ex @ z[:n]
            top = np.full(m, -np.inf)
            np.maximum.at(top, num, lt)
            t = np.exp(lt - top[num] + 1j * (ph + ex @ z[n:]))
            nn = np.sqrt(np.bincount(num, np.abs(t) ** 2, m))
            f = (np.bincount(num, t.real, m) + 1j * np.bincount(num, t.imag, m)) / nn
            g, h = np.zeros((m, n), complex), np.zeros((m, n))
            np.add.at(g, num, t[:, None] * ex)
            np.add.at(h, num, (np.abs(t) ** 2)[:, None] * ex)
            g /= nn[:, None]
            y = np.exp(2 * z[:n])
            j1 = g - f[:, None] * h / nn[:, None] ** 2
            zero = np.zeros((q.shape[1], n))
            r = np.r_[f.real, f.imag, 20 * (y @ q + self.t), hold * (z[:n] - l0)]
            jac = np.vstack([np.c_[j1.real, -g.imag], np.c_[j1.imag, g.real], 20 * np.c_[2 * (y[:, None] * q).T, zero], hold * np.eye(n, 2 * n)])
            return r, jac

        for k in range(tries):
            z = np.r_[l0 + 0.1 * (k > 0) * rng.normal(size=n), 2 * pi * rng.random(n)]
            for hold in (pull, pull / 10, pull / 100, 0.0):
                r = least_squares(lambda z, h=hold: fun(z, h)[0], z, jac=lambda z, h=hold: fun(z, h)[1], method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                  max_nfev=300, bounds=(np.r_[np.full(n, -11.0), np.full(n, -np.inf)], np.r_[np.zeros(n), np.full(n, np.inf)]))
                z = r.x
            size = float(np.abs(r.fun[: 2 * m + q.shape[1]]).max())
            far = float(np.abs(z[:n] - l0).max())
            if best is None or (size > tol, far if size < tol else size) < best[0]:
                v = np.zeros(len(self.q), complex)
                v[self.on] = np.exp(z[:n] + 1j * z[n:])
                best = (size > tol, far if size < tol else size), v
        return best[1]


def solve(J, on, y, kw=0, draws=5, tries=6, seed=1, show=True):
    """F = D = 0 for the equations whose lowest term has fewer than n_F vevs, with every term of W up to degree kw (n_F + 1)
    and hidden SU(2) invariant coefficients (a2cubed_solve.py), from the stored point; then all numbers with new coefficients
    for the masses. [(largest residual, D, v, points, record)]"""
    import a2cubed_28_rsym_vacuum as va

    a = np.isin(np.arange(J.n), on)
    g = gates(J, a)
    kw = kw or min(g[1]["n_F"], 8) + 1
    so.invariants = blocks_of_invariants
    e = so.av.Parity(kw, 1)
    e.odd = so.co.Odd(e.m.fl)
    vac, rng, out = Vacuum(e, on, kw), np.random.default_rng(seed), []
    vac.top = g[1]["n_F"]
    for k in range(int(draws)):
        x, c = vac.draw(rng)
        v = vac.near(rng, np.sqrt(y), (x, c), int(tries))
        f, dt = va.residuals(vac, x, c, v)
        res = max([*f.values(), dt])
        w = np.ones(J.n + 1, complex)
        w[on] = v[on]
        J.draw(np.random.default_rng(100 * seed + k))
        co, num = judge(J.physics(J.tensors(g[2], w)))
        num |= g[1]
        pt = points(co, num)
        out.append((res, dt, v[on], pt, num))
        if show:
            print(k, "residual", f"{res:.1e}", "D", f"{dt:.1e}", "|v|", np.abs(v[on]).min().round(4), np.abs(v[on]).max().round(3), pt, "cost", round(float(sum(co.values())), 2),
                  "F miss", round(num["forces"], 2), "need", round(num["need"], 1), "p6", round(num["p5, p6"][1], 1), num["yu"], num["yd"], num["ye"], "6, T", num["six, W3"], flush=True)
    return out


if __name__ == "__main__":
    J = Joint(sys.argv[1], int(sys.argv[4]) if sys.argv[2] == "anneal" else 0, quick=sys.argv[2] == "anneal")
    {"anneal": anneal, "score": score, "solve": lambda J, f, i=0, n=5, kw=0: solve(J, *json.loads(Path(f).read_text())[int(i)][1::2], int(kw), int(n))}[sys.argv[2]](J, *sys.argv[3:])
