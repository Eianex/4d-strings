# ruff: noqa: E501, E741
r"""All demands on M15 = 3D9BBDB6B447 as linear inequalities in l = log |v| of its 51 vevs (task m15-flavour).

Size of a product of k vevs: |v1| .. |vk| (g_st Lambda)^(degree - 3), coefficient of order one; every entry of a matrix = its largest product.  Products of singular values = largest minors; a maximum over minors is
the dual of an assignment, linear in l once the potentials are variables.
  upper bound on a size   every product below it: linear, no choice
  lower bound on a size   ONE product above it: a choice.  Here the largest one at the current l (the feasible set of the programme is inside the true one, so the violation never grows); m15_flavour_milp.py leaves it to whole numbers
Demands (names in ALL):
  D       D = 0 of the 22 charges with the anomalous term, linearised in a trust region, and the off-diagonal hidden generator
  F       in each of the 28 equations the two largest products, neither a multiple of the other, within a factor SLACK; or every product below 1e-10 = m_S / M_s
  forces  one loop, |miss| <= 0.5 in each 1/alpha, x near that of the sizes, m_S free in MSR (1e5 to 6e8 GeV: the Higgs mass with tan beta between 1.5 and 3); every heavy pair above 3 m_S
  proton  the three channels of the d pairs below the limits, with the light states of each family, and p -> nu K by the extra Q pair at m_S
  up, down, lepton   the three Yukawas of each, at the string scale, tan beta about 1.6, within a factor TOL
  ckm     V_cb, V_ub, V_td not above TOL times the measured value; V_cb not below it / TOL
  nu      heaviest neutrino 0.05 eV within a factor TOL (seesaw with the 47 neutral fields and the direct term)
  order   every neutral product below DRESS: the series is ordered
Run: python FILE TERMS.pkl OUT.json STARTS SEED [NAMES,..]
"""

import json
import os
import pickle
import sys
import time
from math import factorial

import m15_window as mw
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, linprog, milp

G, LG = float(np.log(mw.GST * mw.mv.LAM)), float(np.log(mw.GST))
SHIFT = {"F": -2, "mass": -1, "Y": 0, "T": 0, "NN": -1, "LNH": 0, "LLHH": 1, "XQQH": 1, "XbudH": 1}
Y0 = {"up": np.array([0.56, 0.56 * 2.6e-3, 0.56 * 5e-6]), "down": 0.011 * np.array([1, 1.8e-2, 9e-4]), "lepton": 0.015 * np.array([1, 6e-2, 2.9e-4])}
CKM = {"cb": 0.04, "ub": 0.0037, "td": 0.0086}
NU = 0.05                                                                   # eV
VU = 174 * np.sin(np.arctan(1.6))
FIT = ("D", "F", "forces", "proton", "up2", "down2", "cb", "nu", "order")     # RESERVED, never imposed: y_tau / y_b, the ratios of the leptons, u / c, d / s, V_us, V_ub, V_td
ALL = ("D", "F", "forces", "proton", "up", "down", "lepton", "ckm", "nu", "order")
AMP = {k: float(np.sqrt(6.582e-25 / (v * 3.156e7) / (0.938 / 32 / np.pi)) / 0.1) for k, v in mw.LIMIT.items()}      # GeV^-2
NO = -1e4
TINY = float(np.log(1e-10))                                                    # F in string units that superpartners near 1e8 GeV allow: m_S / M_s
SETS = mw.Matter.SETS


# Size of a coefficient of degree k in units of g_st^(k-2): "drawn" = the law (g_st Lambda)^(k-3) of the older tasks; "measured" = the median of the calculated coefficients of F (172 of degree 5, 6 and 7, task m15-exact): it stops growing at degree 4
LAW = os.environ.get("M15_LAW", "measured")
COEF = mw.DATA / "m15_flavour_known.json"
STEPS = np.array([0, 0.9, 0.45, 0.147, 0.06])


def law(k):
    k = np.asarray(k, float)
    if LAW != "measured":
        return (k - 3) * G
    t = np.log(np.r_[1, STEPS[1:]]) + np.arange(5) * G
    return t[np.minimum(k - 3, 4).astype(int)]


GD, ROOF = (0.0, 0.5) if LAW == "measured" else (G, 0.4)                       # growth in a neutral product, largest vev allowed


class Data:
    def __init__(self, path):
        z = pickle.load(open(path, "rb"))
        self.names, self.N, self.q, self.d0, self.g, self.dress = z["vevs"], z["N"], z["q"], z["d0"], z["g"], z["dress"].astype(float)
        self.n = len(self.names)
        self.fields = {t: f for t, (f, _) in z["terms"].items()}
        self.e = {t: e.astype(float) for t, (_, e) in z["terms"].items()}
        self.c = {t: law(e.sum(1) + SHIFT[t[0]] + 3) for t, e in self.e.items()}
        self.known = {}
        if LAW == "measured":                                                  # calculated coefficients of F (cubic and quartic ones are within a factor 2 of the law)
            for r in json.load(open(COEF))["rows"]:
                x = np.bincount([self.names.index(v) for v in r["vevs"]], minlength=self.n)
                t = "F", r["F of"]
                k = np.flatnonzero((self.e[t] == x).all(1))
                if r["r"] is not None and len(k):
                    self.c[t][k[0]] = np.log(max(abs(r["r"]), r["error"]) / np.prod([float(factorial(int(a))) for a in x])) + (r["degree"] - 3) * G
                    self.known[t, int(k[0])] = r["r"]
        k = np.abs(self.q).max(1) > 1e-12
        self.q, self.d0 = self.q[k], self.d0[k]
        keep = []                                                              # independent charges
        for i in range(len(self.q)):
            if np.linalg.matrix_rank(self.q[[*keep, i]], 1e-9) > len(keep):
                keep.append(i)
        assert np.linalg.matrix_rank(np.c_[self.q, self.d0], 1e-9) == len(keep)
        self.q, self.d0 = self.q[keep], self.d0[keep]
        self.scale = 1 / 3e-3                                                  # a residue of 0.003 (string units) counts as one unit
        self.pairs = [np.argwhere(np.abs(np.triu(g)) > 1e-9) for g in self.g]
        self.pairs = [a for a in self.pairs if len(a)]

    def dterm(self, l):
        """Violation of D = 0 at the point itself."""
        return float(3 * np.maximum(np.abs(self.q @ np.exp(2 * np.asarray(l)) - self.d0) * self.scale - 0.1, 0).sum())

    def add(self, tag, e):
        self.e[tag] = np.vstack([self.e[tag], e])
        self.c[tag] = np.r_[self.c[tag], law(e.sum(1) + SHIFT[tag[0]] + 3)]


class LP:
    """Variables, rows a x <= b with an optional violation, minimal sum of the violations."""

    def __init__(self):
        self.whole = []
        self.lo, self.hi, self.cost, self.r, self.v, self.a, self.b, self.tags, self.soft = [], [], [], [], [], [], [], [], {}

    def new(self, n=1, lo=-np.inf, hi=np.inf, cost=0.0):
        k = len(self.lo)
        self.lo += [lo] * n
        self.hi += [hi] * n
        self.cost += [cost] * n
        return np.arange(k, k + n) if n > 1 else k

    def le(self, terms, b, soft=None, weight=1.0):
        """Sum of (variable, coefficient) <= B, violated at the price WEIGHT if SOFT (a name)."""
        k = len(self.b)
        if soft:
            s = self.new(lo=0.0, cost=weight)
            self.soft.setdefault(soft, []).append(s)
            terms = [*terms, (s, -1.0)]
        for v, a in terms:
            self.r.append(k)
            self.v.append(v)
            self.a.append(a)
        self.b.append(b)

    def monomials(self, e, c, var):
        """e l + c <= x_VAR for the rows of E"""
        k = len(self.b)
        i, j = np.nonzero(e)
        self.r += (i + k).tolist() + list(range(k, k + len(e)))
        self.v += j.tolist() + [var] * len(e)
        self.a += e[i, j].tolist() + [-1.0] * len(e)
        self.b += (-c).tolist()

    def solve(self, seconds=120):
        if self.whole:
            z = np.zeros(len(self.lo))
            z[self.whole] = 1
            return milp(self.cost, constraints=LinearConstraint(sp.csr_matrix((self.a, (self.r, self.v)), shape=(len(self.b), len(self.lo))), -np.inf, self.b), bounds=Bounds(self.lo, self.hi), integrality=z, options={"time_limit": seconds, "mip_rel_gap": 0.02})
        A = sp.csr_matrix((self.a, (self.r, self.v)), shape=(len(self.b), len(self.lo)))
        s = linprog(self.cost, A_ub=A, b_ub=self.b, bounds=np.c_[self.lo, self.hi], method="highs-ipm" if os.environ.get("IPM") else "highs", options={"time_limit": seconds})
        return s


def plus(*parts):
    """Sum of linear expressions (dict variable -> coefficient, constant)."""
    d, c = {}, 0.0
    for (e, k), f in parts:
        c += f * k
        for v, a in e.items():
            d[v] = d.get(v, 0.0) + f * a
    return d, c


ONE = lambda v: ({v: 1.0}, 0.0)  # noqa: E731


def assignment(w, heavy_r, heavy_c, k):
    """Largest sum of a matching with all heavy rows and columns and K entries of the light x light block: (value, edges); None if impossible."""
    n, m = w.shape
    big, light = 1e6, np.ones((n, m))
    light[list(heavy_r)] = 0
    light[:, list(heavy_c)] = 0
    w = np.where(w > NO / 2, w, -big * 1e3)
    size = len(heavy_r) + len(heavy_c) + k
    # square problem: unused light rows go to dummy columns, unused light columns to dummy rows
    p = np.full((n + m - size, n + m - size), -big * 1e3)
    p[:n, :m] = w
    for i in range(n):
        if i not in heavy_r:
            p[i, m:] = 0
    for j in range(m):
        if j not in heavy_c:
            p[n:, j] = 0
    i, j = linear_sum_assignment(-p)
    v = p[i, j].sum()
    return None if v < -big * 100 else (float(v), [(a, b) for a, b in zip(i, j, strict=True) if a < n and b < m])


class Program:
    """The programme at the point L; EVAL: the true value of every quantity there."""

    def __init__(self, d, l, names=ALL, radius=1.0, tol=3.0, slack=3.0, roof=ROOF, dress=0.5, msr=(1e5, 6e8), low=-26.0, extra=None, free=False, force=None):
        self.d, self.l, self.names, self.p, self.tol, self.slack = d, np.asarray(l, float), set(names), LP(), np.log(tol), np.log(slack)
        self.kw = {"radius": radius, "roof": roof, "dress": dress, "msr": msr, "low": low}
        p, n = self.p, d.n
        self.memo, self.free, self.force = {}, free, force or {}
        self.lv = p.new(n)
        p.lo[:n], p.hi[:n] = np.maximum(self.l - radius, low).tolist(), np.minimum(self.l + radius, np.log(roof)).tolist()
        p.lo[:n] = np.minimum(p.lo[:n], p.hi[:n]).tolist()
        self.radius = radius
        self.build(dress, msr, extra or {})

    # sizes at the current point -------------------------------------------------
    def top(self, tag):
        """(largest value, its exponents, constant)"""
        e, c = self.d.e.get(tag), self.d.c.get(tag)
        if e is None or not len(e):
            return NO, None, 0.0
        v = e @ self.l + c
        i = int(v.argmax())
        return float(v[i]), e[i], c[i]

    def up(self, tag):
        """Variable above every product of the entry (None if it is empty)."""
        if tag not in self.memo:
            e, c = self.d.e.get(tag), self.d.c.get(tag)
            if e is None or not len(e):
                self.memo[tag] = None
            else:
                v = e @ self.l + c
                k = v + self.radius * e.sum(1) >= min((v - self.radius * e.sum(1)).max(), TINY if tag[0] == "F" else 99.0)        # the others cannot be the largest inside the trust region
                x = self.p.new(lo=-600.0)
                self.p.monomials(e[k], c[k], x)
                self.memo[tag] = x
        return self.memo[tag]

    def mono(self, tag):
        v, e, c = self.top(tag)
        return None if e is None else ({int(i): float(e[i]) for i in np.flatnonzero(e)}, float(c))

    def le(self, e, b, soft=None, weight=1.0):
        self.p.le(list(e[0].items()), b - e[1], soft, weight)

    def between(self, e, lo, hi, soft, weight=1.0):
        self.le(e, hi, soft, weight)
        self.le(plus((e, -1)), -lo, soft, weight)

    # minors -------------------------------------------------------------------
    def dual(self, W, heavy_r, heavy_c, k, skip_r=(), skip_c=()):
        """Expression above every minor with the heavy lines and K light x light entries.  W[i][j]: list of expressions of the entry (each one a lower bound of the entry), or None."""
        p, n, m = self.p, len(W), len(W[0])
        u, v = [None] * n, [None] * m
        for i in range(n):
            if i not in skip_r:
                u[i] = p.new(lo=-np.inf if i in heavy_r else 0.0)
        for j in range(m):
            if j not in skip_c:
                v[j] = p.new(lo=-np.inf if j in heavy_c else 0.0)
        lam = p.new()
        for i in range(n):
            for j in range(m):
                if u[i] is None or v[j] is None or W[i][j] is None:
                    continue
                light = i not in heavy_r and j not in heavy_c
                for x in W[i][j]:
                    self.le(plus((x, 1), (ONE(u[i]), -1), (ONE(v[j]), -1), *(((ONE(lam), -1),) if light else ())), 0.0)
        return {**{x: 1.0 for x in u if x is not None}, **{x: 1.0 for x in v if x is not None}, lam: float(k)}, 0.0

    def minor(self, W, low, val, heavy_r, heavy_c, k, band=0.05):
        """Variable equal to the largest minor: above the dual, below the products of the best assignment (expressions LOW[i][j]) at the current point."""
        x = self.p.new()
        self.le(plus((self.dual(W, heavy_r, heavy_c, k), 1), (ONE(x), -1)), 0.0)
        a = assignment(val, heavy_r, heavy_c, k)
        if a is None:
            raise ValueError("no matching")
        self.le(plus((ONE(x), 1), *((low[i][j], -1) for i, j in a[1])), band)
        return x, a

    def build(self, dress, msr, extra):
        d, p, on = self.d, self.p, set(self.names)
        part = {"up": range(3), "down": range(3), "lepton": range(3)}
        for s in ("up", "down"):                                               # up2, down2: third and second family only; cb: V_cb only
            if s + "2" in on:
                on.add(s)
                part[s] = range(2)
        only_cb = "cb" in on
        on |= {"ckm"} if only_cb else set()
        U = lambda t: None if (x := self.up(t)) is None else [ONE(x)]  # noqa: E731
        mass = lambda b, i, j: ("mass", b, i, j)  # noqa: E731
        # Higgs components
        need = on & {"up", "down", "lepton", "ckm", "proton", "nu", "forces"}
        out = self.out = {}
        if need:
            hu_val = np.array([max(self.top(mass("Hu", 0, a))[0] + self.top(mass("Hu", 1, b))[0] for a, b in ((x, y), (y, x))) for x, y in ((1, 2), (0, 2), (0, 1))])
            hu_low = []
            for x, y in ((1, 2), (0, 2), (0, 1)):
                a, b = max(((x, y), (y, x)), key=lambda z: self.top(mass("Hu", 0, z[0]))[0] + self.top(mass("Hu", 1, z[1]))[0])
                hu_low.append(plus((self.mono(mass("Hu", 0, a)), 1), (self.mono(mass("Hu", 1, b)), 1)))
            hu = [p.new() for _ in range(3)]
            Nu = p.new()
            for k, (x, y) in enumerate(((1, 2), (0, 2), (0, 1))):
                for a, b in ((x, y), (y, x)):
                    self.le(plus((ONE(self.up(mass("Hu", 0, a))), 1), (ONE(self.up(mass("Hu", 1, b))), 1), (ONE(hu[k]), -1)), 0.0)
                self.le(plus((ONE(hu[k]), 1), (ONE(Nu), -1)), 0.0)
            self.le(plus((ONE(Nu), 1), (hu_low[int(hu_val.argmax())], -1)), 0.05)
            nu_val = hu_val.max()
            hd_val = np.array([self.top(mass("Hd", 1, 0))[0], self.top(mass("Hd", 0, 0))[0]])
            hd_low = [self.mono(mass("Hd", 1, 0)), self.mono(mass("Hd", 0, 0))]
            hd = [self.up(mass("Hd", 1, 0)), self.up(mass("Hd", 0, 0))]
            Nd = p.new()
            for x in hd:
                self.le(plus((ONE(x), 1), (ONE(Nd), -1)), 0.0)
            self.le(plus((ONE(Nd), 1), (hd_low[int(hd_val.argmax())], -1)), 0.05)
            nd_val = hd_val.max()
            out["Hu components"], out["Hd components"] = (hu_val - nu_val).tolist(), (hd_val - nd_val).tolist()
            self.D = {"Hu": (Nu, 2), "Hd": (Nd, 1)}

        def yuk(kinds, shape, h, h_val, h_low, N, N_val):
            W, low, val = [], [], np.full(shape, NO)
            for i in range(shape[0]):
                W.append([])
                low.append([])
                for j in range(shape[1]):
                    ks = [k for k in range(len(h)) if self.up(("Y", *kinds, i, j, k)) is not None]
                    W[-1].append([plus((ONE(self.up(("Y", *kinds, i, j, k))), 1), (ONE(h[k]), 1), (ONE(N), -1)) for k in ks] or None)
                    v = [self.top(("Y", *kinds, i, j, k))[0] + h_val[k] - N_val for k in ks]
                    if ks:
                        k = ks[int(np.argmax(v))]
                        val[i, j] = max(v)
                        low[-1].append(plus((self.mono(("Y", *kinds, i, j, k)), 1), (h_low[k], 1), (ONE(N), -1)))
                    else:
                        low[-1].append(None)
            return W, low, val

        def add(Y, rows=None, cols=None):
            """Yukawa block with heavy rows (partners of the columns) and heavy columns (partners of the rows)."""
            W, low, val = [list(r) for r in Y[0]], [list(r) for r in Y[1]], Y[2]
            n, m = val.shape
            r, c = (rows[1] if rows else 0), (cols[1] if cols else 0)
            V = np.full((n + r, m + c), NO)
            V[:n, :m] = val
            for i in range(n):
                for a in range(c):
                    t = mass(cols[0], i, a)
                    W[i].append(U(t))
                    low[i].append(self.mono(t))
                    V[i, m + a] = self.top(t)[0]
            for a in range(r):
                t = [mass(rows[0], j, a) for j in range(m)]
                W.append([U(x) for x in t] + [None] * c)
                low.append([self.mono(x) for x in t] + [None] * c)
                V[n + a, :m] = [self.top(x)[0] for x in t]
            return W, low, V, tuple(range(n, n + r)), tuple(range(m, m + c))

        sec = {}
        full = {"up": bool(on & {"up", "ckm", "proton"}), "down": bool(on & {"down", "ckm", "proton"}), "lepton": bool(on & {"lepton", "proton"})}
        P = {}
        if need:
            sec["up"] = add(yuk(("Q", "u", "Hu"), (3, 3), hu, hu_val, hu_low, Nu, nu_val)) if full["up"] else None
            zero = ([[None] * 4 for _ in range(3)], [[None] * 4 for _ in range(3)], np.full((3, 4), NO))
            sec["down"] = add(yuk(("Q", "d", "Hd"), (3, 4), hd, hd_val, hd_low, Nd, nd_val) if full["down"] else zero, rows=("d71", 1))
            zero = ([[None] * 7 for _ in range(4)], [[None] * 7 for _ in range(4)], np.full((4, 7), NO))
            sec["lepton"] = add(yuk(("L", "e", "Hd"), (4, 7), hd, hd_val, hd_low, Nd, nd_val) if full["lepton"] else zero, rows=("e", 3), cols=("L46", 1))
            for s in ("up", "down", "lepton"):
                if sec[s] is None:
                    continue
                W, low, val, hr, hc = sec[s]
                P[s] = []
                for k in range(4 if full[s] else 1):
                    if s == "up" and k == 0:
                        P[s].append((None, (0.0, [])))
                        continue
                    P[s].append(self.minor(W, low, val, hr, hc, k))
                if full[s]:
                    v = [a[1][0] for a in P[s]]
                    out[s] = [float(np.exp(v[k + 1] - v[k]) * mw.GST) for k in range(3)]
        px = lambda s, k: ({}, 0.0) if P[s][k][0] is None else ONE(P[s][k][0])  # noqa: E731
        for s in ("up", "down", "lepton"):
            if s in on:
                for k in part[s]:
                    y = np.log(Y0[s][k]) - LG
                    self.between(plus((px(s, k + 1), 1), (px(s, k), -1)), y - self.tol, y + self.tol, s)

        def share(s, k, skip_r=(), skip_c=()):
            """Expression above the logarithm of the weight of a field (the skipped line) in the complement of the K heaviest families."""
            W, _, _, hr, hc = sec[s]
            return plus((self.dual(W, hr, hc, k, skip_r, skip_c), 1), (px(s, k), -1))

        def share_val(s, k, skip_r=None, skip_c=None):
            v = sec[s][2].copy()
            if skip_r is not None:
                v[skip_r] = NO
            if skip_c is not None:
                v[:, skip_c] = NO
            a = self.reduced(v, sec[s][3], sec[s][4], k, skip_r, skip_c)
            return NO if a is None else a - P[s][k][1][0]
        if on & {"ckm", "proton"}:
            qu1, qd1 = [share("up", 2, skip_r=(i,)) for i in range(3)], [share("down", 2, skip_r=(i,)) for i in range(3)]
            qu1v, qd1v = [share_val("up", 2, skip_r=i) for i in range(3)], [share_val("down", 2, skip_r=i) for i in range(3)]
        if "ckm" in on:
            u3v, d3v = np.full(3, NO), np.full(3, NO)                          # components of t_L and b_L: they need ONE column (pair of columns of the d with the heavy line) shared with the largest row
            Wu, lu, vu, _, _ = sec["up"]
            Wd, ld, vd, _, _ = sec["down"]
            two = [(j, g) for j in range(4) for g in range(j + 1, 4)]
            y3u, y3d = P["up"][1][1][0], P["down"][1][1][0]
            mu = np.array([[max(vd[i, j] + vd[3, g], vd[i, g] + vd[3, j]) for j, g in two] for i in range(3)])
            mx = [[p.new() for _ in two] for _ in range(3)]
            for i in range(3):
                for k, (j, g) in enumerate(two):
                    for q, w in ((j, g), (g, j)):
                        for x in Wd[i][q] or ():
                            for y in Wd[3][w] or ():
                                self.le(plus((x, 1), (y, 1), (ONE(mx[i][k]), -1)), 0.0)
            c3u, c3d = [ONE(p.new()) for _ in range(3)], [ONE(p.new()) for _ in range(3)]
            tu, td = int(vu.max(1).argmax()), int(mu.max(1).argmax())          # largest rows: component one
            for i in range(3):
                for o in range(3):
                    if o != tu:                                          # mixing with the largest row, first order
                        continue
                    for j in range(3):
                        for x in Wu[i][j] or ():
                            for y in Wu[o][j] or ():
                                self.le(plus((x, 1), (y, 1), (px("up", 1), -2), (c3u[i], -1)), 0.0)
                        u3v[i] = max(u3v[i], vu[i, j] + vu[o, j] - 2 * y3u)
                for o in range(3):
                    if o != td:                                          # mixing with the largest row, first order
                        continue
                    for k in range(len(two)):
                        self.le(plus((ONE(mx[i][k]), 1), (ONE(mx[o][k]), 1), (px("down", 1), -2), (c3d[i], -1)), 0.0)
                        d3v[i] = max(d3v[i], mu[i, k] + mu[o, k] - 2 * y3d)
            cb = {(i, j): u3v[i] + d3v[j] for i in range(3) for j in range(3) if i != j}
            for i, j in cb:
                self.le(plus((c3u[i], 1), (c3d[j], 1)), np.log(CKM["cb"]) + self.tol, "ckm")
            for i in () if only_cb else range(3):
                self.le(plus((c3u[i], 1), (qd1[i], 1)), np.log(CKM["td"]) + self.tol, "ckm")
                self.le(plus((qu1[i], 1), (c3d[i], 1)), np.log(CKM["ub"]) + self.tol, "ckm")
            i, j = max(cb, key=cb.get)
            def tie(v, i):                                                     # largest (row o, line k) of the product of row i with another row
                return max(((o, k) for o in [int(v.max(1).argmax())] for k in range(v.shape[1])), key=lambda z: v[i, z[1]] + v[z[0], z[1]])

            ou, a = tie(vu, i)
            od, k = tie(mu, j)

            def low2(r):
                q, w = max((two[k], two[k][::-1]), key=lambda z: vd[r, z[0]] + vd[3, z[1]])
                return (ld[r][q], -1), (ld[3][w], -1)

            self.le(plus((lu[i][a], -1), (lu[ou][a], -1), (px("up", 1), 2), *low2(j), *low2(od), (px("down", 1), 2)), -np.log(CKM["cb"]) + self.tol, "ckm")
            out["CKM: cb, ub, td"] = [float(np.exp(max(cb.values()))), float(np.exp(max(qu1v[i] + d3v[i] for i in range(3)))), float(np.exp(max(u3v[i] + qd1v[i] for i in range(3))))]
            out["CKM: components of u1, d1, t, b along Q25, Q38, Q64"] = [[float(np.exp(x)) for x in v] for v in (qu1v, qd1v, u3v, d3v)]
            out["CKM: us"] = float(np.exp(max(self.two(vu, vd, P, i, j, qu1v, qd1v) for i in range(3) for j in range(3) if i != j)))
        blocks = {}
        if on & {"forces", "proton"}:                                          # square blocks of the d pairs with inverses
            for b, n in (("T", 3), ("Tb", 2)):
                W = [[U(mass(b, i, j)) for j in range(n)] for i in range(n)]
                low = [[self.mono(mass(b, i, j)) for j in range(n)] for i in range(n)]
                val = np.array([[self.top(mass(b, i, j))[0] for j in range(n)] for i in range(n)])
                x, a = self.square(W, low, val)
                self.D[b] = x, n
                cof, cv = [[None] * n for _ in range(n)], np.full((n, n), NO)
                for i in range(n):
                    for j in range(n):
                        c = cof[i][j] = p.new()
                        ri, cj = [r for r in range(n) if r != i], [r for r in range(n) if r != j]
                        for cc in (cj, cj[::-1]) if n == 3 else (cj,):
                            if all(W[r][s] for r, s in zip(ri, cc, strict=True)):
                                self.le(plus(*((W[r][s][0], 1) for r, s in zip(ri, cc, strict=True)), (ONE(c), -1)), 0.0)
                            cv[i, j] = max(cv[i, j], sum(val[r, s] for r, s in zip(ri, cc, strict=True)))
                blocks[b] = x, cof, a, cv
        if "proton" in on:
            L_any, L1 = [share("lepton", 0, skip_r=(i,)) for i in range(4)], [share("lepton", 2, skip_r=(i,)) for i in range(4)]
            e1 = [share("lepton", 2, skip_c=(j,)) for j in range(7)]
            u1 = [share("up", 2, skip_c=(j,)) for j in range(3)]
            d1, d12 = ([share("down", k, skip_c=(j,)) for j in range(4)] for k in (2, 1))
            qd12 = [share("down", 1, skip_r=(i,)) for i in range(3)]
            V = {"La": [share_val("lepton", 0, skip_r=i) for i in range(4)], "L1": [share_val("lepton", 2, skip_r=i) for i in range(4)], "e1": [share_val("lepton", 2, skip_c=i) for i in range(7)], "u1": [share_val("up", 2, skip_c=i) for i in range(3)],
                 "d1": [share_val("down", 2, skip_c=i) for i in range(4)], "d12": [share_val("down", 1, skip_c=i) for i in range(4)], "qd12": [share_val("down", 1, skip_r=i) for i in range(3)], "qu1": qu1v, "qd1": qd1v}
            X = lambda e: [self.cap(x) for x in e]  # noqa: E731
            L_any, L1, e1, u1, d1, d12, qd12, qu1x, qd1x = map(X, (L_any, L1, e1, u1, d1, d12, qd12, qu1, qd1))

            def ends(b, kinds, a, c, av, cv):
                """[sum over the d fields of inverse x coupling, per partner]: (variables, values)"""
                det, cof, dv, cf = blocks[b]
                n = len(cof)
                out_, val_ = [], np.full(n, NO)
                g, gv = [], []
                for r in range(n):
                    x, best = p.new(lo=-2000.0), NO
                    for i in range(len(a)):
                        for j in range(len(c)):
                            t = ("T", *kinds, r, i, j)
                            if kinds == ("Tb", "Q", "Q") and i >= j:
                                if i == j:
                                    continue
                                t = ("T", *kinds, r, j, i)
                            if self.up(t) is not None:
                                self.le(plus((ONE(self.up(t)), 1), (a[i], 1), (c[j], 1), (ONE(x), -1)), 0.0)
                                best = max(best, self.top(t)[0] + av[i] + cv[j])
                    g.append(x)
                    gv.append(best)
                for c_ in range(n):
                    x = p.new(lo=-4000.0)
                    for r in range(n):
                        i, j = (r, c_) if b == "T" else (c_, r)                 # field with couplings: row of T, column of Tb
                        self.le(plus((ONE(cof[i][j]), 1), (ONE(g[r]), 1), (ONE(det), -1), (ONE(x), -1)), 0.0)
                        val_[c_] = max(val_[c_], cf[i, j] + gv[r] - dv[0])
                    out_.append(x)
                return out_, val_
            Z = {"dnu 1": ends("T", ("T", "Q", "L"), qd1x, L_any, V["qd1"], V["La"]), "dnu 12": ends("T", ("T", "Q", "L"), qd12, L_any, V["qd12"], V["La"]), "ue": ends("T", ("T", "Q", "L"), qu1x, L1, V["qu1"], V["L1"]),
                 "ud 1": ends("T", ("T", "u", "d"), u1, d1, V["u1"], V["d1"]), "ud 12": ends("T", ("T", "u", "d"), u1, d12, V["u1"], V["d12"]),
                 "qq": ends("Tb", ("Tb", "Q", "Q"), qu1x, qd1x, V["qu1"], V["qd1"]), "uRe": ends("Tb", ("Tb", "u", "e"), u1, e1, V["u1"], V["e1"])}
            out["proton: amplitude / limit"] = {}
            for name, a, b in (("T: p to nu K", "dnu 1", "ud 12"), ("T: p to nu K", "dnu 12", "ud 1"), ("T: p to e pi0", "ue", "ud 1"), ("Tb: p to e pi0", "qq", "uRe")):
                lim = np.log(AMP[name] * mw.MS**2)
                for x, y in zip(Z[a][0], Z[b][0], strict=True):
                    self.le(plus((ONE(x), 1), (ONE(y), 1)), lim, "proton")
                v = float(np.exp((Z[a][1] + Z[b][1]).max() - lim))
                out["proton: amplitude / limit"][name] = max(v, out["proton: amplitude / limit"].get(name, 0))
        ms = self.ms = p.new(lo=np.log(msr[0] / 1e8), hi=np.log(msr[1] / 1e8))      # ln(m_S / 1e8 GeV)
        if "proton" in on:
            self.squark(ms, u1, d12, d1, qd12, qd1x, qu1x, L_any, V, hu, hu_val, Nu, nu_val, hd, hd_val, Nd, nd_val)
        if "forces" in on:
            self.D |= {"d71": (P["down"][0][0], 1), "L46+e": (P["lepton"][0][0], 4)}
            for b in ("e75", "W"):
                x = p.new()
                self.le(plus((ONE(self.up(mass(b, 0, 0))), 1), (ONE(x), -1)), 0.0)
                self.le(plus((ONE(x), 1), (self.mono(mass(b, 0, 0)), -1)), 0.05)
                self.D[b] = x, 1
            xs = p.new(lo=0.75 * mw.XST, hi=1.25 * mw.XST)
            # heavy lepton block: L46 and e apart
            le_ = self.split(sec["lepton"])
            self.D.pop("L46+e")
            self.D |= {"L46": (le_[0], 1), "e": (le_[1], 3)}
            base = mw.balance({}, 1e8)[0]
            k1 = np.asarray(mw.rt.SUSY) / 2 / np.pi + mw.B["Q"]
            for a in range(3):
                e = {ms: float(k1[a]), xs: -float(mw.rt.K[a])}, float(base[a])
                for b, (x, r) in self.D.items():
                    f = float(mw.B[mw.BLOCKS[b][0]][a])
                    e = plus((e, 1), (({x: 1.0}, r * LG), f))
                self.between(e, -0.5, 0.5, "forces")
            dv = {"Hu": nu_val, "Hd": nd_val, "T": blocks["T"][2][0], "Tb": blocks["Tb"][2][0], "d71": P["down"][0][1][0], "L46": float(sec["lepton"][2][:4, 7].max()), "e": P["lepton"][0][1][0] - float(sec["lepton"][2][:4, 7].max()), "e75": self.top(mass("e75", 0, 0))[0], "W": self.top(mass("W", 0, 0))[0]}
            out["ln(M_s / mass), sum by block"] = {b: round(-v - self.D[b][1] * LG, 1) for b, v in dv.items()}
            out["forces, miss, x, m_S"] = self.miss(dv, msr)
            floor = np.log(3e8 / mw.MS) - LG                                    # at m_S = 1e8, plus ln(m_S / 1e8)
            for b in ("d71", "L46", "e75", "W", "Hd"):
                self.le(({ms: 1.0, self.D[b][0]: -1.0}, 0.0), -floor, "forces", 0.2)
            for b in blocks:
                for r in blocks[b][1]:
                    for c in r:
                        self.le(({ms: 1.0, c: 1.0, self.D[b][0]: -1.0}, 0.0), -floor, "forces", 0.2)
            for i, j in ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2)):
                self.le(({ms: 1.0, self.up(mass("Hu", i, j)): 1.0, self.D["Hu"][0]: -1.0}, 0.0), -floor, "forces", 0.2)
            self.le(plus((le_[2], 1), (ONE(le_[1]), -1), (ONE(ms), 1)), -floor, "forces", 0.2)
        for br, i, j, k in (("A", 0, 1, 3), ("B", 1, 0, 0)):                     # the two ways to a light b (m15_flavour_milp.py)
            if br in on:
                self.le(plus((ONE(self.up(mass("Hd", i, 0))), 1), (self.mono(mass("Hd", j, 0)), -1)), np.log(0.03), br)
                for o in range(4):
                    if o != k:
                        self.le(plus((ONE(self.up(mass("d71", o, 0))), 1), (self.mono(mass("d71", k, 0)), -1)), np.log(0.03), br)
        if "nu" in on:
            self.neutrinos(hu, hu_val, hu_low, Nu, nu_val, sec, P, share)
        if "F" in on:
            out["F: worst gap"] = {}
            for t in [t for t in d.e if t[0] == "F"]:
                e, c = d.e[t], d.c[t]
                v = e @ self.l + c
                x = self.up(t)
                o = np.argsort(-v)[:2]
                out["F: worst gap"][t[1]] = float(v[o[0]] - v[o[1]])
                r = self.radius * e.sum(1)
                if t[1] not in self.force and v[o[0]] < TINY + 5:              # an equation whose largest term is below m_S M_s needs no partner
                    p.le([(x, 1.0)], TINY, "F", 0.5)
                    out["F: worst gap"][t[1]] = 0.0
                    continue
                keep = np.flatnonzero(v + r >= np.sort(v - r)[-2] - self.slack - 3) if self.free is True or self.free and t[1] in self.free else []
                if len(keep) > 2:                                              # which two products lead is left to whole numbers
                    keep = keep[np.argsort(-v[keep])][:14]
                    h, zs = p.new(lo=0.0, cost=0.5), []
                    p.soft.setdefault("F", []).append(h)
                    for i in keep:
                        z = p.new(lo=0.0, hi=1.0)
                        p.whole.append(z)
                        zs.append(z)
                        big = float((v + r).max() - (v - r)[i])
                        self.le(plus((ONE(x), 1), (({int(j): float(e[i, j]) for j in np.flatnonzero(e[i])}, float(c[i])), -1), (ONE(h), -1), (ONE(z), big)), self.slack + big)
                    p.le([(z, -1.0) for z in zs], -2.0)
                    continue
                for i in self.force.get(t[1], o):
                    self.le(plus((ONE(x), 1), (({int(j): float(e[i, j]) for j in np.flatnonzero(e[i])}, float(c[i])), -1)), self.slack, "F", 0.5)
        if "D" in on:
            v2 = np.exp(2 * self.l)
            self.dres = d.q @ v2 - d.d0
            for a, r in zip(d.q, self.dres, strict=True):
                k = np.flatnonzero(np.abs(a) > 1e-12)
                e = {int(i): float(2 * a[i] * v2[i] * d.scale) for i in k}, float((r - 2 * a @ (v2 * self.l)) * d.scale)
                self.between(e, -0.1, 0.1, "D", 3.0)
            for a in d.pairs:
                v = np.array([self.l[i] + self.l[j] for i, j in a])
                o = np.argsort(-v)
                x = p.new()
                for i, j in a:
                    p.le([(int(i), 1.0), (int(j), 1.0), (x, -1.0)], 0.0)
                if v[o[0]] < TINY + 3:
                    p.le([(x, 1.0)], TINY, "hidden D", 0.5)
                for k in () if v[o[0]] < TINY + 3 else o[:2]:
                    p.le([(x, 1.0), (int(a[k][0]), -1.0), (int(a[k][1]), -1.0)], self.slack, "hidden D", 0.5)
                out["hidden D: gap"] = float(v[o[0]] - v[o[1]])
        if "order" in on:
            for e in d.dress:
                k = np.flatnonzero(e)
                p.le([(int(i), float(e[i])) for i in k], np.log(dress) - e.sum() * GD, "order")
            out["largest neutral product"] = float(np.exp((d.dress @ self.l + d.dress.sum(1) * GD).max()))
        for name, (e, lo, hi) in extra.items():
            self.between(e, lo, hi, name)

    def squark(self, ms, u1, d12, d1, qd12, qd1, qu1, La, V, hu, hu_val, Nu, nu_val, hd, hd_val, Nd, nd_val):
        """p -> nu K through the scalar of the extra Q pair at m_S: (X L d) (X Q Q H_d)* v_d / (M m_S^2) and (X L d) (Xb u d H_u) v_u / (M m_S^2) (the second needs the mixing of X and Xb, taken of size m_S^2)."""
        p, r = self.p, {}
        for name, w, wv in (("s", d12, V["d12"]), ("d", d1, V["d1"])):             # X L d with an s or a d
            x, b = p.new(lo=-600.0), NO
            for i in range(4):
                for j in range(4):
                    t = "T", "X", "L", "d", 0, i, j
                    if self.up(t) is not None:
                        self.le(plus((ONE(self.up(t)), 1), (La[i], 1), (w[j], 1), (ONE(x), -1)), 0.0)
                        b = max(b, self.top(t)[0] + V["La"][i] + wv[j])
            r[name] = x, b
        for name, w, wv, ww, wwv in (("s", qd12, V["qd12"], d12, V["d12"]), ("d", qd1, V["qd1"], d1, V["d1"])):    # the other end: u d or u s
            x, b = p.new(lo=-600.0), NO
            for i, j in ((i, j) for i in range(3) for j in range(3) if i != j):
                for k in range(2):
                    t = "XQQH", min(i, j), max(i, j), k
                    if self.up(t) is not None:
                        c = float(np.log(VU / 1.6))
                        self.le(plus((ONE(self.up(t)), 1), (qu1[i], 1), (w[j], 1), (ONE(hd[k]), 1), (ONE(Nd), -1), (ONE(x), -1)), -c)
                        b = max(b, self.top(t)[0] + V["qu1"][i] + wv[j] + hd_val[k] - nd_val + c)
            for i in range(3):
                for j in range(4):
                    for k in range(3):
                        t = "XbudH", i, j, k
                        if self.up(t) is not None:
                            c = float(np.log(VU))
                            self.le(plus((ONE(self.up(t)), 1), (u1[i], 1), (ww[j], 1), (ONE(hu[k]), 1), (ONE(Nu), -1), (ONE(x), -1)), -c)
                            b = max(b, self.top(t)[0] + V["u1"][i] + wwv[j] + hu_val[k] - nu_val + c)
            r["end " + name] = x, b
        lim = np.log(AMP["T: p to nu K"]) + np.log(mw.MS * 1e16) - 3 * LG
        for a, b in (("s", "end d"), ("d", "end s")):
            self.le(({r[a][0]: 1.0, r[b][0]: 1.0, ms: -2.0}, 0.0), lim, "proton")
        self.out["extra Q pair: least m_S for the proton"] = float(1e8 * np.exp(0.5 * (max(r["s"][1] + r["end d"][1], r["d"][1] + r["end s"][1]) - lim)))

    def miss(self, dv, msr):
        """Least largest |miss| of the three 1/alpha with x and m_S free in their ranges."""
        k1, r = np.asarray(mw.rt.SUSY) / 2 / np.pi + mw.B["Q"], np.array(mw.balance({}, 1e8)[0], float)
        for b, v in dv.items():
            r = r + mw.B[mw.BLOCKS[b][0]] * (v + self.D[b][1] * LG)
        rows = np.vstack([np.c_[-sg * mw.rt.K, sg * k1, -np.ones(3)] for sg in (1, -1)])
        s = linprog([0, 0, 1], A_ub=rows, b_ub=np.r_[-r, r], bounds=[(0.75 * mw.XST, 1.25 * mw.XST), tuple(np.log(np.array(msr) / 1e8)), (0, None)], method="highs").x
        return [float(s[2]), float(s[0]), float(1e8 * np.exp(s[1]))]

    def reduced(self, v, hr, hc, k, skip_r, skip_c):
        keep_r, keep_c = [i for i in range(v.shape[0]) if i != skip_r], [j for j in range(v.shape[1]) if j != skip_c]
        a = assignment(v[np.ix_(keep_r, keep_c)], tuple(keep_r.index(i) for i in hr), tuple(keep_c.index(j) for j in hc), k)
        return None if a is None else a[0]

    def two(self, vu, vd, P, i, j, qu1v, qd1v):
        return min(0.0, max(qu1v[i] + qd1v[j], qu1v[j] + qd1v[i]))              # u_L and d_L in different fields

    def cap(self, e):
        x = self.p.new(lo=-600.0)
        self.le(plus((e, 1), (ONE(x), -1)), 0.0)
        return ONE(x)

    def square(self, W, low, val):
        """Determinant of a square block."""
        p, n = self.p, len(W)
        x, u, v = p.new(), [p.new() for _ in range(n)], [p.new() for _ in range(n)]
        for i in range(n):
            for j in range(n):
                for y in W[i][j] or ():
                    self.le(plus((y, 1), (ONE(u[i]), -1), (ONE(v[j]), -1)), 0.0)
        self.le(({**{a: 1.0 for a in u + v}, x: -1.0}, 0.0), 0.0)
        i, j = linear_sum_assignment(-val)
        self.le(plus((ONE(x), 1), *((low[a][b], -1) for a, b in zip(i, j, strict=True))), 0.05)
        return x, (float(val[i, j].sum()), list(zip(i, j, strict=True)))

    def split(self, s):
        """Lepton heavy block: (largest mass of L46, largest 3-minor of the e block, expression above its 2-minors)."""
        W, low, val, hr, hc = s
        p = self.p
        x = p.new()
        for i in range(4):
            for y in W[i][7] or ():
                self.le(plus((y, 1), (ONE(x), -1)), 0.0)
        i = int(val[:4, 7].argmax())
        self.le(plus((ONE(x), 1), (low[i][7], -1)), 0.05)
        We, le_, ve = [r[:7] for r in W[4:]], [r[:7] for r in low[4:]], val[4:, :7]
        y, _ = self.minor(We, le_, ve, (0, 1, 2), (), 0)
        two = self.dual(We, (), (), 2)
        return x, y, two

    def neutrinos(self, hu, hu_val, hu_low, Nu, nu_val, sec, P, share):
        d, p, k = self.d, self.p, len(self.d.N)
        M = np.full((k, k), NO)
        for i in range(k):
            for j in range(i, k):
                M[i, j] = M[j, i] = self.top(("NN", i, j))[0]
        i, j = linear_sum_assignment(-M)
        a = [p.new(lo=-300.0, hi=20.0) for _ in range(k)]
        for x in range(k):
            for y in range(x, k):
                if (t := self.up(("NN", x, y))) is not None:
                    self.le(({t: 1.0} | ({a[x]: -2.0} if x == y else {a[x]: -1.0, a[y]: -1.0}), 0.0), 0.0)
        # tight on the best assignment: sum of the potentials = half of the determinant
        self.le(plus((({x: 2.0 for x in a}, 0.0), 1), *((self.mono(("NN", min(x, y), max(x, y))), -1) for x, y in zip(i, j, strict=True))), 0.05, "nu")
        unit = np.log(VU**2 / mw.MS * 1e9) + LG
        s = 0.5 * (np.log(NU) - unit)                                          # wanted: half of the logarithm of the seesaw sum
        L = [self.cap(share("lepton", 0, skip_r=(x,))) for x in range(4)]
        v0 = [self.reduced(np.where(np.arange(sec["lepton"][2].shape[0])[:, None] == x, NO, sec["lepton"][2]), sec["lepton"][3], sec["lepton"][4], 0, x, None) - P["lepton"][0][1][0] for x in range(4)]
        R, best = np.full((4, k), NO), {}
        for x in range(4):
            for y in range(k):
                for h in range(3):
                    t = self.up(("LNH", x, y, h))
                    if t is not None:
                        self.nuup(plus((ONE(t), 1), (ONE(hu[h]), 1), (ONE(Nu), -1), (L[x], 1), (ONE(a[y]), -1)), s + self.tol / 2)
                        z = self.top(("LNH", x, y, h))[0] + hu_val[h] - nu_val
                        if z > R[x, y]:
                            R[x, y], best[x, y] = z, h
        Rl = R + np.array(v0)[:, None]
        r = Rl.max(0)
        big = np.full((k + 1, k + 1), NO)                                      # tropical inverse: assignment of the bordered matrix less the determinant
        big[1:, 1:], big[0, 1:], big[1:, 0] = M, r, r
        bi, bj = linear_sum_assignment(-big)
        val = big[bi, bj].sum() - M[i, j].sum()
        x, y = int(bj[0]) - 1, int(bi[list(bj).index(0)]) - 1
        lx, ly = int(Rl[:, x].argmax()), int(Rl[:, y].argmax())
        yl = lambda f, n: plus((self.mono(("LNH", f, n, best[f, n])), 1), (hu_low[best[f, n]], 1), (ONE(Nu), -1))  # noqa: E731
        g = lambda f: self.weight(sec["lepton"], P["lepton"], f)  # noqa: E731
        edges = [(int(q) - 1, int(w) - 1) for q, w in zip(bi, bj, strict=True) if q and w]
        self.le(plus((yl(lx, x), -1), (yl(ly, y), -1), (g(lx), -1), (g(ly), -1), *((self.mono(("NN", min(e), max(e))), -1) for e in edges), (({q: 2.0 for q in a}, 0.0), 1)), -2 * s + self.tol, "nu")
        self.out["neutrino, eV"] = float(np.exp(val + unit))
        self.out["neutrino through N"] = [d.N[x], d.N[y], float(np.exp(-(big[bi, bj].sum() - M[i, j].sum() - r[x] - r[y])) * mw.GST * mw.MS)]
        dirs = NO
        for t in [t for t in d.e if t[0] == "LLHH"]:
            z = self.up(t)
            if z is not None:
                self.le(plus((ONE(z), 1), (ONE(hu[t[3]]), 1), (ONE(hu[t[4]]), 1), (ONE(Nu), -2)), 2 * s + self.tol, "nu")
                dirs = max(dirs, self.top(t)[0] + hu_val[t[3]] + hu_val[t[4]] - 2 * nu_val)
        self.out["neutrino, direct term, eV"] = float(np.exp(dirs + unit))

    def nuup(self, e, b):
        if not hasattr(self, "nus"):
            self.nus = self.p.new(lo=0.0, cost=1.0)
            self.p.soft.setdefault("nu", []).append(self.nus)
        self.le(plus((e, 1), (ONE(self.nus), -1)), b)

    def weight(self, s, P, f):
        """Lower bound of the weight of the field L_f in the light space: one other field with a mass."""
        _, low, val, _, _ = s
        o = max((i for i in range(4) if i != f), key=lambda i: val[i, 7])
        x = self.p.new(hi=0.0)
        self.le(plus((ONE(x), 1), (low[o][7], -1), (ONE(self.lmax(s)), 1)), 0.05)
        return ONE(x)

    def lmax(self, s):
        if not hasattr(self, "lm"):
            self.lm = self.p.new()
            for i in range(4):
                for y in s[0][i][7] or ():
                    self.le(plus((y, 1), (ONE(self.lm), -1)), 0.0)
        return self.lm

    def solve(self, seconds=120):
        s = self.p.solve(seconds)
        if s.x is None:
            return None
        v = {k: float(sum(s.x[i] * self.p.cost[i] for i in w)) for k, w in self.p.soft.items()}
        return s.fun, s.x[: self.d.n], v, float(1e8 * np.exp(s.x[self.ms]))


def restore(d, l, roof):
    """Newton steps on D = 0 (smallest change of the logarithms, no vev above the roof)."""
    l, top = l.copy(), np.log(roof)
    for _ in range(12):
        v2 = np.exp(2 * l)
        res = d.q @ v2 - d.d0
        if np.abs(res).max() < 1e-7:
            break
        free = np.ones(d.n, bool)
        for _ in range(4):
            s = np.zeros(d.n)
            s[free] = np.linalg.lstsq(2 * d.q[:, free] * v2[free], -res, rcond=1e-10)[0]
            out = free & (l + s > top + 1e-9)
            if not out.any():
                break
            free &= ~out
        l = np.minimum(l + np.clip(s, -1, 1), top)
    return l


def value(d, l, names, **kw):
    """(violation at the point itself, l, per demand, m_S)"""
    kw = {k: v for k, v in kw.items() if k not in ("free", "force")}
    r = Program(d, l, names, 1e-3, **kw).solve()
    if r is None:
        return None
    dd = d.dterm(l) if "D" in names else 0.0
    return r[0] - r[2].get("D", 0.0) + dd, np.asarray(l), {**r[2], "D": dd}, r[3]


def descend(d, l, names, steps=40, radius=1.0, say=False, cut=None, **kw):
    """Programmes one after another from L; after each step D = 0 is restored and the violation is measured at the point itself: (violation, l, per demand, m_S)."""
    roof = kw.get("roof", ROOF)
    fix = (lambda x: restore(d, x, roof)) if "D" in names else (lambda x: x)
    best, stall = value(d, fix(np.minimum(np.asarray(l, float), np.log(roof))), names, **kw), 0
    if best is None:
        return None
    for it in range(steps):
        r = Program(d, best[1], names, radius, **kw).solve()
        if cut is not None and it >= 3 and best[0] - (it + 1) ** -1.0 * 8 > cut or r is not None and r[0] > best[0] - 0.02:      # hopeless, or nothing left to win
            break
        q = None if r is None else value(d, fix(r[1]), names, **kw)
        if say and q is not None:
            print(it, round(r[0], 3), "->", round(q[0], 3), {k: round(v, 2) for k, v in q[2].items() if v > 1e-3}, f"m_S {q[3]:.1e} r {radius:.2f}", flush=True)
        if q is None or q[0] > best[0] - 1e-6:                                  # the step was too long
            radius /= 3
            if radius < 0.02 or r is not None and r[0] > best[0] - 1e-3:
                break
            continue
        stall = stall + 1 if q[0] > best[0] - 0.01 else 0
        best, radius = q, min(radius * 1.5, 3.0)
        if best[0] < 1e-6 or stall >= 3:
            break
    return best


def stored(d):
    out = {}
    for o in json.load(open(mw.DATA / "m15_window_points.json"))["points"]:
        if "vevs" in o:
            out[o["point"] + " " + str(o.get("highest degree"))] = np.array([o["vevs"][k][0] for k in d.names]), o
    return out


def main(terms, out, starts, seed, names="all"):
    d, t0, res = Data(terms), time.time(), []
    names = list(ALL) if names == "all" else names.split(",")
    rng = np.random.default_rng(int(seed))
    first = [(k, v[0]) for k, v in stored(d).items()]
    for s in range(int(starts)):
        name, l = first[s] if s < len(first) else (f"random {s}", np.log(rng.uniform(0.02, 0.4, d.n)))
        b = descend(d, np.clip(l, -19, np.log(ROOF)), names)
        if b is None:
            continue
        e = Program(d, b[1], names).out
        res.append({"start": name, "violation": b[0], "by demand": {k: round(v, 3) for k, v in b[2].items() if v > 1e-4}, "m_S": b[3], "values": e, "l": b[1].tolist()})
        print(name, round(b[0], 3), res[-1]["by demand"], f"{time.time() - t0:.0f} s", flush=True)
        json.dump({"names": names, "vevs": d.names, "runs": res}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
