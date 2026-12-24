# ruff: noqa: E501
"""Integer program for vacua of content 28 protected at every order by one-sided R symmetries (a2cubed-28-rsym).

A = set of neutral components with a vev. Conditions:
  D    D = 0 with the Fayet-Iliopoulos term, every vev of A non-zero, one member of a hidden doublet, charge rank 11
       (the rank by cuts, one at a time);
  W    one (g, c >= 0) with R(A) <= 0 and c.K >= d: no term of W made of A, at any order;
  H    for every H_d copy j one more (g_j, c_j) with R_j(A) <= 0, R_j(H_u top) + R_j(H_d j) <= c_j.K - d: no mass at any
       order for the H_u of the cubic top;
  M    matching of the extra pairs: `low` = with mass terms of at most KM vevs of A; `any` = only not forbidden by the
       charges of W and H (then the value is an upper bound at all orders);
  F    number of F equations up to degree KW not above |A| - 11; independent by cuts.
Completeness: g in [-1, 1]^11, c in [0, 1]^7, gap d = 0.01, vevs^2 between 0.02 and 300 (sum |v|^2 q = -Tr q).
"""

import itertools
import sys
import time
from collections import Counter

import a2cubed_28_rsym as rs
import a2cubed_vacua as av
import networkx as nx
import numpy as np
import scipy.sparse as ss
import z3xz6_vacua as vc
from scipy.optimize import Bounds, LinearConstraint, milp

GAP = 0.01
KY = 4


class Data:
    """Fields of the author's numbering (even under the matter parity) with 11 neutral charges and 7 h charges."""

    def __init__(self, kw=7, km=6):
        self.e = e = av.Parity(kw, km)
        self.kw, self.km = kw, km
        self.r = r = rs.Rules()
        m = e.m
        assert (m.q == r.sp.q).all() and (m.r == r.sp.r).all()       # same order of the 263 fields
        b = np.linalg.svd(r.q[m.s], full_matrices=False)
        assert (b[1] > 1e-8).sum() == 11
        self.u = np.c_[r.q @ b[2][:11].T, r.h]                       # (263, 18)
        self.ids, self.n = e.ids, len(e.ids)
        self.x = self.u[e.ids]
        self.k = np.r_[np.zeros(11), rs.K]
        g = m.sets()
        self.top = [g["Hu-"][i] for i in e.hu].index(121)
        self.rows = {"D d": g["D"], "E e": g["E"], "six": g["six"], "W3": g["W+"], "H H": [g["Hu+"][i] for i in e.hu],
                     "h l": [x for i, x in enumerate(g["Hu+"]) if i not in e.hu]}
        self.cols = {"D d": g["d"], "E e": g["e"], "six": g["sixb"], "W3": g["W-"], "H H": [g["L-"][j] for j in e.hd],
                     "h l": [x for j, x in enumerate(g["L-"]) if j not in e.hd]}
        self.der = vc.derivatives(e.mo, kw)
        self.der = {i: [(x, r) for x, r in t if e.mo.present((e.ids[i],), list(r))] for i, t in self.der.items()}
        self.q, self.t = m.x.system(e.ids)
        hd = [g["L-"][j] for j in e.hd]
        lep = [x for j, x in enumerate(g["L+"]) if j not in e.hd]
        self.yuk = {}                                                # (type, row, column): supports of <= KY vevs, any H_d copy
        for t, r, c, hs in (("up", g["Q"], g["u"], [121]), ("down", g["Q"], g["d"], hd), ("lepton", lep, g["e"], hd)):
            for (i, x), (j, y) in itertools.product(enumerate(r), enumerate(c)):
                sup = {frozenset(m) for h in hs for k in range(KY + 1) for m in e.mo.find((x, y, h), k).tolist()
                       if e.mo.present((x, y, h), m)}
                if sup:
                    self.yuk[t, i, j] = vc.least(sup)
        m, self.zero = e.m, {}                                       # supports that switch on Q Q Dbar, Q Q Q L (<= 5, 4 vevs)
        legs = {"QQD": (m.t[1, -1, 1, 1], m.t[-1, 0, -1, 1], g["D"]),
                "QQQL": (m.t[0, 1, 1, 1], m.t[1, -1, 1, 1], m.t[-1, 0, -1, 1], [x for j, x in enumerate(g["L-"]) if j not in e.hd])}
        for op, (sets, top) in {"QQD": (legs["QQD"], 5), "QQQL": (legs["QQQL"], 4)}.items():
            self.zero[op] = vc.least({frozenset(r) for x in itertools.product(*sets) for k in range(min(top, 2 * max(e.mo.lev)) + 1)
                                      for r in e.mo.find(x, k).tolist() if k + len(x) > 2 and e.mo.present(x, r)})
        self.clash = [(e.ids.index(a), e.ids.index(b)) for a, b in m.x.clash]


class Program:
    def __init__(self, d, big=300.0, eps=0.02):
        self.d, self.size, self.rows, self.low, self.up, self.int = d, 0, [], [], [], []
        n = d.n
        self.xv = self.new(n, 0, 1, 1)
        self.y = self.new(n, 0, big)
        for r, v in zip(d.q, d.t, strict=True):
            self.add({self.y + i: a for i, a in enumerate(r) if abs(a) > 1e-12}, v, v)
        for i in range(n):
            self.add({self.y + i: 1, self.xv + i: -big}, -np.inf, 0)
            self.add({self.y + i: 1, self.xv + i: -eps}, 0, np.inf)
        for i, j in d.clash:
            self.add({self.xv + i: 1, self.xv + j: 1}, -np.inf, 1)
        self.cert, self.goal, self.eq = [], {}, []

    def new(self, n, lo, hi, integer=0):
        k = self.size
        self.size += n
        self.low += [lo] * n
        self.up += [hi] * n
        self.int += [integer] * n
        return k

    def add(self, row, lo, hi):
        self.rows.append((row, lo, hi))

    def certificate(self, extra=(), equal=False):
        """(g, c) with R(A) <= 0 (= 0 if equal) and c.K - R(extra) >= GAP; returns its first variable."""
        d = self.d
        f = self.new(11, -1, 1)
        self.new(7, 0, 1)
        for i, a in enumerate(d.x):
            z = {f + k: v for k, v in enumerate(a) if abs(v) > 1e-12}
            big = np.abs(a).sum()
            self.add(z | {self.xv + i: big}, -np.inf, big)
            if equal:
                self.add(z | {self.xv + i: -big}, -big, np.inf)
        e = d.k - d.u[list(extra)].sum(0)
        self.add({f + k: v for k, v in enumerate(e) if abs(v) > 1e-12}, GAP, np.inf)
        self.cert.append((f, tuple(extra)))
        return f

    def masses(self, mode, types, skip_top=True):
        """Matching variables z. mode low: supports; any: allowed by every certificate made so far."""
        d, self.z = self.d, {}
        sup = {}
        for t in types:
            for i, a in enumerate(d.rows[t]):
                if t == "H H" and i == d.top and skip_top:
                    continue
                for j, b in enumerate(d.cols[t]):
                    s = d.e.tab[t][1].get((i, j), []) if mode == "low" else None
                    if mode == "low" and not s or mode == "any" and not d.e.mo.cone((a, b)):
                        continue
                    z = self.z[t, i, j] = self.new(1, 0, 1, 1)
                    if mode == "low":
                        for x in s:
                            if x not in sup:
                                sup[x] = self.new(1, 0, 1)
                                for k in x:
                                    self.add({sup[x]: 1, self.xv + k: -1}, -np.inf, 0)
                        self.add({z: 1} | {sup[x]: -1 for x in s}, -np.inf, 0)
                    v = d.u[a] + d.u[b] - d.k
                    big = np.abs(v).sum()
                    for f, _ in self.cert:
                        self.add({f + k: c for k, c in enumerate(v) if abs(c) > 1e-12} | {z: -big}, -big, np.inf)
        self.of = {t: [z for k, z in self.z.items() if k[0] == t] for t in types}
        for t in types:
            for i in range(len(d.rows[t])):
                self.add({z: 1 for k, z in self.z.items() if k[:2] == (t, i)}, -np.inf, 1)
            for j in range(len(d.cols[t])):
                self.add({z: 1 for k, z in self.z.items() if k[0] == t and k[2] == j}, -np.inf, 1)
            self.goal |= {z: 1 for z in self.of[t]}

    def fcount(self):
        """e_i >= 1 if a term of dW/dphi_i (degree of W <= KW) is on; sum e <= |A| - 11."""
        for t in self.d.der.values():
            e = self.new(1, 0, 1)
            self.eq.append(e)
            for x in vc.least([x for x, _ in t]):
                self.add({e: 1} | {self.xv + k: -1 for k in x}, 1 - len(x), np.inf)
        self.add({e: 1 for e in self.eq} | {self.xv + i: -1 for i in range(self.d.n)}, -np.inf, -11)

    def solve(self, limit, need=None):
        """Maximise the matching; rank 11 by cuts. (message, A, value, bound, x)."""
        end = time.time() + limit
        q = self.d.q
        while True:
            ri, ci, v, lo, hi = [], [], [], [], []
            for k, (row, a, b) in enumerate(self.rows):
                ri += [k] * len(row)
                ci += list(row)
                v += list(row.values())
                lo.append(a)
                hi.append(b)
            c = np.zeros(self.size)
            for i, w in self.goal.items():
                c[i] = -w
            r = milp(c, constraints=LinearConstraint(ss.csr_matrix((v, (ri, ci)), (len(lo), self.size)), lo, hi),
                     integrality=np.array(self.int), bounds=Bounds(self.low, self.up),
                     options={"time_limit": max(5.0, end - time.time()), "mip_rel_gap": getattr(self, "gap", 0.0)})
            if r.x is None:
                return r.message, None, None, None, None
            on = np.flatnonzero(r.x[self.xv: self.xv + self.d.n] > 0.5).tolist()
            _, s, vt = np.linalg.svd(q[:, on].T)
            null = vt[int((s > 1e-7).sum()):]
            if len(null) == 0:
                return r.message, on, -r.fun, -r.mip_dual_bound if r.mip_dual_bound is not None else None, r.x
            self.add({self.xv + i: 1 for i in range(self.d.n) if np.abs(null @ q[:, i]).max() > 1e-6}, 1, np.inf)


def heavy(d, on):
    """Pairs with mass terms of at most KM vevs of A, by matching (H_u of the top left out)."""
    a, out = set(on), {}
    for t, (_, ent) in d.e.tab.items():
        g = nx.Graph()
        for (i, j), s in ent.items():
            if not (t == "H H" and i == d.top) and any(x <= a for x in s):
                g.add_edge(("r", i), ("c", j))
        out[t] = len(nx.max_weight_matching(g, maxcardinality=True))
    return out


def equations(d, on):
    a = set(on)
    return {i: Counter(len(r) for x, r in t if x <= a) for i, t in d.der.items() if any(x <= a for x, _ in t)}


def main(mode="any", limit=300, higgs="H", fc="", equal=""):
    t0, d = time.time(), Data()
    print("fields", d.n, "heavy pairs wanted", d.e.full, "less one", round(time.time() - t0), "s", flush=True)
    p = Program(d)
    if "0" not in higgs:
        p.certificate(equal=bool(equal))
    if "H" in higgs:
        a = d.rows["H H"][d.top]
        for b in d.cols["H H"]:
            p.certificate((a, b))
    if "S" in higgs:                                                 # one single symmetry for all copies
        a, f = d.rows["H H"][d.top], p.cert[0][0]
        for b in d.cols["H H"]:
            e = d.k - d.u[a] - d.u[b]
            p.add({f + k: v for k, v in enumerate(e) if abs(v) > 1e-12}, GAP, np.inf)
    p.masses(mode, list(d.rows))
    if fc:
        p.fcount()
    print("variables", p.size, "integer", sum(p.int), "rows", len(p.rows), flush=True)
    msg, on, v, bound, _ = p.solve(float(limit))
    print(mode, higgs, fc, equal, "|", msg[-60:], "value", v, "bound", bound, "|A|", on and len(on), "A", on, round(time.time() - t0), "s")
    if on:
        print("  heavy with <= 6 vevs", heavy(d, on), "F equations {position: {vevs: terms}}", equations(d, on), "moduli", len(on) - 11)


if __name__ == "__main__":
    main(*sys.argv[1:])
