# ruff: noqa: E501
"""Vacuum sets of content 28 inside its matter parity (a2cubed-28).

A = set of even neutral components with a vev; at most one member of each hidden doublet, so that the
off-diagonal D terms of the hidden SU(2) vanish by themselves (this covers alignments along two orthogonal
directions only). Mixed-integer program of z3xz6_vacua.py: D = 0 with the Fayet-Iliopoulos term on 15 charges,
one light Higgs pair (zero block), masses by matching (upper bounds). Condition on F, up to degree KW of W:
  strict  no term of W or dW made of vevs;
  R       no term of W; every F equation has no or at least two terms of nearly equal degree;
  RC      R and not more F equations than D-flat moduli;
  RK      RC and the F equations outside A have a common solution with every vev of A non-zero for generic
          coefficients: one generic ratio of terms from each equation, all independent (cuts added until it holds);
  +f (for example weak+f, RC+f): every vev has positive charge under one combination f of the broken charges, and
          f(H_u(121) H_d) > 0 for all H_d: W = 0 on A and the Higgs mass vanish at every order;
  weak    only the second half of R;   none    no condition on F.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE KW KM LIMIT [NEED] [TOTAL]
     NEED like "D d=10;E e=7"
"""

import itertools
import sys
import time
from collections import Counter

import a2cubed_joint as jo
import a2cubed_orders as ao
import a2cubed_symmetries as sy
import numpy as np
import z3xz6_vacua as vc


class Flat:
    """What vc.Program needs to know: D-term rows and the pairs that may not be on together."""

    def __init__(self, m, ids):
        self.m = m
        self.clash = [(i, j) for i, j in m.doublets if i in ids and j in ids]

    def system(self, idx):
        a = np.vstack([self.m.q[idx], self.m.q.sum(0)]).T.astype(float) / 432
        u, s, _ = np.linalg.svd(a, full_matrices=False)
        a = u[:, : int((s > 1e-8 * s[0]).sum())].T @ a
        return a[:, :-1], -a[:, -1]


class Parity:
    def __init__(self, kw, km):
        m = self.m = ao.Model()
        self.s = sy.Symmetries(m)
        on, chi = jo.parity(self.s)
        self.ids = [m.s[i] for i in on]
        m.x = Flat(m, self.ids)
        self.x = self.s.values(chi, 2)[0]
        g = m.sets()
        hp = (-self.x[g["Q"][0]] - self.x[g["u"][0]]) % 2
        self.hu = [i for i, f in enumerate(g["Hu+"]) if self.x[f] == hp]
        self.hd = [i for i, f in enumerate(g["L-"]) if self.x[f] == hp]
        self.mo = ao.Monomials(m, (max(kw, km) + 1) // 2, self.ids)
        self.tab = self.tables(km)
        self.full = {t: min(s) for t, (s, _) in self.tab.items()}

    def tables(self, km):
        g, out, mo = self.m.sets(), {}, self.mo
        for t, (a, b) in sy.PAIRS.items():
            ent = {}
            for (i, u), (j, v) in itertools.product(enumerate(g[a]), enumerate(g[b])):
                if (self.x[u] + self.x[v]) % 2:
                    continue
                sup = []
                for k in range(1, km + 1):
                    for r in mo.find((u, v), k).tolist():
                        y = frozenset(r)
                        if not any(z <= y for z in sup) and mo.present((u, v), r):
                            sup.append(y)
                if sup:
                    ent[i, j] = vc.least(sup)
            out[t] = (len(g[a]), len(g[b])), ent
        (nu, nl), ent = out.pop("Hu L")
        hu, hd = self.hu, self.hd
        lu, ld = [i for i in range(nu) if i not in hu], [j for j in range(nl) if j not in hd]
        out["H H"] = (len(hu), len(hd)), {(hu.index(i), hd.index(j)): v for (i, j), v in ent.items() if i in hu}
        out["h l"] = (len(lu), len(ld)), {(lu.index(i), ld.index(j)): v for (i, j), v in ent.items()
                                          if i not in hu}
        return out


def deeper(e, on, kmax, done):
    """Clauses broken by the set `on` in degrees done+1 .. kmax of W: supports of W or dW made of `on`."""
    m, a = e.m, [e.ids[i] for i in on]
    mo, out, terms = ao.Monomials(m, (kmax + 1) // 2, a), set(), Counter()
    for d in range(done + 1, kmax + 1):
        rows = [((), r) for r in mo.find((), d).tolist()]
        rows += [((i,), r) for i, f in enumerate(e.ids) if i not in on for r in mo.find((f,), d - 1).tolist()]
        for x, r in rows:
            terms[d, "dW" if x else "W"] += 1
            c = Counter(r)
            one = [i for i, n in c.items() if n == 1]
            # W with a linear factor: the derivative needs one field less
            out |= {frozenset(on[k] for k in c if k != i) for i in one} if one and not x else {
                frozenset(on[k] for k in c)}
        if out:
            break
    return vc.least(out), dict(terms)


def circuits(der, on, draws=20, seed=1):
    """Minimal dependent sets of F equations, as (supports on, other supports). For generic coefficients the
    equations have a common solution without zeros only if every k of them have terms whose ratios span at least
    k dimensions; by Rado's theorem that is the rank of one random ratio combination for each equation."""
    s, pos, eq, rng = set(on), {i: k for k, i in enumerate(on)}, [], np.random.default_rng(seed)
    for i, sup in der.items():
        rows = [(x, m) for x, m in sup if x <= s]
        if i in s or not rows:
            continue
        v = np.zeros((len(rows), len(on)))
        for r, (_, m) in enumerate(rows):
            for a in m:
                v[r, pos[a]] += 1
        eq.append((v[1:] - v[0], {x for x, _ in rows}, {x for x, _ in sup} - {x for x, _ in rows}))
    out = set()
    if not eq:
        return out, 0, 0
    a = np.array([rng.normal(size=len(d)) @ d for d, _, _ in eq])
    rank = np.linalg.matrix_rank(a)
    for _ in range(draws if rank < len(a) else 0):
        base = []
        for k in rng.permutation(len(a)):
            b = a[[*base, k]]
            if np.linalg.matrix_rank(b) == len(b):
                base.append(k)
                continue
            z = np.abs(np.linalg.svd(b.T)[2][-1]) > 1e-8
            c = [x for x, t in zip([*base, k], z, strict=True) if t]
            out.add((frozenset(x for j in c for x in eq[j][1]), frozenset(x for j in c for x in eq[j][2])))
    return out, rank, len(a)


def protect(p, e, d=0.02):
    """Rows for f in [-1, 1]^15 (two variables in [0, 1] each)."""
    f0, k = p.size, e.m.free.shape[1]
    p.size += 2 * k
    q = e.m.free.astype(float)

    def row(i):
        return {f0 + a: x for a, x in enumerate(q[i]) if x} | {f0 + k + a: -x for a, x in enumerate(q[i]) if x}

    for n, i in enumerate(e.ids):
        big = np.abs(q[i]).sum() + d
        p.add(row(i) | {n: -big}, d - big, np.inf)
    g = e.m.sets()
    top = g["Hu+"][g["Hu-"].index(121)]
    for j in e.hd:
        z = Counter(row(top))
        for a, x in row(g["L-"][j]).items():
            z[a] += x
        p.add(dict(z), d, np.inf)


def main(mode="strict", kw=6, km=5, limit=100, need="", total=0, deep=0):
    t0, kw, km = time.time(), int(kw), int(km)
    e = Parity(kw, km)
    mo = e.mo
    bad, count = vc.flat_clauses(mo, kw)
    der = vc.derivatives(mo, kw)
    print("even", len(e.ids), "W by degree", count, "minimal clauses", len(bad), "full", e.full, round(time.time() - t0),
          "s", flush=True)
    mode, f = mode.replace("+f", ""), "+f" in mode
    p = vc.Program(mo, bad if mode == "strict" else [], e.tab, {})
    if mode in ("R", "RC", "RK"):
        full = set()
        for k in range(3, kw + 1):
            full.update(frozenset(r) for r in mo.find((), k).tolist())
        for x in vc.least(full):
            p.add({i: 1 for i in x}, -np.inf, len(x) - 1)
    if mode in ("R", "RC", "RK", "weak"):
        p.cancel(der, mode in ("RC", "RK"))
    if mode == "RK":
        for a, b in vc.two_circuits(der, vc.least(full), len(e.ids)):
            p.add({p.sup_f[x]: 1 for x in a} | {p.sup_f[x]: -1 for x in b}, -np.inf, len(a) - 1)
    if mode in ("RC", "RK"):                    # equations off the set <= D-flat moduli = |A| - 11
        p.add({y: 1 for y in p.eqs} | {i: -1 for i in range(p.n)}, -np.inf, -11)
    if f:
        protect(p, e)
    p.light_higgs(e.tab["H H"])
    p.add({v: 1 for v in p.of["H H"]}, len(e.hu) - 1, len(e.hu) - 1)
    if 121 in [e.m.sets()["Hu-"][i] for i in e.hu]:                    # the cubic H_u is part of the light one
        k = [e.m.sets()["Hu-"][i] for i in e.hu].index(121)
        # row without any mass term up to KM: light H_u = H_u(121). A row that is only left unpaired is not
        # enough: with an entry of lower order than the rest it has weight ~ 1e-6 in the light state
        p.add({p.need_h + k: 1}, 1, 1)
        p.add({p.need_h + len(e.hu) + j: 1 for j in range(len(e.hd))}, len(e.hd), len(e.hd))
        # its weight is not zero only if n - 1 pairs can be matched without that row
        p.add({p.oz + c: 1 for c, (t, i, _) in enumerate(p.z) if t == "H H" and i == k}, 0, 0)
    for x in filter(None, need.split(";")):
        t, n = x.split("=")
        p.add({v: 1 for v in p.of[t]}, int(n), np.inf)
    if int(total):
        p.add({v: 1 for t in e.tab for v in p.of[t]}, int(total), np.inf)
    print("supports", len(p.sup), "variables", p.size, "rows", len(p.rows), flush=True)
    q = mo.m.free[mo.ids]
    while True:
        msg, on, v, bound = p.solve({v: 1 for t in e.tab for v in p.of[t]}, float(limit))
        print(msg[-70:], "value", v and round(v), "bound", bound and round(bound, 2), "of", sum(e.full.values()) - 1,
              "|A|", on and len(on), on and p.ranks(on), round(time.time() - t0), "s", flush=True)
        if not on:
            return
        rk = np.linalg.matrix_rank(q[on])
        if mode == "RK":
            cut, a, b = circuits(der, on)
            print("   F equations", b, "independent", a, "cuts", len(cut), "A", on, flush=True)
            for x, y in cut:
                p.add({p.sup_f[z]: 1 for z in x} | {p.sup_f[z]: -1 for z in y - x}, -np.inf, len(x) - 1)
            if cut:
                continue
        if rk == 11 and int(deep):
            cut, terms = deeper(e, on, int(deep), kw)
            print("   deeper", terms, "cuts", len(cut), flush=True)
            for x in cut:
                p.add({i: 1 for i in x}, -np.inf, len(x) - 1)
            if cut:
                continue
        if rk == 11:
            print("A (positions)", on, "\nA (fields)", [int(mo.ids[i]) for i in on])
            print("F equations with terms", {i: Counter(len(m) for x, m in t if x <= set(on)) for i, t in der.items()
                                             if any(x <= set(on) for x, _ in t)})
            return
        _, s, vt = np.linalg.svd(q[on].astype(float))
        null = vt[int((s > 1e-8).sum()):]
        p.add({i: 1 for i in range(len(q)) if np.abs(null @ q[i]).max() > 1e-6}, 1, np.inf)


if __name__ == "__main__":
    main(*sys.argv[1:])
