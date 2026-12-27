# ruff: noqa: E501
"""Masses, Yukawas and proton couplings at a stored zero of m1_m4_vacuum.py, coefficients of degree 3 and 4 exact (task m1-m4-lists).

One number per hidden invariant; charged fields enter with one state of their colour and weak multiplet (highest weight for the first, the opposite one for the second), whose sign
comes from the stored Standard Model generators.  Ranks are read at the point itself: vevs of parallel hidden doublets then give their exact zeros.
Run: python FILE LABELS.pkl VAC.json POINT DRAWS MASS_VEVS YUKAWA_VEVS OUT.json [H:L]
"""

import itertools
import json
import sys
from collections import Counter, defaultdict
from math import factorial

import m1_m4_score as sc
import m1_m4_vacuum as mv
import numpy as np
from generic_count_lib import reduce


def put(z, x, y, w):
    return np.einsum("abc,ai,bj,c->ij", z, x, y, w)


class Physics:
    def __init__(self, labels, rec, point, seed=100, use=True, zero=None):
        self.p = p = zero or mv.Zero(labels, rec["names"], 3)
        self.t, self.ct, self.m, self.ex = p.t, p.ct, p.ct.m, p.ex
        self.c, self.use = self.t.c, use
        if rec:
            v = np.array(rec["points"][point]["vevs"])
            self.x = np.exp(v[:, 0] + 1j * v[:, 1])
        self.seed, self.a, self.stat, self.worst = seed, {}, Counter(), 0.0
        self.memo = {}
        self.states()

    def states(self):
        """{(field, Standard Model weight): (stored number, sign)} from the highest state down."""
        key, c = self.c.d["key"], self.c
        q = json.loads((mv.DATA / mv.QUARTIC[key]).read_text())["generators"]
        sm = np.array(c.d["sm"], dtype=np.int64)
        low = []
        for r, m in q:
            w = np.array(r)
            for z in (w, -w):
                if any((z == -s).all() for s in sm):
                    low.append((tuple((-z).tolist()), {(int(i) if (z == w).all() else int(j)): ((int(j), x) if (z == w).all() else (int(i), x)) for j, i, x, _ in m}))
        self.low = low
        self.st = {}
        for j, n in enumerate(self.ex.no):
            if n is None:
                continue
            seen, todo = {n: 1.0}, [n]
            while todo:
                z = todo.pop()
                for _, g in low:
                    if z in g and g[z][0] not in seen:
                        seen[g[z][0]] = seen[z] * np.sign(g[z][1])
                        todo.append(g[z][0])
            self.st[j] = seen

    def number(self, f, charged):
        """Exact polynomial coefficient of the colour and weak singlet of the fields f (first CHARGED ones carry Standard Model charge), or None."""
        t = self.ex.ex if len(f) <= 4 else self.ex.five
        n = [self.ex.no[j] for j in f]
        if None in n or len(f) > 4:
            return None
        rest = tuple(n[charged:])
        sg = np.prod(self.ex.s[list(f)])
        for w in itertools.product(*(self.st[j].items() for j in f[1:charged])):
            k = tuple(sorted((n[0], *(z for z, _ in w), *rest)))
            if k in t:
                return t[k] * sg * np.prod([s for _, s in w]) / np.prod([factorial(z) for z in Counter(rest).values()])
        return "missing"

    def coef(self, f, charged):
        key = (*f[:charged], *sorted(f[charged:]))
        if key in self.memo:
            return self.memo[key]
        v = self.c.vector(f)
        ids = tuple(sorted(self.c.comp[j][0] for j in f))
        if ids not in self.a:
            self.a[ids] = self.block(f, charged, len(v))
        z = self.a[ids] @ v
        self.memo[key] = z
        return z

    def block(self, f, charged, n):
        """Coefficients of the invariants of the multiplets of f: exact where the degree is 3 or 4."""
        k, c = len(f), self.c
        rng = np.random.default_rng([self.seed, *sorted(c.comp[j][0] for j in f)])  # the same number in every run
        draw = rng.normal(size=n) + 1j * rng.normal(size=n)
        sets = []
        if k <= 4 and self.use:
            for h in itertools.product(*(range(len(c.d["mult"][c.comp[j][0]]["high"])) for j in f)):
                g = [c.at[c.comp[j][0], x] for j, x in zip(f, h, strict=True)]
                if [c.type[j] for j in g] == [c.type[j] for j in f] and self.t.ok(g):
                    z = self.number(g, charged)
                    if z == "missing":
                        self.stat[k, "allowed, not in the list"] += 1
                        z = 0.0
                    if z is not None:
                        sets.append((c.vector(g), z))
            if sets:
                a, b = np.array([s[0] for s in sets]), np.array([s[1] for s in sets], complex)
                r = np.linalg.pinv(a, rcond=1e-9) @ b
                self.worst = max(self.worst, float(np.abs(a @ r - b).max()))
                self.stat[k, "zero" if not np.abs(b).max() else "exact"] += 1
                return r
        self.stat[k, "drawn"] += 1
        big = np.prod([factorial(z) for z in Counter(c.comp[j][0] for j in f[charged:]).values()])  # the invariant sums over the exchanges of equal multiplets
        return draw / np.linalg.norm(draw) / big * (mv.GST * mv.LAM) ** (k - 3)

    def tensor(self, blocks, most, b):
        red = lambda v: reduce(b, v)  # noqa: E731
        tt, out = red(self.m.t), np.zeros((most + 1, *map(len, blocks)), complex)
        for i in np.ndindex(out.shape[1:]):
            f = [z[j] for z, j in zip(blocks, i, strict=True)]
            if red(sum(self.m.x[j] for j in f)) != tt:
                continue
            for k in range(most + 1):
                for r in self.t.rows(f, k):
                    out[(k, *i)] += self.coef([*f, *(self.t.on[q] for q in r)], len(f)) * np.prod(self.x[r.astype(int)])
        return out


def numbers(z):
    s = np.linalg.svd(z, compute_uv=False) if z.size else np.zeros(0)
    return [float(f"{x:.3g}") for x in s]


def null(z, least):
    """Orthonormal columns x with z x = 0 (singular values under LEAST), light combinations of the columns."""
    _, s, w = np.linalg.svd(z)
    return w[int((s > least * max(1.0, s.max(initial=0))).sum()) :].conj().T


def eaten(ph, k, side):
    return ph.ct.gold.get(ph.m.type[ph.ct.blocks[k][side][0]], []) if k not in ("8", "W") else []


def look(ph, nm, ny, hl=None, least=1e-12, tune=None):
    """{masses, Yukawas ...} for one draw.  TUNE: names of the H of one class whose least mass is taken out (what one condition on the flat directions does)."""
    ct, m, c = ph.ct, ph.m, ph.c
    b = m.lattice(ph.t.on)
    lost, light = ct.massless(b)
    red = lambda v: reduce(b, v)  # noqa: E731
    st = defaultdict(list)
    for j, ty in enumerate(c.type):
        st[ty].append(j)
    out, li = {"masses": {}, "no mass by classes": {k: v for k, v in lost.items() if v}}, {}
    for k, (r, q) in ct.blocks.items():
        z = ph.tensor((r, q), nm, b)
        if hl and k == "L":
            z[:, r.index(c.name.index(hl.split(":")[0])), :] = 0
        s = z.sum(0)
        if k in ("8", "W"):
            s = 2 * s
        if tune and k == "L":
            ix = [r.index(c.name.index(x)) for x in tune]
            u, w, v = np.linalg.svd(s[ix], full_matrices=False)
            s[ix] = (u[:, :-1] * w[:-1]) @ v[:-1]
        out["masses"][k] = {"values": numbers(s), "pairs": len(r) - len(eaten(ph, k, 0)), "rank by vevs": sc.steps(z), "massless": len(r) - len(eaten(ph, k, 0)) - sc.rank(s)}
        # class by class: a light H_d is a direction inside one class (the null space of the whole matrix would mix classes)
        for z, side in ((s.T, r), (s, q)):
            cl = [red(m.x[j]) for j in side]
            cols = []
            for v in dict.fromkeys(cl):
                ix = [i for i, w in enumerate(cl) if w == v]
                y = null(z[:, ix], least)
                w = np.zeros((len(side), y.shape[1]), complex)
                w[ix] = y
                cols.append(w)
            li[m.type[side[0]]] = np.hstack(cols)
    for k in "QudeLH":
        li.setdefault(k, np.eye(len(st[k])))
    out["light"] = {k: v.shape[1] for k, v in li.items() if k in "QudeLH"}
    out["yukawas"] = []
    hs = range(li["H"].shape[1])
    if tune:  # only the pair made light by hand
        ix = [st["H"].index(c.name.index(x)) for x in tune]
        hs = [h for h in hs if np.abs(li["H"][ix, h]).max() > 1e-6]
    for h in hs:
        hu = li["H"][:, h]
        hc = red(m.x[st["H"][int(np.abs(hu).argmax())]])
        dc = red(m.t - np.array(hc))
        cls = np.array([red(m.x[j]) == dc for j in st["L"]])
        y = ph.tensor((st["Q"], st["u"], st["H"]), ny, b)

        o = {"H_u": [c.name[st["H"][i]] for i in np.flatnonzero(np.abs(hu) > 1e-9)], "up": numbers(put(y.sum(0), li["Q"], li["u"], hu)), "up by vevs": sc.steps(y, lambda z, hu=hu: put(z, li["Q"], li["u"], hu))}
        # H_d = every light L direction in turn (classes do not mix)
        yd, ye = ph.tensor((st["Q"], st["d"], st["L"]), ny, b), ph.tensor((st["L"], st["e"], st["L"]), ny, b)
        o["H_d"] = []
        for q in range(li["L"].shape[1]):
            w = li["L"][:, q]
            rest = np.delete(li["L"], q, 1)
            o["H_d"].append({"L": [c.name[st["L"][i]] for i in np.flatnonzero(np.abs(w) > 1e-9)], "partner class of H_u": bool((cls | (np.abs(w) < 1e-9)).all()), "down": numbers(put(yd.sum(0), li["Q"], li["d"], w)), "down by vevs": sc.steps(yd, lambda z, w=w: put(z, li["Q"], li["d"], w)),
                             "leptons": numbers(put(ye.sum(0), rest, li["e"], w)), "leptons by vevs": sc.steps(ye, lambda z, w=w, rest=rest: put(z, rest, li["e"], w))})
        out["yukawas"].append(o)
    if not hl and not tune:
        out["couplings by classes, least number of vevs"] = [sc.proton(ct, m, [list(ct.neu).index(j) for j in ph.t.on], b, light, h) for h in light["H"]]
    out["terms"] = {f"{a} {z}": n for (a, z), n in sorted(ph.stat.items())}
    out["misfit of exact terms"] = ph.worst
    return out


def main(labels, vac, point, draws, nm, ny, out, hl=None):
    rec = json.load(open(vac))
    res = []
    for s in range(int(draws)):
        ph = Physics(labels, rec, int(point), 100 + s)
        o = look(ph, int(nm), int(ny), hl)
        res.append(o)
        print("draw", s, "| light", o["light"], "|", o["terms"], f"misfit {o['misfit of exact terms']:.1e}")
        for k, v in o["masses"].items():
            print("   mass", k, v["pairs"], "pairs", v["values"], v["rank by vevs"])
        for y in o["yukawas"]:
            print("   H_u", y["H_u"], "up", y["up"], y["up by vevs"])
            for h in y["H_d"]:
                print("       H_d", h["L"], h["partner class of H_u"], "down", h["down"], h["down by vevs"], "leptons", h["leptons"], h["leptons by vevs"], flush=True)
    for z in res[0].get("couplings by classes, least number of vevs", []):
        print("  ", z)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
