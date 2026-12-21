"""Quark Yukawas against baryon-number violation on flat directions of the E6 witness (R6015).

`Program` is the integer program of e6_flat_directions.py with one binary per COMPONENT, so it
knows the family directions: every monomial of W up to degree 6 keeps at least two components
off, each antitriplet has one direction, and the abelian and
family Cartan D-terms vanish. `couplings` lists the terms with three fields off, i.e. the
effective cubic couplings on the direction, after contracting the vevs.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_yukawa_vacuum.py [--all-shifts]
"""

import itertools
import sys
from collections import Counter

import e6_aligned_vacuum as av
import e6_degree6_vacuum as dv
import e6_flat_degree6 as d6
import e6_flat_directions as fd
import exotics as ex
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from strings4d import e6_three_three_one as m

EPS = .02


class Program:
    def __init__(self, key=ex.CANON):
        sym, tab = m.load_symmetry(), m.load()
        self.classes = m.right_classes(sym, tab[key], sym["shifts"][key]["h"])
        self.model = mo = fd.build(key)
        self.cats = mo.vev_categories()
        names = [x for k, v in self.cats.items() if k != "W3" for x in v]
        mo.terms[6] = [t for t, _ in d6.degree6(mo, self.classes, names)]
        self.neu = dv.Neutral(mo, names)
        self.neu.expand(1)
        self.lab, self.w, self.var = [], [], {}
        for n in names:
            f, o = mo.fs[mo.name[n]], int(mo.off[mo.name[n]])
            if f.dim == 1:
                self._add((n, None), [o], av.weight(f, (), mo.f))
            elif f.dim == 3:
                for g in range(3):
                    self._add((n, g), [o + g], av.weight(f, (g,), mo.f))
            else:
                self._add((n, None), [o, o + 4, o + 8], [0.] * 14)      # diagonal adjoint
        self.w = np.array(self.w).round().astype(int).T
        self.conds = self._conditions()

    def _add(self, label, comps, w):
        self.var.update(dict.fromkeys(comps, len(self.lab)))
        self.lab.append(label)
        self.w.append(w)

    def _conditions(self):
        out = set()
        for idx, _ in self.neu.w.values():
            for k in map(tuple, idx):
                c = Counter(k)
                for g in c:
                    rest = frozenset(self.var.get(x, -1) for x in k if x != g or c[g] > 1)
                    if -1 not in rest:
                        out.add(rest)
        return [s for s in out if not any(r < s for r in out)]

    def solve(self, want=(), min_family=0, limit=120):
        """Largest set with one field of every group in ``want`` on; [(name, direction)]."""
        n, rows, lo, hi = len(self.lab), [], [], []

        def row(d, a, b):
            r = np.zeros(2 * n)
            for i, x in d.items():
                r[i] += x
            rows.append(r)
            lo.append(a)
            hi.append(b)

        for c in self.conds:
            row(dict.fromkeys(c, 1), -np.inf, len(c) - 1)
        for r in self.w:
            row({n + i: x for i, x in enumerate(r) if x}, 0, 0)
        for i in range(n):
            row({n + i: 1, i: -1}, -np.inf, 0)
            row({n + i: 1, i: -EPS}, 0, np.inf)
        fam = {i: x for i, x in enumerate(self.lab) if x[1] is not None}
        for f in self.cats["F"]:
            row({i: 1 for i, x in fam.items() if x[0] == f}, -np.inf, 1)
        for g in range(3):
            row({i: 1 for i, x in fam.items() if x[1] == g}, 1, np.inf)
        row(dict.fromkeys(fam, 1), min_family, np.inf)
        for grp in want:
            row({i: 1 for i, x in enumerate(self.lab) if x[0] in grp}, 1, np.inf)
        c = np.r_[-np.ones(n) - np.isin(range(n), list(fam)), np.zeros(n)]
        s = milp(c, constraints=LinearConstraint(np.array(rows), lo, hi),
                 integrality=np.r_[np.ones(n), np.zeros(n)], bounds=Bounds(0, 1),
                 options={"time_limit": limit})
        if s.status == 2:
            return "infeasible"
        return None if s.x is None else [self.lab[i] for i in range(n) if s.x[i] > .5]

    def exact(self, on):
        """Integer |vev|^2 of the charged fields and the number of unbroken U(1)s."""
        idx = [i for i, x in enumerate(self.lab) if x in on and self.w[:, i].any()]
        w = self.w[:, idx]
        s = milp(np.ones(len(idx)), constraints=LinearConstraint(w, 0, 0),
                 integrality=np.ones(len(idx)), bounds=Bounds(1, 30))
        x = np.round(s.x).astype(int)
        assert not (w @ x).any()
        return ({self.lab[i]: int(v) for i, v in zip(idx, x, strict=True)},
                10 - int(np.linalg.matrix_rank(w)))

    def vevs(self, on, sq, rng):
        """Tensors of the fields on (generic scale for the neutral ones)."""
        mo, out = self.model, {}
        for n, g in on:
            f, a = mo.fs[mo.name[n]], sq.get((n, g))
            if f.dim == 1:
                out[mo.name[n]] = np.array(a ** .5 if a else 1 + rng.random())
            elif f.dim == 3:
                out[mo.name[n]] = a ** .5 * np.eye(3)[g]
            elif f.rep[mo.w] == 8:
                out[mo.name[n]] = (1 + rng.random()) * np.diag([1., 1, -2])
            else:
                x = rng.normal(size=2)
                out[mo.name[n]] = np.diag([x[0], x[1], -x.sum()])
        return out


def terms_off(prog, vev, off, max_deg=6):
    """[(term, off slots, covered)] of degree <= max_deg with ``off`` fields outside vev."""
    mo, rng = prog.model, np.random.default_rng(1)
    for deg in range(3, max_deg + 1):
        for c in ex.allowed_multisets(mo.fs, deg):
            out = tuple(s for s, i in enumerate(c) if i not in vev)
            if len(out) != off:
                continue
            tw = [mo.fs[i] for i in c if mo.fs[i].tw == 1]
            covered = not tw or (len(tw) == 3 and sum(mo.fs[i].tw == 3 for i in c) == 1)
            if tw and covered:
                k = [prog.classes[int(f.name[1])][int(f.name.split("_")[1])] for f in tw]
                if not m.right_momentum_ok(tuple(sorted(x[0] for x in k)),
                                           tuple(sorted(x[1] for x in k)),
                                           m.net_steps([mo.fs[i].r for i in c]), deg - 3):
                    continue
            for t in ex.contractions(mo.fs, c):
                if ex.nonvanishing(mo.fs, t, rng):
                    yield t, out, covered


def couplings(prog, vev):
    """{(roles): {(names): (lowest degree, all covered?, tensor)}} with random coefficients."""
    mo = prog.model
    role = {n: r for r, ns in mo.kinds().items() for n in ns}
    rng, out = np.random.default_rng(5), {}
    for t, off, cov in terms_off(prog, vev, 3):
        names = [mo.fs[t.slots[s]].name for s in off]
        if all(mo.fs[t.slots[s]].dim == 1 for s in off):
            continue
        v = rng.normal() * ex.evaluate(t, [vev.get(i) for i in t.slots], off)
        if abs(v).max() < 1e-12:
            continue
        r = tuple(sorted(role.get(n, n) for n in names))
        d = out.setdefault(r, {})
        k = tuple(names)
        old = d.get(k)
        d[k] = (t.deg, cov, v) if old is None else (min(old[0], t.deg), old[1] and cov, old[2] + v)
    return out


def up_rank(prog, cpl, higgs):
    """Rank of Q_g u_i with the Higgs along ``higgs`` = {W field: amplitude}, per trifundamental."""
    mo, res = prog.model, {}
    cu = mo.kinds()["C_u"]
    for (a, b, c), (_, _, v) in cpl.get(("C_u", "T3", "W_u"), {}).items():
        names = dict(zip((x[:2] for x in (a, b, c)),
                         ((a, 0), (b, 1), (c, 2)), strict=True))
        t_ax = names["T3"][1]
        c_n, c_ax = names[f"X{mo.c}"]
        w_n, w_ax = names[f"X{mo.w}"]
        # tensor axes: letters of the slots in order; colour 0 with colour 0, weak 0 with weak 0
        ax, shp = {}, 0
        for s, n in enumerate((a, b, c)):
            ax[s] = shp
            shp += len(mo.fs[mo.name[n]].axes)
        for g in range(3):
            pos = [0] * shp
            pos[ax[t_ax] + mo.f] = g
            y = res.setdefault("T3", np.zeros((3, 3)))
            y[g, cu.index(c_n)] += higgs.get(w_n, 0) * v[tuple(pos)]
    return res


def analyse(key):
    prog = Program(key)
    mo = prog.model
    aw = [n for n in prog.cats["Aw"] if n.startswith("A0")]
    print("\n==", key, "components", len(prog.lab), "conditions", len(prog.conds), flush=True)
    on = prog.solve([aw], min_family=6)
    if not isinstance(on, list):
        print("  no solution:", on)
        return
    sq, nu1 = prog.exact(on)
    print("  on:", " ".join(f"{n}" + ("" if g is None else f":{g}") for n, g in on))
    print("  |vev|^2:", sorted(set(sq.values())), "extra U(1) (q.y included):", nu1, flush=True)
    vev = prog.vevs(on, sq, np.random.default_rng(2))
    cpl = couplings(prog, vev)
    for r in sorted(cpl):
        if any(x[0] in "CW" for x in r) or r == ("T3",) * 3:
            print("  ", r, "field triples", len(cpl[r]), "by lowest degree",
                  dict(Counter(d for d, _, _ in cpl[r].values())))
    for r in (("C_d", "C_d", "C_u"),):
        print("   u d d:", sorted((k, v[0]) for k, v in cpl.get(r, {}).items()))
    single, dirs = [(n, None) for n, g in on if g is None], {n: g for n, g in on if g is not None}
    kinds, first = mo.kinds(), {3: Counter(), 7: Counter()}
    for u in kinds["C_u"]:
        for pair in itertools.combinations(kinds["C_d"], 2):
            for start in first:
                first[start][av.first_degree(prog.neu, single, dirs, [
                    (mo.fs[mo.name[n]], ()) for n in (u, *pair)], 16, start)] += 1
    print("   u d d, degrees allowed by charge, point group and H-momentum:",
          dict(first[3]), "from degree 7 on:", dict(first[7]))
    wu = kinds["W_u"]
    rng = np.random.default_rng(7)
    for lab, h in [("each Higgs doublet alone", None), ("generic Higgs", {})]:
        hs = [{w: 1.} for w in wu] if h is None else [{w: rng.normal() for w in wu}]
        print("   up-quark Yukawa,", lab, [
            {k: np.linalg.matrix_rank(y) for k, y in up_rank(prog, cpl, x).items()} for x in hs])
    h, tq = np.zeros((mo.n, mo.n)), {}
    rng = np.random.default_rng(9)
    for t, off, _ in [x for o in (0, 1, 2) for x in terms_off(prog, vev, o)]:
        cf = rng.normal()
        pair = tuple(sorted(mo.fs[t.slots[s]].name for s in off))
        if "Tb" in pair and pair[0][0] == "T":
            tq.setdefault(pair, set()).add(t.deg)
        for p in range(t.deg):
            for q in range(p + 1, t.deg):
                if set(off) <= {p, q}:
                    i, j = t.slots[p], t.slots[q]
                    v = cf * ex.evaluate(t, [vev.get(x) for x in t.slots], (p, q))
                    v = v.reshape(mo.fs[i].dim, mo.fs[j].dim)
                    a, b = int(mo.off[i]), int(mo.off[j])
                    h[a:a + v.shape[0], b:b + v.shape[1]] += v
                    h[b:b + v.shape[1], a:a + v.shape[0]] += v.T
    print("   degrees of the trifundamental mass terms:", {k: min(v) for k, v in tq.items()})
    print("   masses to degree 6:", {
        b: (int((np.linalg.svd(h[np.ix_(r, c)], compute_uv=False) > 1e-9).sum()),
            min(len(r), len(c))) for b, (r, c) in mo.blocks().items()}, flush=True)


def main(all_shifts=False):
    for key in (m.load() if all_shifts else [ex.CANON]):
        analyse(key)


if __name__ == "__main__":
    main("--all-shifts" in sys.argv)
