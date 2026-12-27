"""Contents 36, 47, 56 of a2cubed: can two condensates fix the coupling? (a2cubed-dilaton)

Output of a2cubed_dilaton_hidden.py: only these three admit two condensates. In 36 and 56 all of
them have the same exponent. Content 47 has three SU(2)_1 that can be gapped; two of them broken to
their diagonal (level 2) against the third (level 1) is the only pair with different exponents.
forces  x = 1/alpha_st for which one loop fits within 0.5 (one free mass per type, one for the
        superpartners), levels A, B, C of a2cubed_forces.py and a scan of the least triplet mass.
alone   d ln V / dz of one exponent, z = 2 a Re S: sign (sympy), numbers in passing.
race    supersymmetric point of w_1 + w_2 at x: two methods; m_3/2 per unit of prefactor.
flat    vevs neutral under SM x SU(2)_1 x diagonal: does a Cartan D-flat point with the
        Fayet-Iliopoulos term exist? Which vevs can be on?
pairs   the same existence question for pairs of whole factors in 36, 47, 56.
orders  least number of vevs of every doublet mass: charges, sectors, and H-momentum mod 3 in each
        plane (mixed-integer program); cheapest complete mass. Allowed is not nonzero.
Run: PYTHONPATH=<dir of a2cubed_check_*.py, a2cubed_forces.py, a2cubed_hit.py ...>;src;
     agents/opus-5.5-high/scripts python FILE DEFINITIONS.json CHECK.jsonl OUT.json
"""

import json
import math
import sys
from ast import literal_eval

import a2cubed_check_export as ex
import a2cubed_check_models as cm
import a2cubed_dilaton_hidden as hd
import a2cubed_forces as af
import e6_dot_three_forces as f3
import networkx as nx
import numpy as np
import sympy as sy
from scipy.optimize import Bounds, LinearConstraint, brentq, linprog, milp

PI, MP = math.pi, 2.435e18
C0 = 2 * 2.5 * .216**3 * 2**1.5          # as in z3xz6_dilaton_scale.py


def forces(check):
    out = {}
    for line in open(check, encoding="utf8"):
        x = json.loads(line)
        if x["row"] not in (28, 36, 47, 56):
            continue
        m = next(r for r in x["models"] if r.get(hd.DIFF) == 0)
        cont = {literal_eval(k): v for k, v in m["content"].items()}
        rec, done = {}, set()
        for t, n in cont.items():
            bar = (t[1], t[0], t[2], -t[3])
            if not any(t) or t in done:
                continue
            done |= {t, bar}
            if bar == t:
                rec[str(t)] = [n, 0]
                continue
            nb = cont.get(bar, 0)
            key = (0, 0, 1, -3) if (0, 0, 1, 3) in (t, bar) else (t if n >= nb else bar)
            rec[str(key)] = [max(n, nb), min(n, nb)]
        name = f"content {x['row']}"
        f3.CASES[name] = af.case({"multiplets (l1, l2, 2T, 6Y): [left, conjugate]": rec})
        xs, res = np.arange(1, 20, .05), {}
        for lev in "ABC":
            v = f3.scan(name, lev, xs=xs, one_susy=True)[1]
            ok = xs[v <= .5]
            res[lev] = {"x within 0.5": [round(float(ok.min()), 2), round(float(ok.max()), 2)]
                        if len(ok) else None, "least miss": round(max(float(v.min()), 0), 3)}
        # largest common floor of the coloured pairs that still fits within 0.5
        top = {}
        for x0 in (5, 6, 7, 8, 9, 10, 11, 12):
            names, g, lo, hi, r = f3.setup(name, float(x0), "B", one_susy=True)
            col = [i for i, s in enumerate(names) if f3.CASES[name][1].get(s, (0, 0, ""))[2] == "c"]
            best = None
            for lg in np.arange(3.4, 17.7, .1):
                h = hi.copy()
                h[col] = np.maximum(math.log(f3.ms(x0) / 10**lg) / 2 / PI, 0)
                if f3.lp(g, lo, h, r)[0] <= .5:
                    best = round(float(lg), 1)
            top[x0] = best
        res["log10 of the highest floor (GeV) of all coloured pairs, by x"] = top
        out[name] = res
        print(name, res, flush=True)
    return out


def alone():
    z, u = sy.symbols("z u", positive=True)                     # u = 1 + r >= 1
    d = sy.diff(-z - sy.log(z) + sy.log(u * (z + 1)**2 - 3), z)
    n, _ = sy.fraction(sy.together(d))
    at1 = sy.factor(sy.expand(n.subs(u, 1)))
    du = sy.factor(sy.diff(2 * u * (z + 1) / (u * (z + 1)**2 - 3), u))
    print("numerator at r = 0:", at1, "| d/du:", du)
    assert sy.expand(at1 + (z + 1) * (z**2 - 2)) == 0 or sy.solve(at1, z) == [sy.sqrt(2)]
    return {"d ln V/dz at r = 0, numerator": str(at1), "derivative in 1 + r": str(du)}


def race():
    out = []
    a = np.array([4 * PI**2, 8 * PI**2])
    for x in (1, 2, 3, 4, 5, 6, 8, 10, 12):
        s = x / 4 / PI
        # w = c1 e^(-a1 S) - c2 e^(-a2 S), D_S W = 0 at s
        ratio = (1 + 2 * s * a[1]) / (1 + 2 * s * a[0]) * math.exp(-PI * x)      # P_1 / P_2
        c = np.array([ratio, -1.])
        z = PI * x                                                   # method 1: root; method 2: V

        def v(u, c=c, s=s, z=z, ratio=ratio):
            k = np.exp(-a * (u - s) - np.array([0, z])) * np.array([c[0] / ratio, -1 / ratio])
            w, d = k.sum(), (-a * k).sum()
            return float((abs(2 * u.real * d - w)**2 - 3 * abs(w)**2) / 2 / u.real)

        h, v0 = .002, v(complex(s))
        ring = [v(s + h * complex(math.cos(t), math.sin(t))) for t in np.linspace(0, 2 * PI, 24)]
        root = brentq(lambda u, z=z, s=s, ratio=ratio: (1 + 2 * u * a[0]) * math.exp(
            -a[0] * (u - s)) - (1 + 2 * u * a[1]) * math.exp(-a[1] * (u - s) - z) / ratio,
            s - .02, s + .05)
        w = C0 * math.exp(-2 * PI * x) * ((1 + 2 * s * a[1]) / (1 + 2 * s * a[0]) - 1)
        k = w / math.sqrt(2 * s) * MP
        out.append({"x": x, "P_1/P_2": float(ratio), "m_3/2 / P_2 (GeV)": float(k),
                    "P_2 for m_3/2 = 1 TeV": float(1e3 / k),
                    "D_S W = 0, x": round(4 * PI * root, 6), "V < 0 there": v0 < 0,
                    "V larger on a circle around it": min(ring) > v0})
        print(out[-1], flush=True)
    return out


class M47:
    def __init__(self, defs):
        _, _, mod, fr = next(iter(cm.models(defs, 47, (0,), (0,), (0,))))
        sp = cm.Spectrum(mod)
        self.lat = lat = sp.lat
        fields, self.s, _ = ex.fields(sp, fr)
        a, b, w, f = fr
        y = f - (4 * a + 2 * b) / 3 - w
        roots = np.array([q for q in sp.gauge if any(q)])
        dot = np.abs(np.stack([lat.ip(roots / cm.U, v) for v in (a, b, w, y)])).max(0)
        self.S = [c[0].astype(int) for _, c in hd.simple_system(lat, roots[dot < 1e-6])]
        co = [(np.array(c), x) for x in fields for c in x["components"]]
        self.q = np.array([c for c, _ in co], float)
        self.id = [x["id"] for _, x in co]
        self.sm = np.array([[*x["rep"][:3], x["6Y"]] for _, x in co])
        self.sec = np.array([x["sector"] for _, x in co])
        self.r = np.array([x["6 r_B"] for _, x in co])
        self.lab = np.hstack([hd.labels(lat, self.q, v[None]) for v in self.S])
        self.I = np.round(6 * lat.I)
        x = self.co(self.q)
        self.g = np.gcd.reduce(np.round(x).astype(int), axis=0)
        self.t = x.sum(0) / self.g

    def co(self, q):
        return q @ self.lat.gram @ self.I.T

    def off(self, q, ks):
        """2 q without colour, weak and the Cartan parts ks, in integers."""
        a = self.s[:3].astype(float)
        q = q - np.linalg.solve(self.lat.ip(a, a), self.lat.ip(a, q)) @ a
        for k in ks:
            u = self.S[k].astype(float)
            q = q - self.lat.ip(q, u) / self.lat.ip(u, u) * u
        z = 2 * self.co(q) / self.g
        assert np.abs(z - np.round(z)).max() < 1e-6
        return np.round(z)

    def flat(self, c, x, y):
        sing = (self.sm == 0).all(1) & (np.abs(self.q).max(1) > 0) & (self.lab[:, c] == 0)
        keep = sing & (self.lab[:, [x, y]] == 0).all(1)
        bi = sing & (self.lab[:, x] == 1) & (self.lab[:, y] == 1)
        ids = np.r_[np.flatnonzero(keep), np.flatnonzero(bi)]
        cols = np.array([self.off(self.q[i], (c, x, y)) for i in ids])
        kw = {"A_eq": cols.T, "b_eq": -self.t, "bounds": (0, None), "method": "highs"}
        ok = linprog(np.ones(len(ids)), **kw)
        on = []
        for i in range(len(ids)):
            z = linprog(-np.eye(len(ids))[i], **kw)
            on.append(z.status == 3 or (z.status == 0 and z.x[i] > 1e-7))
        on = np.array(on)
        return ids[on], cols[on], {
            "Cartan D-flat": ok.status == 0, "vev components": len(ids), "can be on": int(on.sum()),
            "bifundamental can be on": bool(on[len(ids) - bi.sum():].any()),
            "least sum |v|^2 alpha'": 2 * ok.fun / 48 / PI**2}

    def least(self, ids, cols, target, sec, r):
        n, d = cols.shape
        a, rhs = np.zeros((d + 5, n + 5)), np.zeros(d + 5)
        a[:d, :n], rhs[:d] = cols.T, -target
        for j, (v, t, m) in enumerate((
                (self.sec[ids, 0], sec[0], 6), (self.sec[ids, 1], sec[1], 3),
                *((self.r[ids, k], 6 + r[k], 18) for k in (1, 2, 3)))):
            a[d + j, :n], a[d + j, n + j], rhs[d + j] = v, -m, -t
        z = milp(np.r_[np.ones(n), np.zeros(5)], constraints=LinearConstraint(a, rhs, rhs),
                 integrality=np.ones(n + 5), options={"time_limit": 20},
                 bounds=Bounds(np.r_[np.zeros(n), -np.full(5, 99)],
                               np.r_[np.full(n, 12), np.full(5, 99)]))
        return round(z.fun) if z.status == 0 else None

    def masses(self, ids, cols, act, cart):
        """act: roots whose doublets need a mass; cart: Cartan parts to drop."""
        row, seen = [], set()
        for p in range(len(self.q)):
            n = sum(abs(self.lab[p, k]) == 1 for k in act)
            rest = tuple(self.lab[p, k] for k in range(4) if k not in cart)
            if n == 1 and (self.id[p], rest) not in seen:
                seen.add((self.id[p], rest))
                row.append(p)
        gr = nx.Graph()
        gr.add_nodes_from(range(len(row)))
        for i, p in enumerate(row):
            for j, q in enumerate(row[:i]):
                u, v = self.sm[p], self.sm[q]
                same = [sum(abs(self.lab[e, k]) for k in cart) for e in (p, q)]
                if (*u[:3], u[3]) != (v[1], v[0], v[2], -v[3]) or same[0] != same[1]:
                    continue
                k = self.least(ids, cols, self.off(self.q[p], cart) + self.off(self.q[q], cart),
                               self.sec[p] + self.sec[q], self.r[p] + self.r[q])
                if k is not None:
                    gr.add_edge(i, j, weight=k)
        out = []
        for i, j in nx.min_weight_matching(gr):
            p = row[i]
            d = (int(self.sm[p, 2]) + 1) * (3 if self.sm[p, :2].any() else 1)
            d *= 2 if sum(abs(self.lab[p, k]) for k in cart) == 2 else 1
            out.append([self.id[p], self.id[row[j]], [int(v) for v in self.sm[p]], d,
                        gr.edges[i, j]["weight"]])
        return {"complete": 2 * len(out) == len(row), "pairs (T)": sum(e[3] for e in out),
                "order of prod m": sum(e[3] * e[4] for e in out),
                "pairs [id, id, SM, copies, vevs]": out}


def pairs(defs):
    """Cartan D-flat points with vevs neutral under SM x H, for pairs H of whole factors, and in
    content 56 also for the SU(2) x SU(2) of the two SU(3)."""
    out = {}
    for row, o, t in ((36, 0, 2), (47, 0, 0), (56, 0, 2)):
        _, _, mod, fr = next(iter(cm.models(defs, row, (o,), (t,), (0,))))
        sp = cm.Spectrum(mod)
        lat = sp.lat
        a, b, w, f = fr
        v = np.array([a, b, w, f - (4 * a + 2 * b) / 3 - w])
        roots = np.array([q for q in sp.gauge if any(q)])
        zero = np.abs(np.stack([lat.ip(roots / cm.U, u) for u in v])).max(0) < 1e-6
        comp = [s for _, s in hd.simple_system(lat, roots[zero])]
        q = np.array(list(sp.chiral), float)
        sing = np.abs(np.stack([lat.ip(q / cm.U, u) for u in v])).max(0) < 1e-6
        x = q @ np.linalg.cholesky(lat.gram) / cm.U
        tr = np.array(list(sp.chiral.values())) @ x
        cases = {f"factors {i}, {j}": [*comp[i], *comp[j]]
                 for j in range(len(comp)) for i in range(j)}
        if row == 56:
            cases["SU(2) x SU(2) of factors 1, 2"] = [comp[1][0], comp[2][0]]
            cases["SU(3) x SU(2) of factors 1, 2"] = [*comp[1], comp[2][0]]
            cases["SU(2) x SU(3) of factors 1, 2"] = [comp[1][0], *comp[2]]
        for name, k in cases.items():
            ok = sing & (np.abs(hd.labels(lat, q, np.array(k))).max(1) == 0)
            r = linprog(np.ones(ok.sum()), A_eq=x[ok].T, b_eq=-tr, bounds=(0, None))
            out[f"content {row}, {name}"] = r.status == 0
    print(out, flush=True)
    return out


def content47(defs):
    m, res = M47(defs), {}
    for c, x, y in ((3, 0, 2), (2, 0, 3), (0, 2, 3)):
        ids, cols, fl = m.flat(c, x, y)
        res[f"level 1: {c}; diagonal of {x}, {y}"] = o = {
            **fl, "level 1": m.masses(ids, cols, (c,), (c, x, y)),
            "diagonal": m.masses(ids, cols, (x, y), (c, x, y))}
        print(c, x, y, json.dumps(o), flush=True)
    return res


def main(defs, check, out):
    res = {"one exponent": alone(), "race of content 47": race(), "forces": forces(check),
           "pairs kept, Cartan D-flat": pairs(defs),
           "content 47": content47(defs)}
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(res, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
