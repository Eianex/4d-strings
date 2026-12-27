# ruff: noqa: E501, E741
"""Proton decay at the vacuum S1 of T3: which u d d and Q d L the three families have, how many vevs, how small they can be, and what the flat directions change (task t3-proton).

Families = light fields without the pairs that K joins (t3_proton_rules.families).  Lowest number of vevs: first routine t3_small_decays.fewest (highest weights and roots); second routine
t2_vacuum_couplings.Couplings.deg (weights found by walking the multiplet).  The number is over all fields of the classes, so it is a lower bound for the light combination.
Size: g times the vevs of the lowest term, coefficient of modulus one (only cubic coefficients are computed).  Rate: p -> meson + antilepton of arXiv:2111.01608, eq. for Gamma, |W| = 0.10 GeV^2.
Run: python FILE OUT.json
"""

import itertools
import json
import sys
import time
from collections import Counter
from math import pi
from pathlib import Path

import k_masses as km
import numpy as np
from scipy.optimize import linear_sum_assignment
from t2_vacuum import Model, hnf
from t2_vacuum_couplings import Couplings
from t3_proton_rules import families, rules
from t3_small_decays import fewest
from t3_vacuum_physics import Physics

LIMIT = {"p -> e+ pi0": 2.4e34, "p -> nu K+": 5.9e33}  # years: arXiv:2010.16098, 1408.1195
W0, MP, YEAR = 0.10, 0.938, 3.156e7 / 6.582e-25  # GeV^2, GeV, year in 1/GeV


def bound(m_susy, tau=5.9e33, meson=0.494):
    """Largest lambda' lambda'' from one squark exchange C = lambda' lambda'' / m^2 (no running)."""
    gamma = 1 / (tau * YEAR)
    c = (gamma * 32 * pi / MP) ** 0.5 / (1 - (meson / MP) ** 2) / W0
    return c * m_susy**2


class Low:
    """Lowest number of vevs of a product of classes of light fields."""

    def __init__(self, m, S):
        self.m, self.S, self.ph, self.co = m, S, Physics(m), Couplings(m, S, cap=40)
        self.h = hnf([m.v[i] for i in S] + m.R)
        self.vac = km.table_model(m, S)

    def members(self, kind):
        """{class of k_masses: fields (one weight each)} of a kind."""
        X = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "H": (0, 0, 1, 3), "e": (0, 0, 0, 6)}[kind]
        out = {}
        rs = [self.ph.ra, self.ph.rb, self.ph.rw]
        for i, l in enumerate(self.m.lab):
            if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == X:
                out.setdefault(self.vac.cl(km.project(self.m.v[i], l, *rs)), []).append(i)
        return out

    def vevs(self, op, f):
        s, v, p = self.ph.sub, self.m.v, self.ph
        parts = {"QuH": lambda q, u, x: (s(v[q], p.th), v[u], s(v[x], p.rw)), "QdL": lambda q, d, x: (s(v[q], p.th), v[d], s(v[x], p.rw)), "LLe": lambda a, b, e: (v[a], s(v[b], p.rw), v[e]),
                 "udd": lambda u, a, b: (v[u], s(v[a], p.rb), s(v[b], p.th)), "uude": lambda a, b, d, e: (v[a], s(v[b], p.rb), s(v[d], p.th), v[e])}[op](*f)  # fmt: skip
        a = fewest(self.m, self.S, [sum(z) for z in zip(*parts, strict=True)])
        g = self.co.deg(*f)
        b = None if g == 0 else g - len(f) if g > 0 else "undecided"
        assert b == "undecided" or (a is None) == (b is None) and (a is None or a <= b), (op, f, a, b)  # a: exact minimum; b: found by a bounded search, equal in all but a few
        self.differ = getattr(self, "differ", 0) + (b not in ("undecided", a))
        return a

    def table(self, op, kinds, fam):
        """{classes: fewest vevs} over the classes of the families where the operator is in the class of W."""
        mem = {k: self.members(k) for k in set(kinds)}
        out = {}
        for c in itertools.product(*[fam[k] for k in kinds]):
            if self.vac.add(*c) != self.vac.cw or tuple(sorted(c)) in out and op in ("LLe",):
                continue
            n = [x for f in itertools.product(*[mem[k][a] for k, a in zip(kinds, c, strict=True)]) if len(set(f)) == len(f) and (x := self.vevs(op, f)) is not None]
            if n:
                out[c] = min(n)
        return out

    def heavy(self):
        """{kind: {number of vevs: largest rank of the W masses with at most that many}} over all fields."""
        out, m = {}, self.m
        for name, x, y in (("f", (0, 0, 0, 3), (0, 0, 0, -3)), ("u", (0, 1, 0, -4), (1, 0, 0, 4)), ("d", (0, 1, 0, 2), (1, 0, 0, -2)), ("t", (1, 0, 0, 1), (0, 1, 0, -1)), ("e", (0, 0, 0, 6), (0, 0, 0, -6)), ("L", (0, 0, 1, -3), (0, 0, 1, 3)), ("D", (0, 0, 1, 0), (0, 0, 1, 0))):
            ii, jj = ([i for i, l in enumerate(m.lab) if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == z] for z in (x, y))
            a = np.full((len(ii), len(jj)), 99)
            for p, i in enumerate(ii):
                for q, j in enumerate(jj):
                    if i != j and (n := self.co.deg(i, j)) > 0:
                        a[p, q] = n - 2
            r, last = {}, 0
            for n in sorted(set(a.ravel().tolist()) - {99}):
                k = linear_sum_assignment(-(a <= n).astype(int))
                k = int((a[k] <= n).sum())
                if k > last:
                    r[n] = last = k
            out[name] = {"fields": a.shape, "rank by vevs": r}
        return out


def light(lo, vs, draws=20, seed=0):
    """Size of the couplings of the light combinations when every vev has size v: mass matrices and couplings with entries (random complex number of modulus one) * v^(fewest vevs); median over draws.
    Light = without mass from W; where a class also holds extra pairs, which combination is the family is decided by the K masses, not computed: random unitary matrix.  Products lambda'' lambda' with families outside and one d in the middle: a family (mass of the superpartners) or an extra d (mass of the K pairs."""
    m, fam, rng, co = lo.m, families(lo.vac), np.random.default_rng(seed), lo.co
    part = {"u": (1, 0, 0, 4), "d": (1, 0, 0, -2), "L": (0, 0, 1, 3), "e": (0, 0, 0, -6), "Q": (0, 1, 1, -1)}
    mem = {k: {c: f for c, f in lo.members(k).items()} for k in "QudLe"}
    anti = {k: [i for i, l in enumerate(m.lab) if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == x] for k, x in part.items()}
    mass = {(k, c): np.array([[co.deg(i, j) - 2 if co.deg(i, j) > 0 else 99 for j in anti[k]] for i in mem[k][c]]).reshape(len(mem[k][c]), len(anti[k])) for k in fam for c in fam[k]}
    hu = next(iter(lo.vac.light["H"]))
    mem["H"] = {hu: lo.members("H")[hu]}
    fams = {k: list(fam[k]) for k in fam} | {"H": [hu]}
    mass["H", hu] = np.array([[co.deg(i, j) - 2 if co.deg(i, j) > 0 else 99 for j in [i for i, l in enumerate(m.lab) if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == (0, 0, 1, -3)]] for i in mem["H"][hu]])
    tri = {}
    for op in ("QuH", "QdL", "udd"):
        for c in itertools.product(*[fams[k] for k in op]):
            if lo.vac.add(*c) != lo.vac.cw or op == "udd" and list(c[1:]) != sorted(c[1:]):
                continue
            t = np.full([len(mem[k][a]) for k, a in zip(op, c, strict=True)], 99)
            for x in itertools.product(*[range(n) for n in t.shape]):
                f = [mem[k][a][y] for k, a, y in zip(op, c, x, strict=True)]
                if len(set(f)) == 3 and (n := lo.vevs(op, f)) is not None:
                    t[x] = n
            tri[op, c] = t

    def size(n, v):
        return np.where(n < 99, np.exp(2j * np.pi * rng.random(n.shape)) * float(v) ** np.minimum(n, 60), 0)

    out = {"light fields per class": None}
    for v in vs:
        got = {k: [] for k in ("QuH", "QdL", "udd", "by a family", "by an extra d")}
        for _ in range(draws):
            ker, dims = {}, {}
            for k, a in mass.items():
                u, s, _ = np.linalg.svd(size(a, v))
                g = int((a.min(1, initial=99) < 99).sum() and _rank(a))
                w = np.linalg.qr(rng.normal(size=(a.shape[0] - g,) * 2) + 1j * rng.normal(size=(a.shape[0] - g,) * 2))[0]
                ker[k], dims[k] = u[:, g:].conj() @ w, a.shape[0] - g
            c3 = {}
            for (op, c), t in tri.items():
                x = size(t, v)
                if op == "udd" and c[1] == c[2]:
                    x = x - x.transpose(0, 2, 1)
                for ax, (k, a) in enumerate(zip(op, c, strict=True)):
                    x = np.moveaxis(np.tensordot(x, ker[k, a], (ax, 0)), -1, ax)
                c3[op, c] = x
            n = {(k, c): (1 if k == "H" else fam[k][c]) for k, c in ker}  # external states: the first n of each class
            top = {"QuH": 0.0, "QdL": 0.0, "udd": 0.0, "by a family": 0.0, "by an extra d": 0.0}
            for (o, c), x in c3.items():
                f = x[tuple(slice(n[k, a]) for k, a in zip(o, c, strict=True))]
                top[o] = max(top[o], float(np.abs(f).max(initial=0)))
                if o != "QdL":
                    continue
                for (o2, c2), y in c3.items():
                    for ax in (1, 2) if o2 == "udd" else ():
                        if c2[ax] == c[1]:
                            q = n["d", c[1]]
                            x0, y0 = x[: n["Q", c[0]], :, : n["L", c[2]]], np.moveaxis(y, ax, 2)[: n["u", c2[0]], : n["d", c2[3 - ax]]]
                            if c2[1] != c2[2] or q > 1:  # one family with itself is zero by antisymmetry
                                top["by a family"] = max(top["by a family"], float(np.abs(np.tensordot(x0[:, :q], y0[..., :q], (1, 2))).max(initial=0)))
                            top["by an extra d"] = max(top["by an extra d"], float(np.abs(np.tensordot(x0[:, q:], y0[..., q:], (1, 2))).max(initial=0)))
            for k, x in top.items():
                got[k].append(x)
        out["light fields per class"] = {f"{k}{i}": n for i, ((k, _), n) in enumerate(dims.items())}
        out[f"{v:g}"] = {k: float(np.median(x)) for k, x in got.items()}
    return out


def _rank(a):
    r, c = linear_sum_assignment(-(a < 99).astype(int))
    return int((a[r, c] < 99).sum())


def study(m, S, say=print):
    lo, t0 = Low(m, S), time.time()
    fam = families(lo.vac)
    names = {k: {c: f"{k}{n + 1}" for n, c in enumerate(sorted(fam[k]))} for k in fam}
    out = {"families": {names[k][c]: n for k in fam for c, n in fam[k].items()}, "rules": rules(lo.vac, True)}
    hs = {hu: lo.vac.cl([-a for a in hu]) for hu in lo.vac.light["H"]}
    for n, (hu, hd) in enumerate(hs.items()):
        y = {"H": Counter({hu: 1})} | {k: fam[k] for k in ("Q", "u", "d", "e")}
        out[f"up, Higgs {n}"] = {" ".join(names[k][c] for k, c in zip("Qu", x, strict=False)): v for x, v in lo.table("QuH", "QuH", y).items()}
        y["L"] = Counter({hd: 1})
        out[f"down, Higgs {n}"] = {" ".join(names[k][c] for k, c in zip("Qd", x, strict=False)): v for x, v in lo.table("QdL", "QdL", y).items()}
        mem = lo.members("L")
        le = {}
        for a, e in itertools.product(fam["L"], fam["e"]):
            if lo.vac.add(a, hd, e) == lo.vac.cw:
                q = [x for f in itertools.product(mem[a], mem[hd], lo.members("e")[e]) if f[0] != f[1] and (x := lo.vevs("LLe", f)) is not None]
                if q:
                    le[f"{names['L'][a]} {names['e'][e]}"] = min(q)
        out[f"lepton, Higgs {n}"] = le
    for op, kinds in (("QdL", "QdL"), ("LLe", "LLe"), ("udd", "udd"), ("uude", "uude")):
        out[op] = {" ".join(names[k][c] for k, c in zip(kinds, x, strict=True)): v for x, v in lo.table(op, kinds, fam).items()}
        say("  ", op, out[op], round(time.time() - t0), "s", flush=True)
    out["W masses"] = lo.heavy()
    say("  ", {k: v for k, v in out.items() if k != "rules"}, round(time.time() - t0), "s", flush=True)
    return out


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    v = json.loads((km.DATA / "t3_small_vacua.json").read_text())["S1"]
    S = sorted(map(int, v["point"]))
    z = np.array([abs(complex(float(a), float(b))) for a, b in (v["point"][str(i)] for i in S)])
    r = study(m, S)
    r["vevs"] = {"smallest": z.min(), "median": float(np.median(z)), "largest": z.max()}
    r["light combinations"] = light(Low(m, S), (0.3, 0.15, 0.08, 0.03, 0.01, 0.003, 0.001))
    r["bounds on lambda' lambda''"] = {f"{x:.0e} GeV": bound(x) for x in (1e3, 3e3, 1e5, 1e7, 1e10)}
    sizes = {v: x for v, x in r["light combinations"].items() if "QdL" in x}
    r["lifetime in years, family exchange, 3 TeV"] = {v: 5.9e33 * (bound(3e3) / max(x["by a family"], 1e-300)) ** 2 for v, x in sizes.items()}
    r["least mass of the extra d in GeV"] = {v: (x["by an extra d"] / bound(1.0)) ** 0.5 for v, x in sizes.items()}
    print(json.dumps({k: r[k] for k in list(r)[-5:]}, indent=1))
    Path(sys.argv[1]).write_text(json.dumps({k: v for k, v in r.items() if k != "rules"}, indent=1, default=str))
