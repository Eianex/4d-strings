# ruff: noqa: E501, E741
"""Dimension five at S1: Q Q Q L and u u d e of the families, directly in W or through the mass of an extra d pair (task t3-proton).

Sizes with every vev equal to v and coefficients of modulus one, on the light combinations (mass matrices from W; the family inside a class with extra pairs is a random combination, as in t3_proton_s1.light).
Lowest number of vevs: Couplings.deg (one routine; the other operators of t3_proton_s1.py were checked with two).
Bound: kappa / M with one gaugino loop, amplitude = kappa / M * alpha / (4 pi) / m_susy (order of magnitude; no flavour factor, no running), against p -> nu K+ > 5.9e33 years (t3_proton_s1.bound).
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from math import pi
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_proton_rules import families
from t3_proton_s1 import Low, _rank, bound

HYP = {"u": (1, 0, 0, 4), "d": (1, 0, 0, -2), "L": (0, 0, 1, 3), "e": (0, 0, 0, -6), "Q": (0, 1, 1, -1), "D": (0, 1, 0, 2)}
MSTRING = 4.3e17


def run(m, S, vs, draws=10):
    lo = Low(m, S)
    co, v, fam, rng = lo.co, lo.vac, families(lo.vac), np.random.default_rng(3)
    at = lambda x: [i for i, l in enumerate(m.lab) if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == x]  # noqa: E731
    mem = {k: lo.members(k) for k in "QudLe"}
    mem["D"] = {}
    ps = [lo.ph.ra, lo.ph.rb, lo.ph.rw]
    for i in at(HYP["d"]):
        mem["D"].setdefault(v.cl(km.project(m.v[i], m.lab[i], *ps)), []).append(i)
    ext = {k: dict(v.light["d" if k == "d" else "db"]) for k in "dD"}
    cl = {k: list(fam[k]) for k in "QuLe"} | {"d": list(ext["d"]), "D": list(ext["D"])}
    mass = {(k, c): np.array([[max(co.deg(i, j) - 2, -1) for j in at(HYP[k])] for i in mem[k][c]]) for k in cl for c in cl[k]}
    mass = {k: np.where(a < 0, 99, a) for k, a in mass.items()}
    tri = {}
    for op in ("QdL", "QQD", "udd", "ueD", "QQQL", "uude"):
        for c in itertools.product(*[cl[k] for k in op]):
            if v.add(*c) != v.cw or any(op[i] == op[i + 1] and c[i] > c[i + 1] for i in range(len(op) - 1)):
                continue
            t = np.full([len(mem[k][a]) for k, a in zip(op, c, strict=True)], 99)
            for x in itertools.product(*[range(n) for n in t.shape]):
                g = co.deg(*[mem[k][a][y] for k, a, y in zip(op, c, x, strict=True)])
                if g > 0:
                    t[x] = g - len(op)
            if t.min() < 99:
                tri[op, c] = t
    low = {}
    for (op, _), t in tri.items():
        low[op] = min(low.get(op, 99), int(t.min()))
    print("fewest vevs over the fields of the classes", low, flush=True)
    out = {"fewest vevs over the fields of the classes": low}
    for w in vs:
        got = {}
        for _ in range(draws):
            size = lambda n, w=w: np.where(n < 99, np.exp(2j * np.pi * rng.random(n.shape)) * float(w) ** np.minimum(n, 60), 0)  # noqa: E731
            ker = {}
            for k, a in mass.items():
                u = np.linalg.svd(size(a))[0][:, _rank(a) :].conj()
                n = u.shape[1]
                ker[k] = u @ np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
            c3 = {}
            for (op, c), t in tri.items():
                x = size(t)
                for ax, (k, a) in enumerate(zip(op, c, strict=True)):
                    q = ker[k, a]
                    q = q[:, : fam[k][a]] if k in "QuLe" else q  # external states are families
                    if op == "uude" and k == "d":
                        q = q[:, : fam["d"].get(a, 0)]
                    x = np.moveaxis(np.tensordot(x, q, (ax, 0)), -1, ax)
                c3[op, c] = x
            r = {op: max((float(np.abs(x).max(initial=0)) for (o, _), x in c3.items() if o == op), default=0.0) for op in ("QQQL", "uude", "QdL", "QQD", "udd", "ueD")}
            r["QdL x QQD"] = max((float(np.abs(x).max(initial=0) * np.abs(y).max(initial=0)) for (o, c), x in c3.items() for (p, d), y in c3.items() if o == "QdL" and p == "QQD" and v.cl([-a for a in d[2]]) == c[1]), default=0.0)
            r["udd x ueD"] = max((float(np.abs(x).max(initial=0) * np.abs(y).max(initial=0)) for (o, c), x in c3.items() for (p, d), y in c3.items() if o == "udd" and p == "ueD" and v.cl([-a for a in d[2]]) in c[1:]), default=0.0)
            for k, x in r.items():
                got.setdefault(k, []).append(x)
        out[f"{w:g}"] = {k: float(np.median(x)) for k, x in got.items()}
        print(w, {k: f"{x:.0e}" for k, x in out[f"{w:g}"].items()}, flush=True)
    return out


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    d = json.loads((km.DATA / "t3_small_vacua.json").read_text())
    out = {k: run(m, sorted(map(int, d[k]["point"])), (0.15, 0.08, 0.03, 0.01, 0.003, 0.001, 0.0003)) for k in ("S1",)}
    out["bound on kappa / M in 1/GeV, partners 3 TeV and 100 TeV"] = [bound(1.0) * x / (0.034 / (4 * pi)) for x in (3e3, 1e5)]
    out["bound on kappa at the string scale and at 1e15 GeV, partners 3 TeV"] = [bound(1.0) * 3e3 / (0.034 / (4 * pi)) * x for x in (MSTRING, 1e15)]
    # u u d e has only right-handed fields: higgsino loop, y_t y_tau |V_td| / (16 pi^2) with y_tau = 0.01 (small tan beta), V_td = 0.008
    out["bound on kappa of u u d e at the string scale and at 1e15 GeV, partners 3 TeV"] = [bound(1.0) * 3e3 / (0.01 * 0.008 / (16 * pi**2)) * x for x in (MSTRING, 1e15)]
    print({k: x for k, x in out.items() if "bound" in k})
    Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
