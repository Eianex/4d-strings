# ruff: noqa: E501, E741
"""Sizes of the baryon and lepton number violating couplings along the flat direction of t3_proton_flat.py, with the actual vevs of every field (task t3-proton).

Every entry of a mass matrix or cubic coupling = (random number of modulus one) * largest product of vevs that completes it to a term of W (integer programme with weights -log |vev|; the count of
vevs is not used).  Light combinations = without mass from W; which of them is the family in a class with extra pairs is a random unitary matrix (K masses not computed).  Median of DRAWS draws.
Paths: 6: families outside, extra d or family d in the middle, times 1 / mass^2.  5: u d d(extra) and u e D(extra) give u u d e / M; Q d(extra) L and Q Q D the same for Q Q Q L.
Run: python FILE FLAT.json OUT.json
"""

import itertools
import json
import sys
from math import log
from pathlib import Path

import k_masses as km
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from t2_vacuum import Model
from t3_proton_dim5 import MSTRING
from t3_proton_rules import families
from t3_proton_s1 import Low, _rank, bound

DRAWS = 40
ANTI = {"u": (1, 0, 0, 4), "d": (1, 0, 0, -2), "L": (0, 0, 1, 3), "e": (0, 0, 0, -6), "Q": (0, 1, 1, -1), "D": (0, 1, 0, 2), "H": (0, 0, 1, -3)}


class Size:
    def __init__(self, m, S, z):
        self.m, self.S, self.lo = m, S, Low(m, S)
        self.w = np.array([-log(abs(z[i])) for i in S])
        self.a = np.c_[np.array([m.v[i] for i in S]).T, np.array(m.R).T].astype(float)
        self.memo = {}

    def __call__(self, op, *f):
        """Largest product of vevs that completes the product of fields f to a term of W, 0 if none."""
        if (op, f) not in self.memo:
            self.memo[op, f] = self.most(op, f)
        return self.memo[op, f]

    def most(self, op, f):
        s, v, p = self.lo.ph.sub, self.m.v, self.lo.ph
        if len(set(f)) < len(f) or self.lo.co.deg(*f) == 0:
            return 0.0
        parts = {
            "QuH": lambda q, u, x: (s(v[q], p.th), v[u], s(v[x], p.rw)), "QdL": lambda q, d, x: (s(v[q], p.th), v[d], s(v[x], p.rw)), "udd": lambda u, a, b: (v[u], s(v[a], p.rb), s(v[b], p.th)),
            "ueD": lambda u, e, d: (s(v[u], p.th), v[e], v[d]), "uu": lambda a, b: (s(v[a], p.th), v[b]), "LL": lambda a, b: (s(v[a], p.rw), v[b]), "ee": lambda a, b: (v[a], v[b])}[op](*f)  # fmt: skip
        b = np.array(self.m.W, float) - np.sum(np.array(parts, float), 0)
        n, r = len(self.S), len(self.m.R)
        x = milp(np.r_[self.w, np.zeros(r)], constraints=LinearConstraint(self.a, b, b), integrality=np.ones(n + r), bounds=Bounds(np.r_[np.zeros(n), np.full(r, -200)], np.r_[np.full(n, 60), np.full(r, 200)]), options={"time_limit": 20})
        assert x.x is not None, (op, f)
        return float(np.exp(-x.fun))


def run(m, S, z):
    g = Size(m, S, z)
    lo, v, rng = g.lo, g.lo.vac, np.random.default_rng(3)
    fam = families(v)
    at = lambda x: [i for i, l in enumerate(m.lab) if (int(l[0]), int(l[1]), int(l[2]), int(6 * l[3])) == x]  # noqa: E731
    ps = [lo.ph.ra, lo.ph.rb, lo.ph.rw]
    mem = {k: lo.members(k) for k in "QudLeH"} | {"D": {}}
    for i in at(ANTI["d"]):
        mem["D"].setdefault(v.cl(km.project(m.v[i], m.lab[i], *ps)), []).append(i)
    hu = next(iter(v.light["H"]))
    cl = {k: list(fam[k]) for k in "QuLe"} | {"d": list(v.light["d"]), "D": list(v.light["db"]), "H": [hu]}
    kind = {"u": "uu", "d": "uu", "D": "uu", "L": "LL", "H": "LL", "e": "ee", "Q": None}
    mass = {}
    for k in cl:
        for c in cl[k]:
            o = at(ANTI[k])
            mass[k, c] = np.array([[(g(kind[k], j, i) if k == "D" else g(kind[k], i, j)) for j in o] for i in mem[k][c]]).reshape(len(mem[k][c]), len(o))
    tri = {}
    for op in ("QuH", "QdL", "udd", "ueD"):
        for c in itertools.product(*[cl[k] for k in op]):
            if v.add(*c) == v.cw and not (op == "udd" and list(c[1:]) != sorted(c[1:])):
                t = np.array([g(op, *f) for f in itertools.product(*[mem[k][a] for k, a in zip(op, c, strict=True)])]).reshape([len(mem[k][a]) for k, a in zip(op, c, strict=True)])
                if t.max() > 0:
                    tri[op, c] = t
    got = {}
    for _ in range(DRAWS):
        ph = lambda t: t * np.exp(2j * np.pi * rng.random(t.shape))  # noqa: E731
        ker = {}
        for k, a in mass.items():
            u = np.linalg.svd(ph(a))[0][:, _rank(np.where(a > 0, 1, 99)) :].conj()
            n = u.shape[1]
            ker[k] = u @ np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
        c3 = {}
        for (op, c), t in tri.items():
            x = ph(t)
            if op == "udd" and c[1] == c[2]:
                x = x - x.transpose(0, 2, 1)
            for ax, (k, a) in enumerate(zip(op, c, strict=True)):
                x = np.moveaxis(np.tensordot(x, ker[k, a], (ax, 0)), -1, ax)
            c3[op, c] = x
        n = {(k, c): fam[k].get(c, 0) for k in "QudLe" for c in cl[k]} | {("H", hu): 1}
        r = dict.fromkeys(("top", "QdL", "udd", "ueD", "6: family d", "6: extra d", "5: udd x ueD"), 0.0)
        for (op, c), x in c3.items():
            f = x[tuple(slice(None) if k == "D" else slice(n[k, a]) for k, a in zip(op, c, strict=True))]
            k = {"QuH": "top"}.get(op, op)
            r[k] = max(r[k], float(np.abs(f).max(initial=0)))
        for (op, c), x in c3.items():
            if op != "udd":
                continue
            for ax in (1, 2):
                q = n["d", c[ax]]
                y = np.moveaxis(x, ax, 2)[: n["u", c[0]], : n["d", c[3 - ax]]]
                for (o2, c2), w in c3.items():
                    if o2 == "QdL" and c2[1] == c[ax]:
                        w = np.moveaxis(w[: n["Q", c2[0]], :, : n["L", c2[2]]], 1, 0)
                        if not (c[1] == c[2] and q == 1):
                            r["6: family d"] = max(r["6: family d"], float(np.abs(np.tensordot(y[..., :q], w[:q], 1)).max(initial=0)))
                        r["6: extra d"] = max(r["6: extra d"], float(np.abs(np.tensordot(y[..., q:], w[q:], 1)).max(initial=0)))
                    if o2 == "ueD" and v.cl([-a for a in c2[2]]) == c[ax] and y.shape[2] > q:
                        w = w[: n["u", c2[0]], : n["e", c2[1]]]
                        r["5: udd x ueD"] = max(r["5: udd x ueD"], float(np.abs(y[..., q:]).max(initial=0) * np.abs(w).max(initial=0)))
        for k, x in r.items():
            got.setdefault(k, []).append(x)
    out = {k: float(np.median(x)) for k, x in got.items()}
    for k, x in (("d", (0, 1, 0, 2)), ("f", (0, 0, 0, 3)), ("t", (1, 0, 0, 1))):  # smallest mass that W gives to an extra pair, in GeV
        y = tuple(-a for a in x) if k == "f" else (x[1], x[0], x[2], -x[3])
        a = np.array([[g("ee" if k == "f" else "uu", *((j, i) if k == "t" else (i, j))) for j in at(y)] for i in at(x)])
        n = _rank(np.where(a > 0, 1, 99))
        s = np.median([np.linalg.svd(a * np.exp(2j * np.pi * rng.random(a.shape)), compute_uv=False)[:n] for _ in range(DRAWS)], axis=0)
        out[f"lightest {k} pair of W in GeV"] = MSTRING * float(s[-1])
        out[f"{k} pairs of W in GeV"] = [float(f"{MSTRING * y:.1e}") for y in s]
    return out


if __name__ == "__main__":
    m, out = Model(km.DATA / "t3_vacuum_table.json.gz"), []
    five = bound(1.0) * 3e3 / (0.01 * 0.008 / (16 * np.pi**2))  # per GeV of M: higgsino loop, order of magnitude (t3_proton_dim5.py)
    for r in json.loads(Path(sys.argv[1]).read_text()):
        if r["alpha"] not in (1, 0.1, 1e-4) or r["size"] in (0.85, 0.6, 0.42, 0.3):
            continue
        z = {int(i): complex(*x) for i, x in r["z"].items()}
        x = run(m, sorted(z), z)
        x |= {"alpha": r["alpha"], "size": r["size"], "median vev": r["median"], "eps": r["eps"], "least M in GeV from 6": (x["6: extra d"] / bound(1.0)) ** 0.5, "least M in GeV from 5, partners 3 TeV": x["5: udd x ueD"] / five, "lifetime by family d, 3 TeV": 5.9e33 * (bound(3e3) / max(x["6: family d"], 1e-60)) ** 2}
        out.append(x)
        print({k: f"{y:.1e}" if isinstance(y, float) else y for k, y in x.items()}, flush=True)
        Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
