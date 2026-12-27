# ruff: noqa: E501
r"""Everything at one zero of F = D = 0 with ALL class-0 fields on (task m16): masses of every pair, Yukawas, forces, proton decay through the heavy d pairs.  Same degree for F and for the masses.

Coefficients: cubic sizes exact (y / g sqrt 2, m13_zero.py), phases and all higher terms drawn, one number per hidden invariant, growth 2.5 per degree.  ORDERS OF MAGNITUDE.
Terms are compiled once, so masses are functions of the vevs.  Units: string scale 5.27e17 GeV sqrt(4 pi / x), x the common 1/alpha.  A common factor sqrt(2) g of W (about 2) is left out of the masses; it drops out of the proton amplitude.
Used by m16_fit.py; run alone:  M13_SIZES=KEY python FILE LABELS.pkl POINT.json OUT.json VEVS_IN_MASSES VEVS_IN_COUPLINGS
"""

import itertools
import json
import os
import sys
from collections import defaultdict

import a2cubed_rank_tests as rt
import m1_m4_physics as ph
import m13_zero
import numpy as np
from generic_count_lib import inside
from relations3_point import TY
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

HBAR, YEAR = 6.582e-25, 3.156e7
B = {k: np.array(rt.db(t), float).reshape(-1) / 2 / np.pi for k, t in TY.items()}
LIMIT = {"p to e pi0": 2.4e34, "p to nu K": 5.9e33}


def product(m, on, logs, f, most):
    """Exponents of the largest product of the vevs ON that fills W with the fields F (m13_point.largest, exponents kept)."""
    mod, n = np.array(m.mod), len(on)
    k = np.flatnonzero(mod > 0)
    a = np.zeros((len(mod) + 3, n + len(k)))
    a[: len(mod), :n] = np.array(m.x[on]).T
    a[k, n + np.arange(len(k))] = mod[k]
    a[len(mod) :, :n] = m.c.r[on].T
    r, top = (m.t - m.x[list(f)].sum(0)).astype(float), -6 - m.c.r[list(f)].sum(0)
    s = milp(np.r_[-(logs + np.log(2.5)), np.zeros(len(k))], constraints=LinearConstraint(a, np.r_[r, np.full(3, -np.inf)], np.r_[r, top]), integrality=np.ones(n + len(k)),
             bounds=Bounds(np.r_[np.zeros(n), np.full(len(k), -1e4)], np.r_[np.full(n, most), np.full(len(k), 1e4)]), options={"time_limit": 20})
    return None if s.x is None else np.round(s.x[:n])


class Array:
    """A tensor of couplings as a function of the logarithms of the vevs."""

    def __init__(self, shape):
        self.shape, self.i, self.c, self.e = shape, [], [], []

    def close(self, n):
        self.i, self.c = np.array(self.i, int), np.array(self.c, complex)
        self.e = np.array(self.e, float).reshape(-1, n)
        return self

    def __call__(self, z):
        w = self.c * np.exp(self.e @ z)
        k = int(np.prod(self.shape))
        return (np.bincount(self.i, w.real, k) + 1j * np.bincount(self.i, w.imag, k)).reshape(self.shape)

    def least(self):
        """Least number of vevs of each entry (99: none)."""
        out = np.full(int(np.prod(self.shape)), 99)
        np.minimum.at(out, self.i, self.e.sum(1).astype(int))
        return out.reshape(self.shape)


class Matter:
    def __init__(self, zero, nm, ny, seed=100):
        self.p, self.t, self.m, self.c, self.n = zero, zero.t, zero.ct.m, zero.t.c, zero.t.n
        self.ph = ph.Physics(None, None, None, seed, False, zero)
        self.nm, self.ny, self.sizes = nm, ny, {}
        m, b = self.m, self.m.lattice(self.t.on)
        self.b, self.st = b, defaultdict(list)
        for j, k in enumerate(m.type):
            self.st[k].append(j)
        w = self.w = lambda *f: inside(b, m.t - sum(m.x[j] for j in f))
        cl = self.cl = {k: list(dict.fromkeys(tuple(j for j in v if inside(b, m.x[j] - m.x[i])) for i in v)) for k, v in self.st.items() if k != "1"}
        found = [(q, u, d, ll, e, hu, hd) for q in cl["Q"] for u in cl["u"] for hu in cl["H"] if w(q[0], u[0], hu[0]) for hd in cl["L"] if inside(b, m.x[hu[0]] + m.x[hd[0]]) for d in cl["d"] if w(q[0], d[0], hd[0])
                 for ll in cl["L"] if inside(b, m.t - 2 * m.x[ll[0]] - 2 * m.x[hu[0]]) for e in cl["e"] if w(ll[0], e[0], hd[0]) if min(map(len, (q, u, d, ll, e))) >= 3]
        assert len(found) == 1
        self.g = dict(zip(("Q", "u", "d", "L", "e", "Hu", "Hd"), found[0], strict=True))
        eat = [tuple(z) for z in self.c.d["eat type"]]
        self.mass = {}                                                       # kind -> [(first fields, partners, matrix, eaten)]
        for name, a, x in (("Q", "Qb", "Q"), ("u", "ub", "u"), ("d", "db", "d"), ("e", "eb", "e"), ("L", "H", "L"), ("W", "T0,0,2,0", "T0,0,2,0"), ("8", "T1,1,0,0", "T1,1,0,0")):
            if a in self.st and x in self.st:
                got = [(f, k) for f in cl[a] for k in cl[x] if w(f[0], k[0])]
                self.mass[name] = [(f, k, self.build((f, k), nm, 1 if a != x else 2)) for f, k in got]
        self.eaten = {k: sum(z == TY[k] for z in eat) for k in self.mass}
        g = self.g
        self.yuk = {"up": self.build((g["Q"], g["u"], g["Hu"]), ny), "down": self.build((g["Q"], g["d"], g["Hd"]), ny), "lepton": self.build((g["L"], g["e"], g["Hd"]), ny)}
        self.dangerous = {}
        self.tensors = [((g["Q"], g["u"], g["Hu"]), self.yuk["up"]), ((g["Q"], g["d"], g["Hd"]), self.yuk["down"]), ((g["L"], g["e"], g["Hd"]), self.yuk["lepton"])]
        for name, a, x, p1, p2 in (("c = 0", "d", "db", ("Q", "L"), ("u", "d")), ("c = 2", "db", "d", ("Q", "Q"), ("u", "e"))):
            z = next((f for f in cl.get(a, []) if w(f[0], g[p1[0]][0], g[p1[1]][0])), None)
            if z:
                k = next(f for f in cl[x] if w(z[0], f[0]))
                self.dangerous[name] = z, k, self.build((z, g[p1[0]], g[p1[1]]), ny), self.build((z, g[p2[0]], g[p2[1]]), ny), p1, p2
                self.tensors += [((z, g[p1[0]], g[p1[1]]), self.dangerous[name][2]), ((z, g[p2[0]], g[p2[1]]), self.dangerous[name][3])]

    def size(self, f):
        k = tuple(sorted(f))
        if k not in self.sizes:
            self.sizes[k] = m13_zero.strength([self.c.comp[j] for j in k]) / 2**0.5
        return self.sizes[k]

    def build(self, blocks, most, factor=1):
        out, memo = Array(tuple(map(len, blocks))), {}
        for i, f in enumerate(itertools.product(*blocks)):
            for k in range(most + 1):
                if len(f) + k < 3:
                    continue
                for r in self.t.rows(f, k):
                    full = [*f, *(self.t.on[q] for q in r)]
                    v = self.ph.coef(full, len(f))
                    if len(full) == 3 and abs(v) > 1e-12 and os.environ.get("M13_SIZES"):
                        v = v / abs(v) * self.size(full)
                    if abs(v) > 1e-12:
                        out.i.append(i)
                        out.c.append(factor * v)
                        out.e.append(np.bincount(r.astype(int), minlength=self.n))
        del memo
        return out.close(self.n)

    def late(self, z, most=60):
        """Entries of the mass matrices without any term up to NM vevs in blocks that would be short of rank: their largest single product at the point z, of any degree (coefficient 2.5^(degree - 3))."""
        rep, memo = {}, {}

        def add(a, i, f):
            key = tuple(sorted((*self.m.x[j].tolist(), *self.c.r[j].tolist()) for j in f))
            if key not in memo:
                memo[key] = product(self.m, self.t.on, z.real, f, most)
            e = memo[key]
            if e is not None:
                a.i, a.c, a.e = np.r_[a.i, i], np.r_[a.c, 2.5 ** (e.sum() + len(f) - 3.0) * np.exp(2j * np.pi * np.random.default_rng([7, *f]).random())], np.vstack([a.e, e])
                return int(e.sum())
            return None

        for blocks, a in self.tensors:                                       # couplings: every entry without a term
            le = a.least().ravel()
            for i, f in enumerate(itertools.product(*blocks)):
                if le[i] == 99:
                    add(a, i, f)
        for k, bl in self.mass.items():
            for f, g, a in bl:
                le = a.least()
                r = maximum_bipartite_matching(csr_matrix((le < 99).astype(int)))
                if (r >= 0).sum() == min(le.shape):
                    continue
                for i, j in np.argwhere(le == 99):
                    if (d := add(a, i * len(g) + j, (f[i], g[j]))) is not None:
                        rep[f"{k} {self.c.name[f[i]]} {self.c.name[g[j]]}"] = d
        return rep

    def values(self, z):
        """{kind: masses of the pairs from W, largest first, eaten pairs off}."""
        out = {}
        for k, bl in self.mass.items():
            s = []
            for _, _, a in bl:
                v = np.linalg.svd(a(z), compute_uv=False)
                s += v.tolist()
            if k in ("W", "8"):                                              # real kinds: two classes give each pair twice
                s = [x for (f, g, a) in bl for x in np.linalg.svd(a(z), compute_uv=False)]
            s = sorted(s, reverse=True)
            out[k] = s[: len(s) - self.eaten.get(k, 0)] if self.eaten.get(k) else s
        return out

    def light(self, kind, z):
        """Orthonormal light states in the light class of a kind (columns), as fields; bar = the conjugate name for the mass block."""
        name = {"Hu": "L", "Hd": "L"}.get(kind, kind)
        g = self.g[kind]
        for f, k, a in self.mass.get(name, []):
            if kind == "Hu" and f == g or kind != "Hu" and k == g:
                m = a(z) if kind == "Hu" else a(z).T                          # rows: fields of G
                u, s, _ = np.linalg.svd(m)
                return u[:, len(s) :].conj() if len(g) > m.shape[1] else u[:, :0].conj()
        return np.eye(len(g))

    def flavour(self, z):
        n = {k: self.light(k, z) for k in self.g}
        hu, hd = n["Hu"][:, 0], n["Hd"][:, 0]
        yu = np.einsum("ijk,ia,jb,k->ab", self.yuk["up"](z), n["Q"], n["u"], hu)
        yd = np.einsum("ijk,ia,jb,k->ab", self.yuk["down"](z), n["Q"], n["d"], hd)
        ye = np.einsum("ijk,ia,jb,k->ab", self.yuk["lepton"](z), n["L"], n["e"], hd)
        return n, yu, yd, ye

    def proton(self, z, x):
        """Amplitudes (string units) and lives, with quark masses fixing the first families."""
        n, yu, yd, ye = self.flavour(z)
        vu, _, wu = np.linalg.svd(yu)
        vd, _, wd = np.linalg.svd(yd)
        vl, _, wl = np.linalg.svd(ye)
        f = {"Qu": n["Q"] @ vu.conj(), "Qd": n["Q"] @ vd.conj(), "u": n["u"] @ wu.conj().T, "d": n["d"] @ wd.conj().T, "L": n["L"] @ vl.conj(), "e": n["e"] @ wl.conj().T[:, :3]}
        out, big = {}, 5.27e17 * np.sqrt(4 * np.pi / x)
        for name, (df, dk, l1, l2, p1, _) in self.dangerous.items():
            kind = "d"
            a = next(a for q, k, a in self.mass[kind] if (k == df and q == dk) or (q == df and k == dk))
            m = a(z)
            m = m.T if len(m) != len(df) or next(q for q, k, y in self.mass[kind] if y is a) != df else m
            g = np.linalg.inv(m @ m.conj().T)
            t1, t2, o = l1(z), l2(z), 2
            amp = lambda u, v: abs(u @ g @ v.conj())  # noqa: E731, B023
            if p1 == ("Q", "L"):
                nu, el, w = np.einsum("dij,ia,jb->dab", t1, f["Qd"], f["L"]), np.einsum("dij,ia,jb->dab", t1, f["Qu"], f["L"]), np.einsum("dij,ia,jb->dab", t2, f["u"], f["d"])
                am = {"p to e pi0": amp(el[:, o, o], w[:, o, o]), "p to nu K": max(np.linalg.norm([amp(nu[:, o, k], w[:, o, 1]) for k in range(3)]), np.linalg.norm([amp(nu[:, 1, k], w[:, o, o]) for k in range(3)]))}
            else:
                t1 = (t1 + t1.transpose(0, 2, 1)) / 2
                am = {"p to e pi0": amp(np.einsum("dij,ia,jb->dab", t1, f["Qu"], f["Qd"])[:, o, o], np.einsum("dij,ia,jb->dab", t2, f["u"], f["e"])[:, o, o])}
            out[name] = {"masses": [float(f"{v:.2g}") for v in np.linalg.svd(m, compute_uv=False)], "amplitude": am, "life": {k: HBAR / (0.938 / 32 / np.pi * (0.1 * max(v, 1e-60) / big**2) ** 2) / YEAR for k, v in am.items()}, "years": {k: float(f"{HBAR / (0.938 / 32 / np.pi * (0.1 * max(v, 1e-60) / big**2) ** 2) / YEAR:.1e}") for k, v in am.items()}}
        return out, big

    def forces(self, ms, m_s, xs=None):
        """Least largest error of 1/alpha, x and the vector; X pair Q and superpartners at M_S."""
        best = (99.0,)
        s = sum((B[k] * -np.log(min(w, 1)) for k, v in ms.items() for w in v), np.zeros(3))
        for x in np.arange(1, 26, 0.05) if xs is None else xs:
            big = 5.27e17 * np.sqrt(4 * np.pi / x)
            r = rt.INV - rt.SM * np.log(big / rt.MZ) / 2 / np.pi - (rt.SUSY / 2 / np.pi + B["Q"]) * np.log(big / m_s) - x * rt.K - s
            if (v := float(np.abs(r).max())) < best[0]:
                best = v, float(x), r
        return best

    def report(self, z, m_s=(3e3, 1e4, 1e6)):
        ms = self.values(z)
        fo = {f"{v:.0e}": self.forces(ms, v) for v in m_s}
        _, yu, yd, ye = self.flavour(z)
        sv = lambda a: [float(f"{v:.2g}") for v in np.linalg.svd(a, compute_uv=False)[:3]]  # noqa: E731
        pr, _ = self.proton(z, list(fo.values())[-1][1] if m_s[-1] not in (1e6, 3e3) else fo["1e+04"][1])
        return {"largest vev": float(np.exp(z.real.max())), "median vev": float(np.exp(np.median(z.real))), "masses": {k: [float(f"{v:.2g}") for v in s] for k, s in ms.items()}, "yukawas": {"up": sv(yu), "down": sv(yd), "lepton": sv(ye)},
                "forces, m_S: miss, x": {k: (round(v[0], 2), round(v[1], 2)) for k, v in fo.items()}, "proton": {k: {"masses": v["masses"], "years": v["years"]} for k, v in pr.items()}}


def main(labels, point, out, nm, ny):
    q = json.load(open(point))
    p = m13_zero.Zero(labels, q["on"], q["degree"], q["seed"], use=False)
    y = np.array(q["y"])
    a = Matter(p, int(nm), int(ny))
    z = y[: p.t.n] + 1j * y[p.t.n :]
    r = {"masses from later terms, vevs": a.late(z)} | a.report(z)
    print(json.dumps(r, indent=0))
    json.dump(r, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
