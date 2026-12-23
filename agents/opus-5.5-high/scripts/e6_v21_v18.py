"""S5c, V18: the end of a flat direction of V20 where the vevs 36 and 46 vanish. There one odd
D-d^c pair and one odd H_u-L pair lose their mass below order 12, so one light d^c and one light L
have the phase of sigma that couples to the light H_d: the bottom and the tau get a mass.

`solve`   F = D = 0 with the four plane-3 moduli as unknowns: a term that needs a modulus has a
          random coefficient linear in them. Mirror terms are tied, as in e6_v21_vacuum.py.
Run: python agents/opus-5.5-high/scripts/e6_v21_v18.py [--save]          (2 minutes)
"""

import itertools
import json
import sys

import numpy as np
from e6_s5_vacua_extra import EVEN, roles
from e6_v21 import ROOT, V21, Residual, Table, Vevs, mirror
from e6_v21_vacuum import PAIRS, V20, Coef
from scipy.optimize import least_squares, linprog

V18 = tuple(i for i in V20 if i not in (36, 46))
FREE = tuple(i for i in V18 if i not in [b for _, b, _ in PAIRS])


class Model:
    def __init__(self, t, part, k, seed):
        self.t, self.part, self.c, self.seed = t, part, Coef(seed, part, k), seed
        self.v = Vevs(t, [t.sing[i] for i in V18], 3)
        self.pos = {t.sing[i]: a for a, i in enumerate(V18)}
        self.map = np.zeros((len(V18), len(FREE)))
        for a, i in enumerate(FREE):
            self.map[V18.index(i), a] = 1
        for i, j, s in PAIRS:
            self.map[V18.index(j), FREE.index(i)] = s
        self.q = t.q[[t.sing[i] for i in V18]].astype(float)
        self.xi = t.trace / (48 * np.pi**2)

    def coef(self, off, mon, kind):
        x, v = self.c(off, mon), np.zeros(5, complex)
        if kind == 1:
            v[0] = x
            return v
        a = (tuple(sorted(off)), mon)
        b = tuple(tuple(sorted(int(self.part[i]) for i in y)) for y in a)
        r = np.random.default_rng([9, self.seed, abs(hash(min(a, b))) % 2**32])
        u = r.normal(size=4) + 1j * r.normal(size=4)
        v[1:] = 4 * x * u / np.linalg.norm(u)              # the slope of the exact quartics
        return v

    def build(self, offs, top):
        by = {}
        for n, off in enumerate(offs):
            for d in range(top + 1):
                for mon, kind in self.v.terms(off, d).items():
                    by.setdefault(d, []).append((n, [self.pos[i] for i in mon],
                                                 self.coef(off, mon, kind)))
        return len(offs), [(np.array([x[0] for x in y]),
                            np.array([x[1] for x in y], int).reshape(len(y), d),
                            np.array([x[2] for x in y])) for d, y in by.items()]

    @staticmethod
    def value(terms, f, z):
        out = np.zeros(terms[0], complex)
        for n, mon, c in terms[1]:
            np.add.at(out, n, (c @ np.r_[1, z]) * f[mon].prod(1))
        return out

    def matrix(self, *lists, top):
        s = self.build(list(itertools.product(*lists)), top)
        return self.value(s, self.f, self.z).reshape([len(x) for x in lists])

    def solve(self):
        rng, n = np.random.default_rng(self.seed), len(FREE)
        s = linprog(-rng.exponential(size=n), A_eq=(abs(self.map).T @ self.q).T, b_eq=-self.xi,
                    bounds=[(.004, .127)] * n)
        f = np.sqrt(s.x) * np.exp(2j * np.pi * rng.random(n))
        terms = self.build([(self.t.sing[i],) for i in EVEN], 5)

        def split(x):
            return self.map @ (x[:n] + 1j * x[n:2 * n]), x[2 * n:2 * n + 4] + 1j * x[2 * n + 4:]

        def res(x):
            f, z = split(x)
            r = self.value(terms, f, z)
            return np.r_[r.real, r.imag, (self.q.T @ abs(f)**2 + self.xi) / 6]
        s = least_squares(res, np.r_[f.real, f.imag, .15 * rng.normal(size=8)], xtol=1e-15,
                          ftol=1e-15, gtol=1e-15, max_nfev=200)
        self.f, self.z = split(s.x)
        return 2 * s.cost


def light(m, tol=1e-8):
    s, h = np.linalg.svd(m)[1:]
    return h[int((s > tol).sum()):].conj()


def sv(m):
    return [float(f"{x:.2g}") if x > 1e-10 else 0. for x in np.linalg.svd(m)[1]]


def spectrum(t, part, k, m, seed):
    p = Model(t, part, k, seed)
    cost = p.solve()
    S, step = t.sing, t.q[m["Lp"][0]] - t.q[m["L"][0]]
    hu, up = (next(i for i in m[x] if t.a[i] == 2) for x in ("Hm", "H"))
    hd = next(i for i in m["L"] if t.a[i] in (2, 4))
    upper = [next(j for j in m["Lp"] if t.a[i] == t.a[j] and (t.r[i] == t.r[j]).all()
                  and (t.q[j] - t.q[i] == step).all()) for i in m["L"]]
    even, odd = [S[i] for i in EVEN], [S[i] for i in range(52) if i not in EVEN]
    dd, hl, nn = (p.matrix(a, b, top=6) for a, b in ((m["D"], m["d"]), (m["H"], m["L"]),
                                                     (odd, odd)))
    ld, ll = light(dd), light(hl)
    y = t.q @ np.array(t.hyper([S[i] for i in V18])[0], float)
    y = np.round(y / y[m["Q"][0]]).astype(int)
    col = [tuple(c) for c in t.col.tolist()]
    q = [[i for i in range(len(y)) if col[i] == c and t.t3[i] == s and y[i] == 1
          and not t.hid[i].any()] for c, s in zip(sorted({col[i] for i in range(len(y)) if
                                                          y[i] == 1 and t.t3[i] == 1}), (1, -1, 1),
                                                  strict=True)]
    ql = p.matrix(*q, m["L"], top=4)
    lnh = p.matrix(m["L"], odd, [up], top=5)[:, :, 0]
    at = {i: abs(x) for i, x in zip(V18, p.f, strict=True)}
    return {"V": cost, "moduli": round(float(np.linalg.norm(p.z)), 2),
            "vevs": {i: round(float(at[i]), 3) for i in FREE},
            "massive even neutral fields": int(np.linalg.matrix_rank(
                p.matrix(even, even, top=5), 1e-8)),
            "D d": sv(dd), "H L": sv(hl), "up": sv(p.matrix(m["Q"], m["u"], [hu], top=4)[:, :, 0]),
            "down, light d": sv(p.matrix(m["Q"], m["d"], [hd], top=4)[:, :, 0] @ ld.T),
            "charged leptons, light L": sv(ll @ p.matrix(upper, m["e"], [hd], top=4)[:, :, 0]),
            "right-handed neutrinos": sv(nn),
            "light neutrinos, y^2/M": sv(ll @ lnh @ np.linalg.pinv(nn, 1e-9) @ lnh.T @ ll.T),
            "QQQL, light L": round(float(abs(np.einsum("abcl,il->abci", ql, ll)).max()), 3),
            "alpha' |s s'|": round(float(at[40] * np.hypot(at[5], at[6])), 3)}


def main(save):
    t = Table()
    part, k, _ = mirror(t)
    m = {a: list(dict.fromkeys(b)) for a, b in roles(t, [t.sing[i] for i in V21]).items()}
    on = [t.sing[i] for i in V18]
    v = Vevs(t, on, 7)
    out = {"vevs": V18, "residual group": Residual(t, on).type,
           "charges broken": int(np.linalg.matrix_rank(t.q[on])),
           "first order above 4 of the odd D-d^c masses": {
               f"{x} {y}": v.order((x, y), 13, 5)[0] for x in (22, 61, 174) for y in (49, 52)},
           "solutions": [spectrum(t, part, k, m, s) for s in range(1, 7)]}
    print(json.dumps(out, indent=1))
    if save:
        path = ROOT / "e6_v21.json"
        old = json.loads(path.read_text())
        path.write_text(json.dumps(old | {"V18": json.loads(json.dumps(out))}, indent=1) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
