"""S5c: what is left of the candidate V21, and the vacuum V20 next to it (V21 without the field 2).

`sigma`     the exact symmetry of V20: the mirror P of e6_v21.py times a phase, W -> -W. It is found
            by solving for the phase on the lattice of all the rules (Smith form), so it holds to
            every order. A mass term needs phases that add up to 1/2; pairs that add up to 0 are
            massless while supersymmetry is unbroken.
`relax`     sum |F|^2 + D^2 over the 40 even neutral fields (field 47 has 8 copies) with W to order
            6 and random coefficients, started at V21 or at random D-flat points.
`locus`     D-flat values of the 20 vevs with the ratios that F = 0 fixes.
`visible`   masses and Yukawas there, coefficients random but equal for mirror terms.
`scales`    the gravitino mass if F of order 5 were not cancelled; the forces at one loop.
Units 1/sqrt(alpha') = 1.22e18 g_st GeV. Run: python .../e6_v21_vacuum.py [--save]    (minutes)
"""

import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp
from e6_s5_vacua_extra import EVEN, roles
from e6_v21 import GOAL, ROOT, V21, Residual, Table, Vevs, dflat, mirror, relations, vector
from scipy.optimize import least_squares, linprog
from sympy.matrices.normalforms import smith_normal_decomp

V20 = tuple(i for i in V21 if i != 2)
PAIRS = ((3, 4, 1), (10, 15, 1), (11, 16, 1), (18, 28, -1), (19, 29, -1), (34, 35, -1))
W_VECTOR = [0] * 14 + [-6, -6] + [int(x) for x in GOAL]


def sigma(t, part, k):
    """(phase of W, function field -> phases of its eigenstates), all in units of 2 pi."""
    ks = [Fr(float(x)).limit_denominator(12) for x in k]
    sign = {i: s for a, b, s in PAIRS for i in (a, b)}
    rel = relations(t)
    rows = rel + [vector(t, t.sing[i]) for i in V20]
    rhs = [Fr(0)] * len(rel) + [(Fr(1, 2) if sign.get(i) == -1 else 0) - ks[t.sing[i]] / 2
                                for i in V20]
    d, u, v = smith_normal_decomp(sp.Matrix(rows))
    n, y = len(rows[0]), []
    for i in range(len(rows)):
        z = sum(int(u[i, j]) * rhs[j] for j in range(len(rows)))
        div = int(d[i, i]) if i < n else 0
        assert div or z.denominator == 1, "the vevs break the symmetry"
        if i < n:
            y.append(z / div if div else Fr(0))
    x = [sum(int(v[i, j]) * y[j] for j in range(n)) for i in range(n)]

    def chi(w):
        return sum(int(a) * b for a, b in zip(w, x, strict=True)) % 1

    def phases(i):
        f = chi(vector(t, i)) + ks[i] / 2
        if part[i] == i:
            return [f % 1]
        g = (f + chi(vector(t, part[i])) + ks[part[i]] / 2) % 1 / 2
        return [g, (g + Fr(1, 2)) % 1]
    phases.turn = lambda i: (chi(vector(t, i)) + ks[i] / 2) % 1         # sigma |i> = e^(..) |P i>
    return (chi(W_VECTOR) + Fr(1, 6)) % 1, phases


def bound(t, part, phases, res, xs, ys):
    """Largest rank that sigma and the residual group allow to the mass matrix xs, ys."""
    def count(z):
        out = Counter()
        for i in z:
            for f in phases(i) if part[i] in z and i < part[i] else \
                    phases(i) if part[i] == i else ():
                out[res.cls(vector(t, i)), f] += 1
        return out
    a, b = count(xs), count(ys)
    assert sum(a.values()) == len(set(xs)) and sum(b.values()) == len(set(ys))

    def neutral(c, e):
        return all((p + q) % m == 0 if m else p + q == 0 for p, q, m in
                   zip(c, e, res.type, strict=True))
    return sum(min(n, sum(m for (e, g), m in b.items()
                          if neutral(c, e) and (f + g) % 1 == Fr(1, 2)))
               for (c, f), n in a.items())


class Coef:
    """Random coefficients: modulus 0.6-1.4 times 1.3^(degree-3); mirror terms are tied."""

    def __init__(self, seed, part, k):
        self.seed, self.part, self.k, self.c = seed, part, k, {}

    def __call__(self, off, m):
        a = (tuple(sorted(off)), tuple(m))
        b = tuple(tuple(sorted(int(self.part[i]) for i in x)) for x in a)
        key = min(a, b)
        if key not in self.c:
            rng = np.random.default_rng([self.seed, abs(hash(key)) % 2**32])
            self.c[key] = 1.3**(len(off) + len(m) - 3) * rng.uniform(.6, 1.4) * np.exp(
                2j * np.pi * rng.random())
        turn = round(sum(self.k[i] for x in a for i in x) - 1 / 3)
        return self.c[key] * (1 if a == key else (-1)**turn)


class Pot:
    """F and D terms of the even neutral fields; W to order 6."""

    def __init__(self, t, part, seed, tied=True, copies=8):
        rng, S = np.random.default_rng(seed), t.sing
        at, inv = {i: j for j, i in enumerate(EVEN)}, {f: i for i, f in enumerate(S)}
        self.names = EVEN + [47] * (copies - 1)
        v, mon, co, cache = Vevs(t, [S[i] for i in EVEN], 3), [], [], {}
        for m in (m for k in range(3, 7) for m in v.terms((), k)):
            m = tuple(sorted(inv[i] for i in m))
            if m.count(47) > 1:
                continue
            key = min(m, tuple(sorted(inv[int(part[S[i]])] for i in m))) if tied else m
            n = copies if 47 in m else 1
            if key not in cache:
                cache[key] = 1.3**(len(m) - 3) * rng.uniform(.6, 1.4, n) * np.exp(
                    2j * np.pi * rng.random(n))
            for a in range(n):
                mon.append([at[i] if i != 47 or not a else len(EVEN) + a - 1 for i in m])
                co.append(cache[key][a])
        self.n = len(self.names)
        self.terms = {d: (np.array([m for m in mon if len(m) == d]),
                          np.array([c for m, c in zip(mon, co, strict=True) if len(m) == d]))
                      for d in {len(m) for m in mon}}
        self.q = t.q[[S[i] for i in self.names]].astype(float)
        self.xi = t.trace / (48 * np.pi**2)
        s, r = np.linalg.svd(np.r_[self.q, 100 * self.xi[None]])[1:]
        self.r = r[:int((s > 1e-8).sum())]

    def w(self, f):
        return sum((c * f[m].prod(1)).sum() for m, c in self.terms.values())

    def grad(self, f):
        out = np.zeros(self.n, complex)
        for d, (m, c) in self.terms.items():
            for j in range(d):
                np.add.at(out, m[:, j], c * np.delete(f[m], j, 1).prod(1))
        return out

    def hess(self, f):
        out = np.zeros((self.n, self.n), complex)
        for d, (m, c) in self.terms.items():
            for i, j in itertools.permutations(range(d), 2):
                np.add.at(out, (m[:, i], m[:, j]), c * np.delete(f[m], (i, j), 1).prod(1))
        return out

    def res(self, x):
        f = x[:self.n] + 1j * x[self.n:]
        g = self.grad(f)
        return np.r_[g.real, g.imag, self.r @ (self.q.T @ abs(f)**2 + self.xi)]

    def jac(self, x):
        f = x[:self.n] + 1j * x[self.n:]
        h, g = self.hess(f), 2 * self.r @ self.q.T
        return np.r_[np.c_[h.real, -h.imag], np.c_[h.imag, h.real], np.c_[g * f.real, g * f.imag]]

    def solve(self, f, steps=400):
        s = least_squares(self.res, np.r_[f.real, f.imag], self.jac, xtol=1e-15, ftol=1e-15,
                          gtol=1e-15, max_nfev=steps)
        return s.x[:self.n] + 1j * s.x[self.n:], 2 * s.cost


def relax(t, part, seeds=5, rand=30):
    out = {"from V21, mirror terms tied": [], "from V21, all coefficients free": [],
           "random D-flat starts": Counter()}
    n = np.array(dflat(t, [t.sing[i] for i in V21]), float)
    for tied, name in ((True, "from V21, mirror terms tied"),
                       (False, "from V21, all coefficients free")):
        for seed in range(seeds):
            p, rng = Pot(t, part, seed, tied), np.random.default_rng(100 + seed)
            f = np.zeros(p.n, complex)
            f[[p.names.index(i) for i in V21]] = np.sqrt(n / (48 * np.pi**2)) * np.exp(
                2j * np.pi * rng.random(len(n)))
            f += 1e-3 * (rng.normal(size=p.n) + 1j * rng.normal(size=p.n))
            start = np.linalg.norm(p.grad(f))
            g, v = p.solve(f)
            out[name].append({"|F| at V21": round(float(start), 3), "V at the end": float(v),
                              "|W|": float(abs(p.w(g))), "vev 2": float(abs(g[p.names.index(2)])),
                              "smallest of the 20": float(min(abs(g[p.names.index(i)])
                                                              for i in V20))})
    p, rng = Pot(t, part, 1), np.random.default_rng(7)
    for _ in range(rand):
        z = linprog(rng.exponential(size=p.n), A_eq=p.q.T, b_eq=-p.xi, bounds=[(.002, .15)] * p.n)
        g, v = p.solve(np.sqrt(z.x) * np.exp(2j * np.pi * rng.random(p.n)))
        on = abs(g) > 1e-6
        mass = int((np.linalg.svd(p.hess(g))[1] > 1e-7).sum())
        out["random D-flat starts"][str({
            "V < 1e-16": bool(v < 1e-16), "|W| < 1e-8": bool(abs(p.w(g)) < 1e-8),
            "charges broken": int(np.linalg.matrix_rank(p.q[on])), "massive neutral": mass})] += 1
    out["random D-flat starts"] = dict(out["random D-flat starts"].most_common())
    return out


def locus(t, rho, want=None, low=0., cap=60.):
    """n of the 20 vevs with n3 = rho n10, n36 = rho n46 and the mirror pairs equal."""
    at, n = {i: a for a, i in enumerate(V20)}, len(V20)
    q, rows = t.q[[t.sing[i] for i in V20]].astype(float), []
    for i, j, r in [(a, b, 1) for a, b, _ in PAIRS] + [(36, 46, rho), (3, 10, rho)]:
        rows.append(np.zeros(n + 1))
        rows[-1][[at[i], at[j]]] = 1, -r
    cost = np.zeros(n + 1)
    if want is None:
        cost[-1] = -1
    else:
        for i, x in want.items():
            cost[at[i]] = -x
    s = linprog(cost, A_eq=np.r_[rows, np.c_[q.T, np.zeros(14)]],
                b_eq=np.r_[np.zeros(len(rows)), -t.trace], A_ub=np.c_[-np.eye(n), np.ones(n)],
                b_ub=np.zeros(n), bounds=[(low, cap)] * n + [(0, None)])
    return None if s.status else s.x[:n]


def visible(t, part, k, m, n, seed, slope=1., top=6):
    """Singular values at the locus n; ``slope`` multiplies the terms that need a modulus."""
    S, c, rng = t.sing, Coef(seed, part, k), np.random.default_rng(seed)
    f = dict(zip(V20, np.sqrt(n / (48 * np.pi**2)) * np.exp(2j * np.pi * rng.random(20)),
                 strict=True))
    for a, b, s in PAIRS:
        f[b] = s * f[a]

    def cub(*x):
        x = tuple(sorted(S[i] for i in x))
        return c((), x)
    f[36] = -cub(3, 32, 46) * f[3] * f[46] / cub(10, 32, 36) / f[10]          # F32 = F33 = 0
    val, v = {S[i]: x for i, x in f.items()}, Vevs(t, [S[i] for i in V20], 3)

    def matrix(xs, ys, more=(), order=top):
        z = np.zeros((len(xs), len(ys)), complex)
        for (i, x), (j, y) in itertools.product(enumerate(xs), enumerate(ys)):
            for d in range(order + 1):
                for mon, kind in v.terms((x, y, *more), d).items():
                    z[i, j] += c((x, y, *more), mon) * (slope if kind == 2 else 1) * np.prod(
                        [val[a] for a in mon])
        return z

    def light(z, tol=1e-9):
        s, h = np.linalg.svd(z)[1:]
        return h[int((s > tol).sum()):].conj()

    def sv(z):
        return [float(f"{x:.2g}") if x > 1e-12 else 0. for x in np.linalg.svd(z)[1]]
    hu = next(i for i in m["Hm"] if t.a[i] == 2)
    up = next(i for i in m["H"] if t.a[i] == 2)
    hd = next(i for i in m["L"] if t.a[i] in (2, 4))
    odd = [S[i] for i in range(52) if i not in EVEN]
    dd, hl, nn = matrix(m["D"], m["d"]), matrix(m["H"], m["L"]), matrix(odd, odd)
    y = light(hl) @ matrix(m["L"], odd, (up,), 5)
    out = {"vevs": {i: round(float(abs(x)), 3) for i, x in f.items()}, "D d": sv(dd), "H L": sv(hl),
           "up": sv(matrix(m["Q"], m["u"], (hu,), 5)), "right-handed neutrinos": sv(nn),
           "down, all d": sv(matrix(m["Q"], m["d"], (hd,), 4)),
           "down, light d": sv(matrix(m["Q"], m["d"], (hd,), 4) @ light(dd).T),
           "L N H_u, light L": sv(y), "y^2/M": sv(y @ np.linalg.pinv(nn, 1e-9) @ y.T)}
    v = Vevs(t, [S[i] for i in V20], 7)                     # the light H_u: orders 12 and 13
    out["mass of the light H_u"] = {int(j): float(f"{abs(z):.1g}") for j in m["L"] if (z := sum(
        c((up, j), x) * (slope if kind == 2 else 1) * np.prod([val[a] for a in x])
        for d in (12, 13) for x, kind in v.terms((up, j), d).items()))}
    return out


def scales():
    """Gravitino mass and energy for F = v^5 g^4 / alpha'; one-loop forces with the leftovers."""
    mp, out = 2.435e18, {"F of order 5 left over": [], "forces": []}
    for v, g in itertools.product((.13, .16, .25), (.7, 1., 1.5)):
        s = g * mp / 2
        fterm = v**5 * g**4 * s**2
        out["F of order 5 left over"].append({"v": v, "g_st": g, "gravitino, GeV": float(
            f"{fterm / np.sqrt(3) / mp:.1e}"), "V^(1/4), GeV": float(f"{np.sqrt(fterm):.1e}")})
    sm, a = np.array([4.1, -19 / 6, -7]), np.array([59.02, 29.58, 8.48])
    extra = {"MSSM": (33 / 5, 1, -3), "4 D + dbar": (8 / 5, 0, 4),
             "4 doublet pairs": (12 / 5, 4, 0), "2 octets": (0, 0, 6),
             "2 triplets": (0, 4, 0), "(3,2) pair": (5, 3, 2)}
    b = np.sum(list(extra.values()), 0)
    for ms in 10.**np.arange(9, 15):
        at = a - sm * np.log(ms / 91.19) / 2 / np.pi - b * np.log(5e17 / ms) / 2 / np.pi
        out["forces"].append({"m_S": ms, "1/alpha at 5e17 GeV": at.round(1).tolist()})
    out["b between m_S and M_s"] = b.round(2).tolist()
    return out


def main(save):
    t = Table()
    part, k, null = mirror(t)
    assert null and (part >= 0).all()
    S, m = t.sing, roles(t, [t.sing[i] for i in V21])
    phase, phases = sigma(t, part, k)
    res = Residual(t, [S[i] for i in V20])
    first = dict.fromkeys(m)
    out = {"W under sigma": str(phase), "V20 residual group": res.type,
           "phases": {n: [[int(i), *map(str, phases(i))] for i in m[n]] for n in first}}
    odd = [S[i] for i in range(52) if i not in EVEN]
    one = {n: [i for a, i in enumerate(z) if i not in z[:a]] for n, z in m.items()}
    out["largest rank to every order"] = {
        f"{a} {b}": [bound(t, part, phases, res, x, y), len(x)] for a, b, x, y in
        (("D", "d", one["D"], one["d"]), ("H", "L", one["H"], one["L"]),
         ("O", "O", one["O"], one["Ob"]), ("T", "T", one["T"], one["Tb"]),
         ("X", "Xb", one["X"], one["Xb"]), ("N", "N", odd, odd))}
    v = Vevs(t, [S[i] for i in V20], 7)
    out["terms of W of each order in V20"] = {d: len(v.terms((), d)) for d in range(3, 11)}
    h = next(i for i in m["H"] if t.a[i] == 2)
    out["first mass term of the light H_u with each L"] = {
        int(i): v.order((h, i), 13, 1)[0] for i in m["L"]}
    print(json.dumps(out, indent=1), flush=True)
    out["relaxation"] = relax(t, part)
    out["locus"] = {}
    for name, (rho, want, low) in {"largest smallest vev": (.633, None, 0.),
                                   "large top": (.3, {5: 1, 6: 1, 40: .3}, 3.)}.items():
        n = locus(t, rho, want, low)
        out["locus"][name] = [visible(t, part, k, m, n, seed) for seed in (1, 2, 3)]
    out["scales"] = scales()
    text = json.dumps(out, indent=1, default=str)
    print(text[text.index('"relaxation"'):])
    if save:
        path = ROOT / "e6_v21.json"
        old = json.loads(path.read_text()) if path.exists() else {}
        path.write_text(json.dumps(old | json.loads(text), indent=1) + "\n")


if __name__ == "__main__":
    main("--save" in sys.argv)
