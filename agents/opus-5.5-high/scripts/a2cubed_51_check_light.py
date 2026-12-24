# ruff: noqa: E501
"""Content 51, 39 vevs: the light families, with X from a2cubed_51_check_symmetry.py: effective orders, sizes, mu, neutrinos.

Run: PYTHONPATH=agents/opus-5.5-high/scripts python FILE KMAX [set number]    (KMAX <= 8)
Every term up to KMAX vevs with a random coefficient (log-uniform 1/2..2, random sign). All vevs equal to v. The light
fields are the null vectors of the mass matrices, class by class of X, so the zeros of the symmetry are exact.
The order of a singular value is its slope in log v between v = 1e-3 and 2e-3 (heavy fields integrated out).
"""

import contextlib
import io
import itertools
import json
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_51_check_rules as ru
import a2cubed_51_check_symmetry as sy
import mpmath as mp
import numpy as np


def setup(which=0):
    with contextlib.redirect_stdout(io.StringIO()):
        return sy.main(which)


def collect(c, f, x, lg, k, skip=lambda t: False):
    """{leg indices: {order: [terms]}} for all X-neutral leg choices; checks that X-charged choices have no term at low order."""
    out = {}
    for t in itertools.product(*[range(len(z)) for z in lg]):
        ks = [lg[a][i][0] for a, i in enumerate(t)]
        if skip(ks):
            continue
        if sum(x[z] for z in ks) % 3:
            continue
        for n in range(max(0, 3 - len(lg)), k + 1):
            r = f.terms([lg[a][i][1] for a, i in enumerate(t)], n)
            if r:
                out.setdefault(t, {})[n] = r
    return out


def coefficients(tab, rng, size=None):
    """{legs: {order: number}}: sum of the random coefficients; size = {component: vev / common v} if they differ."""
    w = (lambda r: 1.0) if size is None else (lambda r: np.array([np.prod([size[i] for i in m]) for m in r]))
    return {t: {n: float(np.sum(w(r) * np.exp(rng.uniform(-np.log(2), np.log(2), len(r))) * rng.choice([-1, 1], len(r)))) for n, r in y.items()}
            for t, y in tab.items()}


def mat(co, shape, v, sym=False):
    m = mp.zeros(*shape)
    for (i, j), y in co.items():
        z = sum(a * mp.mpf(v) ** n for n, a in y.items())
        m[i, j] += z
        if sym and i != j:
            m[j, i] += z
    return m


def nulls(m, want):
    """`want` right singular vectors of smallest singular value, and all singular values."""
    r, k = m.rows, m.cols
    if r < k:
        m = mp.matrix([[m[i, j] if i < r else 0 for j in range(k)] for i in range(k)])
    _, s, v = mp.svd_r(m)
    s = [s[i] for i in range(k)]
    return mp.matrix([[v[k - want + a, j] for j in range(k)] for a in range(want)]).T, s


def svals(m):
    if m.rows < m.cols:
        m = m.T
    _, s, _ = mp.svd_r(m)
    return [abs(s[i]) for i in range(m.cols)]


class Light:
    def __init__(self, c, comps, x, k, names=("db d", "ub u", "eb e", "H L")):
        self.c, self.x, self.k = c, x, k
        self.f = f = ru.Finder(c, comps, 3 if k <= 6 else 4)
        self.lg = {o: ru.legs(c, o) for o in ("Q u H", "Q d L", "L L e", *names)}
        self.names = names
        self.t = {o: collect(c, f, x, self.lg[o], k) for o in names}
        self.t["Q u H"] = collect(c, f, x, self.lg["Q u H"], k)
        self.t["Q d L"] = collect(c, f, x, self.lg["Q d L"], k)
        self.t["L L e"] = collect(c, f, x, self.lg["L L e"], k, lambda t: t[0][0] >= t[1][0])

    def draw(self, rng, size=None):
        return {o: coefficients(t, rng, size) for o, t in self.t.items()}

    def light(self, co, v):
        """Null vectors: u, d, e, L (X = 2), Hd (X = 1), Hu (X = 2)."""
        out, sv = {}, {}
        for o, want in (("db d", 3), ("ub u", 3), ("eb e", 3)):
            a, b = self.lg[o]
            out[o[-1]], sv[o] = nulls(mat(co[o], (len(a), len(b)), v), want)
        a, b = self.lg["H L"]
        m = mat(co["H L"], (len(a), len(b)), v)
        for cl, nm, want in ((2, "L", 3), (1, "Hd", 1)):               # columns of class cl pair with rows of class -cl
            j = [i for i, z in enumerate(b) if self.x[z[0]] == cl]
            r = [i for i, z in enumerate(a) if self.x[z[0]] == -cl % 3]
            s = mp.matrix([[m[p, q] for q in j] for p in r])
            n, sv[nm] = nulls(s, want)
            out[nm] = embed(n, j, len(b))
            if nm == "Hd":
                n, _ = nulls(s.T, 1)
                out["Hu"] = embed(n, r, len(a))
        return out, sv

    def yukawas(self, co, v, lt):
        def cube(o):
            sh = tuple(map(len, self.lg[o]))
            t = {}
            for i, y in co[o].items():
                t[i] = sum(a * mp.mpf(v) ** n for n, a in y.items())
            return sh, t
        (_, up), (_, dn), (_, le) = cube("Q u H"), cube("Q d L"), cube("L L e")
        u, d, e = mp.zeros(3, 3), mp.zeros(3, 3), mp.zeros(3, 3)
        for (i, j, k), y in up.items():
            for b in range(3):
                u[i, b] += y * lt["u"][j, b] * lt["Hu"][k, 0]
        for (i, j, k), y in dn.items():
            for b in range(3):
                d[i, b] += y * lt["d"][j, b] * lt["Hd"][k, 0]
        for (i, j, k), y in le.items():
            for a, b in itertools.product(range(3), repeat=2):
                e[a, b] += y * lt["e"][k, b] * (lt["L"][i, a] * lt["Hd"][j, 0] - lt["L"][j, a] * lt["Hd"][i, 0])
        return {"up": u, "down": d, "lepton": e}


def embed(n, idx, size):
    m = mp.zeros(size, n.cols)
    for a, i in enumerate(idx):
        for b in range(n.cols):
            m[i, b] = n[a, b]
    return m


def slope(a, b):
    return [round(float(mp.log(y / z, 2)), 2) if z > mp.mpf(10) ** -90 and y > mp.mpf(10) ** -90 else None for z, y in zip(a, b, strict=True)]


def main(k=6, which=0):
    mp.mp.dps = 120
    c, comps, x, _ = setup(which)
    lo = Light(c, comps, x, k)
    print("orders of the entries, X-neutral only:")
    for o, t in lo.t.items():
        print("  ", o, dict(sorted(Counter(min(y) for y in t.values()).items())))
    print("H", {z[0][0]: x[z[0]] for z in lo.lg["H L"][0]}, "L", {z[0][0]: x[z[0]] for z in lo.lg["H L"][1]})
    rng = np.random.default_rng(0)
    co = lo.draw(rng)
    mu = {lo.lg["H L"][1][j][0][0]: {n: len(r) for n, r in y.items()} for (i, j), y in lo.t["H L"].items() if lo.lg["H L"][0][i][0][0] == 172}
    print("H172 with L:", mu)
    res = {}
    for nm in ("masses", "yukawas"):
        got = []
        for v in (mp.mpf("1e-4"), mp.mpf("2e-4")):
            lt, sv = lo.light(co, v)
            if nm == "yukawas":
                ys = lo.yukawas(co, v, lt)
                sv = {o: svals(m) for o, m in ys.items()}
                last = (lt, ys)
            got.append(sv)
        for o in got[0]:
            print(nm, o, "orders of the singular values", slope(got[0][o], got[1][o]))
            res[o] = slope(got[0][o], got[1][o])
    lt, _ = last
    for n, o, a in (("u", "ub u", 1), ("d", "db d", 1), ("e", "eb e", 1), ("L", "H L", 1), ("Hd", "H L", 1), ("Hu", "H L", 0)):
        print("light", n, [[(lo.lg[o][a][i][0][0], mp.nstr(lt[n][i, b], 2)) for i in range(lt[n].rows) if abs(lt[n][i, b]) > 0.05] for b in range(lt[n].cols)])
    for o in ("up", "down"):
        a, b = got_entries(lo, co, o)
        print(o, "orders of the entries, rows Q", [z[0][0] for z in lo.lg["Q u H"][0]], [slope([p], [q])[0] for p, q in zip(a, b, strict=True)])
    # sizes at real vevs
    n2 = [float(Fr(z)) for z in c.d["sets"][which]["v2"]]
    point = {i: (z / (48 * np.pi**2)) ** 0.5 for i, z in zip(comps, n2, strict=True)}   # the D-flat point, units of M_s
    print("vevs at the D-flat point", round(min(point.values()), 3), "to", round(max(point.values()), 3))
    for v in (0.1, 0.2, 0.3, 1):
        rows, dbl = [], []
        for s in range(30):
            co = lo.draw(np.random.default_rng(100 + s), point if v == 1 else None)
            lt, sv = lo.light(co, mp.mpf(v))
            dbl.append([float(z) for z in (*sv["Hd"], *sv["L"][:3], *sv["db d"][:5], *sv["ub u"][:1], *sv["eb e"][:11])])
            ys = lo.yukawas(co, mp.mpf(v), lt)
            rows.append([float(z) for o in ("up", "down", "lepton") for z in svals(ys[o])])
        res[f"sizes v = {v}"] = np.median(rows, 0).tolist()
        res[f"pair masses v = {v}"] = np.median(dbl, 0).tolist()
        print("v" if v < 1 else "D-flat point,", v if v < 1 else "v_i", "mu", f"{np.median(dbl, 0)[4]:.1e}", "| masses H L, d, u, e:", " ".join(f"{z:.0e}" for z in np.median(dbl, 0)))
        print("    medians up, down, lepton:", " ".join(f"{z:.1e}" for z in np.median(rows, 0)))
    ru.DATA.joinpath(f"a2cubed_51_check_light_k{k}_set{which}.json").write_text(json.dumps(res, default=float) + "\n")


def got_entries(lo, co, o):
    out = []
    for v in (mp.mpf("1e-4"), mp.mpf("2e-4")):
        lt, _ = lo.light(co, v)
        m = lo.yukawas(co, v, lt)[o]
        out.append([max(abs(m[i, j]) for j in range(3)) for i in range(3)])
    return out


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))
