"""Exact spectrum of the Z2 x Z6-II orbifolds of z6ii_rest_index.py with a modular engine: second
method (task z6ii-rest).

Elements (b, a) = eta^b x^a. The right twist stays a rotation of the lattice Gamma(22, 6) (class
A5 x A1 of W(E6)), and no fixed-point number or phase is put in by hand. Pairs (g, k) that lie in
one cyclic group <u>, u = eta, x eta, x eta^2, come from front_a3.Orbifold. The others are the two
SL(2, Z) orbits of Z(x, eta^3) and Z(x, eta): twisted left bosons, right oscillators and the sum
over (Gamma^x)* + d fixed by eta^j, times one number lambda_j. eta^2 on the sector x is known from
the cyclic pair, so eta is known up to a sign: the discrete torsion.
`compare`: massless states of every sector, by charge and helicity, against the index program.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE JSON [row ...] [notach]
"""

import json
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import e6_next_class as nc
import e6_z6i_scan as sc
import numpy as np
import sympy as sp
import z6ii_rest_index as zr
from z3xz6_engine import Labelled

from strings4d import front_a3 as fa

HALF = Fr(1, 2)
VT = (Fr(0), Fr(1, 6), Fr(1, 3), Fr(-1, 2))
SECTORS = [(b, a) for a in range(2) for b in range(6)]
SHOWN = [g for g in SECTORS if g[0] < 4]  # eta^4, eta^5 are the CPT images of eta^2, eta


def light_s(self):
    """LatVec.S in blocks: same formula, bounded memory (after rank12_order2.py)."""
    lat, dd = self.lat, self.D
    ph0 = np.exp(2j * np.pi * np.mod((self.MU * self.NU).sum(1), dd * dd) / (dd * dd))
    w0 = self.C * ph0 / np.sqrt(lat.det)
    nnu = -(self.MU @ lat.G)
    nnu_c = np.mod(nnu, dd)
    kfl, groups = (nnu - nnu_c) // dd, {}
    for j in range(len(self.C)):
        groups.setdefault((self.NU[j].tobytes(), nnu_c[j].tobytes()), []).append(j)
    n = len(lat.reps)  # one array per part, filled in place
    mu, nu = (np.empty((n * len(groups), lat.r), np.int64) for _ in range(2))
    c = np.empty(n * len(groups), complex)
    for i, js in enumerate(groups.values()):
        num = (self.NU[js[0]][None] + dd * lat.reps) @ lat.adj
        assert not np.mod(num, lat.det).any()
        y, k = num // lat.det, kfl[js].T
        mu[i * n : (i + 1) * n], nu[i * n : (i + 1) * n] = y, nnu_c[js[0]]
        for a in range(0, n, 64):
            c[i * n + a : i * n + a + 64] = np.exp(
                2j * np.pi * np.mod(y[a : a + 64] @ k, dd) / dd) @ w0[js]
    return fa.LatVec(lat, dd, mu, nu, c).canon()


def fast_short(q, c, bound, most=1500):
    """front_a3._short_shifted in blocks of arrays: integer n, (n + c) q (n + c)^T <= bound."""
    n, low = len(q), np.linalg.cholesky(q)
    stack = [(n - 1, np.zeros((1, n), np.int8), np.zeros(1))]
    while stack:
        j, x, used = stack.pop()
        rest = (x[:, j + 1 :] + c[j + 1 :]) @ low[j + 1 :, j]
        rad = np.sqrt(np.maximum(bound - used, 0)) / low[j, j] + 1e-9
        mid = -rest / low[j, j] - c[j]
        lo = np.ceil(mid - rad).astype(int)
        m = np.maximum(np.floor(mid + rad).astype(int) - lo + 1, 0)
        k = np.repeat(np.arange(len(x)), m)
        new = lo[k] + np.arange(len(k)) - np.repeat(np.cumsum(m) - m, m)
        assert np.abs(new).max(initial=0) < 127
        used = used[k] + ((new + c[j]) * low[j, j] + rest[k]) ** 2
        ok = used <= bound + 1e-9
        x, used = x[k[ok]], used[ok]
        x[:, j] = new[ok]
        if j == 0:
            yield x.astype(np.int64)
            continue
        stack += [(j - 1, x[i : i + most].copy(), used[i : i + most].copy())
                  for i in range(0, len(x), most)]


def coset_vectors(self, lat, D, dz, m0, cutL, cutR):
    """front_a3.Orbifold._coset_vectors with arrays and no cache; vectors without a key (never
    used by the caller) are left out. Exact: int64, the final numerators are far below 2^63."""
    det = lat.det
    Q = D * det
    bound = float(2 * (cutL + cutR)) + 1e-9
    ldl = int(sp.ilcm(*[sp.Rational(x).q for x in lat.GL]))
    gl, gr = (np.array((g * ldl).tolist(), dtype=np.int64) for g in (lat.GL, lat.GR))
    mch = np.array((lat.basis * (self.gram_l - self.gram_r) * self.I.basis.T).tolist(), np.int64)
    cpd = (np.asarray(m0) @ lat.G) @ lat.dual_u_inv
    den = 2 * ldl * Q * Q
    assert 64 * den * (cutL + cutR + 1) < 2**63
    top = [math.floor(cut * den) for cut in (cutL, cutR)]
    for n in fast_short(lat.dual_maj, cpd / D, bound):
        y = (n * D + cpd) @ lat.dual_u @ lat.adj
        pl, pr = (((y @ g) * y).sum(1) for g in (gl, gr))
        ok = (pl <= top[0]) & (pr <= top[1]) & (y % det == 0).all(1)
        y, pl, pr = y[ok], pl[ok], pr[ok]
        for key, yy, a, b, ch in zip((y // det % D).tolist(), y.tolist(), pl.tolist(), pr.tolist(),
                                     (y @ mch).tolist(), strict=True):
            yield tuple(key), yy, Fr(a, den), Fr(b, den), tuple(Fr(t, Q) for t in ch)


fa.LatVec.S, fa.Orbifold._coset_vectors = light_s, coset_vectors


class Model:
    def __init__(self, case, d, h, delta=None):
        m = nc.model(case, "Z6-II")
        self.case = case
        if delta is not None and np.any(delta):
            from e6_z6i_models import Quotient

            m2 = Quotient(m, np.round(216 * np.array(delta)).astype(int).tolist(), 2)
        else:
            m2 = m
        coords, form = m2.coords, m2.form
        self.coords, self.form = coords, form
        inv = form * coords.T * m2.gram.inv()
        full = m.action(1)
        left = sp.diag(full[:24, :24], sp.eye(6))
        right = sp.diag(sp.eye(24), full[24:, 24:])
        assert left * right == full

        def act(w):
            y = coords * w * inv
            assert all(t.is_integer for t in y)
            return y

        self.eta, self.x = act(right), act(left)
        assert self.eta**6 == sp.eye(28) and self.x**2 == sp.eye(28)

        def shift(v):
            amb = sp.Matrix([[sp.Rational(round(216 * float(y)), 216) for y in v] + [0] * 6])
            co = amb * inv
            assert (co * coords - amb).is_zero_matrix
            return list(co)

        self.h, self.d = shift(h), shift(d)
        self.gram_l = coords * sp.diag(form[:24, :24], sp.zeros(6)) * coords.T
        self.gram_r = coords * sp.diag(sp.zeros(24), -form[24:, 24:]) * coords.T
        self.cyc, self.cache, self.seeds, self.lam = {}, {}, {}, None
        self.common = self.engine((1, 1)).I
        self.base = np.array((self.common.basis * coords).tolist(), float)[:, :24]

    def engine(self, u):
        if u not in self.cyc:
            v = [u[0] * t for t in VT]
            hs = [u[0] * a + u[1] * b for a, b in zip(self.h, self.d, strict=True)]
            self.cyc[u] = fa.Orbifold(6, self.gram_l, self.gram_r,
                                      self.eta ** u[0] * self.x ** u[1], hs,
                                      [HALF] * 4 if u[1] else [], [t % 1 for t in v[1:]], v)
        return self.cyc[u]

    @staticmethod
    def cyclic(g, k):
        for u in ((1, 0), (1, 1), (2, 1)):
            p = {(u[0] * i % 6, u[1] * i % 2): i for i in range(6)}
            if g in p and k in p:
                return u, p[g], p[k]
        return None

    def seed(self, j):
        """Z(x, eta^j) without lambda_j."""
        n = 28
        w = self.eta**j
        m = sp.Matrix.hstack(self.x - sp.eye(n), w - sp.eye(n))
        _, u, r = fa._int_row_reduce(m.tolist())
        lat = fa.Lat(sp.Matrix(u[r:]), self.gram_l, self.gram_r)
        turn = [j * t for t in VT[1:] if (j * t) % 1]
        nneg = 6 - 2 * len(turn)
        assert lat.signature == (14, nneg), lat.signature
        D = 72 * lat.expo
        y = lat.coords(self.d)
        _, u, r = fa._int_row_reduce((self.x - sp.eye(n)).tolist())
        prod = np.array((lat.basis * (self.gram_l - self.gram_r) * sp.Matrix(u[r:]).T).tolist(),
                        object)
        mus = []
        for rep in lat.reps:
            q = [Fr(int(t), lat.det) for t in rep @ lat.adj]
            if all(sum(a * b for a, b in zip(q, col, strict=True)).denominator == 1
                   for col in prod.T.tolist()):
                mus.append([int((a + b) * D) for a, b in zip(q, y, strict=True)])
        z = lat.coords([j * t for t in self.h])
        z = [sum(z[i] * int(lat.G[i, t]) for i in range(lat.r)) for t in range(lat.r)]
        assert all((t * D).denominator == 1 for t in z)
        nus = [[int(t * D) for t in z]] * len(mus)
        coef, bos = 1 + 0j, []
        for _ in range(4):
            a1, b1, ph = fa._canon_theta(Fr(1), HALF, True)
            coef *= fa.e2pi(-ph)
            bos.append(("L", "B", 0, a1, b1))
        for t in turn:
            a1, b1, ph = fa._canon_theta(HALF, HALF - t, True)
            coef *= 2 * math.sin(math.pi * float(t)) * fa.e2pi(ph)
            bos.append(("R", "B", 0, a1, b1))
        out = {}
        for (al, be), sgn in (((0, 0), 1), ((0, HALF), -1), ((HALF, 0), -1), ((HALF, HALF), -1)):
            c, fac = coef * 0.5 * sgn, []
            for i in range(4):
                a1, b1, ph = fa._canon_theta(Fr(al), Fr(be) - j * VT[i], False)
                c *= fa.e2pi(-ph)
                fac.append(("R", "F", i, a1, b1))
            key = (4 - 14, len(turn) - nneg - 4, tuple(sorted(bos)) + tuple(fac))
            out[key] = fa._add(out.get(key), fa.LatVec(lat, D, mus, nus, [c] * len(mus)).canon())
        return out

    def word(self, g, k):
        for j in (3, 1):
            start = ((0, 1), (j, 0))
            seen, todo = {start: ""}, [start]
            while todo:
                new = []
                for x, y in todo:
                    if (x, y) == (g, k):
                        return j, seen[x, y]
                    xy = (x[0] + y[0]) % 6, (x[1] + y[1]) % 2
                    for op, t in (("T", (x, xy)), ("S", (y, (-x[0] % 6, -x[1] % 2)))):
                        if t not in seen:
                            seen[t] = seen[x, y] + op
                            new.append(t)
                todo = new
        raise ValueError((g, k))

    def raw(self, g, k):
        j, w = self.word(g, k)
        if j not in self.seeds:
            self.seeds[j] = self.seed(j)
        z = self.seeds[j]
        for op in w:
            z = fa.Orbifold.apply(z, op)
        return z, j

    def pair_z(self, g, k):
        u, i, j = self.cyclic(g, k)
        o = self.engine(u)
        z = o.Z(i, j)
        o._z.clear()
        return z

    def expand(self, g, k, below=False):
        """(coefficients without lambda, j or None); nothing is cached."""
        z, j = (self.pair_z(g, k), None) if self.cyclic(g, k) else self.raw(g, k)
        out = Labelled(self, z).expand(0, 0, below=below)
        self.cache.clear()
        return out, j

    def numbers(self):
        """The two sets {j: lambda_j}, from up to 60 states of the sector x that must all agree."""
        if self.lam is None:
            g = (0, 1)
            one = Labelled(self, self.pair_z(g, (0, 0))).expand(0, 0)
            two = Labelled(self, self.pair_z(g, (2, 0))).expand(0, 0)
            new = {j: Labelled(self, self.raw(g, (j, 0))[0]).expand(0, 0) for j in (1, 3)}
            ok = [k for k, c in one.items() if abs(abs(c) - 1) < 1e-6
                  and all(abs(abs(x.get(k, 0)) - 1) < 1e-6 for x in (two, *new.values()))]
            assert ok, "no non-degenerate state"
            found = {}
            for key in ok[:60]:
                e = np.sqrt(complex(two[key] / one[key]))
                sol = [{j: (s * e) ** j * one[key] / new[j][key] for j in new} for s in (1, -1)]
                tag = frozenset(tuple((round(x.real, 4) + 0.0, round(x.imag, 4) + 0.0)
                                      for x in r.values()) for r in sol)
                found.setdefault(tag, sol)
            assert len(found) == 1, "the two solutions depend on the state"
            self.lam = next(iter(found.values()))
        return self.lam

    def sector(self, g, below=False):
        """[states for torsion 0, states for torsion 1]: {(charge, r, p_L^2/2): number}."""
        acc = [defaultdict(complex), defaultdict(complex)]
        for k in SECTORS:
            x, j = self.expand(g, k, below)
            for key, c in x.items():
                if not below:
                    ch, pl2, r = key
                    key = ch, r, pl2
                    c = -c if r[0].denominator == 2 else c
                for t in (0, 1):
                    acc[t][key] += c / 12 * (1 if j is None else self.numbers()[t][j])
        res = []
        for ac in acc:
            out = {}
            for k, c in ac.items():
                n = round(abs(c.real)) if below else round(c.real)
                assert abs((abs(c) if below else c) - n) < 1e-5 and n >= 0, (g, k, c)
                if n:
                    out[k] = n
            res.append(out)
        return res

    def closure(self):
        worst = 0.0
        for g, k in (((0, 1), (3, 0)), ((3, 1), (0, 1)), ((0, 1), (1, 0)), ((1, 1), (3, 0)),
                     ((2, 1), (1, 0))):
            z, _ = self.raw(g, k)
            for op, t in (("T", (g, ((g[0] + k[0]) % 6, (g[1] + k[1]) % 2))),
                          ("S", (k, (-g[0] % 6, -g[1] % 2)))):
                z2, _ = self.raw(*t)
                worst = max(worst, fa._distance(fa.Orbifold.apply(z, op), z2))
        return worst

    def charges(self, chs):
        gi = np.linalg.inv(np.array(self.common.G.tolist(), float))
        x = np.array([[float(t) for t in c] for c in chs]).reshape(-1, self.common.r)
        return sc.euclid(sc.proj(x @ gi @ self.base))


def key(q):
    return tuple(np.round(q, 4) + 0.0)


def compare(m, spec, model):
    """{sector: (states in the engine, sum of |differences|)} for charged states, helicity 1/2,
    -1/2 and 1. Left and right are named oppositely in the two programs."""
    out = {}
    for g, st in spec.items():
        eng, idx = Counter(), Counter()
        ks = list(st)
        qs = m.charges([k[0] for k in ks])
        for k, q in zip(ks, qs, strict=True):
            if any(k[0]) and abs(k[1][0]) in (HALF, 1) and not (k[1][0] == -1):
                eng[key(q), float(k[1][0])] += st[k]
        for s in (0.5, -0.5, 1.0):
            q, n = model.states(g[1], g[0], s)
            for x, y in zip(sc.euclid(q), n, strict=True):
                if y and np.abs(x).max() > 1e-6:
                    idx[key(x), s if s == 1 else -s] += y
        out[g] = sum(eng.values()), sum(abs(eng[k] - idx[k]) for k in {*eng, *idx})
    return out


def report(row, tach=True):
    d, h = (np.array(row[k]) / 216 for k in ("216 d", "216 h"))
    dl = None if not row.get("216 delta") else np.array(row["216 delta"]) / 216
    t0, m = time.time(), Model(row["case"], d, h, dl)
    mine = [zr.Model(row["case"], d, h, k, dl) for k in (0, 1)]
    zero = (Fr(0),) * m.common.r
    ne, size, diff = [Counter(), Counter()], [{}, {}], {}
    tac = [0, 0]
    for g in SHOWN:
        for t, st in enumerate(m.sector(g)):
            for k in (0, 1):
                size[t][str(g)], diff[t, k, g] = compare(m, {g: st}, mine[k])[g]
            for (c, r, p2), n in st.items():
                if c == zero and r[0] == 1:
                    ne[t][f"{g} vector"] += n
                if c == zero and r[0] == HALF and p2 == 0 and sum(
                        a * b for a, b in zip(r, VT, strict=True)).denominator == 1:
                    ne[t][f"{g} fermion, r.v integer"] += n
        if tach:
            for t, st in enumerate(m.sector(g, True)):
                tac[t] += sum(st.values())
        print("  sector", g, round(time.time() - t0), "s", flush=True)
    out = {"states with helicity 1, 1/2, -1/2 by sector, torsion 0, 1": size,
           "sum |engine t - index k|": {
               f"{t} {k}": [diff[t, k, g] for g in SHOWN] for t in (0, 1) for k in (0, 1)},
           "neutral": ne, "tachyons": tac if tach else None, "closure": m.closure(),
           "seconds": round(time.time() - t0)}
    print(json.dumps(out), flush=True)
    return out


if __name__ == "__main__":
    rows = json.load(open(sys.argv[1], encoding="utf8"))
    pick = [a for a in sys.argv[2:] if a != "notach"]
    for i in map(int, pick or range(len(rows))):
        print("row", i, rows[i]["case"], flush=True)
        report(rows[i], "notach" not in sys.argv)
