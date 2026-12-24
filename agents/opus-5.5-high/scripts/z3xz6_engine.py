"""Exact spectrum of a Z3 x Z6 orbifold with two commuting rotations (task z3xz6): second method.

Group {theta^a phi^b}, a mod 6, b mod 3, of z3xz6_index.py on the Narain lattice Gamma(22, 6) of
e6_next_class.model with right rotations theta_R = w (1/3, 1/3, -2/3), phi_R (0, 1/3, -1/3) in
W(E6).
Every Z(g, k) on a pair that generates a cyclic group <u> comes from the cyclic engine
front_a3.Orbifold of
u: four engines of order 6. The other pairs form four SL(2, Z) orbits with seeds Z(phi, theta^j), j
= 1, 2, 4, 5:
right oscillators of the two twists, times the lattice sum over (Gamma^phi)* + s fixed by theta^j,
times one
number lambda_j. theta must act on each state of the sector phi with a sixth root of unity, and its
cube is known from the cyclic pair (phi, theta^3): that leaves three choices, the discrete torsion.
Nothing is taken from z3xz6_index.py. Checks: all multiplicities are non-negative integers; T and S
closure of the new orbits (`closure`); then N, tachyons, all the vectors, anomalies.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE LOG [row ...]   rows of z3xz6_scan.py
"""

import json
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_next_class as nc
import e6_z6i_scan as sc
import numpy as np
import sympy as sp
import z3xz6_index as zx

from strings4d import front_a3 as fa
from strings4d import niemeier_e6 as ne

HALF = Fr(1, 2)
V = {"a": (Fr(0), Fr(1, 3), Fr(1, 3), Fr(-2, 3)), "b": (Fr(0), Fr(0), Fr(1, 3), Fr(-1, 3))}
DATA = Path(__file__).parents[1] / "data/z3xz6.json"


class Labelled(fa.Orbifold):
    """expand() of a given Z, with the charges of a common invariant lattice."""

    def __init__(self, parent, z):
        self.gram_l, self.gram_r, self.I = parent.gram_l, parent.gram_r, parent.common
        self.z, self._vec_cache = z, parent.cache

    def Z(self, a, b):
        return self.z


class Model:
    def __init__(self, case, h, s, choice=0, delta=None):
        m = nc.model(case)
        self.case = case
        if delta is not None and any(delta):
            from e6_z6i_models import Quotient

            q = Quotient(m, np.round(216 * np.array(delta)).astype(int).tolist(), 2)
            coords, form, gram = q.coords, q.form, q.gram
        else:
            coords, form, gram = m.coords, m.form, m.gram
        self.coords, self.form = coords, form
        w = np.array(ne.weyl_class("C3C6C6").tolist(), int)
        phi = np.array(json.loads(DATA.read_text())["right"]["phi for Z3"])
        inv = form * coords.T * gram.inv()

        def act(left, right):
            x = coords * sp.diag(left, sp.Matrix(right.tolist())) * inv
            assert all(y.is_integer for y in x)
            return x

        self.A = {"a": act(m.element, w @ w), "b": act(sp.eye(24), phi)}
        assert self.A["a"] * self.A["b"] == self.A["b"] * self.A["a"]

        def shift(x):
            amb = sp.Matrix([[sp.Rational(round(216 * float(y)), 216) for y in x] + [0] * 6])
            co = amb * inv
            assert (co * coords - amb).is_zero_matrix
            return list(co)

        self.h = {"a": shift(h), "b": shift(s)}
        self.gram_l = coords * sp.diag(form[:24, :24], sp.zeros(6)) * coords.T
        self.gram_r = coords * sp.diag(sp.zeros(24), -form[24:, 24:]) * coords.T
        self.cyc, self.cache, self.single = {}, {}, {}
        self.common = self.engine((1, 0)).I
        self.base = np.array((self.common.basis * coords).tolist(), float)[:, :24]
        self.choice, self.seeds, self.lam = choice, {}, None

    # ------------------------------------------------------------ cyclic pairs
    def power(self, g):
        return self.A["a"] ** g[0] * self.A["b"] ** g[1]

    def shift(self, g):
        return [g[0] * x + g[1] * y for x, y in zip(self.h["a"], self.h["b"], strict=True)]

    def twist(self, g):
        return [g[0] * x + g[1] * y for x, y in zip(V["a"], V["b"], strict=True)]

    def engine(self, u):
        if u not in self.cyc:
            v = self.twist(u)
            left = [HALF] * 4 if u[0] % 2 else []
            self.cyc[u] = fa.Orbifold(
                6,
                self.gram_l,
                self.gram_r,
                self.power(u),
                self.shift(u),
                left,
                [x % 1 for x in v[1:]],
                v,
                name=str(u),
            )
        return self.cyc[u]

    @staticmethod
    def cyclic(g, k):
        for u in ((1, 0), (1, 1), (1, 2), (3, 1)):
            p = {(u[0] * i % 6, u[1] * i % 3): i for i in range(6)}
            if g in p and k in p:
                return u, p[g], p[k]
        return None

    # ------------------------------------------------------------ the other pairs
    def seed(self, j):
        """Z(phi, theta^j) without the number lambda_j."""
        a = self.A["a"] ** j
        n = self.A["a"].rows
        m = sp.Matrix.hstack(self.A["b"] - sp.eye(n), a - sp.eye(n))
        _, u, r = fa._int_row_reduce(m.tolist())
        lat = fa.Lat(sp.Matrix(u[r:]), self.gram_l, self.gram_r)
        left = 4 if j % 2 else 0
        assert lat.signature == (22 - 2 * left, 0), lat.signature
        D = 36 * lat.expo
        y = lat.coords(self.h["b"])
        # (Gamma^phi)* + s fixed by theta^j: classes x of the dual of lat, integral on Gamma^phi
        _, u, r = fa._int_row_reduce((self.A["b"] - sp.eye(n)).tolist())
        gphi = sp.Matrix(u[r:])
        prod = np.array((lat.basis * (self.gram_l - self.gram_r) * gphi.T).tolist(), object)
        mus = []
        for rep in lat.reps:
            x = [Fr(int(t), lat.det) for t in rep @ lat.adj]
            if all(
                sum(a_ * b_ for a_, b_ in zip(x, col, strict=True)).denominator == 1
                for col in prod.T.tolist()
            ):
                mus.append([int((a_ + b_) * D) for a_, b_ in zip(x, y, strict=True)])
        z = lat.coords([j * x for x in self.h["a"]])
        z = [sum(z[i] * int(lat.G[i, t]) for i in range(lat.r)) for t in range(lat.r)]
        assert all((x * D).denominator == 1 for x in z)
        nus = [[int(x * D) for x in z]] * len(mus)
        vg, vk = self.twist((0, 1)), self.twist((j, 0))
        coef, bos = 1 + 0j, []
        for _ in range(left):
            a1, b1, ph = fa._canon_theta(HALF, Fr(1), True)
            coef *= -2 * math.sin(math.pi / 2) * fa.e2pi(-ph)
            bos.append(("L", "B", 0, a1, b1))
        for pg, pk in zip(vg[1:], vk[1:], strict=True):
            a1, b1, ph = fa._canon_theta(HALF - pg, HALF - pk, True)
            coef *= fa.e2pi(ph)
            if pg % 1 == 0:
                coef *= 2 * math.sin(math.pi * float(pk))
            bos.append(("R", "B", 0, a1, b1))
        out = {}
        for (al, be), sgn in (((0, 0), 1), ((0, HALF), -1), ((HALF, 0), -1), ((HALF, HALF), -1)):
            c, fac = coef * 0.5 * sgn, []
            for i in range(4):
                a1, b1, ph = fa._canon_theta(Fr(al) - vg[i], Fr(be) - vk[i], False)
                c *= fa.e2pi(-ph)
                fac.append(("R", "F", i, a1, b1))
            key = (left - lat.r, 3 - 4, tuple(sorted(bos)) + tuple(fac))
            out[key] = fa._add(out.get(key), fa.LatVec(lat, D, mus, nus, [c] * len(mus)).canon())
        return out

    def word(self, g, k):
        """(j, word) with (phi, theta^j) word = (g, k)."""
        for j in (4, 2, 1, 5):
            start = ((0, 1), (j, 0))
            seen, todo = {start: ""}, [start]
            while todo:
                new = []
                for x, y in todo:
                    if (x, y) == (g, k):
                        return j, seen[x, y]
                    xy = (x[0] + y[0]) % 6, (x[1] + y[1]) % 3
                    for op, t in (("T", (x, xy)), ("S", (y, (-x[0] % 6, -x[1] % 3)))):
                        if t not in seen:
                            seen[t] = seen[x, y] + op
                            new.append(t)
                todo = new
        raise ValueError((g, k))

    def raw(self, g, k):
        """(Z(g, k) without lambda, j)."""
        j, w = self.word(g, k)
        if j not in self.seeds:
            self.seeds[j] = self.seed(j)
        z = self.seeds[j]
        for op in w:
            z = fa.Orbifold.apply(z, op)
        return z, j

    def expand(self, g, k, below=False):
        """Z(g, k) state by state; kept without lambda, so that the three torsions share it."""
        if (g, k, below) not in self.single:
            c = self.cyclic(g, k)
            if c:
                o = self.engine(c[0])
                z, j = o.Z(c[1], c[2]), None
                o._z.clear()
            else:
                z, j = self.raw(g, k)
            self.single[g, k, below] = Labelled(self, z).expand(0, 0, below=below), j
        x, j = self.single[g, k, below]
        lam = 1 if j is None else self.numbers()[self.choice][j]
        return {y: lam * c for y, c in x.items()}

    def numbers(self):
        """The three sets {j: lambda_j}, from non-degenerate states of the sector phi (up to 40, all
        must agree)."""
        if self.lam is None:
            g = (0, 1)
            one = Labelled(self, self.pair_z(g, (0, 0))).expand(0, 0)
            nu = Labelled(self, self.pair_z(g, (3, 0))).expand(0, 0)
            new = {j: Labelled(self, self.raw(g, (j, 0))[0]).expand(0, 0) for j in (1, 2, 4, 5)}
            ok = [
                k
                for k, c in one.items()
                if abs(abs(c) - 1) < 1e-6
                and all(abs(abs(x.get(k, 0)) - 1) < 1e-6 for x in (nu, *new.values()))
            ]
            assert ok, "no non-degenerate state"
            found = {}
            for key in ok[:40]:
                cube = nu[key] / one[key]
                assert abs(cube**2 - 1) < 1e-6
                sol = [
                    {
                        j: ((1 if cube.real > 0 else -1) * fa.e2pi(Fr(t, 3))) ** j
                        * one[key]
                        / new[j][key]
                        for j in new
                    }
                    for t in range(3)
                ]
                tag = frozenset(
                    tuple((round(x.real, 4) + 0.0, round(x.imag, 4) + 0.0) for x in r.values())
                    for r in sol
                )
                found.setdefault(tag, sol)
            assert len(found) == 1, "the three solutions depend on the state"
            self.lam = next(iter(found.values()))
        return self.lam

    def pair_z(self, g, k):
        u, i, j = self.cyclic(g, k)
        return self.engine(u).Z(i, j)

    # ------------------------------------------------------------ spectrum
    def sector(self, g, below=False):
        acc = defaultdict(complex)
        for a in range(6):
            for b in range(3):
                for key, c in self.expand(g, (a, b), below=below).items():
                    if not below:
                        ch, pl2, r = key
                        key = ch, r, pl2
                        c = -c if r[0].denominator == 2 else c
                    acc[key] += c / 18
        out = {}
        for k, c in acc.items():
            n = round(abs(c.real)) if below else round(c.real)
            assert abs((abs(c) if below else c) - n) < 1e-5 and n >= 0, (g, k, c)
            if n:
                out[k] = n
        return out

    def closure(self, pairs):
        worst = 0.0
        for g, k in pairs:
            z, j = self.raw(g, k)
            for op, t in (
                ("T", (g, ((g[0] + k[0]) % 6, (g[1] + k[1]) % 3))),
                ("S", (k, (-g[0] % 6, -g[1] % 3))),
            ):
                z2, j2 = self.raw(*t)
                assert j == j2
                worst = max(worst, fa._distance(fa.Orbifold.apply(z, op), z2))
        return worst


SECTORS = [(a, b) for a in range(6) for b in range(3)]
PAIRED = {g: (-g[0] % 6, -g[1] % 3) for g in SECTORS}


def spectrum(m, below=False):
    """Sectors of one of each pair g, g^-1 (CPT gives the other)."""
    out = {}
    for g in SECTORS:
        if PAIRED[g] in out and PAIRED[g] != g:
            continue
        out[g] = m.sector(g, below)
    return out


def fermions(spec):
    """Left-handed Weyl fermions {charge: number} and by sector; CPT images included."""
    by = {}
    for g, st in spec.items():
        c = Counter()
        for (ch, r, _), n in st.items():
            if r[0] == -HALF:
                c[ch] += n
            elif r[0] == HALF and PAIRED[g] != g:
                c[tuple(-x for x in ch)] += n
        by[g] = c
    return sum(by.values(), Counter()), by


def charges(m, chs):
    gi = np.linalg.inv(np.array(m.common.G.tolist(), float))
    x = np.array([[float(t) for t in c] for c in chs]) @ gi @ m.base
    return sc.euclid(sc.proj(x))


def report(row, choice=None, tach=True, closure=True):
    h, s = (np.array(row[k]) / 216 for k in ("216 h", "216 s"))
    d = None if not row.get("216 delta") else np.array(row["216 delta"]) / 216
    t0 = time.time()
    out = []
    m = Model(row["case"], h, s, 0, d)
    for ch in range(3) if choice is None else (choice,):
        m.choice = ch
        spec = spectrum(m)
        weyl, by = fermions(spec)
        left = [(c, n - weyl.get(tuple(-x for x in c), 0)) for c, n in weyl.items()]
        left = [(c, n) for c, n in left if n > 0]
        q = charges(m, [c for c, _ in left])
        n = np.array([x for _, x in left], float)
        q, n = zx.merge(q, n, m.case)
        net = as_dict(q, n, m.case)
        same = []
        for kappa in range(3):
            q2, n2 = zx.Model(m.case, h, s, kappa, d).net()
            e = as_dict(q2, n2, m.case)
            same.append(
                int(
                    min(
                        sum(abs(net.get(k, 0) - x * e.get(k, 0)) for k in {*net, *e})
                        for x in (1, -1)
                    )
                )
            )  # the total sign is a convention
        vec = Counter()
        for g, st in spec.items():
            two = 1 if PAIRED[g] == g else 2
            for (c, r, _), k in st.items():
                if r[0] == 1 and not any(r[1:]):
                    vec["charged" if any(c) else "neutral"] += k * two
        res = {
            "torsion choice": ch,
            "Weyl fermions, left-handed": sum(weyl.values()),
            "vectors": dict(vec),
            "net": int(n.sum()),
            "engine minus index, kappa = 0, 1, 2": same,
            "Green-Schwarz defect": float(zx.gs(m.case, q, n)),
        }
        # gaugino count: neutral untwisted fermions of the invariant supercharge
        st = spec[0, 0]
        zero = tuple(Fr(0) for _ in range(m.common.r))
        g1 = sum(
            k
            for (c, r, p2), k in st.items()
            if c == zero and r[0] == HALF and p2 == 0 and len(set(r[1:])) == 1
        )
        cart = sum(k for (c, r, p2), k in st.items() if c == zero and r[0] == 1 and p2 == 0)
        res["N"] = str(Fr(g1, cart))
        if closure and ch == 0:
            res["closure defect"] = m.closure(
                [
                    ((0, 1), (4, 0)),
                    ((4, 1), (0, 2)),
                    ((0, 1), (1, 0)),
                    ((3, 1), (1, 0)),
                    ((1, 2), (4, 1)),
                ]
            )
        if tach:
            res["tachyons"] = sum(
                sum(v.values()) * (1 if PAIRED[g] == g else 2) for g, v in spectrum(m, True).items()
            )
        res["seconds"] = round(time.time() - t0)
        out.append((res, spec, weyl, by, q, n))
        print(json.dumps(res), flush=True)
    return out


def as_dict(q, n, case):
    y = np.round(72 * q @ zx.basis(case).T).astype(int)
    out = {}
    for x, k in zip(y.tolist(), n, strict=True):
        x = tuple(x)
        z = tuple(-t for t in x)
        out[max(x, z)] = k if x > z else -k
    return out


if __name__ == "__main__":
    rows = [json.loads(x) for x in open(sys.argv[1], encoding="utf8")]
    for i in map(int, sys.argv[2:]):
        print(
            i, rows[i]["case"], rows[i]["families"], rows[i]["group"], rows[i]["kappa"], flush=True
        )
        report(rows[i])
