"""Exact spectrum of the Z6-I x Z3 orbifolds with right part A2^3 (task a2cubed): second method.

The engine with two commuting rotations of z3xz6_engine.py (branch local-z3xz6), moved to the
lattices of
a2cubed_lattices.py: theta now rotates the right planes by (1/6, 1/6, -1/3), phi by (1/3, -1/3,
0), and the
square of the lift of nu may be e(p.chi). Cyclic pairs come from front_a3.Orbifold, the other
pairs from
seeds Z(phi, theta^j) times numbers lambda_j fixed by the operator algebra up to the discrete
torsion.
Only the lattice and the shifts are shared with a2cubed_index.py. For odd n (reversed left signs)
the last reversed real boson is a factor of its own, sqrt(eta/theta_j) times sqrt(2) (class
Cyclic, `half_*`).
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE CASE_NUMBER SEED
"""

import gc
import json
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa

HALF = Fr(1, 2)
V = {"a": (Fr(0), Fr(1, 6), Fr(1, 6), Fr(-1, 3)), "b": (Fr(0), Fr(1, 3), Fr(-1, 3), Fr(0))}
ROT = sp.Matrix([[0, 1], [-1, -1]])  # 120 degrees


def rational(x, den=432):
    m = np.round(np.array(x, float) * den)
    assert np.abs(m - np.array(x, float) * den).max() < 1e-4
    return sp.Matrix(m.astype(int).tolist()) / den


# One real reversed boson: sqrt(eta/theta[al, be]), stored as a boson factor with its
# characteristics + MARK.
# The square roots are the ones positive on the imaginary axis: S has no phase, T the phase of the
# leading power of q.
MARK = 10
LONE = ("L", "B", 9, MARK + HALF, Fr(MARK))  # theta_2: the reflection inserted, no shift
_inv, _ft, _fs = fa.inv_theta_series, fa._factor_T, fa._factor_S


def half_inv(al, be, cut):
    if al < MARK:
        return _inv(al, be, cut)
    al, be = al - MARK, be - MARK
    lead = Fr(-1, 24) if al else Fr(1, 48)
    out = {lead: 2**-0.5 if al else 1.0}
    step, sign = Fr(1) if al else HALF, -1 if be else 1  # prod 1 / (1 + sign q^m)
    while lead + step <= cut:
        out = fa._mul(out, fa._geom(sign, step, cut, lead), cut)
        step += 1
    return out


def half_T(f):
    if f[3] < MARK:
        return _ft(f)
    al, be = f[3] - MARK, f[4] - MARK
    new = f[:3] + ((f[3], f[4]) if al else (f[3], MARK + HALF - be))
    return new, Fr(-1, 24) if al else Fr(1, 48)


def half_S(f):
    if f[3] < MARK:
        return _fs(f)
    return f[:3] + (f[4], f[3]), Fr(0)


fa.inv_theta_series, fa._factor_T, fa._factor_S = half_inv, half_T, half_S


def with_lone(z):
    """Every term times (2 eta / theta_2)^(1/2)."""
    out = {}
    for (el, er, facs), lv in z.items():
        bos = [x for x in facs if x[1] == "B"] + [LONE]
        key = el, er, tuple(sorted(bos)) + tuple(x for x in facs if x[1] == "F")
        out[key] = lv.scaled(2**0.5)
    return out


class Cyclic(fa.Orbifold):
    """fa.Orbifold with an odd number of reversed left signs."""

    def __init__(self, n, gram_l, gram_r, action, h, left, right, v, name=""):
        self.N, self.name = n, name
        self.gram_l, self.gram_r = sp.Matrix(gram_l), sp.Matrix(gram_r)
        self.A, self.h, self.lift_z = sp.Matrix(action), [Fr(x) for x in h], {}
        self.phiL, self.phiR, self.v = list(left), list(right), list(v)
        one = sp.eye(self.A.rows)
        gram = self.gram_l - self.gram_r
        assert self.A * gram * self.A.T == gram and self.A**n == one
        self.lats = {}
        for d in sorted({math.gcd(k, n) for k in range(n)}):
            basis = one
            if d != n and self.A**d != one:
                _, u, r = fa._int_row_reduce((self.A**d - one).tolist())
                basis = sp.Matrix(u[r:])
            lat = fa.Lat(basis, self.gram_l, self.gram_r)
            nl = 22 - (2 * len(self.phiL) + 1 if d % 2 else 0)
            nr = 6 - 2 * sum(1 for p in self.phiR if (d * p) % 1)
            assert lat.signature == (nl, nr), (d, lat.signature, nl, nr)
            self.lats[d] = lat
        self.I = self.lats[1]
        hv = sp.Matrix([self.h])
        assert hv * self.A == hv and (hv * self.gram_r * hv.T)[0] == 0
        self._z = {}
        self._D = {d: 6 * n * lat.expo for d, lat in self.lats.items()}

    def untwisted(self, b):
        z = super().untwisted(b)
        return with_lone(z) if b % 2 else z


class Labelled(fa.Orbifold):
    """expand() of a given Z, with the charges of a common invariant lattice."""

    def __init__(self, parent, z):
        self.gram_l, self.gram_r, self.I = parent.gram_l, parent.gram_r, parent.common
        self.z, self._vec_cache = z, parent.cache

    def Z(self, a, b):
        return self.z


class Model:
    def __init__(self, lat, h, s, choice=0):
        self.lat, self.n = lat, lat.n
        c = sp.Matrix(al.A2.tolist())
        w = c.inv().row(0)
        rows = [list(r) + [0] * 6 for r in rational(lat.L).tolist()]
        rows += [[0] * 22 + list(r) for r in sp.eye(6).tolist()]
        for i in range(3):
            right = [0] * 6
            right[2 * i : 2 * i + 2] = list(w)
            rows.append(list(rational([lat.R[i]]).row(0)) + right)
        den = 432
        b = al.lattice_basis([[int(den * x) for x in r] for r in rows])
        coords = sp.Matrix(b.tolist()) / den
        coords = (
            sp.Matrix(
                fa._lll(
                    np.array(
                        (
                            coords
                            * sp.diag(sp.Matrix(np.round(lat.gram).astype(int).tolist()), c, c, c)
                            * coords.T
                        ).tolist(),
                        float,
                    )
                ).tolist()
            )
            * coords
        )
        form = sp.diag(sp.Matrix(np.round(lat.gram).astype(int).tolist()), -c, -c, -c)
        gram = coords * form * coords.T
        assert coords.rows == 28 and abs(gram.det()) == 1
        assert all(x.is_integer for x in gram) and all(gram[i, i] % 2 == 0 for i in range(28))
        self.coords, self.form = coords, form
        inv = form * coords.T * gram.inv()
        nu = sp.Matrix(lat.nu.tolist())
        r2 = ROT * ROT

        def act(left, right):
            x = coords * sp.diag(left, right) * inv
            assert all(y.is_integer for y in x)
            return x

        self.A = {
            "a": act(nu, sp.diag(-r2, -r2, r2)),
            "b": act(sp.eye(22), sp.diag(ROT, r2, sp.eye(2))),
        }
        assert self.A["a"] * self.A["b"] == self.A["b"] * self.A["a"]

        def shift(x):
            amb = sp.Matrix([list(rational([x]).row(0)) + [0] * 6])
            co = amb * inv
            assert (co * coords - amb).is_zero_matrix
            return list(co)

        self.h = {"a": shift(h), "b": shift(s)}
        self.chi = shift(lat.chi)
        self.gram_l = coords * sp.diag(form[:22, :22], sp.zeros(6)) * coords.T
        self.gram_r = coords * sp.diag(sp.zeros(22), -form[22:, 22:]) * coords.T
        self.cyc, self.cache, self.single = {}, {}, {}
        self.common = self.engine((1, 0)).I
        self.base = np.array((self.common.basis * coords).tolist(), float)[:, :22]
        self.choice, self.seeds, self.lam = choice, {}, None
        self.lean = False  # True: keep no expansions, and few lists of vectors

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
            left = [HALF] * (self.n // 2)
            self.cyc[u] = (Cyclic if self.n % 2 else fa.Orbifold)(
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
            if any(self.chi):  # the square of the lift of nu is e(p.chi)
                for d in (2, 6):
                    lat = self.cyc[u].lats[d]
                    y = lat.coords(self.chi)
                    self.cyc[u].lift_z[d] = [
                        sum(y[i] * int(lat.G[i, k]) for i in range(lat.r)) % 1 for k in range(lat.r)
                    ]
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
        left = self.n // 2 if j % 2 else 0
        assert lat.signature == (22 - self.n * (j % 2), 0), lat.signature
        D = 36 * lat.expo
        y = lat.coords(self.h["b"])
        # (Gamma^phi)* + s fixed by theta^j: classes x of the dual of lat, integral on Gamma^phi
        _, u, r = fa._int_row_reduce((self.A["b"] - sp.eye(n)).tolist())
        gphi = sp.Matrix(u[r:])
        prod = np.array((lat.basis * (self.gram_l - self.gram_r) * gphi.T).tolist(), object)
        mus, char = [], []
        amb = np.array((lat.basis * self.coords).tolist(), float)[:, :22]
        for rep in lat.reps:
            x = [Fr(int(t), lat.det) for t in rep @ lat.adj]
            if all(
                sum(a_ * b_ for a_, b_ in zip(x, col, strict=True)).denominator == 1
                for col in prod.T.tolist()
            ):
                mus.append([int((a_ + b_) * D) for a_, b_ in zip(x, y, strict=True)])
                # theta^j, j even, rotates planes 1 and 2 by j/2 and -j/2 times the angle of phi:
                # on the ground state of class c_i it is that power of e(c_i^2 / 3) (T of one plane)
                cl = self.lat.cls(np.array([float(t) for t in x])[None] @ amb)[0]
                k = 0 if j % 2 else j // 2
                char.append(fa.e2pi(Fr(int(k * (cl[0] ** 2 - cl[1] ** 2)), 3)))
        z = lat.coords([j * x + (j // 2) * y for x, y in zip(self.h["a"], self.chi, strict=True)])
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
        for (aa, bb), sgn in (((0, 0), 1), ((0, HALF), -1), ((HALF, 0), -1), ((HALF, HALF), -1)):
            c, fac = coef * 0.5 * sgn, []
            for i in range(4):
                a1, b1, ph = fa._canon_theta(Fr(aa) - vg[i], Fr(bb) - vk[i], False)
                c *= fa.e2pi(-ph)
                fac.append(("R", "F", i, a1, b1))
            key = (left - lat.r, 3 - 4, tuple(sorted(bos)) + tuple(fac))
            out[key] = fa._add(
                out.get(key), fa.LatVec(lat, D, mus, nus, [c * t for t in char]).canon()
            )
        return with_lone(out) if j % 2 and self.n % 2 else out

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
            x = Labelled(self, z).expand(0, 0, below=below), j
            if self.lean:
                if al.memory() > 180:
                    self.cache.clear()
                    gc.collect()
                al.guard(300)
            else:
                self.single[g, k, below] = x
        else:
            x = self.single[g, k, below]
        x, j = x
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


def spectrum(m, below=False, stream=False):
    """Sectors of one of each pair g, g^-1 (CPT gives the other). `stream`: forget the expansions
    of a
    sector when it is done, and the lists of vectors when memory grows."""
    out, m.lean = {}, stream
    for g in SECTORS:
        if PAIRED[g] in out and PAIRED[g] != g:
            continue
        out[g] = m.sector(g, below)
    m.lean = False
    return out


def torsion(m, lat, h, s, kappa):
    """The engine's torsion choice that agrees with kappa of the index in the sector phi."""
    q, n = ai.Index(lat, h, s, kappa).sector((0, 1), 0)
    mine = signed(lat, q, n)
    good = []
    for m.choice in range(3):
        c = Counter()
        for (ch, r, _), k in m.sector((0, 1)).items():
            if abs(r[0]) == HALF:
                c[ch] += k * (1 if r[0] < 0 else -1)
        e = signed(lat, charges(m, list(c)), list(c.values()))
        if any(all(e.get(k, 0) == x * mine.get(k, 0) for k in {*e, *mine}) for x in (1, -1)):
            good.append(m.choice)
    m.single.clear()
    return good


def signed(lat, q, n):
    y = np.round(72 * lat.ip(q, lat.I)).astype(int)
    c = Counter()
    for x, k in zip(y.tolist(), n, strict=True):
        c[tuple(x)] += k
    return {x: round(k) for x, k in c.items() if round(k) and any(x)}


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
    """Charges as vectors of I x Q (22 simple-root coordinates)."""
    gi = np.linalg.inv(np.array(m.common.G.tolist(), float))
    return np.array([[float(t) for t in c] for c in chs]) @ gi @ m.base


def compare(lat, h, s, choice=None, tach=False, closure=True, m=None):
    """Engine against index for the three torsions; one dictionary for each."""
    t0 = time.time()
    m = m or Model(lat, h, s)
    index = [ai.merged(lat, *ai.Index(lat, h, s, k).net()) for k in range(3)]
    out = []
    for ch in range(3) if choice is None else (choice,):
        m.choice = ch
        spec = spectrum(m, stream=choice is not None)
        weyl, _ = fermions(spec)
        q = charges(m, list(weyl))
        net = ai.merged(lat, q, np.array(list(weyl.values()), float))
        diff = [
            min(sum(abs(net.get(k, 0) - x * d.get(k, 0)) for k in {*net, *d}) for x in (1, -1))
            for d in index
        ]
        vec = Counter()
        for g, st in spec.items():
            two = 1 if PAIRED[g] == g else 2
            for (c, r, _), k in st.items():
                if r[0] == 1 and not any(r[1:]):
                    vec["charged" if any(c) else "neutral"] += k * two
        zero = tuple(Fr(0) for _ in range(m.common.r))
        st = spec[0, 0]
        cart = sum(k for (c, r, p2), k in st.items() if c == zero and r[0] == 1 and p2 == 0)
        gau = sum(
            k
            for (c, r, p2), k in st.items()
            if c == zero and r[0] == HALF and p2 == 0 and len(set(r[1:])) == 1
        )
        res = {
            "torsion choice": ch,
            "left-handed Weyl fermions": sum(weyl.values()),
            "vectors": dict(vec),
            "charged vectors of the index code": len(ai.Index(lat, h, s).roots()),
            "engine minus index, kappa = 0, 1, 2": diff,
            "net charges": len(net),
            "N": str(Fr(gau, cart)),
        }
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
        res["seconds"], res["MB"] = round(time.time() - t0), round(al.memory())
        out.append((res, spec, weyl, m))
        print(json.dumps(res), flush=True)
        al.guard(300)
    return out


if __name__ == "__main__":
    lats = list(al.cases().values())
    la = lats[int(sys.argv[1])]
    print(la.kinds, "n =", la.n, "det I =", la.detI, "chi^2 =", float(la.ip(la.chi, la.chi)))
    hh, ss = ai.random_shifts(la, np.random.default_rng(int(sys.argv[2])))
    print("s.chi mod 1 =", round(float(la.ip(ss, la.chi)) % 1, 3))
    compare(la, hh, ss)
