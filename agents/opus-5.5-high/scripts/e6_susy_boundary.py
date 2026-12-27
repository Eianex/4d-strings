"""The supersymmetric parent of model 610 and its vacuum energy near the supersymmetric boundary.

Notation of e6_region_610.py: n = null vector of N* with n - delta in Gamma, y_n -> 0 at the
boundary, alpha' m_gravitino^2 = 2 y_n^2.

`Parent`   Gamma' = Gamma_0 + Z n, Gamma_0 = {p in Gamma: p.delta integer}: even, unimodular, theta
           acts on it. Model 610 = (Z6-II orbifold of Gamma' with shift h)/g',
           g' = (-1)^F e(p.(c + s)), c in I' (x) Q, s in N' (x) Q, 2c in I'*, c not in I'*,
           n.s = 1/2 mod 1. The reflections theta and theta g' have shifts h and h + c.
           `--parent NAME` computes both supersymmetric spectra (2 min) and compares them with the
           stored spectrum of 610 at the same point.
`Bulk`     N' = U + K(2), K = U + E6 even of signature (7, 1) and determinant -3; the vectors of
           N* orthogonal to n, modulo n, are K*(1/2). Near the boundary
               I = kappa y_n^4 Neff,  Neff = 44 + sum_q m(q) C(alpha.q),  kappa = 248 zeta(5)
               Gamma(5/2) pi^(-5/2),  C(a) = sum_(k odd) cos(pi k a)/k^5 / sum_(k odd) 1/k^5,
           q in K*, q^2 = 2 or 4/3, orthogonal to the timelike t of the 5D theory; m(q) is the net
           multiplicity at level zero, a function on K*/2K.
`States`   chambers of the reflection group of K (diagram T(3,3,4)) modulo 2K, with the positions of
           the roots of SU(3)_c x SU(2)_w.
`faces`    all the (t, alpha) up to duality with SU(3)_c x SU(2)_w unbroken and alpha.q integer
           (`--faces`, 6 min). H = sum_q m(q) C(alpha.q) q (x) q is the matrix of second
           derivatives of V in t and alpha (positive factors apart). Zeros of Neff are checked with
           the one-loop integral; `--spectrum FACE` gives the exact spectrum of one of them.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/\
e6_susy_boundary.py --cache DIR [--parent gauge|sm] [--orbits] [--faces] [--spectrum FACE]
(DIR as in e6_region_610.py). Without options: the lattices and the leading term.
"""

import argparse
import itertools
import json
import math
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy_orbits as no
import e6_orbit_spectra as es
import e6_orbit_toral as et
import e6_region_610 as rg
import e6_vacuum_moduli as vm
import numpy as np
import sympy as sp
from scipy.special import zeta

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_susy_boundary.json"
KAPPA = 248 * zeta(5) * math.gamma(2.5) * math.pi**-2.5


def reduce_rows(m):
    """(Hermite rows, transformation, rank) of a rational matrix, with its denominator."""
    den = sp.ilcm(*(sp.Rational(x).q for x in m))
    h, u, r = fa._int_row_reduce((den * m).tolist())
    return sp.Matrix(h) / den, sp.Matrix(u), r


def kernel(m):
    _, u, r = reduce_rows(m)
    return u[r:, :]


def whole(m):
    return all(sp.Rational(x).is_integer for x in m)


# ------------------------------------------------------------------ the parent

class Parent:
    def __init__(self, pot, cache):
        self.orb = orb = no.setup(5, cache)["orb"]
        self.form = g = orb.gram_l - orb.gram_r
        one, a = sp.eye(28), orb.A
        d = next(x for x in json.loads(no.DATA.read_text())["models"] if x["index"] == 610)["d"]
        self.delta = sp.Matrix([d]) / 2 * orb.I.basis
        self.n = sp.Matrix([[sp.Rational(int(2 * x), 2) for x in rg.CUSP]]) * pot.mod.basis
        assert whole(self.n - self.delta) and self.ip(self.n, self.n) == 0
        odd = [int(2 * self.ip(one.row(i), self.delta)) % 2 for i in range(28)]
        j = odd.index(1)
        zero = sp.Matrix([2 * one.row(j) if i == j else one.row(i) - odd[i] * one.row(j)
                          for i in range(28)])
        h, _, r = reduce_rows(sp.Matrix.vstack(zero, self.n))
        self.basis = p = h[:r, :]
        gram = p * g * p.T
        assert whole(gram) and gram.det() == 1 and all(gram[i, i] % 2 == 0 for i in range(28))
        self.action = p * a * p.inv()
        assert whole(self.action)
        inv = sum((a**k for k in range(6)), sp.zeros(28)) / 6
        neg = sum(((-1) ** k * a**k for k in range(6)), sp.zeros(28)) / 6
        # a representative v = c + s of the odd coset of Gamma, modulo Gamma'
        v, rest = one.row(j), one - inv - neg
        h, u, r = reduce_rows(p * rest)
        todo, x = -v * rest, sp.zeros(1, 28)
        for i in range(r):
            k = next(k for k in range(28) if h[i, k])
            q = todo[k] / h[i, k]
            todo, x = todo - q * h.row(i), x + q * u.row(i)
        assert whole(x) and not any(todo)
        v = v + x * p
        self.c, self.s = v * inv, v * neg

    def ip(self, x, y):
        return (x * self.form * y.T)[0]

    def orbifold(self, which, orb=None):
        """Z6-II orbifold of Gamma' with shift h + which.c at the point of orb."""
        o, p = orb or self.orb, self.basis
        h = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in o.h]]) + which * self.c
        return fa.Orbifold(6, p * o.gram_l * p.T, p * o.gram_r * p.T, self.action,
                           list(h * p.inv()), o.phiL, o.phiR, o.v)

    def report(self):
        new = self.orbifold(0)
        old = self.orb
        inv = new.I.basis * self.basis
        pair = [self.ip(self.c, inv.row(i)) for i in range(14)]
        print("determinant of the lattice fixed by theta^k (k = 1, 2, 3):",
              [old.lats[k].det for k in (1, 2, 3)], "in 610,",
              [new.lats[k].det for k in (1, 2, 3)], "in the parent")
        print("delta.I integer:", whole(self.delta * self.form * old.I.basis.T),
              "| c.I':", set(sp.Rational(x).q for x in pair), "denominators | c^2 =",
              self.ip(self.c, self.c), "s^2 =", self.ip(self.s, self.s), "s.n =",
              self.ip(self.s, self.n), "delta^2 =", self.ip(self.delta, self.delta))

    def spectra(self, name, pot):
        """[{(a, 2 helicity, 6 q): number}] for h and h + c, charges in the basis of 610."""
        moved, out = rg.moved(self.orb, pot.mod.basis, rg.PLANES[name]), []
        for which in (0, 1):
            new = self.orbifold(which, moved)
            pairs = [(0, 1), (1, 0), (1, 1), (2, 1), (3, 1), (1, 5), (0, 3), (0, 2), (2, 4)]
            print("shift h" + " + c" * which, f"closure {new.closure_defect(pairs):.0e}",
                  "supersymmetries", end=" ", flush=True)
            spec = fa.spectrum(new)
            print(fa.supersymmetries(new, spec), "tachyons", fa.tachyons(new), flush=True)
            b = new.I.basis * self.basis
            conv = vm.num(self.orb.I.basis * self.form * b.T * (b * self.form * b.T).inv())
            acc = Counter()
            for a, st in spec.items():
                for (q, r, _), m in st.items():
                    x = 6 * conv @ np.array([float(t) for t in q])
                    assert abs(x - np.round(x)).max() < 1e-6
                    acc[a, int(2 * r[0]), *np.round(x).astype(int).tolist()] += m
            out.append(acc)
            f = fa.weyl_fermions(spec)
            q = np.array([[float(x) for x in k] for k in f])
            gi = np.linalg.inv(vm.num(b * self.form * b.T))
            print("   Weyl fermions", sum(f.values()), "vectors", sum(
                m for (_, r, *_), m in acc.items() if r == 2), "Green-Schwarz violation",
                f"{no.anomaly(q, np.array(list(f.values())), gi)[1]:.0e}")
            for sec in ((1, 5), (2, 4), (3,), range(6)):
                print("   net left or right (sectors", (*sec,), "):", net(acc, sec))
        return out


def net(acc, sectors):
    """{(l1, l2, lw, 6 Y): net number of helicity +1/2} for the SM group of 610."""
    rows = [[0, 0, r, *q, m] for (a, r, *q), m in acc.items() if a in sectors and r == 1]
    if not rows:
        return {}
    x = rg.multiplets(rows, 1)
    out = {k: v - x.get((k[1], k[0], k[2], -k[3]), 0) for k, v in x.items()}
    return {k: v for k, v in out.items() if v > 0}


def same(rows, parents):
    """610 against its parent, state by state (left/right of the parent reversed for h).

    In the odd sectors the fermions of al = 1 and the scalars of al = 0 are half of the states of
    the parent with h, those of al = 0 and 1 half of the ones with h + c. In the even sectors the
    bosons of al = 0 and the fermions of al = 1 are contained in both parents."""
    c = Counter()
    for a, al, r, *q, m in rows:
        c[a, al, r, *q] += m

    def part(a, al):
        return {(r, *q): m for (b, x, r, *q), m in c.items()
                if b == a and x == (al if r % 2 else 1 - al)}

    def side(a, which):
        s = -1 if which == 0 else 1
        return {(s * r, *q): m for (b, r, *q), m in parents[which].items() if b == a}
    half = all(part(a, 1 - w) == {k: m / 2 for k, m in side(a, w).items()}
               for a in (1, 3) for w in (0, 1))
    inside = all(side(a, w).get(k, 0) >= m for a in (0, 2) for w in (0, 1)
                 for k, m in part(a, 1).items())
    return half, inside


# ------------------------------------------------------------------ the bulk at the boundary

def cosine(a):
    k = np.arange(1, 2001, 2)
    return (np.cos(np.pi * np.outer(np.atleast_1d(a), k)) / k**5).sum(1) / (31 * zeta(5) / 32)


class Bulk:
    def __init__(self, pot):
        self.pot, self.cusp = pot, rg.Cusp(pot)
        self.cusp.sharpen()
        # multiplicities at zero energy are integers: remove the error of the fit
        for off, f in pot.levels.items():
            on = pot.mod.norm + off > -1e-6
            f[on, 3] = np.round(f[on, 3])
        gram = sp.Matrix(pot.mod.gram)
        inv, n = gram.inv(), sp.Matrix([self.cusp.n.tolist()])
        e = kernel(inv * n.T)                                        # N* orthogonal to n
        co = e.T.gauss_jordan_solve(n.T)[0]
        _, u, _ = reduce_rows(co)
        b = u.inv().T * e
        assert b.row(0) in (n, -n)
        lift = b[1:, :]
        dual = 2 * lift * inv * lift.T                               # form of K*
        k = dual.inv()
        assert whole(k) and all(k[i, i] % 2 == 0 for i in range(8)) and k.det() == -3
        simple = self._simple(np.array(k.tolist(), float))
        self.cartan = np.array((sp.Matrix(simple) * k * sp.Matrix(simple).T).tolist(), int)
        # dual basis w_i of the simple roots: q = sum a_i w_i, a_i = q.s_i
        root = sp.Matrix(simple) * k                                 # in the basis of K*
        w = (root * dual).inv().T
        assert whole(w) and (w * dual * root.T) == sp.eye(8)
        self.lift = np.array((w * lift).tolist(), int)               # w_i -> N* (dual coordinates)
        self.ci = np.linalg.inv(self.cartan)
        self.ci3 = np.round(3 * self.ci).astype(int)
        self.pw = 6 ** np.arange(8)
        self._table()
        self.gi = np.array(inv.tolist(), float)
        raw = json.loads(vm.DATA.read_text())["colour_weak_x"]
        base = np.vstack([self.lift, self.cusp.n]).astype(float)
        a = np.round(np.linalg.lstsq(base.T, np.array(raw, float).T, rcond=None)[0].T, 6)
        assert (a @ base == np.array(raw)).all() and not a[:, 8].any()
        self.sm = a[:, :8].astype(int)
        self.base = base

    @staticmethod
    def _simple(k):
        """Vinberg's algorithm for the roots of norm 2, from a generic interior point."""
        rng, (w, v) = np.random.default_rng(1), np.linalg.eigh(k)
        while True:
            y = v[:, 0] * math.sqrt(-w[0]) + .03 * rng.normal(size=8)     # pairings with t
            y /= math.sqrt(-y @ np.linalg.inv(k) @ y)
            x = vm.short(k + 2 * np.outer(y, y), 74.)
            x = x[np.round(np.einsum("ni,ij,nj->n", x, k, x)) == 2]
            h, out = x @ y, []
            for i in np.argsort(h):
                if h[i] > 1e-9 and all(x[i] @ k @ s < 1e-6 for s in out):
                    out.append(x[i])
            if len(out) == 8:
                return np.array(out).tolist()

    def label(self, a):
        return np.searchsorted(self.keys, (np.atleast_2d(a) @ self.ci3 % 6) @ self.pw)

    def _table(self):
        """m(q) on K*/2K, and the simple reflections as permutations of the classes."""
        reps, todo, mod = {}, [np.zeros(8, int)], self.pot.mod
        while todo:
            a = todo.pop()
            k = int((a @ self.ci3 % 6) @ self.pw)
            if k not in reps:
                reps[k] = a
                todo += [a + e for e in np.eye(8, dtype=int)]
        self.keys = np.array(sorted(reps))
        r = np.array([reps[k] for k in self.keys])
        assert len(r) == 768
        c = mod.classes(r @ self.lift)
        # 2K lifts to N: the table does not depend on the representative
        zero = mod.classes(np.zeros((1, 10), int))[0]
        assert (mod.classes(2 * self.cartan @ self.lift) == zero).all()
        self.neutral, self.m = int(self.pot.levels[0][zero, 3]), np.zeros(768, int)
        for off, f in self.pot.levels.items():
            s = np.round(3 * (mod.norm[c] + off)).astype(int)
            on = np.isin(s, (2, 3))                                  # q^2/2 = 2/3 or 1
            self.m[on] = f[c[on], 3]
        self.perm = np.array([self.label(r - r[:, [i]] * self.cartan[i]) for i in range(8)])

    def orthogonal(self, t):
        """q with q^2 = 2 or 4/3 orthogonal to the unit timelike t (pairings with the w_i)."""
        v = vm.short(self.ci + 2 * np.outer(t, t), 2 + 1e-6)
        n = np.einsum("ni,ij,nj->n", v, self.ci, v)
        on = (abs(v @ t) < 1e-6) & ((abs(n - 2) < 1e-6) | (abs(n - 4 / 3) < 1e-6))
        return v[on]

    def neff(self, t, alpha):
        v = self.orthogonal(t)
        return self.neutral + float((self.m[self.label(v)] * cosine(v @ alpha)).sum()), len(v)

    def plane(self, t, alpha, y2):
        """Rational plane of N with y_n^2 = y2: t, alpha = rational pairings with the w_i."""
        b = sp.Matrix(self.base.astype(int).tolist())
        g = sp.Matrix(np.round(self.cusp.gram).astype(int).tolist())
        null = sp.Matrix([self.cusp.n.tolist()]) * g.inv()

        def solve(x):
            return (b.T * (b * b.T).inv() * sp.Matrix(x)).T
        w = solve([*alpha, 1])
        w = w + (-1 / sp.Rational(y2) - (w * g * w.T)[0]) / 2 * null
        x = solve([*t, 0])
        return sp.Matrix.vstack(w, x - (x * g * w.T)[0] * null)

    def point(self, *args):
        return self.cusp.plane(np.array(self.plane(*args).tolist(), float))


# ------------------------------------------------------------------ chambers and faces

class States:
    """Pairs (|m| in the chamber, classes of the simple roots of colour and of the weak root)."""

    def __init__(self, bulk):
        self.bulk, perm = bulk, bulk.perm
        self.back = [np.argsort(p) for p in perm]
        ids, self.sign, table, i = {}, [], [], 0

        def number(s):
            k = np.abs(s).tobytes()
            if k not in ids:
                ids[k] = len(self.sign)
                self.sign.append(s)
            return ids[k]
        number(bulk.m.astype(np.int8))
        while i < len(self.sign):
            table.append([number(self.sign[i][p]) for p in perm])
            i += 1
        self.table, self.sign = np.array(table), np.array(self.sign)
        g = bulk.sm @ bulk.ci @ bulk.sm.T
        lab, weak = bulk.label(bulk.sm), (abs(g) > 1e-6).sum(1) == 2
        self.sm = set(lab.tolist())
        colour = sorted(set(lab[~weak].tolist()))[:2]
        now = np.array([[0, *colour, lab[weak][0]]])
        seen, layers = self.code(now), [now]
        while len(now):
            new = np.concatenate([self.step(now, i) for i in range(8)])
            e, u = np.unique(self.code(new), return_index=True)
            u = u[~np.isin(e, seen)]
            now = new[u]
            seen = np.union1d(seen, e)
            layers.append(now)
        self.all = np.concatenate(layers)
        self.order = np.argsort(self.code(self.all))
        self.codes = self.code(self.all)[self.order]

    def step(self, x, i):
        c = np.sort(self.back[i][x[:, 1:3]], axis=1)
        return np.c_[self.table[x[:, 0], i], c, self.back[i][x[:, 3]]]

    @staticmethod
    def code(x):
        return ((x[:, 0] * 768 + x[:, 1]) * 768 + x[:, 2]) * 768 + x[:, 3]

    def weyl(self, pos):
        """A with (actual q) = (q in the chamber) A for the state number pos."""
        a, word = np.eye(8, dtype=int), []
        while pos:
            near = [self.order[np.searchsorted(self.codes, self.code(self.step(
                self.all[[pos]], i)))][0] for i in range(8)]
            i = int(np.argmin(near))
            assert near[i] < pos
            word.append(i)
            pos = near[i]
        for i in reversed(word):
            r = np.eye(8, dtype=int)
            r[i] -= self.bulk.cartan[i]
            a = r @ a
        return a


def roots_of(bulk, face):
    """(q, q^2, orthonormal components) in the span of the simple roots of a face."""
    ci = np.linalg.inv(bulk.cartan[np.ix_(face, face)])
    a = vm.short(ci, 2 + 1e-6) @ ci @ bulk.cartan[list(face)]
    a = np.round(a[abs(a - np.round(a)).max(1) < 1e-6]).astype(int)
    n = np.einsum("ni,ij,nj->n", a, bulk.ci, a)
    on = (abs(n - 2) < 1e-6) | (abs(n - 4 / 3) < 1e-6)
    return a[on], n[on], a[on][:, list(face)] @ np.linalg.cholesky(ci)


def faces(states):
    """For each face: number of points, zeros of Neff, largest lowest eigenvalue of H at a zero
    with its state and character, and {Neff: number} of the points with Neff <= 0 and H >= 0."""
    bulk, chars = states.bulk, np.array(list(itertools.product((0, 1), repeat=8)))
    out, x = {}, states.all
    for size in range(3, 8):
        for face in itertools.combinations(range(8), size):
            if np.linalg.eigvalsh(bulk.cartan[np.ix_(face, face)])[0] < 1e-9:
                continue                                             # the ideal vertex
            q, norm, comp = roots_of(bulk, face)
            half = np.array([tuple(v) > tuple(-v) for v in q])
            q, norm, comp = q[half], norm[half], comp[half]
            lab, inside = bulk.label(q), np.zeros(768, bool)
            inside[lab[norm > 1.9]] = True
            sel = np.flatnonzero(inside[x[:, 1:]].all(1))
            if not len(sel):
                continue
            key = np.c_[np.abs(states.sign[x[sel, 0]][:, lab]), x[sel, 1:]]
            sel = sel[np.unique(key, axis=0, return_index=True)[1]]
            sgn, first = np.unique((1 - 2 * (q @ chars.T % 2)).T, axis=0, return_index=True)
            sgn, sq = sgn.T, np.einsum("ni,nj->nij", comp, comp).reshape(len(q), -1)
            rec = {"points": 0, "zeros": 0, "best": None, "low": None, "stable": Counter()}
            for b in range(0, len(sel), 20000):
                s = sel[b:b + 20000]
                m = states.sign[x[s, 0]][:, lab].astype(np.float32)
                val = np.round(bulk.neutral + 2 * m @ sgn.astype(np.float32)).astype(int)
                ok = np.ones(val.shape, bool)
                for j in (1, 2, 3):
                    pos = (lab[None] == x[s, j][:, None]).argmax(1)
                    ok &= m[np.arange(len(s)), pos][:, None] * sgn[pos] == 4
                trace = 2 * (m * norm) @ sgn.astype(np.float32)
                rec["points"] += int(ok.sum())
                rec["zeros"] += int((ok & (val == 0)).sum())
                todo = np.argwhere(ok & ((val == 0) | (val < 0) & (trace > -1e-2)))
                for c in range(0, len(todo), 50000):
                    i, j = todo[c:c + 50000].T
                    e = np.linalg.eigvalsh(2 * ((m[i] * sgn[:, j].T) @ sq).reshape(
                        -1, size, size))
                    for v in val[i, j][e[:, 0] > -1e-3]:
                        rec["stable"][int(v)] += 1
                    z = np.flatnonzero(val[i, j] == 0)
                    if len(z):
                        k = z[np.argmax(np.round(e[z, 0], 3))]
                        if rec["low"] is None or e[k, 0] > rec["low"] + 1e-3:
                            rec["low"] = float(e[k, 0])
                            rec["best"] = (int(s[i[k]]), np.round(e[k], 2).tolist())
            out[face] = rec
    return out


def lifted(states, face, pos):
    """(t, alpha) with Neff = 0 and the SM group unbroken, in the basis of the w_i."""
    bulk = states.bulk
    a, (q, _, comp) = states.weyl(pos), roots_of(bulk, face)
    lab = bulk.label(q @ a)
    m, sm = bulk.m[lab], np.isin(lab, list(states.sm))
    assert sm.sum() == 6
    best = None
    for al in itertools.product((0, 1), repeat=8):
        s = m * (1 - 2 * (q @ np.array(al) % 2))
        if bulk.neutral + s.sum() == 0 and (s[sm] == 4).all():
            low = np.linalg.eigvalsh((comp * s[:, None]).T @ comp)[0]
            if best is None or low > best[0] + 1e-6:
                best = (low, al)
    back = sp.Matrix(np.round(np.linalg.inv(a)).astype(int).tolist())
    ci = sp.Matrix(bulk.cartan.tolist()).inv()
    rest = [i for i in range(8) if i not in face]
    t = 3 * sum(((j + 2) * ci[:, i] for j, i in enumerate(rest)), sp.zeros(8, 1))
    return list(back * t), list(back * sp.Matrix(best[1]))


def check_lead(bulk):
    """Neff at three points with Wilson lines against the one-loop integral."""
    rng = np.random.default_rng(0)
    ci = sp.Matrix(bulk.cartan.tolist()).inv()
    for i in (3, 3, 6):
        t = list(ci[:, i])
        al = [sp.Rational(int(x), 12) for x in rng.integers(-12, 13, 8)]
        unit = np.array(t, float) / math.sqrt(-bulk.ci[i, i])
        n, _ = bulk.neff(unit, np.array(al, float))
        for y2 in ("1/20", "1/80", "1/320", "1/1280"):
            val = bulk.pot(bulk.point(t, al, y2), 7., 0)[0]
            print(f"   vertex {i}: Neff {n:.4f}, y_n^2 = {y2}: I = {val:.6f}, leading "
                  f"{KAPPA * n * float(Fr(y2)) ** 2:.6f}", flush=True)


def check_zeros(bulk, zeros):
    """I/(kappa y_n^4) at the stored zeros of Neff for smaller and smaller y_n: tends to 0."""
    null = bulk.cusp.n @ bulk.gi
    for name, rec in zeros.items():
        w, out = np.array([[float(Fr(x)) for x in r] for r in rec["plane"]]), []
        for k in (20, 80, 320, 1280):
            x = np.array([w[0] - (k - 20) / 2 * null, w[1]])
            out.append(float(bulk.pot(bulk.cusp.plane(x), 7., 0)[0]) * k**2 / KAPPA)
        print("  ", name, "I/(kappa y_n^4) at y_n^2 = 1/20, 1/80, 1/320, 1/1280:",
              [float(round(v, 3)) for v in out], flush=True)


def orbits(pot, cache):
    """Fixed lattices of the seven orbits, and orbit 5 with shift h + delta (rational point)."""
    for i, rec in enumerate(json.loads(es.DATA.read_text())):
        m = es.model(rec)
        a, (rest, _, left) = next(iter(f25.chiral_shifts(m).values())), et.toralise(m)
        old = f25.orbifold(m, a, "Z6-II")
        new = fa.Orbifold(6, old.gram_l, old.gram_r, rest, [0] * 28, left, old.phiR, old.v)
        print("orbit", i, "determinants", [new.lats[k].det for k in (1, 2, 3)], flush=True)
    par = Parent(pot, cache)
    o = par.orb
    for which in (0, 1):
        h = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in o.h]]) + which * par.delta
        new = fa.Orbifold(6, o.gram_l, o.gram_r, o.A, list(h), o.phiL, o.phiR, o.v)
        spec, acc = fa.spectrum(new), Counter()
        for a, st in spec.items():
            for (q, r, _), n in st.items():
                acc[a, int(2 * r[0]), *(int(round(6 * float(x))) for x in q)] += n
        assert new.I.basis == o.I.basis
        print("orbit 5, h" + " + delta" * which, "supersymmetries", fa.supersymmetries(new, spec),
              "net", net(acc, range(6)), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--parent", choices=rg.PLANES)
    ap.add_argument("--orbits", action="store_true")
    ap.add_argument("--faces", action="store_true")
    ap.add_argument("--spectrum", metavar="FACE", help="for example 0124567")
    args = ap.parse_args()
    raw = json.loads(DATA.read_text()) if DATA.exists() else {"zeros": {}, "spectra": {}}
    pot = vm.potential(610, args.cache)
    if args.orbits:
        orbits(pot, args.cache)
        return
    if args.parent:
        par = Parent(pot, args.cache)
        par.report()
        rows = json.loads(rg.DATA.read_text())["points"][args.parent]["states6"]
        print("odd sectors = halves of the parents, even sectors contained:",
              same(rows, par.spectra(args.parent, pot)))
        return
    if args.spectrum:
        rec = raw["zeros"][args.spectrum]
        w = sp.Matrix([[sp.Rational(x) for x in r] for r in rec["plane"]])
        w = sp.Matrix([list(w.row(i) * sp.ilcm(*(x.q for x in w.row(i)))) for i in range(2)])
        rg.PLANES["zero"] = np.array(w.tolist(), float)
        states, low, cand = rg.spectrum("zero", pot, args.cache)
        rows = rg.compact(states)
        raw["spectra"][args.spectrum] = {"tachyons": low, "candidates": len(cand),
                                         "states6": rows}
        DATA.write_text(json.dumps(raw, separators=(",", ":")) + "\n")
        print("tachyons", low, "candidates", len(cand), "Weyl, scalars, vectors, N_b - N_f",
              rg.counts(rows), rg.table(rows))
        return
    Parent(pot, args.cache).report()
    bulk = Bulk(pot)
    print("Cartan matrix of the simple roots of K:", bulk.cartan.tolist())
    print("neutral multiplicity", bulk.neutral, "| m(q) on K*/2K:", dict(Counter(bulk.m.tolist())))
    if not args.faces:
        check_lead(bulk)
        check_zeros(bulk, raw["zeros"])
        for f, r in raw["spectra"].items():
            print(f, r["tachyons"], r["candidates"], rg.counts(r["states6"]),
                  rg.table(r["states6"]))
        return
    states = States(bulk)
    print("chambers modulo 2K", len(states.sign), "with the SM roots", len(states.all), flush=True)
    found = faces(states)
    print("faces", len(found), "with zeros", sum(r["zeros"] > 0 for r in found.values()),
          "highest lowest eigenvalue of H at a zero",
          max(r["low"] for r in found.values() if r["zeros"]))
    raw["zeros"], raw["faces"] = {}, {}
    for face, r in found.items():
        name = "".join(map(str, face))
        raw["faces"][name] = [r["points"], r["zeros"], r["low"], dict(r["stable"])]
        if r["stable"]:
            print("   Neff <= 0 with H >= 0:", name, dict(r["stable"]))
        if not r["zeros"]:
            continue
        t, al = lifted(states, face, r["best"][0])
        val = [float(pot(bulk.point(t, al, y2), 7., 0)[0]) for y2 in ("1/20", "1/40", "1/80")]
        gap = bulk.cusp.gap(bulk.point(t, al, "1/20"))
        print("  ", name, "zeros", r["zeros"], "H", r["best"][1], "I at y_n^2 = 1/20, 1/40, 1/80:",
              [float(f"{v:.3g}") for v in val], f"gap {gap:.3f}", flush=True)
        raw["zeros"][name] = {"H": r["best"][1], "I": val, "plane": [
            [str(u) for u in w] for w in bulk.plane(t, al, "1/20").tolist()]}
    DATA.write_text(json.dumps(raw, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
