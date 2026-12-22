"""Models with a supersymmetric boundary, built from their supersymmetric parent.

Criterion. Gamma = Narain lattice, I (rank 14) = vectors fixed by theta, N (signature (8, 2)) =
vectors with theta = -1, h = (-1)^F e(p.delta) with delta in I/2. A gravitino has p in Gamma + delta
and becomes light only if p tends to a null vector n of N x Q. Then n - delta in Gamma, and this
is possible iff delta is in I* and delta^2 is even (`boundary`). Gamma' = Gamma_0 + Z n, with
Gamma_0 = {p.delta integer}, is the lattice of the supersymmetric parent; I' = I + Z delta.

`Parent`   Gamma' for (orbit, delta), its action of theta and its shift h0.
`Generic`  spectrum of the supersymmetric model (Gamma', h0 + c) at generic moduli of plane 3, with
           the enumeration of verify_610_hamiltonian.py. The net charges are moduli independent.
           c runs over I'/2 modulo I'* with (h0 + c)^2 = h0^2 mod 1/3 (`shifts`, 36 classes).
`embeddings`  (F, colour, weak): F in I', F^2 = 4, F.h integer, colour and weak roots of norm 1 with
           2 alpha.h integer; up to the reflections that fix all the classes of shifts.
`children` pairs (h1, h2 = h1 + c) with net content (ind h1 - ind h2)/2 = three families.
`Child`    g' = (-1)^F e(p.(c + s)) with s in N'/2, n.s = 1/2: lattice, delta, F, points near the
           boundary where the roots of SU(3)_c x SU(2)_w are massless (`plane`).
           For c^2 half-integral p.theta p is odd for p outside Gamma'_0: the lift of theta has the
           sign e(p.delta) on theta^2 and 6 h.p is half-integral there, so theta^6 = 1 (`Lift`).
`Even`     N_b - N_f of the sectors that depend on the plane, to look for N_b = N_f.
`exact`    the eight sectors with the modular engine of e6_no_susy.py, against the enumeration.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_parent_first.py DIR COMMAND
(DIR with orb0.pkl ... orb6.pkl of e6_no_susy_orbits.setup). COMMAND: parents (40 s), scan (4 min),
model (2 min, the stored model at its stored points), exact (3 min), zeros SECONDS.
"""

import itertools
import json
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path
from types import SimpleNamespace

import e6_charge_rule as cr
import e6_no_susy as ns
import e6_no_susy_orbits as eo
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh

from strings4d import front_a3 as fa

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_parent_first.json"
EPS, R = 1e-6, sp.Rational
FAMILY = tuple(cr.FAMILY)
NAMES = dict(zip(("Q", "u", "d", "L", "e", "X"), (*FAMILY, (1, 0, 1, -5)), strict=True))
# one representative (orbit, class of delta) for each of the 14 parents
PARENTS = ((5, 144), (5, 4), (5, 21), (5, 128), (0, 2), (0, 69), (0, 165), (0, 191), (0, 194),
           (2, 6), (2, 15), (2, 29), (2, 69), (2, 82))


# ------------------------------------------------------------------ integer linear algebra

def num(m):
    return np.array(m.tolist(), float)


def rat(v):
    return sp.Matrix([[R(int(x)) for x in v]])


def den(m):
    return sp.ilcm(*(sp.Rational(x).q for x in m))


def whole(m):
    return all(sp.Rational(x).q == 1 for x in m)


def span(m):
    """Basis of the lattice spanned by the rows of a rational matrix."""
    d = den(m)
    h, _, r = fa._int_row_reduce((d * m).tolist())
    return sp.Matrix(h)[:r, :] / d


def kernel(m):
    """Basis of the integer x with x.m = 0."""
    _, u, r = fa._int_row_reduce((den(m) * m).tolist())
    return sp.Matrix(u)[r:, :]


def reduced(basis, form):
    """LLL, repeated because the first pass works in float with large entries."""
    for _ in range(4):
        u = sp.Matrix(fa._lll(num(basis * form * basis.T)).tolist())
        if u == sp.eye(u.rows):
            break
        basis = u * basis
    return basis


def solve2(rows, t):
    """x with x.rows = t mod 2."""
    m = [r[:] + [int(i == j) for j in range(len(rows))] for i, r in enumerate(rows)]
    n, t, x, used = len(rows[0]), t[:], [0] * len(rows), 0
    for c in range(n):
        p = next((i for i in range(used, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[used], m[p] = m[p], m[used]
        for i in range(len(m)):
            if i != used and m[i][c]:
                m[i] = [a ^ b for a, b in zip(m[i], m[used], strict=True)]
        used += 1
    for r in m[:used]:
        if t[next(i for i in range(n) if r[i])]:
            t = [a ^ b for a, b in zip(t, r[:n], strict=True)]
            x = [a ^ b for a, b in zip(x, r[n:], strict=True)]
    if any(t):
        raise ArithmeticError("no solution")
    return x


def short(form, bound):
    u = num(fa._lll(form))
    return np.round(vh.short(u @ form @ u.T, np.zeros(len(u)), bound) @ u).astype(int)


def norms(v, g):
    return np.einsum("ni,ij,nj->n", v, g, v)


def of_norm(g, n):
    v = short(g, n)
    return v[np.abs(norms(v, g) - n) < EPS]


def even_dual(g):
    """Basis of {y in Z^r: y.g even}: y/2 runs over the 2-torsion of the dual."""
    r = len(g)
    m = np.round(g).astype(int) % 2
    rows = [[*m[i], *np.eye(r, dtype=int)[i]] for i in range(r)]
    used = 0
    for c in range(r):
        p = next((i for i in range(used, r) if rows[i][c]), None)
        if p is None:
            continue
        rows[used], rows[p] = rows[p], rows[used]
        for i in range(r):
            if i != used and rows[i][c]:
                rows[i] = [a ^ b for a, b in zip(rows[i], rows[used], strict=True)]
        used += 1
    return num(span(sp.Matrix([[int(v) for v in x[r:]] for x in rows[used:]]
                              + (2 * np.eye(r, dtype=int)).tolist())))


def level_two_roots(g):
    """y = 2 alpha for the alpha of norm 1 in the 2-torsion of the dual."""
    x = even_dual(g)
    return np.round(of_norm(x @ g @ x.T, 4) @ x).astype(int)


def invariants(g):
    """(determinant, vectors of norm 2, of norm 4, roots of level 2)."""
    return (round(np.linalg.det(g)), len(of_norm(g, 2)), len(of_norm(g, 4)),
            len(level_two_roots(g)))


# ------------------------------------------------------------------ criterion and parents

def boundary(d, g):
    """delta = d.(basis of I)/2 is in I* and delta^2 is even."""
    y, n = d @ g / 2, d @ g @ d / 4
    return bool(np.abs(y - np.round(y)).max() < EPS and round(n) % 2 == 0)


class Parent:
    def __init__(self, orb, d):
        self.orb, self.form = orb, orb.gram_l - orb.gram_r
        g, a, one, i0 = self.form, orb.A, sp.eye(28), sp.Matrix(orb.I.basis)
        self.major = orb.gram_l + orb.gram_r
        inv = sum((a**k for k in range(6)), sp.zeros(28)) / 6
        self.neg = sum(((-1) ** k * a**k for k in range(6)), sp.zeros(28)) / 6
        delta = rat(d) / 2 * i0
        i2, gi = sp.Matrix(orb.lats[2].basis), (i0 * g * i0.T).inv()
        co, t = 2 * i2 * g * i0.T * gi, 2 * delta * g * i0.T * gi
        x = solve2([[int(v) % 2 for v in co.row(i)] for i in range(i2.rows)],
                   [int(v) % 2 for v in t])
        gam = sp.Matrix([x]) * i2
        gam -= gam * inv - delta                                     # the part in I is delta
        n = delta - gam                                              # in N*, n^2 even
        odd = [int(2 * (one.row(i) * g * delta.T)[0]) % 2 for i in range(28)]
        self.basis = reduced(span(sp.Matrix.vstack(index_two(one, odd), n)), self.major)
        self.action, lats = lattice(self.basis, a, g, self.major)
        self.h = sp.Matrix([[R(x.numerator, x.denominator) for x in orb.h]])
        self.space = SimpleNamespace(
            gram_l=self.basis * orb.gram_l * self.basis.T, A=self.action, lats=lats,
            gram_r=self.basis * orb.gram_r * self.basis.T, h=list(self.h * self.basis.inv()),
            v=orb.v, phiL=orb.phiL, phiR=orb.phiR)
        self.i = lats[1].basis * self.basis
        self.g = np.round(num(self.i * g * self.i.T)).astype(int)
        self.h6 = np.array([int(x) for x in 6 * self.h * g * self.i.T])


def index_two(basis, odd):
    """Basis of the vectors of the lattice with an even sum of the odd ones."""
    j = odd.index(1)
    return sp.Matrix([2 * basis.row(j) if i == j else basis.row(i) - odd[i] * basis.row(j)
                      for i in range(basis.rows)])


def lattice(b, a, g, major):
    """(action of theta, lattices fixed by its powers); b even and unimodular."""
    gram, act = b * g * b.T, b * a * b.inv()
    assert gram.det() == 1 and whole(gram) and all(gram[i, i] % 2 == 0 for i in range(28))
    assert whole(act)
    form, one = b * major * b.T, sp.eye(28)
    return act, {k: SimpleNamespace(basis=reduced(kernel(act**k - one), form) if k < 6 else
                                    reduced(one, form)) for k in (1, 2, 3, 6)}


class Generic(vh.Model):
    """Supersymmetric Z6-II orbifold of Gamma' at generic moduli of plane 3."""

    def __init__(self, space):
        super().__init__(space, [0] * 14, 1)
        g, b, a = space.gram_l - space.gram_r, sp.Matrix(space.lats[2].basis), space.A
        dual = (b * g * b.T).inv() * b
        neg = sum(((-1) ** k * a**k for k in range(6)), sp.zeros(28)) / 6
        self.neutral = num(kernel(dual * neg) * dual)                # I_2* without N part

    def points(self, a):
        sh, top = a * self.h, -2 * self.el[a]
        if a == 3:
            b = self.basis[3]
            dual, form = np.linalg.inv(b @ self.g @ b.T) @ b, self.gl + self.gr
            top -= 2 * min(x for _, x in self.right(3, 0, 0.))
        else:
            dual, form = (self.ib, self.dual, self.neutral)[a if a < 2 else 2], self.g
        q = dual @ form @ dual.T
        u = num(fa._lll(q))
        dual, q = u @ dual, u @ q @ u.T
        c = np.linalg.lstsq(dual.T, sh, rcond=None)[0]
        assert np.abs(c @ dual - sh).max() < EPS
        return vh.short(q, c - np.round(c), top) @ dual

    def left(self, h):
        """{(sector, 6 q): number} of the left-handed fermions for the shift h."""
        self.h = h
        k = {a: self.deg[1] * self._constant(a) for a in (2, 3)}
        out = defaultdict(complex)
        for a in range(4):
            p = self.points(a)
            l2, r2 = norms(p, self.gl), norms(p, self.gr)
            q = np.round(6 * p @ self.g @ self.ib.T).astype(int)
            fixed = np.abs(p @ self.act - p).max(1) < EPS
            gauss = self.gauss(a, p - a * h) if a > 1 else None
            for r, er in self.right(a, 0, 0.):
                s = -int(round(2 * r[0]))
                if abs(s) != 1 or (a in (0, 3) and s < 0):
                    continue
                for i in np.flatnonzero(np.abs(er + r2 / 2) < EPS):
                    for n, sg in self.left_osc(a, -l2[i] / 2 - self.el[a]):
                        th = vh.e(p[i] @ self.g @ h - r @ self.v) * sg
                        t = k[a] * gauss[i] * th if a > 1 and fixed[i] else 0
                        tr = (sum(th**b for b in range(6)) / 6, self.deg[1],
                              (self.deg[2] + t) / 2, (self.deg[3] + 2 * np.real(t)) / 3)[a]
                        out[a, tuple(int(s * x) for x in q[i])] += n * tr
        res = {x: round(c.real) for x, c in out.items()}
        assert all(abs(c - res[x]) < 1e-5 and res[x] >= 0 for x, c in out.items())
        return {x: n for x, n in res.items() if n}


def shifts(par):
    """x in {0,1}^14, c = x/2 in the basis of I', one per class mod I'*, with level matching."""
    seen = {}
    for x in itertools.product((0, 1), repeat=14):
        seen.setdefault(tuple(np.array(x) @ par.g % 2), np.array(x))
    # 2 h.c + c^2 in Z/3, in units of 1/12
    return [x for x in seen.values() if (2 * int(x @ par.h6) + 3 * int(x @ par.g @ x)) % 4 == 0]


# ------------------------------------------------------------------ embeddings of the SM

def embeddings(g, h6):
    """[(F, y1, y2, y3)], alpha = y/2: F.a1 = 0, F.a2 = F.a3 = 1, a1.a2 = -1/2, a3 orthogonal."""
    roots = level_two_roots(g)
    roots = roots[roots @ h6 % 6 == 0]
    long = of_norm(g, 2)
    long = long[long @ h6 % 6 == 0]
    v = np.random.default_rng(0).normal(size=len(g))
    simple = []
    for s in sorted((s for s in [*(2 * long), *roots] if s @ v > 0), key=lambda s: s @ v):
        if all(s @ g @ t <= 0 for t in simple):
            simple.append(s)
    ps = np.array(simple).reshape(-1, len(g)) @ g
    f = of_norm(g, 4)
    f = f[(f @ h6 % 6 == 0) & (f @ ps.T >= 0).all(1)]
    gr, rs, fr = roots @ g @ roots.T, roots @ ps.T, f @ g @ roots.T
    out = []
    for x, row, wall in zip(f, fr, f @ ps.T == 0, strict=True):
        one, zero = np.flatnonzero(row == 2), np.flatnonzero(row == 0)
        for k in one[(rs[one][:, wall] >= 0).all(1)]:
            w2 = wall & (rs[k] == 0)
            for b in one[(gr[k, one] == 0) & (rs[one][:, w2] >= 0).all(1)]:
                w3 = w2 & (rs[b] == 0)
                for a in zero:
                    if gr[a, k] == 0 and gr[a, b] == -2 and (rs[a][w3] >= 0).all():
                        out.append((x, roots[a], roots[b], roots[k]))
    return out


def content(states, e):
    """{(l1, l2, lw, 6 Y): multiplicity} of {6 q: number}, q = pairings with the basis of I'."""
    if not states:
        return {}
    q, (f, a, b, k) = np.array(list(states)), e
    lab = np.stack([q @ a / 6, q @ b / 6, q @ k / 6,
                    q @ f - (q @ a + 2 * (q @ b)) / 3 - q @ k / 2], 1)
    assert np.abs(lab - np.round(lab)).max() < 1e-5
    w = Counter()
    for x, m in zip(np.round(lab).astype(int).tolist(), states.values(), strict=True):
        w[tuple(x)] += int(m)
    out = {x: sum(s * (w[x[0] + i, x[1] + j, x[2], x[3]] - w[x[0] + i, x[1] + j, x[2] + 2, x[3]])
                  for (i, j), s in ns.RHO) for x in w if min(x[:3]) >= 0}
    return {x: m for x, m in sorted(out.items()) if m}


def bar(x):
    return x[1], x[0], x[2], -x[3]


def families(net):
    """n if the (antisymmetric) net content is n families, otherwise None."""
    x = {k: v for k, v in net.items() if v}
    n, want = x.get(FAMILY[0], 0), Counter()
    for k in FAMILY:
        want[k] += n
        want[bar(k)] -= n
    return n if x == {k: v for k, v in want.items() if v} else None


def show(spec):
    x = dict(spec)
    s = " ".join(f"{k} {x.pop(v, 0)}+{x.pop(bar(v), 0)}" for k, v in NAMES.items())
    return f"{s} other {x}"


def scan(par):
    """[(embedding, j, k, left-handed content of theta and theta^3)] with three net families."""
    gen, cs, emb = Generic(par.space), shifts(par), embeddings(par.g, par.h6)
    h0, net, odd = gen.h.copy(), [], []
    for x in cs:
        n, o = Counter(), Counter()
        for (a, q), m in gen.left(h0 + x / 2 @ gen.ib).items():
            n[q] += m
            n[tuple(-y for y in q)] -= m
            if a in (1, 3):
                o[q] += m
        net.append({q: m for q, m in n.items() if m})
        odd.append(o)
    out, count = [], Counter()
    for i, e in enumerate(emb):
        ok = [j for j, x in enumerate(cs) if e[0] @ par.g @ x % 2 == 0]
        ind = {j: Counter(content(net[j], e)) for j in ok}
        for j, k in itertools.combinations(ok, 2):
            d = Counter(ind[j])
            d.subtract(ind[k])
            n = families(d)
            count[None if n is None else abs(n) / 2] += 1
            if n in (6, -6):
                j1, k1 = (j, k) if n > 0 else (k, j)
                tot = Counter(content(odd[j1], e))
                for x, m in content(odd[k1], e).items():
                    tot[bar(x)] += m
                assert all(m % 2 == 0 for m in tot.values())
                out.append((i, j1, k1, tuple(sorted((x, m // 2) for x, m in tot.items()))))
    return out, dict(count), emb, cs


# ------------------------------------------------------------------ the child

class Lift(vh.Model):
    """The enumeration when the lift of theta^2 has the sign e(p.delta) (attribute `odd`)."""
    odd = False

    def momenta(self, a, al, pl2, pr2):
        if a != 2 or not self.odd:
            return super().momenta(a, al, pl2, pr2)
        h, self.h = self.h, self.h + self.delta / 2                  # theta^2 has shift 2h + delta
        try:
            return super().momenta(a, al, pl2, pr2)
        finally:
            self.h = h

    def states(self, a, al, below=False):
        if a or not self.odd:
            return super().states(a, al, below)
        rs, self.raw, out = self.right(a, al, -EPS * 10 if below else 0.), 0, defaultdict(complex)
        if not rs:
            return {}
        p, l2, r2 = self.momenta(0, al, -2 * self.el[0], -2 * min(x for _, x in rs))
        fixed = {b: np.abs(p @ np.linalg.matrix_power(self.act, b) - p).max(1) < EPS
                 for b in (1, 2, 3)}
        q, p0 = p @ self.g @ self.ib.T, p - al * self.delta
        sign = p @ self.g @ self.delta - al * (self.ip(self.delta, self.delta) - 1) / 2
        lift = np.round(np.cos(2 * np.pi * (p0 @ self.g @ self.delta)))
        for r, er in rs:
            nr = er + r2 / 2
            good = nr < -10 * EPS if below else np.abs(nr) < EPS
            for i in np.flatnonzero(good):
                for n, sg in self.left_osc(0, nr[i] - l2[i] / 2 - self.el[0]):
                    self.raw += n
                    if np.cos(2 * np.pi * (sign[i] - r @ vh.W)) < 0:
                        continue
                    th = self.s**al * vh.e(p0[i] @ self.g @ self.h - r @ self.v) * sg
                    tr = sum(th**b * (lift[i] if b == 2 else 1) for b in range(6)
                             if b == 0 or fixed[math.gcd(b, 6)][i]) / 6
                    out[tuple(np.round(q[i] * 6).astype(int)),
                        tuple(np.round(r * 6).astype(int))] += n * tr
        res = {k: round(c.real) for k, c in out.items()}
        assert all(abs(c - res[k]) < 1e-5 and res[k] >= 0 for k, c in out.items())
        return {k: n for k, n in res.items() if n}


class Child:
    """x1, x2: h1 = h0 + x1/2 and h2 = h0 + x2/2 modulo I'*; e = embedding."""

    def __init__(self, par, x1, x2, e, known=None):
        """known = (basis of N', x, null vector, nu) instead of the searches."""
        self.par, self.e, g, ib = par, e, par.form, par.i
        self.h = par.h + rat(x1) * ib / 2
        self.c = rat((np.array(x2) - np.array(x1)) % 2) * ib / 2
        self.f, self.alpha = rat(e[0]) * ib, [rat(y) * ib / 2 for y in e[1:]]
        b = par.basis
        self.nb = reduced(kernel(b * (par.orb.A + sp.eye(28))) * b, par.major)       # N'
        self.ng = np.round(num(self.nb * g * self.nb.T)).astype(int)
        i2, gi = par.space.lats[2].basis * b, (ib * g * ib.T).inv()
        co = 2 * i2 * g * ib.T * gi
        rows = [[int(t) % 2 for t in co.row(i)] for i in range(i2.rows)]
        ni = (self.nb * g * self.nb.T).inv()
        self.glue = [num(sp.Matrix([solve2(rows, [int(t) % 2 for t in y])]) * i2 * par.neg * g
                         * self.nb.T * ni)[0] for y in e[1:]]
        if known:
            self.nb = known[0]
            assert abs((self.nb * g * self.nb.T).det()) == round(abs(np.linalg.det(self.ng)))
            self.ng = np.round(num(self.nb * g * self.nb.T)).astype(int)
            self.x, self.null, self.nu = known[1:]
            self._check()
        else:
            self._roots()
            self._shift()
        self._build()

    def _major(self, plane):
        g, k = self.ng, -(plane @ self.ng @ plane.T)
        return g + 2 * g @ plane.T @ np.linalg.inv(k) @ plane @ g

    def _roots(self):
        """x_i in N'*, alpha_i + x_i in Gamma', with the Gram matrix of the alpha_i; purely left.
        Greedy from the rational point of the orbit, then from random points."""
        rng, g = np.random.default_rng(0), self.ng
        first = num(self.nb * self.par.major * self.nb.T)
        for k in range(40):
            maj = first
            if k:
                plane = self._negative(first)
                plane = plane + .25 * np.abs(plane).mean() * rng.normal(size=(2, 10))
                if np.linalg.eigvalsh(plane @ g @ plane.T).max() > -1e-6:
                    continue
                maj = self._major(plane)
            if self._greedy(maj):
                return
        raise ArithmeticError("no point with the gauge group found")

    def _negative(self, maj):
        s, w = np.linalg.eigh((maj - self.ng) / 2)
        return (w[:, -2:] * np.sqrt(s[-2:])).T @ np.linalg.inv(self.ng)

    def _greedy(self, maj):
        g, x = self.ng, []
        for i, off in enumerate(self.glue):
            c, u = off - np.round(off), num(fa._lll(maj))
            v = vh.short(u @ maj @ u.T, c @ np.linalg.inv(u), 2.6) @ u
            v = v[np.abs(norms(v, g) - 1) < EPS]
            for k, y in enumerate(x):
                v = v[np.abs(v @ g @ y - (-.5 if (i, k) == (1, 0) else 0)) < EPS]
            if not len(v):
                return False
            x.append(v[np.argmin(norms(v, maj))])
            plane, y = self._negative(maj), np.array(x)
            maj = self._major(plane - plane @ g @ y.T @ np.linalg.inv(y @ g @ y.T) @ y)
        self.x, self.maj = np.array(x), maj
        return True

    def _check(self):
        """The conditions of `_roots` and `_shift` for given vectors; frame adapted to them."""
        g, p = self.ng, self.par
        assert np.abs(self.x @ g @ self.x.T - np.array(
            [[1, -.5, 0], [-.5, 1, 0], [0, 0, 1]])).max() < EPS
        s = rat(self.nu) * self.nb / 2
        for y, a in zip(self.x, self.alpha, strict=True):
            r = a + sp.Matrix([[R(int(round(6 * t)), 6) for t in y]]) * self.nb
            assert whole(r * p.basis.inv()) and whole(r * p.form * (self.c + s).T)
        assert self.null @ g @ self.null == 0 and self.null @ g @ self.nu % 2 == 1
        t = num(kernel(sp.Matrix(np.round(2 * g @ self.x.T).astype(int).tolist())))
        w, u = np.linalg.eigh(t @ g @ t.T)                           # any plane in the complement
        assert (w < 0).sum() == 2 and np.abs(t @ g @ self.x.T).max() < EPS
        self.maj = self._major(u[:, :2].T @ t)
        self.t = np.round(num(fa._lll(t @ self.maj @ t.T)) @ t).astype(int)

    def _shift(self):
        """n null in N', orthogonal to the x; s = nu/2 with n.nu odd, (c + s)^2 integer and the
        roots alpha_i +- x_i invariant."""
        g, cc = self.ng, float((self.c * self.par.form * self.c.T)[0])
        t = num(kernel(sp.Matrix(np.round(2 * g @ self.x.T).astype(int).tolist())))
        t = np.round(num(fa._lll(t @ self.maj @ t.T)) @ t).astype(int)
        u = short(t @ self.maj @ t.T, 12.) @ t
        u = u[(norms(u, g) == 0) & u.any(1)]
        want = [int(2 * (a * self.par.form * self.c.T)[0]) % 2 for a in self.alpha]
        nu = np.array(list(itertools.product((0, 1), repeat=10)))
        q = norms(nu, g) / 4 + cc
        nu = nu[(np.round(nu @ g @ self.x.T).astype(int) % 2 == np.array(want)).all(1)
                & (np.abs(q - np.round(q)) < EPS)]
        for n in u[np.argsort(norms(u, self.maj), kind="stable")]:
            good = nu[nu @ g @ n % 2 == 1]
            if len(good):
                self.t, self.null, self.nu = t, n, good[0]
                return
        raise ArithmeticError("no null vector found")

    def _build(self):
        g, p, ib, a = self.par.form, self.par.basis, self.par.i, self.par.orb.A
        v = self.c + rat(self.nu) * self.nb / 2
        if (v * g * v.T)[0] % 2:
            v += next(self.nb.row(i) for i in range(10) if 2 * (v * g * self.nb.row(i).T)[0] % 2)
        odd = [int(2 * (p.row(i) * g * v.T)[0]) % 2 for i in range(28)]
        self.basis = b = reduced(span(sp.Matrix.vstack(index_two(p, odd), v)), self.par.major)
        self.action = lattice(b, a, g, self.par.major)[0]
        # delta in I' with delta.c = 1/2 mod 1 and 2 h.delta integer
        co = [int(2 * (ib.row(i) * g * self.c.T)[0]) % 2 for i in range(14)]
        hh = [2 * (self.h * g * ib.row(i).T)[0] % 1 for i in range(14)]
        self.delta = next(
            sum(((-1) ** (k > 13) * ib.row(k % 14) for k in ks), sp.zeros(1, 28))
            for m in range(1, 4) for ks in itertools.combinations_with_replacement(range(28), m)
            if sum(co[k % 14] for k in ks) % 2
            and sum((-1) ** (k > 13) * hh[k % 14] for k in ks) % 1 == 0)
        assert whole((rat(self.null) * self.nb - self.delta) * b.inv())       # light gravitino
        self.odd = any((b.row(i) * g * (b.row(i) * a**3).T)[0] % 2 for i in range(28))
        half = {6 * (self.h * g * b.row(i).T)[0] % 1 for i in range(28)}
        assert half == ({0, R(1, 2)} if self.odd else {0})

    def flat(self):
        """Basis of the vectors of N' orthogonal to n and to the x (n included)."""
        k = num(kernel(sp.Matrix((self.t @ self.ng @ self.null)[:, None].tolist()))) @ self.t
        return np.round(num(fa._lll(k @ self.maj @ k.T)) @ k).astype(int)

    def timelike(self, top=60.):
        """Vectors of norm < 0 in `flat`, up to sign, the shortest first."""
        k = self.flat()
        u = short(k @ self.maj @ k.T, top) @ k
        u = u[(norms(u, self.ng) < 0) & np.array([tuple(x) > tuple(-x) for x in u])]
        return u[np.argsort(norms(u, self.maj), kind="stable")]

    def plane(self, w2, line, y2):
        """Negative plane with y_n^2 = y2: rows w1, w2 with w1.n = 1, w1^2 = -1/y2, w2.n = 0."""
        g, n = sp.Matrix(self.ng.tolist()), rat(self.null)
        t = self.t @ self.ng @ self.null
        i = min(np.flatnonzero(t), key=lambda j: abs(t[j]))
        w1 = rat(self.t[i]) / int(t[i]) + sp.Matrix([line]) * sp.Matrix(self.flat().tolist())
        w1 += (-1 / R(y2) - (w1 * g * w1.T)[0]) / 2 * n
        w2 = sp.Matrix([w2])
        w2 -= (w1 * g * w2.T)[0] * n
        assert (w2 * g * w2.T)[0] < 0 and (w1 * g * w2.T)[0] == 0
        return sp.Matrix.vstack(w1, w2) * self.nb

    def generic(self, y2="1/20", seed=1, size=23):
        rng, k = np.random.default_rng(seed), self.flat()
        w2 = size * self.timelike(20.)[0] + rng.integers(-1, 2, len(k)) @ k
        return self.plane([R(int(x)) for x in w2], [R(int(x), size) for x in rng.integers(
            -size // 2, size // 2 + 1, len(k))], y2)

    def model(self, w, s=1):
        """The Hamiltonian enumeration at the plane w."""
        g, o, q, b = self.par.form, self.par.orb, self.par.neg, self.basis
        k = -(w * g * w.T)
        assert k.is_positive_definite
        right = o.gram_r - q * o.gram_r * q.T + g * w.T * k.inv() * w * g
        act, lats = lattice(b, o.A, g, g + 2 * right)
        self.space = SimpleNamespace(
            gram_l=b * (g + right) * b.T, gram_r=b * right * b.T, A=act, lats=lats,
            h=list(self.h * b.inv()), v=o.v, phiL=o.phiL, phiR=o.phiR)
        i = self.i = lats[1].basis * b
        gi = (i * g * i.T).inv()
        d = 2 * self.delta * g * i.T * gi
        assert whole(d)
        self.gi = num(gi)
        self.sm = tuple(num(v * g * i.T * gi)[0] for v in (self.f, *(2 * a for a in self.alpha)))
        out = Lift(self.space, [int(x) for x in d], s)
        out.odd, out.seen = self.odd, Counter()
        return out


def spectrum(m):
    """(left-handed fermions, real scalars, vectors, tachyons, candidates before projection)."""
    ferm, scal, vec, low, raw = Counter(), Counter(), 0, 0, 0
    for a, al in itertools.product(range(4), (0, 1)):
        two = 2 if a in (1, 2) else 1
        low += two * sum(m.states(a, al, below=True).values())
        raw += m.raw
        for (q, r), n in m.states(a, al).items():
            q, s = tuple(map(int, q)), -int(r[0])
            if s == 0:
                scal[q] += n
                if two == 2:
                    scal[tuple(-x for x in q)] += n
            elif abs(s) == 3 and (two == 2 or s > 0):
                ferm[q if s > 0 else tuple(-x for x in q)] += n
            elif s == 6:
                vec += n
    return ferm, scal, vec, low, raw


def report(child, w, m=None):
    m = m or child.model(w)
    ferm, scal, vec, low, raw = spectrum(m)
    f, s = content(ferm, child.sm), content(scal, child.sm)
    n = 4 + sum(scal.values()) + 2 * vec - 2 * sum(ferm.values())
    bad = eo.anomaly(np.array(list(ferm)) / 6, np.array(list(ferm.values())), child.gi)[1]
    print("   tachyons", low, "candidates", raw, "| Weyl fermions", sum(ferm.values()),
          "real scalars", sum(scal.values()), "vectors", vec, "N_b - N_f", n,
          f"Green-Schwarz violation {bad:.0e}")
    print("   fermions", show(f))
    print("   scalars ", show(s), flush=True)
    return {"weyl": sum(ferm.values()), "scalars": sum(scal.values()), "vectors": vec,
            "net": n, "tachyons": low, "candidates": raw,
            "fermion_content": [[*k, v] for k, v in f.items()],
            "scalar_content": [[*k, v] for k, v in s.items()]}


class Even:
    """States of the sectors 1 and theta^2 with p_R = 0 at any plane, for the model m."""

    def __init__(self, child, m):
        self.child, self.m = child, m
        self.g = sp.Matrix(np.round(m.g).astype(int).tolist())
        b = sp.Matrix(child.space.lats[2].basis)
        self.b = {0: b, 2: (b * self.g * b.T).inv() * b}

    def momenta(self, a, al, pl2, _):
        m, j = self.m, self.j[a]
        gr = j @ m.g @ j.T
        off = a * m.h + (al + (a == 2 and self.child.odd)) * m.delta
        c = np.linalg.solve(gr, j @ m.g @ off)
        rest = off - c @ j
        left = pl2 - rest @ m.g @ rest
        if left < -EPS:
            return np.zeros((0, 28)), np.zeros(0), np.zeros(0)
        p = vh.short(gr, c - np.round(c), left) @ j + rest
        return p, norms(p, m.g), np.zeros(len(p))

    def net(self, w):
        """Bosons minus fermions of these sectors at the plane w."""
        w, self.j = w * self.child.basis.inv(), {}
        for a in (0, 2):
            j = kernel(self.b[a] * self.g * w.T) * self.b[a]
            self.j[a] = num(reduced(j, self.g))
        old, self.m.momenta = self.m.momenta, self.momenta
        try:
            return sum(k * (1 if a == 0 else 2) * (1 if r[0] % 6 == 0 else -1)
                       for a, al in itertools.product((0, 2), (0, 1))
                       for (_, r), k in self.m.states(a, al).items())
        finally:
            self.m.momenta = old


def engine(child):
    """(front_a3.Orbifold with the lift of theta, d) at the plane of the last `model`."""
    s, g = child.space, child.space.gram_l - child.space.gram_r

    def frac(v):
        return [Fr(int(x.p), int(x.q)) for x in v]
    orb = fa.Orbifold(6, s.gram_l, s.gram_r, s.A, frac(s.h), s.phiL, s.phiR, s.v)
    delta, i = child.delta * child.basis.inv(), orb.I.basis
    if child.odd:
        b = orb.lats[2].basis
        half = [(b.row(k) * g * delta.T)[0] % 1 for k in range(b.rows)]
        assert all((b.row(k) * g * (b.row(k) * s.A).T)[0] % 2 == 2 * half[k]
                   for k in range(b.rows))
        orb.lift_z[2] = frac(half)
        # theta^6 = 1: the lift of theta^2 to the third power against e(6 h.p). Without this the
        # four pairs without theta are not covariant (found when model P was checked)
        full = orb.lats[6].basis
        orb.lift_z[6] = frac([(full.row(k) * g * (full.row(k) * s.A**3).T)[0] % 2 / R(2)
                              for k in range(28)])
    d = 2 * delta * g * i.T * (i * g * i.T).inv()
    assert whole(d)
    return orb, [int(x) for x in d]


def exact(child, w):
    """States of the eight sectors: number of differences between the two engines."""
    m = child.model(w)
    orb, d = engine(child)
    split, g = ns.Split(orb, d), child.space.gram_l - child.space.gram_r
    print("   modular covariance", f"{split.closure([(1, 0, 0, 1), (1, 1, 2, 1), (2, 1, 1, 0), (3, 1, 1, 1), (0, 1, 1, 0)]):.0e}",  # noqa: E501
          flush=True)
    b = sp.Matrix(child.space.lats[1].basis)
    back = np.linalg.inv(num(sp.Matrix(orb.I.basis) * g * b.T * (b * g * b.T).inv()))
    worst = 0
    for a, al in itertools.product(range(4), (0, 1)):
        low = sum(ns.sector(split, a, al, below=True).values())
        mine, theirs = Counter(), Counter()
        for (x, _, r), k in ns.sector(split, a, al).items():
            q = np.round(6 * back @ np.array([float(Fr(y)) for y in x])).astype(int)
            theirs[tuple(q.tolist()), int(6 * r[0])] += k
        for (q, r), k in m.states(a, al).items():
            mine[tuple(map(int, q)), -int(r[0])] += k
        diff = sum((mine - theirs).values()) + sum((theirs - mine).values())
        worst = max(worst, diff, low)
        split.vecs.clear()
        print("   sector", (a, al), "states", sum(theirs.values()), "tachyons", low,
              "differences", diff, flush=True)
    return worst


# ------------------------------------------------------------------ commands

class Starts:
    def __init__(self, folder):
        self.folder, self.orbit = Path(folder), {}

    def __call__(self, i):
        if i not in self.orbit:
            self.orbit[i] = cr.Start(self.folder / f"orb{i}.pkl")
        return self.orbit[i]

    def parent(self, i, label):
        st = self(i)
        d = next(st.d[j] for j in np.flatnonzero(st.label == label) if boundary(st.d[j], st.g))
        return Parent(st.orb, d)


def stored(starts, rec):
    par = starts.parent(*rec["parent"])
    assert par.g.tolist() == rec["gram"]
    k = rec["known"]
    known = (sp.Matrix([[R(x) for x in r] for r in k["basis"]]),
             np.array([[float(Fr(x)) for x in r] for r in k["x"]]),
             np.array(k["null"]), np.array(k["nu"]))
    return Child(par, *(np.array(rec[k]) for k in ("x1", "x2")),
                 tuple(np.array(x) for x in rec["embedding"]), known)


def main():
    starts, command = Starts(sys.argv[1]), sys.argv[2]
    raw = json.loads(DATA.read_text())
    if command == "parents":
        for i in range(7):
            st, kinds = starts(i), Counter()
            for c in sorted(set(st.label.tolist())):
                d = st.d[np.flatnonzero(st.label == c)[0]]
                if boundary(d, st.g):
                    i1 = num(span(sp.Matrix.vstack(sp.eye(14), rat(d) / 2)))
                    g = i1 @ st.g @ i1.T
                    u = num(fa._lll(g))
                    kinds[invariants(np.round(u @ g @ u.T))] += 1
            print("orbit", i, invariants(np.round(st.g)), "shifts with a boundary",
                  sum(boundary(d, st.g) for d in st.d), "classes", sum(kinds.values()),
                  "parents", dict(kinds), flush=True)
    elif command == "scan":
        table = []
        for key in PARENTS:
            t, (found, count, _, _) = time.time(), scan(starts.parent(*key))
            print("parent", key, "pairs by number of families", count, f"{time.time() - t:.0f} s")
            for c, n in sorted(Counter(x[3] for x in found).items(), key=lambda x: -x[1]):
                print("  ", n, show(dict(c)), flush=True)
                table.append([list(key), n, [[*k, v] for k, v in c]])
        assert table == raw["table"], "differs from the stored table"
    elif command in ("model", "exact"):
        for name, rec in raw["models"].items():
            child = stored(starts, rec)
            for point, p in rec["points"].items():
                w = sp.Matrix([[R(x) for x in r] for r in p["plane"]]) * child.nb
                print(name, point, "y_n^2 =", p["y2"], flush=True)
                if command == "model":
                    now = report(child, w)
                    assert all(now[k] == p[k] for k in now), "differs from the stored data"
                elif p.get("exact"):
                    assert exact(child, w) == 0
    elif command == "zeros":
        rec = raw["models"]["A"]
        child, rng, hist = stored(starts, rec), np.random.default_rng(0), Counter()
        even, u = Even(child, child.model(child.generic())), child.timelike()
        end = time.time() + float(sys.argv[3])
        while time.time() < end:
            w2 = [R(int(x)) for x in u[min(len(u) - 1, int(rng.exponential(12)))]]
            line = [R(int(x), 2) for x in rng.integers(-1, 3, len(child.flat()))]
            n = 4 + even.net(child.plane(w2, line, "1/20"))
            hist[n] += 1
            if n == 0:
                print("N_b = N_f at", list(map(str, w2)), list(map(str, line)), flush=True)
        print(dict(sorted(hist.items())))


if __name__ == "__main__":
    main()
