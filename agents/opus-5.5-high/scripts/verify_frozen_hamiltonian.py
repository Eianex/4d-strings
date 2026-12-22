"""Independent check of the frozen models A and B: massless states and tachyons (Hamiltonian).

theta = -1 on N = E8(2) (8 left directions) and rotates the right-movers;
h = sigma (-1)^F e(p.delta), sigma = -1 on N. All the sectors are written with u = theta h, which
rotates only right-movers: theta^a h^al = u^a h^(a + al). The class extends
verify_610_hamiltonian.Model to a left twist in h and does not use Frozen, Setup.char, `sector`,
`expand` nor the modular engine front_a3.

Phases, for p = (left; right) in (fixed lattice)* + shift, r = H-momentum, w = (1, 0, 0, 0):
  sectors u^a    h: s^a e(p.delta - a h_u.delta - r.w) (-1)^(N oscillators) on p_N = 0; p and
                 sigma p are exchanged otherwise. V_q with q_N = 0 has sigma q = q, so this
                 character is exact and only the sign s is free (discrete torsion).
                 u: Gauss sum of verify-610 on fixed p; u^a = e(L0 - L0bar).
  sectors u^b h  u^b h = e(L0 - L0bar), so only u is needed. Its trace is the S transform of the
                 explicit trace of u^b h in the sector u^a (`dual`): a finite Fourier sum over the
                 glue group, with constants evaluated at tau = i.
Cocycles: `lifts` recomputes that theta^ and h^ commute and that the lift of u is the canonical one.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../verify_frozen_hamiltonian.py ORB.pkl
"""

import argparse
import itertools
import json
import math
import pickle
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp
from verify_610_hamiltonian import EPS, Model, W, e, short

from strings4d.front_a3 import _int_row_reduce, _lll

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_frozen_moduli.json"


def num(m):
    return np.array(m.tolist(), float)


def null(rows):
    """Integer basis (rows) of {n : n.M = 0}."""
    m = sp.Matrix(rows)
    den = sp.ilcm(*(sp.Rational(x).q for x in m))
    _, u, r = _int_row_reduce((den * m).tolist())
    return sp.Matrix(u[r:])


def lifts(gram, *maps):
    """Signs s_x with e^p -> (-1)^s_x(p) e^(p x), s_x = 0 on the lattice fixed by x, for the
    cocycle (-1)^(p.low.q); solved here by brute force over GF(2)."""
    n = len(gram)
    low = np.tril(gram, -1) + np.diag(np.diag(gram) // 2)
    out = []
    for x in maps:
        d = (x @ low @ x.T - low) % 2
        quad = np.triu(d, 1)
        assert (d == d.T).all() and not np.diag(d).any()
        fix = np.array(null(x - np.eye(n, dtype=int)).tolist(), dtype=int)
        eq = [(int("".join(map(str, v % 2)), 2) << 1) | int(v @ quad @ v % 2) for v in fix]
        piv = []
        for row in eq:
            for q in piv:
                row = min(row, row ^ q)
            if row:
                assert row > 1
                piv = [min(q, q ^ row) if (q ^ row).bit_length() < q.bit_length() else
                       (q ^ row if q >> (row.bit_length() - 1) & 1 else q) for q in piv] + [row]
        line = np.zeros(n, dtype=int)
        for q in piv:
            line[n - (q.bit_length() - 1)] = q & 1
        out.append(lambda p, quad=quad, line=line: int((p @ quad @ p + line @ p) % 2))
        assert not any(out[-1](v) for v in fix)
    return out


class FrozenModel(Model):
    def __init__(self, orb, d, s=1):
        self.s, self.seen = s, defaultdict(set)
        self.gl, self.gr = num(orb.gram_l), num(orb.gram_r)
        self.g = self.gl - self.gr
        g = orb.gram_l - orb.gram_r
        one = sp.eye(28)
        odd = null(orb.A + one)
        big = null(odd * orb.gram_r * odd.T) * odd                         # N
        nn = big * g * big.T
        assert big.rows == 8 and nn.det() == 2**8 and all(x % 2 == 0 for x in nn)
        self.sig = one - 2 * g * big.T * nn.inv() * big
        assert all(x.is_integer for x in self.sig)
        self.actx = orb.A * self.sig
        self.act = num(self.actx)
        self.nproj = num(g * big.T * nn.inv() * big)
        self.ib = num(orb.lats[1].basis)
        self.delta = np.array(d, float) / 2 @ self.ib
        theta = np.array([float(x) for x in orb.h])
        self.h = theta + self.delta
        assert abs(theta @ self.nproj).max() < 1e-9
        self.v = np.array([float(x) for x in orb.v]) + W
        self.phil, self.phir = [0.] * 4, [float(x) for x in orb.phiR]
        self.er = {a: -.5 + sum(f * (1 - f) for f in ((a * p) % 1 for p in self.phir)) / 2
                   for a in range(4)}
        self.el = dict.fromkeys(range(4), -1.)
        self.fixed_basis, self.basis, self.deg = {}, {}, {}
        for al, b in itertools.product((0, 1), range(4)):
            x = self.actx**b * (self.sig if al else one)
            f = null(x - one)
            self.fixed_basis[al, b] = num(f)
            t = np.linalg.eigvals(num(x))
            det = abs(np.linalg.det(num(f * g * f.T)))
            self.deg[al, b] = math.sqrt(np.prod([abs(1 - z) for z in t if abs(1 - z) > 1e-5])
                                        / det)
        self.basis = {a: self.fixed_basis[0, a] for a in range(4)}
        # quantities used by Model.gauss and Model._constant for the cyclic group of u
        fu = self.basis[1]
        ig = fu @ self.g @ fu.T
        self.ub, self.igi = fu, np.linalg.inv(ig)
        self.vol = math.sqrt(round(abs(np.linalg.det(ig))))
        self.glue = self._glue(ig)
        self.k = {a: self._const(a) for a in (2, 3)}
        self.glues = {}
        x = np.array((self.actx**3).tolist(), int)
        gi = np.array(g.tolist(), int)
        self.order_six = not (np.diag(gi @ x.T) % 2).any()                 # p.u^3 p even
        a, sg, u = (np.array(m.tolist(), int) for m in (orb.A, self.sig, self.actx))
        la, ls, lu = lifts(gi, a, sg, u)
        basis = np.eye(28, dtype=int)
        self.commute = all((ls(p) + la(p @ sg)) % 2 == (la(p) + ls(p @ a)) % 2 for p in
                           [*basis, *(basis[i] + basis[j] for i in range(28) for j in range(i))])
        self.canonical = all((ls(p) + la(p @ sg)) % 2 == lu(p)
                             for p in np.array(null(self.actx - one).tolist(), int))

    # ------------------------------------------------------------- the cyclic group of u
    def gauss(self, a, k):
        """G_a(k) with the glue group of the lattice fixed by u."""
        gram = self.ub @ self.g @ self.ub.T
        q = np.einsum("ni,ij,nj->n", self.glue, gram, self.glue)
        return (e(-a * q / 2)[None] * e(k @ self.g @ self.ub.T @ self.glue.T)).sum(1)

    def _const(self, a):
        """K_a, as in verify_610_hamiltonian.Model._constant, with 22 fixed left directions."""
        half, sign = (0, 1) if a == 2 else (.5, -1)
        t = 1j - a
        src = np.conj(self._osc(self.phir, 1, 0, t) * self._fermi(1, 0, half, 1, t))
        src *= np.exp(-1j * np.pi * a * self.ip(self.h, self.h)) / self.vol * e(a * (22 - 4) / 24)
        tgt = np.conj(self._osc(self.phir, a, 1, 1j) * self._fermi(a, 1, 0, sign, 1j))
        return src / tgt

    def level(self, a, p, r):
        """u^a = e(L0 - L0bar) in the sector u^a, without oscillators."""
        x = a * self.v
        return e(np.einsum("ni,ij,nj->n", p, self.g, p) / 2 - r @ x + x @ x / 2 - .5 - self.er[a])

    def trace_u(self, a, p, r):
        """Trace of u over the fixed points of the sector u^a, a = 1, 2, 3, momenta fixed by u."""
        if a == 1:
            return self.level(1, p, r)
        return self.k[a] * self.gauss(a, p - a * self.h) * e(p @ self.g @ self.h - r @ self.v)

    def h_phase(self, a, p, r):
        return self.s**a * e(p @ self.g @ self.delta - a * self.ip(self.h, self.delta) - r @ W)

    # ------------------------------------------------------------- traces in the sectors u^b h
    def explicit(self, a, b, p, r):
        """Trace of u^b h over the fixed points of the sector u^a (p_N = 0, fixed by u^b)."""
        out = self.h_phase(a, p, r) * (self.deg[0, a] if b % a == 0 else 1)
        k, rest = divmod(b, a)
        for _ in range(k):
            out = out * self.level(a, p, r)
        if rest == a - 1 and a > 1 and rest:                               # u^(a-1) = u^a u^-1
            u = self.trace_u(a, p, r)
            out = out * (u if rest == 1 and a == 2 else self.level(a, p, r) * np.conj(u))
        elif rest:
            raise NotImplementedError
        return out

    def _finite(self, a, b):
        """(M/M0 representatives, vol M0), M = {k in (lattice fixed by u^a)*, k_N = 0, u^b k = k},
        M0 = M in the Narain lattice."""
        if (a, b) not in self.glues:
            f = sp.Matrix(np.round(self.basis[a]).astype(int).tolist())
            g = sp.Matrix(np.round(self.g).astype(int).tolist())
            one = sp.eye(28)
            dual = (f * g * f.T).inv() * f
            cond = sp.Matrix.hstack(self.actx**b - one, one - self.sig)
            m = null(dual * cond) * dual
            m0 = null(sp.Matrix.hstack(cond, self.actx**a - one))
            gram0 = m0 * g * m0.T
            gens = m * g * m0.T * gram0.inv()                              # in the basis of m0
            den = int(sp.ilcm(*(sp.Rational(x).q for x in gens)))
            gi = np.array((den * gens).tolist(), int) % den
            seen, todo = {(0,) * m0.rows}, [np.zeros(m0.rows, int)]
            while todo:
                x = todo.pop()
                for y in gi:
                    z = (x + y) % den
                    if tuple(z) not in seen:
                        seen.add(tuple(z))
                        todo.append(z)
            reps = np.array(sorted(seen)) / den @ num(m0)
            self.glues[a, b] = reps, math.sqrt(abs(gram0.det()))
        return self.glues[a, b]

    def _pair_osc(self, x, y, tau):
        """Oscillators (bosons, without zero modes) of the pair (u^a h^al, u^b h^be); directions
        fixed by both give eta^-1 per boson."""
        (a, al), (b, be) = x, y
        left = [(al / 2, be / 2)] * 4
        right = [(a * p, b * p) for p in self.phir]
        out = 1
        for side, pairs in ((0, left), (1, right)):
            z = 1
            for f, c in pairs:
                z *= self._plane(f % 1, c, tau)
            out *= np.conj(z) if side else z
        return out

    @staticmethod
    def _plane(f, c, tau):
        q = np.exp(2j * np.pi * tau)
        n = np.arange(60)
        z = np.exp(2j * np.pi * tau * (f * (1 - f) / 2 - 1 / 12))
        ph = np.exp(2j * np.pi * c)
        for up, w in ((n + f, ph), (n + 1 - f, 1 / ph)):
            up = up[up > 1e-9]
            z /= np.prod(1 - w * q**up)
        return z

    def dual(self, a, b, p, r):
        """Trace of u^-a over the fixed points of the sector u^b h, momenta p fixed by u^a."""
        reps, vol = self._finite(a, b)
        m = reps + a * self.h
        s, t = a * self.v, b * self.v + W
        zero = np.zeros(4) + s                                             # one H-momentum, n = 0
        f = self.explicit(a, b, m, zero) * e(zero @ t)
        ft = np.zeros(len(p), complex)
        for lo in range(0, len(p), 500):
            ft[lo:lo + 500] = e(-(p[lo:lo + 500] @ self.g @ m.T)) @ f
        ratio = self._pair_osc((a, 0), (b, 1), 1j) / self._pair_osc((b, 1), (-a, 0), 1j)
        return ft / vol * ratio * e(s @ (r - t))

    # ------------------------------------------------------------- states
    def momenta_of(self, sector, shift, pl2, pr2):
        b = self.fixed_basis[sector]
        gb = b @ self.g @ b.T
        dual = np.linalg.inv(gb) @ b
        u = np.array(_lll(dual @ (self.gl + self.gr) @ dual.T).tolist(), float)
        dual = u @ dual
        off = shift @ self.g @ b.T @ np.linalg.inv(u)
        x = short(dual @ (self.gl + self.gr) @ dual.T, off - np.round(off), pl2 + pr2)
        p = x @ dual
        left, r2 = (np.einsum("ni,ij,nj->n", p, m, p) for m in (self.gl, self.gr))
        ok = (left <= pl2 + EPS) & (r2 <= pr2 + EPS)
        return p[ok], left[ok], r2[ok]

    def states(self, b, al, below=False):
        """States of the sector u^b h^al: {(6 charges, 6 r): number}, and the number of candidates
        before the projections."""
        e_l = -.5 if al else -1.
        shift, spin = b * self.h + al * self.delta, b * self.v + al * W
        rs = []
        for cls in (0., .5):
            for n in itertools.product(range(-5, 6), repeat=4):
                n = np.array(n) + cls
                if round(n.sum()) % 2 == (1 if cls == 0 else 0):
                    r = n + spin
                    en = r @ r / 2 + self.er[b]
                    if en <= (-10 * EPS if below else EPS):
                        rs.append((r, en))
        raw, out = 0, defaultdict(complex)
        if not rs:
            return {}, 0
        p, l2, r2 = self.momenta_of((al, b), shift, -2 * e_l, -2 * min(x for _, x in rs))
        q = p @ self.g @ self.ib.T
        fixed = {c: abs(p @ np.linalg.matrix_power(self.act, c) - p).max(1) < EPS
                 for c in (1, 2, 3)}
        flat = abs(p @ self.nproj).max(1) < EPS
        for r, er in rs:
            nr = er + r2 / 2
            nl = nr - l2 / 2 - e_l
            good = (nr < -10 * EPS) if below else (abs(nr) < EPS)
            for step in (0., .5) if al else (0., 1.):
                i = np.flatnonzero(good & (abs(nl - step) < EPS))
                if not len(i):
                    continue
                kinds = [(1, 1)] if step == 0 else [(8, -1)] if al else [(14, 1), (8, -1)]
                raw += len(i) * sum(k for k, _ in kinds) * round(self.deg[al, b])
                tr = self._project(b, al, p[i], r, {c: x[i] for c, x in fixed.items()}, flat[i],
                                   kinds)
                for j, x in zip(i, tr, strict=True):
                    out[tuple(np.round(q[j] * 6).astype(int)),
                        tuple(np.round(r * 6).astype(int))] += x
        res = {}
        for k, c in out.items():
            n = round(c.real)
            if abs(c - n) > 1e-5 or n < 0:
                raise ArithmeticError((b, al, k, c))
            if n:
                res[k] = n
        return res, raw

    def _project(self, b, al, p, r, fixed, flat, kinds):
        total = sum(k for k, _ in kinds)
        if al:                                                             # only u is needed
            def tr(a):
                x = np.zeros(len(p), complex)
                ok = fixed[a]
                if ok.any():
                    x[ok] = self.dual(a, b, p[ok], r)
                self.seen[b, al, a] |= set(np.round(x[ok], 5))
                return x
            deg = self.deg[1, b]
            if b in (1, 2):
                return total * (deg + tr(1)) / 2
            return total * (deg + 2 * tr(1).real + 2 * tr(2).real + tr(3)) / 6
        hv = self.h_phase(b, p, r) * flat
        odd = sum(k * s for k, s in kinds) * hv                            # trace of h
        deg = self.deg[0, b]
        if b == 0:
            out = np.zeros(len(p), complex)
            uv = e(p @ self.g @ self.h - r @ self.v)
            for c in range(6):
                f = np.ones(len(p), bool) if c == 0 else fixed[min(c, 6 - c)]
                out += uv**c * f / 6
            return out * (total + odd) / 2
        if b == 1:
            return (total + odd) / 2
        t = np.where(fixed[1], self.trace_u(b, p, r), 0)
        self.seen[b, al, 1] |= set(np.round(t, 5))
        return (total + odd) / 2 * ((deg + t) / 2 if b == 2 else (deg + 2 * t.real) / 3)

    def gravitini(self):
        """{(a, al): massless states of helicity +-3/2 (left: spacetime oscillator, p_L = 0)}.
        `states` does not list them. Any of them means unbroken supersymmetry."""
        out = {}
        for b in range(4):                                                 # u^b h: no level 1/2
            p, l2, r2 = self.momenta_of((0, b), b * self.h, EPS, EPS)
            p = p[(l2 < EPS) & (r2 < EPS)]
            assert len(p) <= 1
            n = 0
            for m in itertools.product(range(-5, 6), repeat=4) if len(p) else ():
                r = np.array(m) + .5 + b * self.v
                if sum(m) % 2 == 1 and abs(r @ r / 2 + self.er[b]) < EPS:
                    fixed = {c: np.array([True]) for c in (1, 2, 3)}
                    n += self._project(b, 0, p, r, fixed, np.array([True]), [(1, 1)])[0]
            assert abs(n - round(np.real(n))) < 1e-5
            out[b, b % 2] = round(np.real(n)) * (2 if b in (1, 2) else 1)
        return out

    def run(self, below=False):
        """{(a, al): states} in the notation theta^a h^al, and the raw counts."""
        self.seen = defaultdict(set)
        out, raw = {}, {}
        for b, al in itertools.product(range(4), (0, 1)):
            out[b, (al + b) % 2], raw[b, (al + b) % 2] = self.states(b, al, below)
        return out, raw


def table(states, spin):
    """Counter of charges (with CPT conjugates of a = 1, 2) of bosons of |helicity| spin."""
    c = Counter()
    for (a, _), v in states.items():
        for (q, r), n in v.items():
            if r[0] % 6 == 0 and abs(r[0]) == 6 * spin:
                c[q] += n
                if a in (1, 2):
                    c[tuple(-x for x in q)] += n
    return c


def weyl(states, helicity=3):
    c = Counter()
    for (a, _), v in states.items():
        for (q, r), n in v.items():
            if r[0] == helicity:
                c[q] += n
            if a in (1, 2) and r[0] == -helicity:
                c[tuple(-x for x in q)] += n
    return c


def stored(m, name):
    return Counter({tuple(int(6 * Fr(y)) for y in x.split()): n for x, n in m[name]})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit", help="pickled orbifold of e6_no_susy_orbits.setup(5)")
    args = ap.parse_args()
    with open(args.orbit, "rb") as f:
        orb = pickle.load(f)["orb"]
    for m in json.loads(DATA.read_text())["models"]:
        for s in (1, -1):
            try:
                mod = FrozenModel(orb, [int(x) for x in m["d"]], s)
                st, raw = mod.run()
                ta, traw = mod.run(below=True)
            except ArithmeticError as err:
                print(m["d"], "s", s, "not a representation:", err)
                continue
            print(m["d"], "s", s, "| gravitini", mod.gravitini(), "order 6:", mod.order_six,
                  "commute:", mod.commute, "canonical:", mod.canonical,
                  "deg", {k: round(x, 6) for k, x in mod.deg.items()})
            for k in sorted(st):
                print("  sector", k, "raw", raw[k], "massless", sum(st[k].values()),
                      "| tachyons raw", traw[k], "projected", sum(ta[k].values()))
            ref = stored(m, "weyl")
            diff = {h: sum(abs(ref[q] - weyl(st, h)[q]) for q in {*ref, *weyl(st, h)})
                    for h in (3, -3)}
            print("  differences: Weyl (helicity +, -)", diff, *(
                (name, sum(abs(stored(m, name)[q] - table(st, sp_)[q])
                           for q in {*stored(m, name), *table(st, sp_)}))
                for name, sp_ in (("scalars", 0), ("vectors", 1))), flush=True)


if __name__ == "__main__":
    main()
