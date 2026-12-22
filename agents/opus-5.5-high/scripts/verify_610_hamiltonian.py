"""Independent check of R6050: massless states and tachyons of model 610, Hamiltonian picture.

States are enumerated sector by sector, theta^a h^al with a = 0..3 (4 and 5 are CPT conjugates):
left momenta p in I_a* + a h + al delta (I_a = lattice fixed by theta^a), right H-momenta
r in (V + S of D4) + a v + al w with w = (1, 0, 0, 0), so that (-1)^F = exp(-2 pi i r.w), twisted
oscillators and fixed-point degeneracy. Nothing of `Split`, `sector`, `spectrum`, `weyl` or
`front_a3.Orbifold.expand` is used; only the lattice, the twist and the shifts are read, and `_lll`
for a change of basis.

Action on a state of the sector (a, al):
  h          s^a e(p.delta - r.w - al (delta^2 - w^2)/2), s = +-1 the discrete torsion (free choice)
  theta^a h^al = e(L0 - L0bar)  (level matching)
  theta      a = 0: s^al e((p - al delta).h - r.v) on fixed p (other p: one combination per orbit)
             a = 1: fixed by the two rules above
             a = 2, 3: trace s^al K_a G_a(k) e((p - al delta).h - r.v) on fixed p,
             p = a h + al delta + k, with G_a(k) = sum over I*/I of e(-a g^2/2 + k.g), from the
             Poisson sum of the theta sector,
             and the constant K_a from Z(a, 1)(tau) = Z(1, 0)(-1/tau - a) at tau = i.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts
    python .../verify_610_hamiltonian.py ORB.pkl FULL.pkl
(ORB = pickled orbifold of e6_no_susy_orbits.setup(5), FULL = stored states of the exact engine).
"""

import cmath
import itertools
import json
import math
import pickle
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr

import numpy as np

from strings4d.front_a3 import _lll

PI = math.pi
D610 = (0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 0, 0)
W = np.array([1., 0, 0, 0])
EPS = 1e-6


def e(x):
    return np.exp(2j * PI * np.asarray(x))


def short(form, c, bound):
    """All n + c (n integer) with (n + c) form (n + c)^T <= bound, breadth first."""
    low = np.linalg.cholesky(form)
    n = len(form)
    x, left = np.zeros((1, n)), np.array([bound + EPS])
    for j in range(n - 1, -1, -1):
        rest = x[:, j + 1:] @ low[j + 1:, j]
        rad, mid = np.sqrt(left), -rest
        lo = np.ceil((mid - rad) / low[j, j] - c[j] - 1e-9)
        hi = np.floor((mid + rad) / low[j, j] - c[j] + 1e-9)
        cnt = np.maximum(hi - lo + 1, 0).astype(int)
        idx = np.repeat(np.arange(len(x)), cnt)
        off = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        x = x[idx]
        x[:, j] = lo[idx] + off + c[j]
        left = left[idx] - (x[:, j] * low[j, j] + rest[idx]) ** 2
        ok = left > -1e-9
        x, left = x[ok], np.maximum(left[ok], 0)
    return x


class Model:
    def __init__(self, orb, d, s):
        def num(m):
            return np.array(m.tolist(), float)
        self.s = s
        self.gl, self.gr = num(orb.gram_l), num(orb.gram_r)
        self.g = self.gl - self.gr
        self.act = num(orb.A)
        self.basis = {a: num(orb.lats[b].basis) for a, b in ((0, 6), (1, 1), (2, 2), (3, 3))}
        self.ib = self.basis[1]
        self.h = np.array([float(x) for x in orb.h])
        self.delta = np.array(d, float) / 2 @ self.ib
        self.v = np.array([float(x) for x in orb.v])
        self.phil = [float(x) for x in orb.phiL]
        self.phir = [float(x) for x in orb.phiR]
        # vacuum energies and left twisted planes
        self.el = {a: -1 + sum(f * (1 - f) for f in ((a * p) % 1 for p in self.phil)) / 2
                   for a in range(4)}
        self.er = {a: -.5 + sum(f * (1 - f) for f in ((a * p) % 1 for p in self.phir)) / 2
                   for a in range(4)}
        ig = self.ib @ self.g @ self.ib.T
        self.dual = np.linalg.inv(ig) @ self.ib                            # basis of I*
        self.igi = np.linalg.inv(ig)
        self.vol = math.sqrt(round(np.linalg.det(ig)))
        self.deg = {}
        for a in range(4):
            t = np.linalg.eigvals(np.linalg.matrix_power(self.act, a)) if a else np.ones(1)
            b = self.basis[a]
            det = abs(np.linalg.det(b @ self.g @ b.T))
            self.deg[a] = math.sqrt(np.prod([abs(1 - x) for x in t if abs(1 - x) > 1e-5]) / det)
        self.glue = self._glue(ig)
        self.k = {a: self._constant(a) for a in (2, 3)}

    def ip(self, x, y):
        return x @ self.g @ y

    def _glue(self, ig):
        """Representatives of I*/I (coordinates in the basis of I)."""
        gens, seen, todo = np.linalg.inv(ig), {}, [np.zeros(len(ig))]
        while todo:
            x = todo.pop() % 1
            k = tuple(np.round(x * 6).astype(int) % 6)
            assert np.abs(x * 6 - np.round(x * 6)).max() < 1e-6
            if k not in seen:
                seen[k] = np.array(k) / 6
                todo += [x + y for y in gens]
        out = np.array(list(seen.values()))
        assert len(out) == round(np.linalg.det(ig))
        return out

    def gauss(self, a, k):
        """G_a(k), k = rows of vectors of I*."""
        ig = np.linalg.inv(self.igi)
        q = np.einsum("ni,ij,nj->n", self.glue, ig, self.glue)
        return (e(-a * q / 2)[None] * e(k @ self.g @ self.ib.T @ self.glue.T)).sum(1)

    # characters without the left lattice sum, sector a, theta^b inserted, all n in Z^4 with sign^n
    def _osc(self, angles, a, b, tau):
        out = 1
        for p in angles:
            f, c = (a * p) % 1, cmath.exp(2j * PI * b * p)
            z = cmath.exp(2j * PI * tau * (f * (1 - f) / 2 - 1 / 12))
            for n in range(60):
                for shift, ph in ((n + f, c), (n + 1 - f, 1 / c)):
                    if shift > 1e-9:
                        z /= 1 - ph * cmath.exp(2j * PI * tau * shift)
            out *= z
        return out

    def _fermi(self, a, b, half, sign, tau):
        """Sum over n in Z^4 + half (1, 1, 1, 1) of sign^(sum of n - half), r = n + a v."""
        out = 1
        for v in self.v:
            n = np.arange(-40, 41)
            r = n + half + a * v
            out *= (float(sign) ** np.abs(n) * np.exp(1j * PI * tau * r**2) * e(b * v * r)).sum()
        return out

    def _constant(self, a):
        """K_a from Z(1, 0)(i - a) = Z(a, 1)(i), for one spin structure that does not vanish.

        V - S = sum over spin structures. T^-a S sends (NS, +) to (NS, +) for a = 2 and (R, +), with
        coefficient -1/2, to (NS, (-1)^n), with coefficient -1/2, for a = 3 (there (NS, +) is 0)."""
        half, sign = (0, 1) if a == 2 else (.5, -1)
        t = 1j - a
        src = self._osc(self.phil, 1, 0, t) * np.conj(
            self._osc(self.phir, 1, 0, t) * self._fermi(1, 0, half, 1, t))
        # Poisson sum over I; eta^-14 of the fixed left directions and conj(eta^-4) of the fermions.
        # The spacetime bosons give |eta|^-4: no phase. Moduli agree because |eta(i - a)| = eta(i).
        src *= np.exp(-1j * PI * a * self.ip(self.h, self.h)) / self.vol * e(a * (14 - 4) / 24)
        tgt = self._osc(self.phil, a, 1, 1j) * np.conj(
            self._osc(self.phir, a, 1, 1j) * self._fermi(a, 1, 0, sign, 1j))
        assert abs(tgt) > 1e-9
        return src / tgt

    # ------------------------------------------------------------- enumeration
    def right(self, a, al, top):
        """H-momenta r with r^2/2 + E_R <= top: [(r, energy)]; all right oscillators at zero."""
        out, c = [], a * self.v + al * W
        for cls in (0., .5):
            for n in itertools.product(range(-4, 5), repeat=4):
                n = np.array(n) + cls
                if round(n.sum()) % 2 == (1 if cls == 0 else 0):           # V, and one spinor class
                    r = n + c
                    en = r @ r / 2 + self.er[a]
                    if en <= top + EPS:
                        out.append((r, en))
        return out

    def momenta(self, a, al, pl2, pr2):
        """p in I_a* + a h + al delta with p_L^2 <= pl2, p_R^2 <= pr2."""
        b = self.basis[a]
        gb = b @ self.g @ b.T
        dual = np.linalg.inv(gb) @ b
        maj = dual @ (self.gl + self.gr) @ dual.T
        u = np.array(_lll(maj).tolist(), float)
        dual = u @ dual
        maj = dual @ (self.gl + self.gr) @ dual.T
        off = (a * self.h + al * self.delta) @ self.g @ b.T @ np.linalg.inv(u)
        x = short(maj, off - np.round(off), pl2 + pr2)
        p = x @ dual
        left, r2 = (np.einsum("ni,ij,nj->n", p, m, p) for m in (self.gl, self.gr))
        ok = (left <= pl2 + EPS) & (r2 <= pr2 + EPS)
        return p[ok], left[ok], r2[ok]

    def left_osc(self, a, level):
        """[(number of states, theta eigenvalue)] of left oscillators with N = level (0, 1/2, 1)."""
        if abs(level) < EPS:
            return [(1, 1)]
        if a % 2 == 0:
            return [(14, 1), (8, -1)] if abs(level - 1) < EPS else []
        return [(8, -1)] if abs(level - .5) < EPS else []

    def states(self, a, al, below=False):
        """{(charge, r): multiplicity}; massless, or with below the level-matched tachyons.

        Also counts the candidates before the projection by h and theta (self.raw)."""
        rs = self.right(a, al, -EPS * 10 if below else 0.)
        self.raw, out = 0, defaultdict(complex)
        if not rs:
            return {}
        rmin = min(x for _, x in rs)
        p, l2, r2 = self.momenta(a, al, -2 * self.el[a], -2 * rmin)
        fixed = {b: np.abs(p @ np.linalg.matrix_power(self.act, b) - p).max(1) < EPS
                 for b in range(1, 4)}
        q = p @ self.g @ self.ib.T
        sh = a * self.h + al * self.delta
        ph_h = p @ self.g @ self.delta - al * (self.ip(self.delta, self.delta) - 1) / 2
        ph_t = (p - al * self.delta) @ self.g @ self.h     # delta.h = 1/2 mod 1 is possible
        gauss = self.gauss(a, p - sh) if a in (2, 3) else None
        for r, er in rs:
            nr = er + r2 / 2
            nl = nr - l2 / 2 - self.el[a]                     # left oscillator number needed
            good = (nr < -10 * EPS) if below else (np.abs(nr) < EPS)
            for i in np.flatnonzero(good):
                for num, sg in self.left_osc(a, nl[i]):
                    self.raw += num * round(self.deg[a])
                    hv = self.s**a * e(ph_h[i] - r @ W)
                    assert abs(abs(hv.real) - 1) < 1e-5
                    if hv.real < 0:
                        continue
                    th = self.s**al * e(ph_t[i] - r @ self.v)
                    if a == 0:
                        tr = sum((th * sg) ** b for b in range(6)
                                 if b == 0 or fixed_power(fixed, b)[i]) / 6
                    elif a == 1:
                        tr = 1
                    else:
                        t1 = self.k[a] * gauss[i] * th * sg if fixed[1][i] else 0
                        self.seen[a, complex(np.round(t1, 6))] += 1
                        tr = (1 + t1) / 2 if a == 2 else (2 + 2 * np.real(t1)) / 3
                    key = tuple(np.round(q[i] * 6).astype(int)), tuple(np.round(r * 6).astype(int))
                    out[key] += num * tr
        res = {}
        for k, c in out.items():
            n = round(c.real)
            assert abs(c - n) < 1e-5 and n >= 0, (a, al, k, c)
            if n:
                res[k] = n
        return res


def fixed_power(fixed, b):
    return fixed[math.gcd(b, 6)]


def stored(states):
    out = Counter()
    for (x, _, r), m in states.items():
        out[tuple(int(6 * Fr(y)) for y in x), tuple(int(6 * Fr(y)) for y in r)] += m
    return dict(out)


def main(orb_file, full_file):
    with open(orb_file, "rb") as f:
        orb = pickle.load(f)["orb"]
    with open(full_file, "rb") as f:
        full = pickle.load(f)
    report = {}
    for s in (1, -1):
        mod = Model(orb, D610, s)
        mod.seen = Counter()
        print("s", s, "degeneracies", mod.deg, "K", mod.k)
        for a, al in itertools.product(range(4), (0, 1)):
            mine = mod.states(a, al)
            raw = mod.raw
            tach = mod.states(a, al, below=True)
            line = {"massless": sum(mine.values()), "raw": raw, "tachyons": sum(tach.values()),
                    "tachyons_raw": mod.raw}
            for key in ((5, 610, 1), (5, 610, -1)):
                if key in full:
                    ref = stored(full[key][1][a, al])
                    for name, f in (("r", lambda r: r), ("-r", lambda r: tuple(-x for x in r))):
                        line[f"differences eps {key[2]:+d} {name}"] = sum(
                            abs(ref.get(k, 0) - n) for k, n in Counter(
                                {(q, f(r)): n for (q, r), n in mine.items()}).items()) + sum(
                            n for (q, r), n in ref.items() if (q, f(r)) not in mine)
            report[f"{s} {a} {al}"] = line
            print(a, al, line, flush=True)
        print("traces of theta met", dict(mod.seen))
    return report


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:3])))
