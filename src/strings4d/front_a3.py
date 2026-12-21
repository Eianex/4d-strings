"""Front A-3: an exact SL(2, Z) engine for cyclic lattice orbifolds whose twist is a rotation
(not a shift), and the full spectrum of the (6A | Z6-II) model.

Author: opus-5.5-high (2026-12-17). Note: notes/front-a-3.md (R1120-R1127). Issue #605.

Idea (Narain-Sarmadi-Vafa, Nucl. Phys. B288 (1987) 551; Vafa, Nucl. Phys. B273 (1986) 592):
a Z_N orbifold is fixed by its untwisted traces Z(0, d) = Tr_untwisted g^d q^L0 qbar^Lbar0.
Every other Z(a, b) (sector g^a, g^b inserted) is Z(0, d) composed with an SL(2, Z) element,
Z(a, b)(gamma tau) = Z((a, b) gamma)(tau), with d = gcd(a, b, N). We write each untwisted trace
as a product of objects with *exact* modular rules:

- one-dimensional theta functions with characteristics,
  theta[al, be](tau) = sum_n q^{(n+al)^2/2} exp(2 pi i (n+al) be):
  T: theta[al, be] -> exp(-i pi al (al+1)) theta[al, al+be+1/2];
  S: theta[al, be](-1/tau) = (-i tau)^{1/2} exp(2 pi i al be) theta[be, -al](tau).
  A complex boson rotated by exp(2 pi i phi) contributes -2 sin(pi phi) eta / theta[1/2, 1/2+phi];
  a complex fermion with twist v contributes theta[al, be + v] / eta (GSO sum over al, be);
- the theta function of the g^d-invariant lattice Lambda_d (even, indefinite) with a
  characteristic, Theta[mu, nu] = sum_{p in Lambda+mu} q^{pL^2/2} qbar^{pR^2/2} exp(2 pi i p.nu):
  T: exp(-i pi mu^2) Theta[mu, nu+mu];
  S: (weight) |A|^{-1/2} exp(2 pi i mu.nu) sum_{gamma in Lambda*/Lambda} Theta[nu+gamma, -mu].

The shift h enters as nu = d h; the fixed-point degeneracies and all phases come out of the
transformations. Characteristics carry the charge and helicity labels (a Jacobi-form refinement),
so every Z(a, b) is known state by state. Two exact checks follow:

1. closure: Z(a, b) built along a canonical word satisfies Z(a, b)|T = Z(a, a+b) and
   Z(a, b)|S = Z(b, -a) for all 36 pairs (full one-loop modular invariance);
2. the projection (1/N) sum_b Z(a, b) is a non-negative integer on every massless state.

Benchmarks: the symmetric E8 x E8 orbifolds T^6/Z3 and T^6/Z6-II with the standard embedding
(net 36 and 24 families of 27 of E6: chi/2 with chi = 72 and 48).
"""

from __future__ import annotations

import cmath
import itertools
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

from strings4d.leech import _int_row_reduce

HALF = Fr(1, 2)
DATA = Path(__file__).with_name("front_a3_leech.json")


def e2pi(x) -> complex:
    """exp(2 pi i x) for a rational x (reduced mod 1 first, for accuracy)."""
    x = Fr(x) % 1
    return cmath.exp(2j * math.pi * float(x))


# ======================================================================= one-dimensional thetas

def theta_numeric(al, be, tau: complex, nmax: int = 60) -> complex:
    """theta[al, be](tau) by direct summation (for tests)."""
    s = 0j
    for n in range(-nmax, nmax + 1):
        r = n + float(al)
        s += cmath.exp(1j * math.pi * tau * r * r + 2j * math.pi * r * float(be))
    return s


def eta_numeric(tau: complex, nmax: int = 200) -> complex:
    q = cmath.exp(2j * math.pi * tau)
    p = cmath.exp(2j * math.pi * tau / 24)
    for m in range(1, nmax):
        p *= 1 - q ** m
    return p


def _canon_theta(al: Fr, be: Fr, negate: bool) -> tuple[Fr, Fr, Fr]:
    """Canonical characteristic for theta[al, be]: al, be in [0, 1). Returns (al, be, phase) with
    theta[al_in, be_in] = exp(2 pi i phase) theta[al, be]. theta[al+1, be] = theta[al, be] and
    theta[al, be+1] = exp(2 pi i al) theta[al, be] preserve the labels n + al. With negate
    (unrefined boson factors) theta[-al, -be] = theta[al, be] is also used."""
    def red(a, b):
        a0 = a % 1
        k = (b - (b % 1))
        return a0, b % 1, a0 * k
    a1, b1, ph1 = red(al, be)
    if not negate:
        return a1, b1, ph1
    a2, b2, ph2 = red(-al, -be)
    return (a1, b1, ph1) if (a1, b1) <= (a2, b2) else (a2, b2, ph2)


# A non-lattice factor: (side, role, idx, al, be). side 'L' (holomorphic) or 'R' (enters through
# complex conjugation), role 'B' (boson: theta^{-1}, unrefined) or 'F' (fermion: theta^{+1},
# refined by its label; idx = 0 spacetime, 1..3 internal planes).

def _factor_T(f):
    side, role, idx, al, be = f
    pw = -1 if role == "B" else 1
    ph = -al * (al + 1) / 2                      # exp(-i pi al(al+1)) = exp(2 pi i ph)
    a, b, ph2 = _canon_theta(al, al + be + HALF, role == "B")
    tot = pw * (ph + ph2)
    return (side, role, idx, a, b), (-tot if side == "R" else tot)


def _factor_S(f):
    side, role, idx, al, be = f
    pw = -1 if role == "B" else 1
    ph = al * be
    a, b, ph2 = _canon_theta(be, -al, role == "B")
    tot = pw * (ph + ph2)
    return (side, role, idx, a, b), (-tot if side == "R" else tot)


def theta_series(al: Fr, be: Fr, cut: Fr) -> list[tuple[Fr, Fr, complex]]:
    """theta[al, be] = sum_r q^{r^2/2} exp(2 pi i r be), r in Z + al, terms with r^2/2 <= cut:
    list of (label r, exponent, coefficient)."""
    out = []
    n = int(math.isqrt(int(2 * cut) + 1)) + 2
    for k in range(-n - 1, n + 2):
        r = k + al
        if r * r / 2 <= cut:
            out.append((r, r * r / 2, e2pi(r * be)))
    return out


def _mul(s1: dict, s2: dict, cut: Fr) -> dict:
    out: dict = defaultdict(complex)
    for e1, c1 in s1.items():
        for e2, c2 in s2.items():
            if e1 + e2 <= cut:
                out[e1 + e2] += c1 * c2
    return dict(out)


def _geom(c: complex, e: Fr, cut: Fr, base: Fr) -> dict:
    """1 / (1 + c q^e) as a series, e > 0, exponents shifted so that base + exponent <= cut."""
    out = {Fr(0): 1 + 0j}
    k, t = 1, 1 + 0j
    while base + k * e <= cut:
        t *= -c
        out[k * e] = t
        k += 1
    return out


def inv_theta_series(al: Fr, be: Fr, cut: Fr) -> dict:
    """1 / theta[al, be] as a q-series up to exponent cut (Jacobi triple product with the
    characteristic al moved to (-1/2, 1/2])."""
    a = al % 1
    if a > HALF:
        a -= 1
    w = e2pi(be)
    lead = -a * a / 2
    s = {lead: e2pi(-a * be)}
    m = 1
    while lead + m - HALF - abs(a) <= cut or m == 1:
        fac = {Fr(0): 1 + 0j}
        k = 1
        while lead + k * m <= cut:                         # 1 / (1 - q^m)
            fac[Fr(k * m)] = 1 + 0j
            k += 1
        s = _mul(s, fac, cut)
        for e, c in ((m - HALF + a, w), (m - HALF - a, 1 / w)):
            if e == 0:
                assert abs(1 + c) > 1e-12, "theta vanishes identically"
                s = {x: y / (1 + c) for x, y in s.items()}
            else:
                s = _mul(s, _geom(c, e, cut, lead), cut)
        m += 1
        if m > int(cut - lead) + 3:
            break
    return s


def eta_series(power: int, cut: Fr) -> dict:
    s = {Fr(power, 24): 1 + 0j}
    for m in range(1, int(cut - Fr(power, 24)) + 2):
        if power >= 0:
            for _ in range(power):
                s = _mul(s, {Fr(0): 1, Fr(m): -1}, cut)
        else:
            fac = {Fr(k * m): 1 + 0j for k in range(0, int((cut - Fr(power, 24)) / m) + 2)}
            for _ in range(-power):
                s = _mul(s, fac, cut)
    return s


# ======================================================================= lattice part

def _lll(gram: np.ndarray, delta: float = 0.99) -> np.ndarray:
    """Unimodular U (integer) with U gram U^T LLL-reduced (gram positive definite, float)."""
    n = gram.shape[0]
    u = np.eye(n, dtype=object)
    g = gram.astype(float).copy()

    def gs(g):
        mu = np.zeros((n, n))
        bb = np.zeros(n)
        for i in range(n):
            for j in range(i):
                mu[i, j] = (g[i, j] - sum(mu[j, k] * mu[i, k] * bb[k] for k in range(j))) / bb[j]
            bb[i] = g[i, i] - sum(mu[i, k] ** 2 * bb[k] for k in range(i))
        return mu, bb

    k = 1
    mu, bb = gs(g)
    while k < n:
        for j in range(k - 1, -1, -1):
            r = round(mu[k, j])
            if r:
                t = np.eye(n, dtype=object)
                t[k, j] = -r
                u = t.dot(u)
                tf = t.astype(float)
                g = tf @ g @ tf.T
                mu, bb = gs(g)
        if bb[k] >= (delta - mu[k, k - 1] ** 2) * bb[k - 1]:
            k += 1
        else:
            u[[k - 1, k]] = u[[k, k - 1]]
            g[[k - 1, k]] = g[[k, k - 1]]
            g[:, [k - 1, k]] = g[:, [k, k - 1]]
            mu, bb = gs(g)
            k = max(k - 1, 1)
    return u


def _short_shifted(q: np.ndarray, c: np.ndarray, bound: float) -> list[tuple[int, ...]]:
    """All integer n with (n + c) q (n + c)^T <= bound (q positive definite, float)."""
    n = q.shape[0]
    L = np.linalg.cholesky(q)                     # q = L L^T
    # (n+c) q (n+c)^T = |(n+c) L|^2 ; L lower triangular: coordinate j involves n_i, i >= j
    out: list = []
    x = [0] * n

    def rec(j, partial):
        # contribution of column j: sum_{i >= j} (n_i + c_i) L[i, j]
        rest = sum((x[i] + c[i]) * L[i, j] for i in range(j + 1, n))
        lj = L[j, j]
        room = bound - partial
        if room < -1e-9:
            return
        rad = math.sqrt(max(room, 0.0)) / abs(lj) + 1e-9
        centre = -(rest / lj) - c[j]
        for v in range(math.ceil(centre - rad), math.floor(centre + rad) + 1):
            x[j] = v
            t = (v + c[j]) * lj + rest
            if j == 0:
                if partial + t * t <= bound + 1e-9:
                    out.append(tuple(x))
            else:
                rec(j - 1, partial + t * t)
        x[j] = 0

    rec(n - 1, 0.0)
    return out


class Lat:
    """An even lattice Lambda (rank r) inside Gamma, with basis rows `basis` (Gamma coordinates),
    Gram G = basis Gram basis^T, left and right Grams GL, GR (G = GL - GR)."""

    def __init__(self, basis, gram_l: sp.Matrix, gram_r: sp.Matrix):
        b = sp.Matrix(basis)
        maj = b * (gram_l + gram_r) * b.T
        u = _lll(np.array(maj.tolist(), dtype=float))
        b = sp.Matrix(u.tolist()) * b
        self.basis = b
        self.GL = b * gram_l * b.T
        self.GR = b * gram_r * b.T
        g = self.GL - self.GR
        assert all(x.is_integer for x in g) and all(g[i, i] % 2 == 0 for i in range(g.rows))
        self.G = np.array(g.tolist(), dtype=np.int64)
        self.r = g.rows
        dm = DomainMatrix.from_Matrix(g).convert_to(QQ)
        gi = dm.inv().to_Matrix()
        self.det = int(abs(dm.det()))
        self.adj = np.array((gi * self.det).tolist(), dtype=np.int64)       # det * G^-1
        self.signature = (int(np.linalg.matrix_rank(np.array(self.GL.tolist(), float))),
                          int(np.linalg.matrix_rank(np.array(self.GR.tolist(), float))))
        h, _, _ = _int_row_reduce(self.G.tolist())
        self.box = [abs(int(h[i][i])) for i in range(self.r)]
        assert math.prod(self.box) == self.det
        self.reps = np.array(list(itertools.product(*[range(x) for x in self.box])), dtype=np.int64)
        self.expo = int(sp.ilcm(*[sp.Rational(x).q for x in gi]))
        self.Ginv = gi
        self.Ginv_fr = [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row]
                        for row in gi.tolist()]
        dmaj = gi * (b * (gram_l + gram_r) * b.T) * gi
        dmf = np.array(dmaj.tolist(), dtype=float)
        u2 = _lll(dmf)
        self.dual_u = np.array(u2.tolist(), dtype=np.int64)                 # reduced dual coords
        self.dual_u_inv = np.array(sp.Matrix(u2.tolist()).inv().tolist(), dtype=np.int64)
        uf = self.dual_u.astype(float)
        self.dual_maj = uf @ dmf @ uf.T

    def coords(self, v) -> list[Fr]:
        """Lambda coordinates y (y basis = v) of a vector v in Lambda ⊗ Q (Gamma coordinates)."""
        sol = sp.Matrix(self.basis).T.solve(sp.Matrix(v))
        return [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in sol]


class LatVec:
    """A finite sum sum_k C_k Theta_Lambda[mu_k, nu_k]. MU: Lambda coordinates of mu times D
    (mod D);
    NU: dual coordinates (nu . b_i) times D (mod D)."""

    def __init__(self, lat: Lat, D: int, MU, NU, C):
        self.lat, self.D = lat, D
        self.MU = np.asarray(MU, dtype=np.int64).reshape(-1, lat.r)
        self.NU = np.asarray(NU, dtype=np.int64).reshape(-1, lat.r)
        self.C = np.asarray(C, dtype=complex)

    def scaled(self, c: complex) -> LatVec:
        return LatVec(self.lat, self.D, self.MU, self.NU, self.C * c)

    def canon(self, tol: float = 1e-13) -> LatVec:
        D = self.D
        mu = np.mod(self.MU, D)
        nu = np.mod(self.NU, D)
        k = (self.NU - nu) // D                 # nu = nu_can + lambda*, lambda* dual coords k
        ph = np.exp(2j * np.pi * (np.mod((mu * k).sum(1), D) / D))   # Theta[mu, nu_can + l*]
        c = self.C * ph
        keys = np.hstack([mu, nu])
        if len(keys) == 0:
            return self
        uk, inv = np.unique(keys, axis=0, return_inverse=True)
        cc = np.zeros(len(uk), dtype=complex)
        np.add.at(cc, inv.ravel(), c)
        keep = np.abs(cc) > tol
        r = self.lat.r
        return LatVec(self.lat, D, uk[keep, :r], uk[keep, r:], cc[keep])

    def T(self) -> LatVec:
        D, G = self.D, self.lat.G
        mg = self.MU @ G
        num = np.mod((mg * self.MU).sum(1), 2 * D * D)
        ph = np.exp(-1j * np.pi * num / (D * D))
        return LatVec(self.lat, D, self.MU, self.NU + mg, self.C * ph).canon()

    def S(self) -> LatVec:
        lat, D = self.lat, self.D
        det, adj, G = lat.det, lat.adj, lat.G
        ph0 = np.exp(2j * np.pi * np.mod((self.MU * self.NU).sum(1), D * D) / (D * D))
        w0 = self.C * ph0 / math.sqrt(det)
        nnu = -(self.MU @ G)                     # dual coords of -mu, times D
        nnu_c = np.mod(nnu, D)
        kfl = (nnu - nnu_c) // D
        outs_mu, outs_nu, outs_c = [], [], []
        groups: dict = defaultdict(list)
        for j in range(len(self.C)):
            groups[(self.NU[j].tobytes(), nnu_c[j].tobytes())].append(j)
        for _, js in groups.items():
            js = np.array(js)
            z = self.NU[js[0]]
            # mu' = nu + gamma: Lambda coords (z/D + k) adj / det, times D
            num = (z[None, :] + D * lat.reps) @ adj
            assert np.all(np.mod(num, det) == 0), "denominator D too small"
            ymu = num // det
            ph = np.exp(2j * np.pi * np.mod(ymu @ kfl[js].T, D) / D)   # |A| x g
            outs_mu.append(ymu)
            outs_nu.append(np.repeat(nnu_c[js[0]][None, :], len(ymu), axis=0))
            outs_c.append(ph @ w0[js])
        return LatVec(lat, D, np.vstack(outs_mu), np.vstack(outs_nu),
                      np.concatenate(outs_c)).canon()


# ======================================================================= the orbifold

class Orbifold:
    """Z_N orbifold of a (22, 6) Narain-type lattice Gamma (Gamma coordinates = Z^28) by
    g = (rotation, shift h). gram_l, gram_r: left/right Grams of Gamma; action: integer matrix
    (rows = images of basis vectors) of the rotation; h: shift (Gamma ⊗ Q coordinates, g-fixed,
    purely left). Angles: complex eigen-angles of g on the moving left / right directions;
    v: right fermion twist (helicity first)."""

    def __init__(self, N, gram_l, gram_r, action, h, left_angles, right_angles, v, name=""):
        self.N, self.name = N, name
        self.gram_l, self.gram_r = sp.Matrix(gram_l), sp.Matrix(gram_r)
        self.A = sp.Matrix(action)
        self.h = [Fr(x) for x in h]
        # Optional lift characters (front_a29, R2242): {d: dual coordinates z_j in {0, 1/2} on the
        # basis of the g^d-invariant lattice}, the eigenvalue (-1)^(2 z . y) of the lifted g^d on
        # the lattice states e^p (p = y . basis) when the lift is not trivial there. Empty: none.
        self.lift_z: dict[int, list[Fr]] = {}
        self.phiL = [Fr(x) for x in left_angles]
        self.phiR = [Fr(x) for x in right_angles]
        self.v = [Fr(x) for x in v]
        n = self.A.rows
        gram = self.gram_l - self.gram_r
        assert self.A * gram * self.A.T == gram
        assert self.A ** N == sp.eye(n)
        self.lats: dict[int, Lat] = {}
        for d in sorted({math.gcd(k, N) for k in range(N)}):
            if d == N:
                basis = sp.eye(n)
            else:
                m = (self.A ** d - sp.eye(n))
                _, u, r = _int_row_reduce(m.tolist())
                basis = sp.Matrix(u[r:])
            lat = Lat(basis, self.gram_l, self.gram_r)
            nl = 22 - 2 * sum(1 for p in self.phiL if (d * p) % 1)
            nr = 6 - 2 * sum(1 for p in self.phiR if (d * p) % 1)
            assert lat.signature == (nl, nr), (d, lat.signature, nl, nr)
            self.lats[d] = lat
        self.I = self.lats[1]
        hv = sp.Matrix([self.h])
        assert hv * self.A == hv, "shift must be g-fixed"
        assert (hv * self.gram_r * hv.T)[0] == 0
        self._z: dict = {}
        self._D = {d: 6 * N * lat.expo for d, lat in self.lats.items()}

    # ---------------------------------------------------------------- untwisted traces
    def untwisted(self, b: int) -> dict:
        """Z(0, b) for b | N (b = N: no insertion), as {nonlattice key: LatVec}."""
        d = math.gcd(b, self.N)
        lat, D = self.lats[d], self._D[d]
        y = lat.coords([b * x for x in self.h])
        z = [sum(y[i] * int(lat.G[i, j]) for i in range(lat.r)) for j in range(lat.r)]
        if d in self.lift_z:
            z = [x + s for x, s in zip(z, self.lift_z[d], strict=True)]
        assert all((x * D).denominator == 1 for x in z)
        nu = [int(x * D) for x in z]
        bl = [b * p for p in self.phiL if (b * p) % 1]
        br = [b * p for p in self.phiR if (b * p) % 1]
        coef = 1.0
        facs_b = []
        for p in bl:
            coef *= -2 * math.sin(math.pi * float(p))
            a1, b1, ph = _canon_theta(HALF, HALF + p, True)
            coef *= e2pi(-ph)
            facs_b.append(("L", "B", 0, a1, b1))
        for p in br:
            coef *= -2 * math.sin(-math.pi * float(p))
            a1, b1, ph = _canon_theta(HALF, HALF - p, True)
            coef *= e2pi(ph)                     # conjugated side: theta^{-1} -> phase conj
            facs_b.append(("R", "B", 0, a1, b1))
        out: dict = {}
        npos, nneg = lat.signature
        etaL = len(bl) - npos
        etaR = len(br) - nneg - 4
        for (al, be), s in (((0, 0), 1), ((0, HALF), -1), ((HALF, 0), -1), ((HALF, HALF), -1)):
            c = coef * 0.5 * s
            fac = list(facs_b)
            for i, vi in enumerate(self.v):
                a1, b1, ph = _canon_theta(Fr(al), Fr(be) - b * vi, False)
                c *= e2pi(-ph)                   # R side: conj
                fac.append(("R", "F", i, a1, b1))
            key = (etaL, etaR, tuple(sorted(f for f in fac if f[1] == "B"))
                   + tuple(f for f in fac if f[1] == "F"))
            lv = LatVec(lat, D, [[0] * lat.r], [nu], [c]).canon()
            out[key] = _add(out.get(key), lv)
        return out

    # ---------------------------------------------------------------- modular action
    @staticmethod
    def apply(z: dict, op: str) -> dict:
        out: dict = {}
        for (etaL, etaR, facs), lv in z.items():
            ph = Fr(0)
            nf = []
            for f in facs:
                g, p = (_factor_T if op == "T" else _factor_S)(f)
                nf.append(g)
                ph += p
            if op == "T":
                ph += Fr(etaL, 24) - Fr(etaR, 24)
            key = (etaL, etaR, tuple(sorted(f for f in nf if f[1] == "B"))
                   + tuple(f for f in nf if f[1] == "F"))
            nlv = (lv.T() if op == "T" else lv.S()).scaled(e2pi(ph))
            out[key] = _add(out.get(key), nlv)
        return {k: v for k, v in out.items() if len(v.C)}

    def word(self, a: int, b: int) -> tuple[int, str]:
        """(d, word) with (0, d) word = (a, b) mod N, by breadth-first search."""
        N = self.N
        target = (a % N, b % N)
        g = math.gcd(math.gcd(a % N, b % N), N)
        start = (0, g % N)
        if start == target:
            return g, ""
        seen = {start: ""}
        frontier = [start]
        while frontier:
            nxt = []
            for (x, y) in frontier:
                for op, (u, w) in (("T", (x, (x + y) % N)), ("S", (y, (-x) % N))):
                    if (u, w) not in seen:
                        seen[(u, w)] = seen[(x, y)] + op
                        if (u, w) == target:
                            return g, seen[(u, w)]
                        nxt.append((u, w))
            frontier = nxt
        raise ValueError(target)

    def Z(self, a: int, b: int) -> dict:
        key = (a % self.N, b % self.N)
        if key not in self._z:
            d, w = self.word(*key)
            z = self.untwisted(d if d else self.N)
            for op in w:
                z = self.apply(z, op)
            self._z[key] = z
        return self._z[key]

    def closure_defect(self, pairs=None) -> float:
        """max |difference| between Z(a,b)|T and Z(a,a+b), and Z(a,b)|S and Z(b,-a)."""
        N = self.N
        pairs = pairs or [(a, b) for a in range(N) for b in range(N)]
        worst = 0.0
        for a, b in pairs:
            z = self.Z(a, b)
            for op, tgt in (("T", (a, a + b)), ("S", (b, -a))):
                worst = max(worst, _distance(self.apply(z, op), self.Z(*tgt)))
        return worst

    # ---------------------------------------------------------------- expansions
    def expand(self, a: int, b: int, level=Fr(1, 12), below: bool = False) -> dict:
        """Coefficients of Z(a, b) on states with left and right exponents = level (massless:
        1/12), keyed by (U(1) charge, pL^2/2, fermion labels r). With below=True: all states with
        equal left and right exponents strictly below `level` (tachyons for level = 1/12), keyed by
        (charge, pL^2/2, r, exponent)."""
        out: dict = defaultdict(complex)
        for (etaL, etaR, facs), lv in self.Z(a, b).items():
            big = level + 2                     # every factor lead is > -2
            sl = eta_series(etaL, big)
            sr = eta_series(etaR, big)
            ferm = []
            for side, role, _idx, al, be in facs:
                if role == "B":
                    s = inv_theta_series(al, be, big)
                    if side == "L":
                        sl = _mul(sl, s, big)
                    else:
                        sr = _mul(sr, {k: v.conjugate() for k, v in s.items()}, big)
                else:
                    ferm.append((al, be))
            minr = min(sr) if sr else level
            # fermion label combinations
            fl = [{}]
            for al, be in ferm:
                nfl = []
                for st in fl:
                    for r, ex, c in theta_series(al, be, level - minr):
                        nfl.append({**st, len(st): (r, ex, c.conjugate())})
                fl = nfl
            fer = defaultdict(complex)
            for st in fl:
                ex = sum(t[1] for t in st.values())
                if ex + minr <= level:
                    c = 1 + 0j
                    for t in st.values():
                        c *= t[2]
                    fer[(tuple(t[0] for t in st.values()), ex)] += c
            if not sl or not fer:
                continue
            cutL = level - min(sl)
            cutR = level - minr - min(ex for _, ex in fer)
            for lab, pl2, pr2, cp in self._lattice_terms(lv, cutL, cutR):
                if below:
                    for el, cl in sl.items():
                        tot = el + pl2
                        if tot >= level:
                            continue
                        for (r, ex), cf in fer.items():
                            cr = sr.get(tot - pr2 - ex)
                            if cr is not None:
                                out[(lab, pl2, r, tot)] += cp * cl * cr * cf
                    continue
                cl = sl.get(level - pl2)
                if cl is None:
                    continue
                for (r, ex), cf in fer.items():
                    cr = sr.get(level - pr2 - ex)
                    if cr is None:
                        continue
                    out[(lab, pl2, r)] += cp * cl * cr * cf
        return {k: v for k, v in out.items() if abs(v) > 1e-9}

    def _lattice_terms(self, lv: LatVec, cutL, cutR):
        """[(label, pL^2/2, pR^2/2, coefficient)] for the lattice sum lv; label = (U(1) charge
        under I = Gamma^g, pL^2/2)."""
        lat, D = lv.lat, lv.D
        Q = D * lat.det
        bymu: dict = defaultdict(list)
        for m, n, c in zip(lv.MU, lv.NU, lv.C, strict=True):
            bymu[tuple(int(x) for x in m)].append((n, c))
        cls: dict = defaultdict(list)
        for m in bymu:
            dz = tuple(int(x) for x in np.mod(np.array(m) @ lat.G, D))
            cls[dz].append(m)
        res = []
        for dz, ms in cls.items():
            for key, Y, pl2, pr2, ch in self._coset_vectors(lat, D, dz, np.array(ms[0]),
                                                            Fr(cutL), Fr(cutR)):
                if key not in bymu:
                    continue
                cp = 0j
                for nn, c in bymu[key]:
                    t = sum(int(Y[i]) * int(nn[i]) for i in range(lat.r)) % (Q * D)
                    cp += c * cmath.exp(2j * math.pi * t / (Q * D))
                res.append((ch, pl2, pr2, cp))
        return res

    def _coset_vectors(self, lat: Lat, D: int, dz, m0, cutL: Fr, cutR: Fr):
        """Vectors p of the coset Lambda* + mu0 with pL^2/2 <= cutL, pR^2/2 <= cutR (cached):
        (mu key or None, Y = (D det) * Lambda coords, pL^2/2, pR^2/2, U(1) charge)."""
        ck = (id(lat), D, dz, cutL, cutR)
        cache_ = self.__dict__.setdefault("_vec_cache", {})
        if ck in cache_:
            return cache_[ck]
        det = lat.det
        Q = D * det
        bound = float(2 * (cutL + cutR)) + 1e-9
        ldl = int(sp.ilcm(*[sp.Rational(x).q for x in lat.GL]))
        gl = [[int(x * ldl) for x in row] for row in lat.GL.tolist()]
        gr = [[int(x * ldl) for x in row] for row in lat.GR.tolist()]
        mch = lat.basis * (self.gram_l - self.gram_r) * self.I.basis.T
        mch = [[int(x) for x in row] for row in mch.tolist()]
        c0d = [int(x) for x in (m0 @ lat.G)]                       # D * dual coords of mu0
        uinv = lat.dual_u_inv.tolist()
        uu = lat.dual_u.tolist()
        adj = lat.adj.tolist()
        r = lat.r
        cpd = [sum(c0d[i] * uinv[i][j] for i in range(r)) for j in range(r)]   # D * c'
        out = []
        for n in _short_shifted(lat.dual_maj, np.array([x / D for x in cpd]), bound):
            zr = [n[i] * D + cpd[i] for i in range(r)]
            zd = [sum(zr[i] * uu[i][j] for i in range(r)) for j in range(r)]   # D * dual coords
            Y = [sum(zd[i] * adj[i][j] for i in range(r)) for j in range(r)]   # Q * Lambda coords
            gy = [sum(gl[i][j] * Y[j] for j in range(r)) for i in range(r)]
            pl2 = Fr(sum(Y[i] * gy[i] for i in range(r)), 2 * ldl * Q * Q)
            gy = [sum(gr[i][j] * Y[j] for j in range(r)) for i in range(r)]
            pr2 = Fr(sum(Y[i] * gy[i] for i in range(r)), 2 * ldl * Q * Q)
            if pl2 > cutL or pr2 > cutR:
                continue
            key = tuple((y // det) % D for y in Y) if all(y % det == 0 for y in Y) else None
            ch = tuple(Fr(sum(Y[i] * mch[i][j] for i in range(r)), Q) for j in range(len(mch[0])))
            out.append((key, Y, pl2, pr2, ch))
        cache_[ck] = out
        return out

    # ---------------------------------------------------------------- spectrum
    def sector(self, a: int) -> dict:
        """Massless states of the g^a sector after projection: {(charge, r, pL^2/2): multiplicity}
        (summed over the g-orbit of momenta with that charge). r = H-momenta of the right-moving
        fermions, r[0] = spacetime helicity (+-1 vectors, +-1/2 fermions, 0 scalars). Raises if a
        count is not a non-negative integer."""
        acc: dict = defaultdict(complex)
        for b in range(self.N):
            for (ch, pl2, r), c in self.expand(a, b).items():
                acc[(ch, r, pl2)] += c / self.N
        out = {}
        for k, c in acc.items():
            if k[1][0].denominator == 2:        # spacetime fermions enter Z with (-1)^F
                c = -c
            n = round(c.real)
            assert abs(c - n) < 1e-6, (k, c)
            assert n >= 0, (k, c)
            if n:
                out[k] = n
        return out


def _add(x, y):
    if x is None:
        return y
    return LatVec(x.lat, x.D, np.vstack([x.MU, y.MU]), np.vstack([x.NU, y.NU]),
                  np.concatenate([x.C, y.C])).canon()


def _as_dict(lv: LatVec) -> dict:
    return {(tuple(m), tuple(n)): c for m, n, c in zip(lv.MU, lv.NU, lv.C, strict=True)}


def _distance(z1: dict, z2: dict) -> float:
    worst = 0.0
    for k in set(z1) | set(z2):
        a, b = z1.get(k), z2.get(k)
        da = {} if a is None else _as_dict(a)
        db = {} if b is None else _as_dict(b)
        for kk in set(da) | set(db):
            worst = max(worst, abs(da.get(kk, 0) - db.get(kk, 0)))
    return worst


# ======================================================================= benchmarks

def e8_basis() -> sp.Matrix:
    """A basis of E8 (rows, orthonormal coordinates): D8 plus the even spinor class."""
    gens = []
    for i in range(8):
        for j in range(i + 1, 8):
            for s in (1, -1):
                v = [0] * 8
                v[i], v[j] = 1, s
                gens.append([2 * x for x in v])
    gens.append([1] * 8)
    _, u, r = _int_row_reduce(sp.Matrix(gens).T.tolist())
    h, _, r = _int_row_reduce(gens)
    b = sp.Matrix(h[:r]) / 2
    assert b.rows == 8 and abs((b * b.T).det()) == 1
    return b


A2 = sp.Matrix([[2, -1], [-1, 2]])
COX_A2 = sp.Matrix([[0, 1], [-1, -1]])          # rows = images of the simple roots


def _torus_lattice(gn: sp.Matrix):
    """Basis (rows) of the symmetric Narain lattice {(x, y) in N* + N*: x - y in N}, in coefficient
    coordinates (N basis) on the left and on the right."""
    gi = gn.inv()
    n = gn.rows
    rows = [list(sp.eye(n).row(i)) + [0] * n for i in range(n)]
    rows += [list(gi.row(j)) + list(gi.row(j)) for j in range(n)]
    return sp.Matrix(rows)


def symmetric_model(kind: str) -> Orbifold:
    """E8 x E8 heterotic string on T^6/Z3 or T^6/Z6-II, standard embedding, symmetric twist on the
    symmetric Narain lattice of N = A2^3 (Z3) or A2 + D4 (Z6-II, theta of leech_plane)."""
    if kind == "Z3":
        gn = sp.diag(A2, A2, A2)
        th = sp.diag(COX_A2, COX_A2, COX_A2)
        v = (0, Fr(1, 3), Fr(1, 3), Fr(-2, 3))
        angles = (Fr(1, 3),) * 3
        N = 3
    elif kind == "Z6-II":
        from strings4d.leech_plane import right_lattice
        gn, th = right_lattice()
        v = (0, Fr(1, 6), Fr(1, 3), Fr(-1, 2))
        angles = (Fr(1, 6), Fr(1, 3), Fr(1, 2))
        N = 6
    else:
        raise ValueError(kind)
    e8 = e8_basis()
    tor = _torus_lattice(gn)
    mb = sp.diag(e8, e8, tor)                                # 28 x 28, ambient (8, 8, 6, 6)
    fl = sp.diag(sp.eye(16), gn, sp.zeros(6, 6))
    fr = sp.diag(sp.zeros(16, 16), sp.zeros(6, 6), gn)
    amb = sp.diag(sp.eye(16), th, th)
    mbi = mb.inv()
    act = mb * amb * mbi
    assert all(x.is_integer for x in act)
    h_amb = sp.Matrix([[*v[1:], *([0] * 5), *([0] * 8), *([0] * 12)]])
    h = list(h_amb * mbi)
    orb = Orbifold(N, mb * fl * mb.T, mb * fr * mb.T, act, h, angles, angles, v,
                   name=f"symmetric {kind}")
    orb.ambient = mb
    return orb


# ======================================================================= physics read-out

def spectrum(orb: Orbifold) -> dict[int, dict]:
    """{a: sector(a)} for all sectors."""
    return {a: orb.sector(a) for a in range(orb.N)}


def supersymmetries(orb: Orbifold, spec: dict) -> Fr:
    """N = (untwisted Cartan gauginos) / (Cartan gauge bosons). Gauginos: helicity +1/2, charge 0,
    no momentum, right-moving R state invariant under the right twist (r.v integral); the other
    neutral fermions (moduli) have r.v non-integral."""
    vec = fer = 0
    for (ch, r, pl2), n in spec[0].items():
        if any(ch) or pl2:
            continue
        if r[0] == 1 and not any(r[1:]):
            vec += n
        if r[0] == HALF and sum(x * y for x, y in zip(r, orb.v, strict=True)).denominator == 1:
            fer += n
    return Fr(fer, vec)


def gauge_bosons(spec: dict) -> dict:
    """Massless vectors (helicity +1, internal r = 0) by sector: {a: Counter(charge)}; charge 0
    with pL^2/2 = 0 are the Cartan generators of I."""
    out = {}
    for a, st in spec.items():
        c = Counter()
        for (ch, r, pl2), n in st.items():
            if r[0] == 1 and not any(r[1:]):
                c[(ch, pl2)] += n
        if c:
            out[a] = c
    return out


def tachyons(orb: Orbifold) -> int:
    """Level-matched states with mass^2 < 0 (equal left and right internal exponents below the
    massless value 1/12), counted after the projection, over all sectors."""
    count = 0
    for a in range(orb.N):
        acc: dict = defaultdict(complex)
        for b in range(orb.N):
            for key, c in orb.expand(a, b, below=True).items():
                acc[key] += c / orb.N
        for c in acc.values():
            n = round(abs(c.real))
            assert abs(abs(c) - n) < 1e-6
            count += n
    return count


def weyl_fermions(spec: dict) -> Counter:
    """All massless helicity +1/2 Weyl fermions (every sector), by U(1) charge. Their CPT
    conjugates (helicity -1/2, charge -q) are not listed. Gauginos included."""
    out = Counter()
    for st in spec.values():
        for (ch, r, _), n in st.items():
            if r[0] == HALF:
                out[ch] += n
    return out


def net_chiral(ferm: Counter) -> Counter:
    """Fermions left after removing vector-like pairs (q, -q): the net chiral index by charge."""
    out = Counter()
    for q, n in ferm.items():
        m = n - ferm.get(tuple(-x for x in q), 0)
        if m > 0:
            out[q] = m
    return out


def cubic_anomaly(ferm: Counter, x) -> Fr:
    return sum(n * sum(Fr(a) * Fr(b) for a, b in zip(q, x, strict=True)) ** 3
               for q, n in ferm.items())


def e6_families(orb: Orbifold, spec: dict) -> Fr:
    """Net number of 27's of E6 in the first E8 of a symmetric standard-embedding model. E6 = E8
    roots with r1 = r2 = r3; its Cartan is {(t, t, t, x4..x8)}. The 27 and the 27bar of E6 share no
    weight, so the net count is (#helicity +1/2 fermions whose E6 weight lies in the 27) minus
    (# in the 27bar), divided by 27. (E6 has no cubic Casimir: a cubic anomaly cannot count.)"""
    roots = [tuple(Fr(c) for c in v) for v in itertools.product(range(-1, 2), repeat=8)
             if sum(c * c for c in v) == 2]
    roots += [tuple(Fr(c, 2) for c in sg) for sg in itertools.product((1, -1), repeat=8)
              if sg.count(-1) % 2 == 0]

    def p6(r):
        t = (r[0] + r[1] + r[2]) / 3
        return (t, t, t, *r[3:8])

    w27 = {p6(r) for r in roots if (r[0] - r[1], r[1] - r[2]) == (1, 0)}
    assert len(w27) == 27
    wbar = {tuple(-x for x in w) for w in w27}
    amb = orb.I.basis * orb.ambient[:, :16]                    # I basis, orthonormal E8^2 coords
    conv = (orb.I.basis * (orb.gram_l - orb.gram_r) * orb.I.basis.T).inv() * amb
    conv = [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row]
            for row in conv.tolist()]
    net = 0
    for q, n in weyl_fermions(spec).items():
        e8 = [sum(q[i] * conv[i][j] for i in range(len(q))) for j in range(8)]
        w = p6(e8)
        net += n * ((w in w27) - (w in wbar))
    return Fr(net, 27)


# ======================================================================= the (6A | Z6-II) model

# 6A on the 22 internal left directions (cycle shape 1^2 2^2 3^2 6^2 minus the spacetime plane):
# complex eigen-angles 1/6 (x2), 1/3 (x4: two from the 6-cycles, two from the 3-cycles) and
# 1/2 (x2: the -1 eigenvalues of the 6-cycles and of the 2-cycles, paired).
LEECH_LEFT_ANGLES = (Fr(1, 6),) * 2 + (Fr(1, 3),) * 4 + (HALF,) * 2
Z6II_ANGLES = (Fr(1, 6), Fr(1, 3), HALF)
Z6II_V = (Fr(0), Fr(1, 6), Fr(1, 3), Fr(-1, 2))


def build_leech_data(det_class: int = 1728, path: Path = DATA) -> dict:
    """Write the lattice data of the tilted-plane Leech model (notes/leech-spacetime-plane.md,
    notes/z6ii-chirality.md) to JSON: Gamma Grams, the 6A + Z6-II action and the shift cosets.
    Slow (about 15 s): uses leech_plane.GluedModel."""
    from strings4d.z6ii_chirality import model, shift_cosets
    m = model(det_class)
    co = m.coords
    fl = sp.diag(sp.eye(24) / 8, sp.zeros(6, 6))
    fr = sp.diag(sp.zeros(24, 24), m.gn)
    gl, gr = co * fl * co.T, co * fr * co.T
    act = m.action_in_basis(1)
    mm = (act - sp.eye(28)).tolist()
    _, u, r = _int_row_reduce(mm)
    ib = sp.Matrix(u[r:])                                       # basis of I, Gamma coordinates
    shifts = {"".join(str(x) for x in k): [str(x) for x in list(sp.Matrix([a]) * ib / 6)]
              for k, a in ((tuple(int(t * 3) for t in key), a)
                           for key, a in shift_cosets(m).items())}
    data = {"det_class": det_class,
            "gram_l": [[str(x) for x in row] for row in gl.tolist()],
            "gram_r": [[str(x) for x in row] for row in gr.tolist()],
            "action": [[int(x) for x in row] for row in act.tolist()],
            "shifts": shifts}
    path.write_text(json.dumps(data, indent=0))
    return data


def leech_model(shift: str = "", path: Path = DATA) -> Orbifold:
    """(6A | Z6-II) on the Leech lattice with the tilted spacetime plane of class det 1728, with
    the order-3 shift coset labelled `shift` (3 x the coset key of z6ii_chirality.shift_cosets,
    as a digit string; "" = no shift)."""
    data = json.loads(path.read_text())
    gl = sp.Matrix([[sp.Rational(x) for x in row] for row in data["gram_l"]])
    gr = sp.Matrix([[sp.Rational(x) for x in row] for row in data["gram_r"]])
    h = [Fr(x) for x in data["shifts"][shift]] if shift else [Fr(0)] * gl.rows
    return Orbifold(6, gl, gr, data["action"], h, LEECH_LEFT_ANGLES, Z6II_ANGLES, Z6II_V,
                    name=f"Leech (6A | Z6-II) class {data['det_class']} shift {shift or 0}")


def anomaly_tensors(ferm: Counter) -> tuple[Counter, Counter]:
    """(sum n q_i q_j q_k, sum n q_i) over helicity +1/2 fermions: both vanish iff every U(1)
    cubic and mixed-gravitational anomaly cancels."""
    cub, lin = Counter(), Counter()
    for q, n in ferm.items():
        for i, j, k in itertools.combinations_with_replacement(range(len(q)), 3):
            cub[(i, j, k)] += n * q[i] * q[j] * q[k]
        for i in range(len(q)):
            lin[i] += n * q[i]
    return (Counter({k: v for k, v in cub.items() if v}),
            Counter({k: v for k, v in lin.items() if v}))


def sector_table(orb: Orbifold, spec: dict) -> dict:
    """Per sector: (#helicity +1/2 Weyl fermions, #their net chiral part, #vectors)."""
    out = {}
    for a, st in spec.items():
        f = Counter()
        vec = 0
        for (ch, r, _), n in st.items():
            if r[0] == HALF:
                f[ch] += n
            if r[0] == 1 and not any(r[1:]):
                vec += n
        out[a] = (sum(f.values()), sum(net_chiral(f).values()), vec)
    return out
