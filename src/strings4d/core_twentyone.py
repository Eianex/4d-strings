"""R430-R434: the su(3)_B content of every twisted sector of 1^7 2^-5 3^-5 6^7 without the
shift chi (Lepowsky / Bakalov-Kac twisted modules), a chiral (3bar, 2) that survives in a D- and
F-flat vacuum, a (3, 2) scan of other forms, and a 3-3-1 reading.

Author: opus-5.5-high (2026-12-16). Note: notes/core-21.md. Only the primes 2 and 3.

Part A (R430): the theta sector of the original frame as an explicit sigma-twisted module of the
Narain lattice vertex algebra V_Gamma (Lepowsky, PNAS 82 (1985) 8295; Bakalov-Kac,
arXiv:math/0402315, section 4; equation numbers below are theirs). sigma = g-hat is the standard
lift of the lattice isometry g (core_twelve.current_algebra), no Kac form and no shift chi.

* Y(e^a, z) = z^{b_a} U_a E_a(z) (4.26), b_a = (|a_0|^2 - |a|^2)/2 (4.27), a_0 = pi_0 a,
  E_a(z) = z^{a_(0)} exp(sum_{n<0} a_(n) z^-n/(-n)) exp(sum_{n>0} a_(n) z^-n/(-n)) (4.28);
* U_a U_b = eps(a, b) B_{a,b}^-1 U_{a+b} (4.38), B_{a,b} = N^-(a|b) prod_{k=1}^{N-1}
  (1 - e^{2 pi i k/N})^{(sigma^k a|b)} (4.37); U_{sigma a} = eta(a) U_a e^{2 pi i (b_a + a_(0))}
  (4.30); twisted Heisenberg [h_(m), h'_(n)] = m (pi_{Nm} h|h') delta_{m+n,0} (4.23), with
  h_j = {sigma h = e^{-2 pi i j/N} h}.

|B_{a,b}| is a symmetric sigma-invariant bimultiplicative form, hence a coboundary: U_a =
phi(a) U~_a with phi(a) = exp(-a S a / 2), log|B_{a,b}| = -a S b, and U~ has a pure phase
cocycle (12th roots of unity for N = 6). The ground states: Gamma = K + Z w_1 + Z w_2 with
K = Gamma ∩ h_0^perp; on momentum mu = pi_0(n.w) the operators U~_k (k in K) act on a space T
of dimension d(sigma) (the defect, (4.53): d^2 = |K/(1 - sigma)Gamma| = 36), a minimal left
ideal of the
twisted group algebra of K/(1 - sigma)Gamma, whose scalars on (1 - sigma)Gamma are fixed by
(4.30). Every relation (4.30), (4.38) and (4.43) is checked numerically on random vectors and
momenta; the zero modes of the 44 currents of g0 are checked to close into g0 ([x_0, y_0] =
([x, y])_0). Their Cartan eigenvalues on the 78 massless left-moving states give the g0
weights, decomposed under su(3)_B with the same simple roots as the untwisted check of R410.

Conventions: lattice vectors are rows, sigma a = a g. The theta sector (right weights r = q +
V) is the sigma-twisted module in the sense Y(sigma a, z) = Y(a, e^{2 pi i} z) (3.4), the same
sigma whose e(V_j) eigenspaces are the untwisted chiral multiplets E_j (core_twelve).

Part A' (R431): theta^k, k = 2, 3, 4, have left vacuum energy 0, so only the ground states
(momentum 0) are massless. sigma^k = (g-hat)^k (eta_k(a) = prod_{j<k} eta(a g^j)), of order
N_k = 3, 2; T_k (dimension 81, 128) is built prime by prime in a symplectic (clock-shift) basis
of K_k/(1 - g^k)Gamma. Only roots with a_0 = 0 act (e^a_(0) = phi(a) U_a). The orbifold
projection uses sigma on T_k, fixed up to a scalar by sigma U_a sigma^-1 = eta(a) U_{a g}; the
scalar is not fixed here, so we report every sigma eigenclass (the counts 39 / 42 single out the
helicities, up to that scalar).

Part B (R432-R433): (3, 2) fields. Kac frame of the balanced form: the fields charged under
su(3)_B and su(2)_7 (core_fourteen factors 8 and 6); a D-flat vacuum (core_eighteen.search over
the states that are singlets of both) checked F-flat to all orders under the R389 selection
rules. Chi-free: at the Gepner point of every Z6-II form with Kac-form access in core_twelve,
the A_n x A_1 bifundamentals of the untwisted matter and (with Part A) of theta.

Part C (R434): a 3-3-1 reading of su(3)_B x u(1)^6 in the R389 vacuum (R412): the flipped 3-3-1
assignments (Fonseca-Hirsch, arXiv:1606.01109) are tested exactly over Q.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d import core_nineteen as c19
from strings4d import core_twelve as ct

F = Fraction
BALANCED = (7, -5, -5, 7)
N = 6


def _fr(x) -> F:
    r = sp.Rational(x)
    return F(int(r.p), int(r.q))


def _e(f) -> complex:
    return complex(np.exp(2j * np.pi * float(f)))


# ------------------------------------------------------------ Part A: the lattice data


@cache
def lattice_data(key: tuple = BALANCED) -> dict:
    """Gamma, g, the fixed lattice I, K = Gamma ∩ h_0^perp, the complement w_1, w_2, the
    Smith basis k'_i of K adapted to M = (1 - g) Gamma (M = sum d_i k'_i), and the phase
    cocycle P (c(a, b) = e^{2 pi i a P b / 12})."""
    from sympy import ZZ
    from sympy.matrices.normalforms import smith_normal_decomp

    from strings4d.lattice_lift import StandardLift, integer_kernel

    mb = ct.model_basis(key)
    gm = sp.Matrix(mb["gram"].tolist())
    g = sp.Matrix(mb["g"].tolist())
    n = gm.shape[0]
    ifix = integer_kernel(g - sp.eye(n))
    kk = integer_kernel(gm * ifix.T)
    _, _, t = smith_normal_decomp(kk, domain=ZZ)
    w = t.inv()[kk.shape[0]:, :]
    mrows = g - sp.eye(n)
    mk = mrows * kk.T * (kk * kk.T).inv()
    assert all(x.is_integer for x in mk) and mk * kk == mrows
    d, s, t2 = smith_normal_decomp(mk, domain=ZZ)
    kp = t2.inv() * kk
    dd = [int(abs(d[i, i])) for i in range(kk.shape[0])]
    basis = kp.col_join(w)
    assert abs(basis.det()) == 1
    u = sp.Matrix(n, n, lambda i, j: gm[i, j] if j > i else (gm[i, i] // 2 if i == j else 0))
    p = 6 * u
    gk = sp.eye(n)
    for k in range(1, N):
        gk = gk * g
        p -= (k - 3) * gk * gm
    # projection on the fixed space: pi_0 x = x A0 (Gamma coordinates)
    a0 = gm * ifix.T * (ifix * gm * ifix.T).inv() * ifix
    lift = StandardLift(g, gm)
    return {"gm": gm, "g": g, "I": ifix, "K": kk, "w": w, "kp": kp, "d": dd, "s": s,
            "mk": mk, "basis": basis, "binv": basis.inv(), "P": p, "A0": a0, "lift": lift,
            "n": n}


class Twisted:
    """The theta (sigma-twisted) module of V_Gamma at the ground level, numerically."""

    def __init__(self, key: tuple = BALANCED, seed: int = 3):
        self.key = key
        ld = lattice_data(key)
        self.ld = ld
        self.n = ld["n"]
        self.gm = np.array(ld["gm"].tolist(), dtype=np.int64)
        self.g = np.array(ld["g"].tolist(), dtype=np.int64)
        self.P = np.array(ld["P"].tolist(), dtype=np.int64)
        self.basis = np.array(ld["basis"].tolist(), dtype=np.int64)
        self.binv = np.array(ld["binv"].tolist(), dtype=np.int64)
        self.a0 = ld["A0"]
        self._a0 = np.array([[_fr(x) for x in row] for row in ld["A0"].tolist()], dtype=object)
        self._gmo = np.array(ld["gm"].tolist(), dtype=object)
        self.rank0 = ld["w"].shape[0]
        self._wmom = [self.pi0([int(x) for x in ld["w"][j, :]]) for j in range(self.rank0)]
        self.lift = ld["lift"]
        self.nk = ld["K"].shape[0]
        self.d = ld["d"]
        self._cb = (self.basis @ self.P @ self.basis.T) % 12
        self._setup_scalars()
        self._build_t(seed)
        self._magnitudes()

    # -- arithmetic of phases (Fractions mod 1)
    def c(self, a, b) -> F:
        return F(int(np.asarray(a) @ self.P @ np.asarray(b)) % 12, 12)

    def comm(self, a, b) -> F:
        return (self.c(a, b) - self.c(b, a)) % 1

    def comm_bk(self, a, b) -> F:
        """(4.43): prod_{k=0}^{N-1} (-e^{2 pi i k/N})^{-(sigma^k a|b)} for an even lattice."""
        s = F(0)
        x = np.asarray(a)
        for k in range(N):
            s -= (F(1, 2) + F(k, N)) * int(x @ self.gm @ np.asarray(b))
            x = x @ self.g
        return s % 1

    def ip(self, a, b) -> int:
        return int(np.asarray(a) @ self.gm @ np.asarray(b))

    def sig(self, a):
        return np.asarray(a) @ self.g

    def eta(self, a) -> F:
        return F(self.lift.q([int(x) for x in a]), 2)

    def pi0(self, a) -> np.ndarray:
        return np.asarray([int(x) for x in a], dtype=object) @ self._a0

    def norm0(self, a) -> F:
        p = self.pi0(a)
        return F(p @ self._gmo @ p)

    def coords(self, a) -> np.ndarray:
        return np.asarray(a) @ self.binv

    def kappa(self, ncoord) -> F:
        """U_a = e^{2 pi i kappa} X_1^{n_1} ... X_r^{n_r} in the adapted basis."""
        cb = self._cb
        nz = [i for i, x in enumerate(ncoord) if x]
        tot = F(0)
        for i in nz:
            ni = int(ncoord[i])
            tot -= F(ni * (ni - 1), 2) * int(cb[i, i])
        for i, j in itertools.combinations(nz, 2):
            tot -= int(ncoord[i]) * int(ncoord[j]) * int(cb[i, j])
        return (tot / 12) % 1

    def kappa_list(self, vecs, mult) -> F:
        """The same for a product over an arbitrary list of vectors."""
        s = F(0)
        nz = [i for i, m in enumerate(mult) if m]
        for i in nz:
            s -= F(mult[i] * (mult[i] - 1), 2) * self.c(vecs[i], vecs[i])
        for i, j in itertools.combinations(nz, 2):
            s -= mult[i] * mult[j] * self.c(vecs[i], vecs[j])
        return s % 1

    # -- scalars of U on M = (1 - sigma) Gamma at momentum 0 (4.30)
    def _setup_scalars(self):
        ld = self.ld
        mus, lam = [], []
        for j in range(self.n):
            a = np.zeros(self.n, dtype=np.int64)
            a[j] = 1
            sa = self.sig(a)
            # U_{sa - a} = c(a,-a)/c(sa,-a) eta(a) e^{-pi i |a_0|^2} at momentum 0
            val = (self.c(a, -a) - self.c(sa, -a) + self.eta(a) - self.norm0(a) / 2) % 1
            mus.append(sa - a)
            lam.append(val)
        self.mus, self.lam = mus, lam
        s = np.array(ld["s"].tolist(), dtype=np.int64)

        def lam_of(m):
            val = self.kappa_list(mus, list(m))
            for mj, lj in zip(m, lam, strict=True):
                val += mj * lj
            return val % 1

        kp = np.array(ld["kp"].tolist(), dtype=np.int64)
        self.relations_ok = True
        self.lam_d = []
        for i in range(self.n):
            m = [int(x) for x in s[i]]
            vec = sum(mj * mu for mj, mu in zip(m, mus, strict=True))
            if i < self.nk:
                assert np.array_equal(vec, self.d[i] * kp[i])
                self.lam_d.append(lam_of(m))
            else:
                assert not vec.any()
                if lam_of(m) != 0:
                    self.relations_ok = False

    # -- the space T
    def _build_t(self, seed: int):
        b = self.basis
        gens = [i for i in range(self.nk) if self.d[i] > 1]
        self.gens = gens
        dims = [self.d[i] for i in gens]
        # X_i^{d_i} = c(k,k)^{d(d-1)/2} lambda(d k)
        power = {i: (F(self.d[i] * (self.d[i] - 1), 2) * self.c(b[i], b[i]) + self.lam_d[i]) % 1
                 for i in gens}
        mons = list(itertools.product(*[range(x) for x in dims]))
        idx = {m: j for j, m in enumerate(mons)}
        size = len(mons)

        def left(gi):  # left multiplication by X_{gens[gi]} on monomials X^m (ordered)
            i = gens[gi]
            mat = np.zeros((size, size), dtype=complex)
            for m in mons:
                ph = F(0)
                for gj in range(gi):
                    ph += m[gj] * self.comm(b[i], b[gens[gj]])
                new = list(m)
                new[gi] += 1
                if new[gi] == dims[gi]:
                    new[gi] = 0
                    ph += power[i]
                mat[idx[tuple(new)], idx[m]] = _e(ph)
            return mat

        def right(gi):  # right multiplication by X_{gens[gi]}
            i = gens[gi]
            mat = np.zeros((size, size), dtype=complex)
            for m in mons:
                ph = F(0)
                for gj in range(gi + 1, len(gens)):
                    ph += m[gj] * self.comm(b[gens[gj]], b[i])
                new = list(m)
                new[gi] += 1
                if new[gi] == dims[gi]:
                    new[gi] = 0
                    ph += power[i]
                mat[idx[tuple(new)], idx[m]] = _e(ph)
            return mat

        lefts = [left(j) for j in range(len(gens))]
        rights = [right(j) for j in range(len(gens))]
        rng = np.random.default_rng(seed)
        y = sum((rng.normal() + 1j * rng.normal()) * r for r in rights)
        y = y + sum((rng.normal() + 1j * rng.normal()) * r @ rr
                    for r, rr in itertools.product(rights, rights))
        w, v = np.linalg.eig(y)
        target = w[0]
        sel = np.abs(w - target) < 1e-6
        q, _ = np.linalg.qr(v[:, sel])
        self.dim_t = q.shape[1]
        self.rho = {}
        for gi, i in enumerate(gens):
            m = q.conj().T @ lefts[gi] @ q
            assert np.allclose(lefts[gi] @ q, q @ m, atol=1e-8)
            self.rho[i] = m
        self.rho_inv = {i: np.linalg.inv(m) for i, m in self.rho.items()}

    def _magnitudes(self):
        g = np.array(self.ld["g"].tolist(), dtype=float)
        gmf = self.gm.astype(float)
        s = math.log(N) * gmf
        gk = np.eye(self.n)
        for k in range(1, N):
            gk = gk @ g
            s -= math.log(abs(1 - np.exp(2j * np.pi * k / N))) * (gk @ gmf)
        assert np.allclose(s, s.T)
        self.S = s

    def phi(self, a) -> float:
        a = np.asarray(a, dtype=float)
        return float(np.exp(-(a @ self.S @ a) / 2))

    # -- operators on (momentum n in Z^2, t in T)
    def x_power(self, i: int, m: int, nmom: tuple, t: np.ndarray):
        cb = self._cb
        if m == 0:
            return nmom, t, F(0)
        if i < self.nk:
            ph = m * sum(nj * F(int(cb[i, self.nk + j] - cb[self.nk + j, i]), 12)
                         for j, nj in enumerate(nmom))
            if i in self.rho:
                mat = np.linalg.matrix_power(self.rho[i] if m > 0 else self.rho_inv[i], abs(m))
                t = mat @ t
            else:
                ph += m * self.lam_d[i]  # d_i = 1: k'_i in M
            return nmom, t, ph % 1
        lw = i - self.nk  # X_{w_l}^m |n> = prod_{j<l} C(w_l, w_j)^{m n_j} |n + m e_l>
        ph = m * sum(nmom[j] * F(int(cb[i, self.nk + j] - cb[self.nk + j, i]), 12)
                     for j in range(lw))
        new = list(nmom)
        new[lw] += m
        return tuple(new), t, ph % 1

    def apply_u(self, a, nmom: tuple, t: np.ndarray):
        """U~_a |n, t> (phase cocycle only) = (n', t')."""
        nc = [int(x) for x in self.coords(a)]
        ph = self.kappa(nc)
        for i in reversed(range(self.n)):
            nmom, t, p = self.x_power(i, nc[i], nmom, t)
            ph += p
        return nmom, _e(ph) * t

    def momentum(self, nmom: tuple) -> np.ndarray:
        """mu = pi_0(sum n_l w_l) (Gamma coordinates, Fractions)."""
        return sum((nl * w for nl, w in zip(nmom, self._wmom, strict=True)),
                   np.zeros(self.n, dtype=object))

    def short_momenta(self, bound: F) -> list:
        """Momenta n with |mu|^2 / 2 <= bound."""
        from strings4d.leech import lll_gram, short_vectors_exact

        gram = [[F(a @ self._gmo @ b) for b in self._wmom] for a in self._wmom]
        tr, red = lll_gram(gram)
        out = []
        for v in short_vectors_exact(red, 2 * bound):
            nm = tuple(int(sum(F(v[i]) * F(tr[i][j]) for i in range(len(v))))
                       for j in range(self.rank0))
            out.append(nm)
        return out

    def mom_ip(self, a, nmom: tuple) -> F:
        """(a | mu) = (a_0 | mu) for the momentum n."""
        mu = self.momentum(nmom)
        return F(np.asarray([int(x) for x in a], dtype=object) @ self._gmo @ mu)

    # -- checks of the relations
    def check_relations(self, trials: int = 20, seed: int = 0) -> dict:
        rng = np.random.default_rng(seed)
        b = self.basis
        comm_ok = all(self.comm(b[i], b[j]) == self.comm_bk(b[i], b[j])
                      for i in range(self.n) for j in range(self.n))
        central = all(self.comm(b[i], b[j]) == 0 for i in range(self.nk) if self.d[i] == 1
                      for j in range(self.nk))
        err_sigma, err_mult = 0.0, 0.0
        for _ in range(trials):
            a = rng.integers(-2, 3, size=self.n)
            bb = rng.integers(-2, 3, size=self.n)
            nm = tuple(int(x) for x in rng.integers(-2, 3, size=self.rank0))
            t = rng.normal(size=self.dim_t) + 1j * rng.normal(size=self.dim_t)
            # (4.30)
            n1, t1 = self.apply_u(self.sig(a), nm, t)
            ph = self.eta(a) + (self.norm0(a) - self.ip(a, a)) / 2 + self.mom_ip(a, nm)
            n2, t2 = self.apply_u(a, nm, t)
            assert n1 == n2
            err_sigma = max(err_sigma, float(np.linalg.norm(t1 - _e(ph) * t2)))
            # (4.38) phase part: U_a U_b = c(a,b) U_{a+b}
            n3, t3 = self.apply_u(bb, nm, t)
            n3, t3 = self.apply_u(a, n3, t3)
            n4, t4 = self.apply_u(a + bb, nm, t)
            assert n3 == n4
            err_mult = max(err_mult, float(np.linalg.norm(t3 - _e(self.c(a, bb)) * t4)))
        return {"commutator_bk": comm_ok, "M_central": central,
                "M_relations": self.relations_ok, "dim_T": self.dim_t,
                "sigma_relation_err": err_sigma, "cocycle_err": err_mult}


# ------------------------------------------------- Part A: zero modes on the theta states


@cache
def twisted(key: tuple = BALANCED) -> Twisted:
    return Twisted(key)


def _proj(t: Twisted, j: int) -> np.ndarray:
    """pi_j = (1/N) sum_k e^{2 pi i k j/N} sigma^k as a matrix on row vectors (x -> x pi_j)."""
    g = t.g.astype(complex)
    out = np.zeros_like(g)
    gk = np.eye(t.n, dtype=complex)
    for k in range(N):
        out += np.exp(2j * np.pi * k * j / N) * gk
        gk = gk @ g
    return out / N


@cache
def massless_theta(key: tuple = BALANCED) -> dict:
    """The massless left-moving theta states (per right-moving state): |mu, t> with
    |mu|^2/2 = 1/6, and a_(-1/6)|0, t> (a in h_5: sigma a = e^{2 pi i/6} a, left)."""
    t = twisted(key)
    vac = F(1, 6)  # -E_L
    moms = []
    for nm in set(t.short_momenta(vac)) | {(0,) * t.rank0}:
        mu = t.momentum(nm)
        moms.append((nm, F(mu @ t._gmo @ mu) / 2))
    assert all(h in (0, vac) for _, h in moms)
    hexm = sorted(nm for nm, h in moms if h == vac)
    # oscillator basis: h_5 on the left lattice (Gamma_L at the Gepner point)
    kl = np.array(ct.gepner_roots(key)["basis"].tolist(), dtype=complex)
    p5 = _proj(t, 5)
    sp5 = kl @ p5
    u, sv, _ = np.linalg.svd(sp5.T)
    osc = u[:, : int(np.sum(sv > 1e-8))].T  # rows: basis of h_5 ∩ left (complex)
    states = [("p", nm, i) for nm in hexm for i in range(t.dim_t)]
    states += [("o", j, i) for j in range(osc.shape[0]) for i in range(t.dim_t)]
    return {"hex": hexm, "osc": osc, "states": states,
            "index": {s: k for k, s in enumerate(states)}, "p1": _proj(t, 1), "p5": p5}


def zero_mode_root(a, key: tuple = BALANCED) -> np.ndarray:
    """Matrix of e^a_(0) (z^-1 coefficient of Y(e^a, z), (4.26)) on the massless theta states."""
    t = twisted(key)
    ms = massless_theta(key)
    states, idx, osc = ms["states"], ms["index"], ms["osc"]
    nst = len(states)
    out = np.zeros((nst, nst), dtype=complex)
    a = np.asarray(a, dtype=np.int64)
    phi = t.phi(a)
    gmc = t.gm.astype(complex)
    a5 = a.astype(complex) @ ms["p5"]
    a1 = a.astype(complex) @ ms["p1"]
    # coordinates of pi_5 a in the oscillator basis
    c5, *_ = np.linalg.lstsq(osc.T, a5, rcond=None)
    assert np.allclose(osc.T @ c5, a5, atol=1e-8)
    pair = osc @ gmc @ a1  # (pi_1 a | u_j)
    a0n = t.norm0(a)
    hexset = set(ms["hex"])
    eye = np.eye(t.dim_t, dtype=complex)

    def u_on(nm, col):
        return t.apply_u(a, nm, col)

    for i in range(t.dim_t):
        col = eye[:, i]
        for nm in ms["hex"]:
            src = idx[("p", nm, i)]
            m2, vec = u_on(nm, col)
            if m2 in hexset and t.mom_ip(a, nm) + a0n / 2 == 0:
                for k in range(t.dim_t):
                    out[idx[("p", m2, k)], src] += phi * vec[k]
            elif not any(m2):  # a_0 = -mu: creation 6 a_(-1/6)
                for j in range(osc.shape[0]):
                    for k in range(t.dim_t):
                        out[idx[("o", j, k)], src] += 6 * phi * c5[j] * vec[k]
        m2, vec = u_on((0,) * t.rank0, col)
        for j in range(osc.shape[0]):
            src = idx[("o", j, i)]
            if m2 in hexset:  # annihilation -6 a_(1/6): -(pi_1 a|v)
                for k in range(t.dim_t):
                    out[idx[("p", m2, k)], src] += -phi * pair[j] * vec[k]
            elif not any(m2):  # 1 - 36 a_(-1/6) a_(1/6)
                for k in range(t.dim_t):
                    out[idx[("o", j, k)], src] += phi * vec[k]
                    for j2 in range(osc.shape[0]):
                        out[idx[("o", j2, k)], src] += -6 * phi * pair[j] * c5[j2] * vec[k]
    return out


@cache
def zero_mode_data(key: tuple = BALANCED) -> dict:
    """Zero modes of every root vector, and of the Cartan h_L (only its sigma-fixed part acts:
    (h|mu) on momentum mu; zero on the oscillators at mu = 0)."""
    t = twisted(key)
    ms = massless_theta(key)
    ca = ct.current_algebra(key)
    roots = ca["roots"]
    zr = [zero_mode_root(r, key) for r in roots]
    kl = np.array(ct.gepner_roots(key)["basis"].tolist(), dtype=complex)
    p0 = _proj(t, 0)
    gmc = t.gm.astype(complex)
    nst = len(ms["states"])
    zh = []
    for i in range(kl.shape[0]):
        h0 = kl[i] @ p0
        m = np.zeros((nst, nst), dtype=complex)
        for s, k in ms["index"].items():
            if s[0] == "p":
                mu = np.array([float(x) for x in t.momentum(s[1])], dtype=complex)
                m[k, k] = h0 @ gmc @ mu
        zh.append(m)
    return {"roots": zr, "cartan": zh}


def zero_mode(x: np.ndarray, key: tuple = BALANCED) -> np.ndarray:
    """x_(0) for x in the current-algebra basis (h_1..h_22, e^{a_1}, ...)."""
    zd = zero_mode_data(key)
    nh = len(zd["cartan"])
    out = np.tensordot(x[:nh], np.array(zd["cartan"]), axes=(0, 0))
    out = out + np.tensordot(x[nh:], np.array(zd["roots"]), axes=(0, 0))
    return out


def homomorphism_check(key: tuple = BALANCED) -> float:
    """max over a basis of g0 of |[x_0, y_0] - ([x, y])_0| / scale."""
    fs = ct.fixed_subalgebra(key)
    q, ads = fs["basis"], fs["ads"]
    zs = [zero_mode(q[:, i], key) for i in range(q.shape[1])]
    scale = max(np.linalg.norm(z) for z in zs)
    err = 0.0
    for i in range(q.shape[1]):
        adx = ct._ad_of(q[:, i], ads)
        for j in range(q.shape[1]):
            br = adx @ q[:, j]
            lhs = zs[i] @ zs[j] - zs[j] @ zs[i]
            err = max(err, float(np.linalg.norm(lhs - zero_mode(br, key))))
    return err / scale**2


def _su3_simple(key: tuple, seed: int) -> dict:
    """Killing-form inverse on h0 and the simple roots of the two A2 components of g0, chosen
    exactly as in core_nineteen.untwisted_su3_original (same seed, same random draws)."""
    ga = ct.gauge_algebra(key)
    ca = ct.current_algebra(key)
    ads = ct.fixed_subalgebra(key)["ads"]
    cart, al, nh = ga["cartan"], ga["alphas"], ca["nh"]
    adc = [ct._ad_of(cart[:, i], ads) for i in range(cart.shape[1])]
    kil = np.array([[np.trace(a @ b) for b in adc] for a in adc])
    kinv = np.linalg.pinv(kil, rcond=1e-8)
    rng = np.random.default_rng(seed)
    rng.normal(size=cart.shape[1])
    rng.normal(size=cart.shape[1])
    z = rng.normal(size=al.shape[1]) + 1j * rng.normal(size=al.shape[1])
    out = {}
    for comp in ga["comps"]:
        if len(comp) != 6:
            continue
        supp = int(np.sum(np.max(np.abs(ga["rootvec"][nh:, comp]), axis=1) > 1e-8))
        sub = al[comp]
        pos = [a for a in sub if (a @ z).real > 0]
        simple = [a for a in pos if not any(np.allclose(a - b, c) for b in pos for c in pos)]
        out["A" if supp == 12 else "B"] = simple
    return {"kinv": kinv, "simple": out, "cartan": cart}


@cache
def theta_weights(key: tuple = BALANCED, seed: int = 5) -> list:
    """g0 weights (eigenvalues of the zero modes of the Cartan h0 of g0) of the 78 massless
    left-moving theta states, one per state."""
    cart = ct.gauge_algebra(key)["cartan"]
    zc = [zero_mode(cart[:, i], key) for i in range(cart.shape[1])]
    rng = np.random.default_rng(seed)
    gen = sum((rng.normal() + 1j * rng.normal()) * z for z in zc)
    w, v = np.linalg.eig(gen)
    vi = np.linalg.inv(v)
    out = []
    for k in range(len(w)):
        mu = np.array([(vi[k] @ z @ v[:, k]) for z in zc])
        out.append(mu)
    # consistency: each zc is diagonal in this basis
    err = max(float(np.max(np.abs(vi @ z @ v - np.diag(np.diag(vi @ z @ v))))) for z in zc)
    assert err < 1e-6, err
    return out


def theta_su3(key: tuple = BALANCED, seed: int = 11) -> dict:
    """su(3)_A and su(3)_B irreps of the massless theta states (left-moving part; each comes
    with one left-handed right-moving R state), with the conventions of R410."""
    data = _su3_simple(key, seed)
    kinv = data["kinv"]
    mus = theta_weights(key)
    out = {}
    for name, simple in data["simple"].items():
        lab = Counter(tuple(int(round((2 * (mu @ kinv @ s) / (s @ kinv @ s)).real))
                            for s in simple) for mu in mus)
        dec = c19._su3_irreps(lab, 8, key)
        out[name] = {"irreps": dec, **c19._orient(dec)}
    return out


def _invariant_form(key: tuple) -> np.ndarray:
    """The level-one invariant form (x|y) = x_(1) y on the current basis: G_L on the Cartan
    (kl coordinates), (e^a|e^-a) = eps(a, -a)."""
    ca = ct.current_algebra(key)
    nh, roots, idx, eps = ca["nh"], ca["roots"], ca["idx"], ca["eps"]
    form = np.zeros((ca["n"], ca["n"]), dtype=complex)
    form[:nh, :nh] = ca["gram_l"]
    for j, a in enumerate(roots):
        form[nh + j, nh + idx[tuple(-x for x in a)]] = eps(a, tuple(-x for x in a))
    return form


def theta_profile(key: tuple = BALANCED, seed: int = 11) -> Counter:
    """Basis-free profile of the theta states: (|mu|^2 in the level-one metric, su(3)_A label,
    su(3)_B label) per state, the su(3) labels with the R410 simple roots."""
    data = _su3_simple(key, seed)
    kinv, cart = data["kinv"], data["cartan"]
    form = _invariant_form(key)
    bm = cart.T @ form @ cart
    bmi = np.linalg.inv(bm)
    out: Counter = Counter()
    for mu in theta_weights(key):
        labs = []
        for name in ("A", "B"):
            labs.append(tuple(int(round((2 * (mu @ kinv @ s) / (s @ kinv @ s)).real))
                              for s in data["simple"][name]))
        out[(round(float((mu @ bmi @ mu).real), 6), *labs)] += 1
    return out


def kac_theta_profile(key: tuple = BALANCED) -> Counter:
    """The same profile from the Kac frame (core_fourteen, stored chi), theta sector."""
    from strings4d import core_fourteen as c14

    gm = c14._gm(key)
    fac = c14.g0_structure(key)["factors"]
    out: Counter = Counter()
    for p in c14.left_fermions(key)["theta1"]:
        labs = []
        for fi in (7, 8):
            simple = fac[fi]["simple"]
            labs.append(tuple(int(2 * c14._dot(p, s, gm) / c14._dot(s, s, gm)) for s in simple))
        out[(round(float(c14._dot(p, p, gm)), 6), *labs)] += 1
    return out


# ------------------------------------------------------------ Part C: a 3-3-1 reading


def light_su3b_fields(key: tuple = BALANCED) -> dict:
    """The light fields of the R389 vacuum (R412) that are charged under su(3)_B, one entry per
    field: (su(3)_B label, su(3)_A label, other labels, u(1)^6 charges), oriented so that the
    sextet is (2, 0) ('3' = (1, 0) is the type whose symmetric square is the sextet)."""
    ls = c19.light_spectrum(key)
    vd = c19.vacuum_data(key)
    jb = vd["unbroken"].index(8)
    ja = vd["unbroken"].index(7)
    rows = []
    for (labs, q), n in ls["light"].items():
        lb = tuple(labs[jb])
        if any(lb):
            rest = tuple(lab for j, lab in enumerate(labs) if j not in (ja, jb))
            rows.extend([(lb, tuple(labs[ja]), rest, tuple(F(str(x)) for x in q))] * n)
    six = [r for r in rows if r[0] in ((2, 0), (0, 2))]
    assert len(six) == 1
    if six[0][0] == (0, 2):
        rows = [((r[0][1], r[0][0]), *r[1:]) for r in rows]
    return {"fields": rows, "count": Counter(r[0] for r in rows)}


def flipped331_search(key: tuple = BALANCED) -> dict:
    """Is there X in u(1)^6 (X = q . x) giving the flipped 3-3-1 assignments (Fonseca-Hirsch,
    arXiv:1606.01109): sextet X = -1/3, two triplets X = -2/3, nine antitriplets X = +1/3
    (overall normalisation of X free, fixed by the sextet)? Exact over Q, every choice of the
    two triplets and the nine antitriplets."""
    lf = light_su3b_fields(key)["fields"]
    six = next(r for r in lf if r[0] == (2, 0))
    trip = [r for r in lf if r[0] == (1, 0)]
    anti = [r for r in lf if r[0] == (0, 1)]
    other = [r for r in lf if r[0] not in ((2, 0), (1, 0), (0, 1))]
    sols = []
    for t2 in itertools.combinations(range(len(trip)), 2):
        for a9 in itertools.combinations(range(len(anti)), 9):
            rows = [list(six[3])] + [list(trip[i][3]) for i in t2] + \
                   [list(anti[i][3]) for i in a9]
            rhs = [F(-1, 3)] + [F(-2, 3)] * 2 + [F(1, 3)] * 9
            m = sp.Matrix(rows)
            try:
                sol, params = m.gauss_jordan_solve(sp.Matrix(rhs))
            except ValueError:
                continue
            sols.append({"triplets": t2, "antitriplets": a9, "free": params.shape[0],
                         "x": sol.subs({p: 0 for p in params})})
    return {"n_triplets": len(trip), "n_antitriplets": len(anti), "other": Counter(
        r[0] for r in other), "bifundamental_A": sum(1 for r in lf if any(r[1])),
        "charged_other": sum(1 for r in lf if any(any(x) for x in r[2])), "solutions": sols}


# ------------------------------------------- Part B: (3, 2) fields, chi-free, at Gepner points


@cache
def g0_factors(key: tuple = BALANCED, seed: int = 11) -> dict:
    """Simple factors of g0 (original frame): roots, simple roots, Cartan matrix, type; and the
    Killing-form inverse on h0. Floating point on an exact algebra."""
    ga = ct.gauge_algebra(key)
    ads = ct.fixed_subalgebra(key)["ads"]
    cart, al = ga["cartan"], ga["alphas"]
    adc = [ct._ad_of(cart[:, i], ads) for i in range(cart.shape[1])]
    kil = np.array([[np.trace(a @ b) for b in adc] for a in adc])
    kinv = np.linalg.pinv(kil, rcond=1e-8)
    rng = np.random.default_rng(seed)
    z = rng.normal(size=al.shape[1]) + 1j * rng.normal(size=al.shape[1])
    out = []
    for comp in ga["comps"]:
        sub = al[comp]
        pos = [a for a in sub if (a @ z).real > 0]
        simple = [a for a in pos if not any(np.allclose(a - b, c, atol=1e-6)
                                            for b in pos for c in pos)]
        cm = np.array([[(2 * (a @ kinv @ b) / (b @ kinv @ b)).real for b in simple]
                       for a in simple])
        cm = np.rint(cm).astype(int)
        nlen = len({round(float((a @ kinv @ a).real), 5) for a in sub})
        r = len(simple)
        typ = (f"A{r}" if nlen == 1 and len(sub) == r * (r + 1) else
               f"D{r}" if nlen == 1 and len(sub) == 2 * r * (r - 1) else
               f"E{r}" if nlen == 1 else f"BCFG{r}:{len(sub)}")
        out.append({"roots": len(sub), "rank": r, "simple": simple, "cartan": cm, "type": typ})
    return {"factors": out, "kinv": kinv}


def labels(mu: np.ndarray, key: tuple = BALANCED) -> tuple:
    """Dynkin labels of an h0-weight under every simple factor of g0."""
    gf = g0_factors(key)
    kinv = gf["kinv"]
    return tuple(tuple(int(round((2 * (mu @ kinv @ s) / (s @ kinv @ s)).real)) for s in f["simple"])
                 for f in gf["factors"])


@cache
def untwisted_h0_weights(key: tuple = BALANCED, seed: int = 11) -> dict:
    """h0 weights of the untwisted chiral matter E_j (sigma eigenvalue e(V_j)), chi-free."""
    from strings4d.rootless_spectrum import e

    ca = ct.current_algebra(key)
    ga = ct.gauge_algebra(key)
    ads = ct.fixed_subalgebra(key)["ads"]
    cart = ga["cartan"]
    adc = [ct._ad_of(cart[:, i], ads) for i in range(cart.shape[1])]
    w, vecs = np.linalg.eig(ca["sigma"])
    rng = np.random.default_rng(seed)
    x = cart @ (rng.normal(size=cart.shape[1]) + 1j * rng.normal(size=cart.shape[1]))
    out = {}
    for j in (1, 2, 3):
        q, _ = np.linalg.qr(vecs[:, np.abs(w - e(ct.V[j])) < 1e-8])
        m = np.linalg.lstsq(q, ct._ad_of(x, ads) @ q, rcond=None)[0]
        _, v = np.linalg.eig(m)
        out[j] = [np.array([np.vdot(q @ v[:, i], a @ (q @ v[:, i])) / np.vdot(q @ v[:, i],
                                                                           q @ v[:, i])
                            for a in adc]) for i in range(v.shape[1])]
    return out


def _freudenthal(cm: np.ndarray, hw: tuple) -> dict:
    """Weights (Dynkin labels) with multiplicities of the irrep hw of the simply-laced algebra
    with Cartan matrix cm (symmetric form = cm on simple roots)."""
    r = len(hw)
    cmf = [[F(int(x)) for x in row] for row in cm]
    inv = sp.Matrix(cm.tolist()).inv()
    wg = [[_fr(inv[i, j]) for j in range(r)] for i in range(r)]  # (w_i, w_j)

    def ip(a, b):
        return sum(a[i] * wg[i][j] * b[j] for i in range(r) for j in range(r))

    # positive roots in Dynkin labels (rows of cm are the simple roots)
    simple = [tuple(int(x) for x in row) for row in cm]
    pos, layer = set(simple), list(simple)
    while layer:
        new = []
        for a in layer:
            for s in simple:
                b = tuple(x + y for x, y in zip(a, s, strict=True))
                if b not in pos and ip(b, b) == 2:
                    pos.add(b)
                    new.append(b)
        layer = new
    rho = (1,) * r
    lr = tuple(a + b for a, b in zip(hw, rho, strict=True))
    top = ip(lr, lr)
    mult = {tuple(hw): 1}
    level = [tuple(hw)]
    while level:
        cand = {tuple(m - c for m, c in zip(mu, s, strict=True)) for mu in level for s in simple}
        new = []
        for mu in cand:
            if mu in mult:
                continue
            mr = tuple(a + b for a, b in zip(mu, rho, strict=True))
            dn = top - ip(mr, mr)
            if dn == 0:
                continue
            tot = F(0)
            for al in pos:
                k = 1
                while True:
                    nu = tuple(m + k * a for m, a in zip(mu, al, strict=True))
                    if nu not in mult:
                        break
                    tot += ip(nu, al) * mult[nu]
                    k += 1
            m = 2 * tot / dn
            if m:
                mult[mu] = int(m)
                new.append(mu)
        level = new
    del cmf
    return mult


def decompose_pair(labs: list, fx: int, fy: int, key: tuple = BALANCED) -> Counter:
    """Irreps of factor fx x factor fy (both simply laced) in a list of label tuples."""
    gf = g0_factors(key)["factors"]
    w = Counter((lb[fx], lb[fy]) for lb in labs)
    out: Counter = Counter()
    cache_w: dict = {}
    hx = np.linalg.inv(gf[fx]["cartan"]).sum(axis=1)  # height = labels . A^-1 . (1, ..., 1)
    hy = np.linalg.inv(gf[fy]["cartan"]).sum(axis=1)
    while w:
        top = max(w, key=lambda t: (round(float(np.dot(t[0], hx) + np.dot(t[1], hy)), 6), t))
        assert min(top[0] + top[1]) >= 0, "not dominant"
        m = w[top]
        out[top] += m
        for f, hw in ((fx, top[0]), (fy, top[1])):
            if (f, hw) not in cache_w:
                cache_w[(f, hw)] = _freudenthal(gf[f]["cartan"], hw)
        for a, ma in cache_w[(fx, top[0])].items():
            for b, mb in cache_w[(fy, top[1])].items():
                w[(a, b)] -= m * ma * mb
        assert all(v >= 0 for v in w.values())
        w = Counter({k: v for k, v in w.items() if v})
    return out


def bifundamentals_chi_free(key: tuple = BALANCED, theta: bool = True) -> dict:
    """For every pair (A_n factor with n >= 2, A_1 factor) of g0: the irreps charged under both,
    in the untwisted chiral matter (E_1 + E_2 + E_3) and in the theta sector (Lepowsky), with
    multiplicities (the theta states are left-handed: one R state each)."""
    gf = g0_factors(key)["factors"]
    big = [i for i, f in enumerate(gf) if f["type"].startswith("A") and f["rank"] >= 2]
    small = [i for i, f in enumerate(gf) if f["type"] == "A1"]
    sectors = {"untwisted": [labels(mu, key) for j in (1, 2, 3)
                             for mu in untwisted_h0_weights(key)[j]]}
    if theta:
        sectors["theta"] = [labels(mu, key) for mu in theta_weights(key)]
    out = {}
    for name, labs in sectors.items():
        res = {}
        for fx in big:
            for fy in small:
                dec = decompose_pair(labs, fx, fy, key)
                both = {k: v for k, v in dec.items() if any(k[0]) and any(k[1])}
                if both:
                    res[(gf[fx]["type"], fx, gf[fy]["type"], fy)] = both
        out[name] = res
    return out


# ------------------------------------- Part A': the sectors theta^k with E_L = 0 (k = 2, 3, 4)


def _fp_solve_symplectic(form: np.ndarray, p: int) -> list:
    """Symplectic basis (pairs (x, y), omega(x, y) = 1) of F_p^r for a non-degenerate
    alternating form (integer matrix mod p). Returns coordinate vectors."""
    r = form.shape[0]
    basis = [np.eye(r, dtype=np.int64)[i] for i in range(r)]

    def om(a, b):
        return int(a @ form @ b) % p

    pairs = []
    rest = basis
    while rest:
        x = rest[0]
        j = next((j for j in range(1, len(rest)) if om(x, rest[j])), None)
        assert j is not None, "degenerate form"
        y = rest[j] * pow(om(x, rest[j]), -1, p) % p
        new = []
        for k, v in enumerate(rest):
            if k in (0, j):
                continue
            # v -> v - om(v, y) x + om(v, x) y  (orthogonal to x and y)
            w = (v - om(v, y) * x + om(v, x) * y) % p
            new.append(w)
        pairs.append((x, y))
        rest = [v for v in new if v.any()]
        # keep a basis: drop dependent vectors (row reduce over F_p)
        red, kept = [], []
        for v in rest:
            m = np.array(red + [v]) if red else np.array([v])
            if _rank_mod_p(m, p) > len(red):
                red.append(v)
                kept.append(v)
        rest = kept
    return pairs


def _rank_mod_p(m: np.ndarray, p: int) -> int:
    m = m.copy() % p
    rows, cols = m.shape
    rank = 0
    for c in range(cols):
        piv = next((i for i in range(rank, rows) if m[i, c]), None)
        if piv is None:
            continue
        m[[rank, piv]] = m[[piv, rank]]
        m[rank] = m[rank] * pow(int(m[rank, c]), -1, p) % p
        for i in range(rows):
            if i != rank and m[i, c]:
                m[i] = (m[i] - m[i, c] * m[rank]) % p
        rank += 1
    return rank


class TwistedGround:
    """The theta^k ground states (momentum 0) of the sigma^k-twisted module, k = 2, 3, 4 (left
    vacuum energy 0: only these are massless). sigma^k = (g-hat)^k, of order N_k, with
    eta_k(a) = prod_{j<k} eta(a g^j). T_k is built in a symplectic (clock-shift) basis of
    K_k/(1 - g^k)Gamma, prime by prime. Also the action of sigma on T_k (orbifold projection),
    fixed up to a scalar by sigma U_a sigma^-1 = eta(a) U_{sigma a}."""

    def __init__(self, k: int, key: tuple = BALANCED):
        from sympy import ZZ
        from sympy.matrices.normalforms import smith_normal_decomp

        from strings4d.lattice_lift import StandardLift, integer_kernel

        self.k, self.key = k, key
        mb = ct.model_basis(key)
        gm = sp.Matrix(mb["gram"].tolist())
        g = sp.Matrix(mb["g"].tolist())
        n = gm.shape[0]
        self.n = n
        gk = g**k
        nk = 1
        while gk**nk != sp.eye(n):
            nk += 1
        self.N = nk
        ifix = integer_kernel(gk - sp.eye(n))
        kk = integer_kernel(gm * ifix.T)
        mk = (gk - sp.eye(n)) * kk.T * (kk * kk.T).inv()
        assert all(x.is_integer for x in mk)
        d, s, t = smith_normal_decomp(mk, domain=ZZ)
        self.nkr = kk.shape[0]
        self.d = [int(abs(d[i, i])) for i in range(self.nkr)]
        self.kp = np.array((t.inv() * kk).tolist(), dtype=np.int64)
        self.smith_t = np.array(t.tolist(), dtype=np.int64)
        self.smith_s = np.array(s.tolist(), dtype=np.int64)
        self.dmat = d
        self.kk = np.array(kk.tolist(), dtype=np.int64)
        self.kkinv = (kk.T * (kk * kk.T).inv())  # Gamma coords -> K coords
        self.gm = np.array(gm.tolist(), dtype=np.int64)
        self.g = np.array(g.tolist(), dtype=np.int64)
        self.gk = np.array(gk.tolist(), dtype=np.int64)
        self._gmo = np.array(gm.tolist(), dtype=object)
        a0 = gm * ifix.T * (ifix * gm * ifix.T).inv() * ifix
        self._a0 = np.array([[_fr(x) for x in row] for row in a0.tolist()], dtype=object)
        self.lift = StandardLift(g, gm)
        u = np.triu(self.gm, 1) + np.diag(np.diag(self.gm) // 2)
        p24 = 12 * u
        gj = np.eye(n, dtype=np.int64)
        for j in range(1, nk):
            gj = gj @ self.gk
            p24 = p24 - (12 * j // nk - 6) * (gj @ self.gm)
        assert all((12 * j) % nk == 0 for j in range(1, nk))
        self.P = p24
        self._magnitudes()
        self._scalars()
        self._build()

    # -- phases
    def c(self, a, b) -> F:
        return F(int(np.asarray(a) @ self.P @ np.asarray(b)) % 24, 24)

    def comm(self, a, b) -> F:
        return (self.c(a, b) - self.c(b, a)) % 1

    def comm_bk(self, a, b) -> F:
        s = F(0)
        x = np.asarray(a)
        for j in range(self.N):
            s -= (F(1, 2) + F(j, self.N)) * int(x @ self.gm @ np.asarray(b))
            x = x @ self.gk
        return s % 1

    def eta1(self, a) -> F:
        return F(self.lift.q([int(x) for x in a]), 2)

    def eta(self, a) -> F:
        s = F(0)
        x = np.asarray(a, dtype=np.int64)
        for _ in range(self.k):
            s += self.eta1(x)
            x = x @ self.g
        return s % 1

    def norm0(self, a) -> F:
        p = np.asarray([int(x) for x in a], dtype=object) @ self._a0
        return F(p @ self._gmo @ p)

    def _magnitudes(self):
        gkf = self.gk.astype(float)
        gmf = self.gm.astype(float)
        s = math.log(self.N) * gmf
        gj = np.eye(self.n)
        for j in range(1, self.N):
            gj = gj @ gkf
            s -= math.log(abs(1 - np.exp(2j * np.pi * j / self.N))) * (gj @ gmf)
        assert np.allclose(s, s.T)
        self.S = s

    def phi(self, a) -> float:
        a = np.asarray(a, dtype=float)
        return float(np.exp(-(a @ self.S @ a) / 2))

    def kappa_list(self, vecs, mult) -> F:
        s = F(0)
        nz = [i for i, m in enumerate(mult) if m]
        for i in nz:
            s -= F(mult[i] * (mult[i] - 1), 2) * self.c(vecs[i], vecs[i])
        for i, j in itertools.combinations(nz, 2):
            s -= mult[i] * mult[j] * self.c(vecs[i], vecs[j])
        return s % 1

    # -- lambda on M = (1 - g^k) Gamma at momentum 0
    def _scalars(self):
        mus, lam = [], []
        for j in range(self.n):
            a = np.zeros(self.n, dtype=np.int64)
            a[j] = 1
            sa = a @ self.gk
            lam.append((self.c(a, -a) - self.c(sa, -a) + self.eta(a) - self.norm0(a) / 2) % 1)
            mus.append(sa - a)
        self.mus, self.lam = mus, lam
        self.relations_ok = True
        for i in range(self.nkr, self.n):  # combinations of the mu_j that vanish
            m = [int(x) for x in self.smith_s[i]]
            assert not sum(mj * mu for mj, mu in zip(m, mus, strict=True)).any()
            if self._lam_comb(m) != 0:
                self.relations_ok = False

    def _lam_comb(self, m) -> F:
        val = self.kappa_list(self.mus, list(m))
        for mj, lj in zip(m, self.lam, strict=True):
            val += mj * lj
        return val % 1

    def lam_of(self, vec) -> F:
        """lambda(m) for m in M (Gamma coordinates)."""
        kc = np.array([_fr(x) for x in (sp.Matrix([list(vec)]) * self.kkinv)], dtype=object)
        y = kc @ self.smith_t
        x = [0] * self.n
        for i in range(self.nkr):
            q = F(y[i]) / int(self.dmat[i, i])
            assert q.denominator == 1
            x[i] = int(q)
        m = [int(v) for v in np.array(x, dtype=object) @ self.smith_s]
        assert np.array_equal(sum(mj * mu for mj, mu in zip(m, self.mus, strict=True)), vec)
        return self._lam_comb(m)

    def smith_coords(self, vec) -> list:
        """Coordinates of a vector of K in the Smith basis k'_i."""
        kc = sp.Matrix([list(vec)]) * self.kkinv
        tc = np.array([_fr(x) for x in kc], dtype=object) @ self.smith_t
        return [int(x) for x in tc]

    # -- T_k in a symplectic basis
    def _build(self):
        assert all(x in (1, 2, 3, 6) for x in self.d), self.d
        self.blocks = []  # (p, x vector, y vector) lattice vectors
        for p in (2, 3):
            idx = [i for i in range(self.nkr) if self.d[i] % p == 0]
            if not idx:
                continue
            us = [(self.d[i] // p) * self.kp[i] for i in idx]
            form = np.array([[int(self.comm(a, b) * p) % p for b in us] for a in us])
            assert all(self.comm(a, b) * p == int(self.comm(a, b) * p) for a in us for b in us)
            for x, y in _fp_solve_symplectic(form, p):
                xv = sum(int(c) * u for c, u in zip(x, us, strict=True))
                yv = sum(int(c) * u for c, u in zip(y, us, strict=True))
                self.blocks.append((p, xv, yv, idx, us))
        self.dim = math.prod(b[0] for b in self.blocks)
        ops = []
        for bi, (p, xv, yv, _, _) in enumerate(self.blocks):
            z = np.diag([_e(F(j, p)) for j in range(p)])
            sh = np.roll(np.eye(p), 1, axis=0)
            om = self.comm(xv, yv)
            assert om == F(1, p), om
            sx = (F(p * (p - 1), 2) * self.c(xv, xv) + self.lam_of(p * xv)) % 1
            sy = (F(p * (p - 1), 2) * self.c(yv, yv) + self.lam_of(p * yv)) % 1
            mats = []
            for mat, s_ in ((z, sx), (sh, sy)):
                full = np.ones((1, 1), dtype=complex)
                for bj, blk in enumerate(self.blocks):
                    full = np.kron(full, mat if bj == bi else np.eye(blk[0]))
                mats.append(_e(s_ / p) * full)
            ops.append(mats)
        self.ops = ops
        self.basis_vecs = [v for blk in self.blocks for v in (blk[1], blk[2])]
        self.basis_mats = [m for pair in ops for m in pair]
        # coordinates of the symplectic basis in A_p (for reduction)
        self._red = {}
        for p in (2, 3):
            blks = [(i, b) for i, b in enumerate(self.blocks) if b[0] == p]
            if not blks:
                continue
            idx, us = blks[0][1][3], blks[0][1][4]
            rows = []
            for _, b in blks:
                for v in (b[1], b[2]):
                    sc = self.smith_coords(v)
                    rows.append([(sc[i] // (self.d[i] // p)) % p for i in idx])
            mat = sp.Matrix(rows)
            self._red[p] = (idx, [i for i, _ in blks], mat.inv_mod(p))

    def u_tilde(self, vec) -> np.ndarray:
        """U~_gamma on T_k for gamma in K_k (phase cocycle only)."""
        vec = np.asarray(vec, dtype=np.int64)
        sc = self.smith_coords(vec)
        coefs = [0] * len(self.basis_vecs)
        for p, (idx, blk_ids, inv) in self._red.items():
            ap = []
            for i in idx:
                e = next(x for x in range(self.d[i]) if x % p == 1 % p
                         and x % (self.d[i] // p) == 0) if self.d[i] != p else 1
                ap.append(((sc[i] * e) % self.d[i]) // (self.d[i] // p) % p)
            cvec = [int(x) % p for x in sp.Matrix([ap]) * inv]
            for n_, bid in enumerate(blk_ids):
                coefs[2 * bid] = int(cvec[2 * n_])
                coefs[2 * bid + 1] = int(cvec[2 * n_ + 1])
        w = sum((cf * v for cf, v in zip(coefs, self.basis_vecs, strict=True)),
                np.zeros(self.n, dtype=np.int64))
        m = vec - w
        ph = self.lam_of(m) - self.c(w, m) + self.kappa_list(self.basis_vecs, coefs)
        out = np.eye(self.dim, dtype=complex)
        for cf, mat in zip(coefs, self.basis_mats, strict=True):
            if cf:
                out = out @ np.linalg.matrix_power(mat, cf)
        return _e(ph % 1) * out

    def check(self, trials: int = 12, seed: int = 0) -> dict:
        rng = np.random.default_rng(seed)
        comm_ok = all(self.comm(a, b) == self.comm_bk(a, b)
                      for a in self.kk[:6] for b in self.kk[:6])
        err_c, err_s = 0.0, 0.0
        for _ in range(trials):
            a = rng.integers(-2, 3, size=self.nkr) @ self.kk
            b = rng.integers(-2, 3, size=self.nkr) @ self.kk
            ua, ub, uab = self.u_tilde(a), self.u_tilde(b), self.u_tilde(a + b)
            err_c = max(err_c, float(np.linalg.norm(ua @ ub - _e(self.c(a, b)) * uab)))
            # (4.30) at momentum 0 for a in K: U_{sigma^k a} = eta_k(a) e^{2 pi i b_a} U_a
            ph = self.eta(a) - F(int(a @ self.gm @ a), 2)
            err_s = max(err_s, float(np.linalg.norm(self.u_tilde(a @ self.gk) - _e(ph) * ua)))
        return {"dim": self.dim, "N": self.N, "d": sorted(x for x in self.d if x > 1),
                "M_relations": self.relations_ok, "commutator_bk": comm_ok,
                "cocycle_err": err_c, "sigma_k_err": err_s}

    # -- sigma on T_k and the zero modes of g0
    def sigma_hat(self) -> np.ndarray:
        """sigma on T_k with sigma U~_a sigma^-1 = eta(a) U~_{a g} (a in K_k), normalised so that
        sigma^6 = 1 (an overall sixth root of unity is left free)."""
        clocks = [(self.basis_mats[2 * i], self.basis_vecs[2 * i]) for i in range(len(self.blocks))]
        shifts = [(self.basis_mats[2 * i + 1], self.basis_vecs[2 * i + 1])
                  for i in range(len(self.blocks))]
        v0 = np.zeros(self.dim, dtype=complex)
        v0[0] = 1
        stack = []
        for mat, vec in clocks:
            al = (mat @ v0)[0]
            img = _e(self.eta1(vec)) * self.u_tilde(vec @ self.g)
            stack.append(img - al * np.eye(self.dim))
        u, s, vh = np.linalg.svd(np.vstack(stack))
        assert s[-1] < 1e-8 and s[-2] > 1e-6
        w0 = vh[-1].conj()
        shift_img = []
        for mat, vec in shifts:
            beta = (mat @ v0)[np.argmax(np.abs(mat @ v0))]
            shift_img.append(_e(self.eta1(vec)) * self.u_tilde(vec @ self.g) / beta)
        # basis |c> = prod shift_i^{c_i} |0> (tensor order)
        sig = np.zeros((self.dim, self.dim), dtype=complex)
        dims = [b[0] for b in self.blocks]
        for cvec in itertools.product(*[range(x) for x in dims]):
            vin = v0
            vout = w0
            for i, c_ in enumerate(cvec):
                for _ in range(c_):
                    vin = self.basis_mats[2 * i + 1] @ vin / (self.basis_mats[2 * i + 1] @ v0)[
                        np.argmax(np.abs(self.basis_mats[2 * i + 1] @ v0))]
                    vout = shift_img[i] @ vout
            j = int(np.argmax(np.abs(vin)))
            sig[:, j] = vout / vin[j]
        s6 = np.linalg.matrix_power(sig, 6)
        lam = s6[0, 0]
        assert np.allclose(s6, lam * np.eye(self.dim), atol=1e-8)
        return sig / lam ** (1 / 6)

    def zero_mode(self, x: np.ndarray) -> np.ndarray:
        """x_(0) on the ground states (momentum 0) for x in the current basis: only roots in
        K_k (a_0 = 0) act, by phi(a) U~_a; the Cartan acts by (h|0) = 0."""
        ca = ct.current_algebra(self.key)
        nh = ca["nh"]
        out = np.zeros((self.dim, self.dim), dtype=complex)
        if not hasattr(self, "_zr"):
            self._zr = {}
            for j, a in enumerate(ca["roots"]):
                av = np.array(a, dtype=object)
                if not any(av @ self._a0):
                    self._zr[j] = self.phi(a) * self.u_tilde(np.array(a, dtype=np.int64))
        for j, m in self._zr.items():
            if abs(x[nh + j]) > 1e-14:
                out += x[nh + j] * m
        return out


@cache
def twisted_ground(k: int, key: tuple = BALANCED) -> TwistedGround:
    return TwistedGround(k, key)


def ground_checks(k: int, key: tuple = BALANCED) -> dict:
    """Relations, sigma relation, and the zero-mode homomorphism on g0 for theta^k."""
    t = twisted_ground(k, key)
    out = t.check()
    sig = t.sigma_hat()
    rng = np.random.default_rng(1)
    err = 0.0
    for _ in range(6):
        a = rng.integers(-2, 3, size=t.nkr) @ t.kk
        lhs = sig @ t.u_tilde(a) @ np.linalg.inv(sig)
        err = max(err, float(np.linalg.norm(lhs - _e(t.eta1(a)) * t.u_tilde(a @ t.g))))
    out["sigma_err"] = err
    fs = ct.fixed_subalgebra(key)
    q, ads = fs["basis"], fs["ads"]
    zs = [t.zero_mode(q[:, i]) for i in range(q.shape[1])]
    scale = max(np.linalg.norm(z) for z in zs)
    herr = 0.0
    for i in range(q.shape[1]):
        adx = ct._ad_of(q[:, i], ads)
        for j in range(i + 1, q.shape[1]):
            br = adx @ q[:, j]
            herr = max(herr, float(np.linalg.norm(zs[i] @ zs[j] - zs[j] @ zs[i]
                                                  - t.zero_mode(br))))
        herr = max(herr, float(np.linalg.norm(sig @ zs[i] - zs[i] @ sig)))
    out["homomorphism_err"] = herr / scale**2
    return out


@cache
def ground_su3(k: int, key: tuple = BALANCED, seed: int = 11) -> dict:
    """su(3)_A, su(3)_B irreps of the theta^k ground states, split by the eigenvalue
    e(j/6) of sigma (j = 0..5, up to the free overall sixth root)."""
    t = twisted_ground(k, key)
    sig = t.sigma_hat()
    data = _su3_simple(key, seed)
    kinv, cart = data["kinv"], data["cartan"]
    zc = [t.zero_mode(cart[:, i]) for i in range(cart.shape[1])]
    rng = np.random.default_rng(7)
    gen = sum((rng.normal() + 1j * rng.normal()) * z for z in zc) + 10 * np.pi * sig
    w, v = np.linalg.eig(gen)
    vi = np.linalg.inv(v)
    out: dict = {}
    for i in range(len(w)):
        mu = np.array([vi[i] @ z @ v[:, i] for z in zc])
        ev = vi[i] @ sig @ v[:, i]
        j = int(round((np.angle(ev) / (2 * np.pi)) * 6)) % 6
        assert abs(ev - np.exp(2j * np.pi * j / 6)) < 1e-6
        labs = tuple(tuple(int(round((2 * (mu @ kinv @ s) / (s @ kinv @ s)).real))
                           for s in data["simple"][nm]) for nm in ("A", "B"))
        out.setdefault(j, Counter())[labs] += 1
    res = {}
    for j, cnt in sorted(out.items()):
        entry = {"count": sum(cnt.values())}
        for n_, nm in enumerate(("A", "B")):
            dec = c19._su3_irreps(Counter({lb[n_]: 0 for lb in cnt}) + Counter(
                [lb[n_] for lb, m in cnt.items() for _ in range(m)]), 8, key)
            entry[nm] = {"irreps": dict(dec), **c19._orient(dec)}
        res[j] = entry
    return res


# -------------------------------- Part B': a vacuum that keeps su(3)_B x su(2)_7 (Kac frame)




def _vacuum_states() -> tuple:
    from strings4d import core_eighteen as c18

    st = c18._st
    return (
        st(("-2", "5/3", "0", "8/3", "-2/3", "2/3", "1", "-1/3", "-1/3", "1", "1/3", "-1/3", "2",
            "1/3", "1/3", "-8/3", "-1/3", "-3"), 4, ("2/3", "1/3", "0")),
        st(("-1/2", "-1/3", "0", "13/6", "1/3", "-1/3", "-1", "1/6", "-1/3", "1/2", "1/3", "1/6",
            "4", "-1/6", "-1/6", "-2/3", "1/6", "-7/2"), 1, ("1/6", "1/3", "1/2")),
        st(("1", "0", "0", "-3", "0", "0", "0", "0", "0", "0", "0", "-1", "-4", "0", "0", "1",
            "0", "4"), 0, ("1", "0", "0")),
        st(("2", "-4/3", "0", "-7/3", "1/3", "-1/3", "0", "-1/3", "2/3", "-1", "-2/3", "2/3",
            "-4", "1/3", "1/3", "7/3", "-1/3", "3"), 4, ("2/3", "1/3", "0")),
    )


def pair_content(fx: int = 8, fy: int = 6, key: tuple = BALANCED) -> dict:
    """Kac frame: irreps of factor fx x factor fy (core_fourteen factor indices; 8 = su(3)_B,
    6 = su(2)_7) of the left-handed fermions, per sector, and the net content
    N(R) - N(Rbar) over the whole spectrum for the irreps charged under both."""
    from strings4d import core_fourteen as c14

    fac = c14.g0_structure(key)["factors"]
    lf = c14.left_fermions(key)
    per: dict = {}
    tot: Counter = Counter()
    for name in ("untwisted", "theta1", "theta2", "theta3", "theta4", "theta5"):
        w = Counter()
        for p in lf[name]:
            lab = c14.weight_labels(p, key)[0]
            w[(lab[fx], lab[fy])] += 1
        dec: Counter = Counter()
        while w:
            w = Counter({k: v for k, v in w.items() if v})
            if not w:
                break
            top = max(w, key=lambda t: (sum(t[0]) + sum(t[1]), t))
            m = w[top]
            dec[top] += m
            for a, ma in c14._irrep_weights(fx, top[0], key).items():
                for b, mb in c14._irrep_weights(fy, top[1], key).items():
                    w[(a, b)] -= m * ma * mb
        per[name] = {k: v for k, v in dec.items() if any(k[0]) and any(k[1])}
        tot += dec
    net: Counter = Counter()
    for (a, b), m in tot.items():
        if not (any(a) and any(b)):
            continue
        conj = (c14._conj_labels(fac[fx], a), b)
        net[(a, b)] += m
        net[conj] -= m
    net = {k: v for k, v in net.items() if v > 0}
    return {"per_sector": per, "net": net}


def vacuum_32(key: tuple = BALANCED) -> dict:
    """The 4-vev vacuum of R432: D-flat (exact weights), F-flat to all orders under the R389
    selection rules, unbroken algebra (keeps su(2)_7 = factor 6 and su(3)_B = factor 8)."""
    from strings4d import core_eighteen as c18

    S = c18.vacuum_indices(_vacuum_states(), key)
    w = c18.exact_weights(S, key)
    bound = c18.all_orders_bound(S, key)["degree"]
    u = c18.unbroken(S, key)
    return {"S": S, "weights": w, "bound": bound, "flat": c18.flat_degree(S, bound, key),
            "q_A": [c18.q_anomalous(c18.classes(key)[i][0][0], key) for i in S],
            "sectors": [c18.classes(key)[i][0][1] for i in S],
            "roots_per_factor": u["roots_per_factor"], "types": u["types"], "dim": u["dim"],
            "u1": u["u1"]}
