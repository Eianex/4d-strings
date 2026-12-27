"""Model 2532, rational point "plane": one-loop masses of scalars of the sectors theta^3, theta^3 h.

The vertex operators hold a Z2 twist field for 8 left and 4 right directions. The torus two-point
function at zero momentum is exact here: `Corr.value` for one spin structure class (al, be) and
theta^b. In the canonical ghost picture 0 the vertex at k = 0 is (excited plane 1 + excited
plane 3). Ingredients:
- directions twisted by -1: momentum weight exp(i pi p^2 Pi(z)), `ray` integrates Pi'(z) and the
  derivative of the logarithm of the quantum part from z = 0; `plane` gives the periods of the cut
  differentials theta1(w-z/2+u)/sqrt(theta1(w) theta1(w-z)). u = b/3 for plane 1, 0 otherwise;
- lattice sum (`Lattice`, `NTheta`) over the 248832 glue classes of the frozen sublattices;
- untwisted left directions: charge q (q^2 = 1), exp(2 pi i q.p z).
`integral`: G(tau) = tau_2 int d^2z of the sum, with |z|^-4 defined by analytic continuation.
Then m^2 = pole part + smooth part, in units of g^2 M_s^2/(48 pi^2):
    smooth = -(3/(8 pi^2)) (1/12) (1/pi^2) int_F d^2tau/tau_2^2 Re G,
    pole   = (1/2) sum_i r_i (q.D_i)     (half of e6_fi_2532.pole_mass: there g is the gauge
             coupling g_a, here g^2 = 2 g_a^2, because the gauge currents have level 2).
The combinations theta^b without h or (-1)^F h phases (al, be) = (0, 0) vanish identically: the
smooth part is zero in the supersymmetric orbifold and only the Fayet-Iliopoulos mass is left.

Run (seconds): PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_scalar_masses_2532.py
Checks (10 min): --check CACHE. Rebuild (2 h, 3 GB): --build CACHE, with CACHE/orb0.pkl of
e6_no_susy_orbits.setup and CACHE/energy2532.pkl of e6_vacuum_2532.
"""

import argparse
import itertools
import json
import math
import pickle
from pathlib import Path

import e6_fi_2532 as fi
import e6_no_susy as ns
import e6_vacuum_2532 as vc
import e6_vacuum_energy as ve
import e6_vacuum_moduli as vm
import numpy as np
import sympy as sp
from scipy.optimize import linprog, minimize
from scipy.special import expn

from strings4d import front_a3 as fa

PI = math.pi
DATA = Path(__file__).resolve().parents[1] / "data" / "e6_scalar_masses_2532.json"
SUM = np.arange(-14, 15)
# three with T = -24, the one with W = 6, four of the twelve, u^c triplet, two d triplets, the
# Higgs-like doublet and two Q-like fields
IDS = [276, 237, 280, 274, 250, 259, 251, 255, 292, 285, 275, 192, 222, 206]
# one weight of every other multiplet of the two sectors
MORE = [198, 208, 228, 231, 261, 252, 253, 263, 264, 265, 267, 272, 273, 289]
FACTOR = -3 / (8 * PI**2) / 12 / PI**2


def th(a, b, z, tau):
    """theta[a, b](z) = sum exp(i pi tau (n+a)^2 + 2 pi i (n+a)(z+b)), centred for complex z."""
    z = np.asarray(z, complex)
    n = SUM.reshape(-1, *[1] * z.ndim) + np.round(-z.imag / tau.imag) + a
    return np.exp(1j * PI * tau * n * n + 2j * PI * n * (z + b)).sum(0)


def dth1(k, z, tau):
    """k-th derivative of theta1."""
    z = np.asarray(z, complex)
    n = SUM.reshape(-1, *[1] * z.ndim) + np.round(-z.imag / tau.imag) + .5
    return -((2j * PI * n)**k * np.exp(1j * PI * tau * n * n + 2j * PI * n * (z + .5))).sum(0)


def th1(z, tau):
    return dth1(0, z, tau)


def double_pole(y, s, tau):
    """1/y^2 + ..., multiplier exp(-2 pi i s): -d/dy theta1(y+s) theta1'/(theta1(y) theta1(s))."""
    a, b, c = th1(y + s, tau), th1(y, tau), th1(s, tau)
    return -dth1(1, 0, tau) / c * (dth1(1, y + s, tau) / b - a * dth1(1, y, tau) / b**2)


def branch(log):
    """Continuous logarithm along axis 0."""
    d, log = np.diff(log.imag, axis=0), log.copy()
    log[1:] -= 2j * PI * np.cumsum(np.round(d / (2 * PI)), axis=0)
    return log


def plane(z, tau, u, n=60):
    """A_u A_-u and the constant of the quantum correlator, any z = a tau + b with |a|, |b| < 1."""
    z = np.asarray(z, complex)
    f = z.ravel()
    low = abs(f.imag / tau.imag) <= .5
    A, B = np.empty(f.shape, complex), np.empty(f.shape, complex)
    if low.any():
        A[low], B[low] = line(f[low], tau, u)
    if (~low).any():
        A[~low], B[~low] = arc(f[~low], tau, u, n)
    return A.reshape(z.shape), B.reshape(z.shape)


def line(z, tau, u):
    """a period on a straight line between the cuts (periodic: trapezoid rule)."""
    n = int(28 / (PI * .2 * tau.imag)) + 8 if tau.imag < .7 else 72
    a = z.imag / tau.imag
    sg = np.where(a >= 0, 1, -1)
    h = -sg * (1 - abs(a)) / 2 * tau.imag
    p = np.arange(n)[:, None] / n + 1j * h
    f, g = th1(p, tau), th1(p - z, tau)
    R = np.exp(.5 * (branch(np.log(f)) + branch(np.log(g))))
    up = (th1(p - z / 2 + u, tau) / R).mean(0)
    dn = (th1(p - z / 2 - u, tau) / R).mean(0)
    w = .41 + 1j * (h + sg * .25 * tau.imag)
    num = .5 * (f * th1(w - z, tau) * double_pole(p - w, u - z / 2, tau)
                + g * th1(w, tau) * double_pole(p - w, u + z / 2, tau))
    return up * dn, -(num / R).mean(0) / (th1(w - z / 2 - u, tau) * up)


def arc(z, tau, u, n):
    """The same period on an arc from 0 to 1 (tanh-sinh rule)."""
    t = np.linspace(-3.1, 3.1, 2 * n + 1).reshape(-1, *[1] * z.ndim)
    s = np.tanh(PI / 2 * np.sinh(t))
    x, y = .5 * (1 + s), .5 * (1 - s)
    w = 3.1 / n * PI / 4 * np.cosh(t) / np.cosh(PI / 2 * np.sinh(t))**2
    a = z.imag / tau.imag
    sg, bow = np.where(a >= 0, 1, -1), np.clip(abs(a) * 2 - .7, -.35, 1)
    hgt = .45 * tau.imag * bow * 1j * sg
    p, dp = x + 4 * x * y * hgt, 1 + 4 * (y - x) * hgt
    side = np.where(x < .5, 1, -1)                      # theta1(w-1) = -theta1(w): accurate ends
    f = th1(np.where(x < .5, p, -y + 4 * x * y * hgt), tau) * side
    g = th1(p - z, tau)
    R = np.exp(.5 * branch(np.log(f))) * np.exp(.5 * branch(np.log(g)))
    up = (w * dp * th1(p - z / 2 + u, tau) / R).sum(0)
    dn = (w * dp * th1(p - z / 2 - u, tau) / R).sum(0)
    v = .41 + 1j * sg * tau.imag * (.45 * bow - .4) + 0 * z
    num = .5 * (f * th1(v - z, tau) * double_pole(p - v, u - z / 2, tau)
                + g * th1(v, tau) * double_pole(p - v, u + z / 2, tau))
    return up * dn, -(w * dp * num / R).sum(0) / (th1(v - z / 2 - u, tau) * up)


def slopes(z, tau, u, n=60):
    """Pi'(z) and d ln rho/dz."""
    aa, c = plane(z, tau, u, n)
    r = th1(z / 2 + u, tau) * th1(z / 2 - u, tau) / (th1(z, tau) * dth1(1, 0, tau))
    return 2j * PI * r / aa, -.25 * dth1(1, z, tau) / th1(z, tau) + c * r


def ray(z, tau, u, n=60, m=24):
    """Pi and ln rho without their logarithms at z = 0, integrated from 0 to z."""
    v, w = np.polynomial.legendre.leggauss(m)
    v, w = (1 + v) / 2, w / 2
    k, w = 1 - (1 - v)**2, 2 * w * (1 - v)
    k, w = k.reshape(-1, *[1] * z.ndim), w.reshape(-1, *[1] * z.ndim)
    c = 0 if u == 0 else -2j * math.sin(PI * u)**2 / PI
    a, b = slopes(k * z, tau, u, n)
    return (w * (a * z - c / k)).sum(0), (w * (b * z + .25 / k)).sum(0)


def kernel(M):
    _, u, r = fa._int_row_reduce(M.tolist())
    return sp.Matrix(u[r:])


class NTheta:
    """Theta_{N+c}(P) of the lattice (8, 2), also with y^2 inserted, for any P with Im P > 0."""

    def __init__(self, mod, point, bound=7.):
        lab, d = mod.order, mod.den
        h = fa._int_row_reduce(mod.gram.tolist())[0]
        reps = np.array(list(itertools.product(*[range(abs(int(h[i][i]))) for i in range(10)])))
        reps = reps[np.argsort(mod._label(reps))]
        assert (mod._label(reps) == lab).all()
        ip, neg = reps @ mod.adj @ reps.T, np.searchsorted(lab, mod._label(-reps))
        self.half = np.flatnonzero(np.arange(len(lab)) <= neg)
        self.back = np.empty(len(lab), int)
        self.back[self.half] = np.arange(len(self.half))
        self.back[neg[self.half]] = np.arange(len(self.half))
        two = np.where(neg[self.half] == self.half, 1., 2.)
        self.S = np.cos(2 * PI * (ip[np.ix_(self.half, self.half)] % d) / d) * two
        self.S /= math.sqrt(len(reps))
        self.t = (np.diag(ip) % (2 * d)) / d
        x, y, c = vm.Moduli.vectors(mod, point, bound)
        x2, y2 = (x**2).sum(1), (y**2).sum(1)
        key = np.round(np.c_[c, x2 * 1e6, y2 * 1e6]).astype(np.int64)
        _, i, k = np.unique(key, axis=0, return_index=True, return_counts=True)
        self.c, self.x2, self.y2, self.k, self.n = c[i], x2[i], y2[i], k.astype(float), len(reps)

    def base(self, P):
        w = self.k * np.exp(1j * PI * (P * self.x2 - np.conj(P) * self.y2))
        return [np.bincount(self.c, v.real, self.n) + 1j * np.bincount(self.c, v.imag, self.n)
                for v in (w, w * self.y2)]

    def __call__(self, P):
        ops = []
        for _ in range(60):
            n = round(P.real)
            if n:
                ops.append(n)
                P -= n
            if abs(P) >= .999:
                break
            ops.append(None)
            P = -1 / P
        a, b = self.base(P)
        for o in reversed(ops):
            if o is None:                           # Theta(-1/Q) = (-iQ)^4 (i conj Q) S Theta(Q)
                c, f = np.conj(P), (-1j * P)**4
                v = (self.S @ np.c_[a.real, a.imag, b.real, b.imag][self.half])[self.back]
                a, b = v[:, 0] + 1j * v[:, 1], v[:, 2] + 1j * v[:, 3]
                a, b = f * 1j * c * a, 1j / PI * c**2 * f * 1j * (a - 1j * PI * c * b)
                P = -1 / P
            else:
                ph = np.exp(1j * PI * self.t * o)
                a, b, P = a * ph, b * ph, P + o
        return a, b


class Lattice:
    """Glue classes of the sum of the frozen sublattices (seven planes, two right planes, N)."""

    def __init__(self, orb, x, mod, nth):
        g = orb.gram_l - orb.gram_r
        self.gf, self.nth, A = vm.num(g), nth, orb.A
        basis, one = orb.I.basis, sp.eye(28)
        first, second = kernel(A**2 - A + one), kernel(A**2 + A + one)
        fr = [p * basis for p in ve.planes(basis * g * basis.T)]
        low = sp.Matrix.vstack(*fr, second, first, mod.basis)
        h, _, _ = fa._int_row_reduce(low.tolist())
        self.h = np.array([float(t) for t in orb.h])
        self.dl = vm.num(basis).T @ np.array(x["representative"]) / 2
        self.reps = np.array(list(itertools.product(*(range(abs(int(h[i][i])))
                                                      for i in range(28)))), np.int64)
        self.blocks = [(vm.num(f), vm.num(f * g * f.T)) for f in fr]
        self.P1, self.P2 = ((vm.num(p), vm.num(-(p * g * p.T))) for p in (first, second))
        self.cN = mod.classes(np.round(self.reps @ self.gf @ vm.num(mod.basis).T).astype(np.int64))
        self.c1, self.c2 = self.co(self.reps, self.P1, -1), self.co(self.reps, self.P2, -1)
        self.in2 = abs(self.c2 - np.round(self.c2)).max(1) < 1e-9
        self.Ib, self.left_memory, self.right_memory = vm.num(basis), {}, {}

    def co(self, v, block, sign=1):
        b, G = block
        c = v @ self.gf @ b.T @ np.linalg.inv(G) * sign
        return np.round(c - np.floor(c + 1e-9), 9)

    def left(self, al, nu, qs, z, tau, sel):
        """Sum over the (14, 0) part as two factors U, V and the order of the classes."""
        key = al, len(sel)
        if key not in self.left_memory:
            cl = [np.unique(self.co(self.reps[sel] + al * self.dl, x), axis=0, return_inverse=True)
                  for x in self.blocks]
            iv, gr = np.array([c[1].ravel() for c in cl]).T, []
            for p in ([0, 1, 2, 3], [4, 5, 6]):
                u, inv = np.unique(iv[:, p], axis=0, return_inverse=True)
                gr.append((p, u, inv.ravel()))
            k = gr[0][2] * len(gr[1][1]) + gr[1][2]
            uk, ct = np.unique(k, return_counts=True)
            assert ct.min() == ct.max()
            self.left_memory[key] = ([c[0] for c in cl], gr,
                                     (np.argsort(k, kind="stable"), ct[0], uk))
        classes, groups, order = self.left_memory[key]
        r, out = [], []
        for (b, G), u in zip(self.blocks, classes, strict=True):
            m = int(math.sqrt(26 / (PI * tau.imag * np.linalg.eigvalsh(G)[0])) + 1.2)
            n = np.array(list(itertools.product(range(-m - 1, m + 1), repeat=len(G))), float)
            X = n[None] + u[:, None]
            quad = np.einsum("kni,ij,knj->kn", X, G, X)
            keep = np.flatnonzero(quad.min(0) < (math.sqrt(26 / (PI * tau.imag)) + .9)**2)
            X, quad = X[:, keep], quad[:, keep]
            qx = X @ (np.linalg.solve(self.Ib @ self.Ib.T, self.Ib @ b.T).T @ qs.T)
            w = np.exp(1j * PI * tau * quad + 2j * PI * X @ (b @ self.gf @ nu))
            r.append(np.einsum("kn,knzq->kzq", w, np.exp(
                2j * PI * qx[:, :, None, :] * z[None, None, :, None]), optimize=True))
        for p, u, _ in groups:
            t = 1
            for j, k in enumerate(p):
                t = t * r[k][u[:, j]]
            out.append(t.transpose(1, 2, 0))
        return *out, order

    def planar(self, c, G, t, extra=None):
        """Sum over the class c of exp(i pi t p^2) extra(p^2), and with p^2 inserted."""
        key = len(c), c[::97].tobytes()
        if key not in self.right_memory:
            self.right_memory[key] = np.unique(c, axis=0, return_inverse=True)
        u, inv = self.right_memory[key]
        n = np.array(list(itertools.product(range(-8, 9), repeat=2)), float)
        X = n[None] + u[:, None]
        q = np.einsum("kni,ij,knj->kn", X, G, X)
        e = np.exp(1j * PI * q[..., None] * np.atleast_1d(t))
        if extra:
            e = e * extra(q)[..., None]
        return e.sum(1)[inv.ravel()], (e * q[..., None]).sum(1)[inv.ravel()]


def qubit(sign):
    """Coefficient of the initial constant for theta^2 inserted: 1, or -+i/sqrt(3) if 3 p^2/2 is
    odd. The twist fields of plane 1 form a doublet on which these momenta act as Pauli matrices
    and theta^2 permutes them cyclically; a massless scalar uses one eigenvector or the other."""
    def f(p2):
        M = np.round(1.5 * p2).astype(int)
        assert abs(1.5 * p2 - M).max() < 1e-6
        return np.where(M % 2 == 0, 1 + 0j, -1j * sign / math.sqrt(3))
    return f


class Corr:
    def __init__(self, cache, point="plane", ids=IDS):
        orb = pickle.loads((Path(cache) / "orb0.pkl").read_bytes())["orb"]
        pot = pickle.loads((Path(cache) / "energy2532.pkl").read_bytes())
        x = vc.model()
        y = {p["name"]: p["y"] for p in vc.load()["points"]}[point]
        pt = vm.point_from(pot.mod, y) if y else pot.mod.rational
        self.L = Lattice(orb, x, pot.mod, NTheta(pot.mod, pt))
        self.split, self.Z = ns.Split(orb, x["representative"], x["eps"]), {}
        self.every, self.some = np.arange(len(self.L.reps)), np.flatnonzero(self.L.in2)
        m = fi.model()
        self.q = np.array([m.S[i]["q"] for i in ids])
        self.sign3 = np.array([int(np.sign(m.S[i]["L"][22])) for i in ids])   # r = (1/2, 0, +-1/2)
        Ib, gf = self.L.Ib, self.L.gf
        x = 2 * self.q @ np.linalg.solve(Ib @ gf @ Ib.T, Ib @ gf @ self.L.h)      # 2 q.h
        self.state = np.where(abs(x - np.round(x)) < 1e-6, -1, 1)   # q.h = 0 or 1/3 modulo 1/2

    @staticmethod
    def excited(z, tau, u, aa, c):
        """Correlator of the excited twist fields over that of the ground ones: E0 + |p|^2 E1."""
        t, n = th1(z, tau) * dth1(1, 0, tau), -th1(z / 2 + u, tau)**2
        return ((th1(z, tau)**2 * double_pole(z, u - z / 2, tau) - 2 * c * n) / t,
                4 * PI**2 / aa * n / t)

    def prepare(self, z, tau):
        P, rho = ray(z, tau, 0.)
        P = P + tau
        N = [self.L.nth(p) for p in P]
        return {"z": z, "tau": tau, "P": P, "rho": rho,
                "E": self.excited(z, tau, 0., *plane(z, tau, 0.)),
                "N": [np.array([n[k] for n in N]) for k in (0, 1)], "class": {}, "u": {}}

    def twisted(self, d, u):
        z, tau = d["z"], d["tau"]
        if u not in d["u"]:
            P, rho = ray(z, tau, u)
            m = np.arange(1, 60)
            log = (2 * np.cos(2 * PI * u * m) * np.log1p(-np.exp(2j * PI * tau)**m)).sum()
            P = P + tau + 1.5 / (1j * PI) * (log + np.log(2j * PI / 4) + np.log(z))
            d["u"][u] = P, rho, self.excited(z, tau, u, *plane(z, tau, u))
        return d["u"][u]

    def value(self, d, al, b, be, weight=(1, 1)):
        """Correlator (points z, scalars) with the projection theta^b h^be in the h^al sector."""
        L, z, tau = self.L, d["z"], d["tau"]
        e, sel, nu = ve.eta(tau), self.some if b else self.every, b * L.h + be * L.dl
        U, V, (o, mu, uk) = L.left(al, nu, self.q, z, tau, sel)
        if (al, b) not in d["class"]:
            d["class"][al, b] = [n[:, L.cN[sel][o]] for n in d["N"]]
        N, N2 = d["class"][al, b]
        S0, S1, S3 = (np.empty((len(z), len(self.q)), complex) for _ in range(3))
        for state in set(self.state) if b else (0,):
            if b:
                P, rho1, E1 = self.twisted(d, b / 3)
                on, other = self.state == state, 1
                c1 = L.planar(L.c1[sel], L.P1[1], P, qubit(state))
            else:
                rho1, E1, on = d["rho"], d["E"], np.full(len(self.q), True)
                other = L.planar(L.c2[sel], L.P2[1], tau)[0]
                c1 = L.planar(L.c1[sel], L.P1[1], d["P"])
            r0, r1 = (np.conj(other * c)[o].T for c in c1)
            for S, W in ((S0, N * r0), (S1, N * r1), (S3, N2 * r0)):
                Y = np.zeros((len(z), U.shape[2] * V.shape[2]), complex)
                Y[:, uk] = W.reshape(len(z), len(uk), mu).sum(2)
                Y = Y.reshape(len(z), U.shape[2], V.shape[2])
                S[:, on] = ((U[:, on] @ Y) * V[:, on]).sum(2)
        ratio = dth1(1, 0, tau) / th1(z, tau)
        k = np.linspace(0, 1, 40)[1:, None] * z
        g = np.log(k * dth1(1, 0, tau) / th1(k, tau))
        g = branch(np.concatenate([0 * g[:1], g]))[-1]
        left, right = ratio * np.exp(4 * d["rho"]) / z, np.exp(d["rho"] + rho1 + .5 * g) / z
        key, E3, out = (al, b, be), d["E"], 0
        if key not in self.Z:
            self.Z[key] = self.split.Z(0, al, b, be)
        for (el, er, facs), lv in self.Z[key].items():
            assert len(lv.C) == 1
            shift = np.round(vm.num(lv.lat.basis) @ L.gf @ nu - lv.NU[0] / lv.D)
            x = lv.C[0] * np.exp(-2j * PI * (lv.MU[0] / lv.D @ shift)) * e**el * np.conj(e)**er
            for _, role, _, a, c in facs:
                if role == "B":
                    x = x / np.conj(th(float(a), float(c), 0, tau))
            for sg in set(self.sign3):
                f1 = f3 = 1
                for _, role, i, a, c in facs:
                    if role == "F":
                        f1 = f1 * th(float(a), float(c), (0, -.5, 0, sg / 2)[i] * z, tau)
                        f3 = f3 * th(float(a), float(c), (0, .5, 0, -sg / 2)[i] * z, tau)
                t1 = np.conj(f1 * E1[0])[:, None] * S0 + np.conj(f1 * E1[1])[:, None] * S1
                t3 = np.conj(f3 * E3[0])[:, None] * S0 + np.conj(f3 * E3[1])[:, None] * S3
                out = out + x * .5 * (weight[0] * t1 + weight[1] * t3) * (self.sign3 == sg)
        return out * (left * np.conj(right))[:, None] / abs(e)**4 / tau.imag

    def shifts(self, z, tau, b, batch=8):
        """Sum over (al, be) and z + m + n tau: the projections with odd powers of theta."""
        out = np.zeros((len(z), len(self.q)), complex)
        for m, n in itertools.product((0, 1), (0, 1)):
            w = reduce(z + m + n * tau, tau)
            for i in range(0, len(w), batch):
                d = self.prepare(w[i:i + batch], tau)
                for al, be in ((0, 1), (1, 0), (1, 1)):
                    out[i:i + batch] += self.value(d, al, b, be)
        return out

    def full(self, z, tau):
        """All 144 - 36 pairs; those with theta^2 in the sector follow by modular covariance."""
        out = self.shifts(z, tau, 0) + 2 * self.shifts(z, tau, 2)
        for k in (0, 1, -1):
            w = tau + k
            out = out + 2 * self.shifts(z / w, -1 / w, 2) / abs(w)**4
        return out


def wp(z, tau):
    """Weierstrass function plus the constant that makes its integral 0."""
    d = dth1(1, z, tau) / th1(z, tau)
    return d * d - dth1(2, z, tau) / th1(z, tau) - PI / tau.imag


def reduce(z, tau):
    """z modulo 2 and 2 tau."""
    a = z.imag / tau.imag
    c = (z - a * tau).real
    return ((a + 1) % 2 - 1) * tau + (c + 1) % 2 - 1


# Exponents a of |z|^a near z = 0 besides -4: the exchange of e^(ikX) with k_L^2 = k_R^2 = p^2 gives
# a = p^2 - 4 with weight 1 - p^2/2. At this point the shortest such vectors have p^2 = 3/2, 8/3, 3.
POWERS = np.array([-2.5, -1., 0., 2., 4.])


def points(tau, start, nr=5, na=4, nb=5):
    """Points and weights of the torus outside the disc |z| < start: polar in |Re z| < 1/2,
    |Im z| < s; trapezoid rule in Re z above. They do not depend on tau_1, so that the terms with
    unequal levels cancel point by point in the average over tau_1."""
    zs, ws, s = [], [], min(.5, tau.imag / 2)
    corners = [.5 + 1j * s, -.5 + 1j * s, -.5 - 1j * s, .5 - 1j * s, .5 + 1j * s]
    for p, q in itertools.pairwise(corners):
        a, b = np.angle(p), np.angle(q)
        for t, wt in zip(*ve.gauss(na, a, b + 2 * PI * (b < a)), strict=True):
            e, n = np.exp(1j * t), 1j * (q - p)
            top = (p * np.conj(n)).real / (e * np.conj(n)).real
            for x, wr in zip(*ve.gauss(nr, start, top), strict=True):
                zs.append(x * e)
                ws.append(wt * wr * x)
    if (rest := tau.imag - 2 * s) > 1e-9:
        for h, wh in zip(*ve.gauss(max(2, math.ceil(2.6 * rest)), s, s + rest), strict=True):
            zs += [(k + .37) / nb - .5 + 1j * h for k in range(nb)]
            ws += [wh / nb] * nb
    return np.array(zs), np.array(ws)


def disc(ci, r, ph, tau, zs, ws, start):
    """The disc and the subtraction. Near 0 the function is R/|z|^4 + b/z^2 + b'/zbar^2 + ...:
    these terms are removed with wp, whose square has integral -pi^2/tau_2 by analytic
    continuation; the other powers are integrated in the disc, also by analytic continuation."""
    def harmonic(n):
        return np.einsum("rkq,k->rq", ci, ph**-n) / len(ph)
    R = np.linalg.solve(r[:, None]**np.r_[-4, POWERS[:-1]], harmonic(0))[0]
    g = np.linalg.pinv(r[:, None]**np.array([-2., 0, 2]))
    c0 = wp(1e-2 * np.exp(1j * PI * np.arange(8) / 4), tau).mean()
    um = (g @ harmonic(-2))[0] - R * np.conj(c0)
    up = (g @ harmonic(2))[0] - R * c0

    def singular(x):
        p = wp(x, tau)[..., None]
        return abs(p)**2 * R + p * um + np.conj(p) * up
    k = np.linalg.solve(r[:, None]**POWERS, (ci - singular(r[:, None] * ph)).mean(1))
    return (2 * PI * (start**(POWERS + 2) / (POWERS + 2)) @ k - ws @ singular(zs)
            - R * PI**2 / tau.imag)


def integral(corr, tau, nc=8, rad=(.08, .105, .13, .18, .24), start=.13):
    """tau_2 int d^2z of the two-point function."""
    (zs, ws), r = points(tau, start), np.array(rad)
    ph = np.exp(2j * PI * (np.arange(nc) + .3) / nc)
    v = corr.full(reduce(np.r_[zs, (r[:, None] * ph).ravel()], tau), tau)
    ci = v[len(zs):].reshape(len(r), nc, -1)
    return tau.imag * (ws @ v[:len(zs)] + disc(ci, r, ph, tau, zs, ws, start))


def nodes():
    """Quadrature of d^2tau/tau_2^2 on the fundamental domain with tau_2 < 3, and x -> -x."""
    out = []
    for x, wx in zip(*ve.gauss(4, 0., .5), strict=True):
        for y, wy in zip(*ve.gauss(1, math.sqrt(1 - x * x), 1.), strict=True):
            out.append((x, y, 2 * wx * wy / y**2))
    for u, wu in zip(*ve.gauss(4, 1 / 3, 1.), strict=True):
        xs = (1 / 12, 3 / 12, 5 / 12) if u > .75 else (1 / 8, 3 / 8)
        out += [(x, 1 / u, wu / len(xs)) for x in xs]
    return out[::-1]


def build(cache):
    """Values of G at the nodes, kept in CACHE after each node."""
    out = {"nodes": [n[:3] for n in nodes()], "G": {}}
    for name, ids in (("", IDS), ("_more", MORE)):
        kept, corr = Path(cache) / f"scalar_masses{name}.pkl", None
        done = pickle.loads(kept.read_bytes()) if kept.exists() else {}
        for k, (x, y, w) in enumerate(nodes()):
            if k not in done:
                corr = corr or Corr(cache, ids=ids)
                done[k] = x, y, w, integral(corr, complex(x, y))
                kept.write_bytes(pickle.dumps(done))
                print(k, x, y, done[k][3].real.round(1).tolist(), flush=True)
        for j, i in enumerate(ids):
            out["G"][str(i)] = [round(float(done[k][3][j].real), 3) for k in sorted(done)]
    DATA.write_text(json.dumps(out) + "\n")


def smooth(values, where):
    """Smooth part of m^2, the share of tau_2 > 3 in it and half the difference between its two
    estimates. For large tau_2 a loop with a massless scalar and one H of mass m grows as
    A + c (1 - exp(-kappa tau_2))/kappa, kappa = pi alpha' m^2; A and c come from the last two
    averages over tau_1, with alpha' m^2 = 1/12 and 1/3 (the lightest H at this point)."""
    rows = {}
    for (_, y, w), g in zip(where, values, strict=True):
        rows.setdefault(round(y, 9), []).append((w, g))
    body, (y0, y1), tail = sum(w * g for r in rows.values() for w, g in r), sorted(rows)[-2:], []
    g0, g1 = (np.mean([g for _, g in rows[y]]) for y in (y0, y1))
    for k in (PI / 12, PI / 3):
        c = (g1 - g0) * k / (math.exp(-k * y0) - math.exp(-k * y1))
        top = g1 + c * math.exp(-k * y1) / k
        tail.append(FACTOR * (top - c / k * expn(2, 3 * k)) / 3)
    return FACTOR * body + np.mean(tail), np.mean(tail), abs(tail[0] - tail[1]) / 2


def check(cache):
    """Theta identities, periodicity z -> z + 2 tau, modular covariance, colour and weak multiplets,
    and the vanishing of the supersymmetric projections."""
    tau, z = .137 + 1.21j, np.array([.31 + .22j, .12 + .57j, -.4 + .1j])
    P, rho = ray(z, tau, 0.)
    P = P + tau
    a = np.array([(th(0, .5, 0, p) / th(0, 0, 0, p))**2 for p in P])
    b = th(0, .5, 0, tau) * th(0, .5, z / 2, tau) / (th(0, 0, 0, tau) * th(0, 0, z / 2, tau))
    r = dth1(1, 0, tau) / th1(z, tau) * (th(0, 0, 0, tau) * th(0, 0, z / 2, tau))**4
    r = r / np.array([th(0, 0, 0, p) for p in P])**8
    print("theta identities", abs(a - b).max(), abs(np.exp(4 * rho) / z / r - 1).max())
    m = fi.model()
    key = [(s["k"], s["Y"], tuple(s["L"][20:]), round(float(s["q"] @ m.gi @ m.trace), 3),
            round(float(s["q"] @ fi.U1["W"]), 3), round(float(s["q"] @ fi.U1["B-L"]), 3))
           for s in m.S]
    roots = np.array([*json.loads(fi.DATA.read_text())["colour"], vc.model()["weak_root"]], float)

    def rotated(i, j):
        v = m.S[j]["q"] - m.S[i]["q"]
        return abs(v - np.linalg.lstsq(roots.T, v, rcond=None)[0] @ roots).max() < 1e-6
    same = {i: [j for j, k in enumerate(key) if k == key[i] and rotated(i, j)] for i in (192, 285)}
    corr = Corr(cache, ids=[*same[192], *same[285]])
    d = corr.prepare(z, tau)
    zero = [abs(corr.value(d, 0, b, 0)).max() / abs(corr.value(d, 1, b, 0)).max() for b in (0, 2)]
    print("projections (0, theta^b, 0) over (1, theta^b, 0)", zero)
    # sign and size of the pole part: with k != 0 the vertex adds sqrt(alpha' k^2/2) times the
    # unexcited operator exp(i q.Y + i r.H), whose two-point function has the term
    # 4 pi^2 <(q.p)(r.n)>/|z|^2; the plane-1 excited part alone has the same with (-1/2, sg/2)
    rad, ph = np.array([.05, .08, .12, .17]), np.exp(2j * PI * (np.arange(6) + .3) / 6)
    d1 = corr.prepare((rad[:, None] * ph).ravel(), tau)
    v = corr.value(d1, 0, 2, 1, (1, 0)).reshape(4, 6, -1).mean(1)
    v = np.linalg.solve(rad[:, None]**np.array([-4., -2, 0, 2]), v)[1]
    J = fi.Insertion(ve.Vacuum(corr.split)).seed((0, 0, 2, 1), tau) @ corr.L.nth(tau)[0]
    r1 = np.array([[0, -.5, 0, sg / 2] for sg in corr.sign3])
    print("two-point function against one-point function of J_A J_R", v.real, 2 * PI**2 / tau.imag
          * np.einsum("ki,iA,AB,kB->k", r1, J, m.gi, corr.q).real)
    v = corr.shifts(z, tau, 0)
    print("theta^0: T", abs(corr.shifts(z, tau + 1, 0) / v - 1).max(), "S",
          abs(corr.shifts(z / tau, -1 / tau, 0) / abs(tau)**4 / v - 1).max())
    v = corr.full(z, tau)
    for k, i in same.items():
        c = [corr.q.tolist().index(m.S[j]["q"].tolist()) for j in i]
        print("multiplet of", k, i, "spread", abs(v[:, c] / v[:, c[:1]] - 1).max())


def multiplets(m):
    """Representative -> weights of the same SU(3) x SU(2) multiplet and right momentum."""
    roots = np.array([*json.loads(fi.DATA.read_text())["colour"], vc.model()["weak_root"]], float)
    drop = np.linalg.pinv(roots) @ roots
    out = {}
    for i, s in enumerate(m.S):
        if s["a"] == 3 and s["L"][20] > 0:
            v = s["q"] - s["q"] @ drop
            out.setdefault((s["k"], *np.round(v, 5) + 0., *s["L"][20:]), []).append(i)
    return {next(i for i in v if i in IDS + MORE): v for v in out.values()}


def masses(m):
    raw, D = json.loads(DATA.read_text()), np.array(
        json.loads(fi.DATA.read_text())["tadpoles"]["plane"][0])
    out = {}
    for i, g in raw["G"].items():
        s, tail, err = smooth(g, raw["nodes"])
        out[int(i)] = {"pole": fi.pole_mass(m, D, int(i)) / 2, "smooth": s, "tail": tail,
                       "tail error": err}
        out[int(i)]["m2"] = out[int(i)]["pole"] + s
    return out


def vacuum(m, mass, rows):
    """Minimum of sum 2 m_i^2 w_i + |sum w q|^2/2 with w = |phi|^2 >= 0 over the weights `rows`
    (units M_s^2/(48 pi^2); potential over the gauge coupling g_a^2 = g^2/2), or a D-flat
    direction with negative slope. `rows` must have at most one weight of each multiplet: then the
    D-terms of the roots vanish and the ones of the Cartan generators are enough."""
    q, c = np.array([m.S[i]["q"] for i, _ in rows]), np.array([2 * mass[r]["m2"] for _, r in rows])
    flat = linprog(c, A_eq=np.vstack([q.T, np.ones(len(rows))]), b_eq=[0] * q.shape[1] + [1],
                   bounds=(0, None), method="highs")
    if flat.status == 0 and flat.fun < -1e-6:
        return -math.inf, {"D-flat": {rows[k][0]: round(float(w), 4) for k, w in enumerate(flat.x)
                                      if w > 1e-6}, "slope": round(flat.fun, 2)}
    A = (q @ np.linalg.cholesky(m.gi)).T
    r = minimize(lambda w: (c @ w + (A @ w) @ (A @ w) / 2, c + A.T @ (A @ w)), np.ones(len(c)),
                 jac=True, bounds=[(0, None)] * len(c), method="L-BFGS-B",
                 options={"maxiter": 20000, "ftol": 1e-14, "gtol": 1e-8})
    U = np.array([m.gi @ m.trace, fi.U1["W"], fi.U1["B-L"], fi.U1["6Y"]]).T
    return r.fun, {"vevs": {rows[k][0]: round(float(w), 2) for k, w in enumerate(r.x) if w > .01},
                   "V": round(float(r.fun), 1),
                   "left on T, W, B-L, 6Y": (r.x @ q @ U).round(2).tolist()}


def deepest(m, mass, tries=12, seed=0):
    """Local search over the choice of one weight in each charged multiplet."""
    groups = {r: v for r, v in multiplets(m).items() if r in mass}
    rng, best = np.random.default_rng(seed), (math.inf, None)
    for _ in range(tries):
        pick = {r: int(rng.choice(v)) for r, v in groups.items()}
        now, better = vacuum(m, mass, [(i, r) for r, i in pick.items()]), True
        while better and now[0] > -math.inf:
            better = False
            for r, v in groups.items():
                for i in v:
                    new = {**pick, r: i}
                    val = vacuum(m, mass, [(j, k) for k, j in new.items()])
                    if val[0] < now[0] - 1e-3:
                        pick, now, better = new, val, True
        best = min(best, now, key=lambda t: t[0])
        if best[0] == -math.inf:
            break
    return best[1]


def report():
    m = fi.model()
    mass, groups = masses(m), multiplets(m)
    print("units g_a^2 M_s^2/(48 pi^2), g_a the coupling of SU(3): twice those in units of g^2")
    print("scalar  sector weights 6Y    T   W  B-L    pole  smooth  (y>3)    m^2")
    for i, v in sorted(mass.items(), key=lambda t: t[1]["m2"]):
        s = m.S[i]
        print(f"{i:5d} {s['k']!s:8s} {len(groups[i]):2d}x {s['Y']:3d} "
              f"{s['q'] @ m.gi @ m.trace:5.0f} {s['q'] @ fi.U1['W']:4.0f} "
              f"{s['q'] @ fi.U1['B-L']:5.2f} "
              f"{2 * v['pole']:7.1f} {2 * v['smooth']:7.1f} "
              f"{2 * v['tail']:6.1f}+-{2 * v['tail error']:.1f} {2 * v['m2']:7.1f}")
    neutral = [(i, i) for i in mass if i in m.neutral]
    print("neutral only:", vacuum(m, mass, neutral)[1])
    for i in sorted(mass, key=lambda i: mass[i]["m2"])[:4]:
        print("only", i, vacuum(m, mass, [(i, i)])[1])
    print("one weight of every multiplet:", deepest(m, mass))


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--build", metavar="CACHE")
    p.add_argument("--check", metavar="CACHE")
    a = p.parse_args()
    if a.check:
        return check(a.check)
    if a.build:
        build(a.build)
    report()


if __name__ == "__main__":
    main()
