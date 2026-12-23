"""Models P2, P3 (children of e6_parent_first.py): exact one-loop masses of the scalars of the
sectors theta^3 and theta^3 h at several gravitino masses, against the leading formula in m_3/2.

Same two-point function as e6_scalar_masses_2532.py, with four changes:
- `Exact` contracts the frozen sublattices first (one vector over the classes of I*/I for each z),
  so any number of points of the torus moduli costs the same;
- the lift of theta^2 has the sign e(p.delta) here (`odd`);
- near the supersymmetric boundary the winding vectors 2kn are null and short, p^2 = 4 k^2 y_n^2:
  in the channel z -> 0 the twist fields exchange them with a known coefficient,
  R (1 - p^2/2) (mu |z|)^(p^2) / |z|^4, mu = |pi theta_j(0)^2/8|, and only in the parts with an
  odd power of theta (`Part`); the disc |z| < start is integrated with these powers;
- the tail tau_2 > cut is a sum over odd windings of the light circle (`tail`).

Commands (DIR/TAG of e6_fi_search.py):
    check DIR TAG CACHE          periodicity, modular covariance, multiplets, powers at z = 0
    build DIR TAG CACHE          one file per tau node, about 10 min each
    report DIR TAG CACHE         masses against the leading formula
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_scalar_masses_p2.py ...
"""

import itertools
import json
import math
import pickle
import sys
from pathlib import Path
from types import SimpleNamespace

import e6_fi_search as fs
import e6_no_susy as ns
import e6_parent_first as pf
import e6_scalar_masses_2532 as sm
import e6_vacuum_energy as ve
import e6_vacuum_moduli as vm
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa

PI = math.pi
# y_n^2 = m_3/2^2/(2 M_s^2); the tachyon of h appears at 1/16
Y2 = ("1/50", "1/32", "1/20", "61/1000")
IDS = {"0_165_4_6_0": [248, 251, 256, 259, 263, 264, 314, 316, 318, 323, 275, 329]}


class Glue(vm.Moduli):
    """The part of e6_vacuum_moduli.Moduli that NTheta and Lattice need."""

    def __init__(self, orb):
        g = orb.gram_l - orb.gram_r
        _, u, r = fa._int_row_reduce((orb.A + sp.eye(28)).tolist())
        basis = sp.Matrix(u[r:])
        for _ in range(3):
            basis = sp.Matrix(fa._lll(vm.num(basis * (orb.gram_l + orb.gram_r) * basis.T)).tolist()
                              ) * basis
        self.basis, self.gram = basis, basis * g * basis.T
        gi = self.gram.inv()
        self.gi, self.den = vm.num(gi), int(sp.ilcm(*(x.q for x in gi)))
        self.adj = np.array((self.den * gi).tolist(), np.int64)
        h = fa._int_row_reduce(self.gram.tolist())[0]
        reps = np.array(list(itertools.product(*(range(abs(int(h[i][i])))
                                                 for i in range(basis.rows)))), np.int64)
        lab = self._label(reps)
        self.order = np.sort(lab)
        assert len(np.unique(lab)) == abs(int(self.gram.det()))

    def point(self, orb):
        return tuple(self._frame(vm.num(self.basis * m * self.basis.T))
                     for m in (orb.gram_l, orb.gram_r))


class NTheta(sm.NTheta):
    """Vectors sorted by s = x^2 + y^2 and dropped below exp(-26) (bound 7: exp(-19) at
    Im P = .87); d = x^2 - y^2 takes few values."""

    def fill(self, x2, y2, c, k):
        s = np.argsort(x2 + y2)
        self.c, self.x2, self.y2, self.k = c[s], x2[s], y2[s], k[s].astype(float)
        self.s2 = self.x2 + self.y2
        self.d, self.di = np.unique(np.round((self.x2 - self.y2) * 1296) / 1296,
                                    return_inverse=True)
        assert len(self.d) < 200
        return self

    def base(self, P):
        i = np.searchsorted(self.s2, 26 / (PI * P.imag))
        w, ph = self.k[:i] * np.exp(-PI * P.imag * self.s2[:i]), np.exp(1j * PI * P.real * self.d)
        j = self.c[:i] * len(ph) + self.di[:i]
        return [np.bincount(j, v, self.n * len(ph)).reshape(self.n, -1) @ ph
                for v in (w, w * self.y2[:i])]


def thetas(nth, P):
    """[(a, b) of sm.NTheta.__call__] for several points of the moduli of one lattice."""
    ops, n0 = [], nth[0]
    for _ in range(60):
        n = round(P.real)
        if n:
            ops.append(n)
            P -= n
        if abs(P) >= .999:
            break
        ops.append(None)
        P = -1 / P
    v = np.array([n.base(P) for n in nth])                       # (M, 2, class)
    for o in reversed(ops):
        if o is None:
            c, f = np.conj(P), (-1j * P)**4
            w = v[..., n0.half].reshape(-1, len(n0.half))
            w = (n0.S @ np.concatenate([w.real, w.imag]).T).T[:, n0.back]
            v = (w[:len(w) // 2] + 1j * w[len(w) // 2:]).reshape(v.shape)
            a, b = v[:, 0], v[:, 1]
            v = np.stack([f * 1j * c * a, 1j / PI * c**2 * f * 1j * (a - 1j * PI * c * b)], 1)
            P = -1 / P
        else:
            v, P = v * np.exp(1j * PI * n0.t * o), P + o
    return v


def contract(U, V, iu, iv, nl, memo, key, step=128):
    """(z, q, label): sum over the cells of each label of U[iu] V[iv]. The cells of a label are
    products {u} x (set of v): the sums over the sets are done first."""
    if key not in memo:
        s = np.lexsort((iv, iu, np.repeat(np.arange(nl), len(iu) // nl)))
        iu, iv = iu[s].reshape(nl, -1), iv[s].reshape(nl, -1)
        k = (iu[0] == iu[0, 0]).sum()
        iu, iv = iu.reshape(nl, -1, k), iv.reshape(-1, k)
        assert (iu == iu[:, :, :1]).all()
        sets, i = np.unique(iv, axis=0, return_inverse=True)
        memo[key] = iu[:, :, 0], sets, i.reshape(nl, -1)
    iu, sets, iv = memo[key]
    out = np.empty((nl, *U.shape[:2]), complex)
    U, V = np.ascontiguousarray(U.transpose(2, 0, 1)), V.transpose(2, 0, 1)
    V = sum(V[s] for s in sets.T)
    for i in range(0, nl, step):
        out[i:i + step] = np.einsum("lczq,lczq->lzq", U[iu[i:i + step]], V[iv[i:i + step]])
    return out.transpose(1, 2, 0)


class Lattice(sm.Lattice):
    """Exact fractional parts: the rounding to 9 digits of the original costs 1e-5 of the sum of
    the sectors after cancellations."""

    def co(self, v, block, sign=1):
        b, G = block
        c = v @ (self.gf @ b.T @ np.linalg.inv(G)) * sign
        r = np.round((c - np.floor(c + 1e-7)) * 20736)
        assert abs(c - np.floor(c + 1e-7) - r / 20736).max() < 1e-7
        return r / 20736


def child(folder, tag):
    sub = Path(folder) / tag
    c, _ = pickle.loads((sub / "child.pkl").read_bytes())
    w = json.loads((sub / "result.json").read_text())["plane"]
    return c, sp.Matrix([[sp.Rational(z) for z in y] for y in w]) * c.nb


def at(c, w, y2):
    """The plane w with y_n^2 = y2 (same 5D torus and Wilson line)."""
    g, n = c.par.form, sp.Matrix([list(map(int, c.null))]) * c.nb
    w1 = w.row(0)
    w1 = w1 + (-1 / sp.Rational(y2) - (w1 * g * w1.T)[0]) / 2 * n
    assert (w1 * g * w.row(1).T)[0] == 0
    return sp.Matrix.vstack(w1, w.row(1))


class Exact(sm.Corr):
    def __init__(self, folder, tag, ids=None, y2s=Y2):
        c, w = child(folder, tag)
        m = c.model(w)
        orb, d = pf.engine(c)
        self.split, self.Z, self.odd, self.eta = ns.Split(orb, d), {}, c.odd, {}
        mod = Glue(orb)
        first = sm.NTheta(mod, mod.point(orb))
        self.L = L = Lattice(orb, {"representative": d}, mod, first)
        (self.classes1, self.i1), (self.classes2, self.i2) = (
            (u, i.ravel()) for u, i in (np.unique(c, axis=0, return_inverse=True)
                                        for c in (L.c1, L.c2)))
        self.every, self.some = np.arange(len(L.reps)), np.flatnonzero(L.in2)
        self.states = st = fs.light_states(c, m)
        self.ids = ids or IDS[tag]
        b = sp.Matrix(c.space.lats[1].basis)
        g = c.space.gram_l - c.space.gram_r
        self.back = back = vm.num(sp.Matrix(orb.I.basis) * g * b.T * (b * g * b.T).inv())
        self.q = np.round(6 * np.array([st.S[i]["q"] for i in self.ids]) @ back.T) / 6
        self.sign3 = np.array([int(np.sign(st.S[i]["L"][22])) for i in self.ids])
        assert all(st.S[i]["L"][20] > 0 for i in self.ids)
        Ib, gf = L.Ib, L.gf
        # theta^2 has the shift 2h + delta if `odd`
        h = L.h + L.dl / 2 * self.odd
        x = 2 * self.q @ np.linalg.solve(Ib @ gf @ Ib.T, Ib @ gf @ h)
        self.state = np.where(abs(x - np.round(x)) < 1e-6, -1, 1)
        self.y2s, self.nth = y2s, []
        for y in y2s:
            c.model(at(c, w, y))
            n = NTheta.__new__(NTheta)
            n.__dict__.update(first.__dict__)
            self.vectors(n, mod, mod.point(c.space))
            self.nth.append(n)
        self.child, self.w, self.memo = c, w, {}
        self.powers = [exponents(self, y) for y in y2s]
        for al, b, be in ((0, 0, 1), (1, 0, 0), (1, 0, 1), (0, 2, 1), (1, 2, 0), (1, 2, 1)):
            self.Z[al, b, be] = self.split.Z(0, al, b, be)

    @staticmethod
    def vectors(n, mod, point, bound=7.):
        x, y, c = mod.vectors(point, bound)
        x2, y2 = (x**2).sum(1), (y**2).sum(1)
        key = np.round(np.c_[c, x2 * 1e6, y2 * 1e6]).astype(np.int64)
        _, i, k = np.unique(key, axis=0, return_index=True, return_counts=True)
        n.fill(x2[i], y2[i], c[i], k)

    def cells(self, al, b, order):
        """Labels of the classes of I*/I: (cells sorted by label, triples of right classes)."""
        if (al, b) not in self.memo:
            L, sel, (o, mu, uk) = self.L, self.some if b else self.every, order
            t, tid = np.unique(np.c_[L.cN[sel], self.i1[sel], self.i2[sel]], axis=0,
                               return_inverse=True)
            rows = np.sort(tid.ravel()[o].reshape(len(uk), mu), 1)
            lab, inv = np.unique(rows, axis=0, return_inverse=True)
            s = np.argsort(inv.ravel(), kind="stable")
            assert len(uk) % len(lab) == 0 and (np.bincount(inv.ravel())
                                                == len(uk) // len(lab)).all()
            self.memo[al, b] = t, lab, uk[s]
        return self.memo[al, b]

    def prepare(self, z, tau):
        P, rho = sm.ray(z, tau, 0.)
        P = P + tau
        out = {"z": z, "tau": tau, "P": P, "rho": rho,
               "E": self.excited(z, tau, 0., *sm.plane(z, tau, 0.)), "u": {}, "W": {}}
        out["N"] = np.array([thetas(self.nth, p) for p in P]).transpose(2, 1, 0, 3)  # M, z, class
        return out

    def rights(self, d, al, b, state, order):
        """(M, z, labels) sums S0, S1, S3 over the right-moving classes and N."""
        if (al, b, state) in d["W"]:
            return d["W"][al, b, state]
        L, tau = self.L, d["tau"]
        t, lab, _ = self.cells(al, b, order)
        c1, c2 = self.classes1[t[:, 1]], self.classes2[t[:, 2]]
        if b:
            P, rho1, E1 = self.twisted(d, b / 3)
            other, c = 1, L.planar(c1, L.P1[1], P, sm.qubit(state))
        else:
            rho1, E1 = d["rho"], d["E"]
            other, c = L.planar(c2, L.P2[1], tau)[0], L.planar(c1, L.P1[1], d["P"])
        r0, r1 = (np.conj(other * x).T for x in c)
        N, N2 = (x[:, :, t[:, 0]] for x in d["N"])
        out = [w[:, :, lab].sum(-1) for w in (N * r0, N * r1, N2 * r0)]
        d["W"][al, b, state] = out, rho1, E1
        return d["W"][al, b, state]

    def value(self, d, al, b, be, weight=(1, 1)):
        """(M, z, scalars): as Corr.value for each point of the torus moduli."""
        L, z, tau = self.L, d["z"], d["tau"]
        e = ve.eta(tau)
        sel = self.some if b else self.every
        nu = (b * L.h + be * L.dl + (L.dl if self.odd and b == 2 else 0)
              - (L.dl if self.odd and b == -2 else 0))
        U, V, order = L.left(al, nu, self.q, z, tau, sel)
        cells = self.cells(al, b, order)[2]
        iu, iv = cells // V.shape[2], cells % V.shape[2]
        nl = len(self.cells(al, b, order)[1])
        T = contract(U, V, iu, iv, nl, self.memo, ("cells", al, b))
        S0, S1, S3 = (np.empty((len(self.nth), len(z), len(self.q)), complex) for _ in range(3))
        for state in set(self.state.tolist()) if b else (0,):
            on = self.state == state if b else np.full(len(self.q), True)
            W, rho1, E1 = self.rights(d, al, b, state, order)
            for S, w in zip((S0, S1, S3), W, strict=True):
                S[:, :, on] = np.einsum("zqc,mzc->mzq", T[:, on], w, optimize=True)
        ratio = sm.dth1(1, 0, tau) / sm.th1(z, tau)
        k = np.linspace(0, 1, 40)[1:, None] * z
        g = np.log(k * sm.dth1(1, 0, tau) / sm.th1(k, tau))
        g = sm.branch(np.concatenate([0 * g[:1], g]))[-1]
        left, right = ratio * np.exp(4 * d["rho"]) / z, np.exp(d["rho"] + rho1 + .5 * g) / z
        key, E3, out = (al, b, be), d["E"], 0
        for (el, er, facs), lv in self.Z[key].items():
            assert len(lv.C) == 1
            y = vm.num(lv.lat.basis) @ L.gf @ nu - lv.NU[0] / lv.D
            shift = np.round(y)
            assert abs(y - shift).max() < 1e-7
            x = lv.C[0] * np.exp(-2j * PI * (lv.MU[0] / lv.D @ shift)) * e**el * np.conj(e)**er
            for _, role, _, a, c in facs:
                if role == "B":
                    x = x / np.conj(sm.th(float(a), float(c), 0, tau))
            for sg in set(self.sign3.tolist()):
                f1 = f3 = 1
                for _, role, i, a, c in facs:
                    if role == "F":
                        f1 = f1 * sm.th(float(a), float(c), (0, -.5, 0, sg / 2)[i] * z, tau)
                        f3 = f3 * sm.th(float(a), float(c), (0, .5, 0, -sg / 2)[i] * z, tau)
                t1 = np.conj(f1 * E1[0])[:, None] * S0 + np.conj(f1 * E1[1])[:, None] * S1
                t3 = np.conj(f3 * E3[0])[:, None] * S0 + np.conj(f3 * E3[1])[:, None] * S3
                out = out + x * .5 * (weight[0] * t1 + weight[1] * t3) * (self.sign3 == sg)
        return out * (left * np.conj(right))[:, None] / abs(e)**4 / tau.imag


def parts(tau):
    """The terms of `Corr.full`: (z -> z/w + m + n t, t, factor, values of b with weight)."""
    out = [SimpleNamespace(w=1, t=tau, m=m, n=n, f=1., b=((0, 1), (2, 2)))
           for m, n in itertools.product((0, 1), (0, 1))]
    for k in (0, 1, -1):
        w = tau + k
        out += [SimpleNamespace(w=w, t=-1 / w, m=m, n=n, f=2 / abs(w)**4, b=((2, 1),))
                for m, n in itertools.product((0, 1), (0, 1))]
    return out


def evaluate(x, p, z, batch=8):
    """(M, z, q) of one part."""
    v = sm.reduce(sm.reduce(z / p.w, p.t) + p.m + p.n * p.t, p.t)
    m = int(math.sqrt(36 / (PI * p.t.imag))) + 2
    sm.SUM = np.arange(-m, m + 1)
    out = []
    for i in range(0, len(v), batch):
        d = x.prepare(v[i:i + batch], p.t)
        out.append(sum(f * x.value(d, al, b, be) for b, f in p.b
                       for al, be in ((0, 1), (1, 0), (1, 1))))
    return p.f * np.concatenate(out, 1)


def exponents(x, y2, top=5.5, order=2):
    """p^2 of the null vectors of the lattice (N, plane 1; also plane 2 for
    twist fields of order 6) exchanged at z -> 0, merged if closer
    than 0.12. The ones along n have p^2 = 4 k^2 y_n^2; with an odd power of theta their
    coefficient is a supersymmetric trace and vanishes, so they are left out (`check`)."""
    c = x.child
    s = c.model(at(c, x.w, y2)) and c.space
    m = (s.A + sp.eye(28)) * (s.A**2 - s.A + sp.eye(28))
    m = pf.num(pf.kernel(m * (s.A**2 + s.A + sp.eye(28)) if order == 6 else m))
    gl, gr = pf.num(s.gram_l), pf.num(s.gram_r)
    maj = m @ (gl + gr) @ m.T
    u = pf.num(fa._lll(maj))
    v = np.round(pf.vh.short(u @ maj @ u.T, np.zeros(len(u)), 2 * top) @ u) @ m
    l2, r2 = pf.norms(v, gl), pf.norms(v, gr)
    l2 = np.sort(l2[(np.abs(l2 - r2) < 1e-7) & (l2 > 1e-7)])
    k = np.arange(1, 9)
    l2 = l2[np.abs(l2[:, None] - 4 * k**2 * float(sp.Rational(y2))).min(1) > 1e-6]
    out = [[l2[0]]]
    for p in l2[1:]:
        if p - out[-1][0] < .12:
            out[-1].append(p)
        else:
            out.append([p])
    return np.array([np.mean(p) for p in out])


def points(tau, start=.13, nb=6):
    """Points symmetric under z -> -z and z -> conj z: f(tau, z) + f(tau, -z) is the conjugate of
    the same at -conj(tau), conj(z), so the coefficients of exp(2 pi i k tau_1) are real and the
    unphysical ones (size exp(2 pi tau_2)) cancel in the average over tau_1. With the points of
    sm.points they leave an error larger than G for tau_2 > 1.5."""
    zs, ws = sm.points(tau, start, 6, 4, nb)
    up = np.abs(zs.imag) > .5 + 1e-9
    zs[up] += .13 / nb
    return zs, ws


def integral(x, tau, start=.13, rad=(.06, .08, .105, .13, .16, .2, .24), nc=8, cache=None):
    """tau_2 int d^2z of the two-point function: (M, q), and the pieces."""
    zs, ws = points(tau, start)
    r, ph = np.array(rad), np.exp(2j * PI * (np.arange(nc) + .5) / nc)
    z = sm.reduce(np.r_[zs, (r[:, None] * ph).ravel()], tau)
    even = odd = 0
    for p in parts(tau):
        v = evaluate(x, p, z)
        even, odd = (even, odd + v) if p.m or p.n else (even + v, odd)
    if cache:
        cache.write_bytes(pickle.dumps((tau, zs, ws, r, ph, start, even, odd)))
    return assemble(x, tau, zs, ws, r, ph, start, even, odd)


def assemble(x, tau, zs, ws, r, ph, start, even, odd, powers=3):
    """Outside the disc by quadrature after subtracting the poles with wp (sm.disc); inside with
    the powers of |z|: 0, 2, 4 for the parts without theta, p^2 - 4 for those with it."""
    n, out = len(zs), []
    for M in range(len(x.y2s)):
        a, b = even[M], odd[M]
        ca, cb = (v[n:].reshape(len(r), len(ph), -1) for v in (a, b))

        def harmonic(c, k):
            return np.einsum("rkq,k->rq", c, ph**-k) / len(ph)
        # near 0 the even part is R/|z|^4 + ...
        w4 = r[:, None]**4
        R = np.linalg.lstsq(r[:, None]**np.array([0, 4., 6]), harmonic(ca, 0) * w4,
                            rcond=None)[0][0]
        g = np.linalg.pinv(r[:, None]**np.array([-2., 0, 2]))
        c0 = sm.wp(1e-2 * np.exp(1j * PI * np.arange(8) / 4), tau).mean()
        um = (g @ harmonic(ca, -2))[0] - R * np.conj(c0)
        up = (g @ harmonic(ca, 2))[0] - R * c0

        def singular(z, R=R, um=um, up=up):
            p = sm.wp(z, tau)[..., None]
            return abs(p)**2 * R + p * um + np.conj(p) * up
        pe = np.array([0., 2, 4])
        ke = np.linalg.lstsq(r[:, None]**pe, (ca - singular(r[:, None] * ph)).mean(1),
                             rcond=None)[0]
        po = np.r_[x.powers[M][:powers] - 4, 0., 2.]
        w = r[:, None]**1.5
        ko = np.linalg.lstsq(r[:, None]**po * w, harmonic(cb, 0) * w, rcond=1e-9)[0]

        def inside(p, k):
            return 2 * PI * (start**(p + 2) / (p + 2)) @ k
        out.append(tau.imag * (ws @ (a[:n] + b[:n] - singular(zs)) - R * PI**2 / tau.imag
                               + inside(pe, ke) + inside(po, ko)))
    return np.array(out)


CUT = 4.


def nodes():
    """Quadrature of d^2tau/tau_2^2 on the fundamental domain with tau_2 < CUT, and x -> -x."""
    out = []
    for x, wx in zip(*ve.gauss(4, 0., .5), strict=True):
        for y, wy in zip(*ve.gauss(1, math.sqrt(1 - x * x), 1.), strict=True):
            out.append((x, y, 2 * wx * wy / y**2))
    for u, wu in zip(*ve.gauss(5, 1 / CUT, 1.), strict=True):
        xs = (1 / 12, 3 / 12, 5 / 12) if u > .75 else (1 / 8, 3 / 8)
        out += [(x, 1 / u, wu / len(xs)) for x in xs]
    return out[::-1]
