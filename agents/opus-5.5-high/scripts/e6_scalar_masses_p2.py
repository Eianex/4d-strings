"""Models P2, P3 (children of e6_parent_first.py): exact one-loop masses of the scalars of the
sectors theta^3 and theta^3 h at several gravitino masses, against the leading formula in m_3/2.

Same two-point function as e6_scalar_masses_2532.py, with four changes:
- `Exact` contracts the frozen sublattices first (one vector over the classes of I*/I for each z),
  so any number of points of the torus moduli costs the same;
- the lift of theta^2 has the sign e(p.delta) here (`odd`);
- the points are symmetric under reflections (`points`), which cancels the unphysical levels;
- near the supersymmetric boundary the vectors 2kn of the light circle are null and short,
  p^2 = 4 k^2 y_n^2. At z -> 0 they are exchanged with coefficient proportional to p^2, but their
  integral is finite when y_n -> 0: it is the Fayet-Iliopoulos term of the other end (`assemble`);
- the tail, tau_2 > 2.36, uses the leading formula with the range of `report` as its error.

Result: data/e6_scalar_masses_p2.json, report reports/exact-masses-p2.md.
Commands (DIR/TAG of e6_fi_search.py; CACHE a folder; the first three write there):
    model DIR TAG CACHE      the lattice data at the four gravitino masses (5 min)
    tadpole DIR TAG CACHE    the one-point functions D (30 min to 1 h)
    build DIR TAG CACHE      one file per tau node, 5 to 15 min each
    tower DIR TAG CACHE      the Fayet-Iliopoulos term of the other end at small |z| (5 min)
    report DIR TAG CACHE     masses against the leading formula, 5D scalars; writes the data (3 min)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_scalar_masses_p2.py ...
"""

import itertools
import json
import math
import pickle
import sys
from pathlib import Path
from types import SimpleNamespace

import e6_fi_2532 as fi
import e6_fi_readings as fr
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
OUT = Path(__file__).resolve().parents[1] / "data" / "e6_scalar_masses_p2.json"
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


RAD = (.008, .02, .04, .06, .08, .105, .13, .16, .2, .24)


def integral(x, tau, start=.13, rad=RAD, nc=8, cache=None):
    """tau_2 int d^2z of the two-point function: (M, q). The parts with an odd power of theta are
    kept apart by the 2-torsion point 1/2, tau/2, (1 + tau)/2 (theta_2, theta_4, theta_3)."""
    zs, ws = points(tau, start)
    r, ph = np.array(rad), np.exp(2j * PI * (np.arange(nc) + .5) / nc)
    z = sm.reduce(np.r_[zs, (r[:, None] * ph).ravel()], tau)
    out = [0, 0, 0, 0]
    for p in parts(tau):
        # shift of z in units of 1 and tau, modulo 2
        j = (p.m, p.n) if p.w == 1 else ((p.m * round((p.w - tau).real) - p.n) % 2, p.m)
        out[j[0] + 2 * j[1]] += evaluate(x, p, z)
    data = tau, zs, ws, r, ph, start, out[0], np.array(out[1:])
    if cache:
        cache.write_bytes(pickle.dumps(data))
    return assemble(x, *data)[0]            # without `other`: only to follow the run


def tower(kr, y2, n=80):
    """sum_k (-1)^k (kr)^(4 k^2 y2), k >= 1, and r d/dr of it."""
    k = np.arange(1, n)
    e = 4 * k**2 * float(sp.Rational(y2))
    a = (-1.)**k * np.asarray(kr)[..., None]**e
    return a.sum(-1), (a * e).sum(-1)


def assemble(x, tau, zs, ws, r, ph, start, even, odd, other=None, powers=8, rmax=.14, ridge=1e-5):
    """Outside the disc by quadrature after subtracting the poles with wp (sm.disc); inside with
    the powers of |z|. Even part: 0, 2, 4. Odd parts: p^2 - 4 of the massive null vectors and
    0, 2, 4, and the tower of the light circle
        sum_j C_j sum_k (-1)^k e_k (mu_j r)^(e_k) / r^2, e_k = 4 k^2 y_n^2, mu_j = pi |theta_j|^2/8,
    with C_j the same for all y_n. It carries the Fayet-Iliopoulos term of the other end, `other`
    = the m^2 it gives, +-q.T_other: sum_j C_j = -3 other/(2 FACTOR pi^2 tau_2), because the sum
    over k tends to -1/2. `fit_tower` checks this sum with
    small |z|; here it is imposed, because the three terms are almost degenerate.
    Returns the integral (M, q), its tower part and the largest misfit of r^2 f."""
    n, ny, big = len(zs), len(x.y2s), r > .05
    other = np.zeros(even.shape[-1]) if other is None else other
    mu = [PI * abs(sm.th(a, b, 0, tau))**2 / 8 for a, b in ((.5, 0), (0, .5), (0, 0))]
    on, k = r < rmax, powers + 3
    nr, K = on.sum(), -3 * other / (2 * sm.FACTOR * PI**2 * tau.imag)
    mean = odd.sum(0)[:, n:].reshape(ny, len(r), len(ph), -1).mean(2) * (r**2)[None, :, None]
    mean = mean[:, on].reshape(ny * nr, -1)
    T = np.array([np.concatenate([tower(m * r[on], y)[1] for y in x.y2s]) for m in mu])
    A = np.zeros((ny * nr, 2 + ny * k))
    A[:, 0], A[:, 1] = T[0] - T[2], T[1] - T[2]
    ex = [np.r_[x.powers[M][:powers] - 2, 2., 4., 6.] for M in range(ny)]
    for M in range(ny):
        A[M * nr:(M + 1) * nr, 2 + M * k:2 + (M + 1) * k] = r[on][:, None]**ex[M]
    rhs = mean - T.mean(0)[:, None] * K
    sc = abs(A).max(0)
    c = np.linalg.lstsq(A / sc, rhs, rcond=ridge)[0] / sc[:, None]
    err = abs(A @ c - rhs).max()
    C = K / 3 + np.array([c[0], c[1], -c[0] - c[1]])
    light = np.array([2 * PI * sum(tower(m * start, y)[0] * z for m, z in zip(mu, C, strict=True))
                      for y in x.y2s])
    inside = np.array([2 * PI * (start**ex[M] / ex[M]) @ c[2 + M * k:2 + (M + 1) * k]
                       for M in range(ny)])
    out = []
    for M in range(ny):
        a, b = even[M], odd[:, M].sum(0)
        ca = a[n:].reshape(len(r), len(ph), -1)

        def harmonic(k, ca=ca):
            return np.einsum("rkq,k->rq", ca, ph**-k) / len(ph)
        # near 0 the even part is R/|z|^4 + ...
        w4 = r[:, None]**4
        R = np.linalg.lstsq(r[:, None]**np.array([0, 4., 6]), harmonic(0) * w4, rcond=None)[0][0]
        w2 = r[:, None]**2
        g = np.linalg.pinv(w2 * r[:, None]**np.array([-2., 0, 2]))
        c0 = sm.wp(1e-2 * np.exp(1j * PI * np.arange(8) / 4), tau).mean()
        um = (g @ (harmonic(-2) * w2))[0] - R * np.conj(c0)
        up = (g @ (harmonic(2) * w2))[0] - R * c0

        def singular(z, R=R, um=um, up=up):
            p = sm.wp(z, tau)[..., None]
            return abs(p)**2 * R + p * um + np.conj(p) * up
        pe = np.array([0., 2, 4])
        ke = np.linalg.lstsq(r[big, None]**pe, (ca - singular(r[:, None] * ph)).mean(1)[big],
                             rcond=None)[0]
        out.append(ws @ (a[:n] + b[:n] - singular(zs)) - R * PI**2 / tau.imag
                   + 2 * PI * (start**(pe + 2) / (pe + 2)) @ ke)
    y = tau.imag
    return y * (np.array(out) + inside + light), y * light, err


def fit_tower(x, tau, r, nc=8):
    """Sum of C_j over q.T_other measured at small |z| at the smallest y_n, with one effective mu,
    for the scalars `x.other`; the expected value is -3/(2 FACTOR pi^2 tau_2)."""
    ph = np.exp(2j * PI * (np.arange(nc) + .5) / nc)
    z = (r[:, None] * ph).ravel()
    f = sum(evaluate(x, p, z)[0] for p in parts(tau) if p.m or p.n)
    f = f.reshape(len(r), nc, -1).mean(1).real * r[:, None]**2
    ext, out = r[:, None]**np.r_[x.powers[0][[0, 2]] - 2, 2., 4.], []
    for j in np.flatnonzero(abs(x.other) > 1e-6):
        fits = []
        for m in np.arange(.1, 1.6, .02):
            A = np.c_[tower(m * r, x.y2s[0])[1], ext]
            c = np.linalg.lstsq(A, f[:, j], rcond=None)[0]
            fits.append((abs(A @ c - f[:, j]).max(), c[0] / x.other[j]))
        out.append((x.ids[j], round(min(fits)[1], 1)))
    return out, -3 / (2 * sm.FACTOR * PI**2 * tau.imag)


# ------------------------------------------------------------------ one-point functions

class _Lazy(dict):
    """Frames of the lattices without moduli only: the others have no rational frame here."""

    def __missing__(self, k):
        self[k] = ve.Frame(self.lat[k])
        return self[k]


class _Vacuum(ve.Vacuum):
    def __init__(self, split):
        keep, ve.Frame = ve.Frame, lambda lat: None
        try:
            super().__init__(split)
        finally:
            ve.Frame = keep
        self.frame_of = _Lazy()
        self.frame_of.lat = {id(z): z for z in split.orb.lats.values()}


class _Insertion(fi.Insertion):
    def constant(self, tau, susy=False):
        """Without the orbit of (0, 0, 2, 0): N = 2 supersymmetric, two fermion zero modes."""
        out, skip = 0, set(self.mod.moving)
        for p, (rep, word) in self.vac.table.items():
            if p not in skip and rep != (0, 0, 2, 0):
                out = out + self.blind(rep, ve.act(word, tau))
        return out / 12


def tadpoles(folder, tag):
    """{y_n^2: (3, 14) matrix D}: (3/pi) int <J_A psi_i psibar_i>, planes 1, 2, 3, basis of I."""
    c, w = child(folder, tag)
    c.model(w)
    ins, out = _Insertion(_Vacuum(ns.Split(*pf.engine(c)))), {}
    tad = fi.Tadpole(ins, 5, 8)
    for y in Y2:
        c.model(at(c, w, y))
        out[y] = tad(Glue.point(ins.mod, c.space))[0]
    return out


def local(s):
    """(T_0, T_1): local traces of the ends and the massless chiral 5D scalars, as in
    e6_bulk_scalars.py; s = e6_valley_p_masses.Soft."""
    x = s.s
    chi = [b for b in x.S if b["a"] % 2 == 0 and abs(b["L"][22]) < 1e-9
           and b["L"][20:].sum() < 0]
    z = sum(b["q"] * b["n"] for b in chi)
    f = sum(b["q"] * b["n"] for b in x.F if b["a"] % 2 == 0)
    e = [sum(x.S[i]["q"] * x.S[i]["n"] for i in s.terms[k]) for k in (0, 1)]
    return e[0] + (z + f) / 2, e[1] + (f - z) / 2, chi


# ------------------------------------------------------------------ fundamental domain

CUT = 4.


def nodes():
    """Quadrature of d^2tau/tau_2^2 on the fundamental domain with tau_2 < CUT, and x -> -x. The
    nodes at tau_2 = 3.5 are lost to rounding (cancellation of 1e10): `report` leaves them out."""
    out = []
    for x, wx in zip(*ve.gauss(4, 0., .5), strict=True):
        for y, wy in zip(*ve.gauss(1, math.sqrt(1 - x * x), 1.), strict=True):
            out.append((x, y, 2 * wx * wy / y**2))
    for u, wu in zip(*ve.gauss(5, 1 / CUT, 1.), strict=True):
        xs = (1 / 12, 3 / 12, 5 / 12) if u > .75 else (1 / 8, 3 / 8)
        out += [(x, 1 / u, wu / len(xs)) for x in xs]
    return out[::-1]


class Leading:
    """The leading formula, scalar by scalar, for a scalar or its conjugate."""

    def __init__(self, folder, tag, ids):
        _, _, self.s = fr.load(folder, tag)
        S, gi, terms = self.s.s.S, self.s.s.gi, self.s.terms
        self.T0, self.T1, self.chirals = local(self.s)
        self.at = []
        for i in ids:
            self.at.append(i if i in terms[0] or i in terms[1] else next(
                k for e in (0, 1) for k in terms[e] if S[k]["a"] == 3
                and S[k]["al"] == S[i]["al"] and np.allclose(S[k]["q"], -S[i]["q"])))
        self.c = [np.array(terms[k in terms[1]][k]) for k in self.at]
        q = np.array([S[k]["q"] for k in self.at]) @ gi
        near = np.array([k in terms[0] for k in self.at])
        self.own = np.where(near, q @ self.T0, q @ self.T1)
        self.other = np.where(near, q @ self.T1, q @ self.T0)

    def masses(self, m):
        """(q, 3): gauge and Yukawa part, D-term tadpole, Fayet-Iliopoulos."""
        x = self.s.masses(m)
        return np.array([x[k] for k in self.at])

    @staticmethod
    def kernel(m, t, shift=0., phase=0.):
        """u int d tau_2/tau_2^2 kernel = u I(0, phase) of e6_valley_p_masses."""
        w = np.arange(1, 30, 2)
        x = np.cos(PI * w * np.asarray(phase)[..., None]) * np.exp(-PI * w**2 / (4 * m**2
                                                                                 * (t + shift)))
        return 48 * PI**2 * x.sum(-1) * (t + shift)**-.5 / (8 * PI**3 * m)

    def loops(self, m, t, shift=0.):
        """The gauge and Yukawa part at fixed tau_2: massless and massive 5D fields. `shift` =
        ln 4/pi is the form factor 16^(-h) of the twist fields for the momentum on the circle."""
        return np.array([4 * (c[:, 0] * self.kernel(m, t, shift, c[:, 2])
                              * np.exp(-PI * c[:, 1]**2 * t)).sum() for c in self.c])


# (name, shift, free amplitude of the leading loops)
TAILS = (("shift ln4/pi", math.log(4) / PI, False), ("no shift", 0., False),
         ("shift .2", .2, False), ("shift ln4/pi, free amplitude", math.log(4) / PI, True),
         ("no shift, free amplitude", 0., True))


def total(lead, m, own_pole, ys, av, tails=TAILS):
    """(tails, q): m^2 from tau_2 > 1 without the constant of the other end. av (tau_2, q) are the
    averages over tau_1 in units of m^2. Model: leading loops + what is left of the leading D-term
    tadpole after the exact one-point function + the scalar that turns tachyonic at y_n^2 = 1/16,
    exp(-2 pi tau_2 (1/(16 y_n^2) - 1)); the misfit is integrated with a polynomial in 1/tau_2."""
    y2, u, (v, w) = m * m / 2, 1 / ys, ve.gauss(60, 0., 1.)
    rest = lead.masses(m)[:, 1] - own_pole
    unit = sum(b * Leading.kernel(m, 1 / a) for a, b in zip(v, w, strict=True))

    def heavy(t):
        return np.exp(-2 * PI * t * (1 / (16 * y2) - 1))
    base = av - np.array([rest * Leading.kernel(m, t) / unit for t in ys])
    out = []
    for _, shift, free in tails:
        L = np.array([lead.loops(m, t, shift) for t in ys])
        hi = np.array([lead.loops(m, 1 / a, shift) for a in v])
        H, val = heavy(ys), []
        for q in range(av.shape[1]):
            if free:
                a, lam = np.linalg.lstsq(np.c_[H, L[:, q]], base[:, q], rcond=None)[0]
            else:
                a, lam = H @ (base[:, q] - L[:, q]) / (H @ H), 1.
            r = base[:, q] - a * H - lam * L[:, q]
            P = np.polyfit(np.r_[u, 0], np.r_[r, 0], len(u))
            val.append(w @ (lam * hi[:, q] + a * heavy(1 / v) + np.polyval(P, v)) + rest[q])
        out.append(val)
    return np.array(out)


def report(folder, tag, cache):
    x = pickle.loads((cache / "model.pkl").read_bytes())
    D = pickle.loads((cache / "tadpole.pkl").read_bytes())
    lead, S = Leading(folder, tag, x.ids), x.states.S
    Gi, F = np.linalg.inv(x.L.Ib @ x.L.gf @ x.L.Ib.T), 2 * sm.FACTOR
    H = np.array([S[i]["L"][20:] / 36 for i in x.ids])
    flat = 3 * lead.other / (F * PI)                       # G of the other end, constant in tau
    low, rows, save = 0, {}, []
    for a, b, w in nodes():
        if b > 3:
            continue
        data = pickle.loads((cache / "nodes" / f"{a:.6f}_{b:.6f}.pkl").read_bytes())
        g = assemble(x, *data, other=lead.other)[0].real - flat
        save.append([round(a, 6), round(b, 6), w, g.round(1).tolist()])
        if b > 1.01:
            rows.setdefault(b, []).append(g)
        else:
            low = low + w * F * g
    ys = np.array(sorted(rows))
    av = F * np.array([np.mean(rows[y], 0) for y in ys])
    out = {"ids": x.ids, "names": [fs.name(S[k]) for k in lead.at], "y2": list(x.y2s),
           "tails": [z[0] for z in TAILS], "nodes (x, y, weight, G - FI)": save, "masses": {}}
    for M, y in enumerate(x.y2s):
        m = math.sqrt(2 * float(sp.Rational(y)))
        pole = np.einsum("qp,pA,AB,qB->q", H, D[y], Gi, x.q)
        full = pole + lead.other + low[M] + total(lead, m, pole - lead.own, ys, av[:, M])
        L = lead.masses(m)
        out["masses"][y] = {"leading": L.round(3).tolist(), "pole": pole.round(3).tolist(),
                            "exact, by tail": full.round(2).tolist()}
        print(f"m_3/2 = {m:.4f}   leading (loops, D-tadpole, FI); exact: tails with the leading "
              "amplitude; range over the five tails")
        for q, i in enumerate(x.ids):
            print(f"  {i} {out['names'][q]:14s} {L[q].sum():7.2f} ({L[q, 0]:5.2f} {L[q, 1]:5.2f} "
                  f"{L[q, 2]:4.0f})  {full[:3, q].mean():7.2f}  [{full[:, q].min():.2f}, "
                  f"{full[:, q].max():.2f}]")
    gi, back = lead.s.s.gi, pickle.loads((cache / "back.pkl").read_bytes())
    out["bulk"] = {}
    for y in x.y2s:
        seen = {}
        for b in lead.chirals:
            v = float(b["L"][20:] / 36 @ D[y] @ Gi @ (b["q"] @ back.T))
            t = float(b["q"] @ gi @ (lead.T0 - lead.T1)), float(b["q"] @ gi @ (lead.T0 + lead.T1))
            key = fs.name(b), *(round(z, 2) + 0. for z in t)
            seen.setdefault(key, []).append(round(v, 2) + 0.)
        out["bulk"][y] = [[*k, min(v), max(v), len(v)] for k, v in sorted(seen.items())]
        print("5D scalars, y_n^2 =", y, "[name, q.(T_0-T_1), q.(T_0+T_1), string (min, "
              "max), number]")
        for z in out["bulk"][y]:
            print("   ", z)
    OUT.write_text(json.dumps(out) + "\n")


def main():
    what, folder, tag, cache = sys.argv[1:]
    cache = Path(cache)
    if what == "model":
        x = Exact(folder, tag)
        z = np.array([.3 + .2j])
        for (al, be), b in itertools.product(((0, 1), (1, 0)), (0, 2)):
            x.value(x.prepare(z, 1.21j), al, b, be)                # fills the memory
        x.split = None
        (cache / "model.pkl").write_bytes(pickle.dumps(x, protocol=4))
        (cache / "back.pkl").write_bytes(pickle.dumps(x.back))
    elif what == "tadpole":
        (cache / "tadpole.pkl").write_bytes(pickle.dumps(tadpoles(folder, tag)))
    elif what == "report":
        report(folder, tag, cache)
    else:
        x = pickle.loads((cache / "model.pkl").read_bytes())
        if what == "tower":
            x.other = Leading(folder, tag, x.ids).other
            print(fit_tower(x, .25 + 1.2j, np.geomspace(1.5e-3, .3, 10)))
            return
        (cache / "nodes").mkdir(exist_ok=True)
        for a, b, _ in nodes():
            f = cache / "nodes" / f"{a:.6f}_{b:.6f}.pkl"
            if not f.exists() and b < 3:
                integral(x, complex(a, b), cache=f)
                print(a, b, flush=True)


if __name__ == "__main__":
    assert len(sys.argv) == 5, __doc__
    main()
