"""Valley of P2, P3 (and P) with the torus moduli and the condensate of the anomalous U(1) together.

V = V_1(t, alpha; m) + g^2 M_s^4/(48 pi^2)^2 [ 1/2 |sum w q + Tr q|^2 + roots + sum_i E_i(w_i) ],
w = 48 pi^2 |phi|^2/M_s^2. V_1: e6_model_p_energy.Energy. E_i is linear, soft_i(t, alpha) w_i, to
leading order. For the field phi that cancels the Fayet-Iliopoulos term the 5D fields coupled to it
are massive at one end, with parameter mu = M^2 L, M^2 = 2 g^2 |phi|^2 |c|^2, L = pi/(2m), which is
not small: `Bend` sums all orders in mu,
  E = dof int d^4p/(2 pi)^4 [log(1 + mu G_B) - log(1 + mu G_F)],  k^2 = p^2 + M_5^2,
  G_B, G_F = sinh(2Lk)/(k (cosh(2Lk) -+ cos(pi phase))).
`Coupled` keeps the integer charges x of every coupling, so the soft masses are smooth functions of
(t, alpha): M_5 = |x.t|, phase = x.alpha + j.

    python e6_joint_valley.py DIR TAG joint [m ...]     needs DIR/TAG of e6_fi_search.py
    python e6_joint_valley.py DIR TAG scan N [m]        N starts: every valley and its gauge group
"""

import itertools
import json
import math
import pickle
import sys
from collections import defaultdict
from pathlib import Path

import e6_fi_readings as fr
import e6_fi_search as fs
import e6_model_p as mp
import e6_model_p_energy as en
import e6_models_p23 as p23
import e6_parent_first as pf
import e6_valley_p_masses as vm
import e6_valley_p_quartic as vq
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from scipy.optimize import minimize

UNIT = vm.UNIT
TOP = 1.


class Coupled(vm.Soft):
    """vm.Soft whose couplings are (K, x^2 at M_5 = 0, x, j, charge p) instead of numbers."""

    bulk = None

    def table(self, dual, off, twisted, top=TOP):
        m, g, b = self.m, self.m.g, self.bulk
        w1 = self.w1 - (400 + self.w1 @ g @ self.w1) / 2 * self.n
        n1, n2 = -(w1 @ g @ w1), -(self.w2 @ g @ self.w2)
        right = (np.outer(g @ w1, g @ w1) / n1 + np.outer(g @ self.w2, g @ self.w2) / n2
                 - self.pm @ g @ self.pm.T)
        maj = g + 2 * right
        basis = np.array(vh._lll(dual @ maj @ dual.T).tolist(), float) @ dual
        c = np.linalg.lstsq(basis.T, off, rcond=None)[0]
        p = vh.short(basis @ maj @ basis.T, c - np.round(c), 2 + 2 * top**2 + .3) @ basis
        p = p[(abs(p @ g @ self.n) < 1e-6) & (abs(p @ self.pm).max(1) < 1e-6)
              & (abs(np.einsum("ni,ij,nj->n", p, g, p) - 2) < 1e-6)]
        nn = p @ self.x.minus
        k = nn @ pf.num(self.c.basis) @ self.pair                   # pairings with the basis of N
        kx = np.linalg.lstsq(np.vstack([b.lift, b.tw.prim]).T.astype(float), k.T, rcond=None)[0].T
        assert abs(kx @ np.vstack([b.lift, b.tw.prim]) - k).max() < 1e-6
        om = np.zeros(len(p)) if twisted else np.round((2 * p @ g @ m.h) % 1, 3)
        found = {}
        for v, z, y, o in zip(p, kx, nn, om, strict=True):
            j = (z[8] * b.unit + 1 - 1e-7) % 2 - 1 + 1e-7           # n.w1 = 1: phase modulo 2
            q, x = vm.key(v @ g @ m.ib.T), tuple(np.round(z[:8], 6).tolist())
            zero = not any(x)
            key = (q, x, round(abs(j), 5), o) if zero else (q, x, round(j, 5))
            found[key] = q, (x, j, y @ g @ y, zero, o)
        out = defaultdict(list)
        for q, z in found.values():
            out[q].append(z)
        return out

    def couplings(self, e):
        """{scalar: [(K, x^2, x, j, neutral, charge of the exchanged field, partner)]}"""
        s, out, sign, om = self.s, {}, 1 if e else -1, 1 / 3 if e else 2 / 3
        by = {(s.S[i]["a"] == 3, vm.key(s.S[i]["q"])): i for i in self.end[e]}
        for i in self.end[e]:
            q, t3, c = s.S[i]["q"], s.S[i]["a"] == 3, [(1., 0., (0.,) * 8, 0., True, None, i)]
            for k, zs in self.u.items():
                p = np.array(k) / 6
                for x, j, x2, zero, w in zs:
                    hit = by.get((t3, vm.key(q + p)))
                    if w in (0, 1) and hit is not None:
                        c.append((1., x2, x, j, zero, k, hit))
                    hit = by.get((True, vm.key(-q - p)), i)
                    if t3 and abs(w - om) < .01 and hit != i:
                        c.append((1., x2, x, j, zero, k, hit))
            for (o3, _), n in by.items():
                k = vm.key((sign if t3 or o3 else -sign) * (q + s.S[n]["q"]))
                if t3 and o3 or k not in self.t:
                    continue
                f0 = self.zero_class(k)
                if f0 and not t3 and not o3:
                    continue
                c += [(1. if f0 else vm.K13, x2, x, j, zero, k, n) for x, j, x2, zero, _ in
                      self.t[k]]
            out[i] = c
        return out


def frame(c, e):
    """What `Coupled.table` needs to write the momenta in K-coordinates."""
    g, Coupled.bulk = c.par.form, e.b
    nb = sp.Matrix([[sp.Rational(int(round(24 * v)), 24) for v in r] for r in e.b.to_k])
    Coupled.pair = pf.num(g * nb.T)
    # x.lift + j prim, and prim.w1 = (n.w1) prim/(pairings of n)
    kn = pf.num(sp.Matrix([list(map(int, c.null))]) * c.nb)[0] @ Coupled.pair
    e.b.unit = float((e.b.tw.prim @ kn) / (kn @ kn))
    assert np.allclose(e.b.tw.prim, e.b.unit * kn)


def coupled(folder, tag):
    """(child, Energy, Coupled stripped to data) at the rational valley; cached."""
    sub = Path(folder) / p23.TAGS.get(tag, tag)
    c, w = p23.get(folder, tag)
    keep = mp.get, mp.model
    mp.get = lambda _: (c, w)
    e, f = en.Energy(sub), sub / "coupled.pkl"
    if not f.exists():
        m = c.model(w["valley"])
        st = fs.light_states(c, m)
        mp.get, mp.model = (lambda _: (c, {"here": w["valley"]})), (lambda _: st)
        vq.Exchange.short = fs.short
        frame(c, e)
        x = Coupled(sub, "here")
        f.write_bytes(pickle.dumps((x.s, x.trace, x.terms, x.src)))
    mp.get, mp.model = keep
    x = vm.Soft.__new__(vm.Soft)
    x.s, x.trace, x.terms, x.src = pickle.loads(f.read_bytes())
    x.id = [i for t in x.terms for i in t]
    row = [(n, *z[:5]) for n, i in enumerate(x.id) for z in (x.terms[0] | x.terms[1])[i]]
    x.at, x.k, x.x2, x.j = (np.array([r[k] for r in row]) for k in (0, 1, 2, 4))
    x.x, x.at = np.array([r[3] for r in row]), x.at.astype(int)
    q = np.array([x.s.S[i]["q"] for i in x.id]) @ x.s.gi
    src = np.array([x.src[0 if i in x.terms[0] else 1] for i in x.id])
    x.tad = (q * src).sum(1)
    x.plane = w["valley"]
    return c, e, x


W = np.arange(1, 30, 2)


def soft(x, t, al, m, grad=False):
    """Soft masses (without the Fayet-Iliopoulos part) of the scalars x.id at (t, alpha)."""
    y, ph = x.x @ t, x.x @ al + x.j
    mass, b = np.abs(y), np.pi * W / m
    z = np.exp(-np.outer(mass, b))
    c = np.cos(np.pi * np.outer(ph, W))
    pre = m * m / (2 * np.pi**4 * W**3)
    k = x.k * 4.**-(x.x2 + y * y / 2) * 4 * UNIT
    f = (c * z * (1 + np.outer(mass, b))) @ pre
    out = np.bincount(x.at, k * f, len(x.id)) + UNIT * vm.loop(0, 0, m) * x.tad
    if not grad:
        return out
    dy = k * (-math.log(4) * y * f - (c * z) @ (pre * b * b) * y)
    s = np.sin(np.pi * np.outer(ph, W)) * z * (1 + np.outer(mass, b))
    da = -k * (s @ (pre * np.pi * W))
    return out, lambda w: ((w[x.at] * dy) @ x.x, (w[x.at] * da) @ x.x)


class Bend:
    """E(w) of one scalar, all orders in mu, with the 5D fields that couple to it. The scale of the
    vev is g^2 w: E(w)/g^2 at order w is the soft mass, whatever g."""

    def __init__(self, x, i, g2, nodes=140):
        z = (x.terms[0] | x.terms[1])[i]
        by = {}
        self.g = np.array([by.setdefault(("neutral",) if r[5] is None else r[5:], len(by))
                           for r in z])
        self.real = self.g == by[("neutral",)]
        self.k, self.x2, self.j = (np.array([r[n] for r in z], float) for n in (0, 1, 3))
        self.x, self.g2, self.n = np.array([r[2] for r in z]), g2, len(by)
        u, w = np.polynomial.legendre.leggauss(nodes)
        self.s, self.wt = 9 * (u + 1), 9 * w                        # s = p L up to 18
        self.tad = x.tad[x.id.index(i)]

    def green(self, y, ph, m):
        """mu G_B and mu G_F per unit of w (rows of couplings, nodes)."""
        ell = np.pi / 2 / m
        q = np.sqrt((self.s / ell)**2 + y[:, None]**2)
        mu = 2 * self.g2 / UNIT * ell * self.k * 4.**-(self.x2 + y * y / 2) * np.where(
            self.real, 1, .5)
        d, c = np.exp(-2 * ell * q), 2 * np.cos(np.pi * ph)[:, None]
        top = mu[:, None] * (1 - d * d) / q
        return top / (1 + d * d - c * d), top / (1 + d * d + c * d)

    def __call__(self, w, t, al, m, grad=True):
        """E in units g^2 M_s^4/(48 pi^2)^2, dE/dw, dE/dt, dE/dalpha."""
        y, ph = self.x @ t, self.x @ al + self.j
        ell = np.pi / 2 / m
        dof = np.zeros(self.n) + 4
        dof[self.g[self.real]] = 2
        meas = self.wt * self.s**3 / ell**4 / (8 * np.pi**2) * UNIT**2 / self.g2
        g = self.green(y, ph, m)
        tot = np.zeros((2, self.n, len(self.s)))
        for z, h in zip(tot, g, strict=True):
            np.add.at(z, self.g, h)
        lin = UNIT * vm.loop(0, 0, m) * self.tad
        v = dof @ (np.log1p(w * tot[0]) - np.log1p(w * tot[1])) @ meas + lin * w
        if not grad:
            return v
        den = dof[:, None] / (1 + w * tot)
        dw = ((den[0] * tot[0] - den[1] * tot[1]) @ meas).sum() + lin
        out, h = [], 1e-5
        for dy, dp in ((h, 0), (0, h)):
            up, dn = self.green(y + dy, ph + dp, m), self.green(y - dy, ph - dp, m)
            z = [w * den[k][self.g] * (up[k] - dn[k]) / 2 / h for k in (0, 1)]
            out.append(((z[0] - z[1]) @ meas) @ self.x)
        return v, dw, *out

    def shifts(self, x, w, m):
        """Change of the soft masses of the other scalars because the vector of the U(1) of phi,
        massive at the end of phi, no longer runs freely (the Cartan direction only)."""
        i, n = x.phi, len(x.id)
        ell = np.pi / 2 / m
        p, mu = self.s / ell, 2 * self.g2 * w / UNIT * ell
        th, sh, ch = np.tanh(self.s), np.sinh(self.s), np.cosh(self.s)
        free = p * p * (1 / th - th)
        same = p**3 * (1 / (p * th + mu) - 1 / (p / th + mu)) - free
        far = p * p * ((p * ch + mu * sh) / (p * sh + mu * ch) - (p * sh + mu * ch) / (
            p * ch + mu * sh)) - free
        unit = 4 * UNIT * vm.loop(0, 0, m) / (free @ self.wt)
        q = np.array([x.s.S[k]["q"] for k in x.id])
        c = (q @ x.s.gi @ q[i])**2 / (q[i] @ x.s.gi @ q[i])
        side = np.array([(k in x.terms[0]) == (x.id[i] in x.terms[0]) for k in x.id])
        out = c * unit * np.where(side, same @ self.wt, far @ self.wt)
        out[i] = 0
        assert len(out) == n
        return out


class Frozen:
    """Energy.V with the list of 5D states taken once at t (smooth, and faster): alpha' M^2/4 =
    E_j + (x.t)^2/4 with the same x for all the points near t."""

    def __init__(self, e, t, top=.42):
        form = e.b.ci / 2 + np.outer(t, t)
        u = np.round(pf.num(pf.fa._lll(form)))
        x = np.round(vh.short(u @ form @ u.T, np.zeros(8), 4 * top + 3) @ u).astype(int)
        k, y, rows = x @ e.b.lift, x @ t, []
        for j in range(e.net.ne):
            on = np.flatnonzero(e.net.er[j] + y**2 / 4 < top)
            n = e.net.f(k[on], j)
            rows.append((x[on][n != 0], n[n != 0], np.full((n != 0).sum(), e.net.er[j])))
        self.x, self.n, self.er = (np.concatenate(z) for z in zip(*rows, strict=True))
        self.K, self.odd = e.K, e.odd

    def __call__(self, t, al, m):
        """V, its gradient (16) in (t, alpha), t normalised inside, and dV/d ln m."""
        r = 1 / math.sqrt(-t @ self.K @ t)
        a, y = self.x @ al, self.x @ t * r
        mass = 2 * np.sqrt(np.maximum(self.er + y * y / 4, 0))
        v, dm, wa, wt = 0., 0., 0., 0.
        for k in self.odd:
            z = np.pi * k * mass / m
            c, s, ez = np.cos(np.pi * k * a), np.sin(np.pi * k * a), np.exp(-z)
            p, f = m**4 / (2 * np.pi**6 * k**5), (z * z + 3 * z + 3) * ez
            v -= p * (self.n * c * f).sum()
            wa = wa + p * np.pi * k * self.n * s * f
            wt = wt + p * self.n * c * (z + 1) * ez * (np.pi * k / m)**2 * y
            dm -= p * (self.n * c * (4 * f + (z * z + z) * ez * z)).sum()
        gt = wt @ self.x
        return v, np.r_[gt * r + (gt @ t) * r**3 * (self.K @ t), wa @ self.x], dm


class Joint:
    def __init__(self, folder, tag, g2=.5, bent=True):
        self.c, self.e, self.x = coupled(folder, tag)
        self.g2, self.tag = g2, tag
        self.roots = fr.gauge_roots(self.c, self.c.model(self.x.plane))
        w = self.e.b
        g, nb = self.c.par.form, sp.Matrix(
            [[sp.Rational(int(round(24 * v)), 24) for v in r] for r in w.to_k])
        w1, w2 = pf.num(self.x.plane * g * nb.T * (nb * g * nb.T).inv())
        t = w.lift @ w2
        self.t0, self.a0 = t / math.sqrt(-t @ self.e.K @ t), w.lift @ w1
        self.scale, self.con, self.bent, x = self.g2 / UNIT**2, None, bent, self.x
        q = np.array([x.s.S[i]["q"] for i in x.id])
        on = np.flatnonzero(abs(q + x.s.trace / 12).max(1) < 1e-6) if bent else ()
        x.phi = int(on[0]) if len(on) == 1 else None
        self.bend = Bend(x, x.id[x.phi], g2) if x.phi is not None else None

    def potential(self, f, t, al, m, full=False):
        """Energy of the vevs; full: also its derivatives in (t, alpha)."""
        con, n = self.con, self.x.phi
        so = con.soft
        v, g = con.V(f)
        if n is None:
            return (v, g, np.zeros(8), np.zeros(8)) if full else (v, g)
        w = f[n]**2
        e = self.bend(w, t, al, m)
        v, g = v + e[0] - so[n] * w, g.copy()
        g[n] += 2 * f[n] * (e[1] - so[n])
        return (v, g, e[2], e[3]) if full else (v, g)

    def condensate(self, t, al, m, f=None, starts=8, seed=0):
        """Minimum over the scalars (real vevs, all D-terms). With a start f the minimum next to
        it; the masses of the rest tell if it is one."""
        x, so = self.x, soft(self.x, t, al, m)
        if self.con is None:
            x.masses = lambda _: {i: (float(v), 0., 0.) for i, v in zip(x.id, so, strict=True)}
            self.con = fr.Condensate(x, self.roots, m)
        con, rng, best = self.con, np.random.default_rng(seed), None
        con.soft, n = so, x.phi
        for k in range(starts if f is None else 1):
            z = (rng.normal(size=len(x.id)) * rng.choice([.3, 1, 2]) if f is None else
                 f + 1e-2 * rng.normal(size=len(x.id)))
            r = minimize(self.potential, z, args=(t, al, m), jac=True, method="L-BFGS-B",
                         options={"maxiter": 5000, "ftol": 1e-15, "gtol": 1e-9})
            if best is None or r.fun < best.fun - 1e-9:
                best = r
        f = np.where(np.abs(best.x) < 1e-4, 0, best.x)
        mass = con.q @ (con.gi @ (f * f @ con.q + con.t)) + so
        if n is not None and self.bent:
            w = f[n]**2
            mass += self.bend.shifts(x, w, m)
            mass[n] += self.bend(w, t, al, m)[1] - so[n]
        return con, (best.fun, f, 0., mass)

    def grad(self, z, m, on, con):
        """Gradient in (10 free moduli, vevs on), the vevs divided by sqrt(scale)."""
        e, sc = self.e, math.sqrt(self.scale)
        t, n, al = e.split(z[:10])
        r, f = 1 / math.sqrt(-n), np.zeros(len(con.id))
        f[on] = z[10:] / sc
        gt, ga, gf = self.pull(t * r, al, m, f, con)
        gt = gt * r + (gt @ t) * r**3 * (e.K @ t)
        g = self.v1(t, al, m)[1] + self.scale * np.r_[gt, ga]
        return np.r_[e.fr @ g[:8], e.fr @ g[8:], sc * gf[on]]

    def pull(self, t, al, m, f, con):
        """Derivatives of the energy of the vevs in t, alpha and f."""
        con.soft, back = soft(self.x, t, al, m, True)
        w = f * f
        if self.x.phi is not None and self.bent:
            w[self.x.phi] = 0
        gt, ga = back(w)
        _, gf, bt, ba = self.potential(f, t, al, m, True)
        return gt + bt, ga + ba, gf

    def value(self, p, m, f, cond):
        """V with the condensate at its own minimum."""
        t, n, al = self.e.split(p)
        if n > -1e-6:
            return 1.
        t = t / math.sqrt(-n)
        return self.v1(t, al, m)[0] + (self.scale * self.condensate(t, al, m, f)[1][0]
                                       if cond else 0.)

    def minimum(self, m, p=None, f=None, rounds=60, cond=True, log=None):
        """Newton in the moduli that keep the Standard Model group and the vevs, together; the set
        of vevs that are on comes from the condensate at the moduli of each round."""
        e, sc = self.e, math.sqrt(self.scale)
        if p is None:
            p = np.r_[e.fr @ self.t0, e.fr @ (self.a0 - e.a0)]
        h, old = None, None
        for k in range(rounds):
            t, n, al = e.split(p)
            p = p.copy()
            p[:5] /= math.sqrt(-n)
            self.v1 = Frozen(e, t / math.sqrt(-n))
            con, (v, f, _, mass) = self.condensate(t / math.sqrt(-n), al, m, f)
            if not cond:
                f = 0 * f
            on = np.flatnonzero(f)
            z = np.r_[p, sc * f[on]]
            g = self.grad(z, m, on, con)
            axis = np.r_[p[:5], np.zeros(len(z) - 5)]                  # the length of t: nothing
            side = np.linalg.svd(axis[None])[2][1:]
            if h is None or len(on) != old or k % 5 == 0:
                d = 1e-4 * np.eye(len(z))
                h = np.array([(self.grad(z + x, m, on, con) - self.grad(z - x, m, on, con)) / 2e-4
                              for x in d])
                old = len(on)
            ev, vec = np.linalg.eigh(side @ (h + h.T) @ side.T / 2)
            step = -side.T @ (vec @ (vec.T @ (side @ g) / np.maximum(abs(ev), 1e-6)))
            size = abs(step[:10]).max()
            step *= min(1, .1 / size)
            v0 = self.value(p, m, f, cond)
            for _ in range(8):
                new = self.value(p + step[:10], m, f, cond)
                if new < v0 + 1e-13:
                    break
                step /= 3
                h = None
            p = p + step[:10]
            if log:
                log(k, v0, v, size)
            if size < 1e-6:
                break
        t, n, al = e.split(p)
        p[:5] /= math.sqrt(-n)
        t = t / math.sqrt(-n)
        self.v1 = Frozen(e, t)
        con, (v, f, _, mass) = self.condensate(t, al, m, f if cond else None)
        return p, t, al, con, v, f, mass, size

    def hessian(self, t, al, m, con, f, h=1e-4):
        """Eigenvalues over 15 moduli, the length of t and the vevs that are on (in units w = f^2,
        canonical up to positive factors: only the signs are meaningful)."""
        e, on = self.e, np.flatnonzero(f)
        b = np.block([[e.frame(t), np.zeros((16, len(on)))],
                      [np.zeros((len(on), 16)), np.eye(len(on))]])
        z, sc = np.r_[t, al, f[on]], math.sqrt(self.scale)

        def grad(z):
            t, al, f = z[:8], z[8:16], np.zeros(len(con.id))
            f[on] = z[16:]
            r = 1 / math.sqrt(-t @ e.K @ t)
            gt, ga, gf = self.pull(t * r, al, m, f, con)
            gt = gt * r + (gt @ t) * r**3 * (e.K @ t)
            return np.r_[self.v1(t, al, m)[1] + self.scale * np.r_[gt, ga],
                         self.scale * gf[on]]
        d = np.r_[np.ones(16), np.full(len(on), 1 / sc)]
        rows = [(grad(z + h * (b[:, k] * d)) - grad(z - h * (b[:, k] * d))) @ b * d / 2 / h
                for k in range(len(z))]
        q = np.array(rows)
        keep = np.r_[0:16]
        return (np.linalg.eigvalsh((q + q.T) / 2),
                np.linalg.eigvalsh((q + q.T)[np.ix_(keep, keep)] / 2))


def group(c, w):
    """Simple factors of the gauge group (number of roots) and ranks at the plane w."""
    return sorted(len(z) for z in fr.factors(fr.gauge_roots(c, c.model(w)), c.gi))


def joint(folder, tag, *ms):
    j = Joint(folder, tag)
    x = j.x
    so = soft(x, j.t0, j.a0, .3162)
    old = fr.load(folder, p23.TAGS.get(tag, tag))[2].masses(.3162)
    print(tag, "largest difference with the soft masses of e6_valley_p_masses",
          max(abs(sum(old[i][:2]) - v) for i, v in zip(x.id, so, strict=True)), flush=True)
    p, f, out = None, None, []
    for m in map(float, ms or (.3162, .35, .37, .39, .3, .25, .2, .15, .1, .07, .05)):
        if m == .3:
            p, f = p0.copy(), f0
        v0 = j.minimum(m, p, f, cond=False)
        p, t, al, con, v, f, mass, step = j.minimum(m, p, f)
        if len(out) == 0:
            p0, f0 = p.copy(), f
        on = np.flatnonzero(f)
        v1, g1, dm = j.v1(t, al, m)
        z = j.e.V(t, al, m * m / 2, .42)
        check = abs(z[0] - v1), abs(z[2] + (z[2] @ t) * (j.e.K @ t) - g1[:8]).max()
        assert max(check) < 1e-9, check
        full, mod = j.hessian(t, al, m, con, f)
        dist = np.arccosh(max(1., -(t @ j.e.K @ v0[1])))
        phi = on[np.argmax(f[on]**2)]
        i = con.id[phi]
        b = Bend(x, i)
        w = f[phi]**2
        lin, bent = b.energy(1e-6 * w, t, al, m, j.g2) * 1e6, b.energy(w, t, al, m, j.g2)
        light = sorted({round(float(z), 3) for z in 2 * np.sqrt(np.maximum(
            j.e.tower(t, .2)[0], 0))})[:4]
        off = mass[f == 0]
        row = {"m": m, "V_1": v1, "V_cond/unit": v, "V_cond": v * j.scale, "dV_1/dln m": dm,
               "vevs": [[*map(int, con.end[k]), round(float(con.q[k] @ con.gi @ con.t), 2),
                         round(float(f[k]**2), 3), round(float(con.soft[k]), 3)] for k in on],
               "lowest mass^2 of the rest": round(float(off.min()), 3),
               "moduli moved": [round(float(dist), 4), round(float(abs(al - v0[2]).max()), 4)],
               "lowest Hessian": (1e4 * full[:4]).round(3).tolist(), "negative":
               int((full < -1e-9).sum()), "light": light, "step": float(step),
               "soft energy linear, all orders": [round(float(lin), 3), round(float(bent), 3)],
               "p": p.tolist()}
        out.append(row)
        print(json.dumps({k: z for k, z in row.items() if k != "p"}), flush=True)
    sub = Path(folder) / p23.TAGS.get(tag, tag)
    (sub / "joint.json").write_text(json.dumps(out))


def scan(folder, tag, count, m=.3162, seed=2):
    c, w = p23.get(folder, tag)
    keep, mp.get = mp.get, lambda _: (c, w)
    e = en.Energy(Path(folder) / p23.TAGS.get(tag, tag))
    mp.get = keep
    y2, seen = m * m / 2, {}
    todo = [z for z in fs.starts_at(e, y2, 6 * int(count), seed) if z[1] > .4]
    rng = np.random.default_rng(seed)
    todo = [todo[k] for k in rng.permutation(len(todo))[:int(count)]]
    for _, h, p in todo:
        p, done = fs.lowest(e, p, y2, 60)
        t, n, al = e.split(p)
        t = t / math.sqrt(-n)
        v = e.V(t, al, y2, .3, False)
        if not done:
            print("  runaway or stopped", f"{v:.4e}", flush=True)
            continue
        k = round(1e6 * v)
        if k in seen:
            continue
        hs, grad = e.hessian(t, al, y2), abs(e.full(t, al, y2)).max()
        q = fs.plane(c, e, t, al, sp.Rational(1, 20))[0]
        seen[k] = p, hs
        print(f"  V {v:.4e} gradient {grad:.0e} Hessian/1e-4", (1e4 * hs[:4]).round(2).tolist(),
              "simple factors (roots)", group(c, q), "neutral light",
              e.report(t, al, y2).split("n ")[1], flush=True)
    return seen


def main():
    folder, tag, what, *rest = sys.argv[1:]
    {"joint": joint, "scan": scan}[what](folder, tag, *(float(z) for z in rest))


if __name__ == "__main__":
    assert len(list(itertools.islice(sys.argv, 4))) == 4, __doc__
    main()
