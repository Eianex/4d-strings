"""Exact torus two-point functions of massless scalars of the Z6-I models without supersymmetry.

The right movers are free fields with shifts (e6_z6i_right), so they only give theta functions; the
left movers have a Z2 twist of 8 directions, with the period Pi(z) of e6_scalar_masses_theta.Frame.
For a scalar of a sector with an odd power of theta, the function with no twist around the torus is
    B(z) = tau_2^-1 |eta|^-4 eta^-22 conj(eta^-10) (theta1'/theta1)^2 A^-4 conj((theta1'/theta1)^2)
           sum_c Theta_L,c(z) conj(Theta_R,c(z)),        c = class of E6*/E6,
    Theta_L,c = sum over p in L_c + al delta of e(be p.delta + p.q z) exp(i pi tau p_I^2)
                exp(i pi Pi p_perp^2),
    Theta_R,c = sum_w |c_w|^2 sum_P e(P.w z + tau P^2/2) x (fermions with H-momentum r'),
and the other pairs (theta^a, theta^b) are B(z + a + b tau).
Conventions: p' in E6* + a v', r = N + a v, theta = e(b (h.p - v.N - v'.P)); the label r of the
engine is minus this one.
`Left`  the 22-dim. lattice as planes: 7 in I, 4 reversed.   `Right` as three A2 planes.
m^2 = pole + smooth, in units g_a^2 M_s^2/(48 pi^2), g_a^2 = g^2/2:
    smooth = -(3/(4 pi^4)) int_F d^2tau/tau_2^2 Re G,   G = tau_2 int d^2z (1/12) sum over pairs.
"""

import math
import pickle
from pathlib import Path

import e6_next_class as nc
import e6_scalar_masses_theta as st
import e6_vacuum_energy as ve
import e6_z6i_models as mo
import e6_z6i_right as rr
import e6_z6i_scan as sc
import e6_z6i_su4 as su
import numpy as np
import sympy as sp

from strings4d import niemeier_e6 as ne

PI = math.pi
TMP = Path("/tmp/z6i-su4")
G24 = sc.G24


def num(m):
    return np.array(m.tolist(), float)


def e(x):
    return np.exp(2j * PI * np.asarray(x))


class Planes:
    """Classes of a lattice coset modulo orthogonal planes: theta functions with a source."""

    def __init__(self, bases, gram, metric):
        """bases: rows (vectors) of each plane; metric: ambient form."""
        self.b, self.metric = bases, metric
        self.g = [b @ metric @ b.T for b in bases]
        self.co = [metric @ b.T @ np.linalg.inv(g) for b, g in zip(bases, self.g, strict=True)]

    def classes(self, reps):
        """[(points mod 1, index of each rep)] per plane."""
        out = []
        for co in self.co:
            x = reps @ co
            x = np.round((x - np.floor(x + 1e-8)) * 20736) / 20736
            x[x > 1 - 1e-6] = 0
            u, i = np.unique(x, axis=0, return_inverse=True)
            out.append((u, i.ravel()))
        return out

    def sums(self, cl, src, z, tau, nu=None):
        """Per plane: array (z, src, classes) of sum_x exp(i pi tau x^2 + 2 pi i x.src z + 2 pi i
        x.nu); src = rows of ambient vectors, centred for any Im z."""
        z = np.asarray(z)
        a, out = z.imag / tau.imag, []
        for (u, _), b, g, co in zip(cl, self.b, self.g, self.co, strict=True):
            s = src @ co
            _, on, back = np.unique(np.round(s, 7), axis=0, return_index=True, return_inverse=True)
            s = s[on]
            # |x_i - centre| up to the ellipse of weight exp(-34)
            m = np.ceil(np.sqrt(34 / (PI * tau.imag) * np.diag(np.linalg.inv(g))) + .5).astype(int)
            n1, n2 = (np.arange(-k, k + 1) for k in m)
            cen = -a[:, None, None, None] * s[None, :, None] - u[None, None]       # z, src, class
            c = np.round(cen) + u
            lin = 2j * PI * z[:, None, None, None] * (s @ g)[None, :, None]
            if nu is not None:
                lin = lin + 2j * PI * (b @ self.metric @ nu)
            t = 1j * PI * tau
            c1, c2, l1, l2 = c[..., :1], c[..., 1:], lin[..., :1], lin[..., 1:]
            x1, x2 = c1 + n1, c2 + n2
            e1 = np.exp(t * g[0, 0] * x1 * x1 + l1 * x1 + 2 * t * g[0, 1] * c2 * x1)
            e2 = np.exp(t * g[1, 1] * x2 * x2 + l2 * x2 + 2 * t * g[0, 1] * c1 * n2)
            cross = np.exp(2 * t * g[0, 1] * np.outer(n1, n2))
            out.append(((e1 @ cross) * e2).sum(-1)[:, back.ravel()])
        return out


class Setup:
    """Lattice data of a stored model (e6_z6i_su4.py build ROW)."""

    def __init__(self, row):
        with open(TMP / f"spec{row}.pkl", "rb") as f:
            self.d = d = pickle.load(f)
        m = nc.model(d["row"]["case"])
        even, k = su.even_shift(d["row"])
        cf = mo.Quotient(m, even, k).coords if k > 1 else m.coords
        self.h, self.delta = (np.array(d["row"][k]) / 216 for k in ("216 h", "216 delta"))
        self.s = 1 - 2 * d["row"]["eps"]
        self.sigma = num(m.action(1))[:24, :24]
        x = num(cf)
        # class of the right part
        om = np.array([float(t) for t in ne.OMEGA1])

        def cls(p):
            return next(c for c in range(3) if np.abs((y := p - c * om) - np.round(y)).max() < 1e-6)
        c = np.array([cls(p) for p in x[:, 24:]])
        assert (c > 0).any()
        self.glue = x[np.flatnonzero(c)[0], :24] * 1.
        self.first = int(c[np.flatnonzero(c)[0]])                                 # class of `glue`
        right = sp.Matrix(cf[:, 24:])
        self.L = num(ve.kernel(right) * cf)[:, :24]
        s = sp.Matrix(cf[:, :24]) * (sp.Matrix(m.action(1))[:24, :24] + sp.eye(24))
        perp = num(ve.kernel(sp.Matrix.hstack(right, s)) * cf)[:, :24]
        inv = d["base"]

        def planes(b):
            g = sp.Matrix(np.round(b @ G24 @ b.T).astype(int).tolist())
            return [num(p) @ b for p in ve.planes(g)]
        self.par, self.perp = planes(inv), planes(perp)
        # representatives of L / (sum of the planes), then the three classes
        low = np.vstack(self.par + self.perp)
        gi = np.linalg.inv(self.L @ G24 @ self.L.T)
        co = np.round(low @ G24 @ self.L.T @ gi).astype(int)
        assert np.abs(co @ self.L - low).max() < 1e-8
        from strings4d.leech import _int_row_reduce
        hnf, _, _ = _int_row_reduce(co.astype(object).tolist())
        diag = [abs(int(hnf[i][i])) for i in range(22)]
        self.reps = np.stack(np.meshgrid(*[np.arange(k) for k in diag], indexing="ij"),
                             -1).reshape(-1, 22) @ self.L
        w = num(m.action(1))[24:, 24:]
        self.R = R = rr.Right(w, (1 / 6, 1 / 6, 1 / 3))
        g = sp.Matrix(np.round(R.simple @ R.simple.T).astype(int).tolist())
        self.rp = Planes([num(p) @ R.simple for p in ve.planes(g)], None, np.eye(6))
        low = np.vstack(self.rp.b)
        co = np.round(low @ np.linalg.inv(R.simple)).astype(int)
        hnf, _, _ = _int_row_reduce(co.astype(object).tolist())
        diag = [abs(int(hnf[i][i])) for i in range(6)]
        self.rreps = np.stack(np.meshgrid(*[np.arange(k) for k in diag], indexing="ij"),
                              -1).reshape(-1, 6) @ R.simple
        self.om = rr.omega(R)
        self.lp = Planes(self.par, None, G24)
        self.tp = Planes(self.perp, None, G24)


# -------------------------------------------------------------------------------- right movers

def right_terms(S, r, ps):
    """[(matrix over the exponentials ps, r', w)] of the ghost-0 vertices of (H-momentum r = N + a v
    p' in ps, degenerate states of one coset); the sum of the matrices is the identity."""
    out, n = [], len(ps)
    for i in range(3):
        for sg in (1, -1):
            r2 = r + sg * np.eye(4)[i + 1]
            # psi^(sg e_i) has theta-phase -sg v_i, so J^i needs P.v' = -sg v_i mod 1; the planes
            # have v = (1/6, 1/6, -1/3) and c^i of P.v' = 1/6, 1/6, 1/3
            sj = -sg * (1 if i < 2 else -1)
            for w, t in rr.matrix_terms(S.R, i, sj, ps):
                n2 = r2 @ r2 + np.dot(w, w)
                assert n2 > 2 - 1e-4, "singular term"
                if n2 < 2 + 1e-4:
                    x = np.array([t.get(k, 0) for k in range(n)])
                    out.append((np.outer(x, np.conj(x)), r2, w))
    total = sum(x for x, _, _ in out)
    assert np.abs(total - np.eye(n)).max() < 1e-5
    return out


def th1d(half, sign, u, tau):
    """sum over n in Z + half of sign^(n - half) q^(n^2/2) e(n u); u of any shape."""
    n0 = np.round(-u.imag / tau.imag)
    m = int(math.sqrt(36 / (PI * tau.imag))) + 2
    n = np.arange(-m, m + 1) + half
    x = n0[..., None] + n
    k = np.round(x - half)
    return ((1. if sign > 0 else (-1.)**np.abs(k)) * np.exp(1j * PI * tau * x * x + 2j * PI * x
                                                            * u[..., None])).sum(-1)


def fermions(r2, z, tau, al, be, fa=0, fb=0, v=None):
    """V - S (or O - C) with sign (-1)^(F be), source r'.  fa, fb: extra shift N + fa v, e(fb v.N).
    """
    t = []
    for half, sign in ((0, 1), (0, -1), (.5, 1)):
        x = 1
        for j in range(4):
            if fa == 0 and fb == 0:
                x = x * th1d(half, sign, r2[j] * z, tau)
            else:
                x = x * th1x(half, sign, r2[j] * z, tau, fa * v[j], fb * v[j])
        t.append(x)
    a, b, c = t
    # al shifts N_0 by one: V <-> O, S <-> C; the theta_1 term is zero (N_0 has no source)
    return (a - (-1)**al * b - (-1)**be * c) / 2


def th1x(half, sign, u, tau, sh, ph):
    """The same with n -> n + sh in the exponents and the extra phase e(n ph)."""
    n0 = np.round(-u.imag / tau.imag - sh)
    m = int(math.sqrt(36 / (PI * tau.imag))) + 2
    n = np.arange(-m, m + 1) + half
    k = np.round(n0[..., None] + n - half)
    x = k + half + sh
    return ((1. if sign > 0 else (-1.)**np.abs(k)) * np.exp(
        1j * PI * tau * x * x + 2j * PI * x * (u[..., None] + ph))).sum(-1)


def right_theta(S, terms, z, tau, al, be, fa=0, fb=0):
    """(z, 3 classes): Theta_R,c; theta-shifts fa v' and phases fb. Weights = numbers."""
    v = np.array([0, 1 / 6, 1 / 6, -1 / 3])
    ws = np.array([w for _, _, w in terms])
    out = np.zeros((len(z), 3), complex)
    fer = {}
    for _, r2, _ in terms:
        k = tuple(np.round(r2, 6))
        if k not in fer:
            fer[k] = fermions(r2, z, tau, al, be, fa, fb, v)
    f = np.stack([x * fer[tuple(np.round(r2, 6))] for x, r2, _ in terms], 1)         # z, terms
    for c in range(3):
        cl = S.rp.classes(S.rreps + c * S.om + fa * S.R.v)
        val = S.rp.sums(cl, ws, z, tau, fb * S.R.v if fb else None)
        t = 1
        for k in range(3):
            t = t * val[k][..., cl[k][1]]
        out[:, c] = (f * t.sum(-1)).sum(1)
    return out


# -------------------------------------------------------------------------------- left movers

class LeftTwisted:
    """Theta_L,c for fields of the sectors with odd theta: source q in I, Pi for the reversed
    directions; sector shift al delta + fa h.  The planes of I are put in two groups; each point
    gives a matrix (classes of group 1) x (classes of group 2) with the reversed part summed."""

    def __init__(self, S, qs):
        self.S, self.q, self.memo = S, qs, {}
        self.kept, self.kept_z = {}, None

    def matrices(self, key, z, per, shape, pos, pi):
        """Reversed part summed for each point: it does not depend on the phases b, be."""
        if self.kept_z is not z:
            self.kept, self.kept_z = {}, z
        if key not in self.kept:
            per = per() if callable(per) else per
            W = np.zeros((shape[0] * shape[1], len(z)), complex)
            for k in range(pi.shape[1]):
                W[pos] += per[pi[:, k]]
            self.kept[key] = W.T.reshape(len(z), *shape)
        return self.kept[key]

    def table(self, al, fa=0):
        if (al, fa) in self.memo:
            return self.memo[al, fa]
        S, out = self.S, []
        for c in range(3):
            x = S.reps + c * S.glue + al * S.delta + fa * S.h
            cl, ct = S.lp.classes(x), S.tp.classes(x)
            grp = [np.unique(np.stack([cl[k][1] for k in p], 1), axis=0, return_inverse=True)
                   for p in (range(3), range(3, 7))]
            n1, n2 = (len(u) for u, _ in grp)
            pos = grp[0][1].ravel() * n2 + grp[1][1].ravel()
            u, first, inv = np.unique(pos, return_index=True, return_inverse=True)
            perp = np.unique(np.stack([i for _, i in ct], 1), axis=0, return_inverse=True)
            # reversed classes of each entry of the matrix
            order = np.argsort(inv.ravel(), kind="stable")
            k = len(pos) // len(u)
            assert k * len(u) == len(pos)
            out.append((cl, ct, [g[0] for g in grp], (n1, n2), u, perp[0],
                        perp[1].ravel()[order].reshape(len(u), k)))
        self.memo[al, fa] = out
        return out

    def __call__(self, z, Pi, tau, al, be, fa=0, fb=0):
        """(z, q, 3): sum with weight exp(i pi Pi p_perp^2), phase e(be p.delta + fb p.h)."""
        S = self.S
        nu = be * S.delta + fb * S.h
        out = np.zeros((len(z), len(self.q), 3), complex)
        for c, (cl, ct, grp, (n1, n2), pos, pu, pi) in enumerate(self.table(al, fa)):
            val = S.lp.sums(cl, self.q, z, tau, nu if be or fb else None)

            def per(ct=ct, pu=pu):
                out = 1
                for j, ((u, _), b) in enumerate(zip(ct, S.perp, strict=True)):
                    t = st.planar([y for y in u], b @ G24 @ b.T, Pi)[0]          # class, z
                    out = out * t[pu[:, j]]
                return out
            W = self.matrices((al, fa, c), z, per, (n1, n2), pos, pi)
            part = []
            for g, ks in zip(grp, (range(3), range(3, 7)), strict=True):
                t = 1
                for j, k in enumerate(ks):
                    t = t * val[k][..., g[:, j]]
                part.append(t)
            out[:, :, (c * S.first) % 3] = ((part[0] @ W) * part[1]).sum(2)
        return out


def scalars(S, a, k):
    """Massless scalars of a sector by charge: [(q ambient, r of this file, class c', number)]."""
    out, base, gi = [], S.d["base"], S.d["gi"]
    keys = {}
    if a % 2:
        low = np.vstack(S.par)
        for c in range(3):
            x = ((S.reps + c * S.glue) @ G24 @ low.T) @ np.linalg.inv(low @ G24 @ low.T)
            # projection on I modulo I: coordinates in the basis of I
            y = (x @ low) @ G24 @ base.T @ gi
            for t in np.unique(np.round((y % 1) * 1296).astype(int) % 1296, axis=0):
                assert keys.setdefault(tuple(t), c) == c
    for (c, _, r), n in S.d["states"][a, k].items():
        if r[0] != 0:
            continue
        q = np.array([float(t) for t in c]) @ gi @ base
        y = (q - a * S.h - k * S.delta) @ G24 @ base.T @ gi
        t = tuple(np.round((y % 1) * 1296).astype(int) % 1296)
        cl = (keys[t] * S.first) % 3 if a % 2 else None
        out.append((q, -np.array([float(x) for x in r]), cl, n))
    return out


class Odd:
    """Two-point functions of scalars of the sector theta h^k: pairs from translations of z."""

    def __init__(self, S, k, qs, r, cls, flip=1, matrix=None):
        """qs: charges with the same r; cls: class of each."""
        self.S, self.k, self.r = S, k, r
        self.q, self.cls = np.array(qs), np.array(cls)
        self.left = LeftTwisted(S, self.q)
        self.terms = {}
        for c in set(cls):
            pr = rr.shortest(S.R, 1, 1 - r @ r)[(flip * c) % 3]
            self.dim = len(pr)
            # the mean over the degenerate states
            self.terms[c] = [(np.trace(x).real / len(pr), r2, w) for x, r2, w in
                             (matrix or right_terms)(S, r, pr)]

    def block(self, Z, tau, pairs=((0, 0), (0, 1), (1, 0), (1, 1)), fr=None):
        """{(al, be): (z, q)} at points of the cover."""
        fr = fr or st.Frame(tau, 6)
        got = [fr(complex(z), [.5]) for z in Z]
        z = np.array([x for x, _ in got])
        Pi, A = (np.array([g[.5][i] for _, g in got]) for i in (0, 1))
        import e6_scalar_masses_2532 as sm
        et, pre = ve.eta(tau), sm.dth1(1, 0, tau) / sm.th1(z, tau)
        pre = pre**2 / A**4 * np.conj(pre**2) / et**22 / np.conj(et)**10 / abs(et)**4 / tau.imag
        out = {}
        for al, be in pairs:
            t = self.left(z, Pi, tau, al, be)
            v = np.empty(t.shape[:2], complex)
            for c, terms in self.terms.items():
                on = self.cls == c
                r = np.conj(right_theta(self.S, terms, z, tau, al, be))
                v[:, on] = np.einsum("zqc,zc->zq", t[:, on], r)
            out[al, be] = v * pre[:, None]
        return out

    def full(self, z, tau, pairs=((0, 0), (0, 1), (1, 0), (1, 1)), batch=24):
        """(1/12) sum over the 144 pairs (without `pairs` = all four: a part)."""
        z = np.asarray(z)
        fr = st.Frame(tau, 6)
        Z = np.concatenate([z + a + b * tau for a in range(-3, 3) for b in range(-3, 3)])
        v = np.concatenate([sum(self.block(Z[i:i + batch], tau, pairs, fr).values())
                            for i in range(0, len(Z), batch)])
        return v.reshape(36, len(z), -1).sum(0) / 12
