"""One-loop energy of model P (reports/parent-first.md, reports/model-p.md) over its torus moduli.

`Net`     net number (bosons - fermions) of all levels by class of N*/N, from a direct count of
          states; the integers are a check.
`Tower`   the 5D states next to the supersymmetric boundary; the null vector n flips the sign of F.
`PBulk`   the same numbers m(q) on the 5D charge lattice K = U + E6 (norm q^2 = 2 p^2).
`Energy`  V = -sum over 5D states (strip formula, R6081) and its exact gradient in the
          15 torus moduli (t, alpha) at fixed gravitino mass; K-coordinates, t.K.t = -1.
Commands, with DIR a folder with orb0.pkl (e6_no_susy_orbits.setup):
    points    n and V at the stored points
    descend   follow V downhill from the stored points (2 min each)
    valley    the local minimum at fixed gravitino mass, its Hessian and its track towards the
              tachyon wall y_n^2 = 1/16 (3 min)
    ray       V from the valley towards the four nearest cusps
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../e6_model_p_energy.py DIR COMMAND
"""

import itertools
import json
import math
import pickle
import sys
import time
from pathlib import Path

import e6_model_p as mp
import e6_parent_first as pf
import e6_susy_boundary as sb
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh
from e6_no_scale_points import series
from scipy.optimize import minimize

from strings4d import front_a3 as fa

PI = math.pi


def hnf(m):
    from strings4d import front_a3 as fa

    h, _, r = fa._int_row_reduce([[int(x) for x in row] for row in m])
    return np.array([[int(x) for x in row] for row in h[:r]], np.int64)


class Classes:
    """dual vectors given by integer pairings n with a basis of gram g, modulo the lattice"""

    def __init__(s, g):
        s.h = hnf(np.round(g).astype(int))
        s.h = s.h * np.sign(np.diag(s.h))[:, None]
        s.box = np.abs(np.diag(s.h))
        s.w = np.r_[np.cumprod(s.box[::-1])[::-1][1:], 1]
        s.size = int(np.prod(s.box))

    def red(s, n):
        n = np.array(n, np.int64)
        for i in range(len(s.h)):
            k = np.floor_divide(n[:, i], s.h[i, i])
            n = n - k[:, None] * s.h[i]
        return n

    def label(s, n):
        return s.red(n) @ s.w


def right(a, al, v, W, top):
    """{(b, be): coefficients over E = -1/2 + k/6} of the right-movers, bosons - fermions, with
    e(-b r.v - be r.W); for a = 0 also theta^b on the oscillators."""
    ne = int(round((top + 0.5) * 6)) + 1
    c = a * v + al * W
    rs = []
    for cls in (0.0, 0.5):
        for n in itertools.product(range(-3, 4), repeat=4):
            n = np.array(n) + cls
            if round(n.sum()) % 2 == (1 if cls == 0 else 0):
                rs.append(n + c)
    rs = np.array(rs)
    ang = [(a * x) % 1 for x in (0, *np.abs(v[1:]))]
    er = -0.5 + sum(f * (1 - f) for f in ang) / 2
    en = (rs**2).sum(1) / 2 + er
    ok = en < top + 1e-9
    rs, en = rs[ok], en[ok]
    sg = np.where(np.abs(rs[:, 0] - np.round(rs[:, 0])) < 1e-6, 1, -1)
    out = {}
    for b, be in itertools.product((0, 2, 4) if a == 0 else (0,), (0, 1)):
        s = np.zeros(ne, complex)
        k = np.round((en + 0.5) * 6).astype(int)
        assert np.abs((en + 0.5) * 6 - k).max() < 1e-6
        np.add.at(s, k, sg * np.exp(-2j * PI * (b * rs @ v + be * rs @ W)))
        # complex boson: modes n + f with phase z, n + 1 - f with 1/z
        for f, p in zip(ang, (0, *v[1:]), strict=True):
            z = np.exp(2j * PI * b * p) if a == 0 else 1
            for n in range(0, int(top) + 3):
                for sh, ph in ((n + f, z), (n + 1 - f, 1 / z)):
                    st = int(round(6 * sh))
                    if st == 0 or st >= ne:
                        continue
                    for i in range(st, ne):
                        s[i] += ph * s[i - st]
        out[b, be] = s
    return out, ne


class Net:
    """table[label of c][k][j]: net number of states of right energy E = -1/2 + j/6 and left energy
    k/12 - 1 for a vector of N + c."""

    def __init__(s, m, odd=False, top=1.0, verbose=True):
        s.m, s.top = m, top
        g = m.g
        A = m.act
        one = np.eye(28)
        Ai = sp.Matrix(np.round(A).astype(int).tolist())
        Nb = pf.kernel(Ai + sp.eye(28))
        s.N = pf.num(Nb)
        s.I = m.ib
        s.gn = np.round(s.N @ g @ s.N.T)
        s.gi = np.round(s.I @ g @ s.I.T)
        s.cN, s.cI = Classes(s.gn), Classes(s.gi)
        neg = sum((-1) ** k * np.linalg.matrix_power(A, k) for k in range(6)) / 6
        inv = sum(np.linalg.matrix_power(A, k) for k in range(6)) / 6
        # glue of M: classes with p_M; short right vectors of plane 1, 2
        PM = one - neg - inv
        s.PM = PM
        Mb = pf.num(pf.kernel((Ai**2 - Ai + sp.eye(28)) * (Ai**2 + Ai + sp.eye(28))))
        gm = np.round(Mb @ g @ Mb.T)
        cM = Classes(-gm)

        def closure(gen):
            """group generated modulo I + N + M: rows of pairings with (I, N, M) reduced"""

            def red(x):
                return (
                    np.c_[s.cI.red(x[:, :14]), s.cN.red(x[:, 14:24]), cM.red(x[:, 24:])]
                    if x.shape[1] > 24
                    else np.c_[s.cI.red(x[:, :14]), s.cN.red(x[:, 14:24])]
                )

            seen = red(np.zeros((1, gen.shape[1]), np.int64))
            for y in red(gen):
                while True:  # add cyclic group of y
                    new = np.unique(np.concatenate([seen, red(seen + y)]), axis=0)
                    if len(new) == len(seen):
                        break
                    seen = new
            return seen

        def pair(x):
            y = x @ g @ np.concatenate([s.I, s.N, Mb]).T
            assert np.abs(y - np.round(y)).max() < 1e-6
            return np.round(y).astype(np.int64)

        ne = int(round((top + 0.5) * 6)) + 1
        nl = int(round((top + 1) * 12)) + 1
        s.ne, s.nl = ne, nl
        tab = np.zeros((s.cN.size, nl, ne), complex)
        part = np.zeros(nl)
        part[0] = 1
        for n in range(1, int(top) + 2):
            for _ in range(24):
                for i in range(12 * n, nl):
                    part[i] += part[i - 12 * n]
        s.part = part
        gl0 = closure(pair(np.eye(28)))
        b2 = pf.num(pf.kernel(Ai**2 - sp.eye(28)))
        dual2 = np.linalg.inv(b2 @ g @ b2.T) @ b2
        gl2 = closure(pair(dual2)[:, :24])
        if verbose:
            print("classes", s.cN.size, s.cI.size, "glue", len(gl0), len(gl2))
        delta, h = m.delta, m.h
        dd = delta @ g @ delta
        gii = np.linalg.inv(s.gi)
        u = pf.num(pf.fa._lll(gii))

        def vectors(shift):
            """p_I in I*+shift, norm<=2(top+1): integer part (pairings) and vectors"""
            c0 = shift @ g @ s.I.T
            cu = c0 @ np.linalg.inv(u)
            k0 = np.round(cu)
            x = vh.short(u @ gii @ u.T, cu - k0, 2 * (top + 1))
            y = np.round(x - (cu - k0) - k0) @ u  # pairings of p - shift
            return np.round(y).astype(np.int64), (x @ u)

        W = vh.W
        v = m.v
        # M* short vectors
        gmi = np.linalg.inv(-gm)
        xm = vh.short(gmi, np.zeros(4), 2 * (top + 0.5))
        mk = cM.label(np.round(xm).astype(np.int64))
        mn = np.einsum("ni,ij,nj->n", xm, gmi, xm) / 2
        for al in (0, 1):
            y, x = vectors(al * delta)  # x pairings of p_I (real)
            n2 = np.einsum("ni,ij,nj->n", x, gii, x) / 2
            kl = np.round(12 * n2).astype(int)
            assert np.abs(12 * n2 - kl).max() < 1e-5
            key = s.cI.label(y)
            R, _ = right(0, al, v, W, top)
            pd = x @ gii @ (s.I @ g @ delta)
            ph = (x - al * (s.I @ g @ delta)) @ gii @ (s.I @ g @ h)
            p0d = (x - al * (s.I @ g @ delta)) @ gii @ (s.I @ g @ delta)
            for b in (0, 2, 4):
                for be in (0, 1):
                    w = (
                        np.exp(2j * PI * (be * (pd - al * (dd - 1) / 2) + b * ph))
                        * (np.exp(2j * PI * (b // 2) * p0d) if odd else 1)
                        * m.s ** (al * b)
                    )
                    th = np.zeros((s.cI.size, nl), complex)
                    np.add.at(th, (key, kl), w)
                    th = np.array([np.convolve(t, part)[:nl] if t.any() else t for t in th])
                    if b == 0:
                        for mc in np.unique(gl0[:, 24:] @ cM.w):
                            on = gl0[:, 24:] @ cM.w == mc
                            r = np.zeros(ne, complex)
                            for e_ in mn[mk == mc]:
                                j = int(round(6 * e_))
                                assert abs(6 * e_ - j) < 1e-6
                                if j < ne:
                                    r[j:] += R[b, be][: ne - j]
                            np.add.at(
                                tab,
                                gl0[on, 14:24] @ s.cN.w,
                                th[gl0[on, :14] @ s.cI.w][:, :, None] * r / 6,
                            )
                    else:
                        on = ~gl0[:, 24:].any(1)
                        np.add.at(
                            tab,
                            gl0[on, 14:24] @ s.cN.w,
                            th[gl0[on, :14] @ s.cI.w][:, :, None] * R[b, be] / 6,
                        )
            sh = 2 * h + (al + (1 if odd else 0)) * delta
            y, x = vectors(sh)
            n2 = np.einsum("ni,ij,nj->n", x, gii, x) / 2
            kl = np.round(12 * n2).astype(int)
            assert np.abs(12 * n2 - kl).max() < 1e-5
            key = s.cI.label(y)
            R, _ = right(2, al, v, W, top)
            dp = s.I @ g @ delta
            for be in (0, 1):
                w = np.exp(2j * PI * be * (x @ gii @ dp - al * (dd - 1) / 2))
                th = np.zeros((s.cI.size, nl), complex)
                np.add.at(th, (key, kl), w)
                th = np.array([np.convolve(t, part)[:nl] if t.any() else t for t in th])
                add = th[gl2[:, :14] @ s.cI.w][:, :, None] * R[0, be] * round(m.deg[2]) / 2
                c = gl2[:, 14:24]
                np.add.at(tab, c @ s.cN.w, add)
                np.add.at(tab, s.cN.label(-c), add)
        tab /= 2  # theta
        # only level-matched entries are meaningful: k/12-1 + p^2/2 = E
        reps = np.unique(np.concatenate([gl0[:, 14:24], gl2[:, 14:24]]), axis=0)
        s.q2 = np.full(s.cN.size, np.nan)
        s.q2[reps @ s.cN.w] = np.einsum("ni,ij,nj->n", reps, np.linalg.inv(s.gn), reps) / 2
        el = np.arange(nl) / 12 - 1
        er = np.arange(ne) / 6 - 0.5
        d = er[None, None, :] - el[None, :, None] - s.q2[:, None, None]
        ok = np.abs(d - np.round(d)) < 1e-6
        t = np.where(ok, tab, 0)
        s.error = float(np.abs(t - np.round(t.real)).max())
        s.table = np.round(t.real).astype(int)
        s.gni = np.linalg.inv(s.gn)
        s.el, s.er = el, er

    def f(s, n, E):
        """net number for vectors with integer pairings n and right energy index j"""
        q = np.einsum("ni,ij,nj->n", n, s.gni, n) / 2
        k = np.round((s.er[E] - q + 1) * 12).astype(int)
        return np.where(
            (k >= 0) & (k < s.nl), s.table[s.cN.label(n), np.clip(k, 0, s.nl - 1), E], 0
        )


class Tower:
    """5D states near the boundary: net from Net; null = coords of n in the basis net.N"""

    def __init__(s, net, null):
        s.net = net
        g = net.gn
        s.n = np.array(null, float)
        k = np.round(s.n @ g).astype(int)
        s.kn = k
        gi = net.gni
        s.gi = gi
        ker = pf.kernel(sp.Matrix([[int(round(x))] for x in s.n * 12]))  # pairings k with k.n=0
        K = np.array(ker.tolist(), int)
        # quotient by kn: K = basis; coordinates of kn
        c = np.round(k @ np.linalg.pinv(K)).astype(int)
        assert (c @ K == k).all()
        s.mult = int(np.gcd.reduce(c))
        c = c // s.mult
        _, u, _ = fa._int_row_reduce([[int(x)] for x in c])
        U = np.array(
            [[int(x) for x in row] for row in u]
        )  # U c^T = (1,0..): new dual basis; columns transform
        Ui = np.round(np.linalg.inv(U)).astype(int)  # c = first column of Ui -> basis rows Ui^T K
        B = Ui.T @ K
        assert (B[0] == k // s.mult).all() or (B[0] == -(k // s.mult)).all()
        s.B = B[1:]
        s.prim = k // s.mult
        v = np.random.default_rng(1).integers(-2, 3, (300, 8)) @ s.B
        for j in range(net.ne):
            assert (net.f(v, j) == -net.f(v + k, j)).all(), "sign rule"
        s.q = s.B @ gi @ s.B.T


class PBulk(sb.Bulk):
    @staticmethod
    def _simple(k):
        rng, (w, v) = np.random.default_rng(1), np.linalg.eigh(k)
        gi = np.linalg.inv(k)
        for trial in range(500):
            y = v[:, 0] * math.sqrt(-w[0]) + [0.03, 0.1, 0.3, 0.6][trial % 4] * rng.normal(size=8)
            if y @ gi @ y > -1e-3:
                continue
            y = y / math.sqrt(-y @ gi @ y)
            q = k + 2 * np.outer(y, y)
            u = pf.num(fa._lll(q))
            x = np.round(vh.short(u @ q @ u.T, np.zeros(8), 20.0) @ u)
            x = x[np.round(np.einsum("ni,ij,nj->n", x, k, x)) == 2]
            h, out = x @ y, []
            for i in np.argsort(h):
                if h[i] > 1e-9 and all(x[i] @ k @ z < 1e-6 for z in out):
                    out.append(x[i])
            if len(out) == 8 and abs(np.linalg.det(np.array(out) @ k @ np.array(out).T) + 3) < 1e-6:
                return np.round(np.array(out)).astype(int).tolist()
        raise ArithmeticError

    def __init__(s, net, tw):
        s.net, s.tw = net, tw
        w2 = s.w2
        t = tw.B @ w2 / math.sqrt(-w2 @ net.gn @ w2)
        q = tw.q + 2 * np.outer(t, t)
        u = np.round(pf.num(fa._lll(q))).astype(int)
        u = np.round(pf.num(fa._lll(u @ q @ u.T))).astype(int) @ u
        tw.B = u @ tw.B
        tw.q = tw.B @ tw.gi @ tw.B.T
        B = sp.Matrix(tw.B.tolist())
        g = sp.Matrix(net.gn.astype(int).tolist())
        D = B * g.inv() * B.T
        dual = 2 * D
        k = dual.inv()
        assert (
            all(x.q == 1 for x in k) and k.det() == -3 and all(k[i, i] % 2 == 0 for i in range(8))
        )
        simple = s._simple(np.array(k.tolist(), float))
        s.cartan = np.array((sp.Matrix(simple) * k * sp.Matrix(simple).T).tolist(), int)
        root = sp.Matrix(simple) * k
        w = (root * dual).inv().T
        assert all(x.q == 1 for x in w) and w * dual * root.T == sp.eye(8)
        s.lift = np.array((w * B).tolist(), int)
        s.ci = np.linalg.inv(s.cartan)
        s.ci3 = np.round(3 * s.ci).astype(int)
        s.pw = 6 ** np.arange(8)
        reps, todo = {}, [np.zeros(8, int)]
        while todo:
            a = todo.pop()
            kk = int((a @ s.ci3 % 6) @ s.pw)
            if kk not in reps:
                reps[kk] = a
                todo += [a + e for e in np.eye(8, dtype=int)]
        s.keys = np.array(sorted(reps))
        r = np.array([reps[x] for x in s.keys])
        s.reps = r
        assert len(r) == 768
        # table by class and norm; mod 2K
        assert (net.cN.label(2 * s.cartan @ s.lift) == 0).all()
        c = net.cN.label(r @ s.lift)
        j = int(np.flatnonzero(np.abs(net.er) < 1e-9)[0])
        q2 = np.einsum("ni,ij,nj->n", r, s.ci, r)  # q^2 = 2 p^2

        def tab(want):
            out = np.zeros(768, int)
            for i in range(768):
                if abs((q2[i] - want) / 4 - round((q2[i] - want) / 4)) < 1e-6:
                    out[i] = net.table[c[i], round((1 - want / 4) * 12), j]
            return out

        s.m = tab(4 / 3) + tab(2.0)
        s.m4 = tab(4.0)
        s.neutral = int(net.table[0, 12, j])
        s.others = {w: int(np.abs(tab(w)).sum()) for w in (2 / 3, 8 / 3, 10 / 3, 1.0, 3.0)}
        s.perm = np.array([s.label(r - r[:, [i]] * s.cartan[i]) for i in range(8)])

    def coords(s, k):
        """pairings with the w_i of vectors k (dual N coords) modulo n"""
        a = np.linalg.lstsq(
            np.vstack([s.lift, s.tw.prim]).T.astype(float), np.array(k, float).T, rcond=None
        )[0].T
        a = np.round(a, 6)
        assert np.abs(a @ np.vstack([s.lift, s.tw.prim]) - k).max() < 1e-5
        return a[:, :8]


def build(folder):
    """PBulk of model P with the stored points; cached in folder/model_p_bulk.pkl."""
    f = Path(folder) / "model_p_bulk.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    c, w = mp.get(folder)
    g, m = c.par.form, c.model(w["zero"])
    net = Net(m, odd=c.odd, top=0.9)
    assert net.error < 1e-6
    nb = pf.kernel(sp.Matrix(np.round(m.act).astype(int).tolist()) + sp.eye(28)) * c.basis
    to = g * nb.T * (nb * g * nb.T).inv()
    null = pf.num(sp.Matrix([list(map(int, c.null))]) * c.nb * to)[0]
    PBulk.w2 = pf.num(w["zero"] * to)[1]
    b = PBulk(net, Tower(net, null))
    x = sp.Matrix([[sp.Rational(int(round(6 * t)), 6) for t in y] for y in c.x]) * c.nb
    b.sm = np.round(b.coords(pf.num(x * g * nb.T))).astype(int)  # colour, colour, weak
    b.points = {k: pf.num(v * to) for k, v in w.items()}
    b.to_k = pf.num(nb)
    f.write_bytes(pickle.dumps(b))
    return b


class Energy:
    """sm.t = 0 and sm.alpha = parity keep the Standard Model group; `free` has these 10 numbers
    (one of them, the length of t, does nothing), `full` the 16 of (t, alpha)."""

    def __init__(self, folder):
        b = self.b = build(folder)
        self.net, self.K = b.net, np.round(np.linalg.inv(b.ci)).astype(int)
        sm = b.sm.astype(float)
        self.parity = np.where(b.m[b.label(b.sm)] < 0, 1.0, 0.0)
        self.fr = np.linalg.svd(sm)[2][3:]
        self.a0 = np.linalg.lstsq(sm, self.parity, rcond=None)[0]
        self.odd = np.arange(1, 14, 2)

    def point(self, name):
        w1, w2 = self.b.points[name]
        t = self.b.lift @ w2
        return t / math.sqrt(-t @ self.K @ t), self.b.lift @ w1

    def tower(self, t, top):
        """(alpha' M^2 / 4, net number, charge) of the 5D states up to top."""
        form = self.b.ci / 2 + np.outer(t, t)
        u = np.round(pf.num(fa._lll(form)))
        x = np.round(vh.short(u @ form @ u.T, np.zeros(8), 4 * top + 3) @ u).astype(int)
        k, y, out = x @ self.b.lift, x @ t, []
        for j in range(self.net.ne):
            en = self.net.er[j] + y**2 / 4
            on = np.flatnonzero(en < top)
            n = self.net.f(k[on], j)
            on, n = on[n != 0], n[n != 0]
            out.append((en[on], n, on))
        en, n, on = (np.concatenate(z) for z in zip(*out, strict=True))
        return en, n, x[on]

    def V(self, t, al, y2, top=0.3, grad=True):
        """V / M_s^4; with grad also dV/dalpha, dV/dt and dV/d ln m_3/2 (t normalised)."""
        en, n, x = self.tower(t, top)
        m, a, y, mass = math.sqrt(2 * y2), x @ al, x @ t, 2 * np.sqrt(np.maximum(en, 0))
        v, ga, gt, dm = 0.0, np.zeros(8), np.zeros(8), 0.0
        for k in self.odd:
            z = PI * k * mass / m
            c, s, ez = np.cos(PI * k * a), np.sin(PI * k * a), np.exp(-z)
            p, f = m**4 / (2 * PI**6 * k**5), (z * z + 3 * z + 3) * ez
            v -= p * (n * c * f).sum()
            ga += p * PI * k * (n * s * f) @ x
            gt += p * (n * c * (z + 1) * ez * (PI * k / m) ** 2 * y) @ x
            dm -= p * (n * c * (4 * f + (z * z + z) * ez * z)).sum()
        return (v, ga, gt, dm) if grad else v

    def split(self, p):
        t = p[:5] @ self.fr
        return t, t @ self.K @ t, self.a0 + p[5:] @ self.fr

    def full(self, t, al, y2):
        r = 1 / math.sqrt(-t @ self.K @ t)
        _, ga, gt, _ = self.V(t * r, al, y2)
        return np.r_[gt * r + (gt @ t) * r**3 * (self.K @ t), ga]

    def free(self, p, y2, scale=1e4):
        t, n, al = self.split(p)
        if n > -1e-6:
            return 1e3, np.zeros(10)
        g = self.full(t, al, y2)
        v = self.V(t / math.sqrt(-n), al, y2, grad=False)
        return scale * v, scale * np.r_[self.fr @ g[:8], self.fr @ g[8:]]

    def frame(self, t):
        """Orthonormal frame of the 16 directions; the first is the length of t."""
        low = np.linalg.cholesky(np.linalg.inv(self.K + 2 * np.outer(self.K @ t, self.K @ t)))
        return np.block([[low, np.zeros((8, 8))], [np.zeros((8, 8)), low]])

    def hessian(self, t, al, y2, h=1e-4):
        """Eigenvalues over the 15 torus moduli and the length of t (0), M_s^4 units."""
        z, b = np.r_[t, al], self.frame(t)
        rows = [
            (self.full(*np.split(z + h * d, 2), y2) - self.full(*np.split(z - h * d, 2), y2))
            @ b
            / 2
            / h
            for d in b.T
        ]
        return np.linalg.eigvalsh((np.array(rows) + np.array(rows).T) / 2)

    def report(self, t, al, y2, top=0.4):
        v, _, _, dm = self.V(t, al, y2, top)
        en, n, x = self.tower(t, top)
        zero = np.abs(en) < 1e-9
        lead = (n[zero] * series(np.abs((x[zero] @ al + 1) % 2 - 1), 5)).sum()
        light = sorted({float(z) for z in np.round(2 * np.sqrt(en[~zero]), 3)})[:4]
        return f"V {v:.4e} dV/dln m {dm:.2e} n {lead:.2f} charged massless {zero.sum() - 1} light {light}"  # noqa: E501

    def descend(self, p, y2, seconds=100):
        log, start = [p], time.time()

        def f(q):
            if time.time() - start > seconds:
                raise StopIteration
            return self.free(q, y2)

        try:
            minimize(
                f,
                p,
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": 60},
                callback=lambda q: log.append(q.copy()),
            )
        except StopIteration:
            pass
        return log


def main():
    folder, command = sys.argv[1:3]
    s = Energy(folder)
    if command == "points":
        for name in s.b.points:
            t, al = s.point(name)
            print(
                name,
                "n",
                (
                    lambda e, n, x: (
                        n[e < 1e-9] * series(np.abs((x[e < 1e-9] @ al + 1) % 2 - 1), 5)
                    ).sum()
                )(*s.tower(t, 0.1)),
            )  # noqa: E501
            for y2 in (1 / 16.01, 1 / 20, 1 / 40, 1 / 80):
                print("   m", round(math.sqrt(2 * y2), 4), s.report(t, al, y2, 0.9))
            print(
                "   Hessian / 1e-4 at m = 0.316", (1e4 * s.hessian(t, al, 0.05)).round(3).tolist()
            )
        return
    if command == "descend":
        for name in ("zero", "generic"):
            t, al = s.point(name)
            p = np.r_[s.fr @ t, s.fr @ (al - s.a0)]
            if name == "zero":
                p = p + 1e-3 * np.random.default_rng(3).normal(size=10)
            log = s.descend(p, 0.05)
            for q in log[:: max(1, len(log) // 10)] + log[-1:]:
                x, n, al = s.split(q)
                x = x / math.sqrt(-n)
                print(
                    name,
                    "distance",
                    round(float(np.arccosh(max(1.0, -(x @ s.K @ t)))), 2),
                    s.report(x, al, 0.05, 0.3),
                    flush=True,
                )
        return
    val = json.loads((mp.DATA / "e6_model_p.json").read_text())["valley"]
    p = np.array(val["free"])
    if command == "valley":
        for y2 in (0.05, 0.045, 0.05, 0.055, 0.06, 0.0624):
            r = minimize(
                s.free,
                p,
                args=(y2,),
                jac=True,
                method="L-BFGS-B",
                options={"maxiter": 60, "gtol": 1e-6, "ftol": 1e-15},
            )
            p = r.x
            t, n, al = s.split(p)
            t = t / math.sqrt(-n)
            print("y_n^2", y2, s.report(t, al, y2), "gradient", np.abs(s.full(t, al, y2)).max())
            print("   Hessian / 1e-4", (1e4 * s.hessian(t, al, y2)).round(3).tolist(), flush=True)
    if command == "ray":
        t, n, al = s.split(p)
        t = t / math.sqrt(-n)
        z = np.array(pf.kernel(sp.Matrix(s.b.sm.tolist()).T).tolist(), float)
        maj = s.K + 2 * np.outer(s.K @ t, s.K @ t)
        z = np.round(pf.num(fa._lll(z @ maj @ z.T))) @ z
        x = np.round(vh.short(z @ maj @ z.T, np.zeros(len(z)), 60.0)) @ z
        x = x[(np.abs(np.einsum("ni,ij,nj->n", x, s.K, x)) < 1e-6) & x.any(1)]
        h = -(x @ s.K @ t)
        x, h = x[h > 0], h[h > 0]
        for ray in x[np.argsort(h)[:4]]:
            out = []
            for u in (0, 0.5, 1, 2, 3, 4, 6):
                q = t + u * ray
                out.append(f"{s.V(q / math.sqrt(-q @ s.K @ q), al, 0.05, 0.2, False):.4e}")
            print(ray.astype(int).tolist(), out, flush=True)


if __name__ == "__main__":
    import e6_model_p_energy  # the cache needs the module name
    e6_model_p_energy.main()
