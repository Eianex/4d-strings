# ruff: noqa: E501
"""551D40AD725A, 34-field support, W cut at degree 7: the F equations solved in closed form, D by convex minimisation (task 551d-joint).

On the support every F equation belongs to a field that is off, and there are eleven. They are solved one after another, each linear in the field it fixes:
  (115,1) -> (67,1); (110,0) -> (73,0); (116,0) -> (90,0); (58,0) -> (79,0); (28,1) -> (31,1); (10,1) -> (4,1); (1,0) -> (57,0); (23,2) -> (87,1); (124,0) -> (113,0); (20,0) -> (60,0); (62,0) -> (9,0).
The other 23 vevs are free; 13 of them are gauge (complexified U(1)s), 10 complex moduli are left. D = 0 is reached inside the gauge orbit: the
minimum of sum |v|^2 exp(2 q.t) / 2 - xi.t over the 13 broken directions t (convex, one solution). So the whole zero set of the support is covered, not a path on it.

  flat    CERT QUOTED OUT.json                            number of flat directions in exact terms of the definition used
  relations CERT QUOTED OUT.json                          the eleven equations, what follows from them, the D cone
  search  CERT DIR THR.json QUOTED OUT.json [SECONDS]     everything in the cost, m_S up to 10^13.8 GeV, global (evolution strategy in the 20 real moduli)
The masses and checks are those of s551d_levers.Fast / judge.
"""

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
import s551d_levers as lv
import s551d_unify as u

ck, bt, s = u.ck, u.bt, u.s
N = u.N
say = bt.say
CHAIN = (("(115, 1)", "(67, 1)"), ("(110, 0)", "(73, 0)"), ("(116, 0)", "(90, 0)"), ("(58, 0)", "(79, 0)"), ("(28, 1)", "(31, 1)"), ("(10, 1)", "(4, 1)"),
         ("(1, 0)", "(57, 0)"), ("(23, 2)", "(87, 1)"), ("(124, 0)", "(113, 0)"), ("(20, 0)", "(60, 0)"), ("(62, 0)", "(9, 0)"))


def quoted(path):
    q = json.loads(Path(path).read_text())["points"]
    return {k: (p, np.array([complex(float(a), float(b)) for a, b in p["v (re, im)"]])) for k, p in q.items()}


class Moduli:
    """free60: (60,0) is a free vev and the (20,0) equation fixes (112,0) instead (the same zero set in other coordinates)."""

    def __init__(self, z, names, free60=False, branch=1):
        self.free60, self.branch = free60, branch
        self.z, self.names = z, names
        self.on = np.flatnonzero(z.v0 != 0)
        on = set(self.on.tolist())
        pos = {n: i for i, n in enumerate(names)}
        eq = {}
        for cnt, co in z.w:
            off = [i for i in cnt.elements() if i not in on]
            assert off, "a monomial of W lies inside the support"
            if len(off) == 1:
                eq.setdefault(off[0], []).append((co, sorted(i for i in cnt.elements() if i != off[0])))
        self.eq = eq
        assert sorted(eq) == sorted(pos[a] for a, _ in CHAIN)
        self.chain = []
        order = CHAIN
        if free60:
            order = CHAIN[:6] + (CHAIN[7], CHAIN[8], ("(20, 0)", "(112, 0)"), CHAIN[6], CHAIN[10])
        for a, b in order:
            k = pos[b]
            lin = [(co, [i for i in m if i != k]) for co, m in eq[pos[a]] if k in m]
            assert all(m.count(k) <= 1 for _, m in eq[pos[a]])
            self.chain.append((k, self.pack(lin), self.pack([(co, m) for co, m in eq[pos[a]] if k not in m])))
        self.dep = [k for k, _, _ in self.chain]
        self.free = np.array([i for i in self.on if i not in self.dep])
        uu, sv, _ = np.linalg.svd(z.q[self.on])
        self.rank = int((sv > 1e-9).sum())
        _, _, vq = np.linalg.svd(z.q[self.on])
        self.t = vq[: self.rank]                                          # broken U(1) directions
        self.qt = z.q @ self.t.T
        self.xt = self.t @ z.xi
        q, sf, _ = np.linalg.svd(self.qt[self.free])
        r = int((sf > 1e-9).sum())
        self.basis = q[:, r:]                                             # 23 x 10: moduli directions of ln(free vevs), orthogonal to the gauge ones

    @staticmethod
    def pack(ts):
        w = max([len(m) for _, m in ts] + [1])
        return np.array([co for co, _ in ts]), np.array([m + [N] * (w - len(m)) for _, m in ts], int).reshape(len(ts), w)

    def sweep(self, v, x9):
        """All vevs of the chain from a trial value of (9,0); returns the value the last equation gives for it."""
        v[self.dep[-1]] = x9
        for k, (cl, ml), (cr, mr) in self.chain[:-1]:
            v[k] = -(cr * v[mr].prod(1)).sum() / (cl * v[ml].prod(1)).sum()
        _, (cl, ml), (cr, mr) = self.chain[-1]
        return -(cr * v[mr].prod(1)).sum() / (cl * v[ml].prod(1)).sum()

    def solve_f(self, lnfree):
        v = np.zeros(N + 1, complex)
        v[N] = 1
        v[self.free] = np.exp(lnfree)
        if not self.free60:                                               # a contraction
            x = 0.0
            for _ in range(60):
                new = self.sweep(v, x)
                if not np.isfinite(new):
                    return None
                if abs(new - x) <= 1e-15 * abs(new):
                    return v[:N]
                x = new
            return None
        # (112,0) = C / (9,0) and (9,0) = -(A (112,0) + B): x new(x) is linear in x up to small terms; two roots, one per branch
        x, y = 1e-6, 2e-6
        for it in range(40):
            lx, ly = x * self.sweep(v, x), y * self.sweep(v, y)
            r = (ly - lx) / (y - x)
            p = lx - r * x
            if not (np.isfinite(r) and np.isfinite(p)):
                return None
            sq = np.sqrt(r * r / 4 + p + 0j)
            if it == 0:
                root = r / 2 + self.branch * (sq if (np.conj(r) * sq).real >= 0 else -sq)
            else:
                root = min((r / 2 + sq, r / 2 - sq), key=lambda t: abs(t - x))
            if root == 0:
                return None
            if abs(root - x) <= 1e-15 * abs(root):
                self.sweep(v, x)
                return v[:N]
            y, x = (x if it else root * (1 + 1e-4)), root
            if abs(y - x) < 1e-7 * abs(x):
                y = x * (1 + 1e-6)
        return None

    def solve_d(self, v, t0=None):
        on = self.on
        m0, q = np.abs(v[on]) ** 2, self.qt[on]
        t = np.zeros(self.rank) if t0 is None else t0.copy()
        phi = lambda t_: 0.5 * (m0 * np.exp(np.minimum(2 * q @ t_, 300))).sum() - self.xt @ t_  # noqa: E731
        f = phi(t)
        if t0 is not None and not f <= phi(np.zeros(self.rank)):
            t = np.zeros(self.rank)
            f = phi(t)
        for _ in range(200):
            m = m0 * np.exp(np.minimum(2 * q @ t, 300))
            g = q.T @ m - self.xt
            if np.linalg.norm(g) < 1e-15:
                break
            h = 2 * (q.T * m) @ q
            try:
                st = -np.linalg.solve(h + 1e-300 * np.eye(len(h)), g)
            except np.linalg.LinAlgError:
                return None
            big = np.abs(q @ st).max()
            a = min(1.0, 3.0 / big) if big > 0 else 1.0
            for _ in range(30):
                fn = phi(t + a * st)
                if fn <= f + 1e-14 * abs(f):
                    break
                a /= 2
            t, f = t + a * st, fn
        else:
            if np.linalg.norm(g) > 1e-12:
                return None
        w = v.copy()
        w[on] *= np.exp(q @ t)
        self.last = t
        return w

    last = None

    def point(self, lnfree, warm=False):
        with np.errstate(all="ignore"):
            v = self.solve_f(lnfree)
            return None if v is None or not np.isfinite(v).all() else self.solve_d(v, self.last if warm else None)


class Neutral:
    """Neutral odd states to 5 vevs (couplings to 4), double precision, same draws as s551d_checks.count: the coupling of the massless neutral N (95,0) and the seesaw of the massive ones.
    Eaten directions are kept out by Lagrange multipliers; the 12 charged N do not couple to L H_u."""

    def __init__(self, cert, out, names, w, z, cut=7):
        """cut 7: as s551d_checks. cut 8 (6 vevs in the masses, 5 in the couplings): (95,0) then has mass terms and is integrated out with the other four; no Dirac neutrino is left."""
        import gzip

        c, _, f62, _, _ = bt.setup(cert)
        with gzip.open(Path(out) / "check_terms.json.gz", "rt", encoding="utf8") as h:
            tt = json.load(h)
        leg, r2 = tt["legs"], tt["rows"]
        st = [i for _, i, _ in leg["MN"][0]]
        lab = [tuple(k) for k, _, _ in leg["MN"][0]]
        amap = np.linalg.lstsq(c.q[f62].astype(float), z.q, rcond=None)[0]
        qn = np.array([float(c.q[i].astype(float) @ amap @ w) for i in st])
        neu = [k for k in range(len(st)) if abs(qn[k]) < 1e-9 * np.abs(qn).max()]
        self.i95 = lab.index((95, 0))
        assert self.i95 in neu
        self.mixed, self.wide = cut > 7, max(5, cut - 2)
        self.keep = [k for k in neu if self.mixed or k != self.i95]
        at = {k: a for a, k in enumerate(self.keep)}
        on = set(np.flatnonzero(z.v0 != 0).tolist())
        tab, fa = s.exact_table(), np.array(f62)
        shy = tuple(len(a) for a in leg["yn"])
        self.n2 = len(r2)
        rows = {"MN": [], "yn": [], "y95": []}
        for a, (n, e, k, _fl, kp, row) in enumerate(r2):
            if n not in ("MN", "yn") or not kp or (2 if n == "MN" else 3) + k > cut or not set(row) <= on:
                continue
            idx = tuple(int(t) for t in np.unravel_index(e, (len(st),) * 2 if n == "MN" else shy))
            ex = np.nan
            if (2 if n == "MN" else 3) + k <= 4:
                ex = tab.get(tuple(sorted(([st[idx[0]], st[idx[1]]] if n == "MN" else [leg["yn"][q][i][1] for q, i in enumerate(idx)]) + fa[row].tolist())), np.nan)
                if not abs(np.nan_to_num(ex)) > 1e-9:
                    continue
            rec = (a, ex, list(row) + [N] * (self.wide - len(row)))
            if n == "MN":
                assert self.mixed or self.i95 not in idx, "(95,0) has a mass term at this order"
                if idx[0] in at and idx[1] in at:
                    rows["MN"].append((*rec, at[idx[0]], at[idx[1]], 0))
            elif idx[2] == self.i95 and not self.mixed:
                rows["y95"].append((*rec, idx[0], idx[1], 0))
            elif idx[2] in at:
                rows["yn"].append((*rec, idx[0], idx[1], at[idx[2]]))
        self.r = {k: (np.array([t[0] for t in v]), np.array([t[1] for t in v]), np.array([t[2] for t in v], int).reshape(-1, self.wide), np.array([t[3:] for t in v], int).reshape(-1, 3)) for k, v in rows.items()}
        self.shy, self.n = shy, len(self.keep)
        ops, _ = s.hidden_ops(c)
        pos, npos = {t: k for k, t in enumerate(f62)}, {i: k for k, i in enumerate(st)}
        self.gold = []
        for pair in ops.values():
            for lk in pair.values():
                g = [(npos[a], pos[b], zz) for a, b, zz in lk if a in npos and b in pos and pos[b] in on]
                if g and all(t[0] in at for t in g):
                    self.gold.append([(at[a], b, zz) for a, b, zz in g])
                assert self.mixed or not any(t[0] == self.i95 for t in g)

    def coefs(self, law, dr, n1):
        rng = u.RNG(7740 + dr)
        rng.uniform(0, 1, n1), rng.uniform(0, 1, n1)                       # the draws of the mass tensors come first
        u2, ph2 = rng.uniform(0, 1, self.n2), rng.uniform(0, 2 * np.pi, self.n2)
        c = (0.5 + u2 if law == "A" else 3.0 ** (2 * u2 - 1)) * np.exp(1j * ph2)
        return {k: np.where(np.isnan(ex), c[a] if len(a) else 0, ex) for k, (a, ex, _, _) in self.r.items()}

    def eval(self, v, cc, ll, hu):
        """(Dirac mass of (95,0), the three seesaw masses) in eV. ll: light L columns (5, 3); hu: light H_u (4)."""
        ve = np.append(v, 1.0)
        val = {k: cc[k] * ve[self.r[k][2]].prod(1) for k in self.r}
        m = np.zeros((self.n, self.n), complex)
        ix = self.r["MN"][3]
        np.add.at(m, (ix[:, 0], ix[:, 1]), val["MN"])
        m = m + m.T
        y = np.zeros(self.shy[:2] + (self.n,), complex)
        ix = self.r["yn"][3]
        np.add.at(y, (ix[:, 0], ix[:, 1], ix[:, 2]), val["yn"])
        y0 = np.zeros(self.shy[:2], complex)
        ix = self.r["y95"][3]
        np.add.at(y0, (ix[:, 0], ix[:, 1]), val["y95"])
        yd = ll.T @ y0 @ hu * 174e9
        dirac = float(np.linalg.norm(yd))
        yn = np.einsum("abc,ai,b->ic", y, ll, hu)
        g = np.zeros((len(self.gold), self.n), complex)
        for k, t in enumerate(self.gold):
            for a, b, zz in t:
                g[k, a] += zz * v[b]
        q_, r_, _ = np.linalg.svd(g.T, full_matrices=False)
        g = q_[:, r_ > 1e-9].T if len(g) else g
        k = len(g)
        big = np.zeros((self.n + k,) * 2, complex)
        big[: self.n, : self.n], big[self.n :, : self.n], big[: self.n, self.n :] = m, g.conj(), g.conj().T
        rhs = np.zeros((self.n + k, 3), complex)
        rhs[: self.n] = yn.T
        d = np.ones(self.n + k)
        for _ in range(6):                                                 # symmetric equilibration of a strongly graded matrix
            d /= np.sqrt(np.maximum(np.abs(big * d[:, None] * d[None]).max(1), 1e-300))
        sol = d[:, None] * np.linalg.solve(big * d[:, None] * d[None], d[:, None] * rhs)
        see = yn @ sol[: self.n]
        see = see * 174.0**2 / s.MS * 1e9
        four = np.zeros((4, 4), complex)                                   # the three nu and (95,0) together, eV
        four[:3, :3], four[:3, 3], four[3, :3] = -(see + see.T) / 2, yd, yd
        return dirac, np.sort(np.linalg.svd(see, compute_uv=False)), np.sort(np.linalg.svd(four, compute_uv=False))



def cma(f, x0, sigma, evals, rng, stop=0.0, patience=60):
    """Plain (mu/mu_w, lambda) CMA-ES with rank-one and rank-mu updates; returns the best point, its value and the evaluations used."""
    n = len(x0)
    lam = 4 + int(3 * np.log(n)) + 11
    mu = lam // 2
    w = np.log(mu + 0.5) - np.log(np.arange(1, mu + 1))
    w /= w.sum()
    me = 1 / (w**2).sum()
    cc, cs = (4 + me / n) / (n + 4 + 2 * me / n), (me + 2) / (n + me + 5)
    c1 = 2 / ((n + 1.3) ** 2 + me)
    cm = min(1 - c1, 2 * (me - 2 + 1 / me) / ((n + 2) ** 2 + me))
    ds = 1 + 2 * max(0, np.sqrt((me - 1) / (n + 1)) - 1) + cs
    chi = np.sqrt(n) * (1 - 1 / 4 / n + 1 / 21 / n**2)
    pc, ps, cov, m = np.zeros(n), np.zeros(n), np.eye(n), np.array(x0, float)
    best, fb, used, last = m.copy(), f(m), 1, 0
    gen = 0
    while used < evals and fb > stop and sigma > 1e-7:
        gen += 1
        d2, b = np.linalg.eigh((cov + cov.T) / 2)
        d = np.sqrt(np.maximum(d2, 1e-30))
        ys = (rng.normal(size=(lam, n)) * d) @ b.T
        xs = m + sigma * ys
        fs = np.array([f(x) for x in xs])
        used += lam
        o = np.argsort(fs)
        if fs[o[0]] < fb - 1e-6:
            last = gen
        if fs[o[0]] < fb:
            best, fb = xs[o[0]].copy(), float(fs[o[0]])
        yw = w @ ys[o[:mu]]
        m = m + sigma * yw
        ps = (1 - cs) * ps + np.sqrt(cs * (2 - cs) * me) * (b @ ((b.T @ yw) / d))
        hs = np.linalg.norm(ps) / np.sqrt(1 - (1 - cs) ** (2 * gen)) < (1.4 + 2 / (n + 1)) * chi
        pc = (1 - cc) * pc + hs * np.sqrt(cc * (2 - cc) * me) * yw
        cov = (1 - c1 - cm) * cov + c1 * (np.outer(pc, pc) + (1 - hs) * cc * (2 - cc) * cov) + cm * (ys[o[:mu]].T * w) @ ys[o[:mu]]
        sigma *= np.exp((cs / ds) * (np.linalg.norm(ps) / chi - 1))
        if gen - last > patience:
            break
    return best, fb, used


def proton_worst(z, amb_l, amb_d, ms=1e10):
    """s551d_checks.proton with two changes: where two light families have no mass at this order (amb_l: e and mu; amb_d: d and s) their mixing is not determined, and every channel is
    given the largest value any mixing allows (the length of the amplitude in that plane); and the two relative phases of the quark mass states, which the CKM matrix put in by hand
    leaves free (s551d_checks.proton keeps whatever phases the singular value routine returns), take their worst value: a grid for dimension 5, sums of moduli for dimension 6."""
    qu, ur, dr, le, er = z["qu"], z["ur"], z["dr"], z["le"], z["er"]

    def worst(x, on):                                                      # last axis: light, middle, heavy family
        if not on:
            return x
        y = x.copy()
        y[..., 0] = y[..., 1] = np.sqrt(np.abs(x[..., 0]) ** 2 + np.abs(x[..., 1]) ** 2)
        return y

    gst, wz = ck.GST, ck.W0
    mass0 = z["S"] * ck.MS
    gr = np.array([ck.grow("dd", max(m, ms)) for m in mass0])
    mass = mass0 * gr
    prop = mass0 * gr**2 / (mass**2 + ms**2)
    cl = (-(gst**2) * np.einsum("ijs,kls,s->ijkl", z["A"], z["B"], prop) / 2 + gst**2 * z["F"] / 2 / ck.MS) * ck.grow("QQQL", ms)
    t0 = np.einsum("ijkl,rs,tu->irjsktlu", cl, ck.EPS, ck.EPS)
    t = 0
    for perm, sign in PERMS:
        t = t + sign * t0.transpose(*[2 * a + b for a in perm for b in (0, 1)], 6, 7)
    t = t / 6
    k = 3 * (np.einsum("irjskalb,atbu->irjsktlu", t, ck.TT) + np.einsum("iajbktlu,arbs->irjsktlu", t, ck.TT))
    k = k / ck.inv_alpha(ms)[1] / 2 / np.pi * (0.5 / ms) * ck.four_fermi(ms, True)
    # the three quark slots on the mass states: isospin 1 columns carry two relative phases that the CKM matrix put in by hand does not fix
    g3 = np.einsum("irjsktlu,ix->xrjsktlu", k, qu)
    g3 = np.einsum("xrjsktlu,jy->xrysktlu", g3, qu)
    g3 = np.einsum("xrysktlu,kz->xrysztlu", g3, qu)
    dd = PHASES[:, :, None] * ck.CKM[None]                                 # (phase choice, family of the up state, down mass state)
    f0 = g3[0, 0, :, 1, :, 1, :, 0]                                        # u d d nu: (y', z', l)
    nuk = 2 * (np.einsum("py,pz,yzl->pl", dd[:, :, 0], dd[:, :, 1], f0) * wz["ud s"][0] + np.einsum("py,pz,yzl->pl", dd[:, :, 1], dd[:, :, 0], g3[0, 0, :, 1, :, 1, :, 0]) * wz["us d"][0]
               + np.einsum("px,py,xyl->pl", dd[:, :, 0], dd[:, :, 1], g3[:, 1, :, 1, 0, 0, :, 0]) * wz["ds u"][0])
    lim = {n: ck.HBAR / (ck.LIMIT[n][0] * ck.YEAR) for n in ck.LIMIT}
    ch = np.einsum("pyx,yl->pxl", dd, g3[0, 0, :, 1, 0, 0, :, 1]) @ le     # u d u e: (phase, down state, lepton)
    ch = np.sort(np.abs(ch), 0)[-1:]                                       # the largest over the phases
    c1, c2 = worst(ch[0, 0], amb_l), worst(ch[0, 1], amb_l)
    a5 = {"nu K+": nuk[np.argmax((np.abs(nuk) ** 2).sum(1))], "e+ pi0": 2 * c1[0] * wz["ud u"][0], "mu+ pi0": 2 * c1[1] * wz["ud u"][0], "mu+ K0": 2 * c2[1] * wz["us u"][0]}
    p5 = max(ck.rate(a5[n], n) / lim[n] for n in ck.LIMIT)
    a6 = {n: 0.0 for n in ck.LIMIT}
    for h, m in enumerate(mass):
        mu = max(m, ms)
        p = gst**2 * gr[h] / (m**2 + ms**2) * ck.four_fermi(mu, False)
        a = np.abs(np.einsum("ij,ix,jy->xy", z["A"][:, :, h], qu, qu)) @ np.abs(ck.CKM)
        e = worst(np.einsum("ue,ux,ey->xy", z["Ap"][:, :, h], ur, er).conj(), amb_l)
        c = p * ck.grow("QQue", mu)
        one = {n: np.zeros((2, 3), complex) for n in ck.LIMIT}
        one["e+ pi0"][1, 0] += c * a[0, 0] * e[0, 0] * wz["ud u"][1]
        one["mu+ pi0"][1, 1] += c * a[0, 0] * e[0, 1] * wz["ud u"][1]
        one["mu+ K0"][1, 1] += c * a[0, 1] * e[0, 1] * wz["us u"][1]
        b = np.einsum("ql,qx->xl", z["B"][:, :, h], qu)
        b = np.stack([np.abs(b), np.abs(ck.CKM).T @ np.abs(b)])
        r = worst(np.einsum("ud,ux,dy->xy", z["Bp"][:, :, h], ur, dr).conj(), amb_d)
        c = p * ck.grow("QLud", mu)
        one["nu K+"][0] += np.abs(c) * (np.abs(r[0, 0]) * b[1, 1] * abs(wz["ud s"][1]) + np.abs(r[0, 1]) * b[1, 0] * abs(wz["us d"][1]))
        tt = worst((z["B"][:, :, h].T @ qu[:, 0]) @ le, amb_l)
        one["e+ pi0"][0, 0] += c * r[0, 0] * tt[0] * wz["ud u"][1]
        one["mu+ pi0"][0, 1] += c * r[0, 0] * tt[1] * wz["ud u"][1]
        one["mu+ K0"][0, 1] += c * r[0, 1] * tt[1] * wz["us u"][1]
        for n in ck.LIMIT:
            a6[n] = a6[n] + np.abs(one[n])
    p6 = max(ck.rate(a6[n], n) / lim[n] for n in ck.LIMIT)
    return float(np.log10(max(p5, 1e-300))), float(np.log10(max(p6, 1e-300))), []


PHASES = np.exp(1j * np.array([(0, a, b) for a in np.arange(8) * np.pi / 4 for b in np.arange(8) * np.pi / 4]))
PERMS = [(p, round(np.linalg.det(np.eye(3)[list(p)]))) for p in itertools.permutations(range(3))]


class World:
    """Point -> every number and every check, with one m_S (grid to 10^13.8 GeV) for forces, dimension 5 and mu."""

    def __init__(self, cert, out, thr, top=13.8):
        self.z, self.names, self.w = lv.start(cert, "")
        root = Path(__file__).resolve().parents[1] / "data"
        u.DROP.update(r[0] for r in json.loads((root / "s551d_levers_zero_rule.json").read_text())["rows"] if r[5] == "zero")
        ck.FMS = 10 ** np.arange(3.4, top + 0.01, 0.2)
        self.fa = ck.base_grid(2) - u.thr_shift(thr)
        self.e, self.lms = ck.end_of(ck.XS)[:, None], np.log(ck.FMS)[None, :, None]
        self.b6 = {t: ck.TYPES[t][1] * np.array([ck.TYPES[t][0][2], ck.TYPES[t][0][1], ck.TYPES[t][0][0]]) for t in u.T6}
        self.fast, self.neu, self.mod = lv.Fast(cert, out), Neutral(cert, out, self.names, self.w, self.z), Moduli(self.z, self.names, True)
        self.cc, self.arg, self.by = {}, (cert, out, self.names, self.w, self.z), {7: (self.fast, self.neu)}

    def draw(self, law, dr):
        f, g = self.at_order(self.order)
        if (law, dr, self.order) not in self.cc:
            self.cc[law, dr, self.order] = f.coefs(law, dr), g.coefs(law, dr, f.nrows)
        return self.cc[law, dr, self.order]

    order = 7                                                              # total degree of the mass terms; 7 is the order of the zero, 8 to 10 only test how much the next terms move the numbers (tables complete to 10 for the masses and F, R; to 8 for A, A', B, B' of the proton and for the neutral sector)
    ORDERS = (7,)                                                          # orders whose mean the cost takes

    def at_order(self, k):
        if k not in self.by:
            self.by[k] = lv.Fast(*self.arg[:2], k, set(np.flatnonzero(self.z.v0 != 0).tolist())), Neutral(*self.arg, 8)
        return self.by[k]

    worst = True
    AMB = 1e-9                                                             # below this share of the third family the double-precision mixing of two light families is rounding

    def numbers(self, v, law, dr):
        a, b = self.draw(law, dr)
        old = ck.proton
        if self.worst:
            ck.proton = lambda zz: proton_worst(zz, zz["ye"][1] < self.AMB * zz["ye"][2], zz["yd"][1] < self.AMB * zz["yd"][2])
        try:
            o = self.at_order(self.order)[0].eval(v, a)
        finally:
            ck.proton = old
        o["Dirac eV"], o["seesaw eV"], o["four eV"] = self.at_order(self.order)[1].eval(v, b, *o["light L, H_u"])
        return o

    def total(self, f0, pairs):
        """s551d_checks.total, all pairs at once (the running of the pair masses is linear in ln m)."""
        lnm = np.concatenate([np.log(np.maximum(np.asarray(m, float), 1.0)) for m in pairs.values()])
        b = np.concatenate([np.repeat(self.b6[t][None], len(m), 0) for t, m in pairs.items()])
        fer = np.maximum(self.e - lnm, 0) @ b
        sca = np.maximum(self.e[:, None] - np.maximum(lnm[None, None], self.lms), 0) @ b
        return f0 - (2 / 3 * fer[:, None] + sca / 3) / 2 / np.pi

    def judge(self, o, skip=()):
        slow, ck.total = ck.total, self.total
        try:
            cost, items, info = lv.judge(o, self.fa, False)
        finally:
            ck.total = slow
        vi = info["violations"]
        nu = max(o["Dirac eV"], o["seesaw eV"][-1])
        vi["13 neutrinos"] = max(0.0, float(np.log10(nu / 0.5))) + max(0.0, float(np.log10(0.03 / max(nu, 1e-300))))
        vi["3 mu too small"] = max(0.0, 3.0 - info["log10 mu"])            # the charged higgsino: the floor of a colourless pair
        lg = lambda a, b: float(np.log10(max(a, 1e-300) / max(b, 1e-300)))  # noqa: E731
        up, dn, lep = o["yu"], o["yd"], o["ye"]
        mar = [lg(1e-7 * up[2], up[0]), lg(up[0], 1e-3 * up[2]), lg(up[1], 0.03 * up[2]), lg(1e-3 * up[2], dn[2]), lg(dn[2], 0.6 * up[2]), lg(0.1 * dn[2], lep[2]), lg(lep[2], 10 * dn[2]), o["need"] - 12.0, info["log10 mu"] - info["log10 m_S used"]]
        mar += [lg(nu, 0.4), lg(0.0375, nu), o["p6"]]
        vi["margin"] = sum(min(max(0.0, x + 0.1), 0.1) for x in mar)        # end points a tenth of a decade inside the windows
        cost += vi["margin"]
        items["13"] = bool(0.03 <= nu <= 0.5)
        items["3"] = bool(items["3"] and info["log10 mu"] >= 3)
        info["nu and (95,0) together, eV"] = [float(x) for x in o.get("four eV", [])]
        info["Dirac eV"], info["seesaw eV"] = o["Dirac eV"], [float(x) for x in o["seesaw eV"]]
        cost += vi["13 neutrinos"] + vi["3 mu too small"]
        for k in skip:
            cost -= vi[k] * (2 if k == "4-5 forces" else 1)
        return cost, items, info

    MARGIN = 0.03
    STRICT = False                                                         # neutrinos against oscillations (NuFIT 6.0, arXiv:2410.05380, normal ordering, m1 = 0) in place of the window 0.03 to 0.5 eV
    M3, M2 = 0.0501, 0.00865

    def smooth(self, o, skip=()):
        """Sum of squares of the violations, each window narrowed by MARGIN decades (forces: cut 0.5 - MARGIN), for the evolution strategy; below 1e-9 every check passes with that margin."""
        lg = lambda a, b: float(np.log10(max(a, 1e-300) / max(b, 1e-300)))  # noqa: E731
        g = self.MARGIN
        up, dn, lep = o["yu"], o["yd"], o["ye"]
        nu = max(o["Dirac eV"], o["seesaw eV"][-1], o["four eV"][-1])
        lms = np.log10(ck.FMS)
        p6 = {t: np.asarray(o[t], float) for t in u.T6}
        miss = np.abs(self.total(self.fa, p6)).max(2).min(0)
        need, lmu = float(o["need"]), lg(o["mu"], 1.0)
        fit = {"4-5": (np.maximum(miss - 0.5 + g, 0) / 0.3) ** 2 if "4-5" not in skip else 0 * lms, "3": np.maximum(lmu + g - lms, 0) ** 2 if "3" not in skip else 0 * lms, "6": np.maximum(need + g - lms, 0) ** 2 if "6" not in skip else 0 * lms}
        out = {"m_S": [float(sum(fit.values()).min())], "3": [3 + g - lmu], "6": [need + g - 12], "7": [float(o["p6"]) + g], "8": [g + max(np.log10(u.FLOOR[t] / p6[t].min()) for t in u.T6)],
               "9": [g + lg(0.4, up[2] * max(o["top weight"], 1e-300) ** 0.5)], "10": [g + lg(1e-7 * up[2], up[0]), g + lg(up[0], 1e-3 * up[2]), g + lg(up[1], 0.03 * up[2])], "11": [g + lg(1e-3 * up[2], dn[2]), g + lg(dn[2], 0.6 * up[2])],
               "12": [g + lg(0.1 * dn[2], lep[2]), g + lg(lep[2], 10 * dn[2])], "13": [g + lg(nu, 0.5), g + lg(0.03, o["seesaw eV"][-1])]}
        if self.STRICT:
            four = o["four eV"]
            out["13"] = [2 * abs(lg(four[3], self.M3)), 2 * abs(lg(four[2], self.M2)) if self.STRICT == "both" else lg(four[2], self.M2)]
        return out["m_S"][0] + sum(max(0.0, min(x, 30.0)) ** 2 for k, xs in out.items() if k != "m_S" and k not in skip for x in xs)

    def split(self, x):
        k = len(x) // 2
        return self.mod.basis @ (x[:k] + 1j * x[k:])

    def cost(self, x, law, dr, skip=()):
        v = self.mod.point(self.split(x), True)
        if v is None:
            return 1e3
        big = float(np.abs(v).max())
        pen = (10 * max(0.0, big - 0.48)) ** 2
        if big > 0.8:
            return 200 + pen
        try:
            f = 0.0
            for k in self.ORDERS:
                self.order = k
                f += self.smooth(self.numbers(v, law, dr), skip) / len(self.ORDERS)
            return float(f if f > 1e-9 else 0.0) + pen
        except np.linalg.LinAlgError:
            return 1e3
        finally:
            self.order = 7


KEYS = ("3", "4-5", "6", "7", "8", "9", "10", "11", "12", "13")


def bits(it):
    return "".join(str(int(it[k])) for k in KEYS)


def search(cert, out, thr, quote, dest, seconds="1800", laws="A0,B0,A1,B1,A2,B2,A3,B3", skip="", old="", evals="15000", strict="", orders="7"):
    w = World(cert, out, thr)
    w.STRICT, w.ORDERS = strict, tuple(int(x) for x in orders.split(","))
    skip = tuple(x for x in skip.split(";") if x)
    m = w.mod

    def coord(v):
        """Coordinates of a known point, and the branch it lies on."""
        x = np.r_[(m.basis.T @ np.log(np.abs(v[m.free]))), (m.basis.T @ np.angle(v[m.free]))]
        d = []
        for b in (1, -1):
            m.branch = b
            q = m.point(w.split(x))
            d.append(np.inf if q is None else np.linalg.norm(np.abs(q) - np.abs(np.where(w.z.v0 != 0, v, 0))))
        return x, 1 if d[0] <= d[1] else -1

    starts = {"stored point": w.z.v0} | {k: v for k, (_, v) in quoted(quote).items()}
    t0, res, rnd = time.time(), [], 0
    prev = json.loads(Path(old).read_text()) if old else []
    f0 = Path(dest)
    pairs = [(x[0], int(x[1:])) for x in laws.split(",")]
    while time.time() - t0 < float(seconds) and pairs:
        pairs = [p_ for p_ in pairs if not any((r["law"], r["draw"]) == p_ and r["cost"] == 0 for r in res)]
        for law, dr in pairs:
            rng = np.random.default_rng(79300 + 1000 * rnd + 10 * dr + (law == "B"))
            tags = ["end point 26", "end point 28", "end point 23", "A2", "stored point"]
            own = sorted([r for r in res + prev if (r["law"], r["draw"]) == (law, dr)], key=lambda r: r["cost"])[:1]
            mine = own if own and rnd % 3 == 0 else sorted(res + prev, key=lambda r: r["cost"])[:4]
            tag = tags[(rnd // 3) % 5] if (rnd % 3 == 2) or not mine else "a stored end point"
            if tag in starts:
                x0, m.branch = coord(starts[tag])
            else:
                r = mine[rng.integers(len(mine))]
                x0, m.branch = coord(np.array([complex(a, b) for a, b in r["v"]]))
            x0 = x0 + rng.normal(size=len(x0)) * (0.5 if rnd else 0.05)
            x, f, n = cma(lambda x, law=law, dr=dr: w.cost(x, law, dr, skip), x0, 0.6 if tag in starts else 0.3, int(evals), rng)
            v = m.point(w.split(x))
            _, it, info = w.judge(w.numbers(v, law, dr))
            res.append({"law": law, "draw": dr, "start": tag, "cost": f, "evaluations": n, "items": it, "numbers": info, "v": [[c_.real, c_.imag] for c_ in v], "vevs": {w.names[i]: float(abs(v[i])) for i in m.on}, "residual": float(np.linalg.norm(w.z.res(v)))})
            say(round(time.time() - t0), law, dr, tag, "cost", round(f, 3), n, bits(it), sum(it.values()), "miss", round(info["miss at the m_S used"], 2), "mS", round(info["log10 m_S used"], 1), "need", round(info["need"], 1), "mu", round(info["log10 mu"], 1), "p6", round(info["p6"], 1),
                "nu", f"{info['Dirac eV']:.1e} {info['seesaw eV'][-1]:.1e}", "viol", {k[:9]: round(x_, 2) for k, x_ in info["violations"].items() if x_ > 0})
            f0.write_text(json.dumps(res, default=float) + "\n")
            if time.time() - t0 > float(seconds) or f == 0 and not laws.count(","):
                break
        rnd += 1


def refine(z, v, digits=60):
    """Newton in multiprecision on (F, D) with the Jacobian in double precision, until every equation is below 1e-25 of the sum of the moduli of its terms. Returns the point, V, the worst relative residual."""
    import mpmath as mp

    x, _ = z.certify(v, rounds=60)
    mp.mp.dps = digits
    on = set(np.flatnonzero(z.v0 != 0).tolist())
    x = [t if i in on else mp.mpc(0) for i, t in enumerate(x)]
    _, dt, rt, pot = z.potential(x)
    f, sz = [mp.mpc(0)] * N, [mp.mpf(0)] * N
    for m, zc in z.w_mp.items():
        for i in set(m):
            t = zc * m.count(i)
            r = list(m)
            r.remove(i)
            for k in r:
                t *= x[k]
            f[i] += t
            sz[i] += abs(t)
    rel = max(abs(a) / b for a, b in zip(f, sz, strict=True) if b > 0)
    return x, float(pot), float(rel), float(max(abs(t) for t in dt)), float(max([abs(t) for t in rt] or [0]))


def certify(cert, out, thr, src, dest, which="", draws="4"):
    """40-digit check of stored end points: zero of W as stored (60 digits), all masses, neutral states and checks by s551d_checks.count, at its own draw."""
    import mpmath as mp

    w = World(cert, out, thr)
    cnt = u.Count(cert, out)
    rows = json.loads(Path(src).read_text())
    idx = [int(k) for k in which.split(",")] if which else range(len(rows))
    res = []
    for k in idx:
        r = rows[k]
        v = np.array([complex(a, b) for a, b in r["v"]])
        x, pot, rel, dmax, rmax = refine(w.z, v)
        xd = np.array([complex(t) for t in x])
        law, dr = r["law"], r["draw"]
        o = cnt.run(x, 1, dr, law, True)
        c = o["consistent"]
        fd = w.numbers(xd, law, dr)
        of = {t: np.array(o[t]) * s.MS for t in u.T6} | {"octet": fd["octet"], "W3": fd["W3"], "need": o["need"], "mu": o["mu GeV"], "p6": c["p6"], "yu": np.array(o["yu"]), "yd": np.array(o["yd"]), "ye": np.array(o["ye"]), "top weight": o["top weight"],
                                                         "Dirac eV": c["Dirac eV"], "seesaw eV": [0.0, 0.0, 0.0, *c["nu eV"]][-3:]}
        cost, it, info = w.judge(of)
        _, itd, infod = w.judge(fd)
        mp.mp.dps = 60
        row = {"law": law, "draw": dr, "V (W as stored, 60 digits)": pot, "worst equation over the sum of its moduli": rel, "largest |D|, |hidden root D|": [dmax, rmax], "moved": float(np.linalg.norm(xd - v)), "largest vev": float(np.abs(xd).max()), "fields on": int((np.abs(xd) > 0).sum()),
               "items in 40 digits": it, "passed of 3 to 13": int(sum(it.values())), "items in double precision": itd, "numbers": info, "numbers in double precision": infod, "N without mass": c["N without mass"], "least singular values of the N masses (GeV)": c["least singular values of the N masses (GeV)"],
               "Dirac eV, all": c["Dirac eV, all"], "yu": o["yu"], "yd": o["yd"], "ye": o["ye"], "top weight": o["top weight"], "pairs log10 GeV": {t: np.round(np.log10(np.maximum(of[t], 1e-300)), 3).tolist() for t in u.T6}, "mu GeV": o["mu GeV"],
               "vevs": {w.names[i]: float(abs(xd[i])) for i in w.mod.on}, "v (re, im)": [[mp.nstr(mp.re(t), 58), mp.nstr(mp.im(t), 58)] for t in x]}
        res.append(row)
        say(k, law, dr, "V", f"{pot:.1e}", "rel", f"{rel:.1e}", "D", f"{dmax:.0e}", "40 digits", bits(it), "double", bits(itd), "miss", round(info["miss at the m_S used"], 3), "mS", round(info["log10 m_S used"], 1), "need", round(info["need"], 2), "mu", round(info["log10 mu"], 2), "p6", round(info["p6"], 2),
            "Dirac", c["Dirac eV, all"], "seesaw", c["nu eV"], "N0", c["N without mass"], [f"{t:.1e}" for t in c["least singular values of the N masses (GeV)"]])
        Path(dest).write_text(json.dumps(res, default=float) + "\n")


NAMES = {"3": "mu", "4-5": "forces", "6": "proton dim 5", "7": "proton dim 6", "8": "pairs", "9": "top", "10": "up, charm", "11": "bottom", "12": "tau", "13": "neutrinos"}


def by_hand(w, o):
    """The same numbers with octet and W3 put by hand (two more chosen numbers): the pair of masses, 1e3.5 to 1e14.5 GeV, to a quarter decade, with the least miss for one m_S at least what dimension 5 and mu ask."""
    f = w.total(w.fa, {t: o[t] for t in ("Q", "d", "e", "L")})
    lo = max(o["need"], np.log10(max(o["mu"], 1e-300)))
    j = np.flatnonzero(np.log10(ck.FMS) >= lo - 1e-9)[::2]
    if not len(j):
        j = np.array([len(ck.FMS) - 1])
    best = (9e9, 0, 0)
    for step in (1.0, 0.25):
        g8, g3 = (np.arange(3.5, 14.6, 1.0),) * 2 if step == 1 else (np.arange(best[i] - 0.75, best[i] + 0.76, 0.25) for i in (1, 2))
        fc, zero = f[::4][:, j], np.zeros_like(f)
        s3 = np.array([w.total(zero, {"W3": [10.0**a]})[::4][:, j] for a in g3])
        for a in g8:
            m = np.abs(fc[None] + w.total(zero, {"octet": [10.0**a]})[::4][:, j][None] + s3).max(3).min((1, 2))
            k = int(np.argmin(m))
            if m[k] < best[0]:
                best = (float(m[k]), a, g3[k])
    q = dict(o)
    q["octet"], q["W3"] = np.array([10.0 ** best[1]]), np.array([10.0 ** best[2]])
    return q, best


def draws(cert, out, thr, src, dest, n="40", which=""):
    """At fixed points, n draws of the mass coefficients per law: which checks pass, by name, with every mass generated (3 chosen numbers) and with octet and W3 by hand (5 chosen)."""
    w = World(cert, out, thr)
    n = int(n)
    if "quoted" in Path(src).name:
        pts = {k: v for k, (_, v) in quoted(src).items()} | {"stored point": w.z.v0}
    else:
        pts = {f"{k}: law {r['law']} draw {r['draw']}": np.array([complex(float(a), float(b)) for a, b in (r.get("v (re, im)") or r["v"])]) for k, r in enumerate(json.loads(Path(src).read_text()))}
    res = {"items": NAMES, "draws per law": n, "phases and light mixings of the proton rate": "main: as s551d_checks (those of the singular value routine); 'worst': the worst case", "points": {}}
    for tag, v in pts.items():
        if which and not any(x in tag for x in which.split(";")):
            continue
        per = []
        for law in ("A", "B"):
            for dr in range(n):
                rec = {"law": law, "draw": dr}
                for mode in (False, True):
                    w.worst = mode
                    o = w.numbers(v, law, dr)
                    _, it, info = w.judge(o)
                    q, h = by_hand(w, o)
                    _, ih, inh = w.judge(q)
                    k = "worst" if mode else "main"
                    rec[k] = {"generated": bits(it), "octet and W3 by hand": bits(ih), "miss": info["miss at the m_S used"], "miss by hand": h[0], "octet, W3 by hand (log10 GeV)": [float(h[1]), float(h[2])], "log10 m_S": info["log10 m_S used"], "need": info["need"], "log10 mu": info["log10 mu"],
                              "p6": info["p6"], "Dirac eV": info["Dirac eV"], "seesaw eV": info["seesaw eV"][-1], "up/top": float(o["yu"][0] / o["yu"][2]), "bottom/top": float(o["yd"][2] / o["yu"][2]), "tau/bottom": float(o["ye"][2] / o["yd"][2])}
                per.append(rec)
        summ = {}
        for k in ("main", "worst"):
            for form in ("generated", "octet and W3 by hand"):
                b = np.array([[c == "1" for c in p[k][form]] for p in per])
                tot = b[:, [1]].sum(1) * 0 + b.sum(1)
                pat, cnt = np.unique([p[k][form] for p in per], return_counts=True)
                summ[f"{k}, {form}"] = {"chosen numbers": 3 if form == "generated" else 5, "share of draws in which each check passes": {NAMES[x]: float(b[:, i].mean()) for i, x in enumerate(KEYS)},
                                        "checks of 13 passed (2 structural, forces once): share of draws": {str(int(c) + 2): float((tot == c).mean()) for c in np.unique(tot)[::-1]},
                                        "patterns, most common first: fails; share": [[[NAMES[KEYS[i]] for i, c in enumerate(pat[a]) if c == "0"], float(cnt[a] / len(per))] for a in np.argsort(-cnt)[:6]],
                                        "share: all of 3 to 13": float((tot == 10).mean()), "share: forces, mu, both proton checks and up together": float(b[:, [0, 1, 2, 3, 6]].all(1).mean())}
        res["points"][tag] = {"summary": summ, "by draw": per}
        say(tag, json.dumps({k: [x["checks of 13 passed (2 structural, forces once): share of draws"], x["share of draws in which each check passes"], x["patterns, most common first: fails; share"][:2]] for k, x in summ.items()}))
        Path(dest).write_text(json.dumps(res, default=float) + "\n")


def explore(cert, out, thr, dest, seconds="1200", law="B1", evals="4000", skip="", seed="1"):
    """Many short runs from random moduli (ln |v| spread 3), one draw: basins of the zero set, not neighbours of the known points. End points are written in the format of search."""
    w = World(cert, out, thr)
    m, rng, t0, res = w.mod, np.random.default_rng(int(seed)), time.time(), []
    lw, dr = law[0], int(law[1:])
    skip = tuple(x for x in skip.split(";") if x)
    k = m.basis.shape[1]
    while time.time() - t0 < float(seconds):
        m.branch = 1 if rng.uniform() < 0.5 else -1
        cand = []
        for _ in range(150):
            x = np.r_[rng.normal(size=k) * 3, rng.uniform(-np.pi, np.pi, k)]
            cand.append((w.cost(x, lw, dr, skip), rng.uniform(), x))
        x0 = min(cand)[2]
        x, f, n = cma(lambda x: w.cost(x, lw, dr, skip), x0, 1.0, int(evals), rng, patience=80)
        v = m.point(w.split(x))
        if v is None or f > 150:
            continue
        _, it, info = w.judge(w.numbers(v, lw, dr))
        res.append({"law": lw, "draw": dr, "start": "random", "branch": m.branch, "cost": f, "evaluations": n, "items": it, "numbers": info, "v": [[c_.real, c_.imag] for c_ in v], "vevs": {w.names[i]: float(abs(v[i])) for i in m.on}, "residual": float(np.linalg.norm(w.z.res(v)))})
        o = w.numbers(v, lw, dr)
        say(round(time.time() - t0), "start", round(min(cand)[0], 1), "cost", round(f, 3), n, bits(it), "miss", round(info["miss at the m_S used"], 2), "mS", round(info["log10 m_S used"], 1), "need", round(info["need"], 1), "mu", round(info["log10 mu"], 1), "p6", round(info["p6"], 1), "nu", f"{info['Dirac eV']:.0e} {info['seesaw eV'][-1]:.0e}",
            "Q", round(float(np.log10(o["Q"][0])), 1), "oct", round(float(np.log10(o["octet"][0])), 1), "d", np.round(np.log10(o["d"][:4]), 1).tolist(), "L", np.round(np.log10(o["L"][:4]), 1).tolist())
        Path(dest).write_text(json.dumps(res, default=float) + "\n")


def beyond(cert, out, src, dest, k="0"):
    """W of degree 8, 9 and 10 restricted to the 34 fields at a stored point: does the zero continue with all of them nonzero? A zero of degree 7 continues to first order in the new terms only if d(W restricted) vanishes along the ten complex flat directions."""
    z, names, _ = lv.start(cert, "")
    f = np.load(Path(out) / "w_terms.npz", allow_pickle=True)
    r = json.loads(Path(src).read_text())[int(k)]
    v = np.array([complex(float(a), float(b)) for a, b in r["v (re, im)"]])
    on = np.flatnonzero(v)
    m, best = Moduli(z, names, True), None
    x0 = np.log(v[m.free])
    for b in (1, -1):
        m.branch = b
        p = m.point(x0)
        if p is not None and (best is None or np.linalg.norm(p - v) < best[0]):
            best = (np.linalg.norm(p - v), b)
    m.branch, h = best[1], 1e-5
    tan = np.array([(np.log(m.point(x0 + h * m.basis[:, a])[on] / v[on]) - np.log(m.point(x0 - h * m.basis[:, a])[on] / v[on])) / 2 / h for a in range(m.basis.shape[1])])
    # the D-flat scaling mixes real and imaginary parts; monomials of W are neutral, so their logarithmic derivative is that of the complex moduli
    at = {i: a for a, i in enumerate(on.tolist())}
    res = {"point": [r["law"], r["draw"]], "orders": {}}
    rng, acc, gg = np.random.default_rng(80), [], []
    for d in (8, 9, 10):
        rows = [t for t in f[f"p{d}"].tolist() if all(i in at for i in t)]
        n = np.zeros((len(rows), len(on)))
        for a, t in enumerate(rows):
            for i in t:
                n[a, at[i]] += 1
        val = np.array([np.prod(v[t]) for t in rows])
        g = n @ tan.T
        acc += list(val * rng.uniform(0.5, 1.5, len(rows)) * np.exp(2j * np.pi * rng.uniform(size=len(rows))))
        gg += list(g)
        fmax = np.abs(np.array(acc) @ np.array(gg))
        res["orders"][d] = {"terms of W with all fields on": [{"fields": [names[i] for i in t], "|monomial|": float(abs(x))} for t, x in zip(rows, val, strict=True)], "rank of the log gradients of these monomials along the ten flat directions, this order": int(np.linalg.matrix_rank(g, 1e-6)),
                            "rank, orders 8 to this": int(np.linalg.matrix_rank(np.array(gg), 1e-6)), "terms, orders 8 to this": len(gg), "|dW / d ln modulus| largest, orders 8 to this, coefficients of size 0.5 to 1.5": float(fmax.max())}
        say(d, {k_: x for k_, x in res["orders"][d].items() if k_[:5] != "terms" or k_[5] == ","})
    Path(dest).write_text(json.dumps(res, indent=1) + "\n")


def known(cert, out, thr, src, dest, k="0"):
    """No draw: the mass terms on the support to degree 7 by status of the coefficient (exact, computed, unknown), and the masses that survive at a stored point when every unknown coefficient is zero, against 80 fillings of the unknown ones."""
    w = World(cert, out, thr)
    r = json.loads(Path(src).read_text())[int(k)]
    v = np.array([complex(float(a), float(b)) for a, b in (r.get("v (re, im)") or r["v"])])
    f, on = w.fast, set(np.flatnonzero(v).tolist())
    a, b = f.coefs("A", 0)
    unknown, unk2 = np.isnan(f.fix), np.isnan(f.fix2)
    unknown[f.c6] = False
    table = {}
    for i, nm in enumerate(f.nm):
        fields = [w.names[q] for q in f.pos[i] if q != N]
        if {q for q in f.pos[i].tolist() if q != N} <= on:
            table.setdefault(nm, []).append({"entry": f.ent[i], "fields": fields, "coefficient": "unknown" if unknown[i] else float(a[i].real), "|product of vevs|": float(abs(np.prod([v[q] for q in f.pos[i] if q != N])))})
    lg = lambda x: [round(float(np.log10(max(t, 1e-60))), 3) for t in np.atleast_1d(x)]  # noqa: E731
    tags = ("Q", "d", "e", "L", "octet", "W3", "mu", "yu", "yd", "ye", "top weight")
    zero = f.eval(v, (np.where(unknown, 0, a), np.where(unk2, 0, b)))
    runs = [f.eval(v, f.coefs(law, dr)) for law in "AB" for dr in range(40)]
    res = {"terms on the support, degree at most 7": {n: {"exact or computed": sum(t["coefficient"] != "unknown" for t in x), "unknown": sum(t["coefficient"] == "unknown" for t in x)} for n, x in table.items()}, "terms": table,
           "log10 (GeV for masses) with every unknown coefficient zero": {t: lg(zero[t]) for t in tags}, "log10, least and largest over 80 fillings": {t: [lg(np.min([o[t] for o in runs], 0)), lg(np.max([o[t] for o in runs], 0))] for t in tags}}
    Path(dest).write_text(json.dumps(res, default=float) + "\n")
    print(json.dumps({q: x for q, x in res.items() if q != "terms"}, indent=1, default=float))
    for n in ("yu", "yd", "ye", "MQ", "Moctet", "MW3", "ML"):
        for t in table.get(n, []):
            print(n, t["entry"], " ".join(t["fields"]), t["coefficient"], f"{t['|product of vevs|']:.1e}")


def orders(cert, out, thr, src, dest, n="0"):
    """At stored points, the checks with the mass terms up to total degree 7 (the order of the zero), 8, 9 and 10, own draw (and n more per law)."""
    w = World(cert, out, thr)
    res = []
    for r in json.loads(Path(src).read_text()):
        v = np.array([complex(float(a), float(b)) for a, b in (r.get("v (re, im)") or r["v"])])
        dd = [(r["law"], r["draw"])] + [(a, b) for a in "AB" for b in range(int(n)) if (a, b) != (r["law"], r["draw"])]
        rec = {"law": r["law"], "draw": r["draw"], "orders": {}}
        for k in (7, 8, 9, 10):
            w.order = k
            rec["orders"][k] = []
            for law, dr in dd:
                o = w.numbers(v, law, dr)
                _, it, info = w.judge(o)
                rec["orders"][k].append({"law": law, "draw": dr, "items": bits(it), "miss": info["miss at the m_S used"], "log10 m_S": info["log10 m_S used"], "need": info["need"], "log10 mu": info["log10 mu"], "p6": info["p6"], "Dirac eV": info["Dirac eV"], "seesaw eV": info["seesaw eV"], "yu": o["yu"].tolist(), "yd": o["yd"].tolist(), "ye": o["ye"].tolist()})
            z = rec["orders"][k][0]
            say(r["law"], r["draw"], "order", k, z["items"], "miss", round(z["miss"], 3), "need", round(z["need"], 2), "mu", round(z["log10 mu"], 1), "p6", round(z["p6"], 1), *[f"{a:.1e}" for a in [z["Dirac eV"], *z["seesaw eV"]]], "yuk", *[f"{a:.1e}" for a in z["yu"] + z["yd"] + z["ye"]])
        w.order = 7
        res.append(rec)
        Path(dest).write_text(json.dumps(res, default=float) + "\n")


# running Yukawas of the Standard Model at 10 TeV, S. Antusch and V. Maurer, arXiv:1306.6879, table 1
SEEN = {"u": 5.7e-6, "c": 2.776e-3, "t": 0.7894, "d": 1.223e-5, "s": 2.42e-4, "b": 1.224e-2, "e": 2.8782e-6, "mu": 6.0761e-4, "tau": 1.0329e-2}


def fermions(cert, out, src, dest, k="0", draws_="3"):
    """The nine charged fermions at one stored point, 80 digits, with all terms of total degree up to 7 (consistent), 8, 9 and 10; and the rank of the three light Yukawa matrices at generic vevs of the support."""
    import mpmath as mp

    c, _, _, _, rows, shape, par, _, keep, _, deg, exact = s.load_tensors(cert, out)
    root = Path(__file__).resolve().parents[1] / "data"
    keep = keep.copy()
    keep[[r[0] for r in json.loads((root / "s551d_levers_zero_rule.json").read_text())["rows"] if r[5] == "zero"]] = False
    r = json.loads(Path(src).read_text())[int(k)]
    mp.mp.dps = 80
    x = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in r["v (re, im)"]]
    on = {i for i, t in enumerate(x) if t != 0}
    top = [int(np.unravel_index(e, shape["yu"])[2]) for a, (n, e, q, _fl, _row) in enumerate(rows) if n == "yu" and q == 0 and abs(np.nan_to_num(exact[a])) > 1e-9][0]
    c6 = [a for a, w in enumerate(rows) if w[0] in ("Moctet", "MW3") and tuple(w[4]) == u.IB]
    sel = [a for a in range(len(rows)) if keep[a] and set(rows[a][4]) <= on and not (deg[a] <= 4 and not abs(np.nan_to_num(exact[a])) > 1e-9)]
    say("terms on the support", len(sel), {n: {int(d): int(sum(1 for a in sel if rows[a][0] == n and deg[a] == d)) for d in range(3, 11)} for n in ("yu", "yd", "ye")})
    names = ("u", "c", "t", "d", "s", "b", "e", "mu", "tau")

    def run(vev, seed, law, tot):
        rng = np.random.default_rng(seed)
        u1, ph = rng.uniform(0, 1, len(rows)), rng.uniform(0, 2 * np.pi, len(rows))
        md = 0.5 + u1 if law == "A" else 3.0 ** (2 * u1 - 1)
        ten = {t: np.full(shape[t], mp.mpc(0), dtype=object) for t in shape}
        for a in sel:
            if deg[a] > tot:
                continue
            co = mp.mpf(float(exact[a])) if deg[a] <= 4 else mp.mpf(lv.C6) if a in c6 else mp.mpc(md[a] * np.cos(ph[a]), md[a] * np.sin(ph[a]))
            for i in rows[a][4]:
                co = co * vev[i]
            ten[rows[a][0]][np.unravel_index(rows[a][1], shape[rows[a][0]])] += co
        o = s.numbers(ten, par, top, 1e-30)
        return dict(zip(names, [*o["yu"], *o["yd"], *o["ye"]], strict=True)) | {"mu GeV": o["mu GeV"], "top weight": o["top weight"], "octet GeV": o["octet"][0] * s.MS, "lightest pair GeV": min(min(o[t]) for t in u.T6) * s.MS}

    res = {"point": [r["law"], r["draw"]], "measured Yukawas of the SM at 10 TeV, arXiv:1306.6879 table 1": SEEN, "orders": {}}
    dr = r["draw"]
    for tot in (7, 8, 9, 10):
        ow = run(x, 7740 + dr, r["law"], tot)
        ot = [run(x, 7740 + q, law, tot) for law in ("A", "B") for q in range(int(draws_)) if (law, q) != (r["law"], dr)]
        gen = [mp.mpc(*(np.random.default_rng(5 + i).uniform(0.3, 1.0, 2))) if i in on else mp.mpc(0) for i in range(len(x))]
        g = run(gen, 11, "A", tot)
        rank = {n: int(sum(g[q] > 1e-28 * g[z[2]] for q in z)) for n, z in (("up", names[:3]), ("down", names[3:6]), ("charged leptons", names[6:]))}
        res["orders"][str(tot)] = {"own draw": ow, "other draws, least and largest": {q: [min(o[q] for o in ot), max(o[q] for o in ot)] for q in ow}, "rank at generic vevs of the support": rank}
        say(tot, {q: f"{float(z):.1e}" for q, z in ow.items()}, rank)
        Path(dest).write_text(json.dumps(res, indent=1, default=float) + "\n")


def sensitivity(cert, out, thr, src, dest, k="0"):
    """Derivatives of the checked quantities along the 20 real moduli at a stored point (rank, singular values), the forces against m_S, and each window in units of the moduli."""
    w = World(cert, out, thr)
    r = json.loads(Path(src).read_text())[int(k)]
    v = np.array([complex(float(a), float(b)) for a, b in (r.get("v (re, im)") or r["v"])])
    law, dr = r["law"], r["draw"]
    lms = np.log10(ck.FMS)

    def q_(vv):
        o = w.numbers(vv, law, dr)
        f = w.total(w.fa, {t: o[t] for t in u.T6})
        j = int(np.argmin(np.abs(lms - r["numbers"]["log10 m_S used"])))
        g = np.abs(f[:, j]).max(1)
        fj = f[int(np.argmin(g)), j]
        return np.array([np.log10(o["mu"]), fj @ [1, 0, 0], fj @ [0, 1, 0], fj @ [0, 0, 1], o["need"], o["p6"], np.log10(o["yu"][0]), np.log10(o["yu"][1]), np.log10(o["yd"][2]), np.log10(o["ye"][2]), np.log10(o["seesaw eV"][-1]), np.log10(o["Dirac eV"])]), o, f

    lab = ["log10 mu", "force Y", "force 2", "force 3", "dimension 5: log10 m_S needed", "dimension 6: log10 rate", "log10 up", "log10 charm", "log10 bottom", "log10 tau", "log10 seesaw nu3", "log10 Dirac"]
    q0, o0, f0 = q_(v)
    lv.set_off(w.z, np.flatnonzero(v == 0))
    # moduli as in the search: ten complex combinations of ln(free vevs)
    m = w.mod
    x0 = np.log(v[m.free])
    d = []
    best = None
    for b in (1, -1):
        m.branch = b
        p = m.point(x0)
        if p is not None and (best is None or np.linalg.norm(p - v) < best[0]):
            best = (np.linalg.norm(p - v), b)
    m.branch = best[1]
    h = 1e-4
    for a in range(m.basis.shape[1]):
        for z in (1.0, 1j):
            d.append((q_(m.point(x0 + h * z * m.basis[:, a]))[0] - q_(m.point(x0 - h * z * m.basis[:, a]))[0]) / 2 / h)
    d = np.array(d).T                                                      # (quantities, 20)
    sv = np.linalg.svd(d, compute_uv=False)
    miss = np.abs(f0).max(2).min(0)
    res = {"point": [law, dr], "branch, distance of the closed form": [best[1], float(best[0])], "quantities": dict(zip(lab, q0.tolist(), strict=True)), "rank of the 12 quantities along the 20 real moduli (singular values above 1e-6 of the largest)": int((sv > 1e-6 * sv[0]).sum()), "singular values": sv.tolist(),
           "length of each gradient (change per e-fold of a modulus)": dict(zip(lab, np.linalg.norm(d, axis=1).tolist(), strict=True)), "moduli with gradient, real parts (sizes) and imaginary parts (phases): norm of each column": [np.linalg.norm(d[:, 0::2], axis=0).tolist(), np.linalg.norm(d[:, 1::2], axis=0).tolist()],
           "least miss at each m_S (log10 GeV)": {f"{a:.1f}": float(b) for a, b in zip(lms, miss, strict=True)}, "m_S window with miss at most 0.5 and at least what dimension 5 and mu ask": [f"{a:.1f}" for a, b in zip(lms, miss, strict=True) if b <= 0.5 and a >= max(o0["need"], np.log10(o0["mu"])) - 1e-9],
           "vevs below 1e-3": {w.names[i]: float(abs(v[i])) for i in m.on if abs(v[i]) < 1e-3}}
    # random displacements of all moduli: how far until a check fails
    rng = np.random.default_rng(7930)
    share = {}
    for size in (0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
        ok = []
        for _ in range(150):
            e = rng.normal(size=20)
            e *= size / np.linalg.norm(e)
            p = m.point(x0 + m.basis @ (e[:10] + 1j * e[10:]))
            ok.append(p is not None and sum(w.judge(w.numbers(p, law, dr))[1].values()) == 10)
        share[str(size)] = float(np.mean(ok))
    res["share of random displacements (length in e-folds over the 20 moduli) that still pass 3 to 13"] = share
    Path(dest).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


def relations(cert, quote, dest):
    """The eleven F equations of the support as monomials, the relations that follow from them, checked at the known points of the same support, and the D cone (linear programs in |v|^2)."""
    from scipy.optimize import linprog

    z, names, _ = lv.start(cert, "")
    m = Moduli(z, names)
    p = {n: i for i, n in enumerate(names)}
    pts = {"stored point": z.v0} | {k: v for k, (_, v) in quoted(quote).items() if (np.delete(v, m.on) == 0).all()}
    status = {3: "exact", 4: "exact", 5: "computed", 6: "drawn", 7: "drawn"}
    res = {"equations (field that is off: terms [degree of W, coefficient modulus, status, vevs])": {names[i]: [[len(k) + 1, abs(co), status[len(k) + 1], [names[a] for a in k]] for co, k in ts] for i, ts in m.eq.items()}}
    co = lambda off, *vs: next(c_ for c_, k in m.eq[p[off]] if sorted(k) == sorted(p[x] for x in vs))  # noqa: E731
    c0, l1, l2 = co("(58, 0)", "(2, 0)", "(9, 0)", "(33, 1)", "(33, 1)", "(111, 0)", "(123, 0)"), co("(58, 0)", "(2, 0)", "(61, 1)", "(73, 0)", "(79, 0)", "(123, 0)", "(131, 0)"), co("(58, 0)", "(3, 0)", "(61, 1)", "(72, 0)", "(79, 0)", "(123, 0)", "(131, 0)")
    a0, a1 = co("(110, 0)", "(2, 0)", "(73, 0)"), co("(110, 0)", "(3, 0)", "(72, 0)")
    k79 = -c0 / (l2 - l1 * a1 / a0)
    e1, e2, e3, e4 = co("(28, 1)", "(2, 0)", "(48, 0)", "(73, 0)", "(80, 0)"), co("(28, 1)", "(3, 0)", "(48, 0)", "(72, 0)", "(80, 0)"), co("(28, 1)", "(0, 2)", "(2, 0)", "(31, 1)", "(33, 1)", "(123, 0)"), co("(28, 1)", "(2, 0)", "(33, 1)", "(80, 0)", "(91, 0)", "(94, 0)")
    k48 = e2 - e1 * a1 / a0
    chk = {}
    for tag, v in pts.items():
        g = lambda *n, v=v: np.prod([v[p[x]] for x in n])  # noqa: E731
        up = g("(54, 0)", "(79, 0)", "(131, 0)")
        up2 = k79 * g("(54, 0)", "(9, 0)", "(33, 1)", "(33, 1)", "(2, 0)", "(111, 0)") / g("(61, 1)", "(3, 0)", "(72, 0)")
        x = e3 * g("(0, 2)", "(31, 1)", "(123, 0)") + e4 * g("(80, 0)", "(91, 0)", "(94, 0)")
        chk[tag] = {"(54)(79)(131) / its value from (9)(33)^2 minus 1": float(abs(up / up2 - 1)), "(3)(72)(48)(80) k + (2)(33) X, over the first term": float(abs(1 + g("(2, 0)", "(33, 1)") * x / (k48 * g("(3, 0)", "(72, 0)", "(48, 0)", "(80, 0)")))),
                    "|X| over the sum of its two moduli (1 = no cancellation)": float(abs(x) / (abs(e3 * g("(0, 2)", "(31, 1)", "(123, 0)")) + abs(e4 * g("(80, 0)", "(91, 0)", "(94, 0)")))),
                    "mu monomial / (Lb Lc (35) / ((2)(61)(80)(94))) minus 1": float(abs(g("(3, 0)", "(35, 1)", "(64, 0)", "(65, 0)", "(131, 0)") * g("(2, 0)", "(61, 1)", "(80, 0)", "(94, 0)") / (g("(61, 1)", "(64, 0)", "(94, 0)", "(131, 0)") * g("(2, 0)", "(3, 0)", "(65, 0)", "(80, 0)") * g("(35, 1)")) - 1))}
    res["constants"] = {"up: (54)(79)(131) = K (54)(9)(33)^2 (2)(111) / ((61)(3)(72)), |K| (drawn, degree 7)": abs(k79), "k of the (28,1) equation (computed, degree 5)": abs(k48), "coefficients inside X (drawn, degree 6)": [abs(e3), abs(e4)]}
    res["relations at the known points"] = chk
    a, b = m.qt[m.on].T, m.xt
    lp = lambda c_, ub: linprog(c_, A_eq=a, b_eq=b, bounds=[(0, x) for x in ub], method="highs")  # noqa: E731
    cone = {}
    for bound in (0.5, 0.6):
        for k, i in enumerate(m.on):
            c_ = np.zeros(len(m.on))
            c_[k] = 1
            r = lp(c_, np.full(len(m.on), bound**2))
            if r.fun > 1e-12:
                cone.setdefault(f"largest vev {bound}", {})[names[i]] = float(np.sqrt(r.fun))
    res["D cone: fields of the support that cannot vanish, least |vev|"] = cone
    res["least sum of |v|^2"] = float(lp(np.ones(len(m.on)), np.full(len(m.on), 0.25)).fun)
    Path(dest).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps({k: v for k, v in res.items() if not k.startswith("equations")}, indent=1))


def flat(cert, quote, dest):
    z, names, _ = lv.start(cert, "")
    res = {}
    cases = {"stored point": z.v0} | {k: v for k, (_, v) in quoted(quote).items()}
    for tag, v in cases.items():
        live = np.flatnonzero(v != 0)
        lr = np.r_[live, N + live]
        lv.set_off(z, np.flatnonzero(v == 0))
        g = z.gauge(v)
        gin = g.copy()
        gin[:, np.setdiff1d(np.arange(2 * N), lr)] = 0
        h = z.fh(v)[1]
        sv = np.linalg.svd(z.jac(v)[:, lr], compute_uv=False)
        rk, null = int((sv > 1e-12).sum()), len(lr) - int((sv > 1e-12).sum())
        gf, gi = int(np.linalg.matrix_rank(g, 1e-9)), int(np.linalg.matrix_rank(gin, 1e-9))
        hs, ha = np.linalg.svd(h[:, live], compute_uv=False), np.linalg.svd(h, compute_uv=False)
        root = z.roots[0]
        res[tag] = {"fields on": len(live), "broken generators, all fields": gf, "of them moving fields of the support": gi, "rank of the F equations on the support (complex)": int((hs > 1e-12).sum()), "least non-zero, largest zero singular value": [float(hs[hs > 1e-12].min()), float(hs[hs <= 1e-12].max(initial=0))],
                    "real null directions of (F, D) on the support": null, "rank": rk, "flat real directions, gauge ones inside the support removed": null - gi, "the subtraction of s551d_unify.local (all broken generators)": null - gf,
                    "all 62 fields free: rank of the second derivatives of W": int((ha > 1e-12).sum()), "all 62 fields free: complex flat directions": N - int((ha > 1e-12).sum()) - gf,
                    "hidden root D term: |sum conj(a) b|, doublets with both components on": [float(abs(sum(np.conj(v[a]) * v[b] for a, b, _ in root))), int(sum(v[a] != 0 and v[b] != 0 for a, b, _ in root))]}
    Path(dest).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"flat": flat, "relations": relations, "search": search, "explore": explore, "certify": certify, "draws": draws, "fermions": fermions, "sensitivity": sensitivity, "orders": orders, "beyond": beyond, "known": known}[sys.argv[1]](*sys.argv[2:])
