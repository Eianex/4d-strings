# ruff: noqa: E501
r"""F = D = 0 of M15 = 3D9BBDB6B447 with ALL its 51 vevs of class 0, solved together with the window that proton and forces allow (task m15-window).

W:       cubic and quartic coefficients exact, with their signs (data/relations4_3D9BBDB6B447_quartic.json); one drawn number per hidden invariant above, largest entry (GST LAM)^(degree - 3) (law of m1_m4_vacuum).
masses:  the same W with two charged fields: the whole matrices, not their largest product.  Physical mass = g_st M_s |entry|, g_st = sqrt(4 pi / x), M_s = 5.27e17 GeV g_st, x the string 1/alpha (the forces see 2 x).
forces:  one loop, sums of logarithms of all heavy pairs = logarithm of the products of singular values, smooth in the vevs.  Superpartners, second doublet and the Q pair with mass from K at m_S.
window:  effective mass 1 / sqrt([(M M^+)^-1]) of the fields T93 and T107, T34 (coupled to Q L and u d) and Tb92, Tb91 (Q Q and u e).
"""

import json
import os
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import m1_m4_vacuum as mv

EXACT = mv.Exact                                                           # controlled_sets_point replaces it by an empty table
import a2cubed_rank_tests as rt  # noqa: E402
import controlled_sets_zero as cz  # noqa: E402
import m1_m4_physics as ph  # noqa: E402
import m1_m4_score as sc  # noqa: E402, F401  (signed invariants of weak doublets)
import numpy as np  # noqa: E402
import relations4_exact as rx  # noqa: E402

STATES = None
DATA = Path(__file__).resolve().parents[1] / "data"
XST = float(os.environ.get("M15_X", 5.0))                                                             # string 1/alpha used for the sizes; the solution must return about the same
GST = float(np.sqrt(4 * np.pi / XST))
MS = 5.27e17 * GST
B = {k: np.array(rt.db(t), float).reshape(-1) / 2 / np.pi for k, t in {"Q": (0, 1, 1, 1), "d": (1, 0, 0, 2), "e": (0, 0, 0, 6), "L": (0, 0, 1, -3), "W": (0, 0, 2, 0)}.items()}
BLOCKS = {"T": ("d", ["34.0", "93.0", "107.0"], ["21.0", "55.0", "63.0"]), "Tb": ("d", ["15.0", "34.1"], ["91.0", "92.0"]), "d71": ("d", ["39.0", "44.0", "72.0", "97.0"], ["71.0"]),
          "e": ("e", ["7.1", "19.0", "26.1", "42.1", "78.0", "82.1", "108.1"], ["0.1", "50.0", "54.0"]), "e75": ("e", ["4.0"], ["75.0"]),
          "Hu": ("L", ["17.0", "28.0"], ["16.0", "94.0", "95.0"]), "Hd": ("L", ["3.0", "96.0"], ["22.0"]), "L46": ("L", ["23.0", "45.0", "84.0", "85.0"], ["46.0"]), "W": ("W", ["76.0"], ["76.0"])}


def zero51(labels, degree, seed, names=None):
    """Zero object of m1_m4_vacuum with exact cubics and quartics on all the vevs of class 0 (or NAMES)."""
    rx.register()
    mv.Exact, mv.GST = EXACT, GST
    names = names or json.load(open(DATA / "m15_window_classes.json"))["class 0"]
    return cz.Zero(labels, names, degree, seed, use=True)


class Masses:
    """Entries of the mass matrices as sums of products of vevs."""

    def __init__(self, p, degree, seed):
        self.p, self.n = p, p.t.n
        self.phys = ph.Physics.__new__(ph.Physics)
        q = self.phys
        q.p, q.t, q.ct, q.m, q.ex, q.c, q.use, q.seed, q.a, q.stat, q.worst, q.memo = p, p.t, p.ct, p.ct.m, p.ex, p.t.c, True, seed, {}, Counter(), 0.0, {}
        states(q)
        self.coherent(p)
        nm, self.terms = p.t.c.name, {}
        for b, (_, rows, cols) in BLOCKS.items():
            r, c, e, v, k = [], [], [], [], []
            for i, x in enumerate(rows):
                for j, y in enumerate(cols):
                    f = [nm.index(x), nm.index(y)]
                    for d in range(9, 10) if b == "e75" else range(1, degree - 1):   # the first term of this pair has 9 vevs
                        for w in p.t.rows(f, d):
                            z = q.coef([*f, *(p.t.on[a] for a in w)], 2) * (2 if b == "W" else 1)
                            if abs(z) > 1e-10:
                                r.append(i)
                                c.append(j)
                                e.append(np.bincount(w, minlength=self.n))
                                v.append(z)
                                k.append(d + 2)
            self.terms[b] = np.array(r, int), np.array(c, int), np.array(e, float).reshape(-1, self.n), np.array(v, complex), np.array(k, int), (len(rows), len(cols))

    def coherent(self, p):
        """The F of the Zero object rewritten with the coefficients of the masses: one number per hidden invariant for all of W (F, masses, Yukawas, triplet couplings)."""
        q, c, worst = self.phys, p.t.c, 0.0
        for i in range(len(p.k)):
            f = [p.rows[p.r[i]], *(p.t.on[a] for a in np.repeat(np.arange(p.t.n), p.e[i].astype(int)))]
            z = q.coef(f, 1)
            if p.k[i] <= 4:
                worst = max(worst, abs(z - p.val[i]))
            a = q.a[tuple(sorted(c.comp[j][0] for j in f))]
            p.c[i] = [(complex(x), Fraction(float(w)).limit_denominator(20736)) for x, w in zip(a, c.vector(f), strict=True) if w]
            p.val[i] = z
        assert worst < 1e-9, worst
        p.sum_ = None

    def matrix(self, b, y, top=99):
        """(matrix in units of g_st M_s, derivative with respect to the logarithms of the vevs)."""
        r, c, e, v, k, sh = self.terms[b]
        w = np.exp(e @ (y[: self.n] + 1j * y[self.n :])) * v * (k <= top)
        m, d = np.zeros(sh, complex), np.zeros((*sh, self.n), complex)
        np.add.at(m, (r, c), w)
        np.add.at(d, (r, c), w[:, None] * e)
        return m, d

    def logdet(self, b, y):
        """(sum of the logarithms of the non-zero singular values, gradient in (log, phase))."""
        m, d = self.matrix(b, y)
        if m.shape[0] < m.shape[1]:
            m, d = m.T, d.transpose(1, 0, 2)
        q = np.linalg.pinv(m, rcond=1e-14)
        s = np.linalg.svd(m, compute_uv=False)
        g = np.einsum("ij,jik->k", q, d)
        return float(np.log(np.maximum(s, 1e-300)).sum()), np.r_[g.real, -g.imag]

    def effective(self, b, side, i, y):
        """(log of 1/sqrt([(M M^+)^-1]_ii), gradient) of row (side 0) or column (side 1) I of a square block."""
        m, d = self.matrix(b, y)
        if side:
            m, d = m.T, d.transpose(1, 0, 2)
        q = np.linalg.inv(m)                                                 # (M M^+)^-1_ii = sum_k |q_ki|^2
        a = float(np.sum(abs(q[:, i]) ** 2))
        dq = -np.einsum("ka,abn,b->kn", q, d, q[:, i])
        h = np.einsum("k,kn->n", q[:, i].conj(), dq) / a
        return -0.5 * np.log(a), np.r_[-h.real, h.imag]


class Matter:
    """Yukawas and triplet couplings from the same W, light states as exact null vectors, and the proton."""

    SETS = {"Q": ["25.0", "38.0", "64.0"], "u": ["27.0", "43.0", "83.0"], "d": BLOCKS["d71"][1], "L": BLOCKS["L46"][1], "e": BLOCKS["e"][1], "Hu": BLOCKS["Hu"][2], "Hd": BLOCKS["Hd"][1], "T": BLOCKS["T"][1], "Tb": BLOCKS["Tb"][2], "X": ["116.0"]}
    KINDS = (("Q", "u", "Hu"), ("Q", "d", "Hd"), ("L", "e", "Hd"), ("T", "Q", "L"), ("T", "u", "d"), ("Tb", "Q", "Q"), ("Tb", "u", "e"), ("X", "L", "d"))

    def __init__(self, mass, degree):
        self.mass, p, self.n = mass, mass.p, mass.n
        nm, self.terms = p.t.c.name, {}
        for kinds in self.KINDS:
            at, e, v = [], [], []
            for ix in np.ndindex(*(len(self.SETS[k]) for k in kinds)):
                f = [nm.index(self.SETS[k][i]) for k, i in zip(kinds, ix, strict=True)]
                if len(set(f)) < 3 or kinds == ("Tb", "Q", "Q") and ix[1] > ix[2]:
                    continue
                for d in range(degree - 2):
                    for w in p.t.rows(f, d):
                        z = mass.phys.coef([*f, *(p.t.on[a] for a in w)], 3)
                        if abs(z) > 1e-10:
                            for jx in {ix, (ix[0], ix[2], ix[1])} if kinds == ("Tb", "Q", "Q") else {ix}:
                                at.append(jx)
                                e.append(np.bincount(w, minlength=self.n))
                                v.append(z)
            self.terms[kinds] = tuple(np.array(at, int).reshape(-1, 3).T), np.array(e, float).reshape(-1, self.n), np.array(v, complex), tuple(len(self.SETS[k]) for k in kinds)

    def tensor(self, kinds, z):
        at, e, v, sh = self.terms[kinds]
        out = np.zeros(sh, complex)
        np.add.at(out, at, v * np.exp(e @ z))
        return out

    def light(self, y):
        """{kind: columns of light states}: exact null vectors of the masses from W (numbers of states from the classes)."""
        out = {}
        for k, b, tr, n in (("d", "d71", 0, 3), ("L", "L46", 0, 3), ("e", "e", 0, 4), ("Hu", "Hu", 1, 1), ("Hd", "Hd", 0, 1)):
            m = self.mass.matrix(b, y)[0]
            out[k] = np.linalg.svd(m.T if tr else m)[0][:, -n:].conj()
        return out

    def all(self, y):
        """Yukawa numbers, families and amplitudes (GeV^-2) of the exchange of the heavy d pairs."""
        z, n = y[: self.n] + 1j * y[self.n :], self.light(y)
        hu, hd = n["Hu"][:, 0], n["Hd"][:, 0]
        vu, su, wu = np.linalg.svd(self.tensor(("Q", "u", "Hu"), z) @ hu)
        vd, sd, wd = np.linalg.svd((self.tensor(("Q", "d", "Hd"), z) @ hd) @ n["d"])
        vl, sl, wl = np.linalg.svd(np.einsum("ijk,ia,jb,k->ab", self.tensor(("L", "e", "Hd"), z), n["L"], n["e"], hd))
        qu, qd, ur, dr, ll, er = vu.conj(), vd.conj(), wu.conj().T, n["d"] @ wd.conj().T, n["L"] @ vl.conj(), n["e"] @ wl.conj().T[:, :3]
        mt, mb = self.mass.matrix("T", y)[0], self.mass.matrix("Tb", y)[0].T
        gt, gb = (np.linalg.inv(m).conj().T @ np.linalg.inv(m) for m in (mt, mb))   # (m m^+)^-1
        ql, ud, qq, ue = (self.tensor(k, z) for k in self.KINDS[3:7])
        ud, ue = np.einsum("dij,ia,jb->dab", ud, ur, dr), np.einsum("dij,ia,jb->dab", ue, ur, er)
        une, dnu, qq = np.einsum("dij,ia,jb->dab", ql, qu, ll), np.einsum("dij,ia,jb->dab", ql, qd, ll), np.einsum("dij,ia,jb->dab", qq, qu, qd)
        f = lambda a, g, b: abs(a @ g @ b.conj())  # noqa: E731
        o = 2                                                                  # first family: smallest singular value
        amp = {"T: p to nu K": np.hypot(np.linalg.norm([f(dnu[:, o, k], gt, ud[:, o, 1]) for k in range(3)]), np.linalg.norm([f(dnu[:, 1, k], gt, ud[:, o, o]) for k in range(3)])), "T: p to e pi0": f(une[:, o, o], gt, ud[:, o, o]), "Tb: p to e pi0": f(qq[:, o, o], gb, ue[:, o, o])}
        lam = np.einsum("jk,ja,kb->ab", self.tensor(("X", "L", "d"), z)[0], ll, dr)
        return {"up": su * GST, "down": sd * GST, "lepton": sl[:3] * GST, "eaten": float(sl[3] if len(sl) > 3 else 0), "CKM": abs(vu.conj().T @ vd), "amplitude": {k: v / MS**2 for k, v in amp.items()}, "X L d": abs(lam) * GST}


RATIOS = (2.6e-3, 5e-6, 1.8e-2, 9e-4, 6e-2, 2.9e-4, 0.75)                   # c/t, u/t, s/b, d/b, mu/tau, e/tau, b/tau near 1e16 GeV, rounded usual values
LIMIT = {"T: p to nu K": 5.9e33, "T: p to e pi0": 2.4e34, "Tb: p to e pi0": 2.4e34}


def years(a):
    return 6.582e-25 / (0.938 / 32 / np.pi * (0.1 * a) ** 2) / 3.156e7


def states(q):
    global STATES
    if STATES is None:
        import importlib.util
        s = importlib.util.spec_from_file_location("ph_plain", ph.__file__)
        mod = importlib.util.module_from_spec(s)
        s.loader.exec_module(mod)
        STATES = mod.Physics.states
    STATES(q)


def balance(logs, ms):
    """(three numbers 1/alpha needed - given at x, best x, miss) for logs = {kind: sum of log(mass / M_s)}."""
    L = np.log(MS / ms)
    r = rt.INV - rt.SM * np.log(MS / rt.MZ) / 2 / np.pi - rt.SUSY / 2 / np.pi * L - B["Q"] * L + sum(B[k] * v for k, v in logs.items())
    lo, hi = (r - 0)[None] / rt.K, None                                      # least largest |r - x K|
    x = np.linspace(lo.min(), lo.max(), 4001)
    m = np.abs(r[None] - x[:, None] * rt.K).max(1)
    del hi
    i = int(m.argmin())
    return r, float(x[i]), float(m[i])


def logs(mass, y):
    out = Counter()
    for b, (k, *_) in BLOCKS.items():
        s = np.linalg.svd(mass.matrix(b, y)[0], compute_uv=False)
        out[k] += float(np.minimum(np.log(np.maximum(s, 1e-300) * GST), 0).sum())
    return dict(out)


def variants(c, f, on, other):
    """All fields lists with the multiplets of F, one field of OTHER in place of the first and the rest from the vevs ON, allowed by the selection rules and with a hidden invariant."""
    from itertools import combinations_with_replacement, product

    ids = Counter(c.comp[j][0] for j in f)
    good, bad = {i: [c.at[i, h] for h in range(len(c.d["mult"][i]["high"])) if c.at[i, h] in on] for i in ids}, {i: [c.at[i, h] for h in range(len(c.d["mult"][i]["high"])) if c.at[i, h] in other] for i in ids}
    out = []
    for i in ids:
        for x in bad[i]:
            for rest in product(*(combinations_with_replacement(good[k], n - (k == i)) for k, n in ids.items())):
                g = [x, *(j for r in rest for j in r)]
                if c.hidden[g].sum(0).any() or not c.allowed(g):
                    continue
                v = c.vector(g)
                if v is not None and np.abs(v).max(initial=0) > 1e-9:
                    out.append(g)
    return out


class Joint:
    """F = D = 0, the forces and the window in one least-squares problem."""

    def __init__(self, labels, degree, seed, ms, floors, roof, names=None, proton=False, top=True, families=0):
        self.p = zero51(labels, degree, seed, names)
        self.mass = Masses(self.p, degree, seed)
        self.n, self.ms, self.floors, self.roof = self.p.t.n, ms, floors, roof
        self.top, self.families, self.dress, self.dress_max = top, families, None, 0.5
        self.now, self.margin = None, 3.0
        self.free, self.range = None, (0.75 * XST, 1.25 * XST)                                   # m_S: one number or an interval (a choice); x = string 1/alpha near the value used for the sizes
        self.matter = Matter(self.mass, degree) if proton else None

    def excess(self, y):
        """Logarithm of (amplitude allowed / amplitude) for the three channels."""
        m = self.matter.all(y)
        a, r = m["amplitude"], []
        if self.families:                                                      # each number within a factor FAMILIES of the measured one at the string scale (common factor of down and lepton free: tan beta)
            t, u = np.log(self.families), {k: np.log(np.maximum(m[k], 1e-30)) for k in ("up", "down", "lepton")}
            r = [t - abs(v - w) for v, w in zip([u["up"][1] - u["up"][0], u["up"][2] - u["up"][0], u["down"][1] - u["down"][0], u["down"][2] - u["down"][0], u["lepton"][1] - u["lepton"][0], u["lepton"][2] - u["lepton"][0], u["down"][0] - u["lepton"][0]], np.log(RATIOS), strict=True)]
        top = [np.log(m["up"][0] / 0.4)] if self.top else []
        if self.top == 2:                                                      # tan beta near 2, as the Higgs mass asks at m_S of 1e6 GeV or more: y_b and y_tau below 0.03
            top += [np.log(0.03 / m["down"][0]), np.log(0.03 / m["lepton"][0])]
        if self.dress is not None:                                             # neutral products (dressings) in all below DRESS_MAX: the series of every equation is led by its first terms
            top.append(5 * np.log(self.dress_max) - 5 * np.log(np.exp(self.dress @ y[: self.n] + self.dress.sum(1) * np.log(GST * mv.LAM)).sum()))
        ms = self.free[1] if self.free else self.ms                            # every heavy pair above MARGIN x the m_S of the last fit
        light = [np.log(np.linalg.svd(self.mass.matrix(b, y)[0], compute_uv=False)[-1] * GST * MS / (self.now or ms) / self.margin) for b in BLOCKS]
        return np.array([0.5 * np.log(years(a[k]) / v) for k, v in LIMIT.items()] + top + r + light)

    def columns(self, eqs, entries):
        """Terms of any degree added to F (whole hidden invariants, so that the identities between the equations stay) and to the masses.  EQS: [(name of X, exponents)], ENTRIES: [(block, row, column, exponents)]; number added."""
        p, q, c, n = self.p, self.mass.phys, self.p.t.c, self.n
        have = {(int(r), tuple(e.astype(int).tolist())) for r, e in zip(p.r, p.e, strict=True)}
        k0, new = len(p.k), []
        on, rows = set(p.t.on), p.rows
        for x, e in eqs:
            f = [c.name.index(x), *(p.t.on[a] for a in np.repeat(np.arange(n), e))]
            for g in variants(c, f, on, set(rows)):
                w = np.bincount([p.t.on.index(j) for j in g[1:]], minlength=n)
                key = rows.index(g[0]), tuple(w.tolist())
                if key not in have:
                    have.add(key)
                    z = q.coef(g, 1)
                    if abs(z) > 1e-12:
                        a = q.a[tuple(sorted(c.comp[j][0] for j in g))]
                        new.append((len(g), key[0], w, z, [(complex(u), Fraction(float(v)).limit_denominator(20736)) for u, v in zip(a, c.vector(g), strict=True) if v]))
        if new:
            p.k, p.r = np.r_[p.k, [z[0] for z in new]], np.r_[p.r, [z[1] for z in new]]
            p.e, p.val, p.w = np.vstack([p.e, [z[2] for z in new]]), np.r_[p.val, [z[3] for z in new]], np.ones(k0 + len(new))
            p.c = [*p.c, *(z[4] for z in new)]
            p.f = [rows[i] for i in p.r]
            p.sum_ = None
        more = 0
        for b, i, j, e in entries:
            r, k, w, v, d, sh = self.mass.terms[b]
            f = [c.name.index(BLOCKS[b][1][i]), c.name.index(BLOCKS[b][2][j])]
            at = {(int(x), int(y), tuple(z.astype(int).tolist())) for x, y, z in zip(r, k, w, strict=True)}
            if (i, j, tuple(e)) not in at:
                z = q.coef([*f, *(p.t.on[a] for a in np.repeat(np.arange(n), e))], 2) * (2 if b == "W" else 1)
                self.mass.terms[b] = np.r_[r, i].astype(int), np.r_[k, j].astype(int), np.vstack([w, e]), np.r_[v, z], np.r_[d, sum(e) + 2].astype(int), sh
                more += 1
        return len(new), more

    def forces(self, y):
        """T1, T2: D - E - L - W and D - L - 2 W against what the light spectrum asks (logarithms), with gradients."""
        g, s = np.zeros((3, 2 * self.n)), balance({}, self.ms)[0]
        for b, (k, r, c) in BLOCKS.items():
            v, d = self.mass.logdet(b, y)
            v += min(len(r), len(c)) * np.log(GST)
            s, g = s + B[k] * v, g + np.outer(B[k], d)
        c = np.array([[-8 / 3, 1, 1], [-1, 1, 0]]) * 2 * np.pi
        return c @ s, c @ g

    def hinges(self, y):
        r, j = [], []
        for (b, side, i), m in self.floors.items():
            v, d = self.mass.effective(b, side, i, y)
            v = np.log(m / MS) - v - np.log(GST)
            r.append(max(v, 0))
            j.append(-d if v > 0 else 0 * d)
        if self.dress is not None:                                             # the sum of the dressings below DRESS_MAX
            v = np.exp(self.dress @ y[: self.n] + self.dress.sum(1) * np.log(GST * mv.LAM))
            a = np.log(v.sum() / self.dress_max)
            r.append(max(a, 0))
            j.append(np.r_[(v @ self.dress) / v.sum() * (a > 0), np.zeros(self.n)])
        return np.array(r), np.array(j).reshape(len(r), 2 * self.n)

    def solve(self, seed, y=None, wf=0.1, wh=0.3, nfev=400, low=1e-8, forces=True):
        from scipy.optimize import least_squares

        n, rng = self.n, np.random.default_rng(seed)
        if y is None:
            y = np.r_[np.log(rng.uniform(0.02, 0.9, n) * self.roof), rng.uniform(-np.pi, np.pi, n)]
        lo, hi = np.r_[np.full(n, np.log(low)), np.full(n, -60)], np.r_[np.full(n, np.log(self.roof)), np.full(n, 60)]
        memo = {}

        def both(z):
            k = z.tobytes()
            if k not in memo:
                memo.clear()
                a, ja = self.p.every(z)
                b, jb = self.forces(z) if forces else (np.zeros(0), np.zeros((0, 2 * n)))
                c, jc = self.hinges(z)
                memo[k] = np.r_[a, wf * b, wh * c], np.vstack([ja, wf * jb, wh * jc])
            return memo[k]
        y = np.clip(y, lo + 1e-9, hi - 1e-9)
        return least_squares(lambda z: both(z)[0], y, lambda z: both(z)[1], bounds=(lo, hi), xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=nfev)

    def control(self, y, last=2):
        """(share of the LAST degrees in the sum of moduli of each F: logarithm of the root mean square over the equations, gradient, shares)."""
        p, n = self.p, self.n
        if getattr(p, "sum_", None) is None:
            p.every(y)
        w = np.abs(np.exp(p.e @ y[:n]) * p.val)
        t = p.k > p.k.max() - last
        a, s = np.bincount(p.r, w * t, p.ne), np.bincount(p.r, w, p.ne)
        q = a / s
        da, ds = p.sum_ @ ((w * t)[:, None] * p.e), p.sum_ @ (w[:, None] * p.e)
        dq = da / s[:, None] - (a / s**2)[:, None] * ds
        v = float(np.mean(q**2))
        return 0.5 * np.log(v), np.r_[(q @ dq) / p.ne / v, np.zeros(n)], q

    def fit(self, y):
        """(least miss, x, m_S) with x in RANGE and m_S in FREE (or the fixed one): a linear programme in x and ln m_S."""
        from scipy.optimize import linprog

        t, k = self.forces3(y)[0], np.asarray(rt.SUSY) / 2 / np.pi + B["Q"]
        rows = [np.c_[-sg * rt.K, sg * k, -np.ones(3)] for sg in (1, -1)]
        s = linprog([0, 0, 1], A_ub=np.vstack(rows), b_ub=np.r_[-t, t], bounds=[self.range, self.span(), (0, None)], method="highs").x
        return float(s[2]), float(s[0]), float(self.ms * np.exp(s[1]))

    def span(self):
        return tuple(np.log(np.array(self.free or (self.ms, self.ms)) / self.ms))

    def total(self, y, window=True, wc=0.0, slack=0.0):
        """(miss above SLACK + 3 x violation of the window in logarithms + WC x control, miss)."""
        miss, _, self.now = self.fit(y)
        h = [np.log(m / MS) - np.log(GST) - self.mass.effective(b, side, i, y)[0] for (b, side, i), m in (self.floors.items() if window else ())]
        h += [-v for v in self.excess(y)] if self.matter and window else []
        return max(miss - slack, 0) + 3 * float(np.maximum(h, 0).sum()) + (wc * self.control(y)[0] if wc else 0), miss

    def tune(self, y, steps=60, window=True, low=1e-7, step=0.5, wc=0.0, slack=0.0):
        """Along the zeros of F and D: linear programme on the tangent space for the least miss of the forces with the window as constraint, Newton after each step: (total, y, miss, history)."""
        from scipy.optimize import linprog

        n = self.n
        now, hist = self.total(y, window, wc, slack), []
        for _ in range(steps):
            hist.append(round(now[0], 3))
            if now[0] < 1e-2 and not wc:
                break
            _, j = self.p.every(y)
            _, s, w = np.linalg.svd(j)
            null = w[int((s > 1e-9 * s[0]).sum()) :].T
            q = null.shape[1]
            t, g = self.forces3(y)
            g = g @ null
            dc = wc * self.control(y)[1] @ null if wc else np.zeros(q)
            h, dh = [], []
            for (b, side, i), m in (self.floors.items() if window else ()):
                v, d = self.mass.effective(b, side, i, y)
                h.append(v + np.log(GST) - np.log(m / MS))
                dh.append(d @ null)
            if self.matter and window:
                e0 = self.excess(y)
                de = np.array([(self.excess(y + 1e-6 * v) - e0) / 1e-6 for v in null.T]).T
                h, dh = [*h, *e0], [*dh, *de]
            h, dh, moved = np.array(h), np.array(dh).reshape(-1, q), False
            nh, k1 = len(h), np.asarray(rt.SUSY) / 2 / np.pi + B["Q"]
            while step > 1e-3 and not moved:
                rows, rhs = [], []                                             # unknowns: moves along NULL, x, ln m_S, miss, violations of the window
                z = lambda r: np.zeros((r, 3 + nh))  # noqa: E731
                for sg in (1, -1):
                    rows.append(np.c_[sg * g, -sg * rt.K.reshape(3, 1), sg * k1.reshape(3, 1), -np.ones((3, 1)), np.zeros((3, nh))])
                    rhs.append(-sg * t)
                    rows.append(np.c_[sg * null, z(2 * n)])
                    rhs.append(np.full(2 * n, step))
                if nh:
                    rows.append(np.c_[-dh, np.zeros((nh, 3)), -np.eye(nh)])
                    rhs.append(h)
                rows += [np.c_[null[:n], z(n)], np.c_[-null[:n], z(n)]]
                rhs += [np.maximum(np.log(self.roof) - y[:n], 0), np.maximum(y[:n] - np.log(low), 0)]
                s = linprog(np.r_[dc, 0, 0, 1, np.full(nh, 3.0)], A_ub=np.vstack(rows), b_ub=np.concatenate(rhs), bounds=[(None, None)] * q + [self.range, self.span(), (slack, None)] + [(0, None)] * nh, method="highs")
                if s.x is not None:
                    new = self.p.newton(y + null @ s.x[:q])
                    if new is not None and new[:n].max() < np.log(self.roof) + 0.05 and (z := self.total(new, window, wc, slack))[0] < now[0] - 1e-3 * max(1, now[0]):
                        y, now, moved, step = new, z, True, min(1.0, step * 1.5)
                        continue
                step /= 2
            if not moved:
                break
        return now[0], y, now[1], hist

    def hop(self, y, rounds, seed, size=0.7, seconds=1e9, say=None, **k):
        """Tune, then random steps along the zeros and tune again; the better point is kept: (total, y, miss, history)."""
        rng, t0 = np.random.default_rng(seed), time.time()
        best = self.tune(y, 150, **k)
        now, hist = best, [round(best[0], 3)]
        for it in range(rounds):
            if time.time() - t0 > seconds or best[0] < 1e-2 and not k.get("wc"):
                break
            z, far = now[1], int(rng.integers(1, 9))
            v = rng.normal(size=2 * self.n)
            for _ in range(far):                                                # one direction kept while the tangent space turns
                _, s, w = np.linalg.svd(self.p.every(z)[1])
                null = w[int((s > 1e-9 * s[0]).sum()) :]
                u = null.T @ (null @ v)
                new = self.p.newton(z + size * u / np.abs(u).max())
                if new is None or new[: self.n].max() > np.log(self.roof) + 0.3 or new[: self.n].min() < np.log(1e-7):
                    break
                z = new
            if z is now[1]:
                continue
            r = self.tune(z, 60, **k)
            if r[0] < now[0] + 0.6 * rng.exponential() * (1 - it / rounds) * min(1, now[0]):
                now = r
            if r[0] < best[0]:
                best = r
                if say:
                    say(best)
            hist.append(round(best[0], 3))
        return *best[:3], hist

    def forces3(self, y):
        """The three numbers 1/alpha needed minus those of the thresholds, with gradients."""
        g, s = np.zeros((3, 2 * self.n)), balance({}, self.ms)[0]
        for b, (k, r, c) in BLOCKS.items():
            v, d = self.mass.logdet(b, y)
            v += min(len(r), len(c)) * np.log(GST)
            s, g = s + B[k] * v, g + np.outer(B[k], d)
        return s, g

    def report(self, y):
        s = {b: np.linalg.svd(self.mass.matrix(b, y)[0], compute_uv=False) * GST for b in BLOCKS}
        r, x, miss = balance(logs(self.mass, y), self.ms)
        o = {}
        if self.matter:
            a = self.matter.all(y)
            o = {k: [float(f"{v:.1e}") for v in a[k]] for k in ("up", "down", "lepton")} | {"years / limit": {k: float(f"{years(a['amplitude'][k]) / v:.1e}") for k, v in LIMIT.items()}, "X L d": float(f"{a['X L d'].max():.1e}")}
        return o | {"F": float(np.abs(self.p.every(y)[0]).max()), "T1, T2": [round(float(v), 2) for v in self.forces(y)[0]], "x": round(x, 2), "miss": round(miss, 2), "fit (miss, x, m_S)": [float(f"{v:.3g}") for v in self.fit(y)],
                "window, GeV": {BLOCKS[b][1 + side][i]: float(f"{np.exp(self.mass.effective(b, side, i, y)[0]) * GST * MS:.1e}") for b, side, i in (("T", 0, 1), ("T", 0, 2), ("T", 0, 0), ("Tb", 1, 1), ("Tb", 1, 0))},
                "logs": {b: [round(float(-np.log(v)), 1) for v in z] for b, z in s.items()}, "vevs": [float(f"{np.exp(v):.1e}") for v in (y[: self.n].min(), np.median(y[: self.n]), y[: self.n].max())]}


WINDOW = {("T", 0, 1): 4e14, ("T", 0, 2): 3e13, ("T", 0, 0): 3e13, ("Tb", 1, 1): 1.3e15, ("Tb", 1, 0): 3e13}


if __name__ == "__main__":
    import sys

    t0 = time.time()
    p = zero51(sys.argv[1], int(sys.argv[2]), 1)
    m = Masses(p, int(sys.argv[2]), 1)
    print({b: (t[-1], dict(Counter(t[4].tolist()))) for b, t in m.terms.items()}, dict(m.phys.stat), m.phys.worst, f"{time.time() - t0:.0f} s")
