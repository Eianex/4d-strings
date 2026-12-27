# ruff: noqa: E501
"""True zeros of F = D = 0 of one character of one content, with no support fixed in advance and without asking W for the masses of the extra pairs (task wide2-chosen).

W: every monomial of the term lists (e62f_set_rules.build) among the invariant neutral fields to degree DEG, one random coefficient for each hidden invariant
(e62f_set_full.Full). Fayet-Iliopoulos term Tr q / (48 pi^2): vevs in string units. Equations: F of every invariant field, D of every Cartan generator and of every hidden
root acting inside the invariant fields. Search: Levenberg-Marquardt on all the fields from random starts; vevs that the descent pushes to zero are set to zero and the rest
solved again (the limit of the flow). Then 90 digits (e62f_set_point.refine), the relative size of every equation, the terms of F by degree, the flat directions, and the matter
recounted at the consistent order (allorders_point.recount): mass entries with up to DEG - 2 vevs, Yukawa entries with up to DEG - 3.
Run, in agents/opus-5.5-high:  python scripts/FILE zeros LABELS TERMS CHAR DEG SEEDS STARTS SECONDS OUT.jsonl
                               python scripts/FILE cont LABELS TERMS CHAR DEG OUT.jsonl LINE NEWDEG RESULT.jsonl     (the zero of line LINE of OUT.jsonl with W to NEWDEG on its support)
"""

import json
import pickle
import sys
import tempfile
import time

import numpy as np
from e62f_set_rules import guard, memory

XI = 1 / (48 * np.pi**2)


def normalise(c):
    """Invariants of order one: e62f_set_rules.row gives twelve times the reduced invariant of every hidden factor that it takes from `slots` (also of a factor under
    which the term is trivial), so the coefficient of a term with a hidden multiplet grew as 12^(number of factors). The power of 12 is divided out, exactly in the 90-digit
    evaluation (it is returned as a denominator)."""
    old = c.vector

    def count(f):
        big = sorted(c.comp[j] for j in f if len(c.d["mult"][c.comp[j][0]]["high"]) > 1)
        if not big:
            return 0
        n = 0
        for k, fac in enumerate(c.d["factors"]):
            rank = len(fac["simple"])
            labs = [c.d["mult"][i]["hid"][k] for i, _ in big]
            legs = [x for x in labs if any(x)]
            n += rank > 2 or any(sorted(x) != [0] * (rank - 1) + [1] for x in legs) or len(legs) < 4
        return n

    def vector(f, whole=False):
        t = old(f, True)
        if t is None:
            return None
        k = 12 ** count(f)
        return (t[0], t[1] * k) if whole else t[0] / (t[1] * k)

    c.vector = vector


def halfturn(c, amp, rule):
    """Matrix entries of this content lose the terms that the half turn W -> -W maps to themselves with the wrong phase (e62f_set_rules.Half), also in the copies of the
    content restricted to a support (allorders_point.small)."""
    from e62f_set_rules import Content, Half

    h, place = Half(c, amp, rule), dict(c.of)
    if getattr(Content, "_plain", None) is None:
        Content._plain = Content.terms

    def terms(self, f, k):
        rows = Content._plain(self, f, k)
        if not len(f) or not len(rows) or getattr(self, "_half", None) is None:
            return rows
        hh, pl = self._half
        g = np.array([pl[j] for j in self.v])[rows.astype(int)]
        ok = np.ones(len(g), bool)
        for x, (_, _, w, den, img, ph) in zip(hh.sign(f, g[0]), hh.acts, strict=True):
            if x is not None:
                same = (np.sort(img[g], 1) == np.sort(g, 1)).all(1)
                ok &= ~(same & ((x + ph[g].sum(1) - w) % den != 0))
        return rows[ok]

    Content.terms = terms
    c._half = h, place


class System:
    """F and D with their derivatives, double precision, terms as padded lists of field positions."""

    of = {}

    def __init__(self, full):
        self.full, self.n = full, full.n
        n, ex = self.n, full.ex
        keep = np.flatnonzero(np.abs(full.co) > 1e-13)
        deg = int(ex.sum(1).max())
        rows = np.full((len(keep), deg), n, np.int16)
        for a, t in enumerate(keep):
            z = np.repeat(np.arange(n), ex[t])
            rows[a, : len(z)] = z
        self.rows, self.co, self.deg = rows, full.co[keep].astype(complex), ex[keep].sum(1)
        t, a = np.nonzero(rows < n)
        self.g_i, self.g_t = rows[t, a], t
        self.g_rest = np.array([np.delete(rows[x], y) for x, y in zip(t, a, strict=True)], np.int16).reshape(len(t), deg - 1)
        hi, hj, ht, hr = [], [], [], []
        for x in range(len(rows)):
            k = int((rows[x] < n).sum())
            for a in range(k):
                for b in range(k):
                    if a != b:
                        hi.append(rows[x, a])
                        hj.append(rows[x, b])
                        ht.append(x)
                        hr.append(np.delete(rows[x], [a, b]))
        self.h_k = np.array(hi, np.int64) * n + np.array(hj, np.int64)
        self.h_t, self.h_rest = np.array(ht), np.array(hr, np.int16).reshape(len(ht), deg - 2)
        self.gen, self.fi = full.gen, full.fi
        System.of[id(full)] = self

    def grad(self, x):
        xp = np.append(x, 1)
        w = self.co[self.g_t] * np.prod(xp[self.g_rest], 1)
        return np.bincount(self.g_i, w.real, self.n) + 1j * np.bincount(self.g_i, w.imag, self.n)

    def hess(self, x):
        xp = np.append(x, 1)
        w = self.co[self.h_t] * np.prod(xp[self.h_rest], 1)
        n = self.n
        return (np.bincount(self.h_k, w.real, n * n) + 1j * np.bincount(self.h_k, w.imag, n * n)).reshape(n, n)

    def res(self, x):
        f = self.grad(x)
        d = np.einsum("i,aij,j->a", x.conj(), self.gen, x).real - self.fi
        return np.r_[f.real, f.imag, d]

    def jac(self, x):
        h = self.hess(x)
        v = np.einsum("i,aij->aj", x.conj(), self.gen)
        return np.vstack([np.hstack([h.real, -h.imag]), np.hstack([h.imag, h.real]), np.hstack([2 * v.real, -2 * v.imag])])

    def lm(self, x, free, withd=True, iters=400):
        """Levenberg-Marquardt on the fields FREE, for F alone or for F and D; (x, V)."""
        f2, top = np.r_[free, free], None if withd else 2 * self.n
        r = self.res(x)[:top]
        v, lam, slow = r @ r, 1e-3, 0
        for _ in range(iters):
            if v < 1e-33:
                break
            j = self.jac(x)[:top, f2]
            a, g = j.T @ j, j.T @ r
            dg = np.diag(a) + 1e-300
            ok = False
            while lam < 1e14:
                try:
                    st = np.linalg.solve(a + lam * np.diag(dg), -g)
                except np.linalg.LinAlgError:
                    lam *= 10
                    continue
                y = x.copy()
                k = int(free.sum())
                y[free] += st[:k] + 1j * st[k:]
                rn = self.res(y)[:top]
                vn = rn @ rn
                if np.isfinite(vn) and vn < v:
                    slow = slow + 1 if vn > 0.7 * v else 0
                    x, r, v, lam, ok = y, rn, vn, max(lam / 6, 1e-14), True
                    break
                lam *= 6
            if not ok or slow > 60:
                break
        return x, float(v)

    def descend(self, x, withd):
        """LM to a zero; when the descent stalls with vevs running to zero, those below the largest gap are set to zero (the limit of the flow). (x, V) or None."""
        free = np.abs(x) > 0
        for _ in range(8):
            x, v = self.lm(x, free, withd)
            a = np.abs(x)
            if v < 1e-27:
                tiny = free & (a < 1e-7 * a.max())
                if not tiny.any():
                    return x, v
                x = np.where(tiny, 0, x)
                free &= ~tiny
                continue
            if v > 1e-7 or free.sum() < 3:
                return None
            s = np.sort(a[free])
            gap = s[1:] / s[:-1]
            cut = int(np.argmax(np.where(s[1:] < 0.3 * s[-1], gap, 0)))
            if gap[cut] < 3:
                return None
            small = free & (a <= s[cut])
            x = np.where(small, 0, x)
            free &= ~small
        return None

    def solve(self, x):
        """A zero of F = D = 0 near x, or None. First F = 0 alone; then D = 0 along the complexified gauge orbit (e62f_set_full.Full.flat: convex, keeps F = 0), whose limit can
        switch vevs off; then both together on the support that is left."""
        r = self.descend(x, False)
        if r is None:
            return None
        with np.errstate(all="ignore"):
            y = self.full.flat(r[0], 1500)
        if not np.isfinite(y).all() or np.abs(y).max() > 30:
            return None
        a = np.abs(y)
        y = np.where(a < 1e-6 * a.max(), 0, y)
        return self.descend(y, True)


def exact_d(m):
    """The Cartan D equations with exact numbers: sum_i (6 q_i)_j |x_i|^2 = -6 XI trace_j for independent lattice coordinates j. (e62f_set_point.charges takes the
    right-hand sides from a least-squares fit; on a support that leaves a U(1) unbroken they are then inconsistent at the 1e-17 level and no zero exists with 90 digits.)"""
    import mpmath as mp

    full = m.full
    c = full.c
    q = c.p[c.v].astype(np.int64)
    tr = 6 * np.array(c.d["trace"], float)
    assert np.abs(tr - np.rint(tr)).max() < 1e-9, "6 trace is not whole"
    rows, goal, base = [], [], np.zeros((0, full.n))
    for j in range(q.shape[1]):
        b = np.vstack([base, q[:, j].astype(float)])
        if np.linalg.matrix_rank(b, tol=1e-6) > len(base):
            base = b
            rows.append(q[:, j])
            goal.append(-mp.mpf(XI) * int(round(tr[j])))
    m.rows, m.goal = rows, goal


def refine(m, x):
    """Newton for F = 0 and D = 0 with 90 digits: the correction comes from a damped double precision pseudoinverse (the equations have null directions: the gauge orbit and
    the flat directions)."""
    import mpmath as mp

    full = m.full
    act = np.flatnonzero(np.abs(x) > 0)
    y = [mp.mpc(complex(a)) for a in x]
    hist, pin = [], None
    for it in range(3000):
        g, d = m.f(y), m.d(y)
        v = mp.fsum(abs(a) ** 2 for a in g) + mp.fsum(a * a for a in d)
        hist.append(float(mp.log10(v)) if v else -999.0)
        if v < mp.mpf(10) ** -120 or it > 100 and hist[-1] > hist[-80] - 0.3:
            break
        if pin is None or it in (3, 6, 12, 24) or it % 50 == 0:
            xc = np.array([complex(a) for a in y])
            sy = System.of[id(full)]
            h = sy.hess(xc)[:, act]
            xa = xc[act]
            rows = np.array([r[act] for r in m.rows], float)
            dr = [np.hstack([2 * rows * xa.real, 2 * rows * xa.imag])]
            for e in full.roots:
                r = e[np.ix_(act, act)]
                lin, con = xa.conj() @ r, r @ xa
                dr.append(np.array([np.r_[2 * (lin + con).real, 2 * (-lin + con).imag], np.r_[2 * (lin + con).imag, 2 * (lin - con).real]]))
            jac = np.vstack([np.hstack([h.real, -h.imag]), np.hstack([h.imag, h.real]), *dr])
            sc = np.maximum(np.r_[np.abs(xa), np.abs(xa)], 1e-12)
            js = jac * sc
            nr = np.maximum(np.abs(js).max(1), 1e-200)
            u, s, vt = np.linalg.svd(js / nr[:, None], full_matrices=False)
            pin = (vt.T * (s / (s * s + (1e-14 * s[0]) ** 2))) @ u.T  # damped: null directions (the gauge orbit, the flat directions) are left alone
        r = [mp.re(a) for a in g] + [mp.im(a) for a in g] + d
        big = max(abs(a) for a in r)
        rr = np.array([float(a / big) for a in r]) / nr
        st = -(pin @ rr) * sc
        for i, a in enumerate(act):
            y[a] += big * mp.mpc(st[i], st[i + len(act)])
    return y, v, hist


def certify(p, full, m, y):
    """certify_once; if the Newton converges only slowly (a vev still on its way to zero: the zero is degenerate), the smallest vev is set to zero, the rest solved again in
    double precision, and the certificate repeated, up to four times."""
    z, cert = certify_once(p, full, m, y)
    sy, x = System.of[id(full)], np.array(y, complex)
    for k in range(4):
        if cert["true zero"]:
            break
        a = np.where(np.abs(x) > 0, np.abs(x), np.inf)
        x[int(np.argmin(a))] = 0
        s = sy.descend(x, True)
        if s is None:
            break
        x = s[0]
        z2, c2 = certify_once(p, full, m, x)
        if c2["true zero"]:
            z, cert = z2, c2 | {"vevs set to zero to reach the limit": k + 1}
    return z, cert


def refine_mp(m, x, steps=40):
    """Newton with everything in mpmath: Jacobian of F and D on the support, pseudoinverse from its singular values (cut at 1e-25 of the largest). Slow, for points where
    the double precision pseudoinverse of `refine` is not enough. Leaves the singular values of the last Jacobian in refine_mp.spectrum."""
    import mpmath as mp

    full, n = m.full, m.full.n
    act = [int(i) for i in np.flatnonzero(np.abs(x) > 0)]
    pos = {a: k for k, a in enumerate(act)}
    na = len(act)
    y = [mp.mpc(complex(a)) for a in x]
    hist = []
    for _ in range(steps):
        g, d = m.f(y), m.d(y)
        v = mp.fsum(abs(a) ** 2 for a in g) + mp.fsum(a * a for a in d)
        hist.append(float(mp.log10(v)) if v else -999.0)
        if v < mp.mpf(10) ** -110 or len(hist) > 8 and hist[-1] > hist[-4] - 0.3:
            break
        h = [[mp.mpc(0)] * na for _ in range(n)]
        for co, e in zip(m.co, full.ex, strict=True):
            k = [int(i) for i in np.flatnonzero(e)]
            if not co or sum(1 for i in k if y[i] == 0) > 1:
                continue
            for a in k:
                for b in k:
                    if b not in pos:
                        continue
                    ea = int(e[a]) - (a == b)
                    if ea <= 0 and a == b:
                        continue
                    w = co * int(e[a]) * (int(e[b]) - (a == b) if a == b else int(e[b]))
                    for q in k:
                        pw = int(e[q]) - (q == a) - (q == b)
                        if pw:
                            w *= y[q] ** pw
                    h[a][pos[b]] += w
        rows = []
        for a in range(n):
            rows.append([mp.re(t) for t in h[a]] + [-mp.im(t) for t in h[a]])
        for a in range(n):
            rows.append([mp.im(t) for t in h[a]] + [mp.re(t) for t in h[a]])
        for r in m.rows:
            rows.append([2 * int(r[a]) * mp.re(y[a]) for a in act] + [2 * int(r[a]) * mp.im(y[a]) for a in act])
        for e in full.roots:
            lin, con = [mp.mpc(0)] * na, [mp.mpc(0)] * na  # dz = lin . dx + con . conj(dx)
            for a, b in zip(*np.nonzero(e), strict=True):
                a, b = int(a), int(b)
                if b in pos:
                    lin[pos[b]] += mp.mpf(float(e[a, b])) * mp.conj(y[a])
                if a in pos:
                    con[pos[a]] += mp.mpf(float(e[a, b])) * y[b]
            rows.append([2 * mp.re(p + q) for p, q in zip(lin, con, strict=True)] + [2 * mp.im(q - p) for p, q in zip(lin, con, strict=True)])
            rows.append([2 * mp.im(p + q) for p, q in zip(lin, con, strict=True)] + [2 * mp.re(p - q) for p, q in zip(lin, con, strict=True)])
        sc = [abs(y[a]) for a in act] * 2
        keep = [i for i, r in enumerate(rows) if any(t != 0 for t in r)]
        j = mp.matrix([[rows[i][c] * sc[c] for c in range(2 * na)] for i in keep])
        res = [mp.re(a) for a in g] + [mp.im(a) for a in g] + list(d)
        u, sv, vt = mp.svd_r(j)
        refine_mp.spectrum = [float(mp.log10(t / sv[0])) if t else -999.0 for t in sv]
        rhs = mp.matrix([res[i] for i in keep])
        ut = u.T * rhs
        st = [mp.mpf(0)] * (2 * na)
        for q in range(len(sv)):
            if sv[q] > mp.mpf(10) ** -25 * sv[0]:
                w = ut[q] / sv[q]
                for c in range(2 * na):
                    st[c] -= vt[q, c] * w
        for k, a in enumerate(act):
            y[a] += mp.mpc(st[k] * sc[k], st[k + na] * sc[k + na])
    return y, v, hist


def certify_once(p, full, m, y, ref=None):
    """90 digits: V, largest relative F and D, terms of F by degree."""
    import mpmath as mp

    z, v, hist = (ref or refine)(m, y)
    g, d = m.f(z), m.d(z)
    tot, bydeg = [mp.mpf(0)] * p.n, {}
    for co, e in zip(m.co, full.ex, strict=True):
        k = np.flatnonzero(e)
        offs = [i for i in k if z[i] == 0]
        if len(offs) > 1 or offs and e[offs[0]] > 1 or not co:
            continue
        for a in offs or k:
            w = abs(co * int(e[a]) * mp.fprod(z[b] ** int(e[b] - (a == b)) for b in k))
            tot[a] += w
            bydeg[int(e.sum())] = bydeg.get(int(e.sum()), mp.mpf(0)) + w
    relf = max((abs(a) / b for a, b in zip(g, tot, strict=True) if b), default=mp.mpf(0))
    s = [abs(a) ** 2 for a in z]
    dsz = [mp.fsum(abs(int(q)) * b for q, b in zip(r, s, strict=True)) + abs(t) for r, t in zip(m.rows, m.goal, strict=True)]
    reld = max((abs(a) / b for a, b in zip(d, dsz, strict=False) if b), default=mp.mpf(0))
    big = max(s) if s else 1
    relr = max((abs(a) / big for a in d[len(dsz) :]), default=mp.mpf(0))
    return z, {"V": mp.nstr(v, 3), "log10 V": float(mp.log10(v)) if v else -999.0, "log10 V by step": [round(h) for h in hist[:8]] + [round(h) for h in hist[8:50] if ref] + [round(h) for h in hist[50::50]] + [round(hist[-1])], "steps": len(hist), "largest F over the sum of the moduli of its terms": float(relf),
               "largest Cartan D over the sum of the moduli of its terms": float(reld), "largest root D over the largest |x|^2": float(relr),
               "true zero": bool(v < mp.mpf(10) ** -50 and relf < 1e-30 and reld < 1e-30 and relr < 1e-30), "sum of the moduli of the F terms by degree of W": {k: float(w) for k, w in sorted(bydeg.items())}}  # fmt: skip


def flat_directions(sy, x):
    """(real null directions of the equations on the support, broken real gauge generators, the difference: flat directions that are not gauge)."""
    on = np.abs(x) > 0
    j = sy.jac(x)[:, np.r_[on, on]]
    s = np.linalg.svd(j, compute_uv=False)
    null = int(2 * on.sum() - (s > 1e-9 * s[0]).sum())
    t = np.array([np.r_[(1j * g @ x).real, (1j * g @ x).imag] for g in sy.gen])
    st = np.linalg.svd(t, compute_uv=False)
    br = int((st > 1e-9 * st[0]).sum()) if len(st) and st[0] else 0
    return null, br, null - br


def clean(p, x):
    """Exactly the Standard Model group: every vector with Standard Model charge broken and no further Cartan generator unbroken on fields with Standard Model charge."""
    from wide2_chosen_checks import unbroken

    on = np.abs(x) > 0
    return bool(p.unbroken(on) == 0 and unbroken(p.c, on)["of them on fields with Standard Model charge (4 = only those of the Standard Model)"] <= 4)


def describe(p, sy, x):
    on = np.abs(x) > 0
    s = np.uint64(sum(1 << int(i) for i in np.flatnonzero(on)) % 2**64)
    rows_on = (sy.rows < p.n).sum(1) == np.append(on, True)[sy.rows].sum(1) - (sy.rows == p.n).sum(1)
    return {"vevs": int(on.sum()), "largest |x|": float(np.abs(x).max()), "smallest |x|": float(np.abs(x[on]).min()), "monomials of W with every field on, by degree": {int(k): int(v) for k, v in zip(*np.unique(sy.deg[rows_on], return_counts=True), strict=True)},
            "matter missing by zeros of the supports (masses to 8 vevs, Yukawas to 7)": p.matter(s, on) if p.n < 63 else {"weak": p.unbroken(on)}, "flat directions (null, gauge, not gauge)": flat_directions(sy, x)}  # fmt: skip


def zeros(labels, terms, char, deg, seeds, starts, seconds, out, amp=None, rule=None):
    from allorders_point import recount
    from e62f_set_full import Full
    from e62f_set_point import Many
    from e62f_set_search import Problem

    guard()
    deg, t0 = int(deg), time.time()
    p = Problem(labels, terms, int(char), deg)
    c = p.c
    normalise(c)
    if amp:
        halfturn(c, amp, rule)
    seeds = [int(s) for s in seeds.split(",")]
    share = float(seconds) / len(seeds)
    head = {"key": c.d["key"], "char": int(char), "symmetry": c.char["symmetry"], "order": c.mod, "phases": c.char["phases"], "fields": p.n, "degree of W": deg, "matter conditions asked by the old test": p.total(), "half turn W -> -W in the matrix entries": bool(amp)}
    print(json.dumps(head), flush=True)
    for seed in seeds:
        t1 = time.time()
        full = Full(p, XI, seed)
        sy = System(full)
        rng = np.random.default_rng(1000 + seed)
        found, tried, fail = {}, 0, 0
        while tried < int(starts) and time.time() - t1 < 0.6 * share:
            tried += 1
            sc = 10 ** rng.uniform(-1.0, -0.2)
            x = sc * (rng.normal(size=p.n) + 1j * rng.normal(size=p.n)) / np.sqrt(2)
            if tried % 3 == 0:  # some starts on a part of the fields; the partners of the vectors with Standard Model charge stay on
                x = np.where((rng.random(p.n) < rng.uniform(0.4, 0.9)) | np.isin(np.arange(p.n), [j for z in p.eatk for j in z]), x, 0)
            r = sy.solve(x)
            if r is None:
                fail += 1
                continue
            x, v = r
            key = tuple(np.flatnonzero(np.abs(x) > 0))
            if key not in found or np.abs(x).max() < np.abs(found[key][0]).max():
                found[key] = x, v
        res = {**head, "seed of the coefficients": seed, "terms of W": len(sy.rows), "starts": tried, "starts without zero": fail, "different supports": len(found), "seconds of search": round(time.time() - t1), "zeros": []}
        desc = sorted(((describe(p, sy, x), x) for x, _ in found.values()), key=lambda z: (not clean(p, z[1]), sum(z[0]["matter missing by zeros of the supports (masses to 8 vevs, Yukawas to 7)"].values()), z[0]["largest |x|"]))
        res["zeros with exactly the Standard Model group"] = sum(clean(p, x) for _, x in desc)
        res["every zero in double precision"] = [{c.name[c.v[i]]: [float(x[i].real), float(x[i].imag)] for i in np.flatnonzero(np.abs(x) > 0)} for _, x in desc[:40]]
        res["all supports: (vevs, largest |x|, matter missing)"] = [(d["vevs"], round(d["largest |x|"], 3), sum(d["matter missing by zeros of the supports (masses to 8 vevs, Yukawas to 7)"].values())) for d, _ in desc][:60]
        small = sorted(desc, key=lambda z: z[0]["largest |x|"])[:1]
        m = Many(full) if desc else None
        if m:
            exact_d(m)
        done = set()
        for n, (d, x) in enumerate([*desc[:2], *small]):
            if id(x) in done or time.time() - t1 > 1.6 * share:
                continue
            done.add(id(x))
            try:
                z, cert = certify(p, full, m, x)
                xc = np.array([complex(a) for a in z])
                d = {**describe(p, sy, xc), **cert, "x": {c.name[c.v[i]]: [str(z[i].real)[:45], str(z[i].imag)[:45]] for i in range(p.n) if z[i] != 0}}
                if cert["true zero"] and n < 2 and time.time() - t1 < 1.2 * share:
                    d["recount at the degree of W"] = recount(p, full, xc, deg - 2, deg - 3)
            except (ValueError, ZeroDivisionError, OverflowError, np.linalg.LinAlgError) as e:  # the 90-digit Newton left the point: not a zero
                d = {**describe(p, sy, x), "true zero": False, "V": "refinement failed", "error": repr(e)[:200], "monomials of W with every field on, by degree": {}}
            res["zeros"].append(d)
            print("seed", seed, "zero", n, json.dumps({k: w for k, w in d.items() if k != "x"}, default=float), flush=True)
        res["seconds"], res["MB"] = round(time.time() - t1), round(memory())
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(res, default=float) + "\n")
        print("seed", seed, "starts", tried, "without zero", fail, "supports", len(found), f"{time.time() - t0:.0f} s {memory():.0f} MB", flush=True)


def cont(labels, terms, char, deg, src, line, newdeg, out, amp=None, rule=None):
    """The zero LINE,INDEX of SRC with W to NEWDEG on its support: terms made of fields of the support and terms linear in one field outside it."""
    import mpmath as mp
    from allorders_point import augment, recount
    from e62f_set_full import Full
    from e62f_set_point import Many
    from e62f_set_search import Problem

    guard()
    line, idx = (int(v) for v in line.split(","))
    r = [json.loads(s) for s in open(src, encoding="utf8")][line]
    z0 = r["zeros"][idx]
    names, newdeg = list(z0["x"]), int(newdeg)
    with tempfile.TemporaryDirectory() as d:
        json.dump(names, open(d + "/set.json", "w"))
        augment(labels, terms, char, d + "/set.json", newdeg, d + "/aug.pkl")
        p = Problem(labels, d + "/aug.pkl", int(char), newdeg)
        nterm = {int(k): len(w) for k, w in zip(range(2, 99), pickle.load(open(d + "/aug.pkl", "rb"))["W"], strict=False)}
    c = p.c
    normalise(c)
    if amp:
        halfturn(c, amp, rule)
    full = Full(p, XI, r["seed of the coefficients"])
    sy = System(full)
    x = np.zeros(p.n, complex)
    for k, (a, b) in z0["x"].items():
        x[c.of[c.name.index(k)]] = complex(float(a), float(b))
    res = {"key": c.d["key"], "char": int(char), "seed of the coefficients": r["seed of the coefficients"], "from degree": int(deg), "degree of W": newdeg, "terms by degree": nterm, "V of the old zero with the new W": float(sy.res(x) @ sy.res(x)), "tries": []}
    rng, best = np.random.default_rng(5), None
    for k in range(8):
        y = x * (1 + 0.03 * k * (rng.normal(size=p.n) + 1j * rng.normal(size=p.n)))
        s = sy.solve(y)
        res["tries"].append(None if s is None else [float(s[1]), int((np.abs(s[0]) > 0).sum()), float(np.linalg.norm(s[0] - x))])
        if s is not None and (best is None or np.linalg.norm(s[0] - x) < np.linalg.norm(best - x)):
            best = s[0]
    if best is not None:
        m = Many(full)
        exact_d(m)
        z, cert = certify(p, full, m, best)
        xc = np.array([complex(a) for a in z])
        res |= {**describe(p, sy, xc), **cert, "distance to the old zero": float(np.linalg.norm(xc - x)), "x": {c.name[c.v[i]]: [str(z[i].real)[:45], str(z[i].imag)[:45]] for i in range(p.n) if z[i] != 0}}
        if cert["true zero"]:
            res["recount at the degree of W"] = recount(p, full, xc, newdeg - 2, newdeg - 3)
        del mp
    res["continues"] = bool(best is not None and res.get("true zero"))
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, default=float) + "\n")
    print(json.dumps({k: w for k, w in res.items() if k != "x"}, default=float), f"{memory():.0f} MB", flush=True)


if __name__ == "__main__" and sys.argv[1] in ("zeros", "cont"):
    {"zeros": zeros, "cont": cont}[sys.argv[1]](*sys.argv[2:])


def rank(work, key, src):
    """Every stored zero of SRC (double precision): vevs, largest |x|, Standard-Model-charged vectors left unbroken, extra unbroken Cartan generators on charged fields, matter missing by the zeros of the supports."""
    from e62f_set_search import Problem
    from wide2_chosen_checks import unbroken

    ps = {}
    for n, line in enumerate(open(src, encoding="utf8")):
        r = json.loads(line)
        if r["char"] not in ps:
            ps[r["char"]] = Problem(f"{work}/{key}.pkl", f"{work}/{key}.t{r['char']}.pkl", r["char"], 8)
        p = ps[r["char"]]
        c = p.c
        for k, z in enumerate(r.get("every zero in double precision", [])):
            on = np.zeros(p.n, bool)
            on[[c.of[c.name.index(a)] for a in z]] = True
            s = np.uint64(sum(1 << int(i) for i in np.flatnonzero(on)))
            m = p.matter(s, on)
            u = unbroken(c, on)["of them on fields with Standard Model charge (4 = only those of the Standard Model)"]
            print(json.dumps({"line": n, "index": k, "char": r["char"], "seed": r["seed of the coefficients"], "vevs": int(on.sum()), "largest |x|": round(max(abs(complex(*v)) for v in z.values()), 3), "vectors unbroken": m.get("weak", 0), "Cartan on charged fields": int(u),
                              "missing": sum(v for a, v in m.items() if a != "weak"), "what": m}), flush=True)


def point(labels, terms, char, src, where, out, amp=None, rule=None):
    """Certificate and recount of the stored double-precision zero LINE,INDEX of SRC; written as a record that wide2_chosen_checks.py reads."""
    from allorders_point import recount
    from e62f_set_full import Full
    from e62f_set_point import Many
    from e62f_set_search import Problem

    guard()
    line, idx = (int(v) for v in where.split(","))
    r = [json.loads(s) for s in open(src, encoding="utf8")][line]
    p = Problem(labels, terms, int(char), r["degree of W"])
    c = p.c
    normalise(c)
    if amp:
        halfturn(c, amp, rule)
    full = Full(p, XI, r["seed of the coefficients"])
    sy = System(full)
    x = np.zeros(p.n, complex)
    for k, v in r["every zero in double precision"][idx].items():
        x[c.of[c.name.index(k)]] = complex(*v)
    s = sy.descend(x, True)
    x = s[0] if s else x
    m = Many(full)
    exact_d(m)
    z, cert = certify(p, full, m, x)
    xc = np.array([complex(a) for a in z])
    d = {**describe(p, sy, xc), **cert, "x": {c.name[c.v[i]]: [str(z[i].real)[:45], str(z[i].imag)[:45]] for i in range(p.n) if z[i] != 0}}
    if cert["true zero"]:
        d["recount at the degree of W"] = recount(p, full, xc, r["degree of W"] - 2, r["degree of W"] - 3)
    res = {k: v for k, v in r.items() if k not in ("zeros", "every zero in double precision")} | {"from": where, "zeros": [d]}
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, default=float) + "\n")
    print(json.dumps({k: w for k, w in d.items() if k != "x"}, default=float), flush=True)


if __name__ == "__main__" and sys.argv[1] in ("rank", "point"):
    {"rank": rank, "point": point}[sys.argv[1]](*sys.argv[2:])


def breakv(labels, terms, char, src, where, tries, out):
    """From the certified zero LINE,INDEX of SRC: the partner fields of the vectors with Standard Model charge that it leaves unbroken are switched on with small random
    values and the point is solved again. Every different zero with exactly the Standard Model group is certified, recounted and written to OUT as a record of `zeros`."""
    from allorders_point import recount
    from e62f_set_full import Full
    from e62f_set_point import Many
    from e62f_set_search import Problem

    guard()
    line, idx = (int(v) for v in where.split(","))
    r = [json.loads(q) for q in open(src, encoding="utf8")][line]
    deg = r["degree of W"]
    p = Problem(labels, terms, int(char), deg)
    c = p.c
    normalise(c)
    full = Full(p, XI, r["seed of the coefficients"])
    sy = System(full)
    x0 = np.zeros(p.n, complex)
    for k, (a, b) in r["zeros"][idx]["x"].items():
        x0[c.of[c.name.index(k)]] = complex(float(a), float(b))
    on0 = np.abs(x0) > 0
    dead = sorted({j for z in p.eatk if not any(on0[j] for j in z) for j in z})
    rng, found, fail = np.random.default_rng(11), {}, 0
    for t in range(int(tries)):
        x = x0.copy()
        pick = [j for j in dead if rng.random() < rng.uniform(0.3, 1.0)] or dead
        x[pick] = 10 ** rng.uniform(-2.5, -0.5) * (rng.normal(size=len(pick)) + 1j * rng.normal(size=len(pick)))
        if t % 2:  # and some other fields that are off
            off = np.flatnonzero(~on0)
            more = off[rng.random(len(off)) < 0.3]
            x[more] = 10 ** rng.uniform(-2.5, -1) * (rng.normal(size=len(more)) + 1j * rng.normal(size=len(more)))
        s = sy.solve(x)
        if s is None or not clean(p, s[0]):
            fail += 1
            continue
        found[tuple(np.flatnonzero(np.abs(s[0]) > 0))] = s[0]
    print("partners off at the start", [c.name[c.v[j]] for j in dead], "tries", tries, "without a clean zero", fail, "different clean supports", len(found), flush=True)
    desc = sorted(((describe(p, sy, x), x) for x in found.values()), key=lambda z: (sum(z[0]["matter missing by zeros of the supports (masses to 8 vevs, Yukawas to 7)"].values()), z[0]["largest |x|"]))
    res = {k: v for k, v in r.items() if k not in ("zeros", "every zero in double precision", "all supports: (vevs, largest |x|, matter missing)")} | {"from": where, "tries": int(tries), "clean supports": len(found), "zeros": []}
    res["every zero in double precision"] = [{c.name[c.v[i]]: [float(x[i].real), float(x[i].imag)] for i in np.flatnonzero(np.abs(x) > 0)} for _, x in desc[:40]]
    m = Many(full)
    exact_d(m)
    for d, x in desc[:4]:
        z, cert = certify(p, full, m, x)
        xc = np.array([complex(a) for a in z])
        d = {**describe(p, sy, xc), **cert, "distance to the start": float(np.linalg.norm(xc - x0)), "x": {c.name[c.v[i]]: [str(z[i].real)[:45], str(z[i].imag)[:45]] for i in range(p.n) if z[i] != 0}}
        if cert["true zero"]:
            d["recount at the degree of W"] = recount(p, full, xc, deg - 2, deg - 3)
        res["zeros"].append(d)
        print(json.dumps({k: w for k, w in d.items() if k != "x"}, default=float), flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, default=float) + "\n")


if __name__ == "__main__" and sys.argv[1] == "breakv":
    breakv(*sys.argv[2:])


def mpzero(labels, terms, char, src, where, out):
    """Is the stored double-precision candidate LINE,INDEX of SRC a true zero? Newton entirely in mpmath (refine_mp); record as `point`, with the spectrum of the Jacobian."""
    from allorders_point import recount
    from e62f_set_full import Full
    from e62f_set_point import Many
    from e62f_set_search import Problem

    guard()
    t0 = time.time()
    line, idx = (int(v) for v in where.split(","))
    r = [json.loads(q) for q in open(src, encoding="utf8")][line]
    p = Problem(labels, terms, int(char), r["degree of W"])
    c = p.c
    normalise(c)
    full = Full(p, XI, r["seed of the coefficients"])
    sy = System(full)
    x = np.zeros(p.n, complex)
    for k, v in r["every zero in double precision"][idx].items():
        x[c.of[c.name.index(k)]] = complex(*v)
    s = sy.descend(x, True)
    x = s[0] if s else x
    m = Many(full)
    exact_d(m)
    z, cert = certify_once(p, full, m, x, refine_mp)
    xc = np.array([complex(a) for a in z])
    sp = refine_mp.spectrum
    d = {**describe(p, sy, xc), **cert, "log10 V of every step": [round(float(h), 1) for h in cert.pop("log10 V by step", [])], "log10 of the singular values of the Jacobian over the largest": [round(v, 1) for v in sp],
         "x": {c.name[c.v[i]]: [str(z[i].real)[:45], str(z[i].imag)[:45]] for i in range(p.n) if z[i] != 0}}  # fmt: skip
    if cert["true zero"]:
        d["recount at the degree of W"] = recount(p, full, xc, r["degree of W"] - 2, r["degree of W"] - 3)
    res = {k: v for k, v in r.items() if k not in ("zeros", "every zero in double precision", "all supports: (vevs, largest |x|, matter missing)")} | {"from": where, "Newton": "mpmath", "zeros": [d]}
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res, default=float) + "\n")
    print(where, json.dumps({k: w for k, w in d.items() if k not in ("x", "recount at the degree of W")}, default=float), f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__" and sys.argv[1] == "mpzero":
    mp_dps = __import__("mpmath").mp
    mp_dps.dps = 90
    mpzero(*sys.argv[2:])
