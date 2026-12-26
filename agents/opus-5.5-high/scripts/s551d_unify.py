# ruff: noqa: E501
"""551D40AD725A, best degree-7 point: can the same vacuum generate the octet and W3 masses that the forces need? (task 551d-unify)

The zero set of F = D = 0 of the stored W (cut at degree 7) around the stored point, followed in double precision and
certified in 50 digits; the octet and W3 masses as functions on it; the forces target; the other checks at the points found.
Running, pair masses, proton and neutrino code are those of s551d_checks.py / s551d_thr_forces.py, unchanged.

  local  CERT DIR OUT.json            flat directions at the stored point, the mass monomials, first-order reach
  target DIR THR.json OUT.json        the target region in the plane (octet, W3) and the one-loop relation
  reach  CERT DIR OUT.json            free sampling of the zero set and directed paths (the monomials a and b)
  joint  CERT DIR THR.json OUT.json N per draw: the point tuned on the zero set, all checks there, three residuals
  delta  DIR THR.json JOINT.json OUT  sensitivity to a differential threshold
  all    CERT DIR THR.json PREFIX N [C6]  C6: the computed coefficient of the degree-6 mass term of the octet and W3, the same for both (table units);
  all    CERT DIR THR.json PREFIX N   the five steps on any stored certificate (point and W coefficients), results in PREFIX_*.json
DIR is the folder of s551d_second.py / s551d_checks.py. Stops above 190 MB of private bytes (b565_second_terms.guard).
"""

import gzip
import json
import sys
from collections import Counter
from math import log, pi
from pathlib import Path

import mpmath as mp
import numpy as np
import s551d_checks as ck
import s551d_second as s
import s551d_thr_forces as tf

bt, be = s.bt, s.be
RNG = np.random.default_rng

say = bt.say
N = 62
BOUND = 0.5
I29, I42, IB, I120 = 29, 42, (5, 19, 20, 50), 56
SUPPORT = [False]                                                        # True: fields that are off at the stored point stay off (every path stays in its support)
DROP = set()                                                             # rows of the term table taken out (terms that an exact zero rule removes)
COEF6 = [None]                                                           # the computed coefficient of the degree-6 mass term of the octet and of W3 (equal), if given


class Zero:
    """F = D = 0 of the stored W: residual, Jacobian, projection, certification."""

    def __init__(self, cert_path):
        mp.mp.dps = 60                                                       # before any number is read: at the default 15 digits W and the vevs were rounded (points up to e52aca51 are zeros of that rounded W)
        self.cert = cert = bt.load_cert(cert_path)
        self.name = next(iter(cert["points"]))
        self.w_mp = {m: mp.mpc(mp.mpf(a), mp.mpf(b)) for m, (a, b) in be.cert_w(cert).items()}
        self.w = [(Counter(m), complex(z)) for m, z in self.w_mp.items()]
        self.q, self.xi = np.array(cert["Q"], float), np.array(cert["xi"], float)

        self.roots = cert["roots"]
        self.v0_mp = be.load_points(cert)[self.name]
        self.v0 = np.array([complex(t) for t in self.v0_mp])
        # The stored xi is a double-precision vector; the stored point solves D = 0 with the exact one. So xi is taken from the stored point itself, in 60 digits:
        # sum_i q_ia |v_i|^2. (With the rounded xi a point of 551d-real, where D forces three fields to vanish exactly, has V = 1e-33.)
        mp.mp.dps = 60
        self.xi_mp = [sum(abs(self.v0_mp[i]) ** 2 * mp.mpf(float(self.q[i, a])) for i in range(N)) for a in range(len(self.xi))]
        assert max(abs(float(t) - x) for t, x in zip(self.xi_mp, self.xi, strict=True)) < 1e-12, "xi of the stored point differs from the stored xi"
        self.xi = np.array([float(t) for t in self.xi_mp])
        self.nd, self.nr = len(self.xi), len(self.roots)
        self.off = np.flatnonzero(self.v0 == 0) if SUPPORT[0] else np.zeros(0, int)
        # A U(1) under which no field of the support is charged has D identically zero there; with the stored (rounded) charges it is noise of 1e-17. Those directions are projected out of D.
        self.dproj = np.eye(self.nd)
        if SUPPORT[0]:
            _, sq, vq = np.linalg.svd(self.q[self.v0 != 0])
            for w in vq[np.r_[sq, np.zeros(self.nd - len(sq))] < 1e-12]:
                self.dproj -= np.outer(w, w)
        self.unbroken = int(round(self.nd - np.trace(self.dproj)))

    def tables(self):
        """Index tables of the first and second derivatives of W: rows of positions padded with N (a dummy field equal to 1)."""
        t1, t2 = [], []
        for cnt, c in self.w:
            for i, e in cnt.items():
                m1 = cnt - Counter([i])
                t1.append((i, c * e, sorted(m1.elements())))
                for j, e2 in m1.items():
                    t2.append((i, j, c * e * e2, sorted((m1 - Counter([j])).elements())))
        pad = lambda rows, w: np.array([r + [N] * (w - len(r)) for r in rows], int)  # noqa: E731
        top = max(sum(cnt.values()) for cnt, _ in self.w)
        self.i1, self.c1, self.m1 = np.array([a[0] for a in t1]), np.array([a[1] for a in t1]), pad([a[2] for a in t1], top - 1)
        self.i2, self.j2, self.c2, self.m2 = np.array([a[0] for a in t2]), np.array([a[1] for a in t2]), np.array([a[2] for a in t2]), pad([a[3] for a in t2], top - 2)

    def fh(self, v, hess=True):
        if not hasattr(self, "i1"):
            self.tables()
        ve = np.append(v, 1.0)
        f = np.zeros(N, complex)
        np.add.at(f, self.i1, self.c1 * ve[self.m1].prod(1))
        h = np.zeros((N, N), complex)
        if hess:
            np.add.at(h, (self.i2, self.j2), self.c2 * ve[self.m2].prod(1))
        return f, h

    def res(self, v):
        f, _ = self.fh(v, False)
        d = self.dproj @ ((np.abs(v) ** 2) @ self.q - self.xi)
        rt = [sum(np.conj(v[i]) * zz * v[j] for i, j, zz in r) for r in self.roots]
        return np.r_[f.real, f.imag, d / 2**0.5, np.real(rt), np.imag(rt)]

    def jac(self, v):
        _, h = self.fh(v)
        j = np.zeros((2 * N + self.nd + 2 * self.nr, 2 * N))
        j[:N, :N], j[:N, N:], j[N : 2 * N, :N], j[N : 2 * N, N:] = h.real, -h.imag, h.imag, h.real
        j[2 * N : 2 * N + self.nd, :N] = self.dproj @ (2 * self.q * v.real[:, None]).T / 2**0.5
        j[2 * N : 2 * N + self.nd, N:] = self.dproj @ (2 * self.q * v.imag[:, None]).T / 2**0.5
        for k, r in enumerate(self.roots):
            row = np.zeros(2 * N, complex)
            for a, b, zz in r:
                row[b] += np.conj(v[a]) * zz
                row[N + b] += 1j * np.conj(v[a]) * zz
                row[a] += zz * v[b]
                row[N + a] += -1j * zz * v[b]
            j[2 * N + self.nd + 2 * k], j[2 * N + self.nd + 2 * k + 1] = row.real, row.imag
        j[:, self.off] = 0                                                   # with SUPPORT: no step ever moves a field that is off (least-norm steps, null directions)
        j[:, N + self.off] = 0
        return j

    def gauge(self, v):
        g = [np.r_[-(self.q[:, a] * v).imag, (self.q[:, a] * v).real] for a in range(self.nd)]
        for r in self.roots:
            e = np.zeros((N, N), complex)
            for a, b, zz in r:
                e[a, b] += zz
            for gen in (e - e.conj().T, 1j * (e + e.conj().T)):
                d = gen @ v
                g.append(np.r_[d.real, d.imag])
        return np.array(g)

    def solve(self, v, extra=None, tol=1e-13, iters=60, maxstep=0.05):
        """Gauss-Newton with least-norm steps onto {res = 0, extra = 0}. extra(v) -> (complex residuals, complex gradients wrt v, holomorphic)."""
        for _ in range(iters):
            r, j = self.res(v), self.jac(v)
            if extra is not None:
                er, eg = extra(v)
                eg = eg.copy()
                eg[:, self.off] = 0
                r = np.r_[r, np.real(er), np.imag(er)]
                j = np.vstack([j, np.c_[eg.real, -eg.imag], np.c_[eg.imag, eg.real]])
            nr = np.linalg.norm(r)
            if nr < tol:
                return v, nr, True
            sc = (lambda nn: np.where(nn < 1e-12, 1.0, nn))(np.linalg.norm(j, axis=1)) if extra is not None else 1.0
            step = -np.linalg.lstsq(j / (sc[:, None] if extra is not None else 1.0), r / sc, rcond=1e-11)[0]
            step[self.off] = step[N + self.off] = 0
            big = np.abs(step).max()
            if big > maxstep:
                step *= maxstep / big
            v = v + step[:N] + 1j * step[N:]
        return v, float(np.linalg.norm(self.res(v))), False

    def potential(self, v):
        """V in 50 digits at an mp point."""
        f = [mp.mpc(0)] * N
        for m, zc in self.w_mp.items():
            _, g = be.gradient(m, zc, v)
            for i, t in g.items():
                f[i] += t
        mod = [abs(t) ** 2 for t in v]
        dt = [sum(mod[i] * mp.mpf(float(self.q[i, a])) for i in range(N)) - self.xi_mp[a] for a in range(self.nd)]
        if self.unbroken:
            dt = [sum(mp.mpf(float(self.dproj[a, c])) * dt[c] for c in range(self.nd)) for a in range(self.nd)]
        rt = [sum(mp.conj(v[i]) * mp.mpf(float(zz)) * v[j] for i, j, zz in r) for r in self.roots]
        return f, dt, rt, sum(abs(t) ** 2 for t in f) + sum(t**2 for t in dt) / 2 + sum(abs(t) ** 2 for t in rt)

    def certify(self, v, rounds=40, alpha=None, beta=None, trace=None):
        """Refine a double-precision zero in 50 digits (Jacobian in double, recomputed each round): the mp point and its V.
        alpha, beta: hold x29 x42 = alpha and x5 x19 x20 x50 = beta (complex) exactly during the refinement."""
        mp.mp.dps = 50
        x = [mp.mpc(t.real, t.imag) for t in v]
        ex = extra_ab(alpha, beta) if (alpha is not None or beta is not None) else None
        pot = None
        for _ in range(rounds):
            f, dt, rt, pot = self.potential(x)
            er = []
            if alpha is not None:
                er.append(x[I29] * x[I42] - mp.mpc(alpha.real, alpha.imag))
            if beta is not None:
                er.append(x[IB[0]] * x[IB[1]] * x[IB[2]] * x[IB[3]] - mp.mpc(beta.real, beta.imag))
            if trace is not None:
                trace.append((float(pot), [float(abs(t)) for t in er]))
            tot = pot + sum(abs(t) ** 2 for t in er)
            if tot < mp.mpf(10) ** -80:
                break
            vd = np.array([complex(t) for t in x])
            j = self.jac(vd)
            scale = max(float(mp.sqrt(tot)), 1e-300)
            r = np.r_[[float(mp.re(t) / scale) for t in f], [float(mp.im(t) / scale) for t in f], [float(t / scale) / 2**0.5 for t in dt], [float(mp.re(t) / scale) for t in rt], [float(mp.im(t) / scale) for t in rt]]
            if ex is not None:
                _, eg = ex(vd)
                eg = eg.copy()
                eg[:, self.off] = 0
                r = np.r_[r, [float(mp.re(t) / scale) for t in er], [float(mp.im(t) / scale) for t in er]]
                j = np.vstack([j, np.c_[eg.real, -eg.imag], np.c_[eg.imag, eg.real]])
                sc = np.linalg.norm(j, axis=1)
                sc = np.where(sc < 1e-12, 1.0, sc)
                j, r = j / sc[:, None], r / sc
            step = -np.linalg.lstsq(j, r, rcond=1e-13)[0]
            step[self.off] = step[N + self.off] = 0
            x = [x[i] + mp.mpf(scale) * mp.mpc(step[i], step[N + i]) for i in range(N)]
        return x, float(pot)


def mass_terms(out, cert, f62):
    """Mass terms of the octet and of W3 to 5 vevs (total degree 7), complete rules: list of (positions of the vevs, exact octet, exact W3 or None)."""
    with gzip.open(Path(out) / "tensor_terms.json.gz", "rt", encoding="utf8") as h:
        tt = json.load(h)
    tab = s.exact_table()
    res = {}
    for nm in ("Moctet", "MW3"):
        legs = [tt["legs"][nm][a][0][1] for a in range(2)]
        for r in tt["rows"]:
            if r[0] == nm and r[2] <= 5:
                key = tuple(r[4])
                st = tuple(sorted([*legs, *(f62[k] for k in r[4])]))
                res.setdefault(key, {})[nm] = tab.get(st) if 2 + r[2] <= 4 else None
    return res


def monos(v, keys):
    return np.array([np.prod(v[list(k)]) if k else 1.0 for k in keys])


def setup(cert_path, out):
    z = Zero(cert_path)
    _, _, f62, _, _ = bt.setup(cert_path)
    mt = mass_terms(out, z.cert, f62)
    return z, f62, mt


def local(cert_path, out, dest):
    z, f62, mt = setup(cert_path, out)
    v = z.v0
    names = [f["name"] for f in z.cert["fields"]]
    _, h = z.fh(v)
    hs = np.linalg.svd(h, compute_uv=False)
    j = z.jac(v)
    live = np.setdiff1d(np.arange(2 * N), np.r_[z.off, N + z.off])       # with SUPPORT the coordinates of the fields that are off are not variables
    u, sv, vl = np.linalg.svd(j[:, live])
    vt = np.zeros((len(live), 2 * N))
    vt[:, live] = vl
    g = z.gauge(v)
    res = {"paths and flat directions restricted to the support of the stored point": SUPPORT[0], "fields on": int((np.abs(v) > 0).sum()), "largest vev": float(np.abs(v).max()), "second derivatives of W: singular values": hs.tolist(),
           "rank of the second derivatives (above 1e-12; above 1e-6)": [int((hs > 1e-12).sum()), int((hs > 1e-6).sum())],
           "real Jacobian of (F, D): singular values below 1e-5": sv[sv < 1e-5].tolist(), "broken gauge directions (real)": int(np.linalg.matrix_rank(g, 1e-9)), "U(1) directions under which no field of the support is charged (D projected out)": z.unbroken, "largest |J . gauge|": float(np.abs(j @ g.T).max())}
    for tol in (1e-12, 1e-6):
        rk = int((sv > tol).sum())
        res[f"flat directions with singular values up to {tol:g}: real null dimension, complex dimension after the gauge directions"] = [len(live) - rk, (len(live) - rk - res["broken gauge directions (real)"]) / 2]
    rk = int((sv > 1e-12).sum())
    null = vt[rk:].T                                                     # (124, d)
    gq = np.linalg.svd(g.T, full_matrices=False)[0][:, : res["broken gauge directions (real)"]]
    null = null - gq @ (gq.T @ null)
    uu, ss, _ = np.linalg.svd(null, full_matrices=False)
    flat = uu[:, ss > 1e-8]                                              # physical flat directions, orthonormal
    cflat = flat[:N] + 1j * flat[N:]
    res["share of each field in the flat directions (norm of its row; fields with more than 1e-6)"] = {names[i]: [float(np.linalg.norm(cflat[i])), float(abs(v[i]))] for i in range(N) if np.linalg.norm(cflat[i]) > 1e-6}
    res["fields off at the point with no flat direction at first order"] = [names[i] for i in range(N) if v[i] == 0 and np.linalg.norm(cflat[i]) <= 1e-6]
    keys = sorted(mt, key=lambda k: (len(k), k))
    val = monos(v, keys)
    res["mass monomials of the octet and of W3 (the same set), to 5 vevs"] = [{"fields": [names[i] for i in k], "positions": list(k), "total degree": 2 + len(k), "exact coefficient (octet, W3)": [mt[k].get("Moctet"), mt[k].get("MW3")],
                                                                              "in both lists": len(mt[k]) == 2, "value at the stored point": float(abs(val[a]))} for a, k in enumerate(keys)]
    # first-order change of a = x29 x42 and of ln b along the flat directions
    da = v[I42] * cflat[I29]
    dlnb = sum(cflat[i] / v[i] for i in IB)
    res["first order: largest |d a| per unit step (a = x29 x42)"] = float(np.abs(da).max())
    res["first order: largest |d ln b| per unit step (b = x5 x19 x20 x50)"] = float(np.abs(dlnb).max())
    res["vevs of the fields of b and of a"] = {names[i]: float(abs(v[i])) for i in (*IB, I29, I42)}
    c = bt.setup(cert_path)[0]
    res["hidden positive roots, of them with hypercharge (then s551d_second.Full would be too strict)"] = [len(c.hroots), int(sum(1 for r in c.hroots if (r @ c.g @ c.y36) != 0))]
    _, h = z.fh(v)
    res["second derivatives of W that tie x29 to another field at the stored point (above 1e-3)"] = {names[j_]: float(abs(h[I29, j_])) for j_ in range(N) if abs(h[I29, j_]) > 1e-3}
    res["monomials of W of degree 3 and 4 with x29"] = [[names[k] for k in sorted(cnt.elements())] for cnt, _ in z.w if I29 in cnt and sum(cnt.values()) <= 4]
    Path(dest).write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({k: v_ for k, v_ in res.items() if "singular values" not in k and not k.startswith("mass monomials") and not k.startswith("share")}, indent=1))


def extra_ab(alpha, beta):
    """Two holomorphic conditions: x29 x42 = alpha, ln(x5 x19 x20 x50) = ln beta (beta None: only the first; alpha None: only the second)."""

    def f(v):
        r, g = [], []
        if alpha is not None:
            row = np.zeros(N, complex)
            row[I29], row[I42] = v[I42], v[I29]
            r.append(v[I29] * v[I42] / alpha - 1)
            g.append(row / alpha)
        if beta is not None:
            row = np.zeros(N, complex)
            b = np.prod(v[list(IB)])
            for i in IB:
                row[i] = b / v[i]
            r.append(b / beta - 1)
            g.append(row / beta)
        return np.array(r), np.array(g)

    return f


def follow_make(z, v, make, steps=40, bound=BOUND, log_path=None, keep=None):
    """Path on the zero set: make(t), t in (0, 1], gives the extra holomorphic conditions. Returns (v, fraction reached, why)."""
    t, dt, why = 0.0, 1.0 / steps, "reached"
    while t < 1 - 1e-12:
        tn = min(1.0, t + dt)
        w, nr, ok = z.solve(v, make(tn), tol=1e-13, iters=40, maxstep=0.03)
        if ok and np.abs(w).max() <= bound:
            v, t = w, tn
            if keep is not None:
                keep.append((t, v.copy()))
            dt = min(dt * 1.5, 1.0 / steps * 4)
            if log_path is not None:
                log_path.append((t, float(np.abs(v).max()), float(abs(np.prod(v[list(IB)]))), float(abs(v[I29] * v[I42]))))
        else:
            dt /= 2
            if dt < 1e-5:
                why = "vev bound" if ok else "no zero found (Newton fails)"
                break
    return v, t, why


def follow(z, v, alpha1, beta1, steps=40, bound=BOUND, log_path=None, keep=None):
    """From v to (a, b) = (alpha1, beta1): geometric in b, linear in a (None: that condition is absent)."""
    a0, b0 = v[I29] * v[I42], np.prod(v[list(IB)])

    def make(tn):
        al = None if alpha1 is None else (a0 + (alpha1 - a0) * tn if a0 != 0 else alpha1 * tn)
        return extra_ab(al, None if beta1 is None else b0 * (beta1 / b0) ** tn)

    return follow_make(z, v, make, steps, bound, log_path, keep)


def follow_field(z, v, i, factor, steps=40):
    """The single vev x_i multiplied by factor (geometric path), everything else free on the zero set."""
    x0 = v[i]

    def make(tn):
        tg = x0 * factor**tn

        def f(w):
            row = np.zeros(N, complex)
            row[i] = 1 / tg
            return np.array([w[i] / tg - 1]), np.array([row])

        return f

    return follow_make(z, v, make, steps)


def lower_b(z, v0, size, field=None):
    """A point of the branch a = 0 with |b| = size: by the least-norm path (field None) or by shrinking one of the four vevs of b first."""
    b0 = np.prod(v0[list(IB)])
    v, fr, why = v0, 1.0, "reached"
    if field is not None:
        v, fr, why = follow_field(z, v0, field, size / abs(b0), steps=40)
        if fr < 1:
            return v, fr, why, None
    b1 = np.prod(v[list(IB)])
    beta = b1 * size / abs(b1)
    v, fr, why = follow(z, v, None, beta, steps=40)
    return v, fr, why, beta


def reach(cert_path, out, dest):
    z, f62, mt = setup(cert_path, out)
    names = [f["name"] for f in z.cert["fields"]]
    v0 = z.v0
    rng = RNG(7766)
    res = {}
    assert names[I120] == "(120, 0)" and names[I29] == "(62, 0)"
    # ---- (i) free sampling: random flat direction, step, projection back
    keys = sorted(mt, key=lambda k: (len(k), k))
    pts = []
    for trial in range(240):
        v = v0.copy()
        length = 10 ** rng.uniform(-2, 0.3)
        nstep = max(4, int(length / 0.02))
        ok = True
        for it in range(nstep):
            live = np.setdiff1d(np.arange(2 * N), np.r_[z.off, N + z.off])
            _, s1, vl = np.linalg.svd(z.jac(v)[:, live])
            null = np.zeros((len(live) - int((s1 > 1e-6).sum()), 2 * N))
            null[:, live] = vl[int((s1 > 1e-6).sum()):]
            if trial % 2 == 0 or it == 0:
                d = null.T @ rng.normal(size=len(null))
                d /= np.linalg.norm(d)
            else:
                d = null.T @ (null @ d)
                d /= np.linalg.norm(d)
            w, nr, good = z.solve(v + (length / nstep) * (d[:N] + 1j * d[N:]), tol=1e-13)
            if not good or np.abs(w).max() > BOUND:
                ok = False
                break
            v = w
        m = monos(v, keys)
        pts.append({"length asked": float(length), "completed": ok, "distance from the stored point": float(np.linalg.norm(v - v0)), "largest vev": float(np.abs(v).max()), "fields on": int((np.abs(v) > 1e-12).sum()),
                    "|x29|": float(abs(v[I29])), "|a|": float(abs(v[I29] * v[I42])), "|b|": float(abs(np.prod(v[list(IB)]))), "|monomials|": np.abs(m).tolist(), "residual": float(np.linalg.norm(z.res(v)))})
        bt.guard()
        if trial % 40 == 39:
            say("free sampling", trial + 1)
    bb = np.array([p["|b|"] for p in pts])
    res["free sampling"] = {"points": len(pts), "walks completed": int(sum(p["completed"] for p in pts)), "|b|: least, 5 %, median, 95 %, largest": [float(bb.min()), *np.quantile(bb, [0.05, 0.5, 0.95]).tolist(), float(bb.max())],
                            "largest |x29|": float(max(p["|x29|"] for p in pts)), "largest |a|": float(max(p["|a|"] for p in pts)), "largest distance from the stored point": float(max(p["distance from the stored point"] for p in pts)),
                            "largest of the five degree-7 monomials": float(max(max(p["|monomials|"][2:]) for p in pts)), "list": pts}
    say("free sampling done", json.dumps({k: v_ for k, v_ in res["free sampling"].items() if k != "list"}))
    # ---- (ii) directed: b down, at a = 0
    b0 = np.prod(v0[list(IB)])
    path = []
    vb, frac, why = follow(z, v0, None, b0 * 1e-12, steps=96, log_path=path)
    x, pot = z.certify(vb)
    res["directed: b lowered at a = 0"] = {"asked": "12 decades", "decades reached": 12 * frac, "why it stops": why, "|b| at the end": float(abs(np.prod(vb[list(IB)]))), "largest vev at the end": float(np.abs(vb).max()),
                                          "vevs of the fields of b at the end": {names[i]: float(abs(vb[i])) for i in IB}, "V in 50 digits at the end": pot, "fields on": int((np.abs(vb) > 1e-14).sum()),
                                          "path (fraction, largest vev, |b|, |a|)": path[:: max(1, len(path) // 40)]}
    say("b down", json.dumps({k: v_ for k, v_ in res["directed: b lowered at a = 0"].items() if not k.startswith("path")}))
    # ---- (iii) directed: a switched on at the stored b, then at the lowered b
    for tag, vs in (("at the stored point", v0), ("at the end of the b path", vb)):
        out_ = {}
        for la in (-12, -10, -8, -6, -4, -3, -2):
            va, frac, why = follow(z, vs, 10.0**la, None, steps=8)
            x, pot = z.certify(va, alpha=complex(10.0**la)) if frac == 1.0 else (None, None)
            out_[f"|a| = 1e{la}"] = {"fraction of the path": frac, "why": why, "|x29|": float(abs(va[I29])), "largest vev": float(np.abs(va).max()), "V in 50 digits, a held": pot, "|b| / |b| before": float(abs(np.prod(va[list(IB)]) / np.prod(vs[list(IB)]))),
                                     "distance moved": float(np.linalg.norm(va - vs)), "fields that were above 1e-3 and fall below a hundredth": [names[i] for i in range(N) if abs(vs[i]) > 1e-3 and abs(va[i]) < 1e-2 * abs(vs[i])]}
        res[f"directed: a switched on, b held, {tag}"] = out_
        say("a on", tag, json.dumps(out_))
    # ---- (iv) the route to x29 on: the vev of (120, 0) to 1e-13 of itself, then a on, then b down seven decades with a held
    vs, fr, why = follow_field(z, v0, I120, 1e-13, steps=60)
    _, h0 = z.fh(v0)
    _, h1 = z.fh(vs)
    route = {"vev of (120, 0) lowered": [fr, why, float(abs(vs[I120]))], "largest vev": float(np.abs(vs).max()), "largest second derivative of W on x29: before, after": [float(np.abs(h0[I29]).max()), float(np.abs(h1[I29]).max())],
             "fields that were above 1e-3 and fall below a hundredth": [names[i] for i in range(N) if abs(v0[i]) > 1e-3 and abs(vs[i]) < 1e-2 * abs(v0[i])]}
    if fr == 1:
        for la in (-9.3, -6.0, -3.0):
            al = complex(10.0**la)
            va, f2, why2 = follow(z, vs, al, None, steps=8)
            if f2 < 1:
                va, f2, why2 = follow(z, vs, al, None, steps=40)
            q = {"a on": [f2, why2]}
            if f2 == 1:
                q["V in 50 digits, a held"] = z.certify(va, alpha=al)[1]
                b1 = np.prod(va[list(IB)])
                vb2, f3, why3 = follow(z, va, al, b1 * 1e-7, steps=60)
                q["b lowered seven decades with a held"] = [f3, why3]
                if f3 == 1:
                    x, pot = z.certify(vb2, alpha=al, beta=b1 * 1e-7)
                    q |= {"V in 50 digits, a and b held": pot, "|x29| and the vevs of the fields of b": [float(abs(x[i])) for i in (I29, *IB)], "largest vev": float(max(abs(t_) for t_ in x))}
            route[f"|a| = 1e{la}"] = q
    res["directed: x29 on after the vev of (120, 0) is sent to zero"] = route
    say("route", json.dumps(route))
    Path(dest).write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")


# ---------------------------------------------------------------- the target
COMP = {"Q": [16.76], "d": [11.3, 13.6, 14.05, 15.35, 16.35, 16.74, 17.36, 17.43], "e": [17.46, 17.57], "L": [11.98, 13.38, 15.67, 16.5, 17.48], "W3": [15.88], "octet": [15.62]}
GT = np.arange(3, 18.001, 0.25)
KEY = "551D40AD725A"
_S = {}


def thr_shift(thr):
    dl = json.loads(Path(thr).read_text(encoding="utf8"))[f"formula {KEY}"]["Delta/k"][:3]
    return np.array([dl[2] * 10 / 3, dl[1] * 2, dl[0] * 2]) / 4 / pi         # Delta_a / 4 pi for (Y, weak, colour)


def plane(fa, pairs, jmin=0):
    """Least miss over x and m_S (from grid index jmin) for every (octet, W3) of GT x GT, the other pairs as given."""
    if "8" not in _S:
        _S["8"] = np.array([ck.shift("octet", [g * log(10)]) for g in GT])
        _S["3"] = np.array([ck.shift("W3", [g * log(10)]) for g in GT])
    f = ck.total(fa, {t: m for t, m in pairs.items() if t not in ("octet", "W3")})[:, jmin:]
    out = np.empty((len(GT), len(GT)))
    for a in range(len(GT)):
        out[a] = np.abs(f[None] + _S["8"][a][None, :, jmin:] + _S["3"][:, :, jmin:]).max(3).reshape(len(GT), -1).min(1)
    return out


def unfitted(fa, pairs, jmin=0):
    """(least miss, x, log10 m_S) with every mass as given."""
    g = ck.miss_grid(fa, pairs)[:, jmin:]
    if not g.size:
        return [float("nan")] * 3
    i, j = np.unravel_index(np.argmin(g), g.shape)
    return [float(g[i, j]), float(ck.XS[i]), float(np.log10(ck.FMS[jmin + j]))]


def line(fa, pairs, ratio, jmin=0):
    """Octet = m, W3 = ratio * m, m free above the floors: (least miss, log10 m)."""
    out = (9e9, None)
    for lm in np.arange(3.4, 18.001, 0.05):
        if lm + np.log10(ratio) < 3.0:
            continue
        g = unfitted(fa, pairs | {"octet": np.array([10.0**lm]), "W3": np.array([ratio * 10.0**lm])}, jmin)[0]
        if g < out[0]:
            out = (g, float(lm))
    return list(out)


def region(pl):
    """Summary of the set {miss <= 0.5} of a plane() map."""
    ok = pl <= 0.5
    rows = {f"{GT[a]:.2f}": [float(GT[ok[a]].min()), float(GT[ok[a]].max())] for a in range(len(GT)) if ok[a].any()}
    ii, jj = np.nonzero(ok)
    return {"cells (quarter decade squared)": int(ok.sum()), "W3 interval (log10 GeV) for each octet (log10 GeV)": rows,
            "least and largest log10(octet / W3) inside": [float((GT[ii] - GT[jj]).min()), float((GT[ii] - GT[jj]).max())] if ok.any() else None,
            "best cell (miss, log10 octet, log10 W3)": [float(pl.min()), *(float(GT[k]) for k in np.unravel_index(np.argmin(pl), pl.shape))]}


def dist_line(pl, ratio):
    """Least distance in decades from the line W3 = ratio * octet to the set {miss <= 0.5}."""
    ii, jj = np.nonzero(pl <= 0.5)
    return float(np.abs(GT[jj] - GT[ii] - np.log10(ratio)).min() / 2**0.5) if len(ii) else None


def target(out, thr, dest):
    sh = thr_shift(thr)
    f2 = ck.base_grid(2)
    fa = f2 - sh
    pairs = {t: 10 ** np.array(v) for t, v in COMP.items()}
    j5 = tf.jmin_of(10.96)
    res = {"Delta_a / 4 pi for (Y, weak, colour)": sh.tolist(),
           "control, first draw of the first code, masses as computed, nothing chosen: miss without thresholds (base: 1.46)": unfitted(f2, pairs), "the same with thresholds (base: 1.36)": unfitted(fa, pairs),
           "control, octet and W3 chosen, m_S at least 1e10.96 (base: 0.057 before, 0.064 after)": [tf.two(f2, pairs, j5), tf.two(fa, pairs, j5)]}
    # one-loop coefficients of D1 = F3 - F2 and D2 = 0.3 FY - 0.5 F2 per unit of ln(M_s / m) / 2 pi
    co = {}
    for t, (idx, num) in ck.TYPES.items():
        by, b2, b3 = num * idx[2], num * idx[1], num * idx[0]
        co[t] = {"b (Y, weak, colour)": [by, b2, b3], "D1": -(b3 - b2), "D2": -(0.3 * by - 0.5 * b2), "D1 + D2": -(b3 - b2) - (0.3 * by - 0.5 * b2)}
    res["one loop: change of D1 = F3 - F2, D2 = 0.3 FY - 0.5 F2 and D1 + D2 per pair, per unit of ln(M_s / m) / 2 pi"] = co
    rest = ck.total(fa, {t: m for t, m in pairs.items() if t not in ("octet", "W3")})
    ix = int(np.argmin(np.abs(ck.XS - 12.2)))
    need = {}
    for jm in range(0, len(ck.FMS), 3):
        d1, d2 = rest[ix, jm, 2] - rest[ix, jm, 1], 0.3 * rest[ix, jm, 0] - 0.5 * rest[ix, jm, 1]
        e = ck.end_of(12.2)
        # with the octet and W3 above m_S: D2 + t3 / 2 pi = 0, D1 + (2 t3 - 3 t8) / 2 pi = 0
        t3 = -2 * pi * d2
        t8 = (2 * pi * d1 + 2 * t3) / 3
        need[f"m_S = 1e{np.log10(ck.FMS[jm]):.1f}"] = {"D1, D2 of everything but the octet and W3 (thresholds subtracted)": [float(d1), float(d2)], "D1 + D2": float(d1 + d2),
                                                      "one-loop solution, both above m_S: log10 W3, log10 octet (GeV)": [float((e - t3) / log(10)), float((e - t8) / log(10))], "log10(octet / W3) = (2 pi / 3 ln 10) (-(D1 + D2))": float(-(d1 + d2) * 2 * pi / 3 / log(10))}
    res["the requirement at x = 12.2 with the other pairs of the first draw"] = need
    for tag, jm in (("m_S free", 0), ("m_S at least 1e10.96 GeV (dimension 5)", j5)):
        pl = plane(fa, pairs, jm)
        r = region(pl)
        r["line W3 = r x octet: least miss and log10 octet there, distance to the region in decades"] = {f"r = {q:g}": [*line(fa, pairs, q, jm), dist_line(pl, q)] for q in (1 / 9, 1 / 3, 1.0, 3.0, 9.0)}
        r["map (rows: octet 3 to 18 by 0.25; columns: W3 the same)"] = np.round(pl, 3).tolist()
        res[f"target region, {tag}"] = r
        bt.guard()
    Path(dest).write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({k: (v if "target region" not in k else {a: b for a, b in v.items() if not a.startswith("map")}) for k, v in res.items()}, indent=1))


# ---------------------------------------------------------------- pair masses in double precision, as functions of the vevs
class Masses:
    NAMES = (("MQ", "Q"), ("Md", "d"), ("Me", "e"), ("ML", "L"))

    def __init__(self, cert_path, out):
        _, _, _, _, rows, shape, par, _, keep, _, deg, exact = s.load_tensors(cert_path, out)
        want = {n for n, _ in self.NAMES} | {"MW3", "Moctet"}
        sel = [a for a, r in enumerate(rows) if r[0] in want and deg[a] <= 7 and keep[a] and a not in DROP and (deg[a] > 4 or abs(np.nan_to_num(exact[a])) > 1e-9)]
        self.nrows, self.sel = len(rows), np.array(sel)
        self.name = [rows[a][0] for a in sel]
        self.ent = [np.unravel_index(rows[a][1], shape[rows[a][0]]) for a in sel]
        self.pos = np.array([list(rows[a][4]) + [N] * (5 - len(rows[a][4])) for a in sel], int)
        self.fix = np.array([exact[a] if deg[a] <= 4 else np.nan for a in sel])
        self.shape, self.par = shape, par
        find = lambda nm, key: next(k for k in range(len(sel)) if self.name[k] == nm and tuple(rows[sel[k]][4]) == key)  # noqa: E731
        self.ia8, self.ib8, self.ia3, self.ib3 = find("Moctet", (I29, I42)), find("Moctet", IB), find("MW3", (I29, I42)), find("MW3", IB)

    def coef(self, law, dr):
        """The coefficients of draw dr of s551d_checks.count (same generator, same order)."""
        rng = RNG(7740 + dr)
        u1, phase = rng.uniform(0, 1, self.nrows), rng.uniform(0, 2 * np.pi, self.nrows)
        mod = 0.5 + u1 if law == "A" else 3.0 ** (2 * u1 - 1)
        out = np.where(np.isnan(self.fix), (mod * np.exp(1j * phase))[self.sel], self.fix)
        if COEF6[0] is not None:
            out[self.ib8] = out[self.ib3] = COEF6[0]
        return out

    def pairs(self, v, co):
        val = co * np.append(v, 1.0)[self.pos].prod(1)
        ten = {t: np.zeros(self.shape[t], complex) for t in set(self.name)}
        for k, nm in enumerate(self.name):
            ten[nm][self.ent[k]] += val[k]
        out = {}
        for nm, typ in self.NAMES:
            bl = s.blocks(self.par, nm)
            fp = next(p for p, (r, cc) in bl.items() if len(cc) - len(r) == 3)
            r, cc = bl[fp]
            m = np.linalg.svd(ten[nm][np.ix_(r, cc)], compute_uv=False).tolist() if len(r) else []
            r2, c2 = bl[1 - fp]
            if len(r2):
                so = np.sort(np.linalg.svd(ten[nm][np.ix_(r2, c2)], compute_uv=False))
                if nm == "ML":
                    out["mu"] = float(so[0] * s.MS)
                    so = so[1:]
                m += so.tolist()
            out[typ] = np.sort(np.array(m)) * s.MS
        out["W3"], out["octet"] = np.abs(2 * ten["MW3"]).ravel() * s.MS, np.abs(2 * ten["Moctet"]).ravel() * s.MS
        return out


class _Stop(Exception):
    pass


class _Gen:
    """The generator of count, with the uniform numbers mapped so that count's first block (law A, modulus 0.5 + u) produces the moduli of law B."""

    def __init__(self, g, law):
        self.g, self.law = g, law

    def uniform(self, lo, hi, n):
        r = self.g.uniform(lo, hi, n)
        return 3.0 ** (2 * r - 1) - 0.5 if (self.law == "B" and hi == 1) else r


class Count:
    """s551d_checks.count at another point of the zero set: same code, the point and the draw put in from outside."""

    def __init__(self, cert_path, out):
        self.cert_path, self.out, self.store, self.one, self.exact, self.calls = cert_path, out, [], None, True, 0
        cache, lt, bg, summ, sv = {}, s.load_tensors, ck.base_grid, ck.summarise, ck.svd_mp
        self.points = be.load_points

        def load(cp, o):
            if "t" not in cache:
                cache["t"] = lt(cp, o)
                cache["t"][8][list(DROP)] = False                              # keep: the terms removed by a zero rule are out of every tensor of count
                for pt_ in cache["t"][1]["points"].values():                 # certificates of 551d-real do not store V; count only uses it for a floor of 1e-12
                    pt_.setdefault("V at storing", 1e-60)
            return cache["t"]

        def grid(loops=2, tanb=10.0):
            if (loops, tanb) not in cache:
                cache[(loops, tanb)] = bg(loops, tanb)
            return cache[(loops, tanb)]

        def summarise(per):
            self.store.append(list(per))
            if self.one:
                raise _Stop
            return summ(per)

        def svd(a):
            """Small matrices in 40 digits. The 60 x 60 matrix of the N: 40 digits for the consistent order when exact is set; otherwise double precision with singular values below 1e-13 set to zero."""
            rows_ = a.rows if isinstance(a, mp.matrix) else np.asarray(a).shape[0]
            if rows_ <= 20:
                return sv(a)
            self.calls += 1
            if self.exact and self.calls % 3 == 1:
                return sv(a)
            u, sn, vh = np.linalg.svd(ck.mpm(a) if isinstance(a, mp.matrix) else np.asarray(a, complex))
            return u, np.where(sn < 1e-13, 0.0, sn), vh

        s.load_tensors, ck.base_grid, ck.summarise, ck.svd_mp = load, grid, summarise, svd

    def run(self, x, draws, offset=0, law=None, exact=True):
        """law None: both laws, as count does: {"A": [...], "B": [...]}. law "A" or "B": that law only, draw number offset: one dict."""
        self.store.clear()
        self.one, self.exact, self.calls = law, exact, 0
        s.load_tensors(self.cert_path, self.out)                             # loaded once, before the generator is replaced: the content draws its hash with it
        if x is not None:
            be.load_points = lambda cert: {next(iter(cert["points"])): x}
        np.random.default_rng = (lambda seed: _Gen(RNG(seed + offset), law)) if law else (lambda seed: RNG(seed + offset))
        try:
            ck.count(self.cert_path, self.out, draws)
        except _Stop:
            pass
        finally:
            np.random.default_rng, be.load_points = RNG, self.points
        return self.store[0][0] if law else {"A": self.store[0], "B": self.store[1]}


FLOOR = {"Q": 2500.0, "d": 2500.0, "octet": 2500.0, "e": 1000.0, "L": 1000.0, "W3": 1000.0}
T6 = ("Q", "d", "e", "L", "W3", "octet")


def items_of(o, fa, fix=None):
    """The ten items at a point from one draw of count, forces with thresholds and every mass as generated; item 8 by the experimental floors.
    fix: pair masses from Masses.pairs at the same point, used for the octet and W3 when their coefficient is given (COEF6)."""
    pr = {t: np.array(o[t]) * s.MS for t in T6}
    if fix is not None and COEF6[0] is not None:
        pr["octet"], pr["W3"] = np.array(fix["octet"]), np.array(fix["W3"])
    need = o["need"]
    jn = tf.jmin_of(need)
    un = unfitted(fa, pr, jn) if jn < len(ck.FMS) else [float("nan")] * 3
    it = dict(o["items"])
    it["4-5"] = bool(un[0] <= 0.5)
    it["8"] = bool(all(pr[t].min() > FLOOR[t] for t in T6))
    return {"items": it, "passed of ten": int(sum(it.values())), "passed of 3 to 12": int(sum(v for k, v in it.items() if k != "13")), "need": need, "miss, nothing chosen, m_S at least what dimension 5 asks": un, "miss, nothing chosen, m_S free": unfitted(fa, pr),
            "mu GeV": o["mu GeV"], "y_t": o["ratios"]["y_t"], "top weight": o["top weight"], "p6": o["consistent"]["p6"], "Dirac eV": o["consistent"]["Dirac eV"], "N without mass": o["consistent"]["N without mass"],
            "ratios": o["ratios"], "pairs log10 GeV": {t: np.round(np.log10(np.maximum(pr[t], 1e-300)), 3).tolist() for t in T6}, "pairs": {t: pr[t].tolist() for t in T6}}


def joint(cert_path, out, thr, dest, draws="12"):
    draws = int(draws)
    z, f62, mt = setup(cert_path, out)
    names = [f["name"] for f in z.cert["fields"]]
    cnt = Count(cert_path, out)
    ms = Masses(cert_path, out)
    sh = thr_shift(thr)
    f2 = ck.base_grid(2)
    fa = f2 - sh
    v0 = z.v0
    b0 = np.prod(v0[list(IB)])
    res = {"sum of |vev|^2 at the stored point": float((np.abs(v0) ** 2).sum()), "draws per law": draws, "laws": {}}
    kept = []
    follow(z, v0, None, b0 * 1e-10, steps=80, keep=kept)                  # the least-norm path that lowers b at a = 0: what else moves
    base = cnt.run(None, draws)                                           # the stored point, both laws
    k1 = min(1, draws - 1)
    chk = cnt.run(None, 1, k1, "B", exact=False)
    assert np.allclose(chk["d"], base["B"][k1]["d"], rtol=1e-12) and np.allclose(chk["yu"], base["B"][k1]["yu"], rtol=1e-12), "the one-law shortcut does not reproduce law B of count"
    say("count at the stored point done; one-law shortcut reproduces count")
    for law in ("A", "B"):
        per = []
        for dr in range(draws):
            co = ms.coef(law, dr)
            p0 = ms.pairs(v0, co)
            o0 = base[law][dr]
            ref = {t: np.array(o0[t]) * s.MS for t in T6}
            agree = max(float(np.abs(np.log(np.sort(p0[t]) / np.sort(ref[t]))).max()) for t in T6)
            if COEF6[0] is not None:
                ref["octet"], ref["W3"] = p0["octet"], p0["W3"]
            i0_ = items_of(o0, fa, p0)
            jj = min(tf.jmin_of(i0_["need"]), len(ck.FMS) - 1)
            row = {"draw": dr, "double-precision masses against count, largest |ln ratio|": agree, "stored point": {k: v for k, v in i0_.items() if k != "pairs"}}
            row["stored point"]["miss without thresholds, nothing chosen, m_S free"] = unfitted(f2, ref)
            row["stored point"]["miss, octet and W3 chosen, m_S free (miss, octet, W3, x, m_S)"] = tf.two(fa, ref)
            fit = tf.two(fa, ref, jj)
            row["stored point"]["miss, octet and W3 chosen, m_S at least what dimension 5 asks"] = fit
            c8, c3, ca = co[ms.ib8], co[ms.ib3], co[ms.ia8]
            ratio = float(abs(c3 / c8))
            row["W3 / octet on the branch a = 0 (ratio of the two degree-6 coefficients)"] = ratio
            row["line, other pairs as at the stored point: least miss, log10 octet"] = {"that ratio, m_S free": line(fa, ref, ratio, 0), "that ratio, m_S at least what dimension 5 asks": line(fa, ref, ratio, jj), "ratio 1, m_S free": line(fa, ref, 1.0, 0),
                                                                                       "ratio 1, m_S at least what dimension 5 asks": line(fa, ref, 1.0, jj)}
            pl = plane(fa, ref, jj)
            pf = plane(fa, ref, 0)
            row["distance in decades from the line to the target region (that ratio, ratio 1): m_S at least what dimension 5 asks; m_S free"] = [[dist_line(pl, ratio), dist_line(pl, 1.0)], [dist_line(pf, ratio), dist_line(pf, 1.0)]]
            row["target region with m_S at least what dimension 5 asks: cells, least and largest log10(octet / W3)"] = [int((pl <= 0.5).sum()), *(region(pl)["least and largest log10(octet / W3) inside"] or [None, None])]
            if dr == 0:
                tr = []
                for t_, vv in kept[:: max(1, len(kept) // 16)]:
                    pp = ms.pairs(vv, co)
                    tr.append({"decades of b lowered": 10 * t_, "octet, W3 log10 GeV": [float(np.log10(pp["octet"][0])), float(np.log10(pp["W3"][0]))], "lightest Q, d, e, L log10 GeV": [float(np.log10(max(pp[t].min(), 1e-300))) for t in ("Q", "d", "e", "L")],
                               "mu log10 GeV": float(np.log10(max(pp["mu"], 1e-300))), "largest vev": float(np.abs(vv).max()), "miss, nothing chosen, m_S free": unfitted(fa, {t: pp[t] for t in T6})[0]})
                row["along the least-norm path that lowers b at a = 0"] = tr

            def finish(v, alpha, beta, info, exact, dr=dr, law=law, co=co):
                """Certify in 50 digits and run every check of count at the point, for this draw."""
                x, pot = z.certify(v, alpha=alpha, beta=beta)
                xd = np.array([complex(t) for t in x])
                info |= {"V in 50 digits": pot, "certified (V < 1e-50)": bool(pot < 1e-50), "largest vev": float(np.abs(xd).max()), "distance from the stored point": float(np.linalg.norm(xd - v0)), "fields on": int((np.abs(xd) > 0).sum()),
                         "|x29|, |x48|": [float(abs(xd[I29])), float(abs(xd[IB[2]]))], "vevs of the four fields of b": [float(abs(xd[i])) for i in IB],
                         "fields that were above 1e-3 and fall below a hundredth": [names[i] for i in range(N) if abs(v0[i]) > 1e-3 and abs(xd[i]) < 1e-2 * abs(v0[i])]}
                o1 = cnt.run(x, 1, dr, law, exact)
                io = items_of(o1, fa, ms.pairs(xd, co))
                info["checks"] = {k: v_ for k, v_ in io.items() if k != "pairs"}
                info["neutral states counted in 40 digits"] = bool(exact)
                info["pairs"] = io["pairs"]
                return info, x

            # ---- points on the branch a = 0: |b| moved until the octet sits at the best place of the line (one real number used), five routes
            routes = {}
            for fld in (None, *IB):
                tag = "least-norm path" if fld is None else f"by the vev of {names[fld]}"
                tgt, others, info, v1, beta = line(fa, ref, ratio, 0), ref, {}, None, None
                for it in range(3):
                    size = 10.0 ** tgt[1] / s.MS / 2 / abs(c8)
                    if size > 20 * abs(b0):
                        info["status"] = "the line optimum asks b more than 20 times the stored one: not followed"
                        v1 = None
                        break
                    v1, fr, why, beta = lower_b(z, v0, size, fld)
                    if fr < 1:
                        info["status"] = f"path stops at {fr:.3f}: {why}"
                        v1 = None
                        break
                    pt = ms.pairs(v1, co)
                    others = {t: pt[t] for t in T6}
                    info |= {"status": "on the zero set in double precision", "asked: least miss on the line, log10 octet": tgt, "rounds": it + 1, "miss there, nothing chosen, m_S free (double precision masses)": unfitted(fa, others)}
                    new = line(fa, others, ratio, 0)
                    if abs(new[1] - tgt[1]) < 0.1:
                        break
                    tgt = new
                if v1 is not None:
                    info, x = finish(v1, None, beta, info, False)
                    info["_x"] = x
                routes[tag] = info
            good = [k for k, q in routes.items() if "checks" in q and q["certified (V < 1e-50)"]]
            if good:
                bk = max(good, key=lambda k: (routes[k]["checks"]["passed of 3 to 12"], -routes[k]["checks"]["miss, nothing chosen, m_S free"][0]))
                o1 = cnt.run(routes[bk]["_x"], 1, dr, law, True)
                routes[bk]["checks"] = {k: v_ for k, v_ in items_of(o1, fa, ms.pairs(np.array([complex(t_) for t_ in routes[bk]["_x"]]), co)).items() if k != "pairs"}
                routes[bk]["neutral states counted in 40 digits"] = True
                row["best line point"] = bk
            for q in routes.values():
                q.pop("_x", None)
            row["line points (branch a = 0, masses as generated)"] = routes
            # ---- the tuned point: a and b such that the octet and W3 masses are the fitted ones, all on the zero set (needs c8 != c3)
            tuned = {"status": "not found"}
            tgt, v, alpha, beta = fit, v0, None, None
            for rnd in range(3):
                if abs(c8 - c3) < 1e-12:
                    tuned = {"status": "not possible: the two degree-6 coefficients are equal, so no choice of a and b separates the two masses"}
                    v = None
                    break
                m8, m3 = 10.0 ** tgt[1] / s.MS, 10.0 ** tgt[2] / s.MS
                beta = (m8 - m3) / 2 / (c8 - c3)
                alpha = (m3 / 2 - c3 * beta) / ca
                if rnd == 0:
                    # x29 is tied to (9, 0) by the vev of (120, 0) (cubic term of W): first that vev is sent to 1e-13 of itself, then x29 is switched on
                    vs, fr, why = follow_field(z, v0, I120, 1e-13, steps=60)
                    if fr < 1:
                        tuned = {"status": f"sending the vev of (120, 0) to zero stops at {fr:.3f}: {why}"}
                        v = None
                        break
                    va, fr, why = follow(z, vs, alpha, None, steps=8)
                    if fr < 1:
                        va, fr, why = follow(z, vs, alpha, None, steps=40)
                    if fr < 1:
                        tuned = {"status": f"switching x29 on stops at {fr:.3f}: {why}"}
                        v = None
                        break
                    v, fr, why = follow(z, va, alpha, beta, steps=60)
                else:
                    v, fr, why = follow(z, v, alpha, beta, steps=20)
                if fr < 1:
                    tuned = {"status": f"lowering b with x29 on stops at {fr:.3f} (round {rnd}): {why}"}
                    v = None
                    break
                pt = ms.pairs(v, co)
                un = unfitted(fa, {t: pt[t] for t in T6}, jj)
                tuned = {"status": "on the zero set in double precision", "rounds": rnd + 1, "alpha": [alpha.real, alpha.imag], "beta": [beta.real, beta.imag], "miss, nothing chosen (double precision masses, m_S at least the stored need)": un,
                         "octet, W3 log10 GeV": [float(np.log10(pt["octet"][0])), float(np.log10(pt["W3"][0]))], "asked": [tgt[1], tgt[2]], "cancellation in W3: |2 c3 b| / M_W3": float(abs(2 * c3 * beta) / m3)}
                if un[0] <= 0.3:
                    break
                tgt = tf.two(fa, {t: pt[t] for t in T6}, jj)
            if v is not None:
                tuned, _ = finish(v, alpha, beta, tuned, True)
            row["tuned point"] = tuned
            row["pairs at the stored point"] = {t: ref[t].tolist() for t in T6}
            per.append(row)
            bt.guard()
            for tag, q in (*routes.items(), ("tuned point", tuned)):
                c_ = q.get("checks", {})
                say(law, dr, f"ratio {ratio:.3f}", tag, "|", q["status"], q.get("V in 50 digits"), "".join(str(int(b_)) for b_ in c_.get("items", {}).values()), c_.get("need"), c_.get("miss, nothing chosen, m_S at least what dimension 5 asks"), c_.get("miss, nothing chosen, m_S free"))
            res["laws"][law] = per
            Path(dest).write_text(json.dumps(res, default=float) + "\n", encoding="utf8", newline="\n")
    say("joint done")


def delta(out, thr, joint_path, dest):
    """Sensitivity to a differential threshold: delta_3 - delta_2 = p and delta_Y - delta_2 = q, per unit of level, in units of 1/alpha."""
    sh = thr_shift(thr)
    fa = ck.base_grid(2) - sh
    jn = json.loads(Path(joint_path).read_text(encoding="utf8"))
    ps = np.arange(-1.5, 1.5001, 0.025)
    pp, qq = np.meshgrid(ps, ps, indexing="ij")
    add = np.stack([10 / 3 * qq, 0 * qq, 2 * pp], -1).reshape(-1, 3)        # change of the target for (Y, weak, colour)
    size = np.hypot(pp, qq).ravel()

    def scan(pairs, jmin):
        tot = ck.total(fa, pairs)[:, jmin:].reshape(-1, 3)
        out_ = np.empty(len(add))
        for a in range(0, len(add), 400):
            out_[a : a + 400] = np.abs(tot[None] - add[a : a + 400, None]).max(2).min(1)
        return out_

    res = {"grid": "p = delta_3 - delta_2, q = delta_Y - delta_2 from -1.5 to 1.5 by 0.025", "laws": {}}
    th = json.loads(Path(thr).read_text(encoding="utf8"))
    res["differences already computed at the orbifold point, (Delta_3/k_3 - Delta_2/k_2) / 4 pi and (Delta_Y/k_Y - Delta_2/k_2) / 4 pi"] = {
        k.replace("formula ", ""): [(v["Delta/k"][0] - v["Delta/k"][1]) / 4 / pi, (v["Delta/k"][2] - v["Delta/k"][1]) / 4 / pi] for k, v in th.items() if k.startswith("formula")}
    res["whole threshold per unit of level, Delta/k / 4 pi (colour, weak, Y)"] = {k.replace("formula ", ""): [t / 4 / pi for t in v["Delta/k"][:3]] for k, v in th.items() if k.startswith("formula")}
    for law, per in jn["laws"].items():
        rows = []
        for d in per:
            ref = {t: np.array(d["pairs at the stored point"][t]) for t in T6}
            jj = min(tf.jmin_of(d["stored point"]["need"]), len(ck.FMS) - 1)
            m = scan(ref, jj)
            r = {"unfitted passes from |(p, q)| =": float(size[m <= 0.5].min()) if (m <= 0.5).any() else None}
            k = int(np.argmin(np.where(m <= 0.5, size, 9e9)))
            r["at (p, q)"] = [float(pp.ravel()[k]), float(qq.ravel()[k])]
            fit = d["stored point"]["miss, octet and W3 chosen, m_S at least what dimension 5 asks"]
            held = ref | {"octet": np.array([10.0 ** fit[1]]), "W3": np.array([10.0 ** fit[2]])}
            m = scan(held, jj)
            r["fitted masses held: fails from |(p, q)| ="] = float(size[m > 0.5].min())
            for nm, dv in (("p", np.array([0, 0, 0.2])), ("q", np.array([1 / 3, 0, 0]))):
                t1 = tf.two(fa - dv, ref, jj)
                r[f"refit after 0.1 of {nm}: change of log10 octet, log10 W3, miss"] = [t1[1] - fit[1], t1[2] - fit[2], t1[0]]
            lp = d["line points (branch a = 0, masses as generated)"].get(d.get("best line point", ""), {})
            if "pairs" in lp:
                m = scan({t: np.array(lp["pairs"][t]) for t in T6}, 0)
                r["best line point, m_S free: passes at (0, 0)"] = bool(m[np.argmin(size)] <= 0.5)
                r["best line point, m_S free: verdict changes from |(p, q)| ="] = float(size[(m <= 0.5) != (m[np.argmin(size)] <= 0.5)].min())
            tp = d["tuned point"]
            if "pairs" in tp:
                j1 = min(tf.jmin_of(tp["checks"]["need"]), len(ck.FMS) - 1)
                m = scan({t: np.array(tp["pairs"][t]) for t in T6}, j1)
                r["tuned point: fails from |(p, q)| ="] = float(size[m > 0.5].min()) if (m > 0.5).any() else None
                r["tuned point passes at (0, 0)"] = bool(m[np.argmin(size)] <= 0.5)
            rows.append(r)
            bt.guard()
        q3 = lambda key, rows=rows: [float(f"{t:.3g}") for t in np.nanquantile(np.array([r_.get(key) if r_.get(key) is not None else np.nan for r_ in rows], float), [0.05, 0.5, 0.95])]  # noqa: E731
        res["laws"][law] = {"draws": len(rows), "unfitted passes from |(p, q)| = (5 %, median, 95 %)": q3("unfitted passes from |(p, q)| ="), "(p, q) there, median": np.median(np.array([r_["at (p, q)"] for r_ in rows]), 0).tolist(),
                            "fitted masses held: fails from": q3("fitted masses held: fails from |(p, q)| ="), "tuned point: fails from": q3("tuned point: fails from |(p, q)| ="), "best line point, m_S free: verdict changes from": q3("best line point, m_S free: verdict changes from |(p, q)| ="),
                            "refit after 0.1 of p: median change of log10 octet, log10 W3": np.median(np.array([r_["refit after 0.1 of p: change of log10 octet, log10 W3, miss"][:2] for r_ in rows]), 0).tolist(),
                            "refit after 0.1 of q: median change of log10 octet, log10 W3": np.median(np.array([r_["refit after 0.1 of q: change of log10 octet, log10 W3, miss"][:2] for r_ in rows]), 0).tolist(), "rows": rows}
    Path(dest).write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")
    print(json.dumps({k: (v if k != "laws" else {a: {c: d for c, d in b.items() if c != "rows"} for a, b in v.items()}) for k, v in res.items()}, indent=1))


def everything(cert_path, out, thr, prefix, draws="20", coef6=None):
    """The whole chain on a stored certificate (point and coefficients of W in one file, the format of chosen_551d_cert_*.json.gz). DIR must hold the tables that
    s551d_second.py (fields, w, tensors) and s551d_checks.py (terms) build from the same certificate. The positions of x29, x42, the four fields of b and (120, 0) are checked by name."""
    if coef6 is not None:
        COEF6[0] = complex(float(coef6))
        SUPPORT[0] = True
    nm = [f["name"] for f in bt.load_cert(cert_path)["fields"]]
    assert [nm[i] for i in (I29, I42, *IB, I120)] == ["(62, 0)", "(91, 0)", "(3, 0)", "(35, 1)", "(48, 0)", "(111, 0)", "(120, 0)"], "another field order: set I29, I42, IB, I120"
    local(cert_path, out, prefix + "_local.json")
    target(out, thr, prefix + "_target.json")
    reach(cert_path, out, prefix + "_reach.json")
    joint(cert_path, out, thr, prefix + "_joint.json", draws)
    delta(out, thr, prefix + "_joint.json", prefix + "_delta.json")


if __name__ == "__main__":
    {"local": local, "reach": reach, "target": target, "joint": joint, "delta": delta, "all": everything}[sys.argv[1]](*sys.argv[2:])
