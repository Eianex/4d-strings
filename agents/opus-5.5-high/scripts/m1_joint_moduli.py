# ruff: noqa: E501
r"""How the pair masses, and with them the two independent differences of 1/alpha, move along the flat directions of the 35-vev set of 551D40AD725A (task m1-joint).

Every mass matrix, Yukawa and triplet coupling is turned once into a list of monomials (Poly), so that it can be evaluated anywhere on the zeros of F and D without building it again.
Pair masses are singular values at a point with D = 0, so they do not depend on the gauge; kinetic terms are taken canonical.
    J1 = ln[det(L) det(e) M_W / (det(Q) det(d) M_8^4)]   changes 1/a2 + 1/aY - (8/3)/a3 of the light theory by -J1/pi        (1/aY = 5/3 1/a1)
    J2 = ln[det(d) M_8^3 / (det(Q) det(L) M_W^2)]        changes 1/a2 - 1/a3 by J2/(2 pi)                     (masses in units of the string scale, one loop)
Run: python FILE tangent LABELS.pkl FIELDS.pkl CACHE.json HIGH.json TEN.json OUT.json [CHARGED_DRAWS]
"""

import json
import sys
import time

import a2cubed_28_joint as jt
import m1_exact_full as fu
import m1_exact_high as hi
import m1_exact_physics as mp
import m1_exact_zeros as ez
import numpy as np

KEY = "3:35:[2, 2, 1]:u2.0:l6"
MS = mp.MS
PAIR = {"Q": ("Q", "Qb"), "d": ("d", "db"), "e": ("e", "eb"), "L": ("L", "H")}


class Poly:
    """Array whose entries are polynomials of the vevs."""

    def __init__(self, shape, n):
        self.shape, self.n, self.i, self.e, self.c, self.have = tuple(shape), n, [], [], [], set()

    def add(self, i, r, c):
        if abs(c) > 1e-13:
            self.i.append(np.ravel_multi_index(i, self.shape))
            self.e.append(np.bincount(np.asarray(r, int), minlength=self.n))
            self.c.append(c)
            self.have.add(tuple(i))

    def done(self):
        self.i, self.e, self.c = np.array(self.i, int), np.array(self.e, float).reshape(-1, self.n), np.array(self.c, complex)
        return self

    def __call__(self, z):
        w = np.exp(self.e @ z) * self.c
        s = int(np.prod(self.shape))
        return (np.bincount(self.i, w.real, s) + 1j * np.bincount(self.i, w.imag, s)).reshape(self.shape)

    def total(self, z):
        """Sum of moduli of the terms of every entry (to see cancellations)."""
        return np.bincount(self.i, np.abs(np.exp(self.e @ z) * self.c), int(np.prod(self.shape))).reshape(self.shape)


class Matter:
    """All charged couplings of one zero P (m1_exact_zeros.problem) for one draw, as polynomials."""

    def __init__(self, labels, p, y, seed, mons, nm=7, ny=5):
        q = self.q = mp.Point(labels, p, y, seed, 0, 0)
        self.p, self.n, self.st, self.mons, self.key = p, p.t.n, q.st, mons, KEY
        self.li = hi.List(q.m, p.t.on)
        c = q.c
        self.mass = {k: self.poly([self.st[x] for x in v], nm, late=True, first=2) for k, v in PAIR.items()}
        for k in ("W", "8"):
            j = p.ct.blocks[k][0]
            self.mass[k] = self.poly([j, j], nm, late=True, keep=8, first=2)
        S = self.st
        self.y = {"up": self.poly([S["Q"], S["u"], S["H"]], ny, late=True, keep=4), "down": self.poly([S["Q"], S["d"], S["L"]], ny, late=True, keep=4), "leptons": self.poly([S["L"], S["e"], S["L"]], ny, late=True, keep=4)}
        self.t = {"ueT": self.poly([S["u"], S["e"], S["db"]], ny), "QQT": self.poly([S["Q"], S["Q"], S["db"]], ny)}
        self.name = c.name
        b = self.b = q.b
        red = lambda v: ez.reduce(b, v)  # noqa: E731
        self.cl = {k: [red(q.m.x[j]) for j in v] for k, v in S.items()}
        _, light = p.ct.massless(b)
        (self.hu,) = light["H"]
        self.hd = red(-np.array(self.hu))
        self.want = {k: sum(v.values()) for k, v in light.items()}

    def poly(self, blocks, most, late=False, keep=6, first=3):
        q, p = self.q, self.p
        out = Poly(list(map(len, blocks)), p.t.n)
        t = q.red(q.m.t)
        for i in np.ndindex(*out.shape):
            f = [b[j] for b, j in zip(blocks, i, strict=True)]
            if q.red(sum(q.m.x[j] for j in f)) != t:
                continue
            for k in range(most + 1):
                for r in p.t.rows(f, k):
                    out.add(i, r, q.x.coef([*f, *(p.t.on[z] for z in r)], len(f)))
            if late and tuple(i) not in out.have:
                key = " ".join(q.c.name[z] for z in f)
                if key not in self.mons:
                    mon, how = self.li.many(f, keep, seconds=60)
                    self.mons[key] = {"words": [e.tolist() for e in mon], "search": how}
                for e in self.mons[key]["words"]:
                    r = np.repeat(np.arange(p.t.n), e)
                    if len(r) > most and p.t.ok([*f, *(p.t.on[z] for z in r)]):
                        out.add(i, r, q.x.coef([*f, *(p.t.on[z] for z in r)], first))
        return out.done()

    def light(self, m, side, cls):
        """Orthonormal massless combinations inside the classes: the null space, class by class.  M: mass matrix with the wanted fields as columns."""
        cols, n = [], m.shape[1]
        for v in dict.fromkeys(cls):
            ix = [i for i, w in enumerate(cls) if w == v]
            a = m[:, ix]
            _, s, w = np.linalg.svd(a)
            r = np.linalg.matrix_rank(a, tol=1e-13 * max(1, s.max(initial=0))) if a.size else 0
            z = np.zeros((n, len(ix) - r), complex)
            z[ix] = w[r:].conj().T
            cols.append(z)
        return np.hstack(cols)

    def at(self, y):
        """Everything at the point y (log moduli, phases)."""
        z, o = y[: self.n] + 1j * y[self.n :], {}
        m = {k: v(z) for k, v in self.mass.items()}
        for k in "QdeL":
            s = np.linalg.svd(m[k], compute_uv=False)
            o[k] = s[: self.pairs(k)]
        for k in ("W", "8"):
            o[k] = np.array([2 * abs(m[k].sum())])
        return m, o

    def pairs(self, k):
        rows, cols = self.mass[k].shape
        return min(rows, cols) - (k == "L") - self.eaten.get(k, 0) if hasattr(self, "eaten") else min(rows, cols) - (k == "L")

    def flavour(self, y, m):
        z = y[: self.n] + 1j * y[self.n :]
        l = {"Q": self.light(m["Q"].T, "Q", self.cl["Q"]), "d": self.light(m["d"].T, "d", self.cl["d"]), "e": self.light(m["e"].T, "e", self.cl["e"]), "L": self.light(m["L"].T, "L", self.cl["L"]), "H": self.light(m["L"], "H", self.cl["H"])}
        pick = lambda k, cls: [i for i in range(l[k].shape[1]) if self.cl[k][int(np.abs(l[k][:, i]).argmax())] == cls]  # noqa: E731
        (h,), (d,) = pick("H", self.hu), pick("L", self.hd)
        hu, hd, lep = l["H"][:, h], l["L"][:, d], np.delete(l["L"], d, 1)
        up = np.einsum("abc,ai,c->ib", self.y["up"](z), l["Q"], hu)
        dn = np.einsum("abc,ai,bj,c->ij", self.y["down"](z), l["Q"], l["d"], hd)
        le = np.einsum("abc,ai,bj,c->ij", self.y["leptons"](z), lep, l["e"], hd)
        return l, lep, up, dn, le


def lnj(o):
    d = {k: float(np.log(v).sum()) for k, v in o.items()}
    return np.array([d["L"] + d["e"] + d["W"] - d["Q"] - d["d"] - 4 * d["8"], d["d"] + 3 * d["8"] - d["Q"] - d["L"] - 2 * d["W"]])


def tangent(p, y):
    """Orthonormal basis of the real flat directions, compact gauge directions taken out."""
    n = p.t.n
    _, s, w = np.linalg.svd(p.every(y)[1])
    null = w[int((s > 1e-8 * s[0]).sum()) :]
    x = np.zeros(len(p.ct.neu), complex)
    x[p.on] = np.exp(y[:n] + 1j * y[n:])
    off = np.setdiff1d(np.arange(len(x)), p.on)
    g = [1j * a * x for a in p.ct.dq.T]
    for e in p.whole:
        g += [e @ x - e.T @ x, 1j * (e @ x + e.T @ x)]
    g = np.array(g)
    # only combinations of the generators that keep the other fields off
    a = np.c_[g[:, off].real, g[:, off].imag]
    u, sa, _ = np.linalg.svd(a)
    keep = u[:, int((sa > 1e-9 * max(1, sa.max(initial=0))).sum()) :].T @ g
    dz = keep[:, p.on] / x[p.on]
    q = np.c_[dz.real, dz.imag]
    _, sq, vq = np.linalg.svd(q)
    q = vq[: int((sq > 1e-9 * sq[0]).sum())]
    assert np.abs(q - (q @ null.T) @ null).max() < 1e-6, "a gauge direction is not flat"
    r = null - (null @ q.T) @ q
    _, sr, vr = np.linalg.svd(r)
    return vr[: int((sr > 1e-6).sum())], len(q)


def setup(labels, fields, cache, high, ten, draw, limit):
    h = json.load(open(high))[KEY]
    r = next(z for z in json.load(open(ten)) if z["draw"] == draw and z["limit"] == limit)
    p = ez.problem(labels, fields, cache, h["names"], draw, 10)
    fu.full(p, h["late equations"], draw)
    fu.drop(p, "4.2")
    v = np.array(r["vevs"])
    y = p.newton(np.r_[v[:, 0], v[:, 1]])
    assert y is not None
    return p, y


def forces(fo, o, least=1e3):
    """(miss of 1/alpha, x, m_S) with every pair at its mass and no mass free; m_S at least LEAST GeV."""
    f = fo.f0 - sum(fo.shift("T" if k == "W" else k, np.log(np.maximum(v * MS, 1e3))) for k, v in o.items())
    a = np.abs(f).max(2)
    a[:, jt.FMS < least] = 99
    i, j = np.unravel_index(a.argmin(), a.shape)
    return float(a[i, j]), float(fo.x[i]), float(jt.FMS[j])


def go(labels, fields, cache, high, ten, out, draws=2, mons="mons.json"):
    fo, t0, res = jt.Forces(), time.time(), []
    try:
        words = json.load(open(mons))
    except FileNotFoundError:
        words = {}
    for draw in (1, 2, 3, 4):
        p, y = setup(labels, fields, cache, high, ten, draw, 0.1 if draw < 4 else 0.3)
        t, gauge = tangent(p, y)
        for s in range(int(draws)):
            a = Matter(labels, p, y, 100 + s, words)
            json.dump(words, open(mons, "w"))
            _, o = a.at(y)
            j0 = lnj(o)
            step = 1e-5
            D = []
            for v in t:
                yp, ym = p.newton(y + step * v), p.newton(y - step * v)
                D.append((np.r_[lnj(a.at(yp)[1]), [np.log(x).sum() for x in a.at(yp)[1].values()]] - np.r_[lnj(a.at(ym)[1]), [np.log(x).sum() for x in a.at(ym)[1].values()]]) / 2 / step)
            D = np.array(D).T
            gdir = p.ct.dq.T[0][p.on]                                    # control: a gauge phase moves nothing
            ctl = np.abs(lnj(a.at(y + np.r_[np.zeros(p.t.n), 0.3 * gdir])[1]) - j0).max()
            sv = np.linalg.svd(D[:2], compute_uv=False)
            r = {"draw": draw, "charged draw": 100 + s, "real flat directions": len(t), "gauge directions": gauge, "ln J1, ln J2": j0.tolist(), "d(ln J1, ln J2) along unit flat directions": D[:2].tolist(), "its singular values": sv.tolist(),
                 "d ln det (Q, d, e, L, W, 8)": D[2:].tolist(), "masses, string units": {k: v.tolist() for k, v in o.items()}, "forces": forces(fo, o), "gauge control": float(ctl)}
            res.append(r)
            print(draw, s, "flat", len(t), "gauge", gauge, "J", j0.round(2), "sv", sv.round(3), "det rows", np.linalg.norm(D[2:], axis=1).round(2), "forces", r["forces"], f"control {ctl:.0e} {time.time() - t0:.0f} s", flush=True)
            json.dump(res, open(out, "w"))


if __name__ == "__main__":
    {"tangent": go}[sys.argv[1]](*sys.argv[2:])
