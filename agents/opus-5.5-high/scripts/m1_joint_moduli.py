# ruff: noqa: E501, B007, B023
r"""How the pair masses, and with them the two independent differences of 1/alpha, move along the flat directions of the 35-vev set of 551D40AD725A (task m1-joint).

Every mass matrix, Yukawa and triplet coupling is turned once into a list of monomials (Poly), so that it can be evaluated anywhere on the zeros of F and D without building it again.
Pair masses are singular values at a point with D = 0, so they do not depend on the gauge; kinetic terms are taken canonical.
    J1 = ln[det(L) det(e) M_W / (det(Q) det(d) M_8^4)]   changes 1/a2 + 1/aY - (8/3)/a3 of the light theory by -J1/pi        (1/aY = 5/3 1/a1)
    J2 = ln[det(d) M_8^3 / (det(Q) det(L) M_W^2)]        changes 1/a2 - 1/a3 by J2/(2 pi)                     (masses in units of the string scale, one loop)
Run: python FILE tangent LABELS.pkl FIELDS.pkl CACHE.json HIGH.json TEN.json OUT.json [CHARGED_DRAWS]     then the same with descent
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

    def __init__(self, labels, p, y, seed, mons, nm=7, ny=5, nu=None):
        q = self.q = mp.Point(labels, p, y, seed, 0, 0)
        self.p, self.n, self.st, self.mons, self.key = p, p.t.n, q.st, mons, KEY
        self.li = hi.List(q.m, p.t.on)
        c = q.c
        self.mass = {k: self.poly([self.st[x] for x in v], nm, late=True, first=2) for k, v in PAIR.items()}
        j = p.ct.blocks["8"][0]
        self.mass["8"] = self.mass["W"] = self.poly([j, j], nm, late=True, keep=8, first=2)      # same monomials and the same integrand (551d-real.md, R7685): one common mass, taken over to every term
        S = self.st
        self.y = {"up": self.poly([S["Q"], S["u"], S["H"]], nu or ny, late=True, keep=4), "down": self.poly([S["Q"], S["d"], S["L"]], ny, late=True, keep=4), "leptons": self.poly([S["L"], S["e"], S["L"]], ny, late=True, keep=4)}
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
        return min(self.mass[k].shape) - (k == "L")

    def more(self, nn=5, ny=5):
        """Triplet couplings and neutral fields, for the proton and the neutrinos."""
        S, q, red = self.st, self.q, self.q.red
        self.t = {"ueT": self.poly([S["u"], S["e"], S["db"]], ny), "udT": self.poly([S["u"], S["d"], S["d"]], ny), "QQT": self.poly([S["Q"], S["Q"], S["db"]], ny), "QLT": self.poly([S["Q"], S["L"], S["d"]], ny),
                  "QQQL": self.poly([S["Q"], S["Q"], S["Q"], S["L"]], 2), "uude": self.poly([S["u"], S["u"], S["d"], S["e"]], 2)}
        t, x = q.m.t, q.m.x
        lc = set(self.cl["L"]) - {self.hd}
        need = {red(t - np.array(self.hu) - np.array(v)) for v in lc}
        neu = [int(j) for j in self.p.ct.neu]
        a = [j for j in neu if red(x[j]) in need]
        b = [j for j in neu if red(t - x[j]) in need]
        self.ns = sorted(set(a) | set(b))
        self.nn, self.ny = self.poly([self.ns, self.ns], nn), self.poly([S["L"], S["H"], self.ns], ny)

    def kappa(self, y, m, fl, lep):
        """Largest coefficient of uude and QQQL among light fields, direct and by triplet exchange (string units)."""
        z = y[: self.n] + 1j * y[self.n :]
        inv = np.linalg.pinv(m["d"], rcond=1e-14)
        t = {k: v(z) for k, v in self.t.items()}
        u = np.eye(len(self.st["u"]))
        ue, ud = np.einsum("abh,bj->ajh", t["ueT"], fl["e"]), np.einsum("abh,bj->ajh", t["udT"], fl["d"])
        qq, ql = np.einsum("abh,ai,bj->ijh", t["QQT"], fl["Q"], fl["Q"]), np.einsum("abh,ai,bj->ijh", t["QLT"], fl["Q"], lep)
        r = np.einsum("ijh,hg,klg->ijkl", ue, inv, ud)
        d = np.einsum("abcd,ck,dl->abkl", t["uude"], fl["d"], fl["e"])
        r = (r - r.transpose(2, 1, 0, 3)) / 2 + (d - d.swapaxes(0, 1)).transpose(0, 3, 1, 2) / 2 * (1 + 0 * u[0, 0])
        w = np.einsum("ijh,hg,klg->ijkl", qq, inv, ql) + np.einsum("abcd,ai,bj,ck,dl->ijkl", t["QQQL"], fl["Q"], fl["Q"], fl["Q"], lep)
        return float(np.abs(r).max()), float(np.abs(w).max())

    def neutrinos(self, y, fl, lep):
        """Light masses in eV, H_u at 174 GeV."""
        z = y[: self.n] + 1j * y[self.n :]
        h = next(fl["H"][:, i] for i in range(fl["H"].shape[1]) if self.cl["H"][int(np.abs(fl["H"][:, i]).argmax())] == self.hu)
        yn, mm = np.einsum("abc,ai,b->ic", self.ny(z), lep, h), self.nn(z)
        mm = (mm + mm.T) / 2
        a = yn @ np.linalg.pinv(mm, rcond=1e-12) @ yn.T
        return np.linalg.svd(a, compute_uv=False) * 174**2 / MS * 1e9

    def flavour(self, y, m):
        z = y[: self.n] + 1j * y[self.n :]
        fl = {"Q": self.light(m["Q"].T, "Q", self.cl["Q"]), "d": self.light(m["d"].T, "d", self.cl["d"]), "e": self.light(m["e"].T, "e", self.cl["e"]), "L": self.light(m["L"].T, "L", self.cl["L"]), "H": self.light(m["L"], "H", self.cl["H"])}
        pick = lambda k, cls: [i for i in range(fl[k].shape[1]) if self.cl[k][int(np.abs(fl[k][:, i]).argmax())] == cls]  # noqa: E731
        (h,), (d,) = pick("H", self.hu), pick("L", self.hd)
        hu, hd, lep = fl["H"][:, h], fl["L"][:, d], np.delete(fl["L"], d, 1)
        up = np.einsum("abc,ai,c->ib", self.y["up"](z), fl["Q"], hu)
        dn = np.einsum("abc,ai,bj,c->ij", self.y["down"](z), fl["Q"], fl["d"], hd)
        le = np.einsum("abc,ai,bj,c->ij", self.y["leptons"](z), lep, fl["e"], hd)
        return fl, lep, up, dn, le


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


def basis(labels, fields, cache, high, key, draw, top=8):
    """Problem of any set of HIGH: all the listed equations in."""
    h = json.load(open(high))[key]
    p = ez.problem(labels, fields, cache, h["names"], draw, top)
    fu.full(p, {a: b for a, b in h["late equations"].items() if b.get("words")}, draw)
    return p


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


FLAVOUR = 0.04                                                          # heuristic: a loop needs the top with its mixing, or Yukawas of the second family with tan beta large


def report(p, a, fo, y, cut=1.0, floor=1e3):
    m, o = a.at(y)
    fl, lep, up, dn, le = a.flavour(y, m)
    k = a.kappa(y, m, fl, lep)
    need = max(k) * 2.7e-3 / 1e-31 / MS * cut
    sv = lambda q: np.linalg.svd(q, compute_uv=False)  # noqa: E731
    f = forces(fo, o, max(floor, min(need, 6e11)))
    return {"miss": f[0], "x": f[1], "m_S": f[2], "m_S asked by the proton": need, "kappa (uude, QQQL)": k, "least pair": float(min(v.min() for v in o.values())) * MS, "ln J": lnj(o).tolist(), "up": sv(up).tolist(), "ratio": float(fu.ratio(p, y)[0]), "largest vev": float(np.exp(y[: p.t.n].max())), "least vev": float(np.exp(y[: p.t.n].min())),
            "masses": {q: v.tolist() for q, v in o.items()}}


LNS = np.linspace(-32, 0, 65)


def octet(fo, o, floor):
    """The octet and the weak triplet share their monomials, so an unknown common coefficient multiplies both masses: best common factor S for the forces, with m_S at least FLOOR.  (miss, ln S, x, m_S)"""
    f = fo.f0 - sum(fo.shift(k, np.log(np.maximum(v * MS, 1e3))) for k, v in o.items() if k not in "W8")
    m = np.log(MS) + LNS[:, None]
    f = f - fo.shift("8", np.maximum(m + np.log(o["8"]), np.log(1e3))) - fo.shift("T", np.maximum(m + np.log(o["W"]), np.log(1e3)))
    a = np.abs(f).max(-1)
    a[:, :, jt.FMS < floor] = 99
    s, i, j = np.unravel_index(a.argmin(), a.shape)
    return float(a[s, i, j]), float(LNS[s]), float(fo.x[i]), float(jt.FMS[j])


def bare(a, y):
    """Largest monomial of the octet without its coefficient, and its number of vevs."""
    z, P = y[: a.n], a.mass["8"]
    w = np.exp(P.e @ z)
    i = int(w.argmax())
    return float(w[i]), int(P.e[i].sum())


def oct_(a, y):
    """Octet mass, and the sum of the moduli of its terms (a much smaller mass is a cancellation), in GeV."""
    z = y[: a.n] + 1j * y[a.n :]
    return 2 * abs(a.mass["8"](z).sum()) * MS, 2 * float(a.mass["8"].total(z).sum()) * MS


def cost(r, joint):
    c = r["miss"]
    over = lambda v, lim: max(0.0, np.log(v / lim))  # noqa: E731
    c += 5 * over(r["ratio"], 0.3) + 5 * over(r["largest vev"], 0.6) + over(1e-4, r["least vev"]) + over(1e10, r["least pair"])
    if joint:
        c += 2 * over(0.3, max(r["up"][0], 1e-6)) + 2 * over(r["up"][0], 1.2)
    return c


def walk(p, full, y, joint=True, steps=60):
    """Bounded descent along the real flat directions (finite differences, Newton back to the zeros after each move)."""
    r = full(y)
    c, rate, n = cost(r, joint), 0.3, 0
    for n in range(steps):
        t = tangent(p, y)[0]
        g = np.array([(cost(full(y + 3e-3 * v), joint) - cost(full(y - 3e-3 * v), joint)) / 6e-3 for v in t])
        if np.linalg.norm(g) < 1e-3:
            break
        d = -(g @ t) / np.linalg.norm(g)
        while rate > 1e-3:
            z = p.newton(y + rate * d)
            if z is not None and np.abs(z - y).max() < 4 * rate and (w := cost(q := full(z), joint)) < c - 1e-4:
                y, r, c, rate = z, q, w, min(1.0, rate * 1.5)
                break
            rate /= 2
        else:
            break
    return y, r, c, n


def many(p, y0, seed, starts):
    """Other starts: random moves along the zeros."""
    pool, rng = [y0], np.random.default_rng(seed)
    for _ in range(60):
        if len(pool) >= starts:
            break
        y = pool[int(rng.integers(len(pool)))]
        t = tangent(p, y)[0]
        z = p.newton(y + (rng.normal(size=len(t)) * 0.7) @ t)
        if z is not None and np.abs(z - y).max() < 5:
            pool.append(z)
    return pool


def down(labels, fields, cache, high, ten, out, charged=2, starts=5, mons="mons.json"):
    """The bounded descent of the task on the 35-vev set: forces alone; forces, proton, pairs and top at once, with the proton bound for the largest coupling and with FLAVOUR."""
    fo, t0, res, words = jt.Forces(), time.time(), [], json.load(open(mons))
    for draw in (1, 2, 3, 4):
        p, y0 = setup(labels, fields, cache, high, ten, draw, 0.1 if draw < 4 else 0.3)
        pool = many(p, y0, draw, int(starts))
        for s in range(int(charged)):
            a = Matter(labels, p, y0, 100 + s, words)
            a.more()
            low = walk(p, lambda y: report(p, a, fo, y, 0.0) | {"miss": float(np.log(a.at(y)[1]["8"][0]))}, y0)[0]      # towards a cancellation in the common mass of octet and triplet
            start = [*pool, low]
            for tag, joint, cut in (("forces alone", False, 0.0), ("all, largest coupling", True, 1.0), ("all, flavour factor", True, FLAVOUR)):
                best = min((walk(p, lambda z, cut=cut: report(p, a, fo, z, cut), y, joint) for y in start), key=lambda z: z[2])
                r = {"draw": draw, "charged draw": 100 + s, "asked": tag, "starts": len(start), "octet": oct_(a, best[0]), "cost": best[2], "steps": best[3], "at the start": report(p, a, fo, y0, cut), "end": best[1], "vevs": np.c_[best[0][: p.t.n], best[0][p.t.n :]].tolist()}
                res.append(r)
                e = r["end"]
                print(draw, s, tag, "| miss", round(r["at the start"]["miss"], 2), "->", round(e["miss"], 2), f"m_S {e['m_S']:.1e} asked {e['m_S asked by the proton']:.1e} | top {e['up'][0]:.2g} ratio {e['ratio']:.2f} largest {e['largest vev']:.2f} least pair {e['least pair']:.1e} J {np.round(e['ln J'], 1)} octet {r['octet'][0]:.1e} GeV, terms {r['octet'][1]:.1e} | cost {best[2]:.2f} steps {best[3]} | {time.time() - t0:.0f} s", flush=True)
                json.dump(res, open(out, "w"))


def one(labels, fields, cache, high, ten, out, charged=2, starts=5, mons="mons.json"):
    """The same descent with one number chosen: the common factor S of the octet and the weak triplet.  Also the least octet mass that the flat directions give by themselves."""
    fo, t0, res, words = jt.Forces(), time.time(), [], json.load(open(mons))
    for draw in (1, 2, 3, 4):
        p, y0 = setup(labels, fields, cache, high, ten, draw, 0.1 if draw < 4 else 0.3)
        pool = many(p, y0, draw, int(starts))
        for s in range(int(charged)):
            a = Matter(labels, p, y0, 100 + s, words)
            a.more()
            for tag, cut in (("m_S free", 0.0), ("proton, flavour factor", FLAVOUR), ("proton, largest coupling", 1.0), ("least octet", None)):
                def full(y, cut=cut):
                    r = report(p, a, fo, y, cut or 0.0)
                    if cut is None:
                        r["miss"] = np.log(r["masses"]["8"][0])
                    else:
                        r["miss"], r["ln S"], r["x"], r["m_S"] = octet(fo, {k: np.array(v) for k, v in r["masses"].items()}, max(1e3, min(6e11, cut * r["m_S asked by the proton"] / (cut or 1.0))))
                    return r
                ends = [walk(p, full, y) for y in pool]
                y, r, c, n = min(ends, key=lambda z: z[2])
                b = bare(a, y)
                m, _ = a.at(y)
                fl, lep, up, dn, le = a.flavour(y, m)
                res.append({"draw": draw, "charged draw": 100 + s, "asked": tag, "cost": c, "end": r, "octet monomial without coefficient": b, "vevs": np.c_[y[: p.t.n], y[p.t.n :]].tolist()})
                print(draw, s, tag, "|", "miss" if cut is not None else "ln m8", round(float(r["miss"]), 2), "ln S", r.get("ln S"), f"octet {r['masses']['8'][0] * MS * np.exp(r.get('ln S', 0)):.1e} GeV, from W {r['masses']['8'][0] * MS:.1e}, bare monomial {b[0]:.1e} ({b[1]} vevs) | m_S {r['m_S']:.1e} asked {r['m_S asked by the proton']:.1e} | top {r['up'][0]:.2g} ratio {r['ratio']:.2f} largest {r['largest vev']:.2f} pair {r['least pair']:.1e} J {np.round(r['ln J'], 1)} cost {c:.2f} | {time.time() - t0:.0f} s", flush=True)
                json.dump(res, open(out, "w"))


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


def reserved(labels, fields, cache, high, ten, src, out, mons="mons.json"):
    """The checks frozen in data/m1_joint_reserved.json at the ends of the descents: Yukawa ratios and quark mixing."""
    words, res, have = json.load(open(mons)), [], {}
    for r in json.load(open(src)):
        k = r["draw"], r["charged draw"]
        if k not in have:
            p, y0 = setup(labels, fields, cache, high, ten, k[0], 0.1 if k[0] < 4 else 0.3)
            have[k] = Matter(labels, p, y0, k[1], words)
            have[k].more()
        a, v = have[k], np.array(r["vevs"])
        y = np.r_[v[:, 0], v[:, 1]]
        m, _ = a.at(y)
        fl, lep, up, dn, le = a.flavour(y, m)
        (u, su, _), (d, sd, _), (_, se, _) = map(np.linalg.svd, (up, dn, le))
        V = np.abs(u.conj().T @ d)[::-1, ::-1]                          # rows u, c, t; columns d, s, b
        q = {"y_t, y_b, y_tau": [float(su[0]), float(sd[0]), float(se[0])], "y_c / y_t": su[1] / su[0], "y_u / y_t": su[2] / su[0], "y_s / y_b": sd[1] / sd[0], "y_d / y_b": sd[2] / sd[0], "y_mu / y_tau": se[1] / se[0], "y_e / y_tau": se[2] / se[0], "y_tau / y_b": se[0] / sd[0],
             "V_us": V[0, 1], "V_cb": V[1, 2], "V_ub": V[0, 2], "neutrinos, eV": a.neutrinos(y, fl, lep).tolist()}
        q = {i: j if isinstance(j, list) else float(j) for i, j in q.items()}
        res.append({"draw": k[0], "charged draw": k[1], "asked": r["asked"], "miss": r["end"]["miss"]} | q)
        print(*k, r["asked"], round(r["end"]["miss"], 2), {i: [float(f"{x:.2g}") for x in j] if isinstance(j, list) else float(f"{j:.2g}") for i, j in q.items()}, flush=True)
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    {"tangent": go, "descent": down, "octet": one, "reserved": reserved}[sys.argv[1]](*sys.argv[2:])
