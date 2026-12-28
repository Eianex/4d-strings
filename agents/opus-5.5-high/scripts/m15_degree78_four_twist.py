# ruff: noqa: E501
r"""Four twist fields and any number of untwisted exponentials: the integrand on the covering torus and its integral (task m15-degree78, item 4).

twist_phase_five.Five has one untwisted field.  With several, V_1(y_1) ... V_m(y_m) between the twist fields, the correlator is the same lattice sum with one factor Phi(nu_i) per field and one factor per pair,
  (y_i - y_j)^(e_i.e_j) [theta_1(nu_i - nu_j) / theta_1(nu_i + nu_j)]^(o_i.o_j),   y_i - y_j = (th4 th2 / th3)^2 theta_1(nu_i - nu_j) theta_1(nu_i + nu_j) / (theta_4(nu_i) theta_4(nu_j))^2,
e_i, o_i the N-even and N-odd parts of the momentum, and the operator signs eps(n_i, n_j) / 2 for i < j.
Pictures: twist fields -1/2, -1/2, 0, -1, every untwisted field 0; only assignments without excited twist field.
Controls: m = 1 against Five; every piece against the genus 0 formula at small x (`Many.sew0`: this fixed one sign per pair that crossing does not see); the three channels at the same points; different assignments of the four twist fields give the same integral.
"""

import itertools
import math

import higher_couplings_mc as hmc
import numpy as np
import twist_phase as tp
from higher_couplings_algebra import S
from higher_couplings_amplitude import FourTwist
from twist_phase_five import modulus, power, thetas


def rf(x, y, z, turns=12):
    """Carlson R_F, complex arrays, by duplication."""
    for _ in range(turns):
        a, b, c = np.sqrt(x), np.sqrt(y), np.sqrt(z)
        s = a * b + b * c + c * a
        x, y, z = (x + s) / 4, (y + s) / 4, (z + s) / 4
    m = (x + y + z) / 3
    u, v = 1 - x / m, 1 - y / m
    w = -u - v
    e2, e3 = u * v - w * w, u * v * w
    return (1 - e2 / 10 + e3 / 14 + e2 * e2 / 24 - 3 * e2 * e3 / 44) / np.sqrt(m)


class Many:
    """twist = (a, b, c, d) in pictures -1/2, -1/2, 0, -1; pieces = [(n, v), ...] of the untwisted fields in picture 0; OPTIONS: number of excited or not ways to close."""

    def __init__(self, form, twist, pieces, cut=12.0):
        amp = form.amp
        al = amp.al
        self.form, self.amp, self.al, self.pieces = form, amp, al, pieces
        self.tool = FourTwist.__new__(FourTwist)
        self.tool.al, self.tool.amp, self.tool.cut = al, amp, cut
        a, b, c, d = twist
        need = amp.K0 - amp.tket(a, 1)[0] - amp.tket(b, -1)[0] - al.vec(d) - sum(al.e(v) for _, v in pieces)
        got = [(m, ph, w, ex) for m, ph, w, ex in form.zero(c) if np.abs(m - need).max() < 1e-6]
        self.ok, self.excited = bool(got), any(g[3] is not None for g in got)
        assert len(got) < 2
        if self.ok:
            self.kets = {"a": amp.tket(a, 1), "b": amp.tket(b, -1), "c": got[0][:2], "d": (al.vec(d), 0)}
            self.weight = got[0][2]

    def channel(self, order):
        al, amp, (a, b, c, d) = self.al, self.amp, (self.kets[i] for i in order)
        ip = lambda v, w: np.array([al.ip(v, w, al.metl), al.ip(v, w, al.metr)])  # noqa: E731
        ns, es = [n for n, _ in self.pieces], [al.e(v) for _, v in self.pieces]
        os = [v - e for (_, v), e in zip(self.pieces, es, strict=True)]
        N = sum(ns)
        rows = self.tool.kernel(amp.section(c[0] + d[0] + sum(es)))
        m = al.coef(amp.K0) - rows
        assert np.abs(b[0] + al.e(rows[0] @ al.b) - (amp.K0 - a[0])).max() < 1e-6
        f = self.tool.phases(rows, b[0]) + self.tool.phases(m + N, d[0]) + ((m @ al.M % 2) * N).sum(1) % 2 / 2 + ((m @ al.M % 2) * rows).sum(1) % 2 / 2
        f = f + float(self.form.kappa(a[0]) + a[1] + b[1] + self.form.kappa(c[0]) + c[1] + d[1]) + sum(al.eps(p, q) for p, q in itertools.combinations(ns, 2)) / 2
        p = rows @ al.b
        o = (p - p @ al.N) / 2
        lab = [np.einsum("ni,ij,nj->n", o, mt, o) / 2 / S**2 for mt in (al.metl, al.metr)] + [o @ mt @ oe / S**2 for oe in os for mt in (al.metl, al.metr)]
        key, inv = np.unique(np.round(np.stack(lab, 1) * 144).astype(np.int64), axis=0, return_inverse=True)
        ph = np.exp(2j * np.pi * f)
        tot = np.bincount(inv.ravel(), ph.real) + 1j * np.bincount(inv.ravel(), ph.imag)
        keep = np.abs(tot) > 1e-7
        als, con = [], np.zeros((3, 2))
        for e, oe in zip(es, os, strict=True):
            o2 = ip(oe, oe)
            q = [2 * ip(e, z[0]) - o2 for z in (d, c, b)]
            als.append([*q, -sum(q) - 2 * o2])
            con += [2 * ip(e, c[0] + d[0]), -2 * ip(e, b[0] + c[0] + d[0]) - 2 * ip(e, c[0]) + 2 * o2, 2 * ip(e, b[0] + c[0])]
        pair = {(i, j): (ip(es[i], es[j]), ip(os[i], os[j])) for i, j in itertools.combinations(range(len(es)), 2)}
        return {"ex": np.array([ip(c[0], d[0]), ip(b[0], c[0])]), "key": key[keep] / 144, "co": tot[keep], "al": als, "con": con, "pair": pair, "o2": sum(ip(oe, oe).sum() for oe in os)}

    def sew0(self, x, ys):
        """Small x and y ~ x: the genus 0 formula, two twist fields and the lattice states between, state by state (every phase from Algebra)."""
        al, (a, b, c, d) = self.al, (self.kets[i] for i in "abcd")
        nl, nr = al.nodd
        ip = lambda v, w: np.array([al.ip(v, w, al.metl), al.ip(v, w, al.metr)])  # noqa: E731
        ns, vs = [n for n, _ in self.pieces], [v for _, v in self.pieces]
        es = [al.e(v) for v in vs]
        os, N, E = [v - e for v, e in zip(vs, es, strict=True)], sum(ns), sum(es)
        rows = self.tool.kernel(self.amp.section(c[0] + d[0] + E))
        m = al.coef(self.amp.K0) - rows
        f = self.tool.phases(rows, b[0]) + self.tool.phases(m + N, d[0]) + ((m @ al.M % 2) * N).sum(1) % 2 / 2 + ((m @ al.M % 2) * rows).sum(1) % 2 / 2
        f = f + float(self.form.kappa(a[0]) + a[1] + b[1] + self.form.kappa(c[0]) + c[1] + d[1]) + sum(al.eps(p, q) for p, q in itertools.combinations(ns, 2)) / 2
        p = rows @ al.b
        o, mv = (p - p @ al.N) / 2, self.amp.K0 - p
        base = ip(c[0], d[0]) + ip(E, c[0] + d[0]) + ip(E, E) / 2 - np.array([nl, nr]) / 8 + len(vs)
        g = geometry(x, ys)
        w = [1j * g["c"][1] / g["c"][2] * t[0] / t[1] for t in g["t"]]
        tot = 0
        for k in range(len(p)):
            n2 = ip(o[k], o[k])
            if n2.sum() > 3:
                continue
            q = np.exp(2j * np.pi * f[k]) * 2.0 ** (-2 * n2.sum() - sum(ip(z, z).sum() for z in os)) * power(x, *(base + n2 / 2))
            for y, z, v, e, oe in zip(ys, w, vs, es, os, strict=True):
                q = q * np.abs(y - x) ** -4 * power(z, *(2 * ip(e, d[0]) - ip(oe, oe))) * power(1 - z, *ip(mv[k], v)) * power(1 + z, *ip(mv[k], v @ al.N))
            for i, j in itertools.combinations(range(len(vs)), 2):
                q = q * power(w[i] - w[j], *ip(vs[i], vs[j])) * power(w[i] + w[j], *ip(vs[i], vs[j] @ al.N))
            tot = tot + q
        return tot

    def value(self, bl, g):
        """The correlator at the points G = geometry(x, ys)."""
        if not len(bl["co"]):
            return np.zeros(len(g["x"]), complex)
        nl, nr = self.al.nodd
        key = bl["key"]
        left = np.stack([g["lq"], *(2j * np.pi * n for n in g["nu"])], 1) @ key[:, 0::2].T
        right = np.stack([g["lq"], *(2j * np.pi * n for n in g["nu"])], 1) @ key[:, 1::2].T
        out = np.exp(left + np.conj(right)) @ bl["co"]
        c2, c3, c4 = g["c"]
        a = bl["ex"] - np.array([nl, nr]) / 8
        out = out * np.exp(a[0, 0] * g["lx"] + a[0, 1] * np.conj(g["lx"]) + a[1, 0] * g["l1"] + a[1, 1] * np.conj(g["l1"])) / c3**nl / np.conj(c3) ** nr * 2.0 ** -bl["o2"]
        con, turn = bl["con"].copy(), np.zeros(2)
        als = [np.array(q) for q in bl["al"]]
        for (i, j), (ee, oo) in bl["pair"].items():
            out = out * power(g["minus"][i, j], *(ee + oo)) * power(g["plus"][i, j], *(ee - oo))
            als[i][3] -= 2 * ee
            als[j][3] -= 2 * ee
            con += [2 * ee, -2 * ee, 2 * ee]
            turn += ee
        out = out * 1j ** round(2 * (turn[0] - turn[1]))                    # (-1)^(e_i.e_j) of the map z -> z / (z - x): fixed by `sew0`
        for i, q in enumerate(als):
            out = out * 1j ** round(q[0][0] - q[0][1])
            for fn, ex in zip(g["t"][i], q, strict=True):
                out = out * power(fn, *ex)
        for cst, ex in zip((c2, c3, c4), con, strict=True):
            out = out * power(cst, *ex)
        return out


def geometry(x, ys):
    lq = modulus(x)
    _, c2, c3, c4 = thetas(0.0, lq)
    nu = [np.sqrt(y / x) * rf(1 - y / x, 1 - y, np.ones_like(y)) / (np.pi * c3**2) for y in ys]
    t = [thetas(n, lq) for n in nu]
    pr = list(itertools.combinations(range(len(ys)), 2))
    return {"x": x, "lq": lq, "c": (c2, c3, c4), "nu": nu, "t": t, "lx": np.log(x), "l1": np.log(1 - x), "minus": {(i, j): thetas(nu[i] - nu[j], lq)[0] for i, j in pr}, "plus": {(i, j): thetas(nu[i] + nu[j], lq)[0] for i, j in pr},
            "miss": [np.abs(c2**2 / c3**2 * q[0] ** 2 / q[3] ** 2 / y - 1) for q, y in zip(t, ys, strict=True)]}


def terms(form, twist, others, cut=12.0):
    """[(weight, Many)] of one assignment; None if a piece has an excited twist field."""
    amp, out = form.amp, []
    for ps in itertools.product(*(amp.terms(e, 0, 0, True) for e in others)):
        f = Many(form, twist, [p[:2] for p in ps], cut)
        if f.ok:
            if f.excited:
                return None
            out.append((math.prod(complex(p[2]) for p in ps) * f.weight, f))
    return out


def merged(ts, m, seed=9):
    """The same sum with the pieces that are multiples of each other put together."""
    rng = np.random.default_rng(seed)
    x, ys = rng.normal(size=5) * 0.3 + 0.4 + 0.5j, [rng.normal(size=5) + 0.6j * rng.normal(size=5) for _ in range(m)]
    out = []
    for w, f in ts:
        g = correlator([(1, f)], x, ys)
        if np.abs(g).max() < 1e-12:
            continue
        for t in out:
            r = g / t[2]
            if np.abs(r / r[0] - 1).max() < 1e-3:
                t[0] += w * np.round(r[0], 6)
                break
        else:
            out.append([w, f, g])
    return [(w, f) for w, f, _ in out if abs(w) > 1e-6]


ORDERS = ("abcd", "adcb", "dbca")


def correlator(ts, x, ys, only=None):
    """sum of the pieces at (x, ys), every point in the channel where the nome is smallest (or in the channel ONLY); 0 <-> oo costs |x|^-4 prod |y|^-4."""
    out = np.zeros(len(x), complex)
    d = np.stack([np.abs(x), np.abs(1 - x), 1 / np.abs(x)])
    # largest distance to the other two points wins: the channel of the least of |x|, |1 - x|, 1 / |x| after moving to |x| < 1 regions
    best = np.argmin(d, 0) if only is None else np.full(len(x), only)
    for k, o in enumerate(ORDERS):
        s = np.flatnonzero(best == k)
        if not len(s):
            continue
        u, v = x[s], [y[s] for y in ys]
        jac = 1.0
        if k == 1:
            u, v = 1 - u, [1 - y for y in v]
        if k == 2:
            jac = np.abs(u) ** -4 * math.prod(np.abs(y) ** -4 for y in v)
            u, v = 1 / u, [1 / y for y in v]
        g = geometry(u, v)
        z = 0
        for w, f in ts:
            if not hasattr(f, "ch"):
                f.ch = {}
            if o not in f.ch:
                f.ch[o] = f.channel(o)
            z = z + w * f.value(f.ch[o], g)
        out[s] = z * jac
    return out


def form_of(amp):
    return tp.Form(amp)


def collisions(ts, m, tries=6, seed=3):
    """{(points, centre): (margin, margin after an average over rotations)} from the growth of the correlator itself between two small sizes; points 0 = x, i = y_i; centre 0, 1, "oo" or None (a generic place).
    The integral over the collision converges absolutely if the margin is positive; if only the second one is, the leading term has spin and its angular average is zero."""
    rng, n, out = np.random.default_rng(seed), m + 1, {}
    turn = np.exp(2j * np.pi * np.arange(8) / 8)
    for k in range(1, n + 1):
        for S_ in itertools.combinations(range(n), k):
            for c in (0, 1, "oo", None):
                if c is None and k == 1:
                    continue
                base = np.exp(rng.normal(size=(n, tries)) * 0.4 + 2j * np.pi * rng.random((n, tries))) * 1.0
                a = np.array([0.31 + 0.43j if c is None else 0 if c == "oo" else c])
                val = []
                for eps in (1e-3, 1e-4):
                    z = np.repeat(base[:, :, None], 8, 2)
                    for i in S_:
                        z[i] = 1 / (eps * base[i][:, None] * turn) if c == "oo" else a + eps * base[i][:, None] * turn
                    g = correlator(ts, z[0].ravel(), [y.ravel() for y in z[1:]]).reshape(tries, 8)
                    val.append((np.abs(g).max(), np.abs(g.mean(1)).max()))
                p = [math.log10(max(val[0][i], 1e-300) / max(val[1][i], 1e-300)) * (1 if c != "oo" else 1) for i in (0, 1)]
                dim = 2 * (k - (c is None))
                out[S_, c] = tuple(round((q - dim) if c == "oo" else (q + dim), 2) for q in p)
    return out


def direct(ts, m, samples, seed, blocks=20, lam=1.0, chunk=20000, spin=(), turns=4, drop=()):
    """(value / (2 pi)^n / lam^n, error of the real and of the imaginary part, share of the largest samples): n = m + 1 integrations, plain Monte Carlo.
    SPIN: pairs (i, j) of points whose collision only converges after the average over rotations: point j is turned about point i where they are at least twice closer to each other than to anything else.
    DROP: (points, centre 0, 1 or "oo", radius): left out when all these points are within the radius of the centre; for collisions with margin 0 whose coefficient vanishes only after the integral over the shape (compare radii)."""
    n = m + 1
    s, v, big = hmc.Sampler(n, (0, 1), False, np.random.default_rng(seed)), [], []

    def g(z):
        return np.concatenate([correlator(ts, z[0][i : i + chunk], [y[i : i + chunk] for y in z[1:]]) for i in range(0, len(z[0]), chunk)])

    for _ in range(blocks):
        z, d = s.draw(samples // blocks)
        w = g(z)
        for i, j in spin:
            r = np.abs(z[i] - z[j])
            far = np.min([np.abs(z[q] - c) for q in (i, j) for c in (0, 1, *(z[k] for k in range(n) if k not in (i, j)))], 0)
            q = np.flatnonzero(r < far / 2)
            t = w[q].copy()
            for k in range(1, turns):
                t += g([z[u][q] if u != j else z[i][q] + (z[j][q] - z[i][q]) * np.exp(2j * np.pi * k / turns) for u in range(n)])
            w[q] = np.where(r[q] > 1e-7, t / turns, 0)
        w = w / d
        for pts, c, r in drop:
            w[np.max([1 / np.abs(z[k]) if c == "oo" else np.abs(z[k] - c) for k in pts], 0) < r] = 0
        w = np.where(np.isfinite(w), w, 0)
        for i, j in itertools.combinations(range(n), 2):                       # closer than this the rounding of the cancellation between pieces is all that is left; what is dropped is of order 1e-6^margin
            w[np.abs(z[i] - z[j]) < 1e-6 * np.minimum(np.abs(z[i]), 1)] = 0
        v.append(w.mean())
        big += sorted(np.abs(w))[-10:]
    v = np.array(v) / (2 * np.pi) ** n / lam**n
    return v.mean(), np.std(v.real) / math.sqrt(blocks - 1), np.std(v.imag) / math.sqrt(blocks - 1), max(big) / samples / (2 * np.pi) ** n / lam**n
