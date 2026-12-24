r"""S5c: Kahler metric to order |v|^2 from the four-point sphere amplitudes, at any plane-3 modulus.

K = sum |f_i|^2 + sum_(i, s) zeta_(i s) |f_i|^2 |s|^2 (normal coordinates, supergravity frame).
Amplitude of f, fbar, s, sbar with L (left) and F (right, chiral primaries of weight 1/2):
     A = (g_st^2 alpha' / 4 pi) S I,   I = int d^2x |x|^(2a) |1-x|^(2b) L(x) conj(F(x) / (1-x)),
s at 0, sbar at x, fbar at 1, f at infinity; S = S(f s), a = -alpha' S(f fbar)/4, b = -alpha' S/4.
The supersymmetry Ward identity of the right-movers gives the factor S. Field theory at tree level:
     A = g_st^2 q.q' S / S(f fbar)               gauge bosons and D-terms (pole of x -> 0)
         - |lambda|^2                            massless field exchanged in W (pole of x -> 1)
         + kappa^2 S S(f sbar) / S(f fbar)       graviton
         + zeta S.
Hence kappa^2 = g_st^2 alpha' / 4 and
     zeta = kappa^2 (1 + C / pi),   C = finite part of I at zero momentum
(2 in the place of 1 for f = s, where zeta is the curvature K_(s sbar s sbar)).
Checks: two untwisted fields of the same plane (C = 0, zeta = kappa^2) and of different planes
(C = -pi, zeta = 0), as in K = -sum ln(1 - |f|^2) (`closed`), and a twisted field with
a modulus (modular weight -1/2); the coefficient of |x|^-2 is -q.q';
the three channels match where they meet; zeta is symmetric in f and s although f and s enter the
integral in different ways; the pole at x -> 1 gives the known cubic couplings.
A physical Yukawa coupling is y = y_0 [1 + kappa^2 sum |v|^2 / 2 - sum_(three fields) zeta |v|^2/2],
and |v|^2 is the moment s dK/ds that D = 0 fixes. A vev s inside y_0 adds its own factor: with
K = u + zeta_ss u^2 / 4 + zeta_st u |t|^2, u = |s|^2, it is
1 - zeta_ss |s|^2 / 4 - zeta_st |t|^2 / 2:
the own term counts half (`total`).
[Corrected 2026-12-24, R6202: e6_s5c_joint had 1/2 twice.]
"""

import itertools
import math

import e6_charm_s5c as cc
import e6_down_leptons_s5c as dl
import numpy as np

PI = math.pi
EDGE = np.exp(1j * PI / 3)


class Bar:
    """Conjugate field."""

    def __init__(self, f):
        self.a, self.b = 6 - f.a, f.b
        self.q, self.p, self.r = (tuple(-x for x in getattr(f, k)) for k in ("q", "p", "r"))


def nome(x):
    """(tau, ln theta_3^2) for x = theta_2^4 / theta_3^4."""
    def agm(b):
        a = np.ones_like(b)
        for _ in range(9):
            a, b = (a + b) / 2, a * np.sqrt(b / a)
        return a
    k, k1 = agm(np.sqrt(1 - x)), agm(np.sqrt(x))
    return 1j * k / k1, -np.log(k)


def num(x, k):
    return np.array([float(y) for y in getattr(x, k)])


class Kahler:
    """C of the pair (f, s): both odd (theta, theta^3), or one or both in theta^2 or theta^4."""

    def __init__(self, torus, f, s, swap=True):
        self.t, f, s = torus, torus.f[f], torus.f[s]
        gi = torus.lat.gi
        if swap and (s.a % 2, num(s, "q") @ gi @ num(s, "q")) < (f.a % 2, num(f, "q") @ gi @ num(
                f, "q") - 1e-6 * (f.a % 2)):
            f, s = s, f                                             # zeta is symmetric
        self.odd = f.a % 2 + s.a % 2
        self.qq = float(num(f, "q") @ gi @ num(s, "q")) / 36
        self.rr = float(num(f, "r") @ num(s, "r"))
        self.pp = float(num(f, "p") @ dl.METRIC @ num(s, "p"))
        self.q2 = float(num(s, "q") @ gi @ num(s, "q")) / 36
        self.r2 = float(num(s, "r") @ num(s, "r"))
        self.fit = self.closure = 0.
        self.same = f is s                                          # identity exchange twice
        # (field at 0, sbar, field at 1, field at infinity) of the channels x -> 0, 1, infinity
        fb, sb = Bar(f), Bar(s)
        self.order = {0: (s, sb, fb, f), 1: (fb, sb, s, f), 2: (f, sb, fb, s)}
        if self.odd == 2:
            self.setup()
        elif self.odd == 1:
            pn = 2 - float(num(f, "q") @ gi @ num(f, "q")) / 36     # norm of the N momentum of f
            assert abs(pn * (pn - 1)) < 1e-6 and s.a % 2
            self.half = 0.
            if pn > .5:                      # sign of the image momentum: single-valued integrand
                d = self.qq - (self.rr + self.pp - 1)
                self.half = 1. if abs(d - round(d)) > .1 else 0.
                assert abs(d - self.half / 2 - round(d - self.half / 2)) < 1e-6
        else:
            assert abs(self.q2 - 2) < 1e-6

    def setup(self):
        self.eq = {}
        for ch, fs in self.order.items():
            p = np.array([num(x, "p") for x in fs])
            k = [dl.d4_class(cc.weight(x)) for x in fs]
            h = [round((y[2:] @ cc.CINV).sum() + (0 if any(z) else 3), 3) % 6
                 for y, z in zip(p, k, strict=True)]
            table, out = {a: dl.twisted(a) for a in (1, 3, 5)}, {}
            for ks in itertools.product(dl.SHIFT, repeat=4):
                if (np.sum(ks, 0) % 2).any():
                    continue
                y = p.copy()
                for i, z in enumerate(ks):
                    y[i, 2:] = table[fs[i].a][next((c, u) for c, u in table[fs[i].a] if c == z and
                                                   abs((u - h[i] + 3) % 6 - 3) < .01)]
                if abs(y.sum(0)).max() > 1e-9:
                    continue
                lam, mu = (tuple((np.add(ks[i], ks[i + 1]) % 2).tolist()) for i in (0, 1))
                kind = any(lam), any(mu), lam == mu
                if kind not in out:
                    m = y @ dl.METRIC @ y.T
                    out[kind] = [[(z, dl.character(z, dl.SHIFT[mu])) for z in dl.cosets(
                        dl.SHIFT[lam], 30.)], m[0, 1], m[1, 2]]
            first = (False, False, True)
            assert first in out and len(out) > 2
            self.eq[ch] = self.phases([out.pop(first), *out.values()]), k

    def phases(self, eqs):
        """The products are linear in the same two blocks: relative phases, and the failure."""
        rng, rows = np.random.default_rng(2), []
        for _ in range(12):
            x = np.array(rng.uniform(.1, .7) * np.exp(1j * rng.uniform(1.2, 2.5)))
            tau = nome(x)[0]
            v = np.array([dl.coset_sums(d, tau) for d, _, _ in eqs])
            e = np.array([x**a * (1 - x)**b for _, a, b in eqs]).conj()
            null = np.linalg.svd(v.T)[2][2:].conj()
            assert abs(null @ v).max() < 1e-9
            rows.append(null * e / abs(e).max())
        a = np.concatenate(rows)
        w = np.linalg.lstsq(a[:, 1:], -a[:, 0], rcond=None)[0]
        self.fit = max(self.fit, abs(abs(w) - 1).max(), abs(a[:, 1:] @ w + a[:, 0]).max())
        return [[d, c, x, y] for (d, x, y), c in zip(eqs, np.r_[1, w / abs(w)], strict=True)]

    def states(self, point, ch, bound):
        """(coset 0 or 1, n^2 - p^2, p_R^2, sign) of the momenta exchanged in a channel."""
        fs, k, lat = self.order[ch], self.eq[ch][1], self.t.lat
        g, h = (self.t.pair(fs[i], fs[i + 1]) for i in (0, 1))
        lam, mu = (dl.SHIFT[tuple((np.add(k[i], k[i + 1]) % 2).tolist())] for i in (0, 1))
        c = np.linalg.lstsq(lat.n.T, g, rcond=None)[0]
        c, seen, rows = c - np.round(c), [], []
        for v in lam + np.vstack([np.zeros(4), cc.ROOTS]):
            p = cc.flat(v)[0]
            if any(np.allclose(d := (p - q) @ np.linalg.inv(cc.A3), np.round(d)) for q in seen):
                continue
            seen.append(p)
            u = 2 * p @ np.linalg.inv(cc.A3)
            beta = int(abs(u - np.round(u)).max() > .1)
            n, x, y = self.t.short(point, np.r_[c @ self.t.left, p], bound)
            w = np.round(np.cos(PI * n[:, :8] @ lat.n @ lat.gram @ h)) * dl.character(x[:, 8:], mu)
            rows.append((np.full(len(n), beta), (x[:, :8]**2).sum(1) - (x[:, 8:]**2).sum(1),
                         (y[:, 8:]**2).sum(1), w))
        assert len(seen) == 3
        return [np.concatenate(v) for v in zip(*rows, strict=True)]

    def integrand(self, ch, x):
        """L conj(F / (1 - x)) d^2x in the variable of the channel, up to one phase."""
        x = np.asarray(x, complex)
        lx, ly = np.log(x), np.log(1 - x)
        if self.odd < 2:                                            # closed formula
            if ch == 1:
                lx, ly = ly, lx
            elif ch == 2:
                lx, ly = -lx, np.log(1 - 1 / x)
            z = self.rr + self.pp
            s = np.exp(-(self.q2 + self.odd) * lx + self.qq * ly + np.conj(-lx + (z - 1) * ly))
            if self.odd == 1 and self.half:
                s = s * np.exp(-ly / 2) * (1 + np.exp(ly)) / 2
            return s * (np.exp(-2 * np.log(x) - 2 * np.conj(np.log(x))) if ch == 2 else 1)
        tau, l3 = nome(x)
        beta, spin, r2, w = self.at[ch]
        size = 42 / PI / tau.imag.min()                             # terms below 1e-9
        beta, spin, r2, w = (z[spin + 2 * r2 < size] for z in (beta, spin, r2, w))
        a, b = {0: (-self.q2, self.qq), 1: (self.qq, -self.q2), 2: (-self.qq, self.qq)}[ch]
        r = self.rr
        c, d = {0: (-self.r2, r - 1), 1: (r - 1, -self.r2), 2: (-r, r - 1)}[ch]
        eq = self.eq[ch][0]
        q = -1j * PI * np.conj(tau)[..., None] / 2
        v = np.array([[(np.exp(q * (p**2).sum(1)) * chi).sum(-1) for p, chi in row[0]]
                      for row in eq])                                           # eq, beta, x
        v = np.moveaxis(v, (0, 1), (-2, -1))
        e = np.stack([z * np.exp(np.conj(m * lx + n * ly)) for _, z, m, n in eq], -1)
        g = (np.linalg.pinv(v) @ e[..., None])[..., 0]                          # x, beta
        amp = w * np.exp(1j * PI * tau[..., None] * spin / 2 - PI * tau.imag[..., None] * r2)
        s = sum(g[..., i] * amp[..., beta == i].sum(-1) for i in (0, 1))
        return s * np.exp((a - 1) * lx + (b - 1) * ly - 4 * l3 + np.conj(c * lx + d * ly))

    def at_point(self, point, bound=12.):
        """Exchanged states at a point of the torus; relative phases of the three channels."""
        if self.odd == 2:
            self.at = {ch: self.states(point, ch, bound) for ch in self.order}
        self.glue, self.closure = {0: 1.}, 0.
        for ch in (1, 2):
            if ch == 1:
                x = np.array([EDGE, .5 + .5j, .5 + .7j, .5 - .3j])
                r = self.integrand(0, x) / self.integrand(1, 1 - x)
            else:
                x = np.array([EDGE, np.exp(1.3j), np.exp(1.9j), np.exp(-2.2j)])
                r = self.integrand(0, x) / self.integrand(2, 1 / x)
            self.glue[ch] = r.mean()
            self.closure = max(self.closure, abs(r / r.mean() - 1).max(), abs(abs(r.mean()) - 1))
        return self

    def powers(self, ch):
        """Smallest powers e of |x|^e in r^2 G in the channel, other than the pole."""
        if self.odd == 2:
            a = {0: -self.q2, 1: self.qq, 2: -self.qq}[ch] - 1
            _, spin, r2, _ = self.at[ch]
            e = 2 + 2 * a + spin + r2                               # left power, no oscillators
            return np.unique(np.round(e + 2 * np.maximum(0, np.ceil((r2 - e) / 2 - 1e-6)), 6))
        z = self.rr + self.pp
        one = self.qq + z + 1 - (self.half / 2 if self.odd else 0)      # x -> 1
        e = {0: 0., 1: one, 2: self.q2 + self.odd - 1 - self.qq - z}[ch]
        return np.array([0., *(e + k for k in ((0, 1) if e > 1e-9 else (1,)))])

    def value(self, point, bound=9., n=(10, 18), t1=1., top=14.):
        """{C, poles: coefficient of |x|^-2 in the three channels}."""
        self.at_point(point, bound)
        gl = np.polynomial.legendre.leggauss
        total, poles = 0., []
        th = 2 * PI * np.arange(n[1]) / n[1] + .1
        for ch in self.order:
            def g(t, th, ch=ch):                                    # r^2 x integrand
                x = np.exp(-t + 1j * th)
                y = self.glue[ch] * self.integrand(ch, x)
                return (y * np.exp(-2 * t)).real

            def mean(t, ch=ch):
                t = np.atleast_1d(t)
                y = g(np.repeat(t, len(th)), np.tile(th, len(t))).reshape(len(t), -1)
                if ch == 0 or ch == 2 and self.same:    # x^-2 xbar^-1 averages to zero
                    y = y - np.exp(t)[:, None] * np.cos(th)
                return y.mean(1)
            keep = [0.]
            for z in self.powers(ch):
                if z > keep[-1] + .03 and z < 1.1:
                    keep.append(float(z))
            keep, ts = np.array(keep), np.linspace(5., top, 20)
            ys = mean(ts)
            a = np.linalg.lstsq(np.exp(-np.outer(ts, keep)), ys, rcond=1e-7)[0]
            if ch == 0 or ch == 2 and self.same:
                a[0] = -self.qq
            pole = a[0] = a[0] if abs(a[0]) > 1e-3 else 0.
            if len(keep) > 1:
                y = np.exp(-np.outer(ts, keep[1:]))
                a[1:] = np.linalg.lstsq(y, ys - pole, rcond=1e-7)[0]
            poles.append(pole)
            # region between the boundary and the circle t = t1
            u, wu = gl(n[1])
            x, w = gl(n[0])
            for lo, hi in ((-PI / 3, PI / 3), (PI / 3, 5 * PI / 3)):
                z = (hi - lo) / 2 * u + (hi + lo) / 2
                t0 = np.log(np.maximum(2 * np.cos(z), 1.))
                t = (t1 - t0)[:, None] / 2 * x + (t1 + t0)[:, None] / 2
                s = g(t.ravel(), np.repeat(z, len(x))).reshape(t.shape) - pole
                total += (wu * (hi - lo) / 2 * ((t1 - t0) / 2 * (s @ w) - pole * t0)).sum()
            for lo, hi in itertools.pairwise((t1, 2., 4., 7., 10., top)):
                t = (hi - lo) / 2 * x + (hi + lo) / 2
                total += 2 * PI * (hi - lo) / 2 * (w * (mean(t) - pole)).sum()
            total += 2 * PI * (a[1:] * np.exp(-keep[1:] * top) / keep[1:]).sum()
        return {"C": float(total), "poles": poles}


def total(zeta, on):
    """Sum of zeta over the fields of the coupling, for each vev of `on`; zeta = {name: row}. A name
    "s20" is the vev of field 20, whose own term counts half (R6202)."""
    z = np.array(list(zeta.values()), float)
    for row, name in zip(z, zeta, strict=True):
        if name[0] == "s":
            row[list(on).index(int(name[1:]))] /= 2
    return z.sum(0)


def closed(rr, odd=0):
    """C / pi of two untwisted neutral fields with the product rr of their H-charges: 1 in the same
    plane, 0 in different planes. odd = 1: a plane-3 modulus and a field twisted by -1 in plane 3,
    rr = 1/2, where K = |f|^2 (T + Tbar)^(-1/2) - ln(T + Tbar) gives zeta = kappa^2 / 2."""
    k = Kahler.__new__(Kahler)
    k.odd, k.q2, k.qq, k.rr, k.pp, k.fit, k.half = odd, 2. - odd, 0., rr, 0., 0., float(odd)
    k.order, k.same = {0: 0, 1: 0, 2: 0}, False
    return k.value(None)["C"] / PI


if __name__ == "__main__":
    print("C / pi, expected 0, -1, -1/2:", closed(1.), closed(0.), closed(.5, 1))
