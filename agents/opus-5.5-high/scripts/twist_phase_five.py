# ruff: noqa: E501
r"""Four twist fields and one untwisted exponential: closed form on the covering torus (task twist-phase).

Twist fields A (oo), B (1), C (x), D (0); V_E at y. Cover: y = x sn^2(2 K nu), nu on the torus (1, tau), nu ~ -nu; the z plane is the
half torus nu = a + b tau / 2, 0 <= a < 1, 0 <= b <= 1; D, C, A, B sit at nu = 0, 1/2, tau/2, 1/2 + tau/2.
For one piece (one lattice vector P_E = e + o, already with its root of T_F and its image)
  G = P4(x) * sum over rows P' (even part c + d + e) of  e(f) q^(p'^2/2) exp(2 pi i nu o.p')  * Phi(nu)
  Phi = i^(al1) 2^(-o^2) th2^(2e.(c+d)) th3^(-2e.(b+c+d) - 2e.c + 2o^2) th4^(2e.(b+c)) prod th_i(nu)^(al_i),
  al1 = 2e.d - o^2, al2 = 2e.c - o^2, al3 = 2e.b - o^2, al4 = -(al1 + al2 + al3) - 2 o^2,
every power taken for the left and the right part (the differences are integers), p' the N-odd part of the row,
f = c(P', b) + c(m + P_E, d) + eps(m, P_E)/2 + eps(m, P')/2 + out(A) + out(C) + phases of the kets, m = K0 - P'.
Derived from: the oscillator sum between the two fold states (gives theta_1(2 nu)^(-o^2/2) and the zero mode factor),
the even part as free exponentials, and the sign conventions from the q -> 0 limit against the genus 0 formula (`sew0`).
Without excited twist fields.
"""

import numpy as np
from higher_couplings_algebra import S
from higher_couplings_amplitude import FourTwist


def modulus(x):
    """log q (q = exp(i pi tau)) of the cover branched at 0, x, 1, oo."""
    def agm(a, b):
        for _ in range(14):
            c = np.sqrt(a * b)
            c = np.where(np.abs((a + b) / 2 - c) <= np.abs((a + b) / 2 + c), c, -c)
            a, b = (a + b) / 2, c
        return a
    x = np.asarray(x, complex)
    k = np.pi / 2 / agm(np.ones_like(x), np.sqrt(1 - x))
    kp = np.pi / 2 / agm(np.ones_like(x), np.sqrt(x))
    return -np.pi * kp / k


def thetas(nu, lq, terms=7):
    """theta_1..4(nu | tau), argument pi nu."""
    z = np.pi * nu
    t1 = t2 = 0
    t3 = t4 = 1
    for n in range(terms):
        w = np.exp((n + 0.5) ** 2 * lq)
        t1 = t1 + 2 * (-1) ** n * w * np.sin((2 * n + 1) * z)
        t2 = t2 + 2 * w * np.cos((2 * n + 1) * z)
        w = np.exp((n + 1) ** 2 * lq)
        t3 = t3 + 2 * w * np.cos(2 * (n + 1) * z)
        t4 = t4 + 2 * (-1) ** (n + 1) * w * np.cos(2 * (n + 1) * z)
    return t1, t2, t3, t4


def power(z, a, b):
    """z^a conj(z)^b, a - b integer."""
    n = round(a - b)
    assert abs(a - b - n) < 1e-6, (a, b)
    return np.exp(2 * b * np.log(np.abs(z))) * z**n


class Five:
    """ids = (a, b, c, d): twist fields in pictures -1/2 (spin +), -1/2 (spin -), pc, pd; piece = (coefficients, vector) of the E term."""

    def __init__(self, form, ids, piece, pics=(0, -1), cut=14.0, which=0):
        self.form, self.amp, self.al = form, form.amp, form.amp.al
        amp, al = self.amp, self.al
        self.tool = FourTwist.__new__(FourTwist)
        self.tool.al, self.tool.amp, self.tool.cut = al, amp, cut
        a, b, c, d = ids
        self.ne, self.pe = piece
        need = amp.K0 - amp.tket(a, 1)[0] - amp.tket(b, -1)[0] - al.e(self.pe)
        self.kets, self.weight, self.ok, self.options = {"a": amp.tket(a, 1), "b": amp.tket(b, -1)}, 1.0, False, 0
        for mc, phc, wc, exc in ([(al.vec(c), 0, 1.0, None)] if pics[0] else form.zero(c)):
            for md, phd, wd, exd in ([(al.vec(d), 0, 1.0, None)] if pics[1] else form.zero(d)):
                if np.abs(mc + md - need).max() < 1e-6:
                    if self.options == which:                  # several choices of roots can close: one object per choice
                        self.ok = True
                        self.excited = exc is not None or exd is not None
                        self.kets["c"], self.kets["d"], self.weight = (mc, phc), (md, phd), wc * wd
                    self.options += 1

    def channel(self, order):
        al, amp, (a, b, c, d) = self.al, self.amp, (self.kets[i] for i in order)
        K0, pe, ne = amp.K0, self.pe, self.ne
        e = al.e(pe)
        oe = pe - e
        rows = self.tool.kernel(amp.section(c[0] + d[0] + e))
        assert np.abs(b[0] + al.e(rows[0] @ al.b) - (K0 - a[0])).max() < 1e-6
        m = al.coef(K0) - rows
        f = self.tool.phases(rows, b[0]) + self.tool.phases(m + ne, d[0]) + ((m @ al.M % 2) * ne).sum(1) % 2 / 2 + ((m @ al.M % 2) * rows).sum(1) % 2 / 2
        f = f + float(self.form.kappa(a[0]) + a[1] + b[1] + self.form.kappa(c[0]) + c[1] + d[1])
        p = rows @ al.b
        o = (p - p @ al.N) / 2
        lab = [np.einsum("ni,ij,nj->n", o, mt, o) / 2 / S**2 for mt in (al.metl, al.metr)] + [o @ mt @ oe / S**2 for mt in (al.metl, al.metr)]
        key = np.round(np.stack(lab, 1) * 144).astype(np.int64)
        u, inv = np.unique(key, axis=0, return_inverse=True)
        ph = np.exp(2j * np.pi * f)
        tot = np.bincount(inv.ravel(), ph.real) + 1j * np.bincount(inv.ravel(), ph.imag)
        keep = np.abs(tot) > 1e-7
        lev = u[keep] / 144, tot[keep]
        ip = lambda v, w: np.array([al.ip(v, w, al.metl), al.ip(v, w, al.metr)])  # noqa: E731
        o2 = ip(oe, oe)
        al1, al2, al3 = 2 * ip(e, d[0]) - o2, 2 * ip(e, c[0]) - o2, 2 * ip(e, b[0]) - o2
        al4 = -(al1 + al2 + al3) - 2 * o2
        con = 2 * ip(e, c[0] + d[0]), -2 * ip(e, b[0] + c[0] + d[0]) - 2 * ip(e, c[0]) + 2 * o2, 2 * ip(e, b[0] + c[0])
        ex = [al.ip(c[0], d[0], al.metl), al.ip(c[0], d[0], al.metr), al.ip(b[0], c[0], al.metl), al.ip(b[0], c[0], al.metr)]
        raw = {"rows": rows, "f": f, "o": o, "kets": (a, b, c, d), "oe": oe, "e": e}
        return {"ex": ex, "lev": lev, "al": (al1, al2, al3, al4), "con": con, "o2": o2, "raw": raw}

    def value(self, bl, x, nu, measure=True):
        """G(x, y(nu)) [times |dy/dnu|^2]; x scalar, nu array. Returns (y, value)."""
        nl, nr = self.al.nodd
        lq = modulus(x)
        _, c2, c3, c4 = thetas(0.0, lq)
        t = thetas(nu, lq)
        y = c2**2 / c3**2 * t[0] ** 2 / t[3] ** 2
        lab, co = bl["lev"]
        if not len(co):
            return y, np.zeros_like(nu, complex)
        th = sum(cf * np.exp(k[0] * lq + k[1] * np.conj(lq) + 2j * np.pi * nu * k[2] + np.conj(2j * np.pi * nu) * k[3]) for k, cf in zip(lab, co, strict=True))
        cd, cdb, bc, bcb = bl["ex"]
        lx, l1 = np.log(x + 0j), np.log(1 - x + 0j)
        p4 = np.exp((cd - nl / 8) * lx + (cdb - nr / 8) * np.conj(lx) + (bc - nl / 8) * l1 + (bcb - nr / 8) * np.conj(l1)) / c3**nl / np.conj(c3) ** nr
        phi = 1j ** round(bl["al"][0][0] - bl["al"][0][1]) * 2.0 ** -bl["o2"].sum()
        for cst, ex in zip((c2, c3, c4), bl["con"], strict=True):
            phi = phi * power(cst, *ex)
        for fn, ex in zip(t, bl["al"], strict=True):
            phi = phi * power(fn, *ex)
        out = p4 * th * phi
        if measure:
            dy = 2 * np.pi * c4**2 * c2**2 / c3**2 * t[0] * t[1] * t[2] / t[3] ** 3
            out = out * np.abs(dy) ** 2
        return y, out

    def sew0(self, bl, x, nu):
        """Leading term at small x from the genus 0 formulas: sum over rows of <A|V_P'(1)|B> <V_m(oo) V_E(y) T_C(x) T_D(0)>."""
        al = self.al
        nl, nr = al.nodd
        r = bl["raw"]
        a, b, c, d = r["kets"]
        lq = modulus(x)
        _, c2, c3, c4 = thetas(0.0, lq)
        t = thetas(nu, lq)
        y = c2**2 / c3**2 * t[0] ** 2 / t[3] ** 2
        w2 = 1j * (c3 / c4) * t[0] / t[1]
        e, oe, pe = r["e"], r["oe"], self.pe
        npe = pe @ al.N
        ip = lambda v, w: np.array([al.ip(v, w, al.metl), al.ip(v, w, al.metr)])  # noqa: E731
        o2 = ip(oe, oe)
        tot = np.zeros_like(nu, complex)
        p = r["rows"] @ al.b
        mv = self.amp.K0 - p
        base = ip(c[0], d[0]) + ip(e, c[0] + d[0]) - o2 / 2 - np.array([nl, nr]) / 8 + 2
        for k in range(len(p)):
            orow = r["o"][k]
            n2 = ip(orow, orow)
            if n2.sum() > 6:
                continue
            ex = base + n2 / 2
            term = np.exp(2j * np.pi * r["f"][k]) * 2.0 ** (-2 * n2.sum() - o2.sum()) * power(x, *ex) * np.abs(y - x) ** -4
            term = term * power(w2, *(2 * ip(e, d[0]) - o2)) * power(1 - w2, *ip(mv[k], pe)) * power(1 + w2, *ip(mv[k], npe))
            tot = tot + term
        return y, tot

    # ------------------------------------------------------------ integration
    def worst(self, bl):
        """Least al_L + al_R + 4 over the four twist points: positive means an absolutely convergent nu integral."""
        return min(float(a.sum()) + 4 for a in bl["al"])

    def integral(self, nr=20, nt=16, n=8):
        """int d^2x d^2y G over the plane twice: three channels on the fundamental third of the x plane, y on the half torus."""
        ch = [self.channel(o) for o in ("abcd", "adcb", "dbca")]
        if not any(len(c["lev"][1]) for c in ch):
            return 0.0, 9.0
        conv = min(self.worst(c) for c in ch)
        t, wt = np.polynomial.legendre.leggauss(nr)
        th, wth = np.polynomial.legendre.leggauss(nt)
        tot = 0
        for c in ch:
            for lo, hi in ((-np.pi, -np.pi / 3), (-np.pi / 3, 0), (0, np.pi / 3), (np.pi / 3, np.pi)):
                a = (hi + lo) / 2 + (hi - lo) / 2 * th
                R = np.where(np.abs(a) < np.pi / 3 + 1e-9, 0.5 / np.cos(a), 1.0)
                u = (t + 1) / 2
                for ai, Ri, wi in zip(a, R, wth * (hi - lo) / 2, strict=True):
                    for uj, wj in zip(u, wt / 2, strict=True):
                        r = Ri * uj**12
                        x = r * np.exp(1j * ai)
                        nu, w = half_torus(modulus(x), n)
                        inner = (w * self.value(c, x, nu)[1]).sum()
                        tot += wi * wj * inner * r * Ri * 12 * uj**11
        return tot, conv


def half_torus(lq, n=8, grade=6):
    """Points and weights (d^2 nu included) on nu = a + b tau/2, graded towards the four twist points (Duffy triangles)."""
    tau = lq / (1j * np.pi)
    g, wg = np.polynomial.legendre.leggauss(n)
    u, wu = (g + 1) / 2, wg / 2
    s, ws = u**grade, wu * grade * u ** (grade - 1)
    S_, T_ = np.meshgrid(s, u, indexing="ij")
    W = np.outer(ws, wu) * S_
    xi = np.concatenate([S_.ravel(), (S_ * T_).ravel()])
    eta = np.concatenate([(S_ * T_).ravel(), S_.ravel()])
    w0 = np.concatenate([W.ravel(), W.ravel()])
    pts, wts = [], []
    for a0 in (0.0, 0.5):
        for b0, sb in ((0.0, 1), (1.0, -1)):
            for sa in (1, -1):
                pts.append(a0 + sa * xi / 4 + (b0 + sb * eta / 2) * tau / 2)
                wts.append(w0 / 8 * tau.imag / 2)
    return np.concatenate(pts), np.concatenate(wts)


def nu_of(y, x):
    """nu with y = x sn^2(2 K nu) (mpmath, one point)."""
    import mpmath as mp

    m = mp.mpc(complex(x))
    return complex(mp.ellipf(mp.asin(mp.sqrt(mp.mpc(complex(y)) / m)), m) / (2 * mp.ellipk(m)))


def continued(five, nr=16, nt=12, n=8, u0=0.2, deg=6, cut_check=True):
    """The same integral with the corner x' -> 0 of each channel continued analytically (zero momentum: power divergences and
    marginal terms whose angular average vanishes). With r = R u^12 the radial integrand is J(u) = u^p0 (c_0 + c_1 u^2 + ...):
    numerical on u0 < u < 1, the fitted series integrated term by term on 0 < u < u0 (u^-1 gives c (log R / 12 + log u0), its pole dropped).
    Returns (integral, diagnostics): worst misfit of the series at a held-out point, size of the dropped pole relative to the integral scale,
    leading exponents p0 by channel."""
    ch = [five.channel(o) for o in ("abcd", "adcb", "dbca")]
    if not any(len(c["lev"][1]) for c in ch):
        return 0.0, {"zero levels": True}
    g, wg = np.polynomial.legendre.leggauss(nr)
    th, wth = np.polynomial.legendre.leggauss(nt)
    un, wn = u0 + (1 - u0) * (g + 1) / 2, wg * (1 - u0) / 2
    us = np.linspace(0.5 * u0, 1.2 * u0, 2 * deg + 4)
    hold = 0.35 * u0
    tot, pole, scale, misfit, p0s = 0, 0, 0, 0.0, []

    def J(c, ai, Ri, u):
        r = Ri * u**12
        x = r * np.exp(1j * ai)
        nu, w = half_torus(modulus(x), n)
        return (w * five.value(c, x, nu)[1]).sum() * r * Ri * 12 * u**11

    for c in ch:
        if not len(c["lev"][1]):
            p0s.append(None)
            continue
        v = [abs(J(c, 0.9, 1.0, u)) for u in (0.5 * u0, 0.25 * u0)]
        p0 = 2 * int(np.round((np.log(v[1] / v[0]) / np.log(0.5) - 1) / 2)) + 1 - 2    # nearest odd power of u, and one lower power allowed in the fit
        p0s.append(p0)
        for lo, hi in ((-np.pi, -np.pi / 3), (-np.pi / 3, 0), (0, np.pi / 3), (np.pi / 3, np.pi)):
            a = (hi + lo) / 2 + (hi - lo) / 2 * th
            R = np.where(np.abs(a) < np.pi / 3 + 1e-9, 0.5 / np.cos(a), 1.0)
            for ai, Ri, wi in zip(a, R, wth * (hi - lo) / 2, strict=True):
                outer = sum(wj * J(c, ai, Ri, uj) for uj, wj in zip(un, wn, strict=True))
                gs = np.array([J(c, ai, Ri, u) * u ** (-p0) for u in us])
                t = (us / u0) ** 2
                co = np.linalg.lstsq(np.vander(t, deg + 1, increasing=True).astype(complex), gs, rcond=None)[0]
                jh = J(c, ai, Ri, hold) * hold ** (-p0)
                fit = sum(ck * (hold / u0) ** (2 * k) for k, ck in enumerate(co))
                misfit = max(misfit, abs(fit - jh) / (abs(jh) + 1e-300))
                inner = 0
                for k, ck in enumerate(co):
                    e = p0 + 2 * k + 1
                    if e == 0:
                        inner += ck * u0 ** (p0 + 1) * (np.log(Ri) / 12 + np.log(u0))      # ck: coefficient of (u/u0)^(2k) u^p0, 2k = -p0 - 1
                        pole += wi * ck * u0 ** (p0 + 1)
                    else:
                        inner += ck * u0 ** (p0 + 1) / e
                tot += wi * (outer + inner)
                scale += wi * abs(outer + inner)
    return tot, {"misfit": float(misfit), "pole / scale": float(abs(pole) / (scale + 1e-300)), "p0": p0s, "scale": float(scale)}
