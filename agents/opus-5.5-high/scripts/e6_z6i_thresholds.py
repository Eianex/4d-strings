"""One-loop string thresholds of the Z6-I spectra without supersymmetry (task z6i-forces).

Own partition function, built block by block from the definition (h, delta, extra even shift e of
order m) and not from the lists of massless states. Sector g1 = theta^a h^k e^j, trace with
g2 = theta^b h^l e^i. The left lattice is N(E6^4) seen orthogonally to the A2 of the glue; theta
exchanges the blocks 0, 1 and flips block 3, so
    a, b even   product of four block thetas                          / eta^24
    b odd       vectors fixed by the exchange                         (eta(t) / eta(2t))^8 / eta^16
    a odd       projections on the invariant space, D copies          (eta(t) / eta(t/2))^8 / eta^16
    a, b odd    g1 acts as e(L0 - L0bar): the a odd, b even trace at tau + 1.
Right side: theta is the shift v' of E6 (e6_z6i_right), and all the fermions are bosonised.
Gauge factor a: B_a = 2 str Q^2 (1/12 - chi^2) with 1/12 -> E2bar/12 and Q^2 -> Q^2 - 1/(4 pi tau_2)
(directions with u^2 = 1: level 2, and alpha_1 with 3/5). Kaplunovsky, hep-th/9205070:
    16 pi^2 / g_a^2 (mu) = common + b_a ln(M_s^2 / mu^2) + Delta_a,
    Delta_a = int_F d^2 tau / tau_2 (B_a - b_a),    delta(1/alpha_a) = Delta_a / 4 pi.
`Delta_a` = V_a + U; U comes from the -1/(4 pi tau_2) term and is the same for the three forces.
Above tau_2 = 1 the integral over tau_1 keeps equal left and right levels: the average is computed
at Im tau = 1 on the left and 2 tau_2 - 1 on the right, level by level, and the integral over tau_2
is an exponential integral. Levels below zero must cancel (no tachyon): `below`.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CONTENT.json OUT.json ROW ...
     ... python FILE controls ROW ...
"""

import itertools
import json
import sys
import time
from pathlib import Path

import e6_next_class as nc
import e6_z6i_index as zi
import e6_z6i_right as rr
import e6_z6i_scan as sc
import e6_z6i_states as st
import numpy as np
from scipy.special import expn

ORDERS = Path(__file__).resolve().parents[1] / "data" / "e6_z6i_yukawa_orders.json"
V, W, C, OM = st.V, st.W, zi.C, zi.OM
BOUND, LEVEL = 14.5, 6.6


def ph(x):
    return np.exp(2j * np.pi * x)


def eta(t):
    q = ph(t)
    out = ph(t / 24)
    for n in range(1, 60):
        out = out * (1 - q**n)
    return out


def e2_series(n):
    return np.array([1.] + [-24. * sum(d for d in range(1, k + 1) if k % d == 0)
                            for k in range(1, n)])


def inverse_eta(power, n):
    """Coefficients of prod (1 - q^k)^-power."""
    c = np.zeros(n)
    c[0] = 1
    for k in range(1, n):
        for _ in range(power):
            for i in range(k, n):
                c[i] += c[i - k]
    return c


def kclass(y):
    """Class (0, 1, 2) of the component of y (row vectors of E6*) along K."""
    n = np.round(y @ C @ zi.K.T).astype(int)
    return (n[..., 0] - n[..., 1]) % 3


class Threshold:
    def __init__(self, row, dirs, susy=False, bound=BOUND, level=LEVEL):
        """dirs: rows of charges in the 18 orthonormal columns of e6_z6i_scan.euclid, norm 1."""
        self.h, self.d, self.e = (np.array(row.get(x, [0] * 24), float).reshape(4, 6) / 216
                                  for x in ("216 h", "216 delta", "216 even"))
        self.m = row.get("m", 1) if self.e.any() else 1
        self.eps, self.case, self.susy = row["eps"], row["case"], susy
        self.bound, self.level = bound, level
        self.R, self.om = st.right(), rr.omega(st.right())
        w = np.array(dirs)
        assert np.abs((w**2).sum(1) - 1).max() < 1e-4, (w**2).sum(1)
        ch = sc.CH
        self.u = [w[:, :6] @ ch.T / np.sqrt(2), w[:, 6:12] @ ch.T, w[:, 12:] @ ch.T]   # y.u
        # reps of E6 + w Omega with K class c, projected on K^perp
        pts = {}
        for x in range(3):
            y = zi.E_STAR.pts(x * OM, 4.1)
            for c in range(3):
                pts[x, c] = y[np.flatnonzero(kclass(y) == c)[0]] @ zi.PK
        self.rep = pts
        co = np.array(nc.model(self.case).coords.tolist(), float)
        om = np.array([float(t) for t in nc.ne.OMEGA1])
        at = 12 if self.case == "A" else 18
        right = [next(c for c in range(3) if st.near(p - c * om).all()) for p in co[:, 24:]]
        kc = [self.k_of_projected(x[at:at + 6]) for x in co]
        self.sign = next(s for s in (1, 2) if all((s * a - b) % 3 == 0 for a, b in
                                                  zip(kc, right, strict=True)))
        self.copies, self.memo, self.rmemo = 1, {}, {}
        self.elements = [(a, k, j) for a in range(6) for k in range(1 if susy else 2)
                         for j in range(self.m)]

    def k_of_projected(self, y):
        for (_, c), r in self.rep.items():
            z = (y - r) @ zi.Q_LAT.co
            if np.abs(z - np.round(z)).max() < 1e-5 and np.abs(y @ zi.PK - y).max() < 1e-5 and \
                    self.near_lattice(y - r):
                return c
        raise ValueError(y)

    @staticmethod
    def near_lattice(v):
        return np.abs(v - np.round(v)).max() < 1e-5

    # ------------------------------------------------------------ left side
    def table(self, y, norm, u, ts):
        """Sum over points of e(y.t) (1, y.u, (y.u)^2) for each norm: (norms, [t, norm, 1 + 2D])."""
        if not len(y):
            return np.zeros(1), np.zeros((len(ts), 1, 1 + 2 * len(u)), complex)
        _, first, inv = np.unique(np.round(norm, 5), return_index=True, return_inverse=True)
        n = norm[first]
        x = y @ u.T
        mom = np.hstack([np.ones((len(y), 1)), x, x**2])
        order = np.argsort(inv, kind="stable")
        cut = np.r_[0, np.flatnonzero(np.diff(inv[order])) + 1]
        p = ph(y[order] @ C @ ts.T)                              # points x t
        out = np.stack([np.add.reduceat(p * mom[order, i:i + 1], cut, axis=0).T
                        for i in range(mom.shape[1])], 2)
        return n, out

    def blocks(self, a, s, b, ts):
        """[(right class, [tables of the factors])] for the parity of a and b."""
        B, key = self.bound, lambda *x: x
        u, K2 = self.u, self.case == "A"
        out, memo = [], {}

        def spect(which, x, c, kind):
            """Block 2 or 3 with word class x and K class c (None: no K here)."""
            z = key(which, x, c, kind)
            if z in memo:
                return memo[z]
            i = 1 if which == 2 else 2
            sh = s[2] if which == 2 else s[3]
            t = ts[:, 12:18] if which == 2 else ts[:, 18:]
            r = x * OM if c is None else self.rep[x % 3, c]
            lat = zi.E_STAR if c is None else zi.Q_LAT
            if kind == "proj":                                 # block 3 projected on the flip
                lat = zi.F_LAT if c is None else zi.FQ_LAT
                y = np.vstack([lat.pts((v * OM if c is None else self.rep[v, c]) @ zi.HF + sh, B)
                               for v in range(3)])
                y = y[np.unique(np.round(y, 5) + 0., axis=0, return_index=True)[1]]
            else:
                y = lat.pts(r + sh, B)
                if kind == "fix":
                    y = y[np.abs(y @ zi.FLIP - y).max(1) < 1e-5] if len(y) else y
            memo[z] = self.table(y, np.einsum("ni,ij,nj->n", y, C, y), u[i], t)
            return memo[z]

        def pair(kind, x):
            z = key("p", kind, x)
            if z not in memo:
                if kind == "one":
                    y = zi.E_STAR.pts(x * OM + s[0], B)
                    memo[z] = self.table(y, np.einsum("ni,ij,nj->n", y, C, y), u[0], ts[:, :6])
                else:
                    y = (zi.E_STAR.pts(x * OM + s[0], B / 2) if kind == "fix" else
                         zi.E_STAR.pts(x * OM + 2 * s[0], 2 * B) / 2)
                    memo[z] = self.table(y, 2 * np.einsum("ni,ij,nj->n", y, C, y), 2 * u[0],
                                         2 * ts[:, :6])
            return memo[z]
        cs = range(3)
        c2, c3 = (lambda c: c if K2 else None), (lambda c: None if K2 else c)
        for c in cs:
            r = self.sign * c % 3
            if a % 2:
                for x in range(3):
                    out.append((r, [pair("half", x), spect(2, x, c2(c), ""),
                                    spect(3, 0, c3(c), "proj")]))
            elif b % 2:
                for x in range(3):
                    out.append((r, [pair("fix", x), spect(2, 2 * x % 3, c2(c), ""),
                                    spect(3, 0, c3(c), "fix")]))
            else:
                for x, y in itertools.product(range(3), repeat=2):
                    out.append((r, [pair("one", x), pair("one", y), spect(2, (x + y) % 3, c2(c),
                                    ""), spect(3, (x + 2 * y) % 3, c3(c), "")]))
        return out

    def left(self, a, s, b, ts, tau):
        """[t, right class, tau, 1 + D]: lattice sums (1, Q_d^2) times the left oscillators."""
        D = len(self.u[0])
        out = np.zeros((len(ts), 3, len(tau), 1 + D), complex)
        done = {}

        def val(f):
            if id(f) not in done:
                n, x = f
                done[id(f)] = np.einsum("tnm,nz->tzm", x, ph(np.outer(n / 2, tau)))
            return done[id(f)]

        def times(x, y):
            z = np.empty_like(x)
            i, j = slice(1, 1 + D), slice(1 + D, 1 + 2 * D)
            z[..., :1] = x[..., :1] * y[..., :1]
            z[..., i] = x[..., i] * y[..., :1] + x[..., :1] * y[..., i]
            z[..., j] = x[..., j] * y[..., :1] + 2 * x[..., i] * y[..., i] + x[..., :1] * y[..., j]
            return z
        pre = {}
        for c, fs in self.blocks(a, s, b, ts):
            k = tuple(id(f) for f in fs[:-2])
            if k not in pre:
                pre[k] = val(fs[0]) if len(fs) == 3 else times(val(fs[0]), val(fs[1]))
            z = times(times(pre[k], val(fs[-2])), val(fs[-1]))
            out[:, c] += np.concatenate([z[..., :1], z[..., 1 + D:]], -1)
        e = eta(tau)
        osc = e**-24. if not (a % 2 or b % 2) else e**-16. * (
            self.copies * (e / eta(tau / 2))**8 if a % 2 else (e / eta(2 * tau))**8)
        # integer powers of eta: the branch is the one of the product
        return out * osc[None, None, :, None]

    # ------------------------------------------------------------ right side
    def right(self, a, k):
        """(levels, coefficients [level, b, l, class, 2]) of the right movers: insertion 1 with
        (-1)^F, and 2 (E2/12 - r0^2) with (-1)^F."""
        if (a, k) in self.rmemo:
            return self.rmemo[a, k]
        lv = self.level
        g = self.R.simple @ self.R.simple.T
        r = 6
        box = np.array(list(itertools.product(range(-r, r + 1), repeat=4)), float)
        rs = np.vstack([box[box.sum(1) % 2 == 1], (t := box - .5)[t.sum(1) % 2 == 0]])
        rs = rs + a * V + k * W
        rs = rs[(rs**2).sum(1) < 2 * lv + 1]
        sg = np.where(np.abs(rs[:, 0] - np.round(rs[:, 0])) < .1, 1., -1.)
        bs = np.arange(6)
        # fermions by level
        nr = (rs**2).sum(1) / 2
        _, first, inv = np.unique(np.round(nr, 6), return_index=True, return_inverse=True)
        nr = nr[first]
        f = np.zeros((len(nr), 6, 2, 2), complex)
        for b in bs:
            for l in (0, 1):                                   # noqa: E741
                p = sg * ph(-b * rs @ V - l * rs @ W)
                np.add.at(f[:, b, l, 0], inv, p)
                np.add.at(f[:, b, l, 1], inv, -2 * p * rs[:, 0]**2)
        e6 = []
        for c in range(3):
            p = zi.short(g, (c * self.om + a * self.R.v) @ np.linalg.inv(self.R.simple),
                         2 * lv + 1) @ self.R.simple
            n = (p**2).sum(1) / 2
            _, first, i = np.unique(np.round(n, 6), return_index=True, return_inverse=True)
            n = n[first]
            x = np.zeros((len(n), 6), complex)
            for b in bs:
                np.add.at(x[:, b], i, ph(-b * p @ self.R.v))
            e6.append((n, x))
        N = int(lv) + 2
        inv12, e2 = inverse_eta(12, N), e2_series(N)
        both = np.convolve(inv12, e2)[:N] / 6
        out, exact = {}, {}
        for c, (n, x) in enumerate(e6):
            for i, y in enumerate(n):
                for j, z in enumerate(nr):
                    if y + z - .5 > lv:
                        continue
                    t = x[i][:, None, None] * f[j]
                    for o in range(int(lv - (y + z - .5)) + 1):
                        q = round(y + z - .5 + o, 5)
                        exact.setdefault(q, y + z - .5 + o)
                        if q not in out:
                            out[q] = np.zeros((6, 2, 3, 2), complex)
                        out[q][:, :, c, 0] += inv12[o] * t[:, :, 0]
                        out[q][:, :, c, 1] += inv12[o] * t[:, :, 1] + both[o] * t[:, :, 0]
        lev = np.array(sorted(out))
        self.rmemo[a, k] = np.array([exact[x] for x in lev]), np.array([out[x] for x in lev])
        return self.rmemo[a, k]

    # ------------------------------------------------------------ sectors
    def groups(self, g1):
        """For g1: [(shifted by one?, parity of b, list of (b, l, i), vectors t, constants)]."""
        a, k, j = g1
        dot = lambda x, y: float(np.einsum("bi,ij,bj->", x, C, y))   # noqa: E731
        h, d, e, eps = self.h, self.d, self.e, self.eps
        hh, hd, ff = dot(h, h), dot(h, d), dot(d, d)
        rv = V @ V + self.R.v @ self.R.v
        cT = -k * hd - a * (hh - rv) / 2 + k * eps / 2
        cH = -k * (ff - 1) / 2 + a * eps / 2
        cE = -dot(a * h + k * d + j * e, e)
        out = {}
        for b, l, i in self.elements:                          # noqa: E741
            one = a % 2 == 1 and b % 2 == 1
            x = (b - a, l - k, i - j) if one else (b, l, i)
            t = (x[0] * h + x[1] * d + x[2] * e).ravel()
            out.setdefault((one, b % 2), []).append(((x[0] % 6, x[1] % 2), t,
                                                     x[0] * cT + x[1] * cH + x[2] * cE,
                                                     (b, l, i)))
        if self.susy:
            for v in out.values():
                v[:] = [(x[0], x[1], x[2], x[3]) for x in v]
        return out

    def half(self, g1, only=None):
        """Generator of (tau + 1?, left function, right coefficients) for g1."""
        a, k, j = g1
        s = a * self.h + k * self.d + j * self.e
        lev, co = self.right(a, k)
        for (one, par), v in self.groups(g1).items():
            if only is not None:
                v = [x for x in v if x[3] == only]
                if not v:
                    continue
            ts = np.array([x[1] for x in v])
            c = ph(np.array([x[2] for x in v]))
            r = np.stack([co[:, x[0][0], x[0][1]] for x in v], 1)   # level, g2, class, ins
            yield one, (lambda tau, ts=ts, par=par, one=one: self.left(
                a, s, 0 if one else par, ts, tau)), r * c[None, :, None, None], lev

    def pairs(self, tau, only=None, sectors=None):
        """Sum over sectors at points tau: columns Z (insertion 1), Y, F_d (helicity, Q_d^2).
        Without the factor 1/|G|."""
        tau = np.asarray(tau, complex)
        out = np.zeros((len(tau), 2 + len(self.u[0])), complex)
        for g1 in sectors or self.elements:
            for one, left, r, lev in self.half(g1, only):
                t = tau + one
                L = left(t)
                q = np.conj(ph(np.outer(lev, t)))
                rr_ = np.einsum("ngci,nz->gczi", r, q)
                out[:, 0] += np.einsum("gcz,gcz->z", L[..., 0], rr_[..., 0])
                out[:, 1:] += np.einsum("gczm,gcz->zm", L, rr_[..., 1])
        return out

    def order(self):
        return len(self.elements)

    def tail(self, n1=16, top=1.):
        """Averages over tau_1 for each right level: (levels, [level, columns]), at Im = top on the
        left; coefficient of exp(-4 pi level tau_2)."""
        t1 = np.arange(n1) / n1
        out = {}
        for g1 in self.elements:
            for one, left, r, lev in self.half(g1):
                L = left(t1 + 1j * top + one)
                p = np.conj(ph(np.outer(lev, t1 + one))) * np.exp(2 * np.pi * lev * top)[:, None]
                x = np.einsum("gczm,ngci,nz->nmi", L, r, p) / n1
                y = np.concatenate([x[:, :1, 0], x[:, :, 1]], 1)
                for i, q in enumerate(lev):
                    out[round(q, 5)] = out.get(round(q, 5), 0) + y[i]
        lev = np.array([q for q in sorted(out) if q < 3.2])     # e^(-4 pi 3.2) = 3e-18
        return lev, np.array([out[q] for q in lev]) / self.order()

    def integral(self, n1=14, n2=14, cut=1., tail=None):
        """{Delta, U, b, below, ...}; cut >= 1: where the exact tail starts."""
        lev, x = tail or self.tail()
        size = np.abs(x) * np.exp(-4 * np.pi * np.maximum(lev, 0))[:, None]
        assert (np.abs(x.imag) * np.exp(-4 * np.pi * np.maximum(lev, 0))[:, None]).max() < 1e-7 * (
            size.max()), "complex average"
        x = x.real
        neg = lev < -1e-4
        zero = np.abs(lev) < 1e-4
        pos = lev > 1e-4
        b = x[zero][0]
        # tau_2 > cut: B = sum F_h e^{-4 pi h t}, Y/(4 pi t^2)
        e1 = expn(1, 4 * np.pi * lev[pos] * cut)
        e2 = expn(2, 4 * np.pi * lev[pos] * cut) / cut
        V_ = e1 @ x[pos][:, 2:]
        U = -(b[1] / cut + e2 @ x[pos][:, 1]) / (4 * np.pi)
        zz = b[0] / (2 * cut**2) + expn(3, 4 * np.pi * lev[pos] * cut) / cut**2 @ x[pos][:, 0]
        # below the cut, |tau_1| < 1/2
        tau, ww = nodes(n1, n2, cut)
        t2 = tau.imag
        f = self.pairs(tau) / self.order()
        V_ = V_ + (ww / t2) @ (f[:, 2:].real - b[2:])
        U = U - (ww / t2**2) @ f[:, 1].real / (4 * np.pi)
        zz = zz + (ww / t2**3) @ f[:, 0].real
        return {"b": b[2:], "V": V_, "U": float(U), "Delta": V_ + U, "str(1/12 - chi^2)": b[1],
                "bosons - fermions": b[0], "integral of Z": float(zz),
                "below": float(np.abs(x[neg]).max()) if neg.any() else 0.,
                "lightest": [[float(q), *map(float, y)] for q, y in zip(
                    lev[pos], x[pos], strict=True) if np.abs(y).max() > 1e-6][:4]}


def nodes(n1, n2, cut):
    """Points and weights (d^2 tau) of the fundamental domain below tau_2 = cut."""
    g, w = np.polynomial.legendre.leggauss(n1)
    p, v = np.polynomial.legendre.leggauss(n2)
    t1 = g / 2                                                  # -1/2 .. 1/2
    lo = np.sqrt(1 - t1**2)
    t2 = lo[:, None] + (cut - lo)[:, None] * (p + 1) / 2
    ww = (w / 2)[:, None] * (cut - lo)[:, None] * v / 2
    return (t1[:, None] + 1j * t2).ravel(), ww.ravel()


def controls(rows):
    """Integrator on 1 and J = j - 744 (pi / 3 and -8 pi), and supersymmetric parents."""
    for n1, n2, cut in ((14, 14, 1.), (10, 12, 1.25)):
        tau, w = nodes(n1, n2, cut)
        q = ph(tau)
        e4 = 1 + 240 * sum(sum(d**3 for d in range(1, k + 1) if k % d == 0) * q**k
                           for k in range(1, 40))
        j = e4**3 / eta(tau)**24 - 744
        print("control 1:", (w / tau.imag**2).sum() + 1 / cut - np.pi / 3, " J:",
              ((w / tau.imag**2) @ j).real + 8 * np.pi)
    models = {r["n"]: r for r in json.loads(ORDERS.read_text())["models"]}
    for n in rows:
        t = Threshold(models[int(n)], unit(), susy=True)
        z = np.array([.13 + 1.1j, -.31 + .97j])
        x, y = t.pairs(z) / t.order(), t.pairs(-1 / z) / t.order()
        print("supersymmetric parent of", n, "Z", np.abs(x[:, 0]).max(), "S on tau_2 B",
              np.abs(z.imag * (x[:, 2] - x[:, 1] / (4 * np.pi * z.imag)) / ((-1 / z).imag * (
                  y[:, 2] - y[:, 1] / (4 * np.pi * (-1 / z).imag))) - 1).max(), flush=True)


def unit():
    """A charge direction of norm 1 inside block 2."""
    w = np.zeros((1, 18))
    w[0, 6:12] = np.eye(6)[0] @ zi.PK @ sc.CH
    return w / np.sqrt((w**2).sum())


def snap(w):
    """Charge vectors with their rational coordinates in the root basis made exact."""
    ch, r = sc.CH, np.sqrt(2)
    ic = np.linalg.inv(ch)
    x = 1296 * np.hstack([w[:, :6] * r @ ic, w[:, 6:12] @ ic, w[:, 12:] @ ic])
    assert np.abs(x - np.round(x)).max() < 1e-2, np.abs(x - np.round(x)).max()
    x = np.round(x) / 1296
    return np.hstack([x[:, :6] @ ch / r, x[:, 6:12] @ ch, x[:, 12:] @ ch])


def directions(c):
    """Unit charge vectors: hypercharge, weak, colour, then the hidden factors."""
    a, b, w, f = snap(np.array(c["frame"]))
    y = f - (4 * a + 2 * b) / 3 - w
    return np.array([y * np.sqrt(.6), w, a])


def main(content, out, rows):
    data = json.loads(Path(content).read_text())
    models = {r["n"]: r for r in json.loads(ORDERS.read_text())["models"]}
    res = json.loads(Path(out).read_text()) if Path(out).exists() else {}
    for n in rows:
        t0, c = time.time(), data[n]["readings"][0]
        t = Threshold(models[int(n)], directions(c))
        z = np.array([.13 + 1.1j, -.31 + .97j])
        x, y, s = (t.pairs(p) / t.order() for p in (z, -1 / z, z + 1))

        def weigh(p, v):                                      # invariants: Z / tau_2, tau_2 B_a
            t2 = p.imag[:, None]
            return np.hstack([v[:, :1] / t2, t2 * (v[:, 2:] - v[:, 1:2] / (4 * np.pi * t2))])
        A, B, S = weigh(z, x), weigh(-1 / z, y), weigh(z + 1, s)
        print(n, "points\n", A, "\nS", np.abs(A / B - 1).max(), "T", np.abs(A / S - 1).max(),
              flush=True)
        tail = t.tail()
        r = t.integral(tail=tail)
        r2 = t.integral(10, 12, 1.25, tail)
        r["second grid and cut"] = (r2["Delta"] - r["Delta"]).tolist()
        r["S, T"] = [float(np.abs(A / B - 1).max()), float(np.abs(A / S - 1).max())]
        print(n, {k: np.round(v, 6).tolist() if not isinstance(v, list) else v
                  for k, v in r.items()}, "expected b", c["b"], round(time.time() - t0), "s",
              flush=True)
        res[n] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.items()}
        Path(out).write_text(json.dumps(res))


if __name__ == "__main__":
    if sys.argv[1] == "controls":
        controls(sys.argv[2:])
    else:
        main(sys.argv[1], sys.argv[2], sys.argv[3:])
