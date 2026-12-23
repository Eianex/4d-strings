r"""Model S5c: order-2 couplings with the theta^4 Higgs, Q d^c H_d s s' and L e^c H_d s s'.

The right part of these amplitudes is not of the form used in e6_charm_s5c for the up couplings.
D4 = plane 1 + plane 3 over three cosets beta of A2 x L3, and the correlator is
     sum_beta f_beta x (plane-3 sum over the coset beta),   f = block of planes 1 and 2.
w sends beta to -beta. With the theta^2 Higgs f is odd (f_0 = 0, f_1 = -f_(-1)) and one closed
formula gives f_1. With the theta^4 Higgs f is even and there are two unknowns, f_0 and f_1. The
plane-3 part of a twist field is its D4 class, so changing the classes of the four twist fields
changes the plane-3 sums and not f. This gives four different products of exponentials for two
unknowns. Their relative phases are constants; they are fitted (`phases`) and must have modulus 1:
that is the check of the whole construction, with the closure of the six orderings.
`Coupling`   one coupling of either type, at any plane-3 modulus.
`integrals`  the five-field and four-field integrals at the three frozen points.
`Vacuum`     Yukawa matrices, light d^c and L, and the ratios to the frozen data.
`pole`       the lightest exchange of a channel: mass, share of the integral, and which pair it is.
`chance`     every plane of the nine large-area limits: area fitted to alpha_3 and charm ratio.
Fields are the indices of e6_model_s5.Point.fields at the light-Higgs locus.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE ...
     ORB5.pkl FIELDS.pkl LOCUS.pkl CACHEDIR [--save] [--chance]  (caches of e6_large_torus_s5c.py;
     15 minutes, and 20 more with --chance)
"""

import itertools
import json
import math
import sys
from pathlib import Path

import e6_charm_s5c as cc
import e6_large_torus_s5c as lt
import e6_top_s5c as t5
import numpy as np

PI = math.pi
C, CI = cc.C, cc.CINV
DUAL = np.array(list(itertools.product(range(-3, 4), repeat=4)), float)          # Dynkin labels
METRIC = np.zeros((6, 6))
METRIC[:2, :2], METRIC[2:, 2:] = np.array([[2, 1], [1, 2]]) / 3, CI


def d4_class(w):
    """Class of a weight (basis of simple roots)."""
    return round(2 * w[2]) % 2, round(2 * w[3]) % 2


def plane3_shift(k):
    """Vector of D4* inside plane 3 (basis of simple roots), of the class k."""
    for n in itertools.product(range(-2, 3), repeat=2):
        w = np.array(n) @ cc.L3 / 2
        if np.allclose(w @ C, np.round(w @ C)) and d4_class(w) == k:
            return w
    raise AssertionError


SHIFT = {k: plane3_shift(k) for k in itertools.product((0, 1), repeat=2)}


def twisted(a):
    """{(class, height mod 6 of the plane-1 part): p} of the lowest states of theta^a (odd a). The
    class 0 has w = -1 on plane 3 relative to the others."""
    p = DUAL + a / 6
    n = np.einsum("ni,ij,nj->n", p, CI, p)
    out = {}
    for x in p[n < n.min() + 1e-9]:
        k = d4_class((x - a / 6) @ CI)
        out[k, round((x @ CI).sum() + (0 if any(k) else 3), 3) % 6] = x
    return out


def cosets(lam, bound=16.):
    """[p in the coset beta = 0], [beta = 1 and -1] of P3(D4 + lam)."""
    n = np.array(list(itertools.product(range(-7, 8), repeat=2))) @ cc.A3
    out, seen = {0: [], 1: []}, []
    for v in lam + np.vstack([np.zeros(4), cc.ROOTS]):
        p = cc.flat(v)[0]
        if any(np.allclose(d := (p - q) @ np.linalg.inv(cc.A3), np.round(d)) for q in seen):
            continue
        seen.append(p)
        k = 2 * p @ np.linalg.inv(cc.A3)
        beta = int(abs(k - np.round(k)).max() > .1)
        x = p + n
        out[beta].append(x[(x**2).sum(1) <= bound])
    assert len(out[0]) == 1 and len(out[1]) == 2
    return out[0][0], np.vstack(out[1])


def character(p, mu):
    """exp(i pi p.mu) for mu in plane 3 (basis of simple roots)."""
    return np.exp(1j * PI * p @ cc.flat(mu)[0])


class Coupling(lt.Five):
    """Fields f = [fermion, fermion, H, s, s']; H in theta^2 or theta^4."""

    def __init__(self, torus, ids, at=None):
        self.t, self.f = torus, [torus.f[i] for i in ids]
        f, lat = self.f, torus.lat
        odd = [0, 1, 3, 4]
        assert f[2].a in (2, 4) and all(f[i].a % 2 for i in odd)
        assert sum(x.a for x in f) % 6 == 0 and not any(map(sum, zip(*(x.q for x in f),
                                                                     strict=True)))
        self.at = at or 3
        q, r, p = (np.array([[float(z) for z in getattr(x, k)] for x in f])
                   for k in ("q", "r", "p"))
        self.kl = [d4_class(cc.weight(x)) for x in f]
        height = [round((p[i, 2:] @ CI).sum() + (0 if any(self.kl[i]) else 3), 3) % 6
                  for i in range(5)]
        height[2] = (p[2, 2:] @ CI).sum()
        table = {a: twisted(a) for a in (1, 3, 5)}
        total = (sum(height) + 1) % 6                          # + 1: the plane-1 current
        self.even = min(total, 6 - total) < 1e-2
        assert self.even or abs(total - 3) < 1e-2, "not allowed"
        assert np.allclose(sum(np.array(k) for k in self.kl) % 2, 0), "not allowed"
        self.closed = []                       # classes with a product of exponentials
        for ks in itertools.product(SHIFT, repeat=4):
            if (np.sum(ks, 0) % 2).any():
                continue
            y = p.copy()
            for i, k in zip(odd, ks, strict=True):
                y[i, 2:] = table[f[i].a][k, height[i] if (k, height[i]) in table[f[i].a] else next(
                    h for c, h in table[f[i].a] if c == k and abs(h - height[i]) < .01)]
            want, hit = -y.sum(0), None
            for root, c in t5.d4()[0].items():
                a = np.r_[0, 0, np.array(root) @ C]
                if abs(a - want).max() < 1e-9:
                    hit = c if abs(1 + r[2, 0] + a @ METRIC @ y[2]) < 1e-9 else None
            if hit is None:
                continue
            h = r.copy()
            h[:2] += .5
            h[2, 0] += 1
            h[self.at, 2] += 1
            y[2] += want
            pic = np.array([-.5, -.5, 0, -1, -1])
            pic[self.at] = 0
            assert abs(h.sum(0)).max() < 1e-9
            m = y @ METRIC @ y.T + h @ h.T - np.outer(pic, pic)
            m[0, 1] = m[1, 0] = m[0, 1] - .5
            np.fill_diagonal(m, 0)
            want = np.full(5, -2.)
            want[self.at] = -1
            assert np.allclose(m.sum(1), want)
            self.closed.append((ks, float(abs(hit)), m))
        left = q @ lat.gi @ q.T / 36
        dict.__init__(self, {"e": 2, "p_N^2": round(2 - left[2, 2]), "left": left,
                             "coefficient": 1., "right": np.zeros((5, 5))})
        self["theta"] = {z: [(0., 0., 1.)] for z in itertools.permutations(odd)}
        pn = lat.lift(f[2].a, f[2].q, f[2].p)
        self.pn = next(y for y in lat.coset(pn, 2.01)
                       if abs(y @ lat.gram @ y - 2 + left[2, 2]) < 1e-6)
        self.solve = {z: self.equations(z) for z in self["theta"]}
        self.at_point(torus.generic)
        t5.Patch = Patch
        found, self.closure = t5.patches(self)
        self.phase = {(*k, 4): v.phase for k, v in found.items()}

    def equations(self, z):
        """[(plane-3 sums (coset 0, coset +-1), coefficient x phase, exponents)] of ordering z."""
        odd = {0: 0, 1: 1, 3: 2, 4: 3}
        out = {}
        for ks, c, m in self.closed:
            k, j = (tuple((np.add(ks[odd[z[i]]], ks[odd[z[i + 1]]]) % 2).tolist()) for i in (0, 1))
            kind = (any(k), any(j), k == j) if self.even else 0
            if kind not in out:
                mu = SHIFT[j]
                out[kind] = [[(p, character(p, mu)) for p in cosets(SHIFT[k])], c, m]
        out = list(out.values())
        assert len(out) == (4 if self.even else 1)
        return self.phases(z, out) if self.even else out

    def phases(self, z, eqs):
        """Relative phases: the four products must be linear in the same (f_0, f_1)."""
        rng, rows = np.random.default_rng(2), []
        patch = Patch(self, z)
        for _ in range(12):
            tau = complex(rng.uniform(-.5, .5), rng.uniform(.9, 1.4))
            t = np.array(rng.uniform(.05, .95) + rng.uniform(.05, .45) * tau)
            v = np.array([coset_sums(d, tau) for d, _, _ in eqs])               # 4 x 2
            e = np.array([patch.product(tau, t, c, m, True)[0] for _, c, m in eqs])
            null = np.linalg.svd(v.T)[2][2:].conj()                             # null @ v = 0
            assert abs(null @ v).max() < 1e-9
            rows.append(null * e / abs(e).max())
        a = np.concatenate(rows)
        w, res = np.linalg.lstsq(a[:, 1:], -a[:, 0], rcond=None)[:2]
        self.fit = max(getattr(self, "fit", 0.), abs(abs(w) - 1).max(), abs(
            a[:, 1:] @ w + a[:, 0]).max())
        return [[d, c * p, m] for (d, c, m), p in zip(eqs, np.r_[1, w / abs(w)],
                                                      strict=True)]

    def at_point(self, point, bound=13.):
        self.sums, lat = {}, self.t.lat
        for z in self["theta"]:
            f = self.f
            g, h = (self.t.pair(f[z[i]], f[z[i + 1]]) for i in (0, 1))
            lam = SHIFT[tuple((np.add(self.kl[z[0]], self.kl[z[1]]) % 2).tolist())]
            mu = SHIFT[tuple((np.add(self.kl[z[1]], self.kl[z[2]]) % 2).tolist())]
            c = np.linalg.lstsq(lat.n.T, g, rcond=None)[0]
            c = c - np.round(c)
            seen, rows = [], []
            for v in lam + np.vstack([np.zeros(4), cc.ROOTS]):
                p = cc.flat(v)[0]
                if any(np.allclose(d := (p - q) @ np.linalg.inv(cc.A3), np.round(d))
                       for q in seen):
                    continue
                seen.append(p)
                k = 2 * p @ np.linalg.inv(cc.A3)
                beta = float(abs(k - np.round(k)).max() > .1)
                if not beta and not self.even:
                    continue
                n, x, y = self.t.short(point, np.r_[c @ self.t.left, p], bound)
                w = np.round(np.cos(PI * n[:, :8] @ lat.n @ lat.gram @ h)) * character(x[:, 8:], mu)
                if not self.even:                                      # f_1 = -f_(-1)
                    w = w * (1 if len(rows) == 0 else -1)
                k = np.round(2 * (c + n[:, :8]) @ lat.n @ lat.gram @ self.pn) / 2
                rows.append((np.full(len(n), beta), k, (x[:, :8] ** 2).sum(1), (x[:, 8:] ** 2).sum(
                    1), (y[:, 8:] ** 2).sum(1), w * (y[:, 8:] @ [1, 1j]) / 2**.5))
            assert len(seen) == 3
            beta, k, n2, p2, pr2, w = (np.concatenate(v) for v in zip(*rows, strict=True))
            ks, at = np.unique(k, return_inverse=True)
            self.sums[z] = beta.astype(int), ks, at, n2, p2, pr2 - p2, w


def coset_sums(d, tau):
    return [(np.exp(-1j * PI * np.conj(tau) * (p**2).sum(1) / 2) * chi).sum() for p, chi in d]


class Patch(t5.Patch):
    def product(self, tau, t, c, m, point):
        self.t["right"], self.t["coefficient"] = m, c
        return BASE(self, complex(tau), t, point)

    def __call__(self, tau, t, point=False):
        cfg, eq = self.t, self.t.solve[self.perm]
        tau = complex(tau)
        if cfg.even:
            v = np.linalg.pinv(np.array([coset_sums(d, tau) for d, _, _ in eq]))  # f = v @ E
        else:
            p, chi = eq[0][0][1]                                       # half of it: beta = 1
            half = len(p) // 2
            v = np.array([[0], [1 / (np.exp(-1j * PI * tau.conjugate() * (p[:half] ** 2).sum(1) / 2)
                                     * chi[:half]).sum() / 2]])
        e = [self.product(tau, t, c, m, point) for _, c, m in eq]
        rest = e[0][1:] if point else ()
        e = np.array([x[0] if point else x for x in e])
        f = np.tensordot(v, e, 1)                                      # (2, shape of t)
        beta, ks, at, n2, p2, up, w = cfg.sums[self.perm]
        amp = w * np.exp(1j * PI * (tau * n2 - tau.conjugate() * p2) / 2 - PI * tau.imag * up)
        t, s = np.asarray(t), 0
        for b in (0, 1):
            here = amp * (beta == b)
            a = np.bincount(at, here.real, len(ks)) + 1j * np.bincount(at, here.imag, len(ks))
            s = s + f[b] * sum(y * np.exp(2j * PI * k * t) for k, y in zip(ks, a, strict=True))
        l2, l3, l4 = (complex(z) for z in t5.log_theta(np.array(.1 * tau + .1), tau)[:3])
        x, x1 = 4 * (l2 - l3), 4 * (l4 - l3)
        s = s * np.exp(np.conj(-2 * l3 - [x, x + x1, x1, 0][self.perm.index(cfg.at)] / 2))
        return (s, *rest) if point else s


BASE = t5.Patch.__call__


Coupling.patch = Patch


# ------------------------------------------------------------------ the vacua
DATA = Path(__file__).resolve().parents[1] / "data"
AREAS = (22.6, 25., 29.5)
HD, HU, Q, U = 204, 107, (122, 124, 195), (147, 158, 159)
D, L = (50, 53, 56, 67, 70, 73, 172), (29, 31, 33, 40, 42, 44, 118)
E, LOW = (193, 200, 201), (30, 32, 34, 41, 43, 45, 119)              # LOW: the other doublet state
DBAR, HBAR = (18, 19, 60, 173), (47, 83, 85, 167)                    # partners of D and L
V = (28, 35, 58, 59, 63, 74, 94, 137)
# number in `singlets` of e6_s5_vacua.py: index here
V21 = {2: 14, 3: 15, 4: 28, 5: 35, 6: 36, 10: 57, 11: 58, 15: 74, 16: 75, 18: 77, 19: 78, 20: 86,
       28: 100, 29: 101, 34: 108, 35: 109, 36: 116, 40: 137, 43: 176, 45: 178, 46: 181}
MIRROR = {3: 4, 10: 15, 11: 16, 18: 28, 19: 29, 34: 35}
OTHER = (16, 24, 26)                                                 # other choices of H_d in V18


def neutral(f, ids, vevs, k):
    """Sets of k vevs that complete the fields to a neutral product with a = b = 0."""
    for c in itertools.combinations_with_replacement(sorted(vevs), k):
        z = [f[i] for i in (*ids, *c)]
        if not (any(map(sum, zip(*(x.q for x in z), strict=True))) or sum(x.a for x in z) % 6
                or sum(x.b for x in z) % 2):
            yield c


def integrals(torus, points):
    """{ids: [|I| at each point]} of the five-field terms (up, down, lepton) and of the four-field
    ones (masses of D and L; order-1 couplings with the other H_d); and the worst checks."""
    f, five, four, bad = torus.f, {}, {}, {"phases": 0., "closure": 0., "closure, four": 0.}
    on = V21.values()
    for a, b, h in [*itertools.product(Q, U, [HU]), *itertools.product(Q, D, [HD]),
                    *itertools.product(LOW, E, [HD])]:
        for c in neutral(f, (a, b, h), on, 2):
            try:
                x = Coupling(torus, (a, b, h, *c))
            except AssertionError:                             # the other rules forbid it
                continue
            bad["phases"] = max(bad["phases"], getattr(x, "fit", 0.))
            bad["closure"] = max(bad["closure"], x.closure)
            five[a, b, h, *c] = [abs(x.value(m)[0]) for m in points]
            print((a, b, h, *c), five[a, b, h, *c], flush=True)
    todo = [(a, b, *c) for x, y in ((DBAR, D), (HBAR, L)) for a in x for b in y
            for c in neutral(f, (a, b), on, 2)]
    todo += [(a, b, h, *c) for h in OTHER for x, y in ((Q, D), (LOW, E)) for a in x for b in y
             for c in neutral(f, (a, b, h), on, 1)]
    for ids in todo:
        if cc.exponents([f[i] for i in ids], 3) or cc.exponents([f[i] for i in ids], 2):
            x = lt.Four(torus, ids)
            bad["closure, four"] = max(bad["closure, four"], x.closure)
            four[ids] = [abs(x.value(m)) for m in points]
    return five, four, bad


def complement(m, tol=1e-6):
    s, h = np.linalg.svd(m)[1:]
    return h[int((s > tol * s[0]).sum()):]


def singular(m):
    return np.linalg.svd(m)[1]


class Vacuum:
    def __init__(self, f, trace, five, four, i, g, data):
        self.f, self.five, self.four, self.i, self.g, self.data = f, five, four, i, g, data
        self.q, self.trace = np.array([x.q for x in f], float), np.array(trace, float)

    def draws(self, mirror, n=2000, seed=5):
        """D-flat vevs nearest to log-uniform |v|^2 in (.05^2, 1) (units 1/alpha')."""
        from scipy.optimize import nnls
        rng, out = np.random.default_rng(seed), []
        keys = [k for k in V21 if not mirror or k not in (2, 36, 46, *MIRROR.values())]
        a = np.array([self.q[V21[k]] + (self.q[V21[MIRROR[k]]] if mirror and k in MIRROR else 0)
                      for k in keys])
        for _ in range(n):
            x = 48 * PI**2 * np.exp(rng.uniform(2 * np.log(.05), 0, len(keys)))
            x = nnls(np.vstack([np.eye(len(keys)), 1e4 * a.T]), np.r_[x, -1e4 * self.trace])[0]
            assert abs(x @ a + self.trace).max() < 1e-4
            out.append(spread(dict(zip(keys, np.sqrt(x / 48) / PI, strict=True)), mirror))
        return out

    def yukawa(self, s):
        """|I s s'| matrices: up (Q, u), down (Q, d), lepton (L, e)."""
        out = [np.zeros((3, 3)), np.zeros((3, 7)), np.zeros((7, 3))]
        for (a, b, h, x, y), v in self.five.items():
            v = v[self.i] * s.get(x, 0) * s.get(y, 0)
            if h == HU:
                out[0][Q.index(a), U.index(b)] = v
            elif a in Q:
                out[1][Q.index(a), D.index(b)] = v
            else:
                out[2][LOW.index(a), E.index(b)] = v
        return out

    def order_one(self, s, h):
        """Couplings with the doublet h of theta as H_d (these are y itself)."""
        d, le = np.zeros((3, 7)), np.zeros((7, 3))
        for (a, b, c, x), v in self.four.items():
            if c == h:
                y = self.g**2 * v[self.i] * s.get(x, 0) / 2 / PI
                if a in Q:
                    d[Q.index(a), D.index(b)] = y
                else:
                    le[LOW.index(a), E.index(b)] = y
        return d, le

    def light(self, s, rng, orders=None):
        """Bases (rows) of the light d^c and L. orders: {(a, b): (order, monomial)} (V21). Without
        it, V18: 50 + 67 heavy at order 2 and one mixture of 53 + 70, 56 + 73 at order 4."""
        out = []
        for rows, cols in ((DBAR, D), (HBAR, L)):
            m = np.zeros((4, 7), complex)
            if orders is None:
                w = [s[x] * rng.uniform(.6, 1.4) * np.exp(2j * PI * rng.random())
                     for x in (178, 176)]
                m[0], m[1] = (1, 0, 0, 1, 0, 0, 0), (0, *w, 0, *w, 0)
                m[1] /= np.linalg.norm(m[1])
                out.append(complement(m))
                continue
            for (i, a), (j, b) in itertools.product(enumerate(rows), enumerate(cols)):
                n, mon = orders[a, b]
                if n == 2:
                    m[i, j] = self.g**2 / 2 / PI * sum(v[self.i] * s[k[2]] * s[k[3]] for k, v in
                                                       self.four.items() if k[:2] == (a, b))
                elif n and n < 9:
                    m[i, j] = rng.uniform(.6, 1.4) * np.prod([(1.33 * self.g * s[x]) ** e
                                                             for x, e in mon])
                m[i, j] *= np.exp(2j * PI * rng.random())
            out.append(np.linalg.svd(m)[2][4:])
        return out

    def ratios(self, sample, orders=None, seed=7):
        """5, 50, 95 % of the ratios at M_s, median over data and share within a factor 3."""
        rng, rows = np.random.default_rng(seed), []
        for s in sample:
            up, d, le = self.yukawa(s)
            u, a, b = np.linalg.svd(up), singular(d), singular(le)
            if u[1][0] < 1e-9:
                continue
            pd, pl = self.light(s, rng, orders)
            x, y = np.linalg.svd(d @ pd.conj().T), singular(pl.conj() @ le)
            rows.append([x[1][0] / u[1][0], y[0] / u[1][0], x[1][1] / x[1][0], y[1] / y[0],
                         a[0] / u[1][0], b[0] / u[1][0], a[1] / a[0], b[1] / b[0],
                         x[1][0] / y[0], u[1][1] / u[1][0],
                         math.sqrt(max(0., 1 - abs(u[0][:, 0] @ x[0][:, 0]) ** 2))])
        names = ["b/t", "tau/t", "s/b", "mu/tau"]
        ref = [self.data[k] for k in names]
        ref = [*ref, *ref, self.data["b/tau"], self.data["c/t"], .0437]
        names = [*names, *(f"{k}, before removing the heavy d^c and L" for k in names), "b/tau",
                 "second up/top", "sine of the angle between top and bottom in Q"]
        out = {}
        for k, x, r in zip(names, np.array(rows).T, ref, strict=True):
            x = np.where(x < 1e-8, 0, x)
            out[k] = {"5, 50, 95 %": np.quantile(x, (.05, .5, .95)).tolist(), "data": r,
                      "median / data": float(np.median(x)) / r,
                      "share within 3": float(np.mean((x > r / 3) & (x < 3 * r)))}
        return out


def spread(v, mirror):
    out = {V21[k]: float(x) for k, x in v.items()}
    return out | ({V21[MIRROR[k]]: float(x) for k, x in v.items() if k in MIRROR} if mirror else {})


def orders(point, on, rows, cols):
    """{(a, b): (fewest vevs, monomial)} from the selection rules."""
    import e6_model_s5 as s5
    f = point.fields
    at, r, out = {id(x): i for i, x in enumerate(f)}, s5.Rules([f[i] for i in on], 12), {}
    for a, b in itertools.product(rows, cols):
        n = r.order(f[a], f[b])
        out[a, b] = n, r.last and [(at[id(x)], k) for x, k in r.last]
    return out


# ------------------------------------------------------------------ control and chance
def pole(torus, ids, z, point, y=30.):
    """Lightest exchange in the ordering z of a five-field term: mass x sqrt(alpha'), share of |I|
    (both orders of the first pair), and 0 (1) if the state couples to the first (second) pair
    alone, that is, if the Higgs is on the other side."""
    x = Coupling(torus, ids)
    total = abs(x.value(point)[0])
    x.at_point(point)
    patch = Patch(x, z)
    xr, wr = (q / 2 for q in np.polynomial.legendre.leggauss(6))
    u, wu = t5.nodes(12)
    v, wv = t5.nodes(16)
    u, v2 = np.meshgrid(u, v / 2, indexing="ij")
    prof = []
    for h in (y, y + 1):
        s = 0
        for a, w in zip(xr, wr, strict=True):
            tau = a + 1j * (math.sqrt(1 - a * a) + h)
            s = s + w * (patch(tau, u + v2 * tau) * wu[:, None]).sum(0) * wv / 2
        prof.append(s)
    a, b = (abs(p.sum()) for p in prof)
    if b < 1e-9:
        return None
    lam = math.log(a / b)
    return {"mass": math.sqrt(2 * lam / PI), "share": 2 * a * math.exp(lam * y) / lam / total,
            "side": float((abs(prof[0]) * v).sum() / abs(prof[0]).sum())}


def chance(torus, lo=1.5, hi=60.):
    """Rows of every kind of plane of the nine classes. Same fit and same ratio as R6137-R6139."""
    from scipy.optimize import brentq
    up = [Coupling(torus, (*i, HU, 35, 137)) for i in ((124, 147), (195, 159))]
    source, groups, rows = lt.Four(torus, cc.FOUR["source of V"]), {}, []

    def alpha(z, x):
        r = lt.th.compare(*torus.thresholds(torus.cusp(z, math.exp(x)))[0], lt.th.CASES[1:])
        r = r[lt.th.CASES[1]]
        return r["alpha_3(M_Z)"] if r else math.nan
    for b, c, z in torus.planes:
        groups.setdefault((round(b[1], 2) + 0., round(b[2], 2) + 0.), []).append((c, z))
    for key, planes in groups.items():
        same = {}                                              # planes with one alpha_3(A)
        for c, z in planes:
            light = tuple(sorted(k for k, y in torus.light(torus.cusp(z, 5.)).items() if y < 1e-6))
            same.setdefault((round(float(c), 2), light), []).append(z)
        for (c, light), zs in same.items():
            x = np.linspace(math.log(lo), math.log(hi), 8)
            y = [alpha(zs[0], t) for t in x]
            fits = [math.exp(brentq(lambda t, z=zs[0]: alpha(z, t) - .118, *x[i:i + 2], xtol=.03))
                    for i in range(7) if 0 < y[i] < 1 and 0 < y[i + 1] < 1 and
                    (y[i] - .118) * (y[i + 1] - .118) < 0]
            kinds = {}
            for z in zs if fits else ():
                m = torus.cusp(z, fits[0])
                v = [abs(source.value(m)), *(abs(u.value(m, (2, 8, 8, 6))[0]) for u in up)]
                kinds.setdefault(tuple(float(round(a, 1)) for a in v), []).append(z)
            rows.append({"class": key, "covolume": c, "planes": len(zs), "massless extras": light,
                         "alpha_3 at A = 1.5 ... 60": y, "A": fits, "kinds": [
                {"planes": len(v), "|I| Q124 u147, Q195 u159, ratio": [
                    [*w, min(w) / max(w)] for w in ([abs(u.value(torus.cusp(v[0], a))[0]) for u in
                                                     up] for a in fits)]}
                for v in kinds.values()]})
            print(rows[-1], flush=True)
    return rows


def main(args):
    import pickle

    import e6_model_s5 as s5
    import e6_susy_shifts as ss
    path = DATA / "e6_down_leptons_s5c.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    t = lt.Torus(args)
    rng = np.random.default_rng(5)
    g = (rng.normal(size=4) + 1j * rng.normal(size=4)) @ t.free
    t.generic = lt.boost(cc.boost(.15 * g / np.linalg.norm(g)))

    def note(key, x):
        out[key] = json.loads(json.dumps(x, default=float), parse_float=lambda y: float(
            f"{float(y):.4g}"))
        print(key, json.dumps(out[key]), flush=True)
        if "--save" in args:
            path.write_text(json.dumps(out, indent=1) + "\n")
    if "--chance" in args:
        note("chance: planes of the nine limits", chance(t))
        return
    z = next(z for b, _, z in t.planes if np.allclose(b[1:3], lt.CLASSES["(-0.4x, -x)"]))
    source = lt.Four(t, cc.FOUR["source of V"])
    points = [lt.on_shell(t, source, z, a)[0] for a in AREAS]
    five, four, bad = integrals(t, points)
    note("largest error: phases of the four products, closure of the orderings", bad)
    note("|I|, five fields, A = 22.6, 25, 29.5", {" ".join(map(str, k)): v
                                                  for k, v in five.items()})
    note("|I|, four fields, A = 22.6, 25, 29.5", {" ".join(map(str, k)): v
                                                  for k, v in four.items()})
    k = 124, 53, HD, 74, 178
    note("check: picture change on the other field, finer grid, " + str(k), [
        abs(Coupling(t, k).value(points[1])[0]), abs(Coupling(t, k, 4).value(points[1])[0]),
        abs(Coupling(t, k).value(points[1], (4, 32, 28, 20))[0])])
    with open(args[1], "rb") as a, open(args[2], "rb") as b:
        fields, ham = pickle.load(a)["S5c"], pickle.load(b)
    ham = next(v[1] for k, v in ham.items() if k[0] == "S5c")
    point = s5.Point(ss.Start(args[0]), "S5c", fields, ham)
    on = list(V21.values())
    order = orders(point, on, DBAR, D) | orders(point, on, HBAR, L)
    rules = s5.Rules([point.fields[i] for i in V], 12)
    low = [min((n for x in a for y in b if (n := rules.order(*(point.fields[i] for i in (
        x, y, HD)))) is not None), default=None) for a, b in ((Q, (*D, 81, 89, 92)), (LOW, E))]
    note("V: lowest order of Q d H_d and L e H_d with the theta^4 Higgs", low)
    frozen = json.loads((DATA / "e6_down_frozen.json").read_text())
    stored = json.loads((DATA / "e6_v21.json").read_text())["V18"]["solutions"]
    stored = [spread({int(k): v for k, v in s["vevs"].items()}, True) for s in stored]
    for i, a in enumerate(AREAS):
        d = frozen[f"A = {a:g}" if a != 25 else "A = 25.0"]
        v = Vacuum(t.f, point.T, five, four, i, d["g_st"], d)
        note(f"V21, A = {a}", v.ratios(v.draws(False), order))
        note(f"V18, six stored solutions, A = {a}", v.ratios([s for s in stored
                                                               for _ in range(300)]))
        note(f"V18, D-flat draws, A = {a}", v.ratios(v.draws(True)))
        if a != 25:
            continue
        rng, rows = np.random.default_rng(8), {}
        for s in (s for s in stored for _ in range(300)):
            pd, pl = v.light(s, rng)
            up, down, lep = v.yukawa(s)
            fit = d["y(M_s)"]["t"] / singular(up)[0]
            for h in (*OTHER, HD):
                x, y = v.order_one(s, h) if h != HD else (down * fit, lep * fit)
                rows.setdefault(h, []).append([singular(x @ pd.conj().T)[0],
                                               singular(pl.conj() @ y)[0]])
        note("V18, A = 25, H_d a single doublet: y_b, y_tau, 5, 50, 95 %", {
            str(h): np.quantile(x, (.05, .5, .95), axis=0).T.tolist() for h, x in rows.items()})
    f = {}
    for ids, z in (((195, 159, HU, 35, 137), (0, 3, 1, 4)), ((122, 159, HU, 86, 137), (0, 3, 1, 4)),
                   ((124, 147, HU, 35, 137), (0, 3, 1, 4)), ((195, 53, HD, 28, 178), (0, 1, 3, 4)),
                   ((34, 200, HD, 75, 176), (0, 3, 1, 4))):
        f[f"{ids}, pairs {[ids[j] for j in z]}"] = [pole(t, ids, z, m) for m in points]
    note("lightest exchange: mass, share, side", f)


if __name__ == "__main__":
    main(sys.argv[1:])
