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
"""

import itertools
import math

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
        """[(plane-3 sums (coset 0, coset +-1), coefficient x phase, exponents)] of the ordering z."""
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
