r"""Model S5c: order-2 up couplings Q u^c H_u s s' at any plane-3 modulus of the light-Higgs locus.

e6_top_s5c.py has the amplitude at the rational point. Its right part is a product of exponentials,
which hides the plane-3 momentum. Here that momentum is put back.
The twist w (Coxeter element of D4) is -1 on plane 3. The plane-3 momenta of the lattice D4 + class
form three cosets beta of L3 = ker(w + 1) (Gram matrix [[4, 2], [2, 4]]). The right correlator is
     sum_beta conj(f_beta) sum_(p in beta) chi(p) e^(i pi tau p^2 / 2) x (inserted momenta),
f_beta = block of planes 1 and 2, which have no moduli. w leaves one unknown, f_1 = -+ f_(-1), and
f_0 = 0: the closed formula at the rational point gives f_1. A plane-3 modulus is a boost of
(n, p) in N + plane 3, signature (8, 2); the blocks and the twist fields do not change. So
     y(M) = integral of f_1 x (known powers) x sum over (n, p) with the boosted p_L, p_R.
The external fields are normalised vertex operators: the Kaehler metric at tree level and zero vevs
is already in y(M).
`Config`  lattice data of one coupling: kind "J" (one plane-3 current allowed at the rational point:
          the top) or "0" (allowed without it, so that y = 0 there: the charm of vacuum V).
`Patch`   the integrand for one ordering of the twist fields. `integral` y / g_st^3 alpha' x 4 pi^2.
`Slope`   d y / d M at the rational point, for the modulus and for its conjugate (must be 0).
`four`    the same for four twisted fields: masses, down and lepton couplings, the source of V.
`main`    the numbers of reports/charm-s5c.md, saved in data/e6_charm_s5c.json (10 minutes).
Checks: the six orderings of the twist fields fit (T, S) with and without moduli; the rational point
gives back the integral of e6_top_s5c.py; the conjugate slopes vanish; finite boosts and slopes
agree; four-field terms do not depend on which boson carries the current.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics python FILE ...
     ORB5.pkl FIELDS.pkl HAM.pkl [--save]        (the caches of e6_top_s5c.py)
"""

import itertools
import json
import sys
from pathlib import Path

import e6_top_s5c as t5
import numpy as np
from scipy.linalg import expm

PI = np.pi
C = t5.CARTAN
CINV = np.linalg.inv(C)


# ------------------------------------------------------------------ plane 3 of D4
def refl(i):
    m = np.eye(4)
    m[:, i] -= C[:, i]
    return m


W = refl(0) @ refl(1) @ refl(2) @ refl(3)                      # row vectors, basis of simple roots
P3 = (np.eye(4) - W + W @ W) / 3                               # projection on the eigenvalue -1
assert np.allclose(np.linalg.matrix_power(W, 3), -np.eye(4))
L3 = np.array([[1, 0, 1, 0], [1, 0, 0, 1.]])                   # basis of ker(w + 1)
A3 = np.linalg.cholesky(L3 @ C @ L3.T)                         # L3 in an orthonormal frame
ROOTS = np.array(t5.ROOTS, float)
t5_call = t5.Patch.__call__


def flat(v):
    """Orthonormal coordinates of the plane-3 part of vectors of D4 (basis of simple roots)."""
    return np.linalg.solve(L3 @ C @ L3.T, (np.atleast_2d(v) @ P3 @ C @ L3.T).T).T @ A3


def weight(x, power=None):
    """Weight (basis of simple roots) of the D4 class of a field: p - a rho / 6."""
    p = np.array([float(z) for z in x.p[2:]]) - (x.a if power is None else power) / 6
    assert np.allclose(p, np.round(p))
    return p @ CINV


def plane3(lam, mu, bound):
    """(p, chi) of the cosets beta = 1 and -1 of P3(D4 + lam) (the second is minus the first)."""
    for v in lam + ROOTS:
        p0 = flat(v)[0]
        k = 2 * p0 @ np.linalg.inv(A3)                          # beta = 0 means 2 p in L3
        if abs(k - np.round(k)).max() > .1:
            break
    n = np.array(list(itertools.product(range(-7, 8), repeat=2)))
    p = p0 + n @ A3
    keep = (p**2).sum(1) <= bound
    chi = n[keep] @ L3 @ C @ mu
    assert np.allclose(chi, np.round(chi))
    return p[keep], (-1.) ** (np.round(chi) % 2)


# ------------------------------------------------------------------ one coupling
class Config(dict):
    """Fields f = [Q, u, H, s, s']; `lat`: e6_top_s5c.Lattice; `frame`: orthonormal basis of N."""

    def __init__(self, lat, frame, f, kind, cut=8.1, pcut=14., last=range(4)):
        self.kind, e = kind, 2
        odd = [0, 1, 3, 4]
        assert f[e].a == 2 and all(f[i].a % 2 for i in odd)
        lam = {i: weight(f[i]) for i in range(5)}
        if kind == "J":
            t = t5.tables(lat, f, last=())
            left, right, coef = t["left"], t["right"], t["coefficient"]
        else:
            left, right, coef, self.at = currents(lat, f)
        pn = lat.lift(f[e].a, f[e].q, f[e].p)
        norm = 2 - left[e, e]
        pn = next(y for y in lat.coset(pn, 2.01) if abs(y @ lat.gram @ y - norm) < 1e-6)
        self.terms = {}
        for a, b, c, d in itertools.permutations(odd):
            if odd.index(d) not in last:
                continue
            g, mu = (lat.lift(f[i].a + f[j].a, [x + y for x, y in zip(f[i].q, f[j].q, strict=True)],
                              [x + y for x, y in zip(f[i].p, f[j].p, strict=True)])
                     for i, j in ((a, b), (b, c)))
            n = lat.coset(g, cut)
            sign = np.round(np.cos(PI * (n - n[0]) @ lat.gram @ mu))
            p, chi = plane3(lam[a] + lam[b], lam[b] + lam[c], pcut)
            eps = -1. if kind == "J" else 1.
            self.terms[a, b, c, d] = (
                n @ lat.gram @ frame.T, sign, np.round(2 * n @ lat.gram @ pn) / 2,
                np.vstack([p, -p]), np.r_[chi, eps * chi])
        super().__init__({"e": e, "p_N^2": round(norm), "coefficient": coef, "left": left,
                          "right": right, "theta": {k: [(0., 0., 1.)] for k in self.terms}})
        self.boost(np.zeros((8, 2)))

    def boost(self, b):
        """Lattice sums at the modulus b (8 x 2, orthonormal frames of N and plane 3)."""
        out = expm(np.block([[np.zeros((8, 8)), b], [b.T, np.zeros((2, 2))]]))
        self.sums = {}
        for perm, (n, s, k, p, chi) in self.terms.items():
            size = len(n), len(p)
            pr = (n @ out[:8, 8:])[:, None] + (p @ out[8:, 8:])[None]         # boosted p_R
            up = (pr**2).sum(2) - (p**2).sum(1)
            j = (pr @ [1, 1j]) / np.sqrt(2)
            w = s[:, None] * chi
            n2, p2 = np.broadcast_to((n**2).sum(1)[:, None], size), np.broadcast_to(
                (p**2).sum(1), size)
            ks, at = np.unique(k, return_inverse=True)
            self.sums[perm] = (ks, np.broadcast_to(at[:, None], size).ravel(), n2.ravel(),
                               p2.ravel(), up.ravel(), (w * j).ravel(), (p, chi))
        return self


def currents(lat, f):
    """Right exponents when only the plane-1 current is an exponential of the rational point."""
    q, r, p = (np.array([[float(z) for z in getattr(x, k)] for x in f]) for k in ("q", "r", "p"))
    metric = np.zeros((6, 6))
    metric[:2, :2], metric[2:, 2:] = np.array([[2, 1], [1, 2]]) / 3, CINV
    out = []
    for i, j in ((3, 4), (4, 3)):
        for root, c in t5.d4()[0].items():
            a = np.r_[0, 0, np.array(root) @ C]
            if abs(a + p.sum(0)).max() < 1e-9 and abs(1 + r[i, 0] + a @ metric @ p[i]) < 1e-9:
                h, k = r.copy(), p.copy()
                h[:2] += .5
                h[i, 0] += 1
                h[j, 2] += 1
                k[i] += a
                assert abs(h.sum(0)).max() < 1e-9 and abs(k.sum(0)).max() < 1e-9
                pic = np.array([-.5, -.5, -1, 0, 0])
                m = k @ metric @ k.T + h @ h.T - np.outer(pic, pic)
                m[0, 1] = m[1, 0] = m[0, 1] - .5
                np.fill_diagonal(m, 0)
                want = np.full(5, -2.)
                want[j] = -1
                assert np.allclose(m.sum(1), want)
                out.append((q @ lat.gi @ q.T / 36, m, float(c), j))
    assert len(out) == 1
    return out[0]


class Patch(t5.Patch):
    """The closed formula of e6_top_s5c.py times the ratio of the lattice sums."""

    def __call__(self, tau, t, point=False):
        cfg = self.t
        out = t5_call(self, tau, t, point)
        ks, at, n2, p2, up, w, (p, chi) = cfg.sums[self.perm]
        tau = complex(tau)
        amp = w * np.exp(1j * PI * (tau * n2 - tau.conjugate() * p2) / 2 - PI * tau.imag * up)
        a = (np.bincount(at, amp.real, len(ks)) + 1j * np.bincount(at, amp.imag, len(ks)))
        t = np.asarray(t)
        s = sum(z * np.exp(2j * PI * k * t) for k, z in zip(ks, a, strict=True))
        th = np.exp(-1j * PI * tau.conjugate() * (p**2).sum(1) / 2) * chi
        if cfg.kind == "J":
            fac = 1 / (th * (p @ [1, 1j]) / np.sqrt(2)).sum()
        else:
            l2, l3, l4 = (complex(z) for z in t5.log_theta(np.array(.1 * tau + .1), tau)[:3])
            x, x1 = 4 * (l2 - l3), 4 * (l4 - l3)
            i = self.perm.index(cfg.at)
            fac = np.exp(np.conj(-2 * l3 - [x, x + x1, x1, 0][i] / 2)) / th.sum()
        if point:
            return out[0] * s * fac, *out[1:]
        return out * s * fac


class Slope(Patch):
    """d(integrand)/dB at B = 0 for a coupling of kind "0": 16 components, m and conj(m), with
    p^J = (p_1 + i p_2)/sqrt 2 and m = (B_1 + i B_2)/sqrt 2, so that d p^J = n.m."""

    def __call__(self, tau, t, point=False):
        cfg = self.t
        out = t5_call(self, tau, t, point)
        n, s, k, p, chi = cfg.terms[self.perm]
        tau, t = complex(tau), np.asarray(t)
        half = len(p) // 2
        p, chi = p[:half], chi[:half]                       # -p gives the same with n -> n
        th = np.exp(-1j * PI * tau.conjugate() * (p**2).sum(1) / 2) * chi
        pj = (p @ [1, 1j]) / np.sqrt(2)
        w = np.array([(th * (1 - 2 * PI * tau.imag * abs(pj) ** 2)).sum(),
                      (th * -2 * PI * tau.imag * pj**2).sum()]) / th.sum()
        ks, at = np.unique(k, return_inverse=True)
        e = s * np.exp(1j * PI * tau * (n**2).sum(1) / 2)
        v = np.zeros((len(ks), 8), complex)
        np.add.at(v, at, e[:, None] * n)
        l2, l3, l4 = (complex(z) for z in t5.log_theta(np.array(.1 * tau + .1), tau)[:3])
        x, x1 = 4 * (l2 - l3), 4 * (l4 - l3)
        fac = np.exp(np.conj(-2 * l3 - [x, x + x1, x1, 0][self.perm.index(cfg.at)] / 2))
        lat = np.tensordot(np.exp(2j * PI * t[..., None] * ks), v, 1)          # (..., 8)
        lat = fac * lat[..., None] * w
        if point:
            return out[0] * (lat @ cfg.probe[1] @ cfg.probe[0]), *out[1:]
        return out[..., None, None] * lat


def integral(cfg, n=(6, 12, 12, 8), last=-1, kind=Patch):
    """I (kind Patch) or its slope, shape (8, 2) (kind Slope); y = g_st^3 alpha' s s' I / 4 pi^2."""
    t5.Patch = kind
    xr, wr = (z / 2 for z in np.polynomial.legendre.leggauss(n[0]))
    xs, ws = np.polynomial.legendre.leggauss(n[1])
    xs, ws = (xs + 1) / 2, ws / 2
    u, wu = t5.nodes(n[2] // 2)
    v, wv = t5.nodes(n[3])
    u, wu = np.r_[u / 2, (1 + u) / 2], np.r_[wu, wu] / 2
    u, v = np.meshgrid(u, v / 2, indexing="ij")
    weight = np.outer(wu, wv / 2)
    total = 0
    for p in t5.patches(cfg, last)[0].values():
        for a, wa in zip(xr, wr, strict=True):
            for s, wb in zip(xs, ws, strict=True):
                tau = a + 1j * (np.sqrt(1 - a * a) - 3 * np.log(1 - s))
                total = total + p.phase * wa * wb * 3 / (1 - s) * np.tensordot(
                    weight, p(tau, u + v * tau), 2)
    return total


# ------------------------------------------------------------------ four twisted fields
def exponents(f, at):
    """Right exponents of four fields with one plane-3 current on the boson `at`:
    (kind, matrix, coefficient); None if the current does not fit there."""
    r, p = (np.array([[float(z) for z in getattr(x, k)] for x in f]) for k in ("r", "p"))
    metric = np.zeros((6, 6))
    metric[:2, :2], metric[2:, 2:] = np.array([[2, 1], [1, 2]]) / 3, CINV
    h, pic, tot = r.copy(), np.array([-.5, -.5, -1, -1]), p.sum(0)
    h[:2] += .5
    h[at, 2] += 1
    pic[at] = 0
    assert abs(h.sum(0)).max() < 1e-9
    cases = [("0", np.zeros(6), 1.)] if abs(tot).max() < 1e-9 else [
        ("J", np.r_[0, 0, np.array(z) @ C], abs(c)) for z, c in t5.d4()[1].items()
        if abs(tot + np.r_[0, 0, np.array(z) @ C]).max() < 1e-9]
    for kind, a, c in cases:
        if kind == "J" and abs(1 + r[at, 2] + a @ metric @ p[at]) > 1e-9:
            continue
        k = p.copy()
        k[at] += a
        m = k @ metric @ k.T + h @ h.T - np.outer(pic, pic)
        m[0, 1] = m[1, 0] = m[0, 1] - .5
        np.fill_diagonal(m, 0)
        return kind, m, c
    return None


def four(lat, frame, f, n=(12, 24), cut=12.1, pcut=16., at=3):
    """W = g_st (g_st sqrt(alpha') / 2 pi) I x product of four fields of theta and theta^3 (f[0],
    f[1] fermions). Returns kind, I, phase mismatch. Kind "J": allowed at the rational point, I is a
    number. Kind "0": one modulus needed, I has shape (8, 2) as in `Slope`."""
    assert all(x.a % 2 for x in f) and not any(sum(c) for c in zip(*(x.q for x in f), strict=True))
    assert sum(x.a for x in f) % 6 == 0
    got = exponents(f, at)
    if got is None:
        return None
    kind, right, coef = got
    q = np.array([x.q for x in f], float)
    left = q @ lat.gi @ q.T / 36
    lam, total = [weight(x) for x in f], 0
    xr, wr = (z / 2 for z in np.polynomial.legendre.leggauss(n[0]))
    xs, ws = np.polynomial.legendre.leggauss(n[1])
    xs, ws = (xs + 1) / 2, ws / 2
    fun, phase = {}, {}
    for perm in itertools.permutations(range(3)):
        a, b, c, d = *perm, 3
        g, mu = (lat.lift(f[i].a + f[j].a, [x + y for x, y in zip(f[i].q, f[j].q, strict=True)],
                          [x + y for x, y in zip(f[i].p, f[j].p, strict=True)])
                 for i, j in ((a, b), (b, c)))
        v = lat.coset(g, cut)
        sign = np.round(np.cos(PI * (v - v[0]) @ lat.gram @ mu))
        v = v @ lat.gram @ frame.T
        pp, chi = plane3(lam[a] + lam[b], lam[b] + lam[c], pcut)
        pj = (pp @ [1, 1j]) / np.sqrt(2)

        def value(tau, v=v, sign=sign, pp=pp, chi=chi, pj=pj, z=(a, b, c, d)):
            a, b, c, d = z
            l2, l3, l4 = (complex(y) for y in t5.log_theta(np.array(.1 * tau + .1), tau)[:3])
            x, x1 = 4 * (l2 - l3), 4 * (l4 - l3)
            extra = -2 * l3 - [x, x + x1, x1, 0][z.index(at)] / 2 if kind == "0" else 0
            out = coef * np.exp(left[a, b] * x + left[b, c] * x1 - x - x1 - 8 * l3
                                + np.conj(right[a, b] * x + right[b, c] * x1 + extra))
            e = sign * np.exp(1j * PI * tau * (v**2).sum(1) / 2)
            if kind == "J":
                return out * e.sum(), x, x1, l3
            th = np.exp(-1j * PI * np.conj(tau) * (pp**2).sum(1) / 2) * chi
            w = np.array([(th * (1 - 2 * PI * tau.imag * abs(pj) ** 2)).sum(),
                          (th * -2 * PI * tau.imag * pj**2).sum()]) / th.sum()
            return out * np.outer(e @ v, w), x, x1, l3
        fun[perm] = value
    probe = np.random.default_rng(1).normal(size=8)
    first, todo, err = (0, 1, 2), [(0, 1, 2)], 0.
    phase[first] = 1.
    while todo:
        z = todo.pop()
        a, b, c = z
        for step, new in (("T", (b, a, c)), ("S", (c, b, a))):
            ratio = []
            for tau in (-.4 + 1.2j, -.3 + 1.05j):
                i1, x, x1, _ = fun[z](tau)
                i2 = fun[new](tau + 1 if step == "T" else -1 / tau)[0]
                size = abs(np.exp(x1)) if step == "T" else 1.
                ratio += list(np.atleast_1d((probe @ i2) / (probe @ i1) if kind == "0" else i2 / i1)
                              / size**4)
            err = max(err, abs(np.array(ratio) - ratio[0]).max(), abs(abs(ratio[0]) - 1))
            y = phase[z] / ratio[0]
            if new in phase:
                err = max(err, abs(phase[new] - y))
            else:
                phase[new] = y
                todo.append(new)
    for z, value in fun.items():
        for a, wa in zip(xr, wr, strict=True):
            for s, wb in zip(xs, ws, strict=True):
                tau = a + 1j * (np.sqrt(1 - a * a) - 3 * np.log(1 - s))
                got, x, x1, l3 = value(tau)
                size = abs(PI * np.exp(x + x1 + 4 * l3)) ** 2
                total = total + phase[z] * wa * wb * 3 / (1 - s) * size * got
    return kind, total, err


# ------------------------------------------------------------------ vacuum V
FOUR = {"source of V": (99, 35, 58, 137), "Hu142 L31": (142, 31, 63, 74),
        "Hu203 L31": (203, 31, 28, 63), "Hu83 L40": (83, 40, 58, 137),
        "D18 d67": (18, 67, 58, 137), "Q124 d81 L33": (124, 81, 33, 74),
        "Q195 d81 L33": (195, 81, 33, 28), "L17 e193 L33": (17, 193, 33, 28),
        "L17 e201 L33": (17, 201, 33, 74)}
TOP, CHARM = (124, 147, 107, 35, 137), (195, 159, 107, 35, 137)


def frame_of(lat, st, point):
    """Orthonormal frame of N, and basis (4 x 8) of the moduli that keep colour, weak and Higgs."""
    e = np.linalg.inv(np.linalg.cholesky(lat.gn)) @ lat.n

    def vec(a, q, p):
        size = 2 - np.array(q) @ lat.gi @ np.array(q) / 36
        v = next(y for y in lat.coset(lat.lift(a, q, p), size + 1e-3)
                 if abs(y @ lat.gram @ y - size) < 1e-6)
        return v @ lat.gram @ e.T
    roots = [*st.roots[point.rule[1]], point.rule[3]]
    zero = [t5.Fr(0)] * 6
    keep = [vec(0, tuple(round(6 * x) for x in np.array(r)), zero) for r in roots]
    h = point.fields[TOP[2]]
    keep.append(vec(h.a, h.q, h.p))
    return e, np.linalg.svd(np.array(keep))[2][4:], vec


def boost(z):
    """Real boost of the holomorphic modulus z (its canonical field is sqrt(2) z / (g_st
    sqrt(alpha')); a state with N momentum n gets the mass 2 |n.z| / sqrt(alpha'))."""
    return np.stack([z.real, -z.imag], 1) * np.sqrt(2)


def kernel(free, *forms):
    return np.linalg.svd(np.array([free @ x for x in forms]))[2][len(forms):].conj() @ free


def r_orders(s5, point, on, vac):
    """Fewest vevs of a term W and of the mass terms of the exotics, with one more neutral field."""
    f, out = point.fields, {}
    pairs = {"octets, triplets of theta^0": (0, 7), "of theta^3": (182, 186), "(3, 2)": (110, 165)}
    for k, (i, j) in pairs.items():
        assert vac.symmetric(f[i], f[j], times=0) and not vac.symmetric()
        out[k] = "invariant; W is not"
    keys, got = {x.key for x in on}, {}
    for x in vac.neutral:
        if x.key not in keys:
            r = s5.Rules([*on, x], 16)
            o = [r.order(), *(r.order(f[i], f[j]) for i, j in pairs.values())]
            assert len(set(o)) == 1                            # the masses go with W, always
            got[str(o[0])] = got.get(str(o[0]), 0) + 1
    out["order of W and of the three masses with one more field: number of fields"] = got
    return out


def main(args):
    import pickle

    import e6_model_s5 as s5
    import e6_susy_shifts as ss
    st = ss.Start(args[0])
    data = pickle.loads(Path(args[1]).read_bytes())["S5c"]
    ham = next(v[1] for k, v in pickle.loads(Path(args[2]).read_bytes()).items() if k[0] == "S5c")
    point = s5.Point(st, "S5c", data, ham)
    f = point.fields
    find = {(x.a, tuple(x.q), x.d): x for x in f}
    on, mod = ([find[a, tuple(q), tuple(d)] for a, q, d in s5.VEVS[k]] for k in ("on", "modulus"))
    lat = t5.Lattice(st)
    lat.gi = np.array(st.gi, float)
    e, free, vec = frame_of(lat, st, point)
    out = {"R symmetry": r_orders(s5, point, on, s5.Vacuum(point, on, mod))}
    print(out, flush=True)

    def pick(ids):
        return [f[i] for i in ids]
    top, charm = (Config(lat, e, pick(i), k, 8.1, 8.) for i, k in ((TOP, "J"), (CHARM, "0")))
    fine = Config(lat, e, pick(TOP), "J", 12.1, 14.)
    out["top, rational point: I, closure of the patches"] = [
        abs(integral(fine, (6, 24, 24, 16))), t5.patches(fine)[1]]
    big = Config(lat, e, pick(CHARM), "0", 12.1, 16.)
    big.probe = (free[0], np.eye(2)[1])
    s = free.T @ (free @ integral(big, (6, 14, 14, 10), kind=Slope))
    c0 = s[:, 1]
    out["charm slope: |conjugate|, |holomorphic|"] = np.linalg.norm(s, axis=0).tolist()
    forms = {}
    for k, ids in FOUR.items():
        got = four(lat, e, pick(ids)) or four(lat, e, pick(ids), at=2)
        if got[0] == "J":
            out[k] = {"I": abs(got[1]), "closure": got[2]}
        else:
            v = free.T @ (free @ got[1])
            forms[k] = v[:, 1]
            out[k] = {"slope: |conjugate|, |holomorphic|": np.linalg.norm(v, axis=0).tolist(),
                      "closure": got[2]}
        print(k, out[k], flush=True)
    ell, i0 = forms["source of V"], 78.2861
    flat_, plane = kernel(free, ell), kernel(free, ell, c0)
    w = max((x - x @ plane.conj().T @ plane for x in flat_), key=np.linalg.norm)
    w = w / np.linalg.norm(w)                        # the only direction with l = 0 and charm != 0
    out["(y_c / y_t) / |zeta|, l = 0"] = abs(c0 @ w) / i0
    rat, have, mass = s5.Point(st, "S5c", data), {(x.a, x.q) for x in f}, {}
    for x in rat.fields:
        if (x.a, x.q) not in have and x.a % 2 == 0:
            n = vec(x.a, x.q, x.p)
            k = (f"theta^{x.a}, colour {x.colour != (0, 0)}, 2 T3 {abs(x.t3)}, 6 Y {abs(x.y)}, "
                 f"mass / |zeta| {2 * abs(n @ w):.2f}, "
                 f"on the plane {np.linalg.norm(plane @ n):.2f}")
            mass[k] = mass.get(k, 0) + 1
    out["states of the rational point that zeta lifts (units 1 / sqrt(alpha'))"] = mass
    rng, rows, q = np.random.default_rng(3), {}, (4, 10, 10, 8)
    base = abs(integral(top, q))
    for tag, basis in (("l = 0", flat_), ("l = 0 and charm = 0", plane)):
        for _ in range(6):
            u = (rng.normal(size=len(basis)) + 1j * rng.normal(size=len(basis))) @ basis
            u /= np.linalg.norm(u)
            for r in (.1, .2, .3):
                b = boost(r * u)
                rows.setdefault(f"{tag}, |z| = {r}", []).append([
                    abs(integral(top.boost(b), q)) / base, abs(integral(charm.boost(b), q)) / base,
                    r * abs(c0 @ u) / i0])
        print(tag, rows, flush=True)
    out["[y_t / y_t(0), y_c / y_t(0), linear formula]"] = rows
    z = plane[0]
    out["(y_b / y_tau) / |z| on the plane, exchange part"] = float(np.sqrt(sum(
        abs(forms[k] @ z) ** 2 for k in ("Q124 d81 L33", "Q195 d81 L33"))) / out["L17 e193 L33"][
            "I"])
    out = json.loads(json.dumps(out, default=float), parse_float=lambda x: float(f"{float(x):.4g}"))
    print(json.dumps(out, indent=1))
    if "--save" in args:
        DATA.write_text(json.dumps(out, indent=1) + "\n")


DATA = Path(__file__).resolve().parents[1] / "data" / "e6_charm_s5c.json"
if __name__ == "__main__":
    main(sys.argv[1:])
