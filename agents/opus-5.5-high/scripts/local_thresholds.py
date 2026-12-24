"""One-loop gauge thresholds of S5c, own code (check of R6134).
Conventions of hep-th/9205070 and its errata 9205068:

  Delta_a = int_F d^2tau/tau_2 (B_a - b_a),   B_a = 2 str Q_a^2 (1/12 - chi^2) over the whole tower,
  Q_a^2 -> (P.t)^2 - t^2/(4 pi tau_2), t^2 = k_a/2.  With N = 1 only -2 str r0^2 Q_a^2 survives.

Model: even unimodular Gamma(22,6), left D4 + E8(2) + A2 (kept) + N = E8(2) (reversed), right
D4 + A2, joined by 3072 classes; divided by g = reflection of N x shift h (order 6) and by the
order-2 shift delta. Every sector is a finite sum of products of one-dimensional theta functions.
Input: data/s5c_check_definition.json (basis of Gamma, exchange, h, delta) and, for the directions
of the forces, the roots in data/e6_v21_fields.json. No threshold code of the repository is used.

Run: python local_thresholds.py [--save]
"""

import json
import sys
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp

DATA = Path(__file__).resolve().parents[1] / "data"
V = np.array([0, 1, 2, -3]) / 6
DELTA = (2, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1)                  # S5c, in halves of ibasis
V21 = (2, 3, 4, 5, 6, 10, 11, 15, 16, 18, 19, 20, 28, 29, 34, 35, 36, 40, 43, 45, 46)
PI2 = 2j * np.pi


def e(x):
    return np.exp(PI2 * x)


def rat(x):
    return np.array([[float(sp.Rational(t)) for t in r] for r in x])


# ---------- jets: (sum 1, sum Q, sum Q^2) as arrays (3, number of points)
def times(a, b):
    return np.array([a[0] * b[0], a[1] * b[0] + a[0] * b[1],
                     a[2] * b[0] + 2 * a[1] * b[1] + a[0] * b[2]])


def eta(tau):
    q, out = e(tau), e(tau / 24)
    for n in range(1, 60):
        out = out * (1 - q**n)
    return out


def line(a, b, w, tau, half, beta):
    """sum over n in Z + half + a of q^(n^2/2) e(n b + beta (n - half - a)) (1, n w, (n w)^2)."""
    c = a + half
    m = np.arange(-9, 10) - round(c)
    n = m + c
    x = np.exp(1j * np.pi * tau[:, None] * n**2) * e(n * b + beta * m)
    return np.array([x.sum(1), x @ (n * w), x @ (n * w) ** 2])


def e8(ys, shift, b, w, tau):
    """For each row y of ys: sum over E8 + y + shift of q^(p^2/2) e(p b), with jets in p.w."""
    seen, out = {}, np.zeros((len(ys), 3, len(tau)), complex)
    for j, y in enumerate(ys):
        for half, beta in product((0, .5), repeat=2):
            x = None
            for i in range(8):
                key = i, round(4 * y[i]), half, beta
                if key not in seen:
                    seen[key] = line(y[i] + shift[i], b[i], w[i], tau, half, beta)
                x = seen[key] if x is None else times(x, seen[key])
            out[j] += x / 2
    return out


def reversed_bosons(k, m, kind, tau):
    """The 8 bosons of N = E8(2), reversed by the exchange, over eta^8. kind: class of the momentum
    in N*/N (0; 1: norm 1; 2: norm 2). For k, m odd the state has g = e(L0 - L0bar)."""
    if k % 2 == 0 and m % 2 == 0:
        y = np.zeros((1, 8))
        if kind:
            y[0, :2 * kind] = .5                                       # half a vector of norm 2, 4
        z = np.zeros(8)
        return e8(y, z, z, z, 2 * tau)[0, 0] / eta(tau) ** 8
    if k % 2 == 0:
        return (eta(tau) / eta(2 * tau)) ** 8 * (kind == 0)
    if m % 2 == 0:
        return (eta(tau) / eta(tau / 2)) ** 8
    return -(-1.) ** kind * (eta(tau / 2) * eta(2 * tau) / eta(tau) ** 2) ** 8


def right_fermions(k, m, tau, v=V):
    """e(-k m v^2/2) sum over r in (V - S) + k v of q^(r^2/2) e(m r.v) r0^2; eta^-4 left out."""
    out = 0
    for half, beta in product((0, .5), repeat=2):
        x = np.ones_like(tau)
        for i in range(4):
            x = x * line(k * v[i], m * v[i], 1, tau, half, beta)[2 if i == 0 else 0]
        out = out + x / 2 * (1 if half == 0 and beta == 0 else -1)
    return out * e(-k * m * v @ v / 2)


BOX = {n: np.array(list(product(range(-6, 7), repeat=n)), float) for n in (2, 4)}


def coset(basis, s, top=14.):
    """Vectors of the lattice of rows `basis` shifted by s, with norm up to top."""
    c = s @ np.linalg.pinv(basis)
    n = BOX[len(basis)] - np.round(c)
    x = n @ basis + s
    return x[(x**2).sum(1) < top]


def standard_e8(gram):
    """Vectors of the standard E8 with this Gram matrix (backtracking)."""
    r = [np.array(x) for x in product((-1, 0, 1), repeat=8) if sum(map(abs, x)) == 2]
    r += [np.array(x) / 2 for x in product((-1, 1), repeat=8) if x.count(-1) % 2 == 0]
    r = np.array(r, float)
    assert len(r) == 240

    def go(done):
        i = len(done)
        if i == 8:
            return done
        ok = np.ones(240, bool)
        for j, x in enumerate(done):
            ok &= abs(r @ x - gram[i, j]) < 1e-9
        for x in r[ok]:
            z = go([*done, x])
            if z:
                return z
        return None
    return np.array(go([]))


class Frame:
    """Gamma from the classes of D4 + E8(2) + A2 (left, kept), N = E8(2) (left, reversed) and
    D4 + A2 (right). Every statement is asserted from the input."""

    def __init__(self):
        d = json.loads((DATA / "s5c_check_definition.json").read_text())
        co, form, sig = rat(d["coords"]), rat(d["form"]), rat(d["new"])
        ib, h = rat(d["ibasis"]), rat(d["h"])[0]
        lf, rf = np.linalg.cholesky(form[:24, :24]), np.linalg.cholesky(-form[24:, 24:])

        def eu(x):
            x = np.atleast_2d(x) @ co
            return np.c_[x[:, :24] @ lf, x[:, 24:] @ rf]
        g, u, hh, hs = eu(np.eye(28)), eu(ib), eu(h)[0], eu(np.array(DELTA) @ ib / 2)[0]
        sign = np.r_[np.ones(24), -np.ones(6)]
        gg = (g * sign) @ g.T
        assert np.allclose(gg, np.round(gg)) and np.allclose(
            np.round(np.diag(gg)) % 2, 0) and np.isclose(abs(np.linalg.det(gg)), 1)
        assert np.allclose(sig @ sig, np.eye(28)) and np.allclose(sig @ gg @ sig.T, gg)
        assert np.allclose(ib @ sig, ib) and np.allclose(h @ sig, h)
        assert np.allclose(u[:, 24:], 0)
        self.u = u[:, :24]
        gram = self.u @ self.u.T
        self.b4, self.b8, self.b2 = self.u[:4], self.u[4:12], self.u[12:]
        for x, y in ((self.b4, self.b8), (self.b4, self.b2), (self.b8, self.b2)):
            assert np.allclose(x @ y.T, 0)
        self.s8 = standard_e8(gram[4:12, 4:12] / 2)
        self.r2, self.r4 = rat(d["simple"][0]) @ rf[:2, :2], rat(d["simple"][1]) @ rf[2:, 2:]
        # classes of the projection of Gamma on the kept directions, by generating the group
        gens = []
        for v in g:
            c = [v[:24] @ np.linalg.pinv(b) for b in (self.b4, self.b8, self.b2)]
            c += [v[26:] @ np.linalg.pinv(self.r4), v[24:26] @ np.linalg.pinv(self.r2)]
            for x in c:
                assert np.allclose(6 * x, np.round(6 * x), atol=1e-6)
            gens.append(np.round(6 * np.concatenate(c)).astype(int) % 6)
        group = {(0,) * 20}
        for x in gens:
            while tuple(x) not in group:
                group |= {tuple((np.array(y) + n * x) % 6) for y in group for n in range(1, 6)}
        assert len(group) == 3 * 1024
        two = [np.array(x) / 6 for x in group if not (np.array(x) % 3).any()]   # 2-part
        three = [np.array(x) / 6 for x in group if not (np.array(x) % 2).any()]
        assert len(two) == 1024 and len(three) == 3 and all(
            not x[:12].any() and not x[14:18].any() for x in three)
        self.glue3 = [(x[12:14] @ self.b2, x[18:] @ self.r2) for x in three]
        # classes with zero N part: those of Gamma itself, i.e. orthogonal to the whole projection
        bas = np.zeros((20, 30))
        bas[:4, :24], bas[4:12, :24], bas[12:14, :24] = self.b4, self.b8, self.b2
        bas[14:18, 26:], bas[18:, 24:26] = self.r4, self.r2
        p = np.array(two) @ bas
        m = (p * sign) @ p.T
        own = np.all(abs(m - np.round(m)) < 1e-6, axis=1)
        norm = np.diag(m)
        assert own.sum() == 4 and np.allclose(norm, np.round(norm)) and np.allclose(
            np.round(norm[own]) % 2, 0)
        kind = np.where(own, 0, np.where(np.round(norm).astype(int) % 2 == 1, 1, 2))
        assert (kind == 1).sum() == 4 * 120 and (kind == 2).sum() == 4 * 135    # those of E8(2)
        self.y, look = [], {}
        self.classes = []
        for x, k in zip(two, kind, strict=True):
            key = tuple(np.round(2 * x[4:12]).astype(int))
            if key not in look:
                look[key] = len(self.y)
                self.y.append(small(x[4:12] @ self.s8, self.s8))
            cl, cr = tuple(x[:4]), tuple(x[14:18])
            self.classes.append((cl, cr, look[key], int(k)))
        self.y = np.array(self.y)
        assert len(self.y) == 256
        self.h, self.d, self.sign = hh, hs, sign
        self.hd, self.h2, self.d2 = (hh * sign) @ hs, (hh * sign) @ hh, hs @ hs
        pi = np.linalg.qr(self.u.T)[0]
        for x in (hh[:24], hs[:24]):
            assert np.allclose(x @ pi @ pi.T, x)

    def x8(self, p):
        """x such that the E8(2) part of a left vector p is (x, x) with x in the standard E8."""
        return p @ np.linalg.pinv(self.b8) @ self.s8


def small(y, basis):
    """Same class modulo E8 with small coordinates."""
    y = y - np.round(y @ np.linalg.inv(basis)) @ basis
    while True:
        best = min((y + s * r for r in basis for s in (1, -1)), key=lambda z: z @ z)
        if best @ best > y @ y - 1e-9:
            return y
        y = best


class Blocks:
    """B(tau_L, tau_R): two independent moduli, so that a tau_1 average has no large terms."""

    def __init__(self, fr, t, twist=(6, 2)):
        self.f, self.t, self.n = fr, np.array(t, float), twist
        self.w8, self.t2 = fr.x8(self.t), self.t @ self.t

    def cosets(self, left, reps, sa, sb, tau):
        """{class: jets}; left: basis in the 24 directions; right: conjugate, no charges."""
        f, out = self.f, {}
        for c in reps:
            if left is None:
                p = coset(f.r4, np.array(c) @ f.r4 + sa[26:])
                x = np.exp(1j * np.pi * np.outer(tau, (p**2).sum(1))) * e(p @ sb[26:])
                out[c] = x.sum(1).conj()
            else:
                q = left
                p = coset(f.b4 @ q, np.array(c) @ f.b4 @ q + sa[:24] @ q)
                x = np.exp(1j * np.pi * np.outer(tau, (p**2).sum(1))) * e(p @ (sb[:24] @ q))
                w = p @ (self.t @ q)
                out[c] = np.array([x.sum(1), x @ w, x @ w**2])
        return out

    def term(self, k, m, a, b, tl, tr):
        """str (-2 r0^2) (1, Q, Q^2) of one sector, bosons included."""
        f = self.f
        sa, sb = k * f.h + a * f.d, m * f.h + b * f.d
        cl = f.classes if k % 2 or m % 2 == 0 else [x for x in f.classes if x[3] == 0]
        used = sorted({x[2] for x in cl})
        t8 = dict(zip(used, e8(f.y[used], f.x8(sa[:24]), 2 * f.x8(sb[:24]), 2 * self.w8, 2 * tl),
                      strict=True))
        q = np.linalg.qr(f.b4.T)[0]
        lft = self.cosets(q, sorted({x[0] for x in cl}), sa, sb, tl)
        rgt = self.cosets(None, sorted({x[1] for x in cl}), sa, sb, tr)
        part = {}
        for c, r, y, kind in cl:
            part[c, r, kind] = part.get((c, r, kind), 0) + t8[y]
        tot, nb = 0, [reversed_bosons(k, m, i, tl) for i in range(3)]
        for (c, r, kind), x in part.items():
            tot = tot + times(lft[c], x) * rgt[r] * nb[kind]
        q, tot3 = np.linalg.qr(f.b2.T)[0], 0
        for x, y in f.glue3:
            p = coset(f.b2 @ q, (x + sa[:24]) @ q)
            c = np.exp(1j * np.pi * np.outer(tl, (p**2).sum(1))) * e(p @ (sb[:24] @ q))
            w = p @ (self.t @ q)
            p = coset(f.r2, y + sa[24:26])
            r = np.exp(1j * np.pi * np.outer(tr, (p**2).sum(1))) * e(p @ sb[24:26])
            tot3 = tot3 + np.array([c.sum(1), c @ w, c @ w**2]) * r.sum(1).conj()
        out = times(tot, tot3) / eta(tl) ** 16
        out = out * (right_fermions(k, m, tr) / eta(tr) ** 12).conj()
        # g^m = e(m (P.h - k h^2/2)), and the projection of delta: e(b (P.d - a d^2/2 - k h.d))
        ph = -k * m * f.h2 / 2 - a * b * f.d2 / 2 - k * b * f.hd
        return -2 * out * e(ph) / (self.n[0] * self.n[1])

    @staticmethod
    def family(k, m):
        return {1: 0, 2: 1, 3: 2}.get(int(np.gcd(np.gcd(k, m), 6)))    # N = 1, theta^2, theta^3

    def raw(self, tl, tr=None):
        """(family, [1, Q, Q^2], points). tau_R is given as a modulus of the upper half plane."""
        tr = tl if tr is None else tr
        if len(tl) > 600:                                              # memory
            return np.concatenate([self.raw(tl[i:i + 600], tr[i:i + 600])
                                   for i in range(0, len(tl), 600)], axis=2)
        out = np.zeros((3, 3, len(tl)), complex)
        for k, m in product(range(6), repeat=2):
            i = self.family(k, m)
            if i is not None:
                for a, b in product(range(self.n[1]), repeat=2):
                    out[i] += self.term(k, m, a, b, tl, tr)
        return out

    def full(self, raw, tau2):
        return raw[:, 2] - self.t2 / (4 * np.pi * tau2) * raw[:, 0]


def integrate(blocks, n=(12, 10, 10, 24), cut=40.):
    """(b, Delta) for each family. Below tau_2 = 1 a two-dimensional rule; above, the average over
    tau_1 with tau_L = tau_1 + i and tau_R = tau_1 + i (2 tau_2 - 1)."""
    x, wx = np.polynomial.legendre.leggauss(n[0])
    y, wy = np.polynomial.legendre.leggauss(n[1])
    pts, w = [], []
    for s in (-1, 1):
        for a, wa in zip(x, wx, strict=True):
            u = s * (a + 1) / 4
            lo = np.sqrt(1 - u * u)
            for c, wc in zip(y, wy, strict=True):
                pts.append(u + 1j * (lo + (1 - lo) * (c + 1) / 2))
                w.append(wa / 4 * wc * (1 - lo) / 2)
    pts, w = np.array(pts), np.array(w)
    edges = [1, 1.5, 2.5, 4.5, 9, 18, cut]
    z, wz = np.polynomial.legendre.leggauss(n[2])
    t2 = np.concatenate([(a + b) / 2 + (b - a) / 2 * z for a, b in zip(edges, edges[1:],
                                                                     strict=False)])
    wt = np.concatenate([(b - a) / 2 * wz for a, b in zip(edges, edges[1:], strict=False)])
    t1 = np.arange(n[3]) / n[3]
    big = np.array([80.])                                            # exp(-pi 159) still fits

    def mean(vals):
        tl = np.concatenate([t1 + 1j for _ in vals])
        tr = np.concatenate([t1 + 1j * (2 * v - 1) for v in vals])
        return blocks.raw(tl, tr).reshape(3, 3, len(vals), n[3]).mean(3)
    c = mean(big)[:, :, 0].real                                       # massless part
    low = blocks.full(blocks.raw(pts), pts.imag)
    high = blocks.full(mean(t2), t2)
    b = c[:, 2]
    delta = ((low - b[:, None]) / pts.imag * w).sum(1) + ((high - b[:, None]) / t2 * wt).sum(1)
    delta -= blocks.t2 / (4 * np.pi * cut) * c[:, 0]
    assert abs(delta.imag).max() < 1e-7, delta
    return b, delta.real, c[:, 0]


def forces(fr):
    """Left vectors t with t^2 = k/2 for colour, weak, Y, hidden SU(3), and the levels."""
    d = json.loads((DATA / "e6_v21_fields.json").read_text())
    gi = np.linalg.inv(fr.u @ fr.u.T)
    assert np.allclose(gi, d["gi"], atol=1e-6)
    vec = {}
    for name, key in (("colour", "colour roots"), ("weak", "weak root"),
                      ("hidden", "hidden roots")):
        r = np.array(d[key]).reshape(-1, 14)[0] / 6 @ gi @ fr.u
        vec[name] = r / (r @ r)                                        # t = alpha/alpha^2
    q = np.array([x[3] for x in d["fields"]])
    roots = np.concatenate([np.array(d[x]).reshape(-1, 14) for x in
                            ("colour roots", "weak root", "hidden roots")])
    null = sp.Matrix(np.r_[q[[d["singlets"][i] for i in V21]], roots].tolist()).nullspace()
    assert len(null) == 1
    y = np.array(null[0].T.tolist()[0], float)                         # functional on the charges
    # normalisation: the coloured weak doublets of the net families have |Y| = 1/6
    s = Counter()
    for x in d["fields"]:
        c = np.array(x[3])
        if min(abs(c / 6 @ gi @ fr.u @ vec[n]) for n in ("colour", "weak")) > .1:
            s[round(abs(c @ y), 6)] += x[2]
    y = y / min(v for v in s if v > 0) / 6                             # |Y| = 1/6; q = c/6 below
    vec["Y"] = 6 * y @ fr.u
    return vec, {k: 2 * v @ v for k, v in vec.items()}, d


def spectrum_b(fr, d, t):
    """b_a + 3 C_2 = sum of Q_a^2 over the stored massless chiral fields (C_2 = 3, 2, 0, 3)."""
    gi = np.linalg.inv(fr.u @ fr.u.T)
    b = sum(x[2] * (np.array(x[3]) / 6 @ gi @ fr.u @ t) ** 2 for x in d["fields, rational point"])
    return b


def main():
    fr = Frame()
    vec, lev, d = forces(fr)
    print("levels", {k: round(float(v), 9) for k, v in lev.items()})
    save = {}
    rng = np.random.default_rng(1)
    tau = rng.uniform(-.5, .5, 4) + 1j * rng.uniform(.9, 1.2, 4)
    for name, t in vec.items():
        bl = Blocks(fr, t)
        f0 = bl.full(bl.raw(tau), tau.imag) * tau.imag
        err = [max(abs(bl.full(bl.raw(u), u.imag) * u.imag - f0)[i].max() / abs(f0[i]).max()
                   for u in (tau + 1, -1 / tau)) for i in range(3)]
        k = lev[name]
        b, dl, grav = integrate(bl)
        b2, dl2, _ = integrate(bl, (18, 14, 14, 32), 80.)
        chir = spectrum_b(fr, d, t)
        print(f"{name}: modular error N=1, theta^2, theta^3 {np.array(err)}")
        print("   b/k", b / k, b.sum() / k, " sum of Q^2 / k over the chiral fields =", chir / k)
        print("   Delta/k", dl2 / k, dl2.sum() / k, " mesh change", abs(dl2 - dl).max(),
              " neutral str", grav, flush=True)
        save[name] = {"level": k, "b/k by family": list(b / k), "Delta/k by family": list(dl2 / k),
                      "Delta/k": dl2.sum() / k, "mesh change": abs(dl2 - dl).max(),
                      "modular error": err}
    dk = {n: x["Delta/k"] for n, x in save.items()}
    for n in ("colour", "Y"):
        print(f"delta({n}) - delta(weak) in 1/alpha: {(dk[n] - dk['weak']) / (2 * np.pi):.6f}")
    if "--save" in sys.argv:
        (DATA / "local_thresholds.json").write_text(json.dumps(save, indent=1) + "\n")


if __name__ == "__main__":
    main()
