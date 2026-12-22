"""One-loop string threshold corrections of orbit 0 (the R5031 model): colour, weak and hypercharge.

Formula. Kaplunovsky, hep-th/9205070, with the factors of 2 of the erratum hep-th/9205068:
    16 pi^2/g_a^2(mu) = k_a 16 pi^2/g^2 + b_a log(M^2/mu^2) + Delta_a,
    Delta_a = int_F d^2tau/tau_2 (B_a - b_a),  B_a -> b_a = -11/3 V + 2/3 F + 1/3 S  (tau_2 -> oo),
with tr Q_a^2 = 1/2 on a triplet. All the states of the N = 1 string come in supermultiplets, so
str Q^2/12 = 0 and B_a = -2 str(Q_a^2 chi^2 q^H qbar^Hbar), chi = helicity of the right fermions.
Only Delta_a/k_a - Delta_b/k_b is computed: the rest is universal and is not given by the formula.
There Q_a^2/k_a - Q_b^2/k_b is harmonic, so the integrand is modular invariant.

Method. In the toral form of the twist (e6_orbit_toral.py) all charges are lattice momenta.
Q_a^2/k_a = (v.p)^2/2 with v a unit vector (average over the Cartan plane for an su(3)).
The 35 pairs (a, b) of the Z6 fall in three SL(2, Z) orbits: gcd 1 (24 pairs, N = 1, lattice
(14, 0)), gcd 2 (8 pairs, N = 2, lattice (22, 2)) and gcd 3 (3 pairs, N = 2, lattice (14, 2)).
The pair (0, 0) has N = 4 and gives zero.
B(a, b)(tau) = B(0, d)(gamma tau)/|c tau + d|^2, and B(0, d) is taken from the exact
engine (front_a3.Orbifold.untwisted) as products of eta and theta functions times a lattice sum.
The lattice sum is evaluated exactly (double precision) as a finite sum over cosets of products of
planar theta functions, so there is no truncated q-expansion. The integral is Gauss-Legendre on
F up to tau_2 = cut, plus a tail from a fit of the first massive exponentials.

Moduli. Only the plane-3 moduli neutral under the gauge group (two complex, the block-1
antidiagonal A2 plane against right plane 3) are followed: an SO(2, 2) boost of the gcd 2 lattice.

Closed form (matched numerically, not derived). With t = V/sqrt(3) and the g^2 orbit alone,
    Delta_Y/k_Y - Delta_3/k_3 = f(V) or -f(V)/2, according to the hypercharge and the limit,
    f = (6/5) log[th3(it)^2 th3(3it)^2 / (4 th2 th4(it) th2 th4(3it))] -> 2.18 V - 3.33.

Limits. String tree-level relation k_3 = k_2, k_Y/k_2 = 5/3; one loop; supersymmetric string vacuum;
no shift of the vacuum by charged vevs. The tail fit loses accuracy at large V (3e-3 at V = 4).
The universal part, which also grows with V, is not computed.
First chiral shift (the eight are one theory).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_thresholds.py [--cache FILE]
(about 5 min for the exact data, kept in FILE, then 5 min)
"""

import itertools
import json
import math
import pickle
import sys
import time
from collections import defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_orbit0_yukawa_degree as y0
import e6_orbit_spectra as es
import e6_orbit_toral as et
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25

PI = math.pi


# ------------------------------------------------------------------ exact data

def setup(cache=None):
    """Toral orbifold, gauge directions in ambient coordinates and massless traces per (a, b)."""
    if cache and Path(cache).exists():
        return pickle.loads(Path(cache).read_bytes())
    m = es.model(json.loads(es.DATA.read_text())[0])
    toral, a = et.toralise(m), next(iter(f25.chiral_shifts(m).values()))
    spec, gi = et.spectrum(m, toral, a)
    simple = [sp.Matrix([list(s)]) for f, _ in et.simple_roots(spec, gi) for s in f]
    axes = sp.Matrix.hstack(*(sp.Matrix.vstack(*simple) * gi).nullspace()).T
    old = f25.orbifold(m, a, "Z6-II")
    orb = fa.Orbifold(6, old.gram_l, old.gram_r, toral[0], [0] * 28, toral[2], old.phiR, old.v)
    orb.h = [Fr(int(x.p), int(x.q)) for x in sp.Matrix([old.h]) + toral[1]]
    down = gi * orb.I.basis * m.coords                      # dual charge coordinates -> ambient
    per = {}
    for pair in itertools.product(range(6), repeat=2):
        d = defaultdict(complex)
        for (ch, _, r), c in orb.expand(*pair).items():
            d[ch] += -2 * float(r[0]) ** 2 * c / 6
        per[pair] = dict(d)
    orb._z = {}
    orb.__dict__["_vec_cache"] = {}
    out = {"coords": m.coords, "form": m.form, "gram": m.gram, "theta": m.theta, "orb": orb,
           "down": down, "roots": [s * down for s in simple], "u1": axes * down,
           "readings": [r for r in y0.readings() if r[3] == sp.Rational(10, 3)], "per": per}
    if cache:
        Path(cache).write_bytes(pickle.dumps(out))
    return out


def hypercharge(d, reading):
    """Ambient vector v with Y = v.p for a reading of e6_orbit0_yukawa_degree.readings."""
    c, _, w, _, y = reading
    vec = []
    for j in range(3):
        a, b = (2 * d["roots"][2 * j + i] / norm(d, d["roots"][2 * j + i]) for i in (0, 1))
        if j == w:
            vec.append(a + 2 * b)
        elif j != c:
            vec += [a, b]
    vec += [d["u1"].row(i) for i in range(8)]
    return sum((sp.Rational(t.numerator, t.denominator) * v for t, v in zip(y, vec, strict=True)),
               sp.zeros(1, 30))


def norm(d, x):
    return (x * d["form"] * x.T)[0]


def null(rows):
    """Integer basis of {n : n.M = 0}."""
    den = sp.ilcm(*(sp.Rational(x).q for x in rows))
    _, u, r = fa._int_row_reduce((den * rows).tolist())
    return sp.Matrix(u[r:])


# ------------------------------------------------------------------ lattice sums

class Frame:
    """Lattice L (rows, ambient) with characteristic s, split along orthogonal blocks.

    sum_{p in L} exp(i pi tau pL^2 - i pi taubar pR^2 + 2 pi i p.s) (v.p)^2 for several v."""

    def __init__(self, basis, form, s, blocks, vectors):
        self.blocks = []
        subs, projs = [], []
        for b in blocks:
            others = sp.Matrix.vstack(*(x for x in blocks if x is not b))
            sub = null(basis * form * others.T)
            assert sub.rows == b.rows
            subs.append(sub)
            projs.append(form * b.T * (b * form * b.T).inv() * b)
        low = sp.Matrix.vstack(*subs)
        h, _, r = fa._int_row_reduce(low.tolist())
        assert r == low.cols == basis.rows
        reps = list(itertools.product(*(range(abs(int(h[i][i]))) for i in range(r))))
        self.index = len(reps)
        reps = np.array(reps, dtype=np.int64)
        for sub, pr in zip(subs, projs, strict=True):
            sa = sub * basis
            g = sa * form * sa.T
            conv = basis * pr * form * sa.T * g.inv()          # L coordinates -> block coordinates
            den = int(sp.ilcm(*(sp.Rational(x).q for x in conv)))
            num = np.array((den * conv).tolist(), dtype=np.int64)
            keys, inv = np.unique(np.mod(reps @ num, den), axis=0, return_inverse=True)
            self.blocks.append({
                "amb": np.array(sa.tolist(), float), "gram": np.array(g.tolist(), float),
                "c": keys / den, "inv": inv.ravel(), "neg": bool(g[0, 0] < 0),
                "s": np.array((sa * form * s.T).tolist(), float).ravel(),
                "v": np.array([(sa * form * v.T).tolist() for v in vectors], float)[..., 0]})

    def points(self, b, bound):
        """[(points n + c, in block coordinates, padded) for each class] with |p^2| <= bound."""
        key = round(math.log(bound) * 4)
        if key not in b.setdefault("cache", {}):
            top = math.exp((key + 1) / 4)
            g = abs(b["gram"]) if b["gram"].size == 1 else (-b["gram"] if b["neg"] else b["gram"])
            gi = np.linalg.inv(g)
            box = [int(math.sqrt(top * gi[i, i])) + 2 for i in range(len(g))]
            n = np.array(list(itertools.product(*(range(-k, k + 1) for k in box))), float)
            out = []
            for c in b["c"]:
                x = n + c
                q = np.einsum("ni,ij,nj->n", x, g, x)
                keep = q <= top
                x = x[keep]
                out.append((q[keep], np.exp(2j * PI * (x @ b["s"])), x @ b["v"].T))
            b["cache"][key] = out
        return b["cache"][key]

    def second(self, tau, classes=0):
        """array over the vectors v of the lattice sum with (v.p)^2.

        With classes = n: leave out the last n blocks and return one row per class of p in them."""
        tot = None
        for b in self.blocks[:len(self.blocks) - classes]:
            t = -tau.conjugate() if b["neg"] else tau
            tab = []
            for q, ph, vp in self.points(b, 40 / (PI * tau.imag)):
                e = np.exp(1j * PI * t * q) * ph
                tab.append((np.full(vp.shape[1], e.sum()), e @ vp, e @ vp**2 / 2))
            m0, m1, m2 = (np.array([x[k] for x in tab])[b["inv"]] for k in range(3))
            tot = (m0, m1, m2) if tot is None else (
                tot[0] * m0, tot[0] * m1 + tot[1] * m0,
                tot[0] * m2 + tot[1] * m1 + tot[2] * m0)
        if not classes:
            return 2 * tot[2].sum(0)
        keys = np.stack([b["inv"] for b in self.blocks[-classes:]], 1)
        _, inv = np.unique(keys, axis=0, return_inverse=True)
        out = np.zeros((inv.max() + 1, tot[2].shape[1]), complex)
        np.add.at(out, inv.ravel(), 2 * tot[2])
        return out


# ------------------------------------------------------------------ the integrand

def eta(tau):
    n = np.arange(1, int(40 / (2 * PI * tau.imag)) + 3)
    return np.exp(2j * PI * tau / 24) * np.prod(1 - np.exp(2j * PI * tau * n))


def theta(al, be, tau, power=0):
    k = int(math.sqrt(40 / (PI * tau.imag))) + 3
    r = np.arange(-k, k + 1) + float(al)
    return np.sum(np.exp(1j * PI * tau * r * r + 2j * PI * r * float(be)) * r**power)


class Orbit:
    """The SL(2, Z) orbit of pairs (a, b) with gcd(a, b, 6) = g."""

    def __init__(self, d, g, blocks, vectors):
        self.g, orb = g, d["orb"]
        n = 6 // g
        self.traces = [(key, complex(lv.C[0])) for key, lv in orb.untwisted(g).items()]
        s = g * sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in orb.h]]) * d["coords"]
        lv = next(iter(orb.untwisted(g).values()))
        amb = orb.lats[g].basis * d["coords"]
        nu = amb * d["form"] * s.T
        for k in range(len(nu)):  # same as the engine
            x = sp.Rational(int(lv.NU[0][k]), lv.D) - nu[k]
            assert x.is_integer
        self.frame = Frame(amb, d["form"], s, blocks, vectors)
        self.gammas = []
        pairs = {(a, b) for a in range(n) for b in range(n) if math.gcd(a, b, n) == 1}
        while pairs:
            a, b = min(pairs)
            twins = {(a, b), (-a % n, -b % n)}
            pairs -= twins
            cands = [(c, e) for c in range(-n, n + 1) for e in range(-n, n + 1)
                     if (c - a) % n == 0 and (e - b) % n == 0 and math.gcd(c, e) == 1]
            c, e = min(cands, key=lambda t: (abs(complex(*t)), t))
            p, q = next((p, q) for p in range(-n - 1, n + 2) for q in range(-n - 1, n + 2)
                        if p * e - q * c == 1)
            self.gammas.append(((p, q, c, e), len(twins)))
        assert sum(k for _, k in self.gammas) == {1: 24, 2: 8, 3: 3}[g]

    def lattice(self, tau):
        return self.frame.second(tau)

    def seed(self, tau):
        """B(0, g) for the operators (v.p)^2/2."""
        right = left = 0
        for (el, er, facs), c in self.traces:
            lt, rt = eta(tau) ** el, np.conj(eta(tau)) ** er
            for side, role, idx, al, be in facs:
                if role == "B":
                    x = 1 / theta(al, be, tau)
                else:
                    x = theta(al, be, tau, 2 if idx == 0 else 0)
                if side == "L":
                    lt = lt * x
                else:
                    rt = rt * np.conj(x)
            left, right = lt, right + c * rt                    # the left factor is common
        flat = abs(eta(tau)) ** -4                              # transverse bosons, not in facs
        return -2 / 6 * flat * left * right * self.lattice(tau) / 2

    def __call__(self, tau):
        out = 0
        for (p, q, c, e), k in self.gammas:
            j = c * tau + e
            t = (p * tau + q) / j
            t -= round(t.real)
            out = out + k * self.seed(t) / abs(j) ** 2
        return out


# ------------------------------------------------------------------ integration

def nodes(n1, n2, cut):
    """Gauss-Legendre (tau, weight) for int_F d^2tau/tau_2 up to cut, using tau_1 -> -tau_1."""
    x, wx = np.polynomial.legendre.leggauss(n1)
    y, wy = np.polynomial.legendre.leggauss(n2)
    for a, wa in zip((x + 1) / 4, wx / 4, strict=True):
        lo, hi = math.log(math.sqrt(1 - a * a)), math.log(cut)
        for b, wb in zip(y, wy, strict=True):
            t = math.exp(lo + (b + 1) / 2 * (hi - lo))
            yield complex(a, t), 2 * wa * wb * (hi - lo) / 2


def differences(orbit, limits, n1=8, n2=16, cut=3.):
    """int_F d^2tau/tau_2 (B_i - B_0 - limit) for every operator i against i = 0: (body, tail)."""
    lim, body = limits - limits[0], np.zeros(len(limits))

    def value(tau):
        f = collapse(orbit(tau).real)
        return f - f[0] - lim
    for tau, w in nodes(n1, n2, cut):
        body += w * value(tau)

    def mean(t2, n=16):
        return sum(value(complex((k + .5) / n / 2, t2)) for k in range(n)) / n
    f1, f2 = mean(cut), mean(cut * .8)
    tail = np.zeros(len(lim))
    for k, (u, v) in enumerate(zip(f1, f2, strict=True)):
        if abs(u) > 1e-10 and v / u > 1:
            rate = math.log(v / u) / (.2 * cut)                 # one exponential e^{-rate tau_2}
            x, wx = np.polynomial.legendre.leggauss(24)
            t = cut + (x + 1) / 2 * 30 / rate
            tail[k] = np.sum(wx * 15 / rate * u * np.exp(-rate * (t - cut)) / t)
    return body, tail


# ------------------------------------------------------------------ geometry of orbit 0

def geometry(d):
    """Orthogonal ambient planes: gauge su(3) halves, block-0 and block-1 planes, right planes."""
    form, orb = d["form"], d["orb"]
    act = form * d["coords"].T * d["gram"].inv() * orb.A * d["coords"]      # rows, on K-perp

    def block(j, x):
        v = sp.zeros(1, 30)
        v[:, 6 * j:6 * j + 6] = x
        return v
    half = [[2 * block(2, d["roots"][2 * a + i][:, 12:18]) for i in (0, 1)] for a in range(3)]
    halves = [(sp.Matrix.vstack(*h), sp.Matrix.vstack(*(x * act for x in h))) for h in half]
    m = es.model(json.loads(es.DATA.read_text())[0])
    fixed, _ = et.peel(m, 0, m.element[:6, :6], 6)
    _, pair = et.peel(m, 1, m.element[6:12, 6:12], 4)
    zero = [sp.Matrix.vstack(*(block(0, x) for x in fixed[k:k + 2])) for k in (0, 2)]
    one = sp.Matrix.vstack(*(block(1, x) for x in pair))
    # what is left on the left: invariant, orthogonal to K, block-0 planes and the pair
    k = sp.Matrix.vstack(*(sp.Matrix.hstack(x, sp.zeros(1, 6)) for x in (m.ku, m.kw)))
    used = sp.Matrix.vstack(k, *zero, one, one * act, *(h for p in halves for h in p))
    right = sp.zeros(6, 30)
    right[:, 24:] = sp.eye(6)
    rest = null(form * sp.Matrix.vstack(used, right).T)
    assert rest.rows == 2
    th, i6 = m.theta, sp.eye(6)
    planes = {}
    for j, q in ((1, th**2 - th + i6), (2, th**2 + th + i6), (3, th + i6)):
        planes[j] = sp.zeros(2, 30)
        planes[j][:, 24:] = null(q)
    return {"halves": halves, "zero": zero, "pair": (one, one * act), "rest": rest,
            "right": planes, "act": act}


def frames(d):
    """{g: orthogonal blocks spanning the g^g-fixed lattice}."""
    geo = geometry(d)
    diag = [a + b for a, b in geo["halves"]]
    p, q = geo["pair"]
    left = [*geo["zero"], geo["rest"]]
    return {1: [*left, p + q, *diag],
            2: [*left, p, q, *(h for x in geo["halves"] for h in x), geo["right"][3]],
            3: [*left, p + q, *diag, geo["right"][2]]}


def operators(d):
    """Unit vectors: two per su(3) factor, then the 18 hypercharges with k_Y = 10/3."""
    out = []
    for a in range(3):
        x, y = d["roots"][2 * a:2 * a + 2]
        z = x + 2 * y
        assert (x * d["form"] * z.T)[0] == 0
        out += [x / sp.sqrt(norm(d, x)), z / sp.sqrt(norm(d, z))]
    for r in d["readings"]:
        v = hypercharge(d, r)
        assert 2 * norm(d, v) == sp.Rational(10, 3)
        out.append(v / sp.sqrt(norm(d, v)))
    return out


def massless(d, ops):
    """{g: b_a/k_a from the massless states of the pairs with gcd g}, su(3)s then hypercharges."""
    out = {}
    for (a, b), tr in d["per"].items():
        g = math.gcd(a, b, 6)
        x = out.setdefault(g, np.zeros(len(ops), complex))
        w = np.array([(d["form"] * v.T).tolist() for v in ops], float)[..., 0]
        if tr:
            p = np.array([[float(t) for t in ch] for ch in tr])
            p = p @ np.array(d["down"].tolist(), float)
            x += np.array(list(tr.values())) @ (p @ w.T) ** 2 / 2
    assert all(abs(x.imag).max() < 1e-9 for x in out.values())
    return {g: collapse(x.real) for g, x in out.items()}


def collapse(x):
    """Average over the two directions of each su(3)."""
    return np.concatenate([[(x[2 * a] + x[2 * a + 1]) / 2 for a in range(3)], x[6:]])


# ------------------------------------------------------------------ the two neutral moduli

class Moduli(Orbit):
    """Orbit gcd 2 with the neutral plane-3 moduli free.

    The lattice splits into the 20 left directions with charge and a (2, 2) block: the pair
    antidiagonal and right plane 3. Moving the moduli changes only pL^2, pR^2 of that block.
    A decompactification limit is an isotropic plane N of the block: with N' its image under the
    reflection pR -> -pR at the starting point, |p|^2 of the N (N') part is divided (multiplied)
    by V, so V is the volume of the two-torus relative to the starting point (V = 1)."""

    def __init__(self, d, vectors):
        geo = geometry(d)
        p, q = geo["pair"]
        four = sp.Matrix.vstack(p - q, geo["right"][3])
        blocks = [*geo["zero"], geo["rest"], p + q, *(h for x in geo["halves"] for h in x), four]
        super().__init__(d, 2, blocks, vectors)
        b = self.frame.blocks[-1]
        assert abs(b["s"] - np.round(b["s"])).max() < 1e-12             # no shift on the block
        self.q, self.c = b["gram"], b["c"]
        sign = np.diag([1.] * 24 + [-1.] * 6)
        self.maj = b["amb"] @ sign @ np.array(d["form"].tolist(), float) @ b["amb"].T
        self.reset()

    def reset(self):
        self.metric, self.cache = self.maj, {}

    def cusps(self):
        """Isotropic planes spanned by the shortest null vectors of half the block lattice."""
        n = np.array(list(itertools.product(range(-3, 4), repeat=4))) / 2
        m = np.einsum("ni,ij,nj->n", n, self.maj, n)
        s = (abs(np.einsum("ni,ij,nj->n", n, self.q, n)) < 1e-9) & (m > 1e-9)
        n = n[s][m[s] < m[s].min() + 1e-9]
        out = {}
        for x, y in itertools.combinations(n, 2):
            if abs(x @ self.q @ y) < 1e-9 and np.linalg.matrix_rank([x, y]) == 2:
                row = tuple(sorted(tuple(z % 1) for z in (x, y, x + y)))
                out.setdefault(row, np.array([x, y]))
        return out

    def move(self, plane, vol):
        """Rescale by vol the volume of the limit `plane` (rows: basis of N), from where we are."""
        refl = self.metric @ np.linalg.inv(self.q)                          # x -> x.refl
        e = np.vstack([plane, plane @ refl])
        assert abs(e[2:] @ self.q @ e[2:].T).max() < 1e-9
        s = np.linalg.inv(e) @ np.diag([vol**-.5] * 2 + [vol**.5] * 2) @ e
        assert abs(s @ self.q @ s.T - self.q).max() < 1e-9
        self.metric, self.cache = s @ self.metric @ s.T, {}

    def block(self, tau):
        """Theta function of each class of the (2, 2) block."""
        key = max(0, math.ceil(math.log(32 / (PI * tau.imag)) * 4))
        if key not in self.cache:
            top = math.exp(key / 4)
            out = []
            for c in self.c:
                n = np.array(fa._short_shifted(self.metric, c, top), float).reshape(-1, 4) + c
                out.append((np.einsum("ni,ij,nj->n", n, self.metric, n),
                            np.einsum("ni,ij,nj->n", n, self.q, n)))
            self.cache[key] = out
        return np.array([np.exp(1j * PI * tau.real * q - PI * tau.imag * m).sum()
                         for m, q in self.cache[key]])

    def lattice(self, tau):
        rows = self.frame.second(tau, 1)
        return self.block(tau) @ rows


def closed(vol):
    """f(V) of the docstring."""
    def u(y):
        t2, t3, t4 = (theta(a, b, 1j * y).real for a, b in ((.5, 0), (0, 0), (0, .5)))
        return math.log(t3**2 / (t2 * t4))
    y = vol / math.sqrt(3)
    return 1.2 * (u(y) + u(3 * y) - 2 * math.log(2))


def main(args):
    start = time.time()
    d = setup(args[args.index("--cache") + 1] if "--cache" in args else None)
    ops, blocks = operators(d), frames(d)
    ml = massless(d, ops)
    print(f"exact data {time.time() - start:.0f} s; {len(ops) - 6} hypercharges with k_Y = 10/3")
    for g, name in ((1, "N = 1"), (2, "g^2, N = 2"), (3, "g^3, N = 2"), (6, "N = 4")):
        print(f"b_a/k_a, {name}: su(3)s", np.round(ml[g][:3], 6), "Y",
              np.unique(ml[g][3:].round(6)))
    total = sum(ml.values())
    print("b_a: su(3)s", np.round(2 * total[:3], 6), "Y",
          np.unique((total[3:] * 10 / 3).round(6)))
    delta = 0
    for g in (1, 2, 3):
        orbit = Orbit(d, g, blocks[g], ops)
        x = collapse(orbit(.23 + 5j).real)
        y = collapse(orbit(-1 / (.23 + 1.3j)) / abs(.23 + 1.3j) ** 2 - orbit(.23 + 1.3j))
        print(f"orbit {g}: {orbit.frame.index} cosets; (B_Y - B_3)(0.23 + 5i) = {x[3] - x[0]:.5f};",
              f"covariance under S {abs(y - y[0]).max():.0e}")
        r = [sum(differences(orbit, ml[g], *a)) for a in ((8, 16, 3.), (10, 20, 3.5))]
        delta = delta + r[1]
        print(f"    Delta_a/k_a - Delta_3/k_3: weak {r[1][1]:.0e}, Y {r[1][3]:.6f}",
              f"(change with the grid {r[1][3] - r[0][3]:.0e},",
              f"spread over the Y {np.ptp(r[1][3:]):.0e})",
              flush=True)
    print(f"total {delta[3]:.5f}: alpha_1^-1 - alpha_2^-1 shifts by {2 * delta[3] / (4 * PI):+.4f}")
    three = [i for i in range(18) if d["readings"][i][:3] == d["readings"][0][:3]]
    m = Moduli(d, ops[:2] * 3 + [ops[6 + i] for i in three])
    print("neutral moduli, g^2 orbit, Delta_Y/k_Y - Delta_3/k_3, 3 hypercharges of the 1st reading")
    limits = list(m.cusps().values())
    for k, plane in enumerate(limits):
        m.reset()
        m.move(plane, 2.)
        x = sum(differences(m, np.zeros(6), 6, 20, 5.))[3:]
        print(f"    limit {k}, V = 2:", np.round(x, 4), flush=True)
    for vol in (1.1, 1.5, 2, 3, 4):
        m.reset()
        m.move(limits[1], vol)
        x = sum(differences(m, np.zeros(6), 6, 20, 5.))[3:]
        print(f"    limit 1, V = {vol}:", np.round(x, 4), f"closed form {closed(vol):.4f}",
              flush=True)
    for need in (-5, -6, -8, -12):
        vol = next(v for v in np.arange(2, 200, .1)
                   if 2 * (delta[3] - closed(v) / 2) / (4 * PI) < need)
        print(f"shift {need} needs V = {vol:.1f}, states from {math.sqrt(2 / vol):.2f} M_s")
    print(f"{time.time() - start:.0f} s in all")


if __name__ == "__main__":
    main(sys.argv[1:])
