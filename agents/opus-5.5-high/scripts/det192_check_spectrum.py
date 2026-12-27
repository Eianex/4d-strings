"""Independent check of three-family N = 1 models on the det-192 lattices: massless spectrum.

Input (data/det192_check_models.json, from local-index-audit): the left lattice L' (rank 22, det 3),
the left shift V, the embedding (roots of the two halves of colour and weak, vector F of the
electric charge). Nothing else of that branch is used: no index, no engine, no breaking script.

Orbifold: Narain lattice = sum over c in Z3 of (L' + c g | E6 + c w); theta = shift V on the left
and the rotation phi = (1/6, 1/6, -1/3) of E6 on the right. With e(x) = exp(2 pi i x),
    f_c[k,n] = sum_{p in L' + c g + k V} q^(p^2/2) e(n p.V - n k V^2/2)            (left)
    h[k,n]   = (vectors - spinors of SO(8)), r + k phi, the same formula with phi  (right fermions)
    G_c[k,n] = u_c[k,n] h[k,n] B[k,n]                       (B: right bosons, ground state phase 1)
    Z[k,n]   = eta^-24 sum_c f_c[k,n] conj G_c[k,n],
               Z[k,n](-1/t) = Z[n,-k], Z[k,n](t+1) = Z[k,n+k].
u_c[0,n] = (1, 0, 0), since only p_R = 0 survives; the others follow from S and T, and every path
has to give the same numbers (`coefficients`). The multiplicity of a state is the average of its
phase over n. All sectors k = 0..5, all lattice products in exact integers.

Run: PYTHONPATH=src python FILE [MODEL ...]     (under 100 MB)
"""

import json
import math
import sys
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data/det192_check_models.json"
PHI = [Fr(0), Fr(1, 6), Fr(1, 6), Fr(-1, 3)]
FP = np.array([float(x) for x in PHI])
E6 = np.array([[2, 0, -1, 0, 0, 0], [0, 2, 0, -1, 0, 0], [-1, 0, 2, -1, 0, 0],
               [0, -1, -1, 2, -1, 0], [0, 0, 0, -1, 2, -1], [0, 0, 0, 0, -1, 2]])
FORM = np.kron(np.eye(4, dtype=int), E6)
TT = (.13 + 1.02j, -.21 + .93j, .05 + 1.1j)


def e(x):
    return np.exp(2j * np.pi * np.asarray(x, float))


# ------------------------------------------------------------------ short vectors
def lll(g):
    from strings4d.front_a3 import _lll
    return np.array(_lll(np.asarray(g, float)).tolist(), float)


def short(b, form, s, top):
    """All x = (z + s) b, z integer, x^2 <= top (rows). b: basis, s: coordinates of the shift.
    Fincke-Pohst, depth first in blocks."""
    u = lll(b @ form @ b.T)
    b2, s2 = u @ b, s @ np.linalg.inv(u)
    r = np.linalg.cholesky(b2 @ form @ b2.T).T               # norm = |r x|^2, r upper triangular
    d, out = len(b2), []
    stack = [(d, np.zeros((1, 0)), np.array([float(top) + 1e-7]))]
    while stack:
        i, x, left = stack.pop()
        if i == 0:
            out.append(x @ b2)
            continue
        if len(x) > 4000:
            stack += [(i, x[j:j + 4000], left[j:j + 4000]) for j in range(0, len(x), 4000)]
            continue
        i -= 1
        c = x @ r[i, i + 1:] / r[i, i]
        w = np.sqrt(left) / r[i, i]
        lo, hi = np.ceil(-c - w - s2[i] - 1e-9), np.floor(-c + w - s2[i] + 1e-9)
        n = np.maximum(hi - lo + 1, 0).astype(int)
        j = np.repeat(np.arange(len(x)), n)
        if not len(j):
            continue
        z = lo[j] + np.arange(len(j)) - np.repeat(np.cumsum(n) - n, n) + s2[i]
        rest = left[j] - (r[i, i] * (z + c[j]))**2
        ok = rest > -1e-9
        stack.append((i, np.column_stack([z, x[j]])[ok], np.maximum(rest[ok], 0)))
    return np.vstack(out) if out else np.zeros((0, b.shape[1]))


# ------------------------------------------------------------------ right movers
def eta(t):
    q = np.exp(2j * np.pi * t)
    return np.exp(2j * np.pi * t / 24) * np.prod([1 - q**m for m in range(1, 60)])


def boson(a, b, t):
    """Complex boson twisted by a with the insertion b."""
    a, b = float(a % 1), float(b % 1)

    def q(x):
        return np.exp(2j * np.pi * t * x)
    out = q(-1 / 12 + a * (1 - a) / 2)
    for m in range(60):
        if a > 0 or m > 0:
            out /= 1 - e(b) * q(m + a)
        out /= 1 - e(-b) * q(m + 1 - a)
    return out


def bosons(k, n, t, planes=(1, 2, 3)):
    """Right bosons and the oscillators of eta^-6 (fermions and the two transverse bosons)."""
    return np.prod([boson(k * PHI[i], n * PHI[i], t) for i in planes]) / eta(t)**6


def so8(size=5):
    v = np.array([x for x in product(range(-size, size + 1), repeat=4) if sum(x) % 2], float)
    s = np.array([x for x in product(range(-size, size), repeat=4) if sum(x) % 2 == 0], float) + .5
    return v, s


def check_fermions():
    """h[K,N] = sum (vectors - spinors) q^((r+K)^2/2) e(r.N + K.N/2) for generic vectors K, N:
    h[K,N](-1/t) = (-i t)^2 h[N,-K], h[K,N](t+1) = - h[K,N+K]. (At N = phi it vanishes: N = 1.)"""
    v, s = so8()

    def h(k, n, t):
        return sum(z * np.sum(np.exp(1j * np.pi * t * ((w + k)**2).sum(1)) * e(w @ n + k @ n / 2))
                   for w, z in ((v, 1), (s, -1)))
    k, n = np.array([.11, .27, -.35, .23]), np.array([-.2, .13, .31, .08])
    t = .13 + 1.02j
    a = h(k, n, -1 / t) / (-1j * t)**2 / h(n, -k, t)
    b = h(k, n, t + 1) / h(k, n + k, t)
    p = FP
    return max(abs(a - 1), abs(b + 1), abs(h(p, p, t)))


def constant(num, den):
    z = np.array(num) / np.array(den)
    assert np.abs(z - z[0]).max() < 1e-9 * max(1, abs(z[0])), z
    return z[0]


def back(k, n, x2):
    """f[k,n] = back * f[k mod 6, n mod 6] for a shift x with 6 x in the lattice, x^2 = x2."""
    j, m = k % 6, n % 6
    # first n (at fixed k), then k: e(3 k x2) per step of n, e(-3 m x2) per step of k
    return e(Fr(3 * k * ((n - m) // 6) - 3 * m * ((k - j) // 6)) * x2)


def coefficients(v2):
    """{(k, n): (u_0, u_1, u_2)} for gcd(k, n, 6) < 3; worst disagreement; closed paths."""
    p2 = sum(x * x for x in PHI)
    s3 = np.array([[e(Fr(c * d, 3)) for d in range(3)] for c in range(3)]) / np.sqrt(3)
    t3 = np.array([e(Fr(-2 * c * c, 3)) for c in range(3)])
    u = {(0, n): np.array([1, 0, 0], complex) for n in (1, 2, 4, 5)}
    todo, worst, tests = list(u), 0., 0
    while todo:
        k, n = todo.pop()
        for step in "ST":
            if step == "S":
                k1, n1 = n, -k
                z = constant([bosons(k, n, -1 / t) * (-1j * t)**3 for t in TT],
                             [bosons(k1, n1, t) for t in TT])
                new = u[k, n] @ s3 * z
            else:
                k1, n1 = k, n + k
                z = constant([bosons(k, n, t + 1) for t in TT], [bosons(k1, n1, t) for t in TT])
                new = -u[k, n] * t3 * z
            new = new * back(k1, n1, p2) * np.conj(back(k1, n1, v2))
            at = k1 % 6, n1 % 6
            if at in u:
                worst, tests = max(worst, np.abs(u[at] - new).max()), tests + 1
            else:
                u[at] = new
                todo.append(at)
    assert len(u) == 32, len(u)
    return u, worst, tests


def plane_orbit(v2):
    """Orbit (0,3), (3,0), (3,3), where the third right plane has a lattice. Checks
    G_c[3,0] = D sum_{x in projection of E6 + c w} q^(x^2/2) (oscillators) for c = 0, 1, 2 and
    returns u[3,n] of the ground state x = 0 (only c = 0) for n = 0, 3, and the two errors."""
    from strings4d.niemeier_e6 import weyl_class
    g = np.array(weyl_class("C3C6C6").tolist(), float)
    turn = np.abs(np.angle(np.linalg.eigvals(g))) * 3 / np.pi
    turn = Counter(np.round(turn).astype(int).tolist())
    assert turn == {1: 4, 2: 2} and np.abs(g @ E6 @ g.T - E6).max() < 1e-9
    g3 = np.round(g @ g @ g)
    pro, om = (np.eye(6) + g3) / 2, np.linalg.inv(E6)[0]
    inside, shadow = [], []
    for c in range(3):
        x = short(np.eye(6), E6, c * om, 13.)
        n = np.einsum("ni,ij,nj->n", x, E6, x)
        inside.append(n[np.abs(x @ g3 - x).max(1) < 1e-6])
        y = np.unique(np.round(x @ pro, 5) + 0., axis=0)
        n = np.einsum("ni,ij,nj->n", y, E6, y)
        shadow.append(n[n < 12.0001])                       # the part along D4 is at most 1

    def th(n, t):
        return np.sum(np.exp(1j * np.pi * t * n))
    rat = []
    for t in (.03 + 1.02j, -.02 + 1.1j):
        for d in range(3):
            # the third plane is untwisted: boson(0, 0) = its oscillators
            a = sum(th(inside[c], -1 / t) * e(Fr(c * d, 3)) for c in range(3)) / np.sqrt(3)
            a = a * bosons(0, 3, -1 / t) * (-1j * t)**3
            rat.append(a / (th(shadow[d], t) * bosons(3, 0, t)))
    d0 = rat[0]
    p2 = sum(x * x for x in PHI)
    z = constant([bosons(3, 0, t + 1) for t in TT], [bosons(3, 3, t) for t in TT])
    y = constant([bosons(3, 3, t + 1) for t in TT], [bosons(3, 6, t) for t in TT])
    u33 = -d0 * z
    again = -u33 * y * back(3, 6, p2) * np.conj(back(3, 6, v2))
    zero = [int((np.abs(n) < 1e-6).sum()) for n in shadow]
    return {0: d0, 3: u33}, max(abs(x - d0) for x in rat), abs(again - d0), zero


def right_states(k):
    """Massless right states of the sector k: [(r + k phi, fermion?)]; asserts no energy below 0."""
    e0 = sum((k * x % 1) * (1 - k * x % 1) / 2 for x in PHI)
    out, low = [], 9
    for half in (0, 1):
        for x in product(range(-3, 4), repeat=4):
            r = [Fr(2 * z + half, 2) + k * f for z, f in zip(x, PHI, strict=True)]
            if sum(x) % 2 == half:                          # vector: odd; spinor: even
                continue
            en = sum(z * z for z in r) / 2 - Fr(1, 2) + e0
            low = min(low, en)
            if en == 0:
                out.append((r, bool(half)))
    assert low == 0, (k, low)
    return out


# ------------------------------------------------------------------ the model
class Model:
    def __init__(self, name):
        rows = json.loads(DATA.read_text())["models"]
        r = next(x for x in rows if x["model"] == name)

        def frac(x):
            return [Fr(z) for z in x]
        num = [frac(x) for x in (*r["lattice"], r["V"], *r["colour"], *r["weak"], r["F"])]
        self.den = math.lcm(*[z.denominator for x in num for z in x])
        z = np.array([[int(t * self.den) for t in x] for x in num])      # integers / den
        self.big, self.v, self.col = z[:22], z[22], z[23:27]
        self.weak, self.f = z[27:29], z[29]
        self.name = name
        g = self.dot(self.big, self.big)
        assert (g % self.den**2 == 0).all()
        g = g // self.den**2
        self.gram = g
        assert (np.diag(g) % 2 == 0).all() and round(np.linalg.det(g)) == 3
        self.fb = self.big / self.den
        self.dual = np.linalg.inv(g) @ self.fb
        # 6 V in L'
        c = 6 * (self.v / self.den) @ FORM @ self.dual.T
        assert np.abs(c - np.round(c)).max() < 1e-9 and (
            np.round(c).astype(int) @ self.big == 6 * self.v).all()
        self.v2 = Fr(int(self.dot(self.v, self.v)), self.den**2)
        # generator g of L'* / L' with g^2 = 4/3 mod 2, as E6
        gi = np.round(3 * np.linalg.inv(g)).astype(int)
        i = next(i for i in range(22) if (gi[i] % 3).any())
        assert gi[i, i] % 6 == 4
        self.g3 = gi[i] @ self.big                              # 3 g, over den

    def dot(self, x, y):
        return x @ FORM @ y.T

    def points(self, k):
        """p in L'* + k V with p^2 = 2: (integers over 3 den, class c)."""
        s = k * (self.v / self.den) @ FORM @ self.fb.T          # coordinates in the dual basis
        x = short(self.dual, FORM, s, 2.)
        z = np.round(3 * self.den * x).astype(np.int64)
        assert np.abs(3 * self.den * x - z).max(initial=0) < 1e-5
        z = z[np.einsum("ni,ij,nj->n", z, FORM, z) == 2 * (3 * self.den)**2]
        c = (z - 3 * k * self.v) @ FORM @ self.g3     # over 9 den^2: c g^2 = c / 3 mod 1
        assert (c % (3 * self.den**2) == 0).all()
        return z, c // (3 * self.den**2) % 3

    def spectrum(self):
        """[(p over 3 den, right state, k, multiplicity)] of all massless charged states."""
        u, self.worst, self.tests = coefficients(self.v2)
        u3, self.err3, self.again3, zero = plane_orbit(self.v2)
        assert zero == [1, 0, 0]
        for n in (1, 2, 4, 5):
            assert np.abs(u[3, n][1:]).max() < 1e-9             # x = 0 only in the class 0
        for n in (0, 3):
            u[3, n] = np.array([u3[n], 0, 0])
            u[0, n] = np.array([1, 0, 0], complex)              # p_R = 0
        self.u, self.states, self.neutral = u, [], []
        p2 = sum(x * x for x in PHI)
        w = 3 * self.den**2
        for k in range(6):
            pts, cls = self.points(k)
            pv = pts @ FORM @ self.v                            # over 3 den^2
            for r, fermion in right_states(k):
                rp = sum(a * b for a, b in zip(r, PHI, strict=True))
                m = np.zeros(len(pts), complex)
                m0 = 0
                for n in range(6):
                    if k in (2, 4) and n in (0, 3) and (k, n) not in u:
                        raise KeyError((k, n))
                    ph = e((n * pv % (6 * w)) / w) * e(-n * k * self.v2 / 2)
                    z = e(n * rp - n * k * p2 / 2)
                    m += ph * np.conj(u[k, n][cls] * z) / 6
                    if k == 0:
                        m0 += np.conj(z) / 6
                assert np.abs(m - np.round(m.real)).max(initial=0) < 1e-8, "multiplicity"
                m = np.round(m.real).astype(int)
                assert (m >= 0).all()
                for i in np.flatnonzero(m):
                    self.states.append((tuple(pts[i].tolist()), r, fermion, k, int(m[i])))
                if k == 0:
                    self.neutral.append((r, fermion, round(m0.real)))
        # a vector with p = 0 in a twisted sector would be an extra gravitino or neutral states
        for k in range(1, 6):
            c = k * self.v
            y = (c / self.den) @ FORM @ self.fb.T
            assert np.abs(y - np.round(y)).max() > 1e-6, "p = 0 in a twisted sector"
        return self.states

    def summary(self):
        s = self.spectrum()
        half = Fr(1, 2)
        self.roots = np.array(sorted({p for p, r, f, k, _ in s if not f and abs(r[0]) == 1}))
        left = Counter()
        bos = Counter()
        gau = Counter()
        rs = set(map(tuple, self.roots.tolist()))
        for p, r, f, k, m in s:
            if f and r[0] == half:
                # gaugino: sector 0 with r = (1/2)^4 up to the sign that is the spinor of N = 1
                if k == 0 and p in rs:
                    gau[p] += m
                else:
                    left[p, k] += m
            if not f and r[0] == 0:
                bos[p] += m
        self.left, self.bos = left, bos
        self.gravitini = sum(m for r, f, m in self.neutral if f and r[0] == half)
        tot = Counter()
        for (p, _), m in left.items():
            tot[p] += m
        # supersymmetry: scalars (r_0 = 0) of charge p = left fermions of p and of -p
        neg = {p: tuple(-x for x in p) for p in {*tot, *bos}}
        neg.update({v: k for k, v in neg.items()})
        self.susy = all(bos[p] == tot[p] + tot[neg[p]] for p in {*tot, *bos}) and all(
            gau[p] == 1 for p in rs) and len(gau) == len(rs)
        return tot


def anomalies(m, tot):
    """Worst entry of sum n p_i p_j p_k - (T_i G_jk + T_j G_ik + T_k G_ij) / 12, T = sum n p, in an
    orthonormal frame of the 22 charges, and |T|. (Contracted with v^3: v^2 T.v / 4.)"""
    ch = np.linalg.cholesky(m.gram.astype(float))
    p = np.array(list(tot), float) / (3 * m.den)
    x = p @ FORM @ m.fb.T @ np.linalg.inv(ch).T
    n = np.array(list(tot.values()), float)
    a = np.einsum("a,ai,aj,ak->ijk", n, x, x, x, optimize=True)
    t = n @ x
    g = np.eye(22)
    b = (np.einsum("i,jk", t, g) + np.einsum("j,ik", t, g) + np.einsum("k,ij", t, g)) / 12
    return float(np.abs(a - b).max()), float(np.abs(a).max()), float(np.linalg.norm(t)), x, n


def in_class(name):
    """The Z6-I left twist (exchange of blocks 0, 1 and diagram flip of block 3) is on L' a product
    of the reflections in 8 orthogonal roots a_i of L', h is invariant, and V = h + sum a_i / 4."""
    r = next(x for x in json.loads(DATA.read_text())["models"] if x["model"] == name)
    a, b, v, h = (np.array([[float(Fr(t)) for t in x] for x in y]) for y in (
        r["exchanged roots"], r["lattice"], [r["V"]], [r["h"]]))
    th = np.zeros((24, 24))
    th[:6, 6:12] = th[6:12, :6] = th[12:18, 12:18] = np.eye(6)
    th[18:, 18:] = np.eye(6)[[5, 1, 4, 3, 2, 0]]
    c = a @ FORM @ b.T @ np.linalg.inv(b @ FORM @ b.T)
    return all(np.abs(x).max() < 1e-9 for x in (
        a @ FORM @ a.T - 2 * np.eye(8), c - np.round(c),
        b @ th - b @ (np.eye(24) - FORM @ a.T @ a),
        v - h - a.sum(0) / 4, h @ th - h))


def algebra(roots):
    """Simple factors from the roots: (rank, number of roots)."""
    r = np.array(roots, float)
    g = np.abs(r @ FORM @ r.T) > 1e-6
    left, out = set(range(len(r))), []
    while left:
        comp, new = set(), {next(iter(left))}
        while new:
            comp |= new
            new = {int(j) for i in new for j in np.flatnonzero(g[i])} - comp
        left -= comp
        i = sorted(comp)
        out.append((int(np.linalg.matrix_rank(r[i])), len(i)))
    return sorted(out)


if __name__ == "__main__":
    print("fermion identity, error", f"{check_fermions():.1e}")
    for name in sys.argv[1:] or ["26:1055", "26:1059", "25:203"]:
        m = Model(name)
        tot = m.summary()
        bad, size, t, _, _ = anomalies(m, tot)
        print(name, "| Z6-I class", in_class(name), end=" ")
        print("| V^2", m.v2, "| paths closed", m.tests, f"worst {m.worst:.1e}",
              f"| plane orbit D = {m.u[3, 0][0].real:.6f}, errors {m.err3:.1e} {m.again3:.1e}")
        print("  gravitini per helicity", m.gravitini, "| fermions = bosons", m.susy, "| neutral",
              [(tuple(map(str, r)), n) for r, f, n in m.neutral if n and not f])
        by = Counter()
        for (_, k), n in m.left.items():
            by[k] += n
        print("  roots", len(m.roots), algebra(m.roots), "| left-handed fields", sum(tot.values()),
              "by sector", dict(sorted(by.items())))
        print(f"  cubic anomaly tensor: error {bad:.1e}, largest entry {size:.3f}, |T| {t:.3f}",
              flush=True)
