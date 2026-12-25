# ruff: noqa: E501
r"""Massless spectrum of one a2cubed model from one new lattice and one Z2 (task e62f-check). Own code.

Momenta P = (P_L; P_R, r): 22 left, 6 right bosons (three A2 planes, simple roots), 4 right fermions; product = left - right.
theta = N e(W0.P), phi = e(W1.P), N = (nu; exchange of the simple roots in planes 1 and 2). N^2 = e(X.P), X.P = P.NP/2 on Gamma.
Step 1: theta^2 = e(A.P), A = 2 W0 + X, and phi have order 3 and are pure shifts. Their orbifold is again a lattice: p0 + Lam,
p0 = (0; 0, (1,0,0,0)), Lam = {p + kA + lB} with two linear conditions mod 1 fixed by level matching; the one free third is the torsion t.
Step 2: theta^3 is a Z2 on Lam. On a fixed momentum its sign is psi(P) = psi(3P) = e(9 W0.P). Its twisted sector has momenta Q in the
fixed space with Q.P = arg psi(P) for all fixed P, and level matching is the whole projection there.
Only the definition is read from the repository (blocks, code, perm, sign, h, s, frame, order, torsion).
Run: python FILE KEY
"""

import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
D = 864  # all momenta are integers over D


def cartan(k):
    c = 2 * np.eye(k, dtype=np.int64)
    if k == 2:
        c[0, 1] = c[1, 0] = -1
        return c
    for i, j in [(0, 2), (1, 3)] + [(i, i + 1) for i in range(2, k - 1)]:
        c[i, j] = c[j, i] = -1
    return c


FLIP = {2: [1, 0], 6: [5, 1, 4, 3, 2, 0]}


def hnf(rows):
    """Row echelon basis of an integer row lattice (python integers)."""
    m = [[int(x) for x in r] for r in rows]
    out, n = [], len(m[0])
    for c in range(n):
        z = [r for r in m if r[c]]
        m = [r for r in m if not r[c]]
        while len(z) > 1:
            z.sort(key=lambda r: abs(r[c]))
            p, keep = z[0], [z[0]]
            for r in z[1:]:
                q = r[c] // p[c]
                r = [a - q * b for a, b in zip(r, p, strict=True)]
                (keep if r[c] else m).append(r)
            z = keep
        if z:
            out.append(z[0])
        m = [r for r in m if any(r)]
    return np.array(out, dtype=object)


def kernel(rows, vals, mod):
    """Sublattice of the row lattice where the linear functions `vals` (rows x functions) vanish mod `mod` (0: exactly)."""
    r, f = len(rows), vals.shape[1]
    m = np.hstack([vals, rows]).astype(object)
    if mod:
        m = np.vstack([m, np.hstack([mod * np.eye(f, dtype=object), np.zeros((f, rows.shape[1]), dtype=object)])])
    h = hnf(m)
    return np.array([x[f:] for x in h if not any(x[:f])], dtype=object), r


def lll(b, gram):
    """LLL reduction (floats for the test, integers for the basis)."""
    b = np.array(b, dtype=object)
    g = gram.astype(float)
    k, n = 1, len(b)

    def gs():
        f = b.astype(float)
        q, mu = np.zeros_like(f), np.eye(n)
        for i in range(n):
            q[i] = f[i]
            for j in range(i):
                mu[i, j] = f[i] @ g @ q[j] / (q[j] @ g @ q[j])
                q[i] = q[i] - mu[i, j] * q[j]
        return mu, np.array([x @ g @ x for x in q])

    mu, nn = gs()
    while k < n:
        for j in range(k - 1, -1, -1):
            c = round(float(mu[k, j]))
            if c:
                b[k] = b[k] - c * b[j]
                mu[k, : j + 1] -= c * mu[j, : j + 1]
        if nn[k] >= (0.75 - mu[k, k - 1] ** 2) * nn[k - 1]:
            k += 1
        else:
            b[[k, k - 1]] = b[[k - 1, k]]
            mu, nn = gs()
            k = max(k - 1, 1)
    return b


def short(basis, off, gram, bound):
    """All vectors off + (row lattice) of norm <= bound (float gram already divided by D^2); integer rows."""
    f = basis.astype(float)
    ch = np.linalg.cholesky(f @ gram @ f.T).T
    t = np.linalg.solve(f @ gram @ f.T, f @ gram @ off.astype(float))
    res = off.astype(float) - t @ f
    room0 = bound - res @ gram @ res
    n = len(basis)
    x, room = np.zeros((1, n)), np.array([room0 + 1e-6])
    if room0 < -1e-6:
        return np.zeros((0, basis.shape[1]), dtype=np.int64)
    for i in reversed(range(n)):
        c = t[i] + (x[:, i + 1 :] + t[i + 1 :]) @ ch[i, i + 1 :] / ch[i, i]
        w = np.sqrt(np.maximum(room, 0)) / ch[i, i]
        lo, hi = np.ceil(-w - c), np.floor(w - c)
        m = np.maximum(hi - lo + 1, 0).astype(int)
        k = np.repeat(np.arange(len(x)), m)
        j = np.arange(len(k)) - np.repeat(np.cumsum(m) - m, m)
        x = x[k]
        x[:, i] = lo[k] + j
        room = room[k] - (ch[i, i] * (x[:, i] + c[k])) ** 2
        assert len(x) < 3_000_000
    return x.astype(np.int64) @ basis.astype(np.int64) + off.astype(np.int64)


class Orbifold:
    def __init__(self, kinds, code, perm, sign, h, s, planes=(0, 1), torsion=0):
        """h, s over 432. planes: which of the two classes with nu = -1 sits in right plane 1."""
        kinds = [int(k) for k in kinds]
        ends = np.cumsum([0, *kinds])
        at = [slice(a, b) for a, b in itertools.pairwise(ends)]
        gl, nu = np.zeros((22, 22), dtype=np.int64), np.zeros((22, 22), dtype=np.int64)
        for i, k in enumerate(kinds):
            gl[at[i], at[i]] = cartan(k)
            nu[at[i], at[perm[i]]] = np.eye(k, dtype=np.int64)[range(k) if sign[i] == 1 else FLIP[k]]
        assert (nu @ nu == np.eye(22)).all() and (nu @ gl @ nu.T == gl).all()
        self.gl, self.nu, self.at, self.kinds = gl, nu, at, kinds
        w1 = [np.round(np.linalg.inv(cartan(k))[0] * D).astype(np.int64) for k in kinds]

        def word(w):
            return np.concatenate([c * x for c, x in zip(w, w1, strict=True)])

        self.L = hnf(np.vstack([D * np.eye(22, dtype=np.int64), *(word(w) for w in code)]))
        # classes of L*/L as words orthogonal to the code; norm of class 1: E6 4/3, A2 2/3
        nrm = np.array([4 if k == 6 else 2 for k in kinds])
        ws = [np.array(w) for w in itertools.product(range(3), repeat=len(kinds)) if all((np.array(w) * nrm * c).sum() % 3 == 0 for c in np.array(code))]
        reps = {}
        for w in ws:
            v = word(w)
            reps.setdefault(self.cls(v), v)
        assert len(reps) == 27
        good = [v for c, v in reps.items() if any(c) and int(v @ gl @ v) * 3 % (6 * D * D) == 2 * D * D]
        neg = [v for v in good if self.cls(v @ nu) == self.cls(-v)]
        pos = [v for v in good if self.cls(v @ nu) == self.cls(v)]
        assert (len(neg), len(pos)) == (4, 2)
        other = next(v for v in neg if int(3 * (v @ gl @ neg[0])) % (3 * D * D) == 0)
        R = np.array([neg[0], other, pos[0]])
        self.classes = R[:2].copy()
        R = R[[planes[0], planes[1], 2]]
        # Gamma: rows in 32 coordinates
        wr = np.array([2, 1]) * D // 3
        rows = [np.concatenate([x, np.zeros(10, dtype=np.int64)]) for x in self.L.astype(np.int64)]
        for i in range(3):
            v = np.zeros(32, dtype=np.int64)
            v[:22] = R[i]
            v[22 + 2 * i : 24 + 2 * i] = wr
            rows.append(v)
        for i in range(6):
            rows.append(D * np.eye(32, dtype=np.int64)[22 + i])
        gam = hnf(rows)
        fer = [np.concatenate([np.zeros(28, dtype=np.int64), D // 2 * np.array(x)]) for x in ((2, 2, 0, 0), (2, -2, 0, 0), (0, 2, -2, 0), (0, 0, 2, -2), (-1, 1, 1, 1))]
        g = np.zeros((32, 32), dtype=np.int64)
        g[:22, :22] = gl
        for i in range(3):
            g[22 + 2 * i : 24 + 2 * i, 22 + 2 * i : 24 + 2 * i] = -cartan(2)
        g[28:, 28:] = -np.eye(4, dtype=np.int64)
        n32 = np.eye(32, dtype=np.int64)
        n32[:22, :22] = nu
        for i in range(2):
            n32[22 + 2 * i : 24 + 2 * i, 22 + 2 * i : 24 + 2 * i] = [[0, 1], [1, 0]]
        self.g, self.N = g, n32
        self.gam = gam.astype(np.int64)
        q = self.gam @ g @ self.gam.T
        assert (q % D**2 == 0).all() and (np.diag(q) // D**2 % 2 == 0).all() and len(gam) == 28
        assert abs(abs(np.linalg.det(q / D**2)) - 1) < 1e-6
        assert (self.quo(self.gam, self.gam @ n32) % 1 == 0).all()
        self.L0 = np.vstack([self.gam, hnf(fer).astype(np.int64)])
        third, sixth, quarter = D // 3, D // 6, D // 4
        w0 = np.concatenate([2 * np.array(h), np.repeat([quarter - third, quarter - third, third], 2), [0, sixth, sixth, -third]])
        w1v = np.concatenate([2 * np.array(s), np.repeat([third, -third, 0], 2), [0, third, -third, 0]])
        assert (w0 @ n32 == w0).all() and (w1v @ n32 == w1v).all()
        x = np.zeros(32, dtype=np.int64)
        x[22:26] = D // 2
        half = np.einsum("ni,ij,nj->n", self.gam @ n32, g, self.gam)
        assert ((half - 2 * self.gam @ g @ x) % (2 * D**2) == 0).all(), "N^2 is not e(X.P) with chi = 0"
        self.W0, self.X, self.A, self.B = w0, x, 2 * w0 + x, w1v
        self.lattice(torsion)

    def cls(self, v):
        """Class of v in L*/L."""
        return tuple(int(a) for a in (3 * (self.L.astype(np.int64) @ self.gl @ np.asarray(v))) // D**2 % 3) if hasattr(self, "_x") else tuple(int(a) for a in self.key(v))

    def key(self, v):
        """v mod L through its reduction by the echelon basis of L."""
        v = [int(a) for a in v]
        for b in self.L:
            c = next(i for i, a in enumerate(b) if a)
            q = v[c] // b[c]
            v = [a - q * y for a, y in zip(v, b, strict=True)]
        return v

    def quo(self, basis, v):
        c = np.linalg.lstsq(basis.T.astype(float), v.T.astype(float), rcond=None)[0].T
        assert np.abs(c - np.round(c)).max() < 1e-6, "not in the lattice"
        return np.round(c).astype(int)

    # ------------------------------------------------------------ step 1
    def lattice(self, t):
        g, dd = self.g, D * D
        a, b = self.A, self.B
        for v in (3 * a, 3 * b):
            self.quo(self.L0, v[None])
        aa, bb, ab = (int(x @ g @ y) for x, y in ((a, a), (b, b), (a, b)))
        assert 3 * aa % (2 * dd) == 0 and 3 * bb % (2 * dd) == 0 and 3 * ab % dd == 0, "level matching"
        rows = np.vstack([self.L0, a, b])
        f = np.stack([rows @ g @ a, rows @ g @ b], 1)
        n = len(self.L0)
        f[n] = [aa // 2, -t * dd // 3]
        f[n + 1] = [ab + t * dd // 3, bb // 2]
        assert (3 * f % dd == 0).all()
        f = 3 * f // dd % 3
        lam, _ = kernel(rows.astype(object), f.astype(object), 3)
        pos = np.where((np.arange(32)[:, None] >= 22) & (np.arange(32)[None] >= 22), -g, g) / dd
        self.pos = pos
        lam = lll(hnf(lam), pos).astype(np.int64)
        q = lam @ g @ lam.T
        assert len(lam) == 32 and (q % dd == 0).all() and abs(abs(np.linalg.det(q / dd)) - 1) < 1e-5
        self.quo(lam, lam @ self.N)
        self.lam = lam
        self.p0 = np.zeros(32, dtype=np.int64)
        self.p0[28] = D
        # fixed sublattice, psi, twisted coset
        fix, _ = kernel(lam.astype(object), (lam @ (self.N - np.eye(32, dtype=np.int64))).astype(object), 0)
        fix = lll(hnf(fix), pos).astype(np.int64)
        self.fix = fix
        ph = 2 * 9 * (fix @ g @ self.W0)
        assert (ph % dd == 0).all(), "theta^3 is not of order two"
        self.quo(self.L0, 3 * fix)
        gf = (fix @ g @ fix.T).astype(float) / dd
        self.n = 22 - (np.trace(self.nu) + 22) // 2
        d2 = 2.0 ** (self.n + 2) / abs(np.linalg.det(gf))
        self.d = round(d2**0.5)
        assert abs(self.d**2 - d2) < 1e-6 * d2, d2
        # the dual of the fixed sublattice is the projection of Lam (unimodular), kept over 2 D
        self.dk = 2
        dual = lll(hnf(lam + lam @ self.N), pos).astype(np.int64)
        m = fix @ g @ dual.T
        assert m.shape == (26, 26) and (m % (2 * dd) == 0).all()
        inv = np.linalg.inv(m / (2 * dd))
        assert np.abs(inv - np.round(inv)).max() < 1e-5
        self.dual = np.round(inv).astype(np.int64).T @ dual
        assert (fix @ g @ self.dual.T == 2 * dd * np.eye(26, dtype=np.int64)).all()
        self.q0 = (ph // dd % 2) @ self.dual  # Q0 over 4 D

    def psi(self, dp):
        """Sign of theta^3 on a fixed momentum p0 + dp."""
        x = 2 * 9 * int(dp @ self.g @ self.W0)
        assert x % D**2 == 0
        return -1 if x // D**2 % 2 else 1

    # ------------------------------------------------------------ massless states
    def solve(self, lat, off, scale, left, right):
        """Vectors of off + lat (over `scale`) with right norm = right and left norm <= left."""
        gs = self.g.astype(float) / scale**2
        gr, gl = -gs[22:, 22:], gs[:22, :22]
        rb = hnf(lat[:, 22:])
        rb = lll(rb, gr)
        cand = short(rb, off[22:], gr, right)
        cand = cand[np.abs(np.einsum("ni,ij,nj->n", cand, gr, cand) - right) < 1e-6]
        # left kernel, and one lift per right vector
        sw = np.hstack([lat[:, 22:], lat[:, :22]]).astype(object)
        h = hnf(sw)
        low = np.array([x[10:] for x in h if not any(x[:10])], dtype=object)
        up = np.array([x for x in h if any(x[:10])], dtype=object)
        low = lll(low, gl)
        out = []
        for c in cand:
            v = [int(a) for a in np.concatenate([c - off[22:], np.zeros(22, dtype=np.int64)])]
            for b in up:
                j = next(i for i, a in enumerate(b) if a)
                assert v[j] % b[j] == 0
                q = v[j] // b[j]
                v = [a - q * y for a, y in zip(v, b, strict=True)]
            lo = off[:22] - np.array(v[10:], dtype=np.int64)
            for p in short(low, lo, gl, left):
                out.append(np.concatenate([p, c]))
        return out

    def sector(self, v, odd):
        """(theta, phi) exponents: v - 3 W0 (odd) - k A - l B - p0 in L0 or its projection."""
        for k, l1 in itertools.product(range(3), repeat=2):
            w = v - self.p0 - k * self.A - l1 * self.B - (3 * self.W0 if odd else 0)
            if odd:  # in proj(L0) iff integral on the fixed sublattice of L0
                ok = (w @ self.g @ self.fix0.T % D**2 == 0).all()
            else:
                c = np.linalg.solve(self.L0.T.astype(float), w.astype(float))
                ok = np.abs(c - np.round(c)).max() < 1e-6
            if ok:
                return (2 * k + (3 if odd else 0)) % 6, l1
        raise AssertionError("no sector")

    def states(self):
        """[(sector, P, left level, copies)] of all massless states; one member per pair {P, NP}."""
        fix0, _ = kernel(self.L0.astype(object), (self.L0 @ (self.N - np.eye(32, dtype=np.int64))).astype(object), 0)
        self.fix0 = hnf(fix0).astype(np.int64)
        out, seen = [], set()
        for p in self.solve(self.lam, self.p0, D, 2.0, 1.0):
            m = p @ self.N
            if tuple(m) in seen:
                continue
            seen.add(tuple(p))
            nl = int(p[:22] @ self.gl @ p[:22])
            assert nl % (2 * D**2) == 0
            lev = 1 - nl // (2 * D**2)
            fixed = (m == p).all()
            sg = self.psi(p - self.p0) if fixed else 0
            if lev == 0:
                c = 1 if sg >= 0 else 0
            else:
                c = {1: 22 - self.n, -1: self.n, 0: 22}[sg]
            if c:
                out.append((self.sector(p, False), p, Fr(lev), c))
            if lev == 1:  # space-time oscillator
                if sg >= 0:
                    out.append((self.sector(p, False), p, Fr(-1), 1))
        k = 2 * self.dk
        off = self.q0 + k * self.p0
        top = 2 - self.n / 8
        for q in self.solve(2 * self.dual, off, k * D, top, 0.75):
            nl = Fr(int(q[:22] @ self.gl @ q[:22]), (k * D) ** 2)
            lev = (Fr(top) - nl) / 2
            if lev not in (0, Fr(1, 2)):
                assert (2 * lev).denominator != 1 or lev < 0, lev
                continue
            assert (q % k == 0).all(), "units"
            p = q // k
            out.append((self.sector(p, True), p, lev, self.d * (1 if lev == 0 else self.n)))
        return out


def definition(key):
    m = next(x for x in json.loads((DATA / "wide2.json").read_text(encoding="utf8"))["models"] if x["key"] == key)
    c = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["cases"][str(m["case"])]
    return m, c


def build(key, planes, torsion):
    m, c = definition(key)
    o = Orbifold(c["blocks"], c["code"], c["perm"], c["sign"], m["432 h"], m["432 s"], planes, torsion)
    return o, o.states()


if __name__ == "__main__":
    from collections import Counter

    for pl in ((0, 1), (1, 0)):
        for t in range(3):
            o, st = build(sys.argv[1], pl, t)
            grav = Counter(tuple((2 * p[28:] // D).tolist()) for g, p, lev, n in st if lev == -1)
            left = sum(x[3] for x in st if x[1][28] == -D // 2 and x[2] >= 0)
            print(pl, t, "copies", o.d, "states", sum(x[3] for x in st), "left-handed fermions", left, "gravity", dict(grav), flush=True)
