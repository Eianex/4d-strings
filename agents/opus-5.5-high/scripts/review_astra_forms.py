# ruff: noqa: E501, E731, E741
"""Full modular test of the visible part: does a massless chiral content extend to a whole character?  (review of R2432, R2433)

The signed count of a D-dimensional string is phi = sum_mu chi_mu F_mu, chi_mu = characters of SU(3)_k x SU(2)_k x U(1) glued by the
translation H of R2432, F_mu a vector-valued modular form of weight 1 - D/2 in the dual representation, with principal part fixed by the
massless content (level 0) and by the massive states with h_visible > 1 (free integers).  It exists exactly when that principal part is
orthogonal to every holomorphic form of weight D/2 + 1 in the representation of the chi_mu (obstruction theorem of Borcherds).
The forms are found numerically: q-series with unknown coefficients, transformation under S imposed at points near |tau| = 1.
"""
import itertools
import sys
from fractions import Fraction as F

import numpy as np
from review_astra_gap import conj, equations, flow, minimum, reduce, reps

TOP = 7


def su3_s(k):
    lab = [(p, q) for p in range(k + 1) for q in range(k + 1 - p)]

    def coords(p, q):
        x = np.array([p + q + 2, q + 1, 0], float)
        return x - x.mean()
    n = k + 3
    s = np.zeros((len(lab), len(lab)), complex)
    for a, b in itertools.product(range(len(lab)), repeat=2):
        x, y = coords(*lab[a]), coords(*lab[b])
        for perm in itertools.permutations(range(3)):
            sign = round(np.linalg.det(np.eye(3)[list(perm)]))
            s[a, b] += sign * np.exp(-2j * np.pi * (x[list(perm)] @ y) / n)
    return lab, 1j**3 / (np.sqrt(3) * n) * s


class Theory:
    def __init__(self, k):
        self.k = k
        lab, s3 = su3_s(k)
        n = np.arange(1, k + 2)
        s2 = np.sqrt(2 / (k + 2)) * np.sin(np.pi * np.outer(n, n) / (k + 2))
        u = 30 * k
        self.c = F(8 * k, k + 3) + F(3 * k, k + 2) + 1
        prim = [(i, a, y) for i, (p, q) in enumerate(lab) for a in range(k + 1) for y in range(u) if (2 * (p - q) + 3 * a + y) % 6 == 0]
        turn = [lab.index((k - p - q, p)) for p, q in lab]                                # colour simple current
        seen, self.orbits = {}, []

        def height(x):
            i, a, y = x
            p, q = lab[i]
            y = min(y, u - y)
            return F(p * p + q * q + p * q + 3 * p + 3 * q, 3 * (k + 3)) + F(a * (a + 2), 4 * (k + 2)) + F(y * y, 2 * u)
        for x in prim:
            if x in seen:
                continue
            best = None
            for t in (1, 2):                                                            # the right orientation keeps h mod 1 constant
                orb, z = [], x
                for _ in range(6):
                    orb.append(z)
                    i, a, y = z
                    for _ in range(t):
                        i = turn[i]
                    z = (i, k - a, (y + 5 * k) % u)
                if z == x and len({height(w) % 1 for w in orb}) == 1:
                    best = orb
            assert best is not None and len(set(best)) == 6
            for w in best:
                seen[w] = len(self.orbits)
            self.orbits.append(best)
        rep = [o[0] for o in self.orbits]
        self.s = 6 * np.array([[s3[x[0], y[0]] * s2[x[1], y[1]] * np.exp(-2j * np.pi * x[2] * y[2] / u) / np.sqrt(u) for y in rep] for x in rep])
        self.h = [min(height(w) for w in o) for o in self.orbits]
        self.names = [sorted((*lab[i], a + 1, y if 2 * y <= u else y - u) for i, a, y in o if height((i, a, y)) == h) for o, h in zip(self.orbits, self.h, strict=True)]
        cc = [seen[lab.index(lab[x[0]][::-1]), x[1], -x[2] % u] for x in rep]
        d = len(rep)
        assert np.abs(self.s @ self.s.conj().T - np.eye(d)).max() < 1e-9
        assert np.abs(self.s @ self.s - np.eye(d)[cc]).max() < 1e-9
        self.odd = [i for i in range(d) if i < cc[i]]
        self.so = self.s[np.ix_(self.odd, self.odd)] - self.s[np.ix_(self.odd, [cc[i] for i in self.odd])]
        self.ho = [self.h[i] for i in self.odd]
        self.no = [self.names[i] for i in self.odd]
        t = np.array([np.exp(2j * np.pi * float(h - self.c / 24)) for h in self.ho])
        st = self.so @ np.diag(t)
        assert np.abs(st @ st @ st - self.so @ self.so).max() < 1e-9

    def dim(self, w):
        """Dimension of the holomorphic forms of weight w > 2 (Riemann-Roch)."""
        def alpha(m):
            x = np.angle(np.linalg.eigvals(m)) / (2 * np.pi) % 1
            return np.where(x > 1 - 1e-9, 0, x).sum()
        t = np.diag([np.exp(2j * np.pi * float(h - self.c / 24)) for h in self.ho])
        d = len(self.ho)
        return d + d * w / 12 - alpha(np.exp(1j * np.pi * w / 2) * self.so) - alpha(np.linalg.inv(np.exp(1j * np.pi * w / 3) * self.so @ t)) - alpha(t)

    def forms(self, w, seed=0):
        """Basis of forms: array (form, component, power), the exponent is e + power, e = h - c/24 if h <= 1 (poles allowed there, they read
        massless multiplicities with F regular), else the fractional part."""
        e = np.array([float(h - self.c / 24) if h <= 1 else float((h - self.c / 24) % 1) for h in self.ho])
        d = len(e)
        rng = np.random.default_rng(seed)
        tau = rng.uniform(-.5, .5, 5 * TOP) + 1j * rng.uniform(.9, 1.15, 5 * TOP)
        rows = []
        scale = np.exp(-2 * np.pi * .95 * (e[:, None] + np.arange(TOP)))                 # columns of size one
        for x in tau:
            def val(t):
                return np.exp(2j * np.pi * t * (e[:, None] + np.arange(TOP))) / scale
            a, b = val(-1 / x), val(x)
            m = np.zeros((d, d, TOP), complex)
            m[np.arange(d), np.arange(d)] = a
            m -= x**w * self.so[:, :, None] * b[None]
            rows.append(m.reshape(d, -1))
        r = np.linalg.qr(np.concatenate(rows), mode="r")
        _, s, v = np.linalg.svd(r)
        n = round(self.dim(w)) + int((e < 0).sum())
        self.gap = s[-n - 1] / s[0], (s[-n] / s[0] if n else 0)
        return v[len(s) - n:].conj().reshape(n, d, TOP) / scale

    def table(self, dim):
        """Pairing of every form of weight D/2 + 1 with the principal part: columns (component, level) of level 0, then massive with h > 1."""
        g = self.forms(dim // 2 + 1)
        e = [h - self.c / 24 for h in self.ho]
        name = [(i, 0) for i, h in enumerate(self.ho) if h <= 1]
        name += [(i, n) for i, h in enumerate(self.ho) for n in (1, 2, 3) if 1 < h <= 1 + n and e[i] > n]
        m = np.array([g[:, i, int(e[i] - n) if n else 0] for i, n in name]).T
        return m / np.abs(m).max(1, keepdims=True), name

    def content(self, rr, x):
        """Net numbers x of the representations rr (review_astra_gap) as level 0 multiplicities of the components."""
        out = {}
        for i, names in enumerate(self.no):
            if self.ho[i] <= 1:
                v = {x[rr.index((*r, 1))] if (*r, 1) in rr else -x[rr.index(conj((*r, 1)))] for r in names}
                assert len(v) == 1, "the translation of R2432 fails"
                out[i, 0] = float(v.pop())
        return out

    def extend(self, dim, polar, top=12, seed=3):
        """The form F of weight 1 - D/2 with that principal part: coefficients (component, level 0, 1, 2) and the residual of the S transformation."""
        w, c, d = 1 - dim // 2, float(self.c / 24), len(self.ho)
        first = [max(0, int(np.ceil(float(h) - c - 1e-12))) for h in self.ho]
        ex = np.array([[c - float(h) + n + i for i in range(top)] for h, n in zip(self.ho, first, strict=True)])
        rng = np.random.default_rng(seed)
        tau = rng.uniform(-.5, .5, 3 * top) + 1j * rng.uniform(.88, 1.15, 3 * top)
        scale, s, rows, rhs = np.exp(-2 * np.pi * .95 * ex), self.so.conj(), [], []
        for x in tau:
            m = np.zeros((d, d, top), complex)
            m[np.arange(d), np.arange(d)] = np.exp(2j * np.pi * (-1 / x) * ex) / scale
            m -= x**w * s[:, :, None] * (np.exp(2j * np.pi * x * ex) / scale)[None]
            b = np.zeros(d, complex)
            for (i, n), v in polar.items():
                p = c - float(self.ho[i]) + n
                if p < 0:
                    b[i] -= v * np.exp(2j * np.pi * (-1 / x) * p)
                    b += x**w * s[:, i] * v * np.exp(2j * np.pi * x * p)
            rows.append(m.reshape(d, -1))
            rhs.append(b)
        a, b = np.concatenate(rows), np.concatenate(rhs)
        z = np.linalg.lstsq(a, b, rcond=1e-14)[0]
        z2 = z.reshape(d, top) / scale
        out = np.zeros((d, 3), complex)
        for i, n in enumerate(first):
            for lev in range(3):
                out[i, lev] = z2[i, lev - n] if lev >= n else polar.get((i, lev), 0)
        return out, abs(a @ z - b).max()


def complete(k, dim):
    """(rank of the full modular conditions on level 0, rank of the trace identities, rank of both), all on the glued components."""
    t, rr = Theory(k), reps(k)
    m, name = t.table(dim)
    n0 = sum(n == 0 for _, n in name)
    a, b = m[:, :n0], m[:, n0:]
    if b.shape[1]:
        u, s, _ = np.linalg.svd(b)
        a = u[:, int((s > 1e-7).sum()):].conj().T @ a                                    # combinations that do not see the massive states
    cols = np.zeros((len(rr), n0))
    for j in range(n0):
        for r in t.no[name[j][0]]:
            r = (*r, 1)
            cols[rr.index(r) if r in rr else rr.index(conj(r)), j] = 1 if r in rr else -1
    tr = np.array([[float(x) for x in r] for _, r in equations(k, rr, dim=dim, em=False)]) @ cols
    tr = tr[np.abs(tr).max(1) > 1e-12]

    def rank(x):
        x = x / np.linalg.norm(x, axis=1)[:, None]
        return int((np.linalg.svd(x)[1] > 1e-7).sum())
    return rank(a), rank(tr), rank(np.vstack([a, tr]))


def whole(k, dim, rr, x):
    """Look for integer massive numbers that complete the content x.  Returns (largest distance to an integer at levels 0-2, residual, F)."""
    t = Theory(k)
    polar = t.content(rr, x)
    m, name = t.table(dim)
    n0 = sum(n == 0 for _, n in name)
    if len(name) > n0:
        a, b = m[:, :n0], m[:, n0:]
        v = np.array([polar[i] for i in name[:n0]])
        y = np.linalg.lstsq(b, -a @ v, rcond=1e-9)[0].real
        assert abs(b @ y + a @ v).max() < 1e-6, "no modular completion"
        null = np.linalg.svd(b)[2][-1].conj()
        null = (null / null[abs(null).argmin()]).real                                     # level 3: one free direction, (1, -3, -3, 6, ...)
        y = min((y - y[0] * null + null * i / 9 for i in range(9)), key=lambda z: abs(z - z.round()).max())
        polar |= {q: r for q, r in zip(name[n0:], y.round(), strict=True)}
        assert abs(y - y.round()).max() < 1e-6, "massive numbers not whole"
    f, err = t.extend(dim, polar)
    return abs(f - f.real.round()).max(), err, f


def standard(rr):
    """One family."""
    fam = [(1, 0, 2, 1, 1), (0, 1, 1, -4, 1), (0, 1, 1, 2, 1), (0, 0, 2, -3, 1), (0, 0, 1, 6, 1)]
    return [1 if r in fam else -1 if conj(r) in fam else 0 for r in rr]


if __name__ == "__main__":
    for k in map(int, sys.argv[1:] or (1, 2, 3)):
        t = Theory(k)
        print("level", k, "components", len(t.orbits), "complex pairs", len(t.ho), "heights", sorted({str(h) for h in t.ho}) if k < 3 else "")
        for d in (8, 4):
            print("  D =", d, "forms", round(t.dim(d // 2 + 1), 6), "ranks: full, traces, both", complete(k, d), flush=True)
        rr = reps(k)
        print("  one family in D = 4:", whole(k, 4, rr, standard(rr))[:2] if k < 3 else "", flush=True)
        if k == 2:                                                                       # integer basis of the kernel (three generators)
            e = reduce([r for _, r in equations(k, rr)] + flow(k, rr))
            piv = {p for p, _ in e}
            for j in (j for j in range(len(rr)) if j not in piv):
                x = [-dict(e)[i][j] if i in piv else F(int(i == j)) for i in range(len(rr))]
                assert all(q.denominator == 1 for q in x)
                print("  D = 8 generator", [int(q) for q in x], whole(k, 8, rr, [int(q) for q in x])[:2], flush=True)
        if k > 1:
            e = reduce([r for _, r in equations(k, rr)] + flow(k, rr))
            _, cost, x = minimum(e, rr, equal=3 if k == 3 else None)
            print("  D = 8 content of cost", cost, "completion", whole(k, 8, rr, x)[:2], flush=True)
