"""Vacuum of a det-192 model: Standard Model pieces, eaten fields, mass matrices, up couplings.

Labels (l1, l2, 2T, 6Y) as in det192_check_breaking.py: Q = (1, 0, 1, 1), u = (0, 1, 0, -4), ...
Second derivatives W_ij(v) are sparse n x n matrices. The mass matrix of a type t takes highest
weight vectors of t and lowest weight vectors of its conjugate, both orthogonal to X v (eaten).
Coefficients: order 3 of modulus 1 with random phases, order n random complex of size about 1, always
invariant under the whole level-1 group. Vevs: kappa = 1 means alpha' |v|^2 = n / 48 pi^2.
"""

import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.sparse import coo_matrix

TYPES = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3),
         "e": (0, 0, 0, 6), "octet": (1, 1, 0, 0), "triplet": (0, 0, 2, 0)}
FAM = {"Q": 3, "u": 3, "d": 3, "L": 3, "e": 3}
UNIT = 1 / np.sqrt(48 * np.pi**2)


class Vacuum:
    def __init__(self, f, v=None, seed=0):
        self.f = f
        a1, b1, a2, b2, w1, w2 = f.halves
        q = np.stack([f.p @ (b1 + b2), f.p @ (a1 + a2), f.p @ (w1 + w2), 6 * f.p @ f.y], 1)
        self.lab = np.round(q).astype(int)
        assert np.abs(q - self.lab).max() < 1e-5
        at = [int(np.abs(f.roots - x).max(1).argmin()) for x in f.halves]
        e = f.e
        self.up = [e[at[0]] + e[at[2]], e[at[1]] + e[at[3]], e[at[4]] + e[at[5]]]
        self.dn = [x.conj().T.tocsr() for x in self.up]
        self.memo = {}
        self.v = v if v is not None else self.solve(seed)
        self.goldstones()

    def states(self, t, high=True):
        """Orthonormal basis (columns) of the highest (lowest) weight vectors with label t."""
        k = (t, high)
        if k not in self.memo:
            z = np.flatnonzero((self.lab == t).all(1))
            if len(z):
                m = sum((g[:, z].conj().T @ g[:, z]).toarray() for g in (
                    self.up if high else self.dn))
                s, u = np.linalg.eigh(m)
                assert not ((s > 1e-8) & (s < 1e-2)).any()
                out = np.zeros((len(self.lab), int((s < 1e-8).sum())), complex)
                out[z] = u[:, s < 1e-8]
            else:
                out = np.zeros((len(self.lab), 0), complex)
            self.memo[k] = out
        return self.memo[k]

    def singlets(self):
        a = self.states((0, 0, 0, 0))
        m = sum((g @ a).conj().T @ (g @ a) for g in self.dn)
        s, u = np.linalg.eigh(m)
        return a @ u[:, s < 1e-8]

    def solve(self, seed=0, basis=None, tries=12):
        """D = 0 on the singlets, Fayet-Iliopoulos term included (kappa = 1)."""
        f, b = self.f, self.singlets() if basis is None else basis
        n, t = b.shape[1], f.trace
        size = np.linalg.norm(t)
        up = [f.e[i] for i in f.pos]
        eb = [np.asarray((e @ b)) for e in up]
        rng = np.random.default_rng(seed)
        self.residue = 9.
        if not n:
            return None
        pp = f.p.T

        def full(c, need=True):
            z = c[:n] + 1j * c[n:]
            v = b @ z
            d = pp @ np.abs(v)**2 + t
            g = 4 * (f.p @ d) * v
            gb = b.conj().T @ g
            val = d @ d
            for x in eb:
                xz = x @ z
                s = np.vdot(v, xz)
                val += 2 * abs(s)**2
                gb = gb + 4 * (np.conj(s) * (b.conj().T @ xz) + s * (x.conj().T @ v))
            return val / size**2, np.r_[gb.real, gb.imag] / size**2

        def res(c):
            z = c[:n] + 1j * c[n:]
            v = b @ z
            s = np.array([np.vdot(v, x @ z) for x in eb])
            return np.r_[pp @ np.abs(v)**2 + t, 2**.5 * s.real, 2**.5 * s.imag] / size

        def jac(c):
            z = c[:n] + 1j * c[n:]
            v = b @ z
            row = 2 * (pp * v.conj()) @ b
            out = [np.hstack([row.real, -row.imag])]
            for x in eb:
                left, q = v.conj() @ x, (b.conj().T @ (x @ z))
                d = np.r_[left + q, 1j * left - 1j * q]
                out.append(2**.5 * np.vstack([d.real, d.imag]))
            j = np.vstack(out)
            m = len(eb)
            o = np.r_[np.arange(22), 22 + 2 * np.arange(m), 23 + 2 * np.arange(m)]
            return j[o] / size
        for _ in range(tries):
            c = rng.normal(size=2 * n) * .5
            r = minimize(full, c, jac=True, method="L-BFGS-B", options={"maxiter": 1500})
            if r.fun < 1e-5:
                a = least_squares(res, r.x, jac, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=60)
                self.residue = float(np.abs(a.fun).max())
                if self.residue < 1e-10:
                    return b @ (a.x[:n] + 1j * a.x[n:])
            self.residue = min(self.residue, float(np.sqrt(r.fun)))
        return None

    def goldstones(self):
        f, v = self.f, self.v
        if v is None:
            return
        self.x = np.column_stack([f.p * v[:, None], *[e @ v for e in f.e]])
        s = np.linalg.svd(self.x, compute_uv=False)
        self.unbroken = self.x.shape[1] - int((s > 1e-7 * s[0]).sum())

    def vectors(self):
        """{label: masses / g_st} (string units 1/sqrt alpha') of the massive vector multiplets."""
        f, v = self.f, self.v * UNIT
        lab = np.vstack([np.zeros((22, 4), int), self.root_labels()])
        x = np.column_stack([f.p * v[:, None], *[e @ v for e in f.e]])
        y = np.column_stack([f.p * v[:, None], *[e.conj().T @ v for e in f.e]])
        m = (x.conj().T @ x + (y.conj().T @ y).T) / 2
        out = {}
        for t in {tuple(z) for z in lab.tolist()}:
            i = np.flatnonzero((lab == t).all(1))
            out[t] = np.sqrt(np.maximum(np.linalg.eigvalsh(m[np.ix_(i, i)]), 0))
        return out

    def root_labels(self):
        f = self.f
        a1, b1, a2, b2, w1, w2 = f.halves
        r = f.roots
        return np.round(np.stack([r @ (b1 + b2), r @ (a1 + a2), r @ (w1 + w2), 6 * r @ f.y], 1)
                        ).astype(int)

    def physical(self, t, high=True):
        """(basis without the eaten directions, number eaten)."""
        b = self.states(t, high)
        g = b.conj().T @ self.x
        if not b.shape[1]:
            return b, 0
        u, s, _ = np.linalg.svd(g)
        k = int((s > 1e-7 * np.abs(self.v).max()).sum())
        return b @ u[:, k:], k


def second(f, terms, v):
    """Sparse symmetric matrix W_ij(v) of W = sum c phi_i phi_j phi_k ... ; terms [(mono, c)]."""
    i, j, z = [], [], []
    for m, c in terms:
        for a in range(len(m)):
            for b in range(len(m)):
                if a != b:
                    x = c
                    for q in range(len(m)):
                        if q not in (a, b):
                            x = x * v[m[q]]
                    if x:
                        i.append(m[a])
                        j.append(m[b])
                        z.append(x)
    n = len(f.p)
    return coo_matrix((z, (i, j)), shape=(n, n), dtype=complex).tocsr()


def terms3(inv, seed):
    rng, out = np.random.default_rng(seed), []
    for _, ms, k in inv:
        assert k.shape[1] == 1
        c = k[:, 0] / np.abs(k[:, 0]).max() * np.exp(2j * np.pi * rng.random())
        out += [(m, z) for m, z in zip(ms, c.tolist(), strict=True) if abs(z) > 1e-9]
    return out


def bar(t):
    return tuple(-x for x in t)


def rank(m):
    if not min(m.shape):
        return 0, np.zeros(0)
    s = np.linalg.svd(m, compute_uv=False)
    return int((s > 1e-9 * max(s[0], 1e-9)).sum()) if s[0] > 1e-9 else 0, s


def masses(vac, w2):
    """{type: (pairs to lift, rank, singular values)}; W2 in units of g_st / sqrt alpha'."""
    out = {}
    for n, t in TYPES.items():
        a, ea = vac.physical(t)
        b, eb = vac.physical(bar(t), False)
        if n in ("octet", "triplet"):
            m = a.T @ (w2 @ b)
        else:
            tb = (t[1], t[0], t[2], -t[3])
            b, eb = vac.physical(bar(t), False)
            assert a.shape[1] - vac.physical(tb)[0].shape[1] == FAM[n]
            m = a.T @ (w2 @ b)
        r, s = rank(m)
        out[n] = (m.shape, r, s, m)
    return out


def up_tensor(vac, terms):
    """Y[Q, u, H_u] on all highest / lowest weight states: coefficient of the invariant."""
    q = vac.states(TYPES["Q"])
    u = vac.states((-1, 0, 0, -4), False)
    h = vac.states((0, 0, -1, 3), False)
    y = np.zeros((q.shape[1], u.shape[1], h.shape[1]), complex)
    lab = [tuple(x) for x in vac.lab.tolist()]
    want = [TYPES["Q"], (-1, 0, 0, -4), (0, 0, -1, 3)]
    for m, c in terms:
        if len(m) == 3 and sorted(lab[i] for i in m) == sorted(want):
            i, j, k = (next(x for x in m if lab[x] == w) for w in want)
            y += c * np.einsum("a,b,c->abc", q[i], u[j], h[k])
    return y
