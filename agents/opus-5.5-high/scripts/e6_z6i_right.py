"""Right movers of the Z6-I models as a shift: E6 at level 1 in a rotated Cartan basis.

The right twist w (class C3C6C6 of the Weyl group) has a lift to an inner automorphism of E6, so
in a Cartan subalgebra t' fixed by it, it is exp(2 pi i v'.P), P in E6* = weights of t'. The old
Cartan currents d X^i (planes i = 1, 2, 3 of the twist) are then sums over the roots of t',
    d X^i = sum_alpha c^i_alpha exp(i alpha.X'),   sum |c|^2 = 1,   v'.alpha = angle_i mod 1.
Twist fields become exponentials exp(i p'.X'), p' in E6* + a v', and the vertex operator of a scalar
(H-momentum r) in the ghost picture 0 at zero momentum is the sum over i of
exp(i (r +- e_i).H) c^i_alpha exp(i (p' + alpha).X'): only |c^i_alpha|^2 is needed.
Coordinates: orthonormal in t' (6 columns).
"""

import e6_next_class as nc
import numpy as np

C = np.array(nc.C.tolist(), float)
ROOTS = nc.ROOTS.astype(int)
EPS = 1e-7


def algebra():
    """Structure constants of E6 (basis: 6 simple coroots H, 72 roots) as ad matrices."""
    n, idx = 78, {tuple(r): 6 + i for i, r in enumerate(ROOTS.tolist())}
    low = np.tril(C, -1) + np.eye(6)                        # cocycle (-1)^(a low b)
    ad = np.zeros((n, n, n))                                # [x_i, x_j] = sum_k ad[i, j, k] x_k
    for i in range(6):
        for r, j in idx.items():
            v = C[i] @ np.array(r)
            ad[i, j, j] = v
            ad[j, i, j] = -v
    for r, i in idx.items():
        for s, j in idx.items():
            t = tuple(np.array(r) + np.array(s))
            sg = (-1.)**round(np.array(r) @ low @ np.array(s))
            if t in idx:
                ad[i, j, idx[t]] = sg
            elif not any(t):
                ad[i, j, :6] = sg * np.array(r)
    return ad, idx, low


def killing(idx, low):
    """Invariant form with (H_a, H_b) = C, (E_r, E_-r) = eps(r, -r)."""
    k = np.zeros((78, 78))
    k[:6, :6] = C
    for r, i in idx.items():
        k[i, idx[tuple(-np.array(r))]] = (-1.)**round(-np.array(r) @ low @ np.array(r))
    return k


def lift(w, ad, idx, low):
    """Matrix (rows = images) of an automorphism that acts as w (rows = images of simple roots)."""
    m = np.zeros((78, 78))
    m[:6, :6] = w
    simple = np.eye(6, dtype=int)
    phase = {tuple(s): 1. for s in simple}
    todo = [tuple(s) for s in simple]
    e = lambda a, b: (-1.)**round(np.array(a) @ low @ np.array(b))    # noqa: E731
    wi = np.round(w).astype(int)
    for r in todo:                                          # positive roots
        for s in simple:
            t = tuple(np.array(r) + s)
            if t in idx and t not in phase:
                phase[t] = phase[r] * e(np.array(r) @ wi, s @ wi) / e(r, s)
                todo.append(t)
    for r in list(phase):
        x = np.array(r)
        phase[tuple(-x)] = e(x, -x) / e(x @ wi, -x @ wi) / phase[r]
    for r, i in idx.items():
        m[i, idx[tuple(np.array(r) @ wi)]] = phase[r]
    return m


class Right:
    def chevalley(self, vec, ad, herm):
        """Phases of the root vectors such that [E_a, E_b] = (-1)^(a low b) E_(a+b)."""
        idx = {tuple(np.round(r, 5) + 0.): i for i, r in enumerate(self.roots)}

        def find(r):
            return idx.get(tuple(np.round(r, 5) + 0.))

        def br(i, j):
            return np.einsum("i,j,ijk->k", vec[i], vec[j], ad)
        vec = vec.copy()
        sim = [find(r) for r in self.simple]
        done, todo = set(sim), list(sim)
        for i in todo:
            for j in sim:
                k = find(self.roots[i] + self.roots[j])
                if k is not None and k not in done:
                    vec[k] = br(i, j) * cocycle(self, self.roots[i], self.roots[j])
                    done.add(k)
                    todo.append(k)
        for i in list(done):                                    # [E_a, E_-a] = eps(a, -a) a.H
            k = find(-self.roots[i])
            x = br(i, k)
            y = np.einsum("a,ak->k", self.roots[i], self.cartan)
            z = (x @ herm @ np.conj(y)) / (y @ herm @ np.conj(y))
            vec[k] = vec[k] / z * cocycle(self, self.roots[i], -self.roots[i])
        worst = 0
        for i in range(0, 72, 5):
            for j in range(72):
                k = find(self.roots[i] + self.roots[j])
                if k is not None:
                    worst = max(worst, np.abs(br(i, j) - cocycle(self, self.roots[i], self.roots[j])
                                              * vec[k]).max())
        assert worst < 1e-7, worst
        return vec

    def __init__(self, w, angles):
        """w: 6 x 6 matrix, rows = images of the simple roots; angles of the three planes."""
        ad, idx, low = algebra()
        k, m = killing(idx, low), lift(np.array(w, float), ad, idx, low)
        br = np.einsum("ai,bj,ijk->abk", m, m, ad)
        assert np.abs(br - np.einsum("abk,kl->abl", ad, m)).max() < EPS, "not an automorphism"
        # compact conjugation: H -> -H, E_r -> -eps E_-r; hermitian form <x, y> = -(x, tau y)
        tau = np.zeros((78, 78))
        tau[:6, :6] = -np.eye(6)
        for r, i in idx.items():
            j = idx[tuple(-np.array(r))]
            tau[i, j] = -k[i, j]
        herm = -k @ tau.T                                   # <x, y> = x herm conj(y)
        assert np.linalg.eigvalsh((herm + herm.T) / 2).min() > 0
        order = next(n for n in range(1, 25) if np.abs(np.linalg.matrix_power(m, n) - np.eye(78)
                                                       ).max() < EPS)
        self.order = order
        # fixed algebra: rows x with x m = x
        u, s, _ = np.linalg.svd(m - np.eye(78))
        fix = u[:, s < 1e-9].T
        self.dim0 = len(fix)
        rng = np.random.default_rng(4)
        x = (rng.normal(size=len(fix)) + 1j * rng.normal(size=len(fix))) @ fix
        x = x - np.conj(x) @ tau                             # tau x = -x
        adx = np.einsum("i,ijk->jk", x, ad)                  # rows: [x, x_j]
        # commutant of x inside the fixed algebra = Cartan t'
        s2 = np.linalg.svd(np.hstack([adx, m - np.eye(78)]))
        t = s2[0][:, s2[1] < 1e-8].T if len(s2[1]) == 78 else None
        assert t.shape[0] == 6, t.shape
        t = np.conj(t) if np.abs(t @ adx).max() > 1e-6 else t
        real = np.vstack([t - np.conj(t) @ tau, 1j * (t + np.conj(t) @ tau)])  # t with tau x = -x
        g = real @ k @ real.T
        ev, u = np.linalg.eigh((g.real + g.real.T) / 2)
        big = ev > 1e-8
        assert big.sum() == 6
        t = (u[:, big] / np.sqrt(ev[big])).T @ real
        assert np.abs(t @ k @ t.T - np.eye(6)).max() < 1e-8
        self.cartan = t
        # roots of t' and root vectors
        gen = rng.normal(size=6)
        big = np.einsum("a,ai,ijk->jk", gen, t, ad)
        ev, vec = np.linalg.eig(big.T)                       # columns: x adx = ev x
        vec = vec.T
        on = np.abs(ev) > 1e-7
        vec, ev = vec[on], ev[on]
        assert len(vec) == 72 and np.abs(np.subtract.outer(ev, ev) + 9 * np.eye(72)).min() > 1e-7
        vec /= np.sqrt(np.einsum("ni,ij,nj->n", vec, herm, np.conj(vec)).real)[:, None]
        act = np.einsum("ai,ijk,nj->ank", t, ad, vec)
        self.roots = np.einsum("ank,kl,nl->na", act, herm, np.conj(vec)).real
        assert np.abs((self.roots**2).sum(1) - 2).max() < 1e-7
        ph = np.einsum("ni,ij,jk,nk->n", vec, m, herm, np.conj(vec))
        self.angle = np.angle(ph) / (2 * np.pi) % 1
        # v' with v'.alpha = angle mod 1, from a basis of simple roots
        pos = self.roots @ rng.normal(size=6)
        p = self.roots[pos > 0]
        simple = [i for i in np.flatnonzero(pos > 0) if not any(
            np.abs(self.roots[i] - a - b).max() < 1e-6 for a in p for b in p)]
        assert len(simple) == 6
        self.simple = self.roots[simple]
        self.dual = np.linalg.inv(self.simple).T
        self.v = self.angle[simple] @ self.dual
        vec = self.chevalley(vec, ad, herm)
        t = self.roots @ self.v - self.angle
        assert np.abs(t - np.round(t)).max() < 1e-7
        # old Cartan eigenvectors: x in span H with x m = e(angle) x
        self.c = []
        for n, a in enumerate(angles):
            u, s, _ = np.linalg.svd(np.array(w, float) - np.exp(2j * np.pi * a) * np.eye(6))
            x = u[:, s < 1e-9].conj().T
            x = x if np.abs(x @ w - np.exp(2j * np.pi * a) * x).max() < 1e-9 else np.conj(x)
            assert np.abs(x @ w - np.exp(2j * np.pi * a) * x).max() < 1e-9
            q = np.linalg.cholesky(x @ C @ np.conj(x.T))
            x = np.linalg.solve(q, x)
            x = x[sum(abs(b - a) < 1e-9 for b in angles[:n])]
            x = np.r_[x, np.zeros(72)]
            self.c.append(np.einsum("i,ij,nj->n", x, herm, np.conj(vec)))
        self.c = np.array(self.c)                            # rows: planes, columns: roots
        self.weight = np.abs(self.c)**2


def cocycle(R, x, y):
    """(-1)^(x low y) in simple root coordinates of t'; x, y in the root lattice."""
    low = np.tril(R.simple @ R.simple.T, -1) + np.eye(6)
    inv = np.linalg.inv(R.simple)
    x, y = np.round(x @ inv), np.round(y @ inv)
    return (-1.)**np.round(np.einsum("...i,ij,...j->...", x, np.round(low), y))


def matrix_terms(R, i, sj, ps):
    """J^i (sj = 1) or its conjugate (-1) on the exponentials ps of one coset:
    [(w, {index of p': amplitude})], with one convention of phases for all p'."""
    out = {}
    c = R.c[i] if sj > 0 else np.conj(R.c[i])
    for k in np.flatnonzero(np.abs(R.c[i]) > 1e-9):
        al = sj * R.roots[k]
        for n, p in enumerate(ps):
            # conj(E_al) = E_-al eps(al, -al); a common sign for all roots of norm 2
            a = c[k] * cocycle(R, al, p - ps[0]) * cocycle(R, al, al if sj < 0 else 0 * al)
            w = tuple(np.round(p + al, 6) + 0.)
            out.setdefault(w, (p + al, {}))[1][n] = a
    return list(out.values())


def shortest(R, a, target):
    """{class c of E6*/E6: rows p' in E6 + c omega + a v' with p'^2 = target}."""
    from verify_610_hamiltonian import short
    out = {}
    g = R.simple @ R.simple.T
    for c in range(3):
        x = c * omega(R) + a * R.v
        co = x @ np.linalg.inv(R.simple)
        n = short(g, co, target + 1e-6) @ R.simple
        out[c] = n[np.abs((n**2).sum(1) - target) < 1e-6]
    return out


def omega(R):
    """A weight of norm 4/3."""
    from itertools import product
    for i in range(6):
        if abs(R.dual[i] @ R.dual[i] - 4 / 3) < 1e-7:
            return R.dual[i]
    raise AssertionError(list(product("no")))
