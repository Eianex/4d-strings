# ruff: noqa: E501, E741
r"""D = 8, half turn: room without tachyons on the one space of these strings, K = Z^{16,2} with a negative plane P  (task origin-20).

Parent of the half turn: lattice L = Z^{18,2} (odd unimodular): even vectors carry the vector of the spin group, odd vectors the scalar of the h sector (energy -1/2 on both sides), the two halves of the spinor coset the fermions.
The h sector must have lambda_1, lambda_2 (norm 1, purely left, odd under g); every odd current is orthogonal to them, so all scalars J psi move P inside K = {lambda_1, lambda_2}^perp.
Tachyon-free: w_R^2 >= 1 for every w in K with w^2 = 1 or (w null, w != 0).    Massless scalars of h: equality (w^2 = 1, 0) or w^2 = -1 with w_L = 0.
C violation of the turned fermions (256, a spin module of K/2K): a characteristic vector of K is a sum of d roots of P^perp mod 2K; d = 3 or 7 only.
`climb` maximises  room = min w_R^2  by linear programs, inside the planes orthogonal to a given set of roots.
Run: python FILE            (d = 7 and d = 3, 12 starts each)
"""
import sys

import cypari2
import numpy as np
from scipy.optimize import linprog

pari = cypari2.Pari()
pari.allocatemem(400 * 10**6)
H = np.array([[0, 1], [1, 0]])


def block(*a):
    n = sum(len(x) for x in a)
    g, k = np.zeros((n, n)), 0
    for x in a:
        g[k:k + len(x), k:k + len(x)] = x
        k += len(x)
    return g


def e8_gram():
    g = 2 * np.eye(8)
    for i, j in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7)]:
        g[i, j] = g[j, i] = -1
    return g


def short(G, bound):
    """Integer vectors (up to sign) with v G v <= bound; G positive definite, real."""
    n = len(G)
    M = pari.matrix(n, n, [float(x) for x in ((G + G.T) / 2).ravel()])
    T = np.array([[int(M_) for M_ in r] for r in pari.qflllgram(M)])   # columns
    B = T.astype(float) @ G @ T.T.astype(float)
    return enum(B, bound) @ T.astype(int)


def enum(B, bound):
    """Fincke-Pohst, by layers."""
    n = len(B)
    L = np.linalg.cholesky(B)                                          # x B x = sum_j (sum_i x_i L_ij)^2
    X, R = np.zeros((1, 0), int), np.array([bound])                    # coordinates n-1, n-2, ...
    for j in range(n - 1, -1, -1):
        c = X @ L[j + 1:, j][::-1] / L[j, j] if j < n - 1 else np.zeros(len(X))
        r = np.sqrt(np.maximum(R, 0)) / L[j, j]
        lo, hi = np.ceil(-c - r - 1e-9).astype(int), np.floor(-c + r + 1e-9).astype(int)
        k = np.maximum(hi - lo + 1, 0)
        i = np.repeat(np.arange(len(X)), k)
        x = lo[i] + np.arange(len(i)) - np.repeat(np.cumsum(k) - k, k)
        X = np.c_[X[i], x]
        R = R[i] - ((x + c[i]) * L[j, j])**2
        if len(X) > 4_000_000:
            raise MemoryError
    X = X[:, ::-1]
    nz = X != 0
    s = X[np.arange(len(X)), nz.argmax(1)]
    return X[s > 0]


class Space:
    """Lattice with Gram g (16 or fewer plus, 2 minus); P is given by the orthonormal rows N (N g N^T = -1)."""

    def __init__(self, g, roots=()):
        self.g = np.asarray(g, float)
        self.roots = np.array(roots, float).reshape(-1, len(g))
        # basis of the real space orthogonal to the roots
        A = self.roots @ self.g
        u, s, vt = np.linalg.svd(A) if len(A) else (0, np.zeros(0), np.eye(len(g)))
        self.basis = vt[(s > 1e-9).sum():]

    def start(self, rng):
        B = self.basis
        w, v = np.linalg.eigh(B @ self.g @ B.T)
        x = v.T @ B / np.sqrt(np.abs(w))[:, None]                      # orthonormal frame, two negative first
        X = rng.normal(size=(2, len(B) - 2))
        return self.ortho(x[:2] + .7 * rng.random() * X / np.linalg.norm(X, 2) @ x[2:])

    def ortho(self, N):
        m = -N @ self.g @ N.T
        w, v = np.linalg.eigh(m)
        return (v / np.sqrt(w)) @ v.T @ N

    def left(self, N):
        """Orthonormal frame of the allowed left directions."""
        B = self.basis
        C = B @ self.g @ N.T
        B = B + C @ N                                                  # remove the part along N (norm -1)
        w, v = np.linalg.eigh(B @ self.g @ B.T)
        k = w > 1e-9
        return (v[:, k] / np.sqrt(w[k])).T @ B

    def vectors(self, N, cut):
        """(w, w^2, w_R) with w^2 in {-1, 0, 1, 2} and w_R^2 <= cut."""
        G = self.g + 2 * (self.g @ N.T) @ (N @ self.g)
        w = short(G, 2 + 2 * cut)
        n = np.round(np.einsum("ij,jk,ik->i", w, self.g, w)).astype(int)
        r = -w @ self.g @ N.T
        k = (np.abs(n - .5) < 1.6) & ((r * r).sum(1) <= cut + 1e-6)
        return w[k], n[k], r[k]

    def room(self, N, cut=1.6):
        w, n, r = self.vectors(N, cut)
        k = (n == 1) | (n == 0)
        return (r[k]**2).sum(1).min() if k.any() else cut

    def climb(self, N, steps=60, cap=1.5, log=False):
        best, h = self.room(N), .2
        for _ in range(steps):
            w, n, r = self.vectors(N, min(cap, best + .5 + 4 * h * h))
            k = (n == 1) | (n == 0)
            w, r = w[k], r[k]
            E = self.left(N)
            l = w @ self.g @ E.T
            f = (r * r).sum(1)
            D = 2 * np.einsum("ai,aj->aij", r, l).reshape(len(w), -1)  # d f / dX, N -> N + X E: w_R changes by -X.l (sign absorbed)
            m = D.shape[1]
            while h > 1e-7:
                R = linprog(np.r_[np.zeros(m), -1], A_ub=np.c_[-D, np.ones(len(w))], b_ub=f, bounds=[(-h, h)] * m + [(None, cap)], method="highs")
                X = R.x[:m].reshape(2, -1)
                M = self.ortho(N - X @ E) if np.linalg.eigvalsh(X @ X.T).max() < 1 else N
                new = self.room(M)
                if new > best + 1e-9:
                    break
                h /= 3
            else:
                break
            N, best, h = M, new, min(.3, 2 * h)
            if log:
                print("     ", round(best, 6), h, len(w), flush=True)
            if best >= cap - 1e-6:
                break
        return N, best


def root_system(S, N):
    """Purely left roots and their simple factors, as a string."""
    w, n, r = S.vectors(N, 1e-5)
    Q = w[n == 2]
    return Q, name(np.r_[Q, -Q], S.g)


def name(Q, g):
    G = np.abs(Q @ g @ Q.T) > .5
    left, out = set(range(len(Q))), []
    while left:
        new = [left.pop()]
        comp = set(new)
        while new:
            for k in np.flatnonzero(G[new.pop()]):
                if int(k) not in comp:
                    comp.add(int(k))
                    new.append(int(k))
        left -= comp
        r, m = int(np.linalg.matrix_rank(Q[sorted(comp)], tol=1e-6)), len(comp)
        out.append("A" + str(r) if m == r * (r + 1) else "E" + str(r) if (r, m) in ((6, 72), (7, 126), (8, 240)) else "D" + str(r) if m == 2 * r * (r - 1) else f"?{r},{m}")
    return " ".join(sorted(out)) or "-"


def pairs_roots(n, d):
    """Q_i = e_(2i-1) + e_(2i) in Z^n."""
    r = np.zeros((d, n), int)
    for i in range(d):
        r[i, 2 * i:2 * i + 2] = 1
    return r


def seven():
    """K = Z^14 + 2 H, Q_1 .. Q_7 with sum (1^14), a characteristic vector of norm 14."""
    return Space(block(np.eye(14), H, H), np.c_[pairs_roots(14, 7), np.zeros((7, 4))])


def three():
    """K = Z^6 + E8 + 2 H, Q_1, Q_2, Q_3 with sum (1^6), characteristic, norm 6."""
    return Space(block(np.eye(6), e8_gram(), H, H), np.c_[pairs_roots(6, 3), np.zeros((3, 12))])


if __name__ == "__main__":
    for nm, S in (("d = 7", seven()), ("d = 3", three())):
        if len(sys.argv) > 1 and sys.argv[1] not in nm:
            continue
        for seed in range(12):
            N = S.start(np.random.default_rng(seed))
            N, b = S.climb(N)
            w, n, r = S.vectors(N, b + 1e-4)
            print(nm, seed, "room", round(b, 6), "active", int(((n == 1) | (n == 0)).sum()), "roots", root_system(S, N)[1], flush=True)
