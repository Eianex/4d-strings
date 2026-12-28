# ruff: noqa: E501, E741
r"""Where the one-loop energy of the D = 8 half-turn strings leads, inside the region without tachyons  (task origin-20).

`descend`: Newton steps with a trust radius on Gr(16, 2) from a tachyon-free point; ends at a point of rest inside, or on the edge (some w_R^2 = 1 with the slope pointing out).
`degree`: C violation of the turned fermions: 0 (none), 3, or 7 = least number of purely left roots whose sum is a characteristic vector mod 2K.
Run: python FILE seven|three|all first last
"""
import sys
import time

import numpy as np
from origin20_energy import MASS, Energy
from origin20_room import H, block, e8_gram, pairs_roots, root_system


def span2(M):
    """Row echelon over F_2: list of pivots and rows."""
    M, out = np.array(M) % 2, []
    for c in range(M.shape[1]):
        k = np.flatnonzero(M[:, c])
        if len(k) == 0:
            continue
        r = M[k[0]].copy()
        M[k] ^= r
        out.append((c, r))
        M = M[M.any(1)]
        if len(M) == 0:
            break
    return out


def inside(v, sp):
    v = np.array(v) % 2
    for c, r in sp:
        if v[c]:
            v = v ^ r
    return not v.any()


def light(S, N, cut=3.6):
    """(purely left roots, purely left spinor vectors of norm 3/2)."""
    w, s = S.terms(N, cut)
    r = lambda v: ((v @ S.g @ N.T)**2).sum(1)                         # noqa: E731
    q = w[(r(w) < 1e-5) & (np.abs(np.einsum("ij,ij->i", w @ S.g, w) - 2) < .1)]
    s = s[(r(s) < 1e-5) & (np.abs(np.einsum("ij,ij->i", s @ S.g, s) - 1.5) < .1)]
    return np.r_[q, -q], np.r_[s, -s]


def degree(S, N):
    Q, s = light(S, N)
    if len(Q) == 0 or not inside(np.round(S.char).astype(int), span2(np.round(Q).astype(int))):
        return 0
    G = np.round(Q @ S.g @ Q.T)
    for x in s:                                                        # 2 s = sum of three orthogonal roots
        k = np.flatnonzero(np.abs(Q @ S.g @ x - 1) < .1)
        for i, j in zip(*np.nonzero(G[np.ix_(k, k)] == 0), strict=True):
            y = 2 * x - Q[k[i]] - Q[k[j]]
            if (np.abs(Q - y).max(1) < 1e-6).any():
                return 3
    return 7


def descend(S, N, steps=60, cut=4.5, rad=.3, log=False, E0=None):
    """(N, state, V, slope, eigenvalues of the second derivative)."""
    E = S.left(N)
    v, s, h = S.value(N, cut=cut, E=E)
    for it in range(steps):
        w, u = np.linalg.eigh(h)
        c = u.T @ s
        while True:
            mu = max(0, -w[0] * 1.2 + 1e-3)
            while np.linalg.norm(c / (w + mu)) > rad:
                mu = 1.6 * mu + 1
            x = -(u @ (c / (w + mu))).reshape(2, -1)
            M = S.ortho(S.move(N, x, E))
            ok = S.room(M, 1.2) >= 1 - 1e-6
            if ok:
                F = S.left(M)
                v2, s2, h2 = S.value(M, cut=cut, E=F)
                if v2 < v + 1e-3:
                    break
            rad = np.linalg.norm(x) / 3
            if rad < 2e-3:
                return N, "edge" if not ok else "stuck", v, np.abs(s).max(), w * MASS
        dv, N, E, v, s, h = v - v2, M, F, v2, s2, h2
        rad = min(.4, 2 * rad)
        if log:
            print("      ", it, round(v, 3), "slope", round(np.abs(s).max(), 3), "room", round(S.room(N, 1.5), 4), flush=True)
        if np.linalg.norm(x) < 3e-3 and abs(dv) < 1e-2:
            w = np.linalg.eigvalsh(h)
            return N, "rest", v, np.abs(s).max(), w * MASS
    return N, "steps", v, np.abs(s).max(), np.linalg.eigvalsh(h) * MASS


def seven():
    return Energy(block(np.eye(14), H, H), np.c_[pairs_roots(14, 7), np.zeros((7, 4))], np.r_[np.ones(14), np.zeros(4)])


def three():
    return Energy(block(np.eye(6), e8_gram(), H, H), np.c_[pairs_roots(6, 3), np.zeros((3, 12))], np.r_[np.ones(6), np.zeros(12)])


def whole():
    S = three()
    return Energy(S.g, (), S.char)


def describe(S, N):
    return f"roots {root_system(S, N)[1]}, degree {degree(S, N)}, spinors {len(light(S, N)[1])}, room {S.room(N, 1.6):.4f}"


if __name__ == "__main__":
    S = {"seven": seven, "three": three, "all": whole}[sys.argv[1]]()
    for seed in range(int(sys.argv[2]), int(sys.argv[3])):
        t = time.time()
        rng = np.random.default_rng(seed)
        for _ in range(20):
            N, b = S.climb(S.start(rng), cap=1.06)
            if b > 1.03:
                break
        else:
            continue
        for t_ in range(40):                                           # a little away from the special point
            E = S.left(N)
            M = S.ortho(S.move(N, .08 * .9**t_ * rng.normal(size=(2, len(E))), E))
            if S.room(M) > 1.005:
                N = M
                break
        print(sys.argv[1], seed, "start:", describe(S, N), f"{time.time() - t:.0f} s", flush=True)
        N, how, v, sl, w = descend(S, N, log=len(sys.argv) > 4)
        print("    ->", how, "V_h", round(v, 2), "slope", round(sl, 2), describe(S, N), "\n       masses", list(zip(*[x.tolist() for x in np.unique(np.round(w, 0), return_counts=True)], strict=True)), f"{time.time() - t:.0f} s", flush=True)
        np.save(f"/tmp/origin-20/{sys.argv[1]}{seed}.npy", N)
