# ruff: noqa: E501, E731, E741, N803, N806
r"""build-noexo: pairs (V, W) of every block of E8 + E8 + E6 up to its Weyl group: V a label of order six, W a step of order n in the root lattice / n

export N OUT   : input of build_noexo_lines.cpp; OUT.npy holds the vectors
mothers OUT    : net number of tens of an SU(5) kept by V, for every admissible V of E8 + E8 + E6
"""
import collections
import sys

import build_noexo as N
import numpy as np

E = N.E


def short(t, g, s):
    """vectors of class g + s with norm at most 2"""
    b, sm = E.lattice(t, 0), E.comp(t)[1]
    s = np.array(s, float)
    s = s - np.round(np.linalg.pinv(sm).T @ s) @ sm
    while True:
        x = b + s
        i = (x * x).sum(1).argmin()
        if x[i] @ x[i] > s @ s - 1e-9:
            break
        s = x[i]
    x = E.lattice(t, g) + s
    return x[(x * x).sum(1) < 2 + 1e-6]


def pairs(t, n):
    r, s, _, _, lab = E.comp(t)
    k = len(s)
    W = np.stack(np.meshgrid(*[np.arange(n)] * k, indexing="ij"), -1).reshape(-1, k) @ s / n
    h = np.random.default_rng(5).integers(1, 2**61, size=(6, n + 1), dtype=np.int64)
    rw, out = np.round(n * (W @ r.T)).astype(int) % n, []
    for i, (_, V, c) in enumerate(lab):
        if c == 0:
            _, f = np.unique(h[(np.round(6 * (r @ V)).astype(int) % 6)[None], rw].sum(1), return_index=True)
            out += [(i, W[j]) for j in f]
    return out


def splits(t, V, W, n):
    """is there an SU(5) kept by V whose colour and weak force are kept by W, and not the rest?"""
    r = E.comp(t)[0]
    v, w = np.round(6 * (r @ V)).astype(int) % 6, np.round(n * (r @ W)).astype(int) % n
    G, X = r[(v == 0) & (w == 0)], r[(v == 0) & (w != 0)]
    if len(G) < 8 or not len(X):
        return 0
    A, B = np.round(G @ G.T).astype(int), np.round(G @ X.T).astype(int)
    for x in B.T:
        i, z = np.flatnonzero(x == -1), x == 0
        for p in i:
            a1, b = np.flatnonzero(z & (A[p] == -1)), i[A[p][i] == 0]
            if len(a1) and (A[np.ix_(a1, b)] == 0).any():
                return 1
    return 0


def export(n, path):
    n, keep = int(n), []
    with open(path, "w") as f:
        print(n, 2, file=f)
        for ti, t in enumerate(("E8", "E6")):
            memo, ng, lab, P = {}, (1, 3)[ti], E.comp(t)[4], pairs(t, n)
            print(len(P), ng, file=f)
            for i, W in P:
                V = lab[i][1]
                keep.append(np.r_[ti, i, np.pad(W, (0, 12 - len(W)))])
                print(i, *[round(x * 36) for x in (V @ V, V @ W, W @ W)], splits(t, V, W, n), file=f)
                for a in range(6):
                    for g in range(ng):
                        s = a * V + W
                        k = g, tuple(np.round(s * 360).astype(int))
                        if k not in memo:
                            memo[k] = short(t, g, s)
                        x = memo[k]
                        u = np.c_[(x * x).sum(1) * 36, (x @ W) * 36]
                        assert np.abs(u - np.round(u)).max(initial=0) < 1e-5
                        u = np.round(u).astype(int)
                        u[:, 1] %= 36
                        u, c = np.unique(u, axis=0, return_counts=True)
                        print(len(u), *np.c_[u, c].ravel(), file=f)
    np.save(path.rsplit(".", 1)[0] + ".npy", np.array(keep))


def mothers(path):
    from nosusy_e6_engine import combine, vec
    from nosusy_z3_class import algebra
    from sixth_susy_engine import chirals
    L = E.Left("E8E8E6")
    R = combine(L, (0, 0, 0), (0, 0, 0), 0, 2.)[0]
    A, D, H, out = E.comp("E8")[4], E.comp("E6")[4], collections.Counter(), []
    q = lambda i, j, k: 3 * (A[i][1] @ A[i][1] + A[j][1] @ A[j][1] + D[k][1] @ D[k][1])
    for V in [(i, j, k) for i in range(27) for j in range(27) for k in range(139) if D[k][2] == 0 and abs(q(i, j, k) - round(q(i, j, k))) < 1e-6]:
        G = R[np.abs(R @ vec(L, V) - np.round(R @ vec(L, V))) < 1e-6]
        ch = None
        for bl, z in ((0, slice(0, 12)), (1, slice(24, 33))):
            g = G[np.abs(G[:, z]).max(1) > 1e-6]
            for nm, f in algebra(g) if len(g) else ():
                if nm not in ("A4", "D5", "E6", "A5", "A6", "A7", "A8")[: 7 - 3 * bl]:
                    continue
                c = [f[0]]
                while len(c) < 4 and (r := next((y for y in f if abs(y @ c[-1] + 1) < 1e-6 and all(abs(y @ u) < 1e-6 for u in c[:-1])), None)) is not None:
                    c.append(r)
                if len(c) < 4:
                    continue
                ch = np.array([p for _, p, _, _ in chirals(L, V)]) if ch is None else ch
                T = np.round(ch @ np.array(c).T).astype(int)
                m = abs(int((T == [0, 1, 0, 0]).all(1).sum() - (T == [0, 0, 1, 0]).all(1).sum()))
                H[bl, m] += 1
                out.append((*V, bl, m))
    print("block (0 = first E8, 1 = E6), net tens: number of V", sorted(H.items()))
    with open(path, "w") as f:
        for r in out:
            print(*r, file=f)


if __name__ == "__main__":
    dict(export=export, mothers=mothers)[sys.argv[1]](*sys.argv[2:])
