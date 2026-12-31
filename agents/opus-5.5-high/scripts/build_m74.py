# ruff: noqa: E501, E741
r"""build-m74: rules of order three inside the U(1)s of the string (29, 90, 254, 0, 445)  (report build-m74.md)

A rule: z in F3^r on the lattice of all massless charges (enlarged by the sector k), whole on colour and weak.  The three families: Q in one class, u in one, e in one (they mix); every other kind balanced class by class.
PATH: scan output that contains the string, for example the first block of data/build_pure53.txt
rules PATH : the complete list, condition by condition
world PATH : for each different rule, D = 0 with the neutral fields of class 0 only, the forces left, and the pairs that never get a mass
lepton PATH : the U(1) that contains the lepton rule: charges, anomalies, length, extras that stay chiral; first-order partner of the Higgs of the top
"""
import collections
import sys
import time
import warnings

import build_pure53 as B
import numpy as np
import sixth_lattices_tests as T
from sixth_susy_parity import coordinates, species
from sixth_susy_vacuum import Vac

C = collections.Counter
KIND = {("(3,2)", 1.): ("Q", 1), ("(3,1)", 4.): ("u", -1), ("(3,1)", -2.): ("d", -1), ("(1,2)", 3.): ("H", -1), ("(1,1)", 6.): ("e", 1)}


def load(path):
    warnings.filterwarnings("ignore")
    B.install()
    return T.model("x", next(r for r in T.read(path) if r["V"] == (29, 90, 254, 0, 445) and r["up"]))


def kernel(A, r):
    """basis of the vectors z in F3^r with A z = 0"""
    A, piv, k = A.copy() % 3, [], 0
    for c in range(r):
        i = next((i for i in range(k, len(A)) if A[i, c]), None)
        if i is None:
            continue
        A[[k, i]] = A[[i, k]]
        A[k] = A[k] * A[k, c] % 3
        for j in range(len(A)):
            if j != k and A[j, c]:
                A[j] = (A[j] - A[j, c] * A[k]) % 3
        piv.append(c)
        k += 1
        if k == len(A):
            break
    out = []
    for c in [c for c in range(r) if c not in piv]:
        z = np.zeros(r, int)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = -A[i, c] % 3
        out.append(z)
    return np.array(out).reshape(-1, r)


def lattice(M):
    """charges of all the fields as whole numbers; colour and weak roots; the sector added if it is not already a function of the charges"""
    S = np.vstack([M.c, M.w])
    _, f = coordinates(M.P, S)
    X, G = f(M.P), f(S)
    K = kernel(X, X.shape[1])
    assert len(K) == 0
    k = np.asarray(M.K).reshape(-1, 1) % 3
    rk = lambda A: A.shape[1] - len(kernel(A, A.shape[1]))              # noqa: E731
    if rk(np.hstack([X, k])) > rk(X):
        print("the sector modulo 3 is not a function of the charges: added")
        X, G = np.hstack([X, k]), np.hstack([G, np.zeros((len(G), 1), int)])
    return X, G


def rules(path, chunk=20000):
    t0, M = time.time(), load(path)
    X, G = lattice(M)
    r, a = X.shape[1], M.at
    print("lattice rank", r, "; rules whole on colour and weak: 3^", len(kernel(G, r)))
    same = [X[I] - X[I[0]] for I in (a["Q+"], a["u"], a["e"])]
    K = kernel(np.vstack([G, *same]), r)
    n = len(K)
    print("with one class for the three Q, one for the three u, one for the three e: 3^", n)
    KX, S = (K @ X.T % 3).astype(np.float32), species(M)
    pw, good, c = 3**np.arange(n), [], C()
    for s in range(0, 3**n, chunk):
        m = np.arange(s, min(s + chunk, 3**n))
        Z = (m[:, None] // pw % 3).astype(np.float32)
        ok, fam = np.ones(len(m), bool), {}
        cl = lambda U, i: np.rint(Z[i] @ KX[:, U]).astype(np.int64) % 3  # noqa: E731, B023
        c["all"] += len(m)
        for nm, y, I, J in sorted(S, key=lambda t: (t[0], t[1]) not in KIND):
            i = np.flatnonzero(ok)
            if not len(i):
                break
            x, z = cl(I, i), cl(J, i)
            net = np.stack([(x == q).sum(1) - (-z % 3 == q).sum(1) for q in range(3)], 1)
            k, sg = KIND.get((nm, y), ("", 0))
            t = (np.sort(np.abs(net), 1) == ([0, 0, 3] if k else [0, 0, 0])).all(1)
            if nm == "(1,2)" and y == 0:                                 # its own mirrors
                t = np.ones(len(i), bool)
            if k:
                fam[k] = np.full(len(m), -9)
                fam[k][i] = np.abs(net).argmax(1) * sg % 3
            ok[i[~t]] = False
            c[f"after {nm} {y:g}"] += int(ok.sum())
        i = np.flatnonzero(ok)
        if len(i):
            q, u, d, l, e = (fam[k][i] for k in "QudHe")
            hu = -(q + u) % 3
            t = ((q + d - hu) % 3 == 0) & ((l + e - hu) % 3 == 0)
            c["masses of the three kinds"] += int(t.sum())
            H, D = cl(a["Hu-"], i), cl(a["L+"], i)
            t &= (H == hu[:, None]).any(1) & (D == (-hu % 3)[:, None]).any(1)
            c["and both Higgs"] += int(t.sum())
            for j in np.flatnonzero(t):
                h, ll = int(hu[j]) % 3, int(l[j]) % 3                      # the centre of colour does not touch them
                good.append((np.rint(Z[i[j]] @ K).astype(int) % 3, int(q[j]), h, ll))
    print("counts", dict(c), round(time.time() - t0), "s")
    return M, X, good


class Zero(Vac):
    """vacuum with the neutral fields of class 0 only"""

    def __init__(self, M, x):
        at = M.at["N"]
        M.at["N"] = at[x[at] == 0]
        try:
            super().__init__(M, ())
        finally:
            M.at["N"] = at


def different(M, X, good):
    """one rule for each set of classes, up to sign and the centre of colour: Q in class 0"""
    c3 = (np.round(3 * (M.P @ (2 * M.c[0] + M.c[1]) / 3)).astype(int)) % 3       # the centre of colour on every field
    q0 = c3[M.at["Q+"][0]]
    out = {}
    for z, q, h, l in good:
        x = X @ z % 3
        x = (x - q * q0 * c3) % 3
        assert (x[M.at["Q+"]] == 0).all()
        key = min(x.tobytes(), (-x % 3).tobytes())
        if x.any() and key not in out:
            out[key] = x, h, l
    return list(out.values())


def lost(v, x):
    """pairs never massive with the fields on, class by class: (name, 6Y, copies, mirrors, never massive)"""
    P, y6, out = v.M.P, np.round(6 * v.M.P @ v.M.Y, 2) + 0., []
    c, w = np.round(P @ v.M.c.T).astype(int), np.round(P @ v.M.w[0]).astype(int)
    for nm, a, b, ws in (("(3,2)", (1, 0), (-1, 0), 1), ("(3,1)", (1, 0), (-1, 0), 0), ("(1,2)", (0, 0), (0, 0), 1), ("(1,1)", (0, 0), (0, 0), 0)):
        I, J = np.flatnonzero((c == a).all(1) & (w == ws)), np.flatnonzero((c == b).all(1) & (w == -ws))
        for y in sorted({*y6[I], *(-y6[J])}):
            if nm == "(1,1)" and y <= 0 or nm == "(1,2)" and y < 0:
                continue
            U, D = I[abs(y6[I] - y) < .02], J[abs(y6[J] + y) < .02]
            m = v.match(v.table(U, D))
            out.append((nm, float(y), len(U), len(D), min(len(U), len(D)) - m))
    return out


def world(path):
    M, X, good = rules(path)
    a, P = M.at, M.P
    N = a["N"]
    R = different(M, X, good)
    print("different rules, up to sign and centre of colour:", len(R))
    so8 = [s for n, s in M.al if n == "D4"]
    for x, h, l in sorted(R, key=lambda t: (t[2] == 0, -(t[0][N] == 0).sum())):
        print("RULE  class of H_u", h, "of L", l, "| classes 0, 1, 2 of the neutral fields", np.bincount(x[N], minlength=3).tolist(), "by sector", {int(k): np.bincount(x[N][M.K[N] == k], minlength=3).tolist() for k in sorted(set(M.K[N]))})
        print("   classes", {k: np.bincount(x[a[k]], minlength=3).tolist() for k in ("Q+", "u", "d", "~d", "e", "L-", "Hu-")})
        v = Zero(M, x)
        if not v.solvable():
            print("   D = 0 has no solution")
            continue
        v.prepare()
        S = np.vstack([M.c, M.w, M.Y[None], v.p[v.i], *so8])
        print("   D = 0: kinds on", len(v.i), "of", len(v.p), "| forces left besides ours and SO(8):", 22 - int(np.linalg.matrix_rank(S, tol=1e-6)))
        print("   pairs (copies, mirrors, never massive)", [t[:4] + (t[4],) for t in lost(v, x)])
        full = np.linalg.svd(np.vstack([M.g, P]), full_matrices=False)[2][:22]
        for t in np.linalg.svd(S @ full.T)[2][np.linalg.matrix_rank(S, tol=1e-6):] @ full:
            q = P @ t
            q = q - q[a["Q+"][0]] / (P[a["Q+"][0]] @ M.Y) * (P @ M.Y)     # hypercharge added: Q has 0
            q = q / np.abs(q[np.abs(q) > 1e-6]).min()
            show = lambda I: dict(sorted(C((np.round(q[I], 3) + 0.).tolist()).items()))  # noqa: E731, B023
            print("   the U(1) left, Q at 0:", {k: show(a[k]) for k in ("Q+", "u", "d", "~d", "e", "L-", "Hu-", "N")}, "| others", show(np.setdiff1d(np.arange(len(P)), np.concatenate([a[k] for k in a]))), "trace", round(float(q.sum()), 6), "cubic", round(float((q**3).sum()), 4))
            print("      kinetic size", round(float(t @ t), 4), "Q left", show(a["Q-"]))
    return M, X, R


def lepton(path):
    """The lepton force of the only useful rule: whole charges, anomalies one by one, chiral extras, and the partner of the Higgs of the top at first order"""
    M, X, good = rules(path)
    a, P, y = M.at, M.P, 6 * M.P @ M.Y
    N = a["N"]
    x = next(t[0] for t in different(M, X, good) if t[2])
    v = Zero(M, x).prepare()
    S = np.vstack([M.c, M.w, M.Y[None], v.p[v.i], *[s for n, s in M.al if n == "D4"]])
    full = np.linalg.svd(np.vstack([M.g, P]), full_matrices=False)[2][:22]
    t = np.linalg.svd(S @ full.T)[2][-1] @ full
    t = t - (P[a["Q+"][0]] @ t) / (P[a["Q+"][0]] @ M.Y) * M.Y
    t = t * np.sign(P[a["e"][0]] @ t)
    t = -t / np.abs(P[a["e"][0]] @ t)                                     # L = 1 on the doublets L, -1 on e
    L = P @ t
    c, w = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int)
    print("L on Q u d ~d e L Hu N", {k: dict(C(np.round(L[a[k]], 3).tolist())) for k in ("Q+", "u", "d", "~d", "e", "L-", "Hu-", "N")})
    tr, dw = (c == (1, 0)).all(1) | (c == (-1, 0)).all(1), w == 1
    fam = np.concatenate([a["e"], np.flatnonzero((c == 0).all(1) & (w != 0) & (np.abs(np.abs(y) - 3) < .02)), N])
    print("anomaly of L with colour", round(float(L[tr].sum()), 6), "with weak", round(float(L[dw].sum()), 6), "of which L, H_u, H_d", round(float(L[a["L-"]].sum() + L[a["Hu-"]].sum()), 3), "| L Y Y", round(float((L * y**2).sum()), 4), "L L Y", round(float((L * L * y).sum()), 4), "L^3", round(float((L**3).sum()), 4), "trace", round(float(L.sum()), 6))
    rest = np.setdiff1d(np.arange(len(P)), fam)
    rest = rest[(c[rest] == 0).all(1) & (w[rest] >= 0)]
    print("colourless extras (weak, 6Y, L)", {k: n for k, n in sorted(C(zip(w[rest].tolist(), (np.round(y[rest], 2) + 0.).tolist(), (np.round(L[rest], 2) + 0.).tolist(), strict=True)).items())})
    print("coloured extras (6Y, L)", dict(C(zip((np.round(y[(c == (1, 0)).all(1) & (w == 0)], 2) + 0.).tolist(), (np.round(L[(c == (1, 0)).all(1) & (w == 0)], 2) + 0.).tolist(), strict=True))))
    print("size: L.L", round(float(t @ t), 4), "Y.Y", round(float(M.Y @ M.Y), 4), "L.Y", round(float(t @ M.Y), 4), "trace of L", round(float(L.sum()), 6))
    # first order
    up = M.cubic(a["Q+"], a["u"], a["Hu-"])
    print("up terms Q u H_u", [(int(a["Q+"][i]), int(a["u"][j]), int(a["Hu-"][h])) for i, j, h in up])
    top = {int(h) for *_, h in up}
    print("first-order masses of the Higgs of the top", [(int(a["Hu-"][i]), int(a["L+"][j]), int(N[k])) for i, j, k in M.cubic(a["Hu-"], a["L+"], N) if int(i) in top])
    print("down terms at first order", len(M.cubic(a["Q-"], a["d"], a["L+"])), "| lepton", len(M.cubic(a["e"], a["L-"], a["L+"])), "| L H_u N at first order, by L of the doublet and of N", dict(C((round(float(L[a["L+"][j]]), 1), round(float(L[N[k]]), 1)) for _, j, k in M.cubic(a["Hu-"], a["L+"], N))))
    H, D = [a["Hu-"][h] for h in sorted(top)], [j for j in a["L+"] if x[j] == 0]
    out = np.eye(P.shape[1]) - np.linalg.pinv(np.vstack([M.c, M.w])) @ np.vstack([M.c, M.w])
    q = sorted({int(a["Q+"][i]) for i, *_ in up})
    ok = lambda *I: v.ok(P[list(I)].sum(0) @ out)                         # noqa: E731
    print("inside the rule, all orders: partner H_d with a mass with the H_u of the top", sum(any(ok(h, j) for h in H) for j in D), "of", len(D), "; of these with Q of the top and some d", sum(any(ok(h, j) for h in H) and any(ok(z, d, j) for z in q for d in a["d"]) for j in D))


if __name__ == "__main__":
    dict(rules=rules, world=world, lepton=lepton)[sys.argv[1]](*sys.argv[2:])
