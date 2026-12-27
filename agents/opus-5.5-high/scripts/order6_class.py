# ruff: noqa: E501, E741
r"""Which exact symmetries (half turn of a plane) x (gauge element) with W -> -W give one class for each kind of matter and pair every extra state? (task order6)

A state has class c + h(p) mod Z, h a homomorphism of the charge lattice into Z4 (or Z8); W has class 2 (or 4).  h kills the colour and weak roots.
Every kind T of Standard Model charge must satisfy, class by class,  N_T(r) - N_Tbar(t - r) - (roots of kind T and class r, eaten) = light(r):
3 at one class for Q, u, d, L, e; one pair Hu, Hd in the doublets; 0 for every other charge.  This is necessary for masses from W at a vacuum neutral under the symmetry.
solve(): complete search by columns of a triangular basis of the charge lattice.
"""

import numpy as np
from order6_full import embed, gauge_roots, hyper, netto, table

KIND = {(1, 0, 1, 1): "Q", (0, 1, 0, -4): "u", (0, 1, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}


def prepare(w, info, c, S, j):
    """Rows of highest weights: kind (p, q, l, 6Y), weight (integers, 2 w), class c, multiplicity (roots: -1, class 0)."""
    a1, a2, b, _ = embed()
    z = np.zeros(8)
    T = np.array([np.r_[x, z] for x in (a1, a2, b)])
    Y = np.r_[hyper(j), z]
    flip = netto(table(w, info, hyper(j)))[1, 0, 1, 1] < 0
    rows = []
    r = 6 * gauge_roots(S)
    for x, k, m in [*zip(w, c.tolist(), (info[:, 2] * info[:, 6]).tolist(), strict=True), *((v, 0, -1) for v in r)]:
        p, q, l = np.rint(T @ x / 6).astype(int).tolist()
        y = round(x @ Y)
        if min(p, q, l) < 0:
            continue
        if flip:
            p, q, y = q, p, -y
        if (p, q, l, y) == (0, 0, 0, 0) or (m < 0 and ((p, q, l) in ((1, 1, 0), (0, 0, 2)) and y == 0)):
            continue
        rows.append(((p, q, l, y), tuple(np.rint(2 * x).astype(int).tolist()), k, m))
    sing = [(tuple(np.rint(2 * x).astype(int).tolist()), k, i) for i, (x, k) in enumerate(zip(w, c.tolist(), strict=True)) if (np.abs(T @ x) < 1e-6).all() and abs(x @ Y) < 1e-6]
    base = [tuple(np.rint(12 * x).astype(int).tolist()) for x in T]
    return rows, sing, base


def echelon(K):
    """Unimodular column operations: K U lower echelon; returns K U (python ints)."""
    K = [list(map(int, r)) for r in K]
    n = len(K[0])
    col = 0
    for row in range(len(K)):
        if col == n:
            break
        while True:
            nz = [j for j in range(col, n) if K[row][j]]
            if len(nz) <= 1:
                break
            j0 = min(nz, key=lambda j: abs(K[row][j]))
            for j in nz:
                if j != j0:
                    f = K[row][j] // K[row][j0]
                    for r in K:
                        r[j] -= f * r[j0]
        if nz:
            j0 = nz[0]
            for r in K:
                r[col], r[j0] = r[j0], r[col]
            col += 1
    return np.array(K, dtype=object)


def coordinates(vectors):
    """Integer coordinates of the vectors on a basis of the lattice they span (exact)."""
    import sympy
    from sympy.matrices.normalforms import hermite_normal_form
    A = sympy.Matrix(np.array(vectors).tolist())
    piv = A.T.rref()[1] if A.rows < 40 else None
    if piv is None:
        piv, M = [], np.zeros((0, A.cols))
        for i, v in enumerate(vectors):
            if np.linalg.matrix_rank(np.r_[M, [v]]) > len(piv):
                piv.append(i)
                M = np.r_[M, [v]]
    r = len(piv)
    F = np.array(vectors)[list(piv)].astype(float)
    X = np.linalg.lstsq(F.T, np.array(vectors).T.astype(float), rcond=None)[0].T
    den = next(d for d in range(1, 100000) if np.abs(X * d - np.rint(X * d)).max() < 1e-6)
    X = np.rint(X * den).astype(int)
    H = np.array(hermite_normal_form(sympy.Matrix(np.unique(X, axis=0).T.tolist()))).astype(int)   # columns = basis
    C = np.linalg.solve(H.astype(float), X.T.astype(float)).T
    assert np.abs(C - np.rint(C)).max() < 1e-6 and H.shape == (r, r)
    return np.rint(C).astype(int)


def solve(rows, sing, base, mod=4, cap=4_000_000, e_last=False):
    """All homomorphisms h (as classes of the singlets) that pass; returns list of dicts."""
    t = mod // 2
    scale = mod // 4
    kinds = sorted({r[0] for r in rows}, key=lambda k: ({"Q": 0, "u": 1, "e": 9 if e_last else 2, "d": 3, "L": 4}.get(KIND.get(k) or KIND.get((k[1], k[0], k[2], -k[3])), 5), sum(1 for r in rows if r[0] == k)))
    pairs, seen = [], set()
    for k in kinds:
        cc = (k[1], k[0], k[2], -k[3])
        if k in seen:
            continue
        seen |= {k, cc}
        pairs.append(k if k in KIND or cc not in KIND else cc)
    order = {}
    for i, k in enumerate(pairs):
        order[k] = order[k[1], k[0], k[2], -k[3]] = i
    rows = sorted(rows, key=lambda r: order[r[0]])
    vec = [*base, *(r[1] for r in rows), *(s[0] for s in sing)]
    K = echelon(coordinates(vec))
    n = K.shape[1]
    K = np.array(K % mod, dtype=np.int64)
    # echelon must be redone modulo mod: rows of the base first
    last = [max([j for j in range(n) if K[i, j]], default=-1) + 1 for i in range(len(vec))]
    G = np.zeros((1, 0), np.int64)
    stats = []

    def grow(G, m):
        while G.shape[1] < m:
            G = np.c_[np.repeat(G, mod, 0), np.tile(np.arange(mod), len(G))]
            assert len(G) <= cap, ("frontier", len(G))
        return G

    for i in range(len(base)):
        G = grow(G, last[i])
        G = G[(G @ K[i, :G.shape[1]]) % mod == 0]
    cls, prev = {}, 1
    for ip, k in enumerate(pairs):
        cc = (k[1], k[0], k[2], -k[3])
        idx = [len(base) + a for a, r in enumerate(rows) if order[r[0]] == ip]
        need = max(last[i] for i in idx)
        G2 = grow(G, max(need, G.shape[1])) if len(G) * mod ** max(0, need - G.shape[1]) <= cap else None
        if G2 is None:
            raise RuntimeError(("frontier", len(G), need - G.shape[1], k))
        G = G2
        D = np.zeros((len(G), mod), np.int64)
        for i in idx:
            r = rows[i - len(base)]
            v = (scale * r[2] + G @ K[i, :G.shape[1]]) % mod
            if r[0] == k and k != cc:
                np.add.at(D, (np.arange(len(G)), v), r[3])
            elif k != cc:
                np.add.at(D, (np.arange(len(G)), (t - v) % mod), -r[3])
            else:                                                     # self-conjugate charge: compare r and t - r
                np.add.at(D, (np.arange(len(G)), v), r[3])
                np.add.at(D, (np.arange(len(G)), (t - v) % mod), -r[3])
        kind = KIND.get(k)
        if kind in ("Q", "u", "d", "e"):
            ok = (np.sort(D, 1) == np.array([0] * (mod - 1) + [3])).all(1)
            cl = {kind: D.argmax(1)}
            if kind == "e" and e_last:
                ok &= cl["e"] == (t - cls["L"] - cls["Hd"]) % mod
        elif kind == "L" and e_last:                                  # the lepton class is read from the doublets
            q, u, d = (cls[x] for x in "Qud")
            hu, hd = (t - q - u) % mod, (t - q - d) % mod
            ok, l = np.zeros(len(G), bool), np.zeros(len(G), np.int64)
            a = np.arange(len(G))
            for x in range(mod):
                W = np.zeros_like(D)
                W[:, x] += 3
                np.add.at(W, (a, hd), 1)
                np.add.at(W, (a, (t - hu) % mod), -1)
                g = (W == D).all(1) & ((2 * x + 2 * hu) % mod == t)
                ok |= g
                l[g] = x
            cl = {"L": l, "Hu": hu, "Hd": hd}
        elif kind == "L":
            q, u, d, e = (cls[x] for x in "Qude")
            hu, hd = (t - q - u) % mod, (t - q - d) % mod
            l = (t - e - hd) % mod
            W = np.zeros_like(D)
            a = np.arange(len(G))
            np.add.at(W, (a, l), 3)
            np.add.at(W, (a, hd), 1)
            np.add.at(W, (a, (t - hu) % mod), -1)
            ok = (W == D).all(1) & ((2 * l + 2 * hu) % mod == t)
            cl = {"L": l, "Hu": hu, "Hd": hd}
        else:
            ok, cl = (D == 0).all(1), {}
        keep = np.nonzero(ok)[0]
        ncls = {}
        src = None
        stats.append((kind or k, len(G), len(keep)))
        # parents: classes found earlier must follow the frontier
        if cls:
            f = len(G) // max(1, prev)
            src = keep // f
            ncls = {x: v[src] for x, v in cls.items()}
        ncls.update({x: v[keep] for x, v in cl.items()})
        cls = ncls
        G = G[keep]
        prev = len(G)
        if not len(G):
            return [], stats
        # the classes used by the next kind need repetition when the frontier grows
        nxt = pairs[ip + 1] if ip + 1 < len(pairs) else None
        if nxt is not None:
            need = max(last[len(base) + a] for a, r in enumerate(rows) if order[r[0]] == ip + 1)
            g = mod ** max(0, need - G.shape[1])
            if len(G) * g > cap:
                raise RuntimeError(("frontier", len(G), g, nxt, stats))
            G = grow(G, max(need, G.shape[1]))
            cls = {x: np.repeat(v, g) for x, v in cls.items()}
            prev = len(G)
    ks = K[len(base) + len(rows):]
    return {"G": G, "cls": cls, "Ks": ks, "sing": sing, "scale": scale, "mod": mod}, stats


def solve_free(w, info, c, S, mod=4, cap=6_000_000):
    """The same test with the hypercharge unknown: only colour and weak numbers are used, so it is a weaker (necessary) condition.
    Q: 3 at one class q;  antitriplets: 3 at u and 3 at d;  doublets, compared with their own partners: L, Hu, Hd with
    u = t - q - hu, d = t - q - hd, hu + hd = 0 and 2 l + 2 hu = t.  Returns the passing homomorphisms and the numbers left after each kind."""
    t, scale = mod // 2, mod // 4
    a1, a2, b, _ = embed()
    T = np.array([np.r_[x, np.zeros(8)] for x in (a1, a2, b)])
    rows = {"Q": [], "3": [], "2": []}
    r = 6 * gauge_roots(S)
    netq = 0
    for x, k, m in [*zip(w, c.tolist(), (info[:, 2] * info[:, 6]).tolist(), strict=True), *((v, 0, -1) for v in r)]:
        g = tuple(np.rint(T @ x / 6).astype(int).tolist())
        if min(g) < 0:
            continue
        kd = {(1, 0, 1): ("Q", 1), (0, 1, 1): ("Q", -1), (0, 1, 0): ("3", 1), (1, 0, 0): ("3", -1), (0, 0, 1): ("2", 1)}.get(g)
        if kd:
            netq += m * kd[1] * (kd[0] == "Q")
            rows[kd[0]].append((tuple(np.rint(2 * x).astype(int).tolist()), k, m, kd[1]))
    sg = 1 if netq > 0 else -1
    sing = [(tuple(np.rint(2 * x).astype(int).tolist()), k) for x, k in zip(w, c.tolist(), strict=True) if (np.abs(T @ x) < 1e-6).all()]
    base = [tuple(np.rint(12 * x).astype(int).tolist()) for x in T]
    allr = [*rows["Q"], *rows["3"], *rows["2"]]
    K = echelon(coordinates([*base, *(x[0] for x in allr), *(s[0] for s in sing)]))
    n = K.shape[1]
    K = np.array(K % mod, dtype=np.int64)
    last = [max([j for j in range(n) if K[i, j]], default=-1) + 1 for i in range(len(K))]

    def grow(G, m):
        while G.shape[1] < m:
            if len(G) * mod > cap:
                raise RuntimeError(("frontier", len(G)))
            G = np.c_[np.repeat(G, mod, 0), np.tile(np.arange(mod), len(G))]
        return G

    G = np.zeros((1, 0), np.int64)
    for i in range(3):
        G = grow(G, last[i])
        G = G[(G @ K[i, :G.shape[1]]) % mod == 0]
    stats, i0 = [], 3

    def val(G, i, k):
        return (scale * k + G @ K[i, :G.shape[1]]) % mod

    combos = [(q, hu) for q in range(mod) for hu in range(mod)]
    for kd in ("Q", "3", "2"):
        idx = range(i0, i0 + len(rows[kd]))
        G = grow(G, max([last[i] for i in idx], default=0))
        D = np.zeros((len(G), mod), np.int64)
        for i, (_, k, m, s) in zip(idx, rows[kd], strict=True):
            v = val(G, i, k)
            if kd == "2":
                np.add.at(D, (np.arange(len(G)), v), m)
                np.add.at(D, (np.arange(len(G)), (t - v) % mod), -m)
            elif s * sg > 0:
                np.add.at(D, (np.arange(len(G)), v), m)
            else:
                np.add.at(D, (np.arange(len(G)), (t - v) % mod), -m)
        ok = np.zeros(len(G), bool)
        e = np.eye(mod, dtype=int)
        if kd == "Q":
            ok = (np.sort(D, 1) == [0] * (mod - 1) + [3]).all(1)
        else:
            q = classes_q(G, K, rows["Q"], scale, mod, t, sg)
            for qq, hu in combos:
                if kd == "3":
                    W = 3 * e[(t - qq - hu) % mod] + 3 * e[(t - qq + hu) % mod]
                    ok |= (q == qq) & (D == W).all(1)
                else:
                    for l in range(mod):
                        if (2 * l + 2 * hu) % mod == t:
                            W = sum(x * (e[y % mod] - e[(t - y) % mod]) for x, y in ((3, l), (1, hu), (1, -hu)))
                            ok |= (D == W).all(1)
        stats.append((kd, len(G), int(ok.sum())))
        G = G[ok]
        i0 += len(rows[kd])
        if not len(G):
            return None, stats
    return {"G": G, "Ks": K[i0:], "sing": sing, "K": K, "rows": rows, "sign": sg}, stats


def classes_q(G, K, rq, scale, mod, t, sg):
    """Class of the three light Q of every homomorphism (the class with 3 left)."""
    D = np.zeros((len(G), mod), np.int64)
    for i, (_, k, m, s) in enumerate(rq, 3):
        v = (scale * k + G @ K[i, :G.shape[1]]) % mod
        np.add.at(D, (np.arange(len(G)), v if s * sg > 0 else (t - v) % mod), m if s * sg > 0 else -m)
    return D.argmax(1)
