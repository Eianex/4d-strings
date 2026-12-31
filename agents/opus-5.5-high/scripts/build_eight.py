# ruff: noqa: B007, B023, E501, E731, E741, N803, N806, UP031
r"""build-eight: charges, D = 0, parities and least orders of a string of build_noexo_string.py with SU(8) kept whole (report build-eight.md)

A term of n fields is allowed by charges when sum p = 0, sum a = 0 mod 6, sum b = 0 mod 2 and every plane has a whole number, at least one, of units of H momentum.  Lower bound of the true order.
"""
import collections
import itertools
import sys

import build_noexo_string as B
import numpy as np
from scipy.optimize import linprog

C = collections.Counter


class Model:
    def __init__(self, s, reading):
        self.s, (self.a1, self.a2, self.x, self.c) = s, reading
        self.net = 0
        self.S = np.array(reading)
        self.G8 = next(r for n, r, w in s.G if n == "A7" and w == 2)
        self.pp = np.round(s.p * 72).astype(int)
        P = s.p
        l = np.round(P @ self.S.T).astype(int)                          # labels (a1, a2, x, c)
        self.l, h8 = l, (np.abs(P @ self.G8.T) > 1e-6).any(1)
        # weights e_i + e_j of the ten, -e_i of the antifive, in labels; one component of each kind, and the others needed by the products
        e = np.array([(1, 0, 0, 0), (-1, 1, 0, 0), (0, -1, 1, 0), (0, 0, -1, 1), (0, 0, 0, -1)])
        kinds = {"Q": e[0] + e[3], "u": e[1] + e[2], "e": e[3] + e[4], "d": -e[0], "L": -e[4], "Q2": e[1] + e[4], "Q3": e[2] + e[3], "u2": e[0] + e[1], "u3": e[0] + e[2], "d2": -e[1], "d3": -e[2], "L4": -e[3], "~d3": e[2]}
        kinds |= {"~" + k: -kinds[k] for k in "QueL"} | {"~d": e[0], "N": 0 * e[0]}
        self.at = {k: np.flatnonzero((l == np.array(v)).all(1) & ~h8 & (s.b == 0)) for k, v in kinds.items()}
        n = {k: len(v) for k, v in self.at.items()}
        if n["Q"] - n["~Q"] == -3:
            raise ValueError("mirror")
        self.n = n
        self.t = P.sum(0)
        self.q = np.c_[self.pp, s.a * 0]

    def flat(self, on, need=()):
        """fields of 'on' that can be on together with D = 0 and the charge of one loop"""
        on = np.array(on)
        P, m = self.s.p[on], len(on)
        r = linprog(np.r_[np.zeros(m), -np.ones(m), 0], A_ub=np.hstack([-np.eye(m), np.eye(m), np.zeros((m, 1))]), b_ub=np.zeros(m), A_eq=np.hstack([P.T, np.zeros((33, m)), self.t[:, None]]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m + [(1e-3, None)], method="highs")
        return on[r.x[m:2 * m] > .5] if r.status == 0 else on[:0]


def loop_size(M, on):
    """least possible size of the largest value: the one-loop term of the anomalous charge, sum n p = -t with x^2 = g^2 M_P^2 / (192 pi^2 M_s^2) n.  Returns n (0 when there is no anomalous charge)"""
    if (M.t**2).sum() < 1e-6:
        return 0.
    P, m = M.s.p[on], len(on)
    r = linprog(np.r_[np.zeros(m), 1], A_ub=np.c_[np.eye(m), -np.ones(m)], b_ub=np.zeros(m), A_eq=np.c_[P.T, np.zeros(33)], b_eq=-M.t, bounds=[(0, None)] * (m + 1), method="highs")
    return r.fun if r.status == 0 else 1e9


class Terms:
    """least number of neutral values in front of a product"""
    def __init__(self, M, on, most=4):
        s = M.s
        self.lab, self.most = np.c_[M.pp, s.a, s.b, np.round(6 * s.h)].astype(np.int64), most
        rng = np.random.default_rng(1)
        self.w = rng.integers(1, 2**40, 33) * 2 + 1
        u = {self.key(self.lab[i]) + tuple(self.lab[i, -3:]): self.lab[i] for i in on}
        self.U = np.array(list(u.values()))
        self.T = [{self.key(0 * self.lab[0]): {(0, 0, 0)}}]
        last = np.zeros((1, 38), np.int64)
        for _ in range((most + 1) // 2):
            new = (last[:, None] + self.U[None]).reshape(-1, 38)
            new[:, 33] %= 6
            new[:, 34] %= 2
            new = np.unique(new, axis=0)
            d = collections.defaultdict(set)
            for x in new:
                d[self.key(x)].add(tuple(x[-3:]))
            self.T.append(d)
            last = new
        self.L = [np.zeros((1, 38), np.int64), self.U] + ([last] if most > 2 else [])
        self.memo = {}

    def key(self, x):
        return int(x[:33] @ self.w), int(x[33]) % 6, int(x[34]) % 2

    def least(self, *f):
        z = self.lab[list(f)].sum(0)
        k0 = z.tobytes()
        if k0 in self.memo:
            return self.memo[k0]
        out = 9
        for n in range(self.most + 1):
            i = min(n, (self.most + 1) // 2)
            j = n - i
            for y in self.L[j]:
                t = z + y
                hs = self.T[i].get(self.key(-t))
                if hs and any(all((t[35 + q] + h[q]) % 6 == 0 and t[35 + q] + h[q] >= 6 for q in range(3)) for h in hs):
                    out = n
                    break
            if out < 9:
                break
        self.memo[k0] = out
        return out


def load(path, *row):
    row = tuple(map(int, row))
    V, W = next((V, W) for _, r, V, W in B.rows(path) if r == row)
    s = B.String(V, W, row[3])
    return s, [tuple(np.sign(k[3][0]) * q for q in v) for k, v in s.readings().items() if abs(k[3][0]) == 3 and len(set(k[3])) == 1]


def orders(T, X, Y, *Z):
    return [[T.least(i, j, *Z) for j in Y] for i in X]


def look(path, *row):
    s, R = load(path, *row)
    for r in R:
        M = Model(s, r)
        print("counts", M.n, "net Q", M.n["Q"] - M.n["~Q"])
        on = M.flat(M.at["N"])
        k = np.linalg.matrix_rank(s.p[on], tol=1e-6) if len(on) else 0
        nu = [i for i in on if (np.abs(s.p[i] @ np.vstack([q for n, q, w in s.G if w == 1]).T) > 1e-6).any()]
        print("neutral", len(M.at["N"]), "on with D = 0", len(on), "of them breaking SU(4) x SU(2)_R", len(nu), "| rank", k, "of 11: forces left over", 11 - k)
        if not len(on):
            continue
        T = Terms(M, on)
        A = [i for i in range(len(s.p)) if s.b[i] == 0 and (np.abs(s.p[i] @ M.G8.T) > 1e-6).any()]
        F = np.flatnonzero(s.b == 1)
        hw = M.G8
        # 28 . 8bar . 8bar: all weights
        best = C()
        groups = collections.defaultdict(list)
        out = np.eye(33) - np.linalg.pinv(hw) @ hw
        kf = lambda i: (int(s.a[i]), *np.round(72 * s.p[i] @ out).astype(int).tolist())
        for i in A:
            groups[kf(i)].append(i)
        gf = collections.defaultdict(list)
        for i in F:
            gf[kf(i)].append(i)
        print("  28 (or conjugate): number of kinds", len(groups), [len(v) for v in groups.values()], "| eights", len(gf), [len(v) for v in gf.values()])
        for ia, (ka, va) in enumerate(groups.items()):
            i = va[0]
            for (f, vf), (g, vg) in itertools.combinations_with_replacement(list(enumerate(gf.values())), 2):
                m = 9
                for j in vf:
                    for l in vg:
                        if np.abs((s.p[i] + s.p[j] + s.p[l]) @ hw.T).max() < 1e-6:
                            m = min(m, T.least(i, j, l))
                if m < 9:
                    best[f"28 number {ia} (a = {ka[0]}) with eights {f} {g}: values in front", m] += 1
            for ib, vb in enumerate(groups.values()):
                if ib > ia:
                    m = min((T.least(i, j) for j in vb if np.abs((s.p[i] + s.p[j]) @ hw.T).max() < 1e-6), default=9)
                    if m < 9:
                        best[f"mass 28 {ia} with {ib}: values", m] += 1
        for k_, v in best.items():
            print("  ", *k_)
        for nm, (X, Y) in {"Q ~Q": ("Q", "~Q"), "u ~u": ("u", "~u"), "e ~e": ("e", "~e"), "d ~d": ("d", "~d"), "H_u L": ("~L", "L")}.items():
            print("  ", nm, orders(T, M.at[X], M.at[Y]))
        for nm, k3 in PROD.items():
            c = C(T.least(*f) for f in itertools.product(*[M.at[z] for z in k3]))
            print("  ", nm, dict(sorted(c.items())))


PROD = {"Q u H_u": ("Q", "u", "~L"), "Q d L": ("Q", "d", "L4"), "e L L": ("e", "L", "L4"), "u d d": ("u", "d2", "d3"), "Q Q ~d": ("Q", "Q2", "~d3"), "u e ~d": ("u", "e", "~d")}


def basis(rows):
    """integer basis (echelon) of the lattice generated by the rows"""
    R, out, col = [list(map(int, r)) for r in np.unique(rows, axis=0)], [], 0
    m = len(R[0])
    while col < m:
        P = [r for r in R if r[col]]
        R = [r for r in R if not r[col]]
        while len(P) > 1:
            P.sort(key=lambda r: abs(r[col]))
            q = P[0]
            new = []
            for r in P[1:]:
                k = r[col] // q[col]
                r = [x - k * y for x, y in zip(r, q, strict=True)]
                (new if r[col] else R).append(r)
            P = [q, *new]
            R = [list(x) for x in {tuple(r) for r in R} if any(x)]
        if P:
            out.append(P[0])
        col += 1
    return np.array(out, object)


def coords(b, rows):
    out = np.zeros((len(rows), len(b)), np.int64)
    r = np.array(rows, object).copy()
    for j, q in enumerate(b):
        c = next(i for i, x in enumerate(q) if x)
        k = np.array([x // q[c] for x in r[:, c]], object)
        r = r - k[:, None] * q[None]
        out[:, j] = k.astype(np.int64)
    assert not r.astype(np.int64).any()
    return out


def null2(A):
    """basis of the vectors z over F2 with A z = 0"""
    A = A.copy() % 2
    m, piv, r = A.shape[1], [], 0
    for c in range(m):
        k = next((i for i in range(r, len(A)) if A[i, c]), None)
        if k is None:
            continue
        A[[r, k]] = A[[k, r]]
        for i in np.flatnonzero(A[:, c]):
            if i != r:
                A[i] ^= A[r]
        piv.append(c)
        r += 1
    out = []
    for c in sorted(set(range(m)) - set(piv)):
        z = np.zeros(m, np.int64)
        z[c] = 1
        for i, p in enumerate(piv):
            z[p] = A[i, c]
        out.append(z)
    return np.array(out).reshape(-1, m)


def rules(M):
    """all order-two rules (parity of every field) that keep our forces (and leave SU(8) alone), have three odd net families and an even Higgs pair, and D = 0 with the even neutral fields; best rank kept"""
    s = M.s
    vis = np.flatnonzero((np.abs(s.p @ M.G8.T) < 1e-6).all(1))           # the eights and the 28 may take any phase: they never appear in the proton terms
    b = basis(M.pp[vis])
    c = np.zeros((len(s.p), len(b) + 1), np.int64)
    c[vis] = np.c_[coords(b, M.pp[vis]), s.a[vis]]
    roots = M.S[[0, 1, 3]]
    r = np.c_[coords(b, np.round(roots * 72).astype(int)), np.zeros((len(roots), 1), int)]
    Z = null2(r)
    lab, tried, out = c @ Z.T % 2, 0, {}
    n = len(Z)
    fam = [("Q", "~Q"), ("u", "~u"), ("e", "~e"), ("d", "~d"), ("L", "~L")]
    N = M.at["N"]
    for k in range(1, 2**n):
        odd = (lab @ ((k >> np.arange(n)) & 1) % 2).astype(bool)
        tried += 1
        if any(odd[M.at[x]].sum() - odd[M.at[y]].sum() != 3 for x, y in fam) or odd[M.at["~L"]].all():
            continue
        key = odd.tobytes()
        if key in out:
            continue
        on = M.flat(N[~odd[N]])
        rk = np.linalg.matrix_rank(s.p[on], tol=1e-6) if len(on) else 0
        out[key] = odd, on, rk
    return n, tried, list(out.values())


def leftover(M, on):
    """charges of our fields under the forces that the values leave, beyond ours and SU(8): families of each kind"""
    s = M.s
    known = np.vstack([M.S, M.G8, s.p[on]])
    x = np.linalg.svd(s.p @ (np.eye(33) - np.linalg.pinv(known) @ known), full_matrices=False)
    return x[2][x[1] > 1e-6]


def parity(path, *row):
    s, R = load(path, *row)
    for r in R:
        M = Model(s, r)
        n, tried, L = rules(M)
        print("generators", n, "rules tried", tried, "| three odd families and an even Higgs:", len(L), "| forces left over: rules", dict(sorted(C(int(11 - k) for *_, k in L).items())))
        best = max((k for *_, k in L), default=0)
        for odd, on, k in L:
            if k < best:
                continue
            T = Terms(M, on, 4)
            nu = [i for i in on if (np.abs(s.p[i] @ np.vstack([q for _, q, w in s.G if w == 1]).T) > 1e-6).any()]
            U = leftover(M, on) if k < 11 else np.zeros((0, 33))
            print(" rule: neutral on", len(on), "breaking SU(4) x SU(2)_R", len(nu))
            for u in U:
                q = s.p @ u
                q = q / min(np.abs(q[np.abs(q) > 1e-6]))
                print("   force left: charges", {z: sorted(np.round(q[M.at[z]][odd[M.at[z]]], 2).tolist()) for z in "QudeL"}, "even Higgs", np.round(q[M.at["~L"]][~odd[M.at["~L"]]], 2).tolist(), "mixed with SU(8)", round(float((q * (s.p @ M.G8[0])**2).sum()), 3), "trace", round(float(q.sum()), 3))
            for z in "QuedL":
                for par in (0, 1):
                    X, Y = [i for i in M.at[z] if odd[i] == par], [i for i in M.at["~" + z] if odd[i] == par]
                    if X and Y:
                        print("  ", z, "odd" if par else "even", len(X), "with", len(Y), orders(T, X, Y))


def nullp(A, m):
    """solutions z over Z/m (m prime) of A z = 0"""
    A, n, piv, r = A.copy() % m, A.shape[1], [], 0
    for c in range(n):
        k = next((i for i in range(r, len(A)) if A[i, c]), None)
        if k is None:
            continue
        A[[r, k]] = A[[k, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, m) % m
        for i in np.flatnonzero(A[:, c]):
            if i != r:
                A[i] = (A[i] - A[i, c] * A[r]) % m
        piv.append(c)
        r += 1
    out = []
    for c in sorted(set(range(n)) - set(piv)):
        z = np.zeros(n, np.int64)
        z[c] = 1
        for i, q in enumerate(piv):
            z[q] = -A[i, c] % m
        out.append(z)
    return np.array(out).reshape(-1, n)


def three(path, i, j, k, z, m="3", show="4"):
    """rules of order m (prime) with a pair that breaks SU(4) x SU(2)_R on: which dangerous products of the LIGHT families are allowed, and what D = 0 leaves"""
    m = int(m)
    s, R = load(path, i, j, k, z)
    PS = np.vstack([q for _, q, w in s.G if w == 1])
    for rd in R:
        M = Model(s, rd)
        vis = np.flatnonzero((np.abs(s.p @ M.G8.T) < 1e-6).all(1))
        b = basis(M.pp[vis])
        c = np.zeros((len(s.p), len(b) + 1), np.int64)
        c[vis] = np.c_[coords(b, M.pp[vis]), s.a[vis] * (m in (2, 3))]
        roots = np.c_[coords(b, np.round(M.S[[0, 1, 3]] * 72).astype(int)), np.zeros((3, 1), int)]
        N = M.at["N"]
        nu = [x for x in N if (np.abs(s.p[x] @ PS.T) > 1e-6).any()]
        bl = np.linalg.lstsq(M.S.T, np.eye(33), rcond=None)[0]           # noqa: F841
        # sign of B - L of the breaker: through the sum of its SU(4) partners, the visible charge outside SU(5)
        Pvis = np.linalg.pinv(PS) @ PS
        g = [x for x in nu]
        v0 = s.p[g[0]] @ Pvis
        up, dn = [x for x in g if s.p[x] @ Pvis @ v0 > 0], [x for x in g if s.p[x] @ Pvis @ v0 < 0]
        kinds, tot = ("Q", "u", "e", "d", "L"), C()
        seen = {}
        for x, y in itertools.product(up, dn):
            Z = nullp(np.vstack([roots, c[[x, y]]]), m)
            lab = c @ Z.T % m
            pw = m ** np.arange(len(Z))
            for q0 in range(0, m ** len(Z), 20000):
                q = np.arange(q0, min(q0 + 20000, m ** len(Z)))
                E = (q[:, None] // pw) % m
                net = {}
                for t in ("Q", "u", "e", "d", "L"):                      # a family needs net fields of one sign in every phase class of Q, u, e
                    A1, A2 = (E @ lab[M.at[t]].T) % m, (E @ lab[M.at["~" + t]].T) % m
                    net[t] = np.stack([(A1 == r).sum(1) - (A2 == (-r) % m).sum(1) for r in range(m)], 1)
                    g_ = (net[t] == 3).any(1) & (np.abs(net[t]).sum(1) == 3)   # the three families alike: an exact rule that tells two Q apart kills a mixing angle or a mass
                    E, q, net = E[g_], q[g_], {k: v[g_] for k, v in net.items()}
                if not len(q):
                    continue
                ok = np.ones(len(q), bool)
                pr = lambda *w, net=net, q=q: np.any([np.all([net[t][:, r] > 0 for t, r in zip(w, rs, strict=True)], axis=0) for rs in itertools.product(range(m), repeat=len(w)) if sum(rs) % m == 0] or [np.zeros(len(q), bool)], axis=0)
                U, QD, LE = pr("u", "d", "d"), pr("Q", "L", "d"), pr("L", "L", "e")
                tot["clean"] += len(q)
                tot["clean, u d d forbidden"] += int((~U).sum())
                tot["clean, u d d forbidden, and Q L d or L L e not"] += int((~U & (QD | LE)).sum())
                for h in np.flatnonzero(ok & ~U):
                    al = (E[h] @ lab.T) % m
                    on = N[al[N] == 0]
                    key = al[vis].tobytes()
                    if key in seen:
                        continue
                    seen[key] = al, on, bool(QD[h]), bool(LE[h]), {t: net[t][h].tolist() for t in kinds}
            tot["pairs"] += 1
        print(dict(tot), "distinct", len(seen), flush=True)
        res = C()
        keep = []
        for al, on, qd, le, net in seen.values():
            f = M.flat(on)
            rk = np.linalg.matrix_rank(s.p[f], tol=1e-6) if len(f) else 0
            br = len([x for x in f if x in nu])
            res[f"QLd {'yes' if qd else 'no'}, LLe {'yes' if le else 'no'}, breakers {'on' if br else 'off'}, forces left {11 - rk}"] += 1
            keep.append((11 - rk, br == 0, qd, -len(f), al, f, net))
        print("order", m, "breaking pairs", len(up), len(dn), "| rules that forbid u d d among light families:", len(seen))
        for a_, b_ in sorted(res.items()):
            print("  ", b_, a_)
        keep.sort(key=lambda w: w[:4])
        for w in keep[: int(show)]:
            print("   rule: left", w[0], "breakers on", not w[1], "QLd", w[2], "values on", -w[3], "net by phase", w[6])


def ladder(T, X, Y, most=4):
    """number of pairs that get a mass with at most n values, n = 0 ... most"""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    if not len(X) or not len(Y):
        return [0] * (most + 1)
    o = np.array(orders(T, X, Y))
    return [int((maximum_bipartite_matching(csr_matrix(o <= n)) >= 0).sum()) for n in range(most + 1)]


K0, MP, MS = 1.1e18, 2.4e18, 5e17
PAIR = {"QQ": (2, 4, 0), "RR": (2, 0, 4), "6": (1, 0, 0), "22": (0, 1, 1)}        # b of a pair (4,2,1) + cc, (4b,1,2) + cc, one sextet, one (1,2,2)


def fit(extra, weak=0, vmax=1e10, light=1, breaker=1, vmin=1e6):
    """one loop, on a grid of x (one size), v (SU(4) x SU(2)_R breaks) and y (1/alpha of SU(8) at the string, brake with C = 6).
    extra = {kind: number of pairs with a mass at n = 0 1 2 3 4 values, and never}.  Sorted by half the spread of the four 1/alpha at the string"""
    W, L = 2 * np.pi, np.log
    x, v, y = np.meshgrid(np.geomspace(1e-3, 1, 61), np.geomspace(vmin, vmax, 25), np.arange(4, 34, .25), indexing="ij")
    m = K0 * np.sqrt(y) * np.exp(-W * y / 6)
    lo, first = np.maximum(m, v), np.minimum(m, v)
    a = np.array([59.0, 29.57, 8.47])[:, None, None, None] - np.array([4.1, -19 / 6, -7])[:, None, None, None] / W * L(np.maximum(first, 91.2) / 91.2)
    a = a - np.array([6.6, 1, -3])[:, None, None, None] / W * np.where(v > m, L(lo / first), 0)
    p = np.array([a[2], a[1], (a[0] - .4 * a[2]) / .6])
    # between v and m: SU(4) x SU(2) x SU(2) without superpartners, one Higgs (1,2,2), one scalar (4,1,2)
    p = p - np.array([-44 / 3 + 4 + 1 / 3, -22 / 3 + 4 + 1 / 3, -22 / 3 + 4 + 1 / 3 + 2 / 3])[:, None, None, None] / W * np.where(v < m, L(lo / first), 0)
    base = np.array([-6., 0, 0]) + light * np.array(PAIR["22"]) + breaker * np.array(PAIR["RR"])
    p = p - base[:, None, None, None] / W * L(MS / lo)
    v8 = np.clip((2 * m * MP**2 / 6 / x) ** (1 / 3), lo, MS)
    p[1] -= weak / 2 * L(MS / v8) / W                                    # weak = number of loose fields that are weak doublets (of 32, in 16 doublets)
    p[2] -= (16 - weak) / 2 * L(MS / v8) / W
    for k, ns in extra.items():
        for n, c in enumerate(ns):
            if c:
                M = lo if n == len(ns) - 1 else np.maximum(x**n * MS, lo)
                p -= c * np.array(PAIR[k])[:, None, None, None] / W * L(MS / M)
    z = np.concatenate([p, y[None]])
    h = np.ptp(z, axis=0) / 2
    h[(z.min(0) < 1) | (m < 1e3)] = 99
    i = np.argsort(h.ravel())
    return [w for w in zip(*(q.ravel()[i] for q in (h, x, v, y, m, v8, *p)), strict=True) if w[0] < 99]


def low(path, *row, proton=True):
    """matter parity exact above v, SU(4) x SU(2)_R broken at v by a right sneutrino: masses of the extra pairs and the four forces"""
    best = []
    s, R = load(path, *row)
    for rd in R:
        M = Model(s, rd)
        weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
        _, _, Lr = rules(M)
        done = set()
        for odd, on, k in sorted(Lr, key=lambda w: (-w[2], -len(w[1]))):
            if k < 10:
                continue
            T = Terms(M, on, 4)
            P = lambda z, q, odd=odd, M=M: [i for i in M.at[z] if odd[i] == q]
            lad = {"QQ": ladder(T, P("Q", 1), P("~Q", 1)), "RR": ladder(T, P("u", 1), P("~u", 1)), "6": ladder(T, P("d", 0), P("~d", 0)), "22": ladder(T, P("~L", 0), P("L", 0))}
            tot = {"QQ": len(P("~Q", 1)), "RR": len(P("~u", 1)), "6": len(P("d", 0)), "22": len(P("~L", 0))}
            top = C(T.least(i, j, h) for i in P("Q", 1) for j in P("u", 1) for h in P("~L", 0))
            key = str(lad) + str(sorted(top.items()))
            if key in done:
                continue
            done.add(key)
            print("rule with", len(on), "values on; pairs with a mass by n = 0..4 values:", lad, "of", tot, "| Q u H", dict(sorted(top.items())))
            for keep in ("one (1,2,2) and one breaker pair light",):
                extra = {}
                for z, l in lad.items():
                    drop = {"RR": 1, "22": 1}.get(z, 0)
                    c = [l[0], *np.diff(l).tolist(), tot[z] - l[-1]]
                    for q in range(len(c) - 1, -1, -1):                  # the lightest ones are the Higgs and the breaker
                        t = min(drop, c[q])
                        c[q] -= t
                        drop -= t
                    extra[z] = c
                size = loop_size(M, on)
                b = [w for w in fit(extra, weak) if w[1] ** 2 >= 4 * np.pi / w[3] * (MP / MS) ** 2 / (192 * np.pi**2) * size]
                if not b:
                    print("   no size x meets the one-loop term")
                    continue
                best.append((b[0][0], weak, lad))
                print("  ", keep, "| best half spread %.2f at x %.3f, v %.1e, 1/alpha of the brake %.1f, superpartners %.1e, eights %.1e; 1/alpha of 4, L, R: %.1f %.1f %.1f" % b[0])
                if proton:
                    D, Db, od = P("d", 0), P("~d", 0), lambda z, P=P: P(z, 1)
                    d2 = {z: [i for i in M.at[z] if odd[i]] for z in ("Q2", "d2", "d3", "L4")}
                    d3 = {"~d3": [i for i in M.at["~d3"] if not odd[i]], "d3e": [i for i in M.at["d3"] if not odd[i]]}
                    print("   weak doublets among the eights", weak, "| extra triplets, least values in front: Q Q ~D", [min(T.least(i, j, h) for i in od("Q") for j in d2["Q2"]) for h in d3["~d3"]], "Q L D", [min(T.least(i, j, h) for i in od("Q") for j in d2["L4"]) for h in D], "u e ~D", [min(T.least(i, j, h) for i in od("u") for j in od("e")) for h in Db], "u d D", [min(T.least(i, j, h) for i in od("u") for j in d2["d2"]) for h in d3["d3e"]], "| D ~D", orders(T, D, Db))
                g = [w for w in b if w[0] < .5]
                if g:
                    print("   within 0.5:", len(g), "x", min(w[1] for w in g).round(3), max(w[1] for w in g).round(3), "v %.0e %.0e" % (min(w[2] for w in g), max(w[2] for w in g)), "superpartners %.0e %.0e" % (min(w[4] for w in g), max(w[4] for w in g)))
    return best


def others(path, first="0", last="999", secs="280"):
    """the same count on every string of the list with SU(4) x SU(2) x SU(2) in the first block"""
    import contextlib
    import io
    import time
    t0 = time.time()
    for q, (_, r, V, W) in enumerate(B.rows(path)):
        if not int(first) <= q < int(last):
            continue
        if time.time() - t0 > float(secs):
            print("stopped at", q)
            break
        s = B.String(V, W, r[3])
        f = sorted(n for n, _, w in s.G if w == 1)
        if "A7" not in [n for n, _, w in s.G if w == 2] or "D3" not in f or f.count("A1") < 2:
            continue
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                b = low(path, *r, proton=False)
        except (IndexError, ValueError) as e:
            print(q, r, V, "error", e, flush=True)
            continue
        b.sort(key=lambda w: w[0])
        print(q, r, V, "+".join(f), "strict half spread", [(round(w[0], 2), "weak eights", w[1], w[2]) for w in b[:1]] if b else "no order-two rule that leaves only one force", round(time.time() - t0), flush=True)


SMB = {"Q": (2, 3, .2), "u": (1, 0, 1.6), "e": (0, 0, 1.2), "d": (1, 0, .4), "L": (0, 1, .6)}         # b of a pair under colour, weak, hypercharge


def fit2(cnt, weak=0, brake=0, loop=0, late=None):
    """SU(4) x SU(2)_R breaks at x M_s with the parity whole.  cnt = {kind: pairs with a mass at n = 0 .. 4 values, never (weigh as the superpartners)}.
    Unknown: x and the 1/alpha of SU(8) at the string.  Sorted by half the spread of colour, weak, hypercharge and SU(8) at the string"""
    W, L = 2 * np.pi, np.log
    x, y = np.meshgrid(np.geomspace(1e-4, 1, 161) if late is None else np.geomspace(.1, 1, 41), np.arange(4, 34, .1 if late is None else .25), indexing="ij")
    m = np.maximum(K0 * np.sqrt(y) * np.exp(-W * y / 6) * x ** (brake / 6), 1e3)          # S^6 carries x^brake
    v = x * MS
    p = np.array([8.47, 29.57, 59.0])[:, None, None] - np.array([-7, -19 / 6, 4.1])[:, None, None] / W * L(m / 91.2) - np.array([-3, 1, 6.6])[:, None, None] / W * L(MS / m)
    v8 = np.clip((2 * m * MP**2 / 6 / x) ** (1 / 3), m, MS)
    if late is not None:                                                     # SU(4) x SU(2)_R breaks at a scale of its own, v = late x M_s; late = {kind: pairs whose mass needs one breaking value}
        v = v * late["v"]
        for z in "QuedL":
            for n, k in enumerate(late[z]):
                if k:
                    p -= k * np.array(SMB[z])[:, None, None] / W * L(MS / np.maximum(v * x ** (n - 1), m))
    p[1] -= weak / 2 * L(MS / v8) / W
    p[2] -= .6 * (16 - weak) / 2 * L(MS / v8) / W
    for z, c in cnt.items():
        for n, k in enumerate(c):
            if k:
                p -= k * np.array(SMB[z])[:, None, None] / W * L(MS / (m if n == 5 else np.maximum(x**n * MS, m)))
    # the nine broken forces (weight as the light ones above v): SU(4) x SU(2)_R gauge, minus colour and hypercharge gauge, plus the pair that is eaten and its partner
    d = np.array([-12 + 9 + 2, 0, .6 * -6 + .4 * -12 + .6 * 4 + .4 * 2 - 0]) - np.array([1, 0, .4])          # its colour triplet d is already in cnt
    p -= d[:, None, None] / W * L(MS / np.maximum(v, m))
    z = np.concatenate([p, y[None]])
    h = np.ptp(z, axis=0) / 2
    h[(z.min(0) < 1) | (x**2 < 4 * np.pi / y * (MP / MS) ** 2 / (192 * np.pi**2) * loop)] = 99
    i = np.argsort(h.ravel()) if late is None else [np.argmin(h)]
    return [w for w in zip(*(q.ravel()[i] for q in (h, x, v, y, m, v8, *p)), strict=True) if w[0] < 99]


def braking(M, T):
    """values in front of 28 . 8bar . 8bar for the two pairs of eights (sum), and of 28^4: they set S^6 = Lambda^19 h lambda^2 / 4"""
    s, hw = M.s, M.G8
    A = [i for i in range(len(s.p)) if s.b[i] == 0 and (np.abs(s.p[i] @ hw.T) > 1e-6).any()]
    F = np.flatnonzero(s.b == 1)
    out = np.eye(33) - np.linalg.pinv(hw) @ hw
    kf = lambda i: (int(s.a[i]), *np.round(72 * s.p[i] @ out).astype(int).tolist())
    ga, gf = collections.defaultdict(list), collections.defaultdict(list)
    for i in A:
        ga[kf(i)].append(i)
    for i in F:
        gf[kf(i)].append(i)
    w8 = lambda i: tuple(np.round(8 * s.p[i] @ hw.T).astype(int))
    best = (9, 9)
    for va in ga.values():
        at = {w8(i): i for i in va}
        E8 = [{w8(i): i for i in v} for v in gf.values()]
        lam = {}
        for f, g in itertools.combinations(range(len(E8)), 2):
            lam[f, g] = min((T.least(i, E8[f][x], E8[g][y]) for w, i in list(at.items())[:1] for x in E8[f] for y in E8[g] if not (np.array(w) + x + y).any()), default=9)
        pairs = [sum(lam.get(tuple(sorted(p)), 9) for p in m) for m in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))] if len(E8) == 4 else [9]
        ws = list(at)
        pf = 9
        for x, y in itertools.combinations(ws[1:], 2):
            z = tuple(-(np.array(ws[0]) + x + y))
            if z in at:
                pf = T.least(at[ws[0]], at[x], at[y], at[z])
                break
        best = min(best, (min(pairs), pf))
    return len(ga), best


def dim5(M, T, odd):
    """orders of the proton terms, by family: arrays (field, field, triplet) through each even triplet, triplet masses, and direct four-field terms"""
    s = M.s
    o = lambda z: [i for i in M.at[z] if odd[i]]
    e = lambda z: [i for i in M.at[z] if not odd[i]]
    r = M.S[0] + M.S[1]
    A = lambda X, Y, Z: np.array([[[T.least(i, j, h) for h in Z] for j in Y] for i in X])

    def turn(i, sg, z):
        return next(j for j in M.at[z] if s.a[j] == s.a[i] and np.abs(s.p[j] - s.p[i] - sg * r).max() < 1e-6 and np.array_equal(T.lab[j, 35:], T.lab[i, 35:]))
    D, Dc = e("d"), e("~d")
    direct = min([T.least(*w) for w in itertools.product(o("Q"), o("Q2"), o("Q3"), o("L4"))] + [T.least(*w) for w in itertools.product(o("u"), o("u3"), o("e"), o("d3"))] or [9])
    return A(o("Q"), o("Q2"), [turn(g, -1, "~d3") for g in Dc]), A(o("u"), o("e"), Dc), A(o("Q"), o("L4"), D), A(o("u"), o("d2"), [turn(h, 1, "d3") for h in D]), np.array(orders(T, D, Dc)), direct


def proton(w, x, m):
    """orders of the two four-family terms and their size over the bound, orders of magnitude only: worst families, and the best choice of two light families of each kind.
    Bound on a four-fermion term 3e-32 / GeV^2; one gaugino loop 0.0025 / m; every number in front 1"""
    from scipy.optimize import linear_sum_assignment
    QQ, UE, QL, UD, O, direct = w
    lx = np.log(max(1 / x, 1.0001))
    cap = np.log(MS / m) / lx
    c = np.minimum(np.where(O == 9, 30., O), cap)
    full = lambda c: c[linear_sum_assignment(c)].sum() if len(c) else 0.
    k, det = len(c), full(c)
    I = np.array([[full(np.delete(np.delete(c, h, 0), g, 1)) - det for g in range(k)] for h in range(k)])       # order of the propagator from D_h to ~D_g
    J, K = (I[:, :, None] + I[:, None, :]).min(0), (I[:, None, :] + I[None, :, :]).min(2)
    big = lambda A: np.where(A == 9, 60., A)
    QQ, UE, QL, UD = map(big, (QQ, UE, QL, UD))
    two = lambda n: list(itertools.combinations(range(n), 2))
    red = lambda A, i, j: A[np.ix_(i, j)].min((0, 1))
    pair = lambda a, P, b: (a[:, None] + P + b[None]).min()
    a5 = min(pair(red(QL, range(len(QL)), range(QL.shape[1])), I, QQ.min((0, 1))), pair(UD.min((0, 1)), I, UE.min((0, 1))))
    a6 = min(pair(QQ.min((0, 1)), J, UE.min((0, 1))), pair(QL.min((0, 1)), K, UD.min((0, 1))))
    q, u, e, l, d = (two(n) for n in (len(QQ), len(UE), UE.shape[1], QL.shape[1], UD.shape[1]))
    b5 = min(max(pair(red(QL, i, j), I, red(QQ, i, i)) for i in q for j in l), max(pair(red(UD, i, j), I, red(UE, i, g)) for i in u for j in d for g in e))
    b6 = min(max(pair(red(QQ, i, i), J, red(UE, j, g)) for i in q for j in u for g in e), max(pair(ql, K, ud) for ql in {tuple(red(QL, i, j)): red(QL, i, j) for i in q for j in l}.values() for ud in {tuple(red(UD, i, j)): red(UD, i, j) for i in u for j in d}.values()))
    f5, f6 = (lambda n: x**n / MS * .0025 / m / 3e-32), (lambda n: x**n / MS**2 / 3e-32)
    return min(a5, direct if direct < 9 else 5), a6, b5, b6, max(f5(min(a5, direct if direct < 9 else 5)), f6(a6)), max(f5(b5), f6(b6))


def light_top(M, T, odd):
    """order of the lightest even pair of doublets, and least values in front of Q u H for that light H_u, with its mixing into the heavier H_u"""
    from scipy.optimize import linear_sum_assignment
    e = lambda z: [i for i in M.at[z] if not odd[i]]
    up, dn, Q, U = e("~L"), e("L"), [i for i in M.at["Q"] if odd[i]], [i for i in M.at["u"] if odd[i]]
    if len(up) != len(dn):
        return 9, 9
    O = np.array(orders(T, up, dn), float)
    O[O == 9] = 30
    full = lambda c: c[linear_sum_assignment(c)].sum() if len(c) else 0.
    cut = lambda i, h: np.delete(np.delete(O, i, 0), h, 1)

    def lost(X, Y):
        """how many values it costs that field i of X is in a light state, when the partners Y take their best mates"""
        if not Y:
            return np.zeros(len(X))
        o = np.array(orders(T, X, Y), float)
        o[o == 9] = 30
        return np.array([full(np.delete(o, i, 0).T) - full(o.T) for i in range(len(X))])
    a, b = lost(Q, [i for i in M.at["~Q"] if odd[i]]), lost(U, [i for i in M.at["~u"] if odd[i]])
    t = np.array([min((T.least(i, j, h) + a[x] + b[y] for x, i in enumerate(Q) for y, j in enumerate(U)), default=9) for h in up])
    n = range(len(up))
    rest = {(i, h): full(cut(i, h)) for i in n for h in n}
    low = min(rest.values())
    best = 9.
    for (i, h), r in rest.items():
        if r > low:
            continue
        best = min(best, t[i])
        for j in n:                                                      # part of H_j in the light state: minor with j out and i in, over the minor with i out
            best = min(best, t[j] + rest[j, h] - low)
    return full(O) - low, best


def high(path, first="0", last="999", show="2"):
    """every string of the list: rules that leave no force, with an even breaker of SU(4) x SU(2)_R on at D = 0, and their forces"""
    for q, (_, r, V, W) in enumerate(B.rows(path)):
        if not int(first) <= q < int(last):
            continue
        s, R = load(path, *r)
        f = sorted(n for n, _, w in s.G if w == 1)
        if "A7" not in [n for n, _, w in s.G if w == 2] or "D3" not in f or f.count("A1") < 2:
            continue
        for rd in R:
            M = Model(s, rd)
            weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
            N = M.at["N"]
            g = np.vstack([w for _, w, l in s.G if l == 1])
            nu = N[(np.abs(s.p[N] @ g.T) > 1e-6).any(1)]
            out, near, tops = [], 99., collections.defaultdict(list)
            lr = rules(M)[2] if len(nu) else []
            for odd, on, k in lr:
                if k < 11 or not np.isin(on, nu).any():
                    continue
                T = Terms(M, on, 4)
                cnt = {}
                for z in "QuedL":
                    c = np.zeros(6, int)
                    for par in (0, 1):
                        X, Y = [i for i in M.at[z] if odd[i] == par], [i for i in M.at["~" + z] if odd[i] == par]
                        l = ladder(T, X, Y)
                        c += [l[0], *np.diff(l).tolist(), min(len(X), len(Y)) - l[-1]]
                    if z in "ueL":                                       # one pair u and one e are eaten; one pair of doublets is the light Higgs
                        c[np.flatnonzero(c)[-1]] -= 1
                    cnt[z] = c.tolist()
                top = C(T.least(i, j, h) for i in M.at["Q"] if odd[i] for j in M.at["u"] if odd[j] for h in M.at["~L"] if not odd[h])
                kinds, (lam, pf) = braking(M, T)
                lt = light_top(M, T, odd)
                b = fit2(cnt, weak, lam + min(pf, 5), loop_size(M, on))
                tops[float(lt[1]), "brake" if max(lam, pf) < 9 else "no brake"].append(round(float(b[0][0]), 2) if b else 99)
                if b:
                    good = [z for z in b if z[0] < .5]
                    if not good:
                        near = min(near, b[0][0])
                        continue
                    w5 = dim5(M, T, odd)
                    live = [z for z in good[::max(1, len(good) // 12)] if proton(w5, z[1], z[4])[5] < 1]
                    out.append((b[0], len(on), cnt, dict(sorted(top.items())), (kinds, lam, pf), good, live, w5, lt))
            out.sort(key=lambda w: (w[8][1], w[4][1] + w[4][2] > 12, not w[6], -max([z[1] for z in w[6]], default=0), w[0][0]))
            print(q, r, V, "+".join(f), "weak eights", weak, "neutral breakers", len(nu), "| rules", len(lr), "leave no force", sum(w[2] == 11 for w in lr), "and break SU(4) with an even field", sum(w[2] == 11 and np.isin(w[1], nu).any() for w in lr), "| forces within 0.5:", len(out), "| and light families may leave the proton alive:", sum(bool(w[6]) for w in out), "| and top at first order with the light Higgs, and a brake:", sum(w[8][1] == 0 and w[4][2] < 9 and w[4][1] < 9 and bool(w[6]) for w in out), "| rules by order of the light top and brake, with the half spread of the forces", {k: sorted(v) for k, v in sorted(tops.items())}, "| best of the rest %.2f" % near, flush=True)
            for w in out[: int(show)]:
                z = w[6][0] if w[6] else w[0]
                print("   x within 0.5: %.4f to %.4f" % tuple(g(z[1] for z in w[5]) for g in (min, max)), "| proton: x", sorted({round(float(z[1]), 4) for z in w[6]}), "| at x %.4f: order five, six worst %.1f %.1f, light %.1f %.1f, over bound worst %.0e light %.0e" % (z[1], *proton(w[7], z[1], z[4])), "direct", w[7][5])
                print("      half spread %.2f x %.4f v %.1e 1/alpha brake %.1f superpartners %.1e eights %.1e; colour, weak, Y %.1f %.1f %.1f" % z, "| on", w[1], "| pairs", w[2], "| Q u H", w[3], "| 28.8.8 twice, 28^4", w[4][1:], "| lightest doublets: order of the mass, of the top", w[8], flush=True)


def best(path, *row):
    """the rules of one string whose forces meet: every pair with its mass order, the light Higgs pair, which top is first order with it, and what the eights and the odd neutrals do"""
    s, R = load(path, *row)
    for rd in R:
        M = Model(s, rd)
        g = np.vstack([w for _, w, l in s.G if l == 1])
        nu = M.at["N"][(np.abs(s.p[M.at["N"]] @ g.T) > 1e-6).any(1)]
        done = set()
        for odd, on, k in rules(M)[2]:
            if k < 11 or not np.isin(on, nu).any() or len(on) not in (50, 66, 68, 64):
                continue
            T = Terms(M, on, 4)
            P = lambda z, q, odd=odd, M=M: [i for i in M.at[z] if odd[i] == q]
            up, dn = P("~L", 0), P("L", 0)
            O = np.array(orders(T, up, dn))
            top = np.array([[[T.least(i, j, h) for h in up] for j in P("u", 1)] for i in P("Q", 1)])
            key = O.tobytes() + top.tobytes()
            if key in done:
                continue
            done.add(key)
            print("values on", len(on), "breakers", [int(i) for i in on if i in nu], "| 28.8.8 twice, 28^4", braking(M, T)[1])
            print("  Higgs pairs: H_u (rows) with H_d", O.tolist(), "ladder", ladder(T, up, dn))
            free = [i for i in range(len(up)) if ladder(T, up[:i] + up[i + 1:], dn)[4] == ladder(T, up, dn)[4]]
            print("  H_u that may be the light one", free, "| least values of Q u H_u, H by H:", [np.array(top[:, :, h]).tolist() for h in range(len(up))])
            bot = np.array([[[T.least(i, j, h) for h in dn_] for j in P("d", 1)] for i in P("Q", 1)] if (dn_ := [i for i in M.at["L4"] if not odd[i]]) else [])
            print("  Q d H_d", dict(sorted(C(bot.ravel().tolist()).items())))
            Nv = P("N", 1)
            print("  odd neutrals", len(Nv), "with a mass by n = 0..4 values", ladder(T, Nv, Nv), "| Q odd with ~Q odd", orders(T, P("Q", 1), P("~Q", 1)), "| even breaker's own mass", orders(T, P("u", 0), P("~u", 0)), flush=True)


def null_y(S):
    """direction of hypercharge: in the span of the roots of SU(5), orthogonal to colour and weak"""
    q = np.linalg.qr(np.array([S[0], S[1], S[3]], float).T)[0]
    y = S[2] - q @ (q.T @ S[2])
    return y / np.linalg.norm(y)


def two(path, first="0", last="999", show="3"):
    """as high, with the values that break SU(4) x SU(2)_R of a smaller size v, free, and the others at the size x that the one-loop term asks for"""
    for q, (_, r, V, W) in enumerate(B.rows(path)):
        if not int(first) <= q < int(last):
            continue
        s, R = load(path, *r)
        f = sorted(n for n, _, w in s.G if w == 1)
        if "A7" not in [n for n, _, w in s.G if w == 2] or "D3" not in f or f.count("A1") < 2:
            continue
        for rd in R:
            M = Model(s, rd)
            weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
            N = M.at["N"]
            Y = null_y(M.S)
            g = np.vstack([w for n, w, l in s.G if l == 1 and np.abs(w @ Y).max() > 1e-6])          # SU(4) and SU(2)_R: the ones that carry hypercharge
            nu = N[(np.abs(s.p[N] @ g.T) > 1e-6).any(1)]
            out, no = [], 0
            for odd, on, k in rules(M)[2]:
                br = on[np.isin(on, nu)]
                if k < 11 or not len(br):
                    continue
                big = M.flat(on[~np.isin(on, br)])
                if not len(big) or np.linalg.matrix_rank(s.p[big], tol=1e-6) < 10:
                    no += 1
                    continue
                T, F = Terms(M, big, 4), Terms(M, on, 4)
                cnt, late = {}, {}
                for z in "QuedL":
                    c, l_ = np.zeros(6, int), np.zeros(6, int)
                    for par in (0, 1):
                        X, Y = [i for i in M.at[z] if odd[i] == par], [i for i in M.at["~" + z] if odd[i] == par]
                        l, a = ladder(T, X, Y), ladder(F, X, Y)
                        c += [l[0], *np.diff(l).tolist(), 0]
                        t = min(len(X), len(Y))
                        e = np.maximum(np.array(a) - l[-1], 0)               # pairs that only the breaking values can give a mass
                        l_ += [e[0], *np.diff(e).tolist(), t - l[-1] - e[-1]]
                    if z in "ueL":
                        w = l_ if l_.any() else c
                        w[np.flatnonzero(w)[-1]] -= 1
                    cnt[z], late[z] = c.tolist(), l_.tolist()
                lam, pf = braking(M, T)[1]
                lt, lf, ls = light_top(M, T, odd), light_top(M, F, odd), loop_size(M, big)
                fits = [(v, b[0]) for v in np.geomspace(1e-9, 1, 28) if (b := fit2(cnt, weak, lam + min(pf, 5), ls, {"v": v, **late}))]
                if not fits:
                    continue
                v, best = min(fits, key=lambda w: w[1][0])
                vs = [w for w, z in fits if z[0] < .5]
                out.append((best, v, vs, len(big), cnt, late, (lam, pf), lt, lf, on, odd))
            out.sort(key=lambda w: (max(w[6]) > 8, w[0][0]))
            print(q, r, V, "+".join(f), "weak eights", weak, "| rules", len(out), "with the loop term met without the breaking values; not met:", no, "| (order of the light top without and with breaking values, brake, half spread):", [(float(w[7][1]), float(w[8][1]), max(w[6]) < 9, round(float(w[0][0]), 2)) for w in out], flush=True)
            for w in out[: int(show)]:
                z = w[0]
                print("   half spread %.2f x %.3f 1/alpha brake %.1f superpartners %.1e eights %.1e; colour, weak, Y %.1f %.1f %.1f" % (z[0], z[1], z[3], z[4], z[5], *z[6:]), "v %.1e" % (w[1] * z[1] * MS), "| within 0.5 for v from", ["%.0e" % (g(w[2]) * z[1] * MS) for g in (min, max)] if w[2] else None, "| big values", w[3], "| pairs", w[4], "| only with v", w[5], "| 28.8.8 twice, 28^4", w[6], "| light doublets order, top", w[7], w[8], flush=True)


def winner(path, *row):
    """the rule with a first-order top for the light Higgs, forces within 0.5 and a brake: families, triplets, and the window of x"""
    s, R = load(path, *row)
    for rd in R:
        M = Model(s, rd)
        weak = round(float((np.abs(s.p[s.b == 1] @ M.c) > .5).sum() / 2))
        g = np.vstack([w for _, w, l in s.G if l == 1])
        nu = M.at["N"][(np.abs(s.p[M.at["N"]] @ g.T) > 1e-6).any(1)]
        for odd, on, k in rules(M)[2]:
            if k < 11 or not np.isin(on, nu).any():
                continue
            T = Terms(M, on, 4)
            lam, pf = braking(M, T)[1]
            if max(lam, pf) > 8 or light_top(M, T, odd)[1] > 0:
                continue
            P = lambda z, q, odd=odd, M=M: [i for i in M.at[z] if odd[i] == q]
            cnt = {}
            for z in "QuedL":
                c = np.zeros(6, int)
                for par in (0, 1):
                    l = ladder(T, P(z, par), P("~" + z, par))
                    c += [l[0], *np.diff(l).tolist(), min(len(P(z, par)), len(P("~" + z, par))) - l[-1]]
                if z in "ueL":
                    c[np.flatnonzero(c)[-1]] -= 1
                cnt[z] = c.tolist()
            b = [w for w in fit2(cnt, weak, lam + pf, loop_size(M, on)) if w[0] < .5]
            if not b:
                continue
            print("counts of fields", M.n)
            print("values on", len(on), "breakers", [int(i) for i in on if i in nu], "28.8.8 twice, 28^4", lam, pf, "pairs", cnt)
            seen = {}
            for w in b:
                seen.setdefault(round(float(w[1]), 6), w)
            for x in sorted(seen)[::3]:
                w = seen[x]
                n = 2 + np.log(w[4] / MS) / np.log(x)
                print("   x %.5f half spread %.2f 1/alpha: brake %.1f, colour, weak, Y %.1f %.1f %.1f | SU(4) breaks at %.1e, superpartners %.1e, eights %.1e | light doublets x^4 M %.1e | x = (m/M)^(1/(n-2)) for n = %.2f" % (x, w[0], w[3], *w[6:], x * MS, w[4], w[5], x**4 * MS, n))
            w5 = dim5(M, T, odd)
            for nm, A in zip(("Q Q ~D", "u e ~D", "Q L D", "u d D"), w5[:4], strict=True):
                print("  ", nm, "triplet by triplet", [A[:, :, h].tolist() for h in range(A.shape[2])])
            print("   D with ~D", w5[4].tolist(), "direct", w5[5])
            up, dn, d4 = P("~L", 0), P("L", 0), P("L4", 0)
            print("   H_u with H_d", orders(T, up, dn), "Q ~Q", orders(T, P("Q", 1), P("~Q", 1)), "u ~u", orders(T, P("u", 1), P("~u", 1)), "e ~e", orders(T, P("e", 1), P("~e", 1)), "d ~d", orders(T, P("d", 1), P("~d", 1)), "L ~L", orders(T, P("L", 1), P("~L", 1)))
            print("   Q u H_u", [orders(T, P("Q", 1), P("u", 1), h) for h in up])
            print("   Q d H_d", [orders(T, P("Q", 1), P("d", 1), h) for h in d4])
            print("   e L H_d", [orders(T, P("L", 1), P("e", 1), h) for h in d4])
            print("   u d d with odd fields (must be 9)", min(T.least(i, j, h) for i in P("u", 1) for j in P("d2", 1) for h in P("d3", 1)), flush=True)


if __name__ == "__main__":
    dict(look=look, parity=parity, three=three, low=low, others=others, high=high, best=best, winner=winner, two=two)[sys.argv[1]](*sys.argv[2:])
