# ruff: noqa: E501, E731, E741, N803, N806
"""build-phi4: the clean point of 9:0 with its real values, and the potential of 9:0 to fourth order at one loop (report build-phi4.md)

Units M_s = 1; u = |phi|^2.  Needs build_pot20.py and its files in local/.
space K POINT OUT : zeros of D and F on the fields of POINT: dimension, the zero with the most even values, products of four fields
"""
import collections
import itertools
import pickle
import sys

import numpy as np
from build_pot20 import ONE, Full

C = collections.Counter


class Zero:
    """D = F = 0 on a list of fields, as equations"""
    def __init__(self, V, a):
        self.V, self.a, self.n = V, np.array(a), len(a)

        a = [int(i) for i in a]
        on = set(a)
        tr = [(t, y) for t, y in zip(V.three, V.y, strict=True) if sum(i in on for i in t) >= 2]
        rest = sorted({i for t, _y in tr for i in t} - on)
        pos = {f: m for m, f in enumerate(a + rest)}                         # fields off whose F can be fed by two fields on come after
        self.pos, self.m = pos, len(pos)
        self.T = np.array([[pos[i] for i in t] for t, _y in tr], int).reshape(-1, 3)
        self.y = np.array([y for _t, y in tr], float)
        self.E = []
        for j, i, e, _r in V.E:
            m = [(pos[int(x)], pos[int(w)], s) for x, w, s in zip(j, i, e, strict=True) if int(x) in on and int(w) in on]
            if m:
                self.E.append(tuple(map(np.array, zip(*m, strict=True))))
        _u, s, vt = np.linalg.svd(V.P[self.a], full_matrices=False)
        self.Q = V.P[self.a] @ vt[s > 1e-9].T                               # independent charges
        self.four, self.co = np.zeros((0, 4), int), np.zeros(0)

    def full(self, x):
        h = np.zeros(len(self.V.F), complex)
        h[self.a] = x[:self.n] + 1j * x[self.n:]
        return h

    def eq(self, x):
        h = np.r_[x[:self.n] + 1j * x[self.n:], np.zeros(self.m - self.n)]
        W = np.zeros(self.m, complex)
        for m in range(3):
            o = [w for w in range(3) if w != m]
            np.add.at(W, self.T[:, m], self.y * h[self.T[:, o]].prod(1))
        for m in range(4):
            o = [w for w in range(4) if w != m]
            np.add.at(W, self.four[:, m], self.co * h[self.four[:, o]].prod(1))
        r = [np.abs(h[:self.n])**2 @ self.Q / 2, W.real, W.imag]
        for j, i, e in self.E:
            z = (e * h[j].conj() * h[i]).sum()
            r.append([z.real, z.imag])
        return np.concatenate(r)

    def jac(self, x):
        d = 1e-6
        return np.array([(self.eq(x + d * e) - self.eq(x - d * e)) / 2 / d for e in np.eye(2 * self.n)]).T

    def sharp(self, x, times=30):
        for _ in range(times):
            r = self.eq(x)
            if np.abs(r).max() < 1e-15:
                break
            x = x + np.linalg.lstsq(self.jac(x), -r, rcond=1e-8)[0]
        return x

    def dimension(self, x):
        """real dimension of the zeros at x, and of the gauge orbit (phases of the U(1) and roots), from ranks"""
        s = np.linalg.svd(self.jac(x))[1]
        V, h = self.V, self.full(x)
        T = [np.r_[(1j * V.P[self.a, c] * h[self.a]).real, (1j * V.P[self.a, c] * h[self.a]).imag] for c in range(33)]
        for j, i, e, _r in V.E:
            for ph in (1, 1j):
                d = np.zeros(len(h), complex)
                np.add.at(d, j, ph * e * h[i])
                np.add.at(d, i, -np.conj(ph) * e * h[j])
                T.append(np.r_[d[self.a].real, d[self.a].imag] if np.abs(np.delete(d, self.a)).max() < 1e-12 else np.zeros(2 * self.n))
        return 2 * self.n - int((s > 1e-7).sum()), int(np.linalg.matrix_rank(np.array(T), tol=1e-7)), s[np.argsort(np.abs(np.log10(s + 1e-30) + 7))[:4]]


def even(Z, x, steps=400):
    """walk on the zeros towards the largest sum of log u with sum u = 1"""
    n = Z.n
    val = lambda y: np.log(y[:n]**2 + y[n:]**2).sum()
    x = x / np.linalg.norm(x)
    h = .05
    for _ in range(steps):
        u = x[:n]**2 + x[n:]**2
        g = np.r_[2 * x[:n] / u, 2 * x[n:] / u]
        J = np.vstack([Z.jac(x), 2 * x])
        _U, s, Vt = np.linalg.svd(J)
        N = Vt[(s > 1e-7).sum():]
        d = N.T @ (N @ (g * np.repeat([1, 1], n) * np.r_[u, u]))             # ascent weighted by u so that small fields grow by a fraction
        if val_up := N @ g @ (N @ d) <= 0:
            d = N.T @ (N @ g)
        d /= np.abs(d / np.sqrt(np.r_[u, u])).max()
        while h > 1e-6:
            y = Z.sharp(x + h * d, 8)
            y = y / np.linalg.norm(y)
            if np.abs(Z.eq(y)).max() < 1e-11 and val(y) > val(x):
                x, h = y, min(h * 1.5, .3)
                break
            h /= 2
        else:
            break
    return Z.sharp(x)


def four(V, a):
    """products of four fields of one hand allowed in the superpotential: left charges zero, right labels with one picture change"""
    from build_nolock import changes
    c = changes()
    c = {tuple(z) for z in c[c[:, 6:].sum(1) == -6]}
    a = list(a)
    two = collections.defaultdict(list)
    for i, j in itertools.combinations_with_replacement(a, 2):
        two[tuple(V.w[i] + V.w[j])].append((i, j))
    out = set()
    for k, L in two.items():
        for z in two.get(tuple(-np.array(k)), []):
            for y in L:
                t = tuple(sorted(y + z))
                if t not in out and tuple(ONE - V.R[list(t)].sum(0)) in c:
                    out.add(t)
    return sorted(out)


def space(k, path, out):
    V = Full(k)
    on, br, l = pickle.load(open(path, "rb"))
    a = [V.at[i] for i in on]
    Z = Zero(V, a)
    seen = pickle.load(open("local/pot20/z45.pkl", "rb"))[0]
    h = seen[tuple(on)][2][a]
    x = Z.sharp(np.r_[h.real, h.imag])
    print("string", k, "fields", len(a), "equations", f"{np.abs(Z.eq(x)).max():.1e}", "| real dimension of the zeros, of the gauge orbit, singular values nearest to the cut", *Z.dimension(x))
    y = even(Z, x)
    u = y[:Z.n]**2 + y[Z.n:]**2
    print("most even zero: equations", f"{np.abs(Z.eq(y)).max():.1e}", "dimension", *Z.dimension(y)[:2], "| least, largest u / sum", u.min().round(5), u.max().round(4), "| slope", round(float(V.mu[a] @ u / u.sum()), 4))
    print("   u / sum:", {int(V.F[i]): round(float(z / u.sum()), 4) for i, z in zip(a, u, strict=True)})
    q = four(V, a)
    print("products of four among the", len(a), ":", len(q), [tuple(int(V.F[i]) for i in t) for t in q[:20]])
    pickle.dump(dict(fields=on, breakers=br, kind=l, phi=(y[:Z.n] + 1j * y[Z.n:]) / np.linalg.norm(y), four=q), open(out, "wb"))


def quartic(k, path, size="1", tries="8"):
    """do the products of four fields keep the zeros?  Coefficients: every combination allowed by the hidden non-abelian forces, free numbers of order one; Newton on D = 0 and F3 + F4 = 0 from the even zero"""
    V = Full(k)
    z = pickle.load(open(path, "rb"))
    a = np.array([V.at[i] for i in z["fields"]])
    q = four(V, np.flatnonzero(V.neutral))
    idx, mon = {t: n for n, t in enumerate(q)}, {}
    for r, (j, i, e, _r) in enumerate(V.E):
        for sg, (J, I) in enumerate(((j, i), (i, j))):
            up = collections.defaultdict(list)                               # field x turns into y: d(phi_y) = s phi_x
            for x, y, s in zip(I, J, e, strict=True):
                if V.neutral[x] and V.neutral[y]:
                    up[int(y)].append((int(x), int(s)))
            for t, n in idx.items():
                for m in range(4):
                    for x, s in up.get(t[m], ()):
                        key = r, sg, *sorted((*t[:m], *t[m + 1:], x))
                        mon.setdefault(key, collections.Counter())[n] += s
    G = np.zeros((len(q), len(q)))
    for c in mon.values():
        ii, vv = np.array(list(c.keys())), np.array(list(c.values()), float)
        G[np.ix_(ii, ii)] += np.outer(vv, vv)
    w, X = np.linalg.eigh(G)
    N = X[:, w < 1e-8].T
    mine = [n for n, t in enumerate(q) if sum(i in set(a.tolist()) for i in t) >= 3]
    print("products of four among all neutral fields", len(q), "| free numbers after the hidden forces", len(N), "| inside the point", len(mine), "free", int(np.linalg.matrix_rank(N[:, mine], tol=1e-8)))
    N, q = N[:, mine], [q[n] for n in mine]
    Z = Zero(V, a)
    pos = Z.pos
    for t in q:
        for i in t:
            pos.setdefault(i, len(pos))
    Z.m = len(pos)
    Z.four = np.array([[pos[i] for i in t] for t in q])
    x0 = np.r_[z["phi"].real, z["phi"].imag]
    eq = Z.eq
    cut = lambda u: int((u > 1e-4).sum())
    R = np.vstack([V.p.S, V.g.H])
    rank = lambda u: int(np.linalg.matrix_rank(np.vstack([R, V.p.b[np.r_[[z["fields"][i] for i in np.flatnonzero(u > 1e-4)], z["breakers"]].astype(int)]]), tol=1e-6))
    rng = np.random.default_rng(3)
    for seed in range(3):
        co = float(size) * np.random.default_rng(seed).normal(size=len(N)) @ N
        Z.co = co
        Z.eq = lambda x: np.r_[eq(x), (x**2).sum() - 1]
        res = collections.Counter()
        keep = None
        for w in range(int(tries)):
            y = x0 if w == 0 else x0 + rng.normal(size=len(x0)) * .1
            for _ in range(80):                                              # damped Newton
                r = Z.eq(y)
                if np.abs(r).max() < 1e-13:
                    break
                d = np.linalg.lstsq(Z.jac(y), -r, rcond=1e-6)[0]
                y = y + d * min(1, .3 / np.abs(d).max())
            ok = np.abs(Z.eq(y)).max() < 1e-10
            u = y[:Z.n]**2 + y[Z.n:]**2
            res["zero, fields on, rank", cut(u), rank(u)] += ok
            res["no zero"] += not ok
            if ok and (keep is None or cut(u) > cut(keep[:Z.n]**2 + keep[Z.n:]**2)):
                keep = y
        print("  free numbers of size", size, "draw", seed, dict(res), flush=True)
        if keep is not None:
            u = keep[:Z.n]**2 + keep[Z.n:]**2
            print("     dimension", *Z.dimension(keep)[:2], "slope", round(float(V.mu[a] @ u), 4), "off", [int(V.F[i]) for i, c in zip(a, u, strict=True) if c < 1e-4])


class Sizes:
    """largest product of the real values that joins two fermions: the fields on carry weight log(x_i)"""
    def __init__(self, p, r, x, one):
        from build_nolock import Orders, changes
        rng = np.random.default_rng(11)
        self.w, self.q = rng.integers(1, 2**61, 33, dtype=np.int64), rng.integers(1, 2**61, 9, dtype=np.int64)
        self.left = lambda v: Orders.left(self, v)
        lx = np.log(x)
        with np.errstate(over="ignore"):
            U = np.c_[self.left(-p), -r @ self.q]
            W = lx
            c = changes()
            if one:
                c = c[c[:, 6:].sum(1) == -6]
            else:
                U, W = np.vstack([U, -U]), np.r_[W, W]
            c = np.unique(c @ self.q)
            self.P = [np.array([0], np.int64)]
            for _ in range(5 if one else 4):
                self.P.append(np.unique((self.P[-1][:, None] + c[None]).ravel()))
            self.S = {0: self.best(np.zeros((1, 2), np.int64), np.zeros(1)), 1: self.best(U, W)}
            self.S[2] = self.best((self.S[1][0][:, None] + self.S[1][0][None]).reshape(-1, 2), (self.S[1][1][:, None] + self.S[1][1][None]).ravel())
        self.memo = {}

    @staticmethod
    def best(U, W):
        o = np.lexsort((-W, U[:, 1], U[:, 0]))
        U, W = U[o], W[o]
        k = np.r_[True, (U[1:] != U[:-1]).any(1)]
        return U[k], W[k]

    def size(self, p, r, k=0):
        """log of the largest product of up to four fields, k breakers already in the total; -inf if none"""
        with np.errstate(over="ignore"):
            a, b = -self.left(p[None])[0], np.int64(-(r @ self.q))
            key = int(a), int(b), k
            if key in self.memo:
                return self.memo[key]
            out = -np.inf
            for n in range(0 if k else 1, 5):
                (A, wa), (B, wb) = self.S[min(n, 2)], self.S[max(n - 2, 0)]
                if n + k - 1 >= len(self.P):
                    continue
                z = a - B[:, 0]
                lo, hi = np.searchsorted(A[:, 0], z), np.searchsorted(A[:, 0], z, side="right")
                for i in np.flatnonzero((hi > lo) & (wa.max() + wb > out)):
                    ok = np.isin(A[lo[i]:hi[i], 1] + B[i, 1] - b, self.P[n + k - 1])
                    if ok.any():
                        out = max(out, wa[lo[i]:hi[i]][ok].max() + wb[i])
            self.memo[key] = out
            return out


def real(k, path, scale="1.0,2.0,4.0", mfile="local/loop20/masses_{k}_0_8_0.pkl"):
    """forces with the real values: a field phi counts as x = g phi M_s / M (g = 0.61, M_s = 7.4e17, M = 5e17 GeV); SCALE: sum of u, the only size left free.  Same rule as build_loop20_forces.close: one hand at tree level, conjugates at one loop"""
    from build_nolock import KIND, Gate, Mother, NoSusy, Place, readings, sizes, strong
    from build_nolock import D as DD
    from build_nolock_hand import MS, A, SM, above
    import mpmath as mp
    mp.mp.dps = 60
    PUSH = {"d": (2 / 9, 0, 1 / 3), "L": (1 / 3, 1 / 3, 0), "Q": (1 / 9, 1, 2 / 3), "u": (8 / 9, 0, 1 / 3), "e": (2 / 3, 0, 0)}
    z0 = pickle.load(open(path, "rb"))
    k = int(k)
    M = Mother(k)
    _row, d, e, three, _lk = pickle.load(open(DD + f"good{k}.pkl", "rb"))[0]
    s = NoSusy(M, d, *e).spectrum()
    p = Place(s, readings(s)[three[0]])
    g = Gate(p, 4).order()
    on, br = z0["fields"], z0["breakers"]
    SC = np.zeros(3)
    for z in pickle.load(open(mfile.format(k=k), "rb")):
        lab = np.round(g.all @ p.b[z["members"]].T).astype(int).T
        for y in lab[(lab >= 0).all(1)]:
            SC += g.slopes(tuple(y))[:3] / 2 / (2 * np.pi) * np.log(5e17 / (np.sqrt(abs(z["m2"]) * .37) * 7.4e17))
    H8 = np.abs(p.f @ g.H.T).max(1) < 1e-6
    at = lambda w: np.flatnonzero((p.lf == 2 * np.array(w)).all(1) & H8)
    uo = np.array([-1, 0, 1, 0])
    I = {"d": (at(KIND["d"]), at(-KIND["d"])), "L": (at(KIND["L"]), at(-KIND["L"])), "Q": (at(KIND["Q"]), at(-KIND["Q"])), "u": (at(uo), at(-uo)), "e": (at(KIND["e"]), at(-KIND["e"]))}
    _n, _r, terms = p.tops()
    ELL = np.log(.37 / 16 / np.pi**2)
    R = lambda v: np.round(72 * v).astype(int)
    for sc in map(float, scale.split(",")):
        x = .61 * 7.4e17 / 5e17 * np.abs(z0["phi"]) * np.sqrt(sc)
        O, OL = Sizes(p.b[on], p.br[on], x, True), Sizes(p.b[on], p.br[on], x, False)
        starx = {tuple(R(p.b[i])) + tuple(p.br[i]): float(np.log(v)) for i, v in zip(on, x, strict=True)}
        starb = {tuple(R(p.b[i])) + tuple(p.br[i]) for i in br}
        uni = lambda L: list({tuple(R(a)) + tuple(b): (a, b) for a, b in L}.values())
        B1 = uni([(-p.b[i], -p.br[i]) for i in br])
        L1 = uni([(sg * p.b[i], sg * p.br[i]) for i in br for sg in (1, -1)])
        two = lambda L: uni([(a + c, b + f) for (a, b), (c, f) in itertools.combinations_with_replacement(L, 2)])
        B2, L2 = two(B1), two(L1)

        def mass(q, h, O=O, OL=OL, B1=B1, B2=B2, L1=L1, L2=L2, starx=starx, starb=starb):
            """log sizes by number of breakers"""
            out, hel = [-np.inf] * 3, h[6:].sum()
            if hel == -6:
                key = tuple(R(-q)) + tuple(-h)
                out[0] = starx.get(key, -np.inf)
                out[1] = 0. if key in starb else -np.inf
            elif hel == 6:
                out[0] = O.size(q, h)
                if out[0] == -np.inf:
                    out[1] = max((O.size(q + a, h + c, 1) for a, c in B1), default=-np.inf)
                    out[2] = max((O.size(q + a, h + c, 2) for a, c in B2), default=-np.inf)
            lo = OL.size(q, h)
            out[0] = max(out[0], lo + ELL)
            if lo == -np.inf:
                out[1] = max(out[1], max((OL.size(q + a, h + c, 1) for a, c in L1), default=-np.inf) + ELL)
                out[2] = max(out[2], max((OL.size(q + a, h + c, 2) for a, c in L2), default=-np.inf) + ELL)
            return out
        T = {nm: np.array([[mass(p.f[i] + p.f[j], p.fr[i] + p.fr[j]) for j in J] for i in I_]).reshape(len(I_), len(J), 3) for nm, (I_, J) in I.items()}
        push, E8, done = [], np.zeros(3), set()
        for l, A_ in g.by.items():
            cb = (*l[:3][::-1], l[3], l[4], *l[5:][::-1])
            if l in done:
                continue
            done |= {l, cb}
            J = g.by.get(cb, [])
            t = np.full((len(A_), len(J)), 1e3)
            for i, (a, _) in enumerate(A_):
                want = -(p.f[a] @ g.span)
                for j, (_b, v) in enumerate(J):
                    c = v[np.abs(p.f[v] @ g.span - want).max(1) < 1e-6][0]
                    q, h = p.f[a] + p.f[c], p.fr[a] + p.fr[c]
                    hel = h[6:].sum()
                    tree = starx.get(tuple(R(-q)) + tuple(-h), -np.inf) if hel == -6 else O.size(q, h) if hel == 6 else -np.inf
                    t[i, j] = min(1e3, -max(tree, OL.size(q, h) + ELL))
            same = l == cb
            if same and (l[3] + l[4] + l[0] + l[2]) % 2 == 1:
                np.fill_diagonal(t, 1e3)
            if any(l[5:]) and not same:
                E8 += (g.slopes(l) if len(A_) > len(J) else g.slopes(cb))[:3] * abs(len(A_) - len(J))
            if t.size:
                push += [((g.slopes(l) if same else g.slopes(l) + g.slopes(cb))[:3], q) for q in sizes(t) if q > -1]
        best = (99,)
        for q in range(500, 860, 2):
            MR = 10**(q / 50)
            v, ms = np.log(MR / MS), {}
            for nm, t in T.items():
                ms[nm] = sorted(MS * np.exp(-sizes(np.minimum(-(t + v * np.arange(3)).max(2), 99.)))) if t.size else []
            a = np.array([A[0] * 5 / 3, A[1], A[2]]) - np.array([SM[0] * 5 / 3, SM[1], SM[2]]) / (2 * np.pi) * np.log(MR / 91.19)
            for nm, y in ms.items():
                a = a - sum((2 * np.array(PUSH[nm]) / (2 * np.pi) * np.log(MR / max(w_, 91.19)) for w_ in y if w_ < MR), np.zeros(3))
            lg = np.log(MS / MR)
            r3 = np.array([a[2], a[1], a[0] - 2 / 3 * a[2]]) - np.array(above()) / (2 * np.pi) * lg
            for y, n in push:
                r3 = r3 - y / (2 * np.pi) * min(lg, max(n, 0))
            r3 = strong(r3 - SC, E8, MR, MS)
            least = min(w_ for y in ms.values() for w_ in y)
            if least > 1e3:
                best = min(best, ((r3.max() - r3.min()) / 2, MR, r3.round(1).tolist(), ms), key=lambda y: y[0])
        if len(best) == 1:
            print("  sum u", sc, "a pair under 1 TeV everywhere", flush=True)
            continue
        v, tops = np.log(best[1] / MS), []
        for seed in range(3):
            rng, U = np.random.default_rng(seed), {}
            for nm in ("Q", "u"):
                t = np.exp((T[nm] + v * np.arange(3)).max(2))
                n, c = t.shape
                W = mp.matrix((t * rng.uniform(.5, 1.5, t.shape) * rng.choice([-1, 1], t.shape)).tolist())
                Q_ = mp.qr(W, mode="full")[0] if c else mp.eye(n)
                U[nm] = np.array([[float(Q_[a, b]) for a in range(n)] for b in range(c, n)])
            y = {}
            for i, j, h in terms:
                y.setdefault(h, np.zeros((len(I["Q"][0]), len(I["u"][0]))))[list(I["Q"][0]).index(i), list(I["u"][0]).index(j)] = 1
            tops.append(max(np.linalg.svd(U["Q"] @ w @ U["u"].T)[1][:2].round(2).tolist() for w in y.values()))
        print("  sum u", sc, "x from", x.min().round(3), "to", x.max().round(3), f"| MISS {best[0]:.2f} MR {best[1]:.1e} 1/alpha {best[2]} top {tops} masses", {nm: [f"{w_:.0e}" for w_ in y] for nm, y in best[3].items()}, flush=True)


if __name__ == "__main__":
    dict(space=space, quartic=quartic, real=real)[sys.argv[1]](*sys.argv[2:])
