# ruff: noqa: B023, E501, E731, E741, N803, N806
"""build-phi4: the clean point of 9:0 with its real values, and the potential of 9:0 to fourth order at one loop (report build-phi4.md)

Units M_s = 1; u = |phi|^2.  Needs build_pot20.py and its files in local/.
space K POINT OUT : zeros of D and F on the fields of POINT: dimension, the zero with the most even values, products of four fields
quartic K PATH    : do products of four fields keep the zeros?
real K PATH SCALES : forces, top, new quarks and M_R with the real values of the fields
beta K DIRECTION  : masses g^2 k u of the light states along a direction and B = sum k^2 of bosons minus fermions; control with the string that has superpartners
eights, cross K DIRECTION : tree masses of the scalars of the division (1,2,1;8), diagonal and whole matrix; control against V
start K FIELDS BREAKERS OUT : zero of D and F on a list of fields
coloured K POINT, colour K POINT OUT PAIRED : masses of our charged scalars with the fields on; can a D shift keep colour?
shape, stop       : V along the directions with these numbers
safe K PATH OUT   : zero of D and F whose lightest eight is heaviest
"""
import collections
import itertools
import pickle
import sys

import numpy as np
from build_pot20 import ONE, Full
from scipy.optimize import linprog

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
        if N @ g @ (N @ d) <= 0:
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
    import mpmath as mp
    from build_nolock import KIND, Gate, Mother, NoSusy, Place, readings, sizes, strong
    from build_nolock import D as DD
    from build_nolock_hand import MS, SM, A, above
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


def same_signs(V, t3, y3, E):
    """two lattice bases choose signs differently: sign s_i of every field of V with f_V s = f_other, from the products of three and the roots"""
    n = len(V.F)
    rows, rhs = [], []
    yM = {tuple(t): y for t, y in zip(np.asarray(t3).tolist(), np.asarray(y3).tolist(), strict=True)}
    for t, y in zip(V.t3.tolist(), V.y.tolist(), strict=True):
        rows.append(sum(1 << i for i in t))
        rhs.append(int(yM[tuple(t)] != y))
    eM = {tuple(np.round(72 * r).astype(int)): (j, i, e) for j, i, e, r in E}
    for x, (j, i, e, r) in enumerate(V.E):
        k = tuple(np.round(72 * r).astype(int))
        if k not in eM:
            k, j, i = tuple(-np.array(k)), i, j
        at = {(int(a), int(b)): int(c) for a, b, c in zip(*eM[k], strict=True)}
        for a, b, c in zip(j, i, e, strict=True):
            rows.append((1 << int(a)) | (1 << int(b)) | (1 << (n + x)))         # the sign of a root is free too
            rhs.append(int(at[int(a), int(b)] != c))
    N, piv = n + len(V.E), {}
    for a, b in zip(rows, rhs, strict=True):
        a |= b << N
        while a & ((1 << N) - 1):
            l = (a & ((1 << N) - 1)).bit_length() - 1
            if l not in piv:
                piv[l] = a
                break
            a ^= piv[l]
        else:
            assert a == 0, "signs of the two lattices do not match"
    sol = 0
    for l in sorted(piv):
        a = piv[l] ^ (1 << l)
        sol |= (((a & ((1 << N) - 1) & sol).bit_count() + (a >> N)) & 1) << l
    return np.array([1 - 2 * (sol >> i & 1) for i in range(n)])


def point(V, w):
    f = np.zeros(len(V.F), complex)
    if w.endswith("pkl"):
        z = pickle.load(open(w, "rb"))
        f[[V.at[i] for i in z["fields"]]] = z["phi"]
    else:
        for t in w.split(","):
            a, b = t.split(":")
            f[V.at[int(a)]] = np.sqrt(complex(b))
    return f / np.linalg.norm(f)


class Beta:
    """coefficient of the fourth-order logarithm.  The unturned part of 9:0 is a string with superpartners cut by W (-1)^F: bosons with W = +1, fermions with W = -1.  In the string with superpartners
    every level is a full multiplet, so the fermion matrix gives both: k of the bosons from its W = +1 block, k of the fermions from its W = -1 block.  The eights (turned part) come apart"""
    def __init__(self, k):
        self.V, self.M = Full(k), Full(k, mother=True)
        V, M = self.V, self.M
        self.n = n = len(M.F)
        assert (M.w[:len(V.F)] == V.w).all() and (M.R[:len(V.F)] == V.R).all()
        ev = np.arange(n) < len(V.F)
        mine = {tuple(np.round(72 * r).astype(int)) for r in V.s.roots}
        self.evr = np.array([tuple(np.round(72 * r).astype(int)) in mine for *_x, r in M.E])
        self.sign = same_signs(V, M.t3, M.y, M.E)
        self.cart = np.linalg.svd(M.P, full_matrices=False)[2]
        self.ev = np.r_[ev, np.repeat(self.evr, 2), np.ones(len(self.cart), bool)]
        self.sp = self.coef(M.t3, M.y)

    @staticmethod
    def coef(t, y):
        r = [(t[:, a], t[:, b], t[:, c], y) for a, b, c in itertools.permutations(range(3))]
        return [np.concatenate(z) for z in zip(*r, strict=True)]

    def matrix(self, h):
        """fermion masses / g at the values h (mother fields): chiral fermions, then charged partners of the forces, then neutral ones"""
        M, n = self.M, self.n
        G = np.zeros((n, len(self.ev)), complex)
        i, j, l, y = self.sp
        np.add.at(G, (i, j), y * h[l])
        for q, (J, I, e, _r) in enumerate(M.E):                             # phi+ E psi and phi+ E+ psi
            np.add.at(G[:, n + 2 * q], I, e * h[J].conj())
            np.add.at(G[:, n + 2 * q + 1], J, e * h[I].conj())
        G[:, n + 2 * len(M.E):] = h.conj()[:, None] * (M.P @ self.cart.T)
        A = np.zeros((len(self.ev),) * 2, complex)
        A[:n] = G
        A[n:, :n] = G[:, n:].T
        return A

    def parts(self, h):
        A, out = self.matrix(h), {}
        out["mixing"] = np.abs(A[np.ix_(self.ev, ~self.ev)]).max()
        for nm, e in (("bosons", self.ev), ("fermions", ~self.ev)):
            out[nm] = np.linalg.svd(A[np.ix_(e, e)], compute_uv=False)**2
        return out


def beta(k, *what):
    """k of every light state along directions: FILE of a point, or list of field:weight"""
    Q = Beta(k)
    V, M = Q.V, Q.M
    print("string", k, "| chiral fields of the string with superpartners", Q.n, "| in this string", len(V.F), "| roots that move them, both signs", 2 * len(M.E), "in this string", 2 * int(Q.evr.sum()), "| rank", len(Q.cart))
    for w in what:
        f = np.zeros(len(V.F), complex)
        if w.endswith("pkl"):
            z = pickle.load(open(w, "rb"))
            f[[V.at[i] for i in z["fields"]]] = z["phi"]
        else:
            for t in w.split(","):
                a, b = t.split(":")
                f[V.at[int(a)]] = np.sqrt(complex(b))
        f /= np.linalg.norm(f)
        h = np.zeros(Q.n, complex)
        h[:len(f)] = Q.sign * f
        o = Q.parts(h)
        r = {nm: 2 * o[nm] for nm in ("bosons", "fermions")}
        B = float((r["bosons"] * o["bosons"]).sum() - (r["fermions"] * o["fermions"]).sum())
        V.use, M.use = 0 * V.mu, 0 * M.mu
        print("direction", w, "| slope", round(float(V.mu @ np.abs(f)**2), 4), "| tree V here and in the string with superpartners", f"{V.value(f):.1e} {M.value(h):.1e}", "| mixing of the two parities", o["mixing"])
        H = np.linalg.eigvalsh(V.hessian(f))
        kv = o["bosons"]
        # bosons of the real spectrum: scalars by the Hessian of V, vectors by the charges moved
        T = []
        for c in np.linalg.svd(V.P, full_matrices=False)[2]:
            T.append(1j * (V.P @ c) * f)
        for j, i, e, _r in V.E:
            for ph in (1, 1j):
                d = np.zeros(len(f), complex)
                np.add.at(d, j, ph * e * f[i])
                np.add.at(d, i, -np.conj(ph) * e * f[j])
                T.append(d / np.sqrt(2))
        T = np.array(T)
        mv = np.linalg.eigvalsh((T.conj() @ T.T).real)
        show = lambda x: dict(sorted(C(np.round(x[np.abs(x) > 1e-6], 3).tolist()).items()))
        print("   vectors, k:", show(mv))
        print("   scalars, k:", show(H), "least", round(H.min(), 6))
        print("   sum k^2 of bosons: 3 per vector + scalars", round(float(3 * (mv**2).sum() + (H**2).sum()), 4), "| from the fermion matrix of the string with superpartners", round(float(2 * (kv**2).sum()), 4))
        print("   fermions, k:", show(o["fermions"]), "sum k^2 x 2:", round(float(2 * (o["fermions"]**2).sum()), 4), "| sum k: bosons", round(float(3 * mv.sum() + H.sum()), 4), "fermions", round(float(2 * o["fermions"].sum()), 4))
        L = lambda x: float((x[x > 1e-9]**2 * np.log(x[x > 1e-9])).sum())
        print("   sum k^2 ln k, bosons minus fermions, without the eights:", round(2 * L(kv) - 2 * L(o["fermions"]), 4))
        # the eights: turned scalars (hand 0) and unturned fermions of the other hand
        p, at = V.p, lambda a, b: tuple(np.round(72 * a).astype(int)) + tuple(b)
        on = {}
        for i in np.flatnonzero(np.abs(f) > 1e-9):
            for s_ in (1, -1):
                on[at(s_ * V.P[i], s_ * V.R[i])] = abs(f[i])
        h3 = np.flatnonzero(p.fr[:, 6:].sum(1) == -3)
        x = [(i, j) for i in h3 for j in range(len(p.f)) if at(p.f[i] + p.f[j], p.fr[i] + p.fr[j]) in on]
        e0 = np.flatnonzero(p.br[:, 6:].sum(1) == 0)
        mass = {at(a, b) for a, b in zip(p.b, p.br, strict=True)}
        pole = sum(at(p.b[i] + s_ * V.P[j], 0 * p.br[i])[:33] in {m[:33] for m in mass} for i in e0 for j in np.flatnonzero(np.abs(f) > 1e-9) for s_ in (1, -1))
        g2 = C(np.round(p.b[e0] @ V.P[np.abs(f) > 1e-9].T, 2).ravel().tolist())
        print("   eights: fermions", len(h3), "mass products with one field on", len(x), "| scalars", len(e0), "left charge of scalar +- field equal to a light state", pole, "| products of charges", dict(sorted(g2.items())))
        print("   B without the eights:", round(B, 4), flush=True)


def eights(k, *what):
    """tree masses g^2 k u of every scalar along a D = F = 0 direction by the four-point amplitude <chi+ phi phi+ chi> at zero momentum, for pairs of exponentials:
        k = a [b' + 1/2 - t],   t = - sum_w b (psi(-a) + psi(b)),   a = product of left charges, b' of right vectors, b = right vector of chi with each zero-picture vector of phi (weights w)
    linear terms in a drop with D = 0.  Control: the 636 ordinary scalars must give the diagonal of the Hessian of V"""
    from build_loop20 import Loop, current, picture, scalars
    from scipy.special import psi
    V = Full(k)
    S = Loop(k, 0)
    S.s.spectrum()
    _s, r6, cur = current()
    p, R, _ = scalars(S)
    assert np.abs(p + V.p.b).max() < 1e-9                                    # V counts with the opposite sign of all labels
    e0 = np.flatnonzero(V.p.br[:, 6:].sum(1) == 0)
    memo = {}

    def one(i, j, d=1e-5):
        key = tuple(np.round(R[j], 5))
        if key not in memo:
            z = picture(R[j, :6], R[j, 6:], r6, cur, S.x)[0]
            memo[key] = np.array([x for x, _ in z]), np.array([w for _, w in z])
        P, w = memo[key]
        key = key, tuple(np.round(R[i], 5)), round(float(p[i] @ p[j]), 5)
        if key in memo:
            return memo[key]
        c = memo[key] = []
        for s in (d, -d):                                                   # whole products: limit from both sides
            a, bb = p[i] @ p[j], R[i] @ R[j]
            b = P @ R[i]
            assert np.abs(b - a - np.round(b - a)).max() < 1e-5
            a, b = a + s, np.round(b - a) + a + s
            c.append(a * (bb + .5 + (w * b * (psi(-a) + psi(b))).sum() - (w * b).sum() * (psi(-a) + psi(a))))
        return c
    for w in what:
        f = np.zeros(len(V.F), complex)
        if w.endswith("pkl"):
            z = pickle.load(open(w, "rb"))
            f[[V.at[i] for i in z["fields"]]] = z["phi"]
        else:
            for t in w.split(","):
                a, b = t.split(":")
                f[V.at[int(a)]] = np.sqrt(complex(b))
        f /= np.linalg.norm(f)
        u, on = np.abs(f)**2, np.flatnonzero(np.abs(f) > 1e-9)
        V.use = 0 * V.mu
        n = len(f)
        H = np.diag(V.hessian(f))
        H = (H[:n] + H[n:]) / 2
        off = [i for i in range(n) if u[i] < 1e-12]
        K = np.array([[one(V.F[i], V.F[j]) for j in on] for i in off])
        q = np.einsum("ijs,j->is", K, u[on])
        print("direction", w, "| tree V", f"{V.value(f):.1e}", "| control, scalars off", len(off), "difference with the Hessian, largest, two limits", np.abs(q - H[off][:, None]).max(0).round(5), "values", C(H[off].round(3).tolist()).most_common(6))
        K = np.array([[one(i, V.F[j]) for j in on] for i in e0])
        q = np.einsum("ijs,j->is", K, u[on])
        print("   eights: k", dict(sorted(C(q.mean(1).round(4).tolist()).items())), "limits differ", np.abs(q[:, 0] - q[:, 1]).max().round(5), "| sum k", q.mean(1).sum().round(4), "| sum k^2, diagonal only (least value)", (q.mean(1)**2).sum().round(4), flush=True)


class Four:
    """whole tree mass matrix g^2 K sum|phi|^2 of the scalars of one charge under our forces, from <chi'+ Phi Phi chi> at zero momentum, Phi = sum f V + conjugate, every exponential with its sign"""
    def __init__(self, k):
        import os

        import cypari2
        from build_loop20 import Loop, current
        self.V = V = Full(k)
        keep = f"local/phi4/four_{k}.pkl"
        if os.path.exists(keep):
            self.__dict__.update(pickle.load(open(keep, "rb")))
            return
        pari, p = cypari2.Pari(), V.p
        S = Loop(k, 0)
        SR, r6, cur = current()
        self.met = met = np.zeros((43, 43))
        met[:33, :33], met[33:39, 33:39], met[39:42, 39:42], met[42, 42] = np.eye(33) / 72**2, -np.linalg.inv(SR @ SR.T) / 36, -np.eye(3) / 36, 1
        v = np.array([1, 1, -2]) / 6
        T, c, beta = [], [], []                                              # supercurrent: root of E6 and one unit of a plane, one picture down
        for (pl, _sg), co in cur.items():
            for i in np.flatnonzero(np.abs(co) > 1e-9):
                for s in (1, -1):
                    if abs((q := r6[i] @ S.x + s * v[pl - 1]) - round(q)) < 1e-6:
                        T.append(np.r_[np.zeros(33), np.round(6 * SR @ r6[i]), 6 * s * (np.arange(3) == pl - 1), -1])
                        c.append(co[i])
                        beta.append(np.r_[np.round(r6[i] @ np.linalg.inv(SR)), s * (np.arange(3) == pl - 1), 1])        # the last one counts pictures
        T, self.c, beta = np.array(T).astype(int), np.array(c), np.array(beta).astype(int)
        self.X = np.c_[np.round(72 * p.b), p.br, np.ones(len(p.b))].astype(int)
        R = np.c_[np.round(72 * V.s.roots), np.zeros((len(V.s.roots), 10))].astype(int)
        al = np.vstack([self.X, R, T])
        H = pari.mathnf(pari.matrix(*al.shape, [int(z) for z in al.ravel()]).mattranspose())
        m = int(H.matsize()[1])
        B = np.array([[float(H[i, j]) for i in range(43)] for j in range(m)])
        G = np.round(B @ met @ B.T).astype(int)
        assert np.abs(B @ met @ B.T - G).max() < 1e-3 and (np.diag(G) % 2 == 0).all()
        self.B, self.G, self.Tr = B, G, np.tril(G, -1) % 2
        co = np.round(np.linalg.solve(B @ B.T, B @ al.T).T).astype(int)
        assert np.abs(co @ B - al).max() < 1e-4
        n = len(self.X)
        self.cx, cr, self.ct = co[:n], co[n:n + len(R)], co[n + len(R):]
        # phases of the supercurrent: from the signs used in current() (E6, and three anticommuting planes) to the signs of this lattice
        A = np.round(SR @ SR.T).astype(int)
        E6 = np.tril(A, -1) + np.eye(6, dtype=int)
        own = np.zeros((10, 10), int)
        own[:6, :6], own[6:9, 6:9] = E6, np.tril(np.ones((3, 3), int), -1)
        K = pari.mathnf(pari.matrix(*beta.shape, [int(z) for z in beta.ravel()]).mattranspose())
        mk = int(K.matsize()[1])
        BK = np.array([[float(K[i, j]) for i in range(10)] for j in range(mk)])
        tk = np.round(np.linalg.lstsq(BK.T, beta.T, rcond=None)[0].T).astype(int)
        assert np.abs(tk @ BK - beta).max() < 1e-6
        ck = np.round(np.linalg.lstsq(tk.astype(float), self.ct.astype(float), rcond=None)[0]).astype(int)   # big coordinates of the basis (the picture unit goes with the planes)
        assert np.abs(tk @ ck - self.ct).max() == 0
        D = (ck @ self.Tr @ ck.T + (BK @ own @ BK.T).round().astype(int)) % 2
        print("supercurrent terms", len(T), "| the two sign rules differ by a symmetric form:", bool((D == D.T).all()))
        q = np.array([sum(D[i, j] * t[i] * t[j] for i in range(mk) for j in range(i)) + sum(D[i, i] * t[i] * (t[i] - 1) // 2 for i in range(mk)) for t in tk])
        self.c = self.c * (1 - 2 * (q % 2))
        # signs of products of three and of the roots in this lattice
        eps = self.eps
        cf = self.cx[V.F]
        y = eps(cf[V.t3[:, 0]], cf[V.t3[:, 1]]) * eps(cf[V.t3[:, 0]] + cf[V.t3[:, 1]], cf[V.t3[:, 2]])
        E = []
        for j, i, _e, r in V.E:
            a = next(x for x in range(len(V.s.roots)) if np.abs(V.s.roots[x] - r).max() < 1e-9)
            E.append((j, i, eps(np.broadcast_to(cr[a], (len(i), m)), cf[i]), r))
        self.sign = same_signs(V, V.t3, y, E)
        self.E = E
        self.key = {tuple(z): i for i, z in enumerate(self.X[:, :42].tolist())}
        self.conj = np.array([self.key[tuple((-z[:42]).tolist())] for z in self.X])
        pickle.dump({x: y for x, y in self.__dict__.items() if x != "V"}, open(keep, "wb"))

    def eps(self, a, b):
        return 1 - 2 * (((a @ self.Tr) * b).sum(-1) % 2)

    def zero(self, v):
        """zero picture of the exponential v (coordinates): vectors and coefficients (right norm 2, so whole norm 2 - 2 = 0 from 2)"""
        w = self.ct + v
        nrm = np.einsum("ij,jk,ik->i", self.ct, self.G, self.ct) / 2 + self.ct @ self.G @ v      # half the change of the norm
        ok = np.abs(nrm + 1) < 1e-9
        return w[ok], self.c[ok] * self.eps(self.ct[ok], np.broadcast_to(v, self.ct[ok].shape))

    @staticmethod
    def area(A, Ab, B, Bb, x, y):
        """integral of z^A zbar^Ab (1-z)^B (1-zbar)^Bb / pi, exponents moved by x and y"""
        import mpmath as mp
        g, r = mp.gamma, mp.rgamma
        return g(1 + A + x) * g(1 + B + y) * g(-Ab - Bb - 1 - x - y) * r(-Ab - x) * r(-Bb - y) * r(A + B + 2 + x + y)

    def matrix(self, f, group, size=1e-4, ratio=-.5, parts=None):
        """K[i', i] on the states GROUP (indices of p.b); f in the signs of V"""
        import mpmath as mp
        mp.mp.dps = 40
        V, met = self.V, self.met
        y_, h, Z, low = mp.mpf(size), {}, {}, {}
        x_ = y_ * ratio
        for n_ in np.flatnonzero(np.abs(f) > 1e-9):                          # background: V_J with f, its conjugate with conj(f)
            i = int(V.F[n_])
            a = complex(f[n_] * self.sign[n_])
            j, v = int(self.conj[i]), self.cx[i]
            h[i], h[j] = a, a.conjugate()
            w, c = Z[i] = self.zero(v)
            Z[j] = -w, c.conj() * self.eps(w, -w)                            # exact hermitian conjugate, and the same for the lower picture
            low[i], low[j] = (1, v, 1), (-1, -v, int(self.eps(v, -v)))
        nn = {i: (np.abs(Z[i][1])**2).sum() for i in h}
        byp = collections.defaultdict(list)
        for i in h:
            byp[tuple(self.X[i, :33])].append(i)
        L = lambda a, b: float(a[:33] @ b[:33]) / 72**2
        Rr = lambda a, b: -float(a[33:42] @ met[33:42, 33:42] @ b[33:42])
        TX = {i: Z[i][0] @ self.B for i in h}
        memo, out = {}, np.zeros((len(group),) * 2, complex)

        def area(A, Ab, B, Bb):
            k = round(A, 6), round(Ab, 6), round(B, 6), round(Bb, 6)
            if k not in memo:
                fr = mp.mpf(round(A * 72)) / 72                              # exact fractions: differences are whole
                memo[k] = self.area(fr, fr + round(Ab - A), round(B) if abs(B - round(B)) < 1e-6 else mp.mpf(round(B * 72)) / 72, (round(B) if abs(B - round(B)) < 1e-6 else mp.mpf(round(B * 72)) / 72) + round(Bb - B), x_, y_)
            return memo[k]
        for n2, i2 in enumerate(group):
            for n1, i1 in enumerate(group):
                need, tot = self.X[i2] - self.X[i1], mp.mpc(0)
                v1, v2 = self.cx[i1], self.cx[i2]
                for J in h:                                                  # J next to chi (at z), K_ at 1
                    for K_ in byp.get(tuple(need[:33] - self.X[J, :33]), ()):
                        A, B = L(self.X[J], self.X[i1]), L(self.X[J], self.X[K_])
                        am = mp.mpc(0)
                        s0 = int(self.eps(v2, -v2))
                        for a, (wa, ca) in enumerate(zip(*Z[J], strict=True)):
                            hit = np.flatnonzero((wa + Z[K_][0] == v2 - v1).all(1))
                            for b in hit:
                                wb, cb = Z[K_][0][b], Z[K_][1][b]
                                s = s0 * int(self.eps(-v2, wb)) * int(self.eps(-v2 + wb, wa)) * int(self.eps(-v2 + wb + wa, v1))
                                am += s * complex(ca * cb) * area(A, Rr(TX[J][a], self.X[i1]), B, Rr(TX[J][a], TX[K_][b])) / float(np.sqrt(nn[J] * nn[K_]))
                        if low[J][0] + low[K_][0] == 0 and (self.X[J, 33:42] + self.X[K_, 33:42] == need[33:42]).all():
                            # piece k.psi of both: same exponentials in the lower picture, one more (1 - zbar)^-1, factor of the momenta
                            (_, wa, sa), (_, wb, sb) = low[J], low[K_]
                            s = s0 * sa * sb * int(self.eps(-v2, wb)) * int(self.eps(-v2 + wb, wa)) * int(self.eps(-v2 + wb + wa, v1))
                            am -= s * y_ * area(A, Rr(self.X[J], self.X[i1]), B, Rr(self.X[J], self.X[K_]) - 1)
                        tot += am * h[J] * h[K_]
                        if parts is not None:
                            parts.append((n2, n1, J, K_, -complex(am) / 2))
                out[n2, n1] = -complex(tot) / 2
        return out


def cross(k, *what):
    """mass matrices of the eights along directions, with the cross terms; control: the same amplitude for the (1,2,2) and for our other ordinary charged scalars against the Hessian of V"""
    Q = Four(k)
    V = Q.V
    p, g = V.p, V.g
    lab = np.round(p.b @ g.all.T).astype(int)
    hel = p.br[:, 6:].sum(1)
    e0 = np.flatnonzero((hel == 0) & (p.b @ g.all.T > -1e-6).all(1))
    kinds = C(tuple(lab[i].tolist()) for i in e0)
    print("string", k, "highest weights of the eights", dict(kinds))
    ho = [tuple(l.tolist()) for l in lab[np.abs(hel) == 6] if (l >= 0).all() and l.any()]
    for w in what:
        f = point(V, w)
        V.use = 0 * V.mu
        print("direction", w, "| tree V", f"{V.value(f):.1e}", flush=True)
        for l, _ in C(ho).most_common(4):
            G = [i for i in np.flatnonzero((lab == l).all(1)) if abs(hel[i]) == 6]
            M = Q.matrix(f, G)
            H = np.zeros_like(M)
            for a, i in enumerate(G):                                        # second derivatives of V in the same states
                good = hel[i] == 6
                n_ = V.at[i if good else int(Q.conj[i])]
                for s, e in ((1, 1e-4), (1j, 1e-4)):
                    d = np.zeros(len(f), complex)
                    d[n_] = s * e
                    dg = (V.value(f + d, True)[1] - V.value(f - d, True)[1]) / 2 / e
                    dg = np.array([dg[V.at[j]] * Q.sign[V.at[j]] if hel[j] == 6 else dg[V.at[int(Q.conj[j])]].conj() * Q.sign[V.at[int(Q.conj[j])]] * Q.eps(Q.cx[j], -Q.cx[j]) for j in G])
                    H[:, a] += dg * (np.conj(s) if good else s) / 2 * Q.sign[n_] * (1 if good else Q.eps(Q.cx[i], -Q.cx[i]))
            off = ~np.eye(len(G), dtype=bool)
            print("   control, charge", l, "states", len(G), "| largest off-diagonal of V", np.abs(H[off]).max().round(4) if len(G) > 1 else 0, "| amplitude minus V, diagonal and off", np.abs((M - H)[~off]).max().round(4), np.abs((M - H)[off]).max().round(4) if len(G) > 1 else 0, "| k", np.linalg.eigvalsh(M).round(3).tolist(), np.linalg.eigvalsh(H).round(3).tolist(), flush=True)
        for l in kinds:
            G = [i for i in np.flatnonzero((lab == l).all(1)) if hel[i] == 0]
            M, M2 = Q.matrix(f, G), Q.matrix(f, G, ratio=.3)
            e = np.linalg.eigvalsh((M + M.conj().T) / 2)
            print("   eights", l, "fields", [int(i) for i in G], "| diagonal", np.diag(M).real.round(4).tolist(), "| off-diagonal, largest", np.abs(M - np.diag(np.diag(M))).max().round(4), "| hermitian to", f"{np.abs(M - M.conj().T).max():.0e}", "other limit", f"{np.abs(M - M2).max():.0e}", "| k", e.round(4).tolist(), "sum k^2", round(float((e**2).sum()), 4), flush=True)


def safe(k, path, out, least=".004", steps="150", cheap="0"):
    """among the zeros of D and F on the fields of PATH (sum u = 1, every u above LEAST): the one whose lightest eight is heaviest; CHEAP = 1: the one of least one-loop slope with no negative eight; 2: without looking at the eights"""
    Q = Four(k)
    V = Q.V
    p = V.p
    z = pickle.load(open(path, "rb"))
    a = [V.at[i] for i in z["fields"]]
    Z = Zero(V, a)
    lab = np.round(p.b @ V.g.all.T).astype(int)
    e0 = np.flatnonzero((p.br[:, 6:].sum(1) == 0) & (p.b @ V.g.all.T > -1e-6).all(1))
    G = [int(i) for i in e0 if (lab[i] == lab[e0[0]]).all()]
    f, parts = np.zeros(len(V.F), complex), []
    f[a] = z["phi"]
    M0 = Q.matrix(f, G, parts=parts)
    n = Z.n
    slot = {int(i): (m, 0) for m, i in enumerate(z["fields"])} | {int(Q.conj[i]): (m, 1) for m, i in enumerate(z["fields"])}
    T = np.zeros((4, 4, 2 * n, 2 * n), complex)
    for i, j, J, K_, c in parts:
        (x, s), (y, r) = slot[J], slot[K_]
        T[i, j, x + n * s, y + n * r] += c
    sg = Q.sign[a]

    def mat(x):
        h = (x[:n] + 1j * x[n:]) * sg
        h = np.r_[h, h.conj()]
        M = np.einsum("ijab,a,b->ij", T, h, h)
        return (M + M.conj().T) / 2
    x = np.r_[z["phi"].real, z["phi"].imag]
    print("tensor against the matrix", np.abs(mat(x) - M0).max().round(8), "| trace of the even zero", np.trace(mat(x)).real.round(4))
    rng, best = np.random.default_rng(4), None
    lo = float(least)

    def val(y):
        y = y / np.linalg.norm(y)
        u = y[:n]**2 + y[n:]**2
        e = np.linalg.eigvalsh(mat(y))[0]
        return (-float(V.mu[a] @ u) - (3 * max(0., -e) if int(cheap) == 1 else 0) if int(cheap) else e) - 20 * np.maximum(lo - u, 0).sum()
    for run in range(4):
        y = x if run == 0 else Z.sharp(x + .05 * rng.normal(size=2 * n))
        y, h = y / np.linalg.norm(y), .05
        for _ in range(int(steps)):
            J = np.vstack([Z.jac(y), 2 * y])
            s, Vt = np.linalg.svd(J)[1:]
            N = Vt[(s > 1e-7).sum():]
            g = np.array([(val(y + 1e-6 * d) - val(y - 1e-6 * d)) / 2e-6 for d in N])
            g = g + .3 * np.linalg.norm(g) * rng.normal(size=len(g)) / np.sqrt(len(g))      # the least eigenvalue has corners
            d = N.T @ g / np.linalg.norm(g)
            for h in h * np.array([2, 1, .5, .25, .125]):  # noqa: B020
                w = Z.sharp(y + h * d, 8)
                w = w / np.linalg.norm(w)
                if np.abs(Z.eq(w)).max() < 1e-11 and val(w) > val(y):
                    y = w
                    break
            h = max(min(h, .2), 1e-5)
        u = y[:n]**2 + y[n:]**2
        print("   run", run, "least k of the eights", np.linalg.eigvalsh(mat(y)).round(4).tolist(), "value", round(float(val(y)), 4), "| u from", u.min().round(4), "to", u.max().round(4), "| slope", round(float(V.mu[a] @ u), 4), flush=True)
        if best is None or val(y) > val(best):
            best = y
    pickle.dump(dict(z, phi=best[:n] + 1j * best[n:]), open(out, "wb"))


def shape():
    """V / g^2 = mu t + g^2 t^2 / (64 pi^2) [B ln(g^2 t) + S + B c]: where it is least, for the numbers of beta and cross; c = heavy states (0.22 if they count as a cut at tau2 = 1)"""
    eight = lambda k: (32 * sum(x**2 for x in k), 32 * sum(x**2 * np.log(abs(x)) for x in k))
    data = {"six fields": (.0012, 3.8889, -.0223, (-.0761, -.0761, .0761, .0761)), "35 fields, even": (.0216, 2.8097, -2.7995, (-.0568, -.0008, .0316, .0735)), "35 fields, eights positive": (.0250, 3.0274, -3.1280, (.0169, .0169, .0416, .0496))}
    t = np.geomspace(1e-4, 200, 200001)
    for nm, (mu0, B0, S0, k) in data.items():
        b, s = eight(k)
        B, S = B0 + b, S0 + s
        neg = min(k)
        print(nm, "| B", round(B, 2), "S / B", round(S / B, 2), "| eight turns negative at sum |phi|^2 =", round(.088 / -neg, 2) if neg < 0 else "never")
        for mu in ((.0007, .0012, .0017) if mu0 == .0012 else (mu0,)):
            for c in (-1, 0, .22, 1):
                V = mu * t + .37 * t**2 / 64 / np.pi**2 * (B * np.log(.37 * t) + S + B * c)
                d = np.flatnonzero(np.diff(np.sign(np.diff(V))) > 0)
                i = d[-1] + 1 if len(d) else 0
                print("   mu", mu, "c", c, "| minimum at t =", round(float(t[i]), 2) if i else "0 only", "V / g^2 there", f"{V[i]:.1e}" if i else "", "| mean field x", round(.9 * float(np.sqrt(t[i] / (6 if "six" in nm else 35))), 2) if i else "")


def start(k, fields, breakers, out, tries="30"):
    """zero of D and F on a list of fields, every one on; then the most even one"""
    V = Full(k)
    on, br = ([int(i) for i in z.split(",")] for z in (fields, breakers))
    Z, rng, best, kinds = Zero(V, [V.at[i] for i in on]), np.random.default_rng(1), None, C()
    n = Z.n
    for _ in range(int(tries)):
        x = rng.normal(size=2 * n) / np.sqrt(2 * n)
        for _it in range(60):
            r = np.r_[Z.eq(x), x @ x - 1]
            if np.abs(r).max() < 1e-14:
                break
            d = np.linalg.lstsq(np.vstack([Z.jac(x), 2 * x]), -r, rcond=1e-8)[0]
            x = x + d * min(1, .3 / np.abs(d).max())
        u = x[:n]**2 + x[n:]**2
        ok = np.abs(r).max() < 1e-11
        kinds["zero" if ok else "none", int((u > 1e-4).sum())] += 1
        if ok and (best is None or u.min() > (best[:n]**2 + best[n:]**2).min()):
            best = x
    print("searches", dict(kinds), flush=True)
    y = even(Z, best, 150)
    u = y[:n]**2 + y[n:]**2
    print("most even zero", f"{np.abs(Z.eq(y)).max():.1e}", "real dimension, gauge orbit", *Z.dimension(y)[:2], "| u from", u.min().round(4), "to", u.max().round(4), "| mean mu", V.mu[Z.a].mean().round(4), "slope", round(float(V.mu[Z.a] @ u / u.sum()), 4))
    print("   mu of each", {i: round(float(V.mu[V.at[i]]), 4) for i in on})
    pickle.dump(dict(fields=on, breakers=br, kind=(), phi=(y[:n] + 1j * y[n:]) / np.linalg.norm(y)), open(out, "wb"))


def coloured(k, path, sizes="5,20"):
    """masses^2 (units g^2 M_s^2) of our charged scalars with the fields of PATH on at sum |phi|^2 = T: one-loop mass at the empty point + tree + shift of D and F that the one-loop forces cause (the flat part of those forces is left aside)"""
    V = Full(k)
    z = pickle.load(open(path, "rb"))
    n = len(V.F)
    f = np.zeros(n, complex)
    f[[V.at[i] for i in z["fields"]]] = z["phi"]
    V.use = 0 * V.mu
    w, X = np.linalg.eigh(V.hessian(f))
    F = np.r_[(V.mu * f).real, (V.mu * f).imag]
    hard = w > 1e-7
    c = X.T @ F
    d = -X[:, hard] @ (c[hard] / w[hard])
    flat = X[:, ~hard] @ c[~hard]
    d = d[:n] + 1j * d[n:]
    print("massive directions", int(hard.sum()), "least k", w[hard].min().round(4), "| size of the one-loop force", np.linalg.norm(F).round(4), "its flat part", np.linalg.norm(flat).round(4), "mean slope", round(float(V.mu @ np.abs(f)**2), 4))
    lab = V.P @ V.g.all.T
    hi = (lab > -1e-6).all(1)
    names = [V.name(i) for i in range(n)]
    for t in map(float, sizes.split(",")):
        h = np.sqrt(t) * f + d / np.sqrt(t)
        D = np.abs(h)**2 @ V.P / 2
        for nm in sorted({names[i] for i in np.flatnonzero(hi)} - {"(1,1,1)"}):
            G = [i for i in np.flatnonzero(hi) if names[i] == nm]
            if not G or np.abs(lab[G]).max() < 1e-6:
                continue
            V.use = V.mu
            # the same charges may sit in conjugate fields of the other weight: take the block of G with all fields it mixes with
            K = np.zeros((2 * n, 2 * len(G)))
            for a, i in enumerate(G):
                for s, e in ((0, 1e-4), (1, 1e-4j)):
                    u = np.zeros(n, complex)
                    u[i] = e
                    g = (V.value(h + u, True)[1] - V.value(h - u, True)[1]) / 2e-4
                    K[:, a + s * len(G)] = np.r_[g.real, g.imag]
            mix = sorted({int(q % n) for q in np.flatnonzero(np.abs(K).max(1) > 1e-7)} | set(G))
            B = np.zeros((2 * len(mix), 2 * len(mix)))
            for a, i in enumerate(mix):
                for s, e in ((0, 1e-4), (1, 1e-4j)):
                    u = np.zeros(n, complex)
                    u[i] = e
                    g = (V.value(h + u, True)[1] - V.value(h - u, True)[1]) / 2e-4
                    B[:, a + s * len(mix)] = np.r_[g[mix].real, g[mix].imag]
            V.use = 0 * V.mu
            e, Y = np.linalg.eigh((B + B.T) / 2)
            own = [(round(float(e[q]), 4), int(V.F[mix[int(np.argmax(Y[:len(mix), q]**2 + Y[len(mix):, q]**2))]])) for q in range(0, len(e), 2)]
            print("   T", t, nm, "fields", [(int(V.F[i]), round(float(V.mu[i]), 4), round(float(V.P[i] @ D), 4)) for i in G], "(number, one loop, D shift) | masses^2 (value, main field)", own[:10], flush=True)


def colour(k, path, out, paired="", steps="80", starts="4"):
    """is there a D shift, and a zero of D and F on the fields of PATH that causes it, with no coloured field of negative mass^2?  Coloured fields without mass from products of three; the breaker of the right-handed force may be negative; PAIRED: fields that longer products join (build_pot20.py held)"""
    V = Full(k)
    V.use = 0 * V.mu
    z = pickle.load(open(path, "rb"))
    n0 = len(V.F)
    names = np.array([V.name(i) for i in range(n0)])
    hi = (V.P @ V.g.all.T > -1e-6).all(1)
    a = [V.at[i] for i in z["fields"]]
    Z = Zero(V, a)
    n = Z.n
    f = np.zeros(n0, complex)
    f[a] = z["phi"]
    w = np.abs(f) > 1e-9
    heavy = {i for t in V.three for i, j, l in itertools.permutations(t) if w[j] and not w[i] and not w[l]}     # joined at tree level
    X = [i for i in np.flatnonzero(hi) if names[i] in ("(4,2,1)", "(4b,2,1)", "(6,1,1)", "(4,1,2)", "(4b,1,2)") and i not in heavy and str(int(V.F[i])) not in paired.split(",")]
    print("coloured fields without mass at tree level", [(int(V.F[i]), str(names[i]), round(float(V.mu[i]), 4)) for i in X])

    def lp(X):
        m = len(X)
        r = linprog(np.r_[np.zeros(33), -1], A_ub=np.c_[-V.P[X], np.ones(m)], b_ub=V.mu[X], A_eq=np.c_[V.g.all, np.zeros(len(V.g.all))], b_eq=np.zeros(len(V.g.all)), bounds=[(None, None)] * 33 + [(None, 1)], method="highs")
        return None if r.x is None else round(-r.fun, 4), [int(V.F[i]) for i, c in zip(X, r.ineqlin.marginals, strict=True) if c < -1e-9] if r.x is not None else []
    no_right = [i for i in X if names[i] not in ("(4,1,2)", "(4b,1,2)")]
    left = [i for i in X if names[i] in ("(4,2,1)", "(4b,2,1)")]
    for nm, S in (("all coloured", X), ("without those that may break the right-handed force", no_right), ("(4,2,1) and its mirror", left)):
        print("   best least mass^2 over every D shift that leaves our forces alone,", nm, *lp(S))

    for s in itertools.combinations(no_right, 3):
        if np.abs(V.P[list(s)].sum(0)).max() < 1e-9 or np.abs(np.linalg.lstsq(V.g.all.T, V.P[list(s)].sum(0), rcond=None)[0] @ V.g.all - V.P[list(s)].sum(0)).max() < 1e-9:
            print("   three whose charges outside our forces add up to zero", [int(V.F[i]) for i in s], "sum of masses^2", round(float(V.mu[list(s)].sum()), 4))

    def shift(y):
        """D = sum p u / 2 that answers the one-loop forces at the zero y (sum u = 1)"""
        J = Z.jac(y)
        c = 2 * np.r_[V.mu[a] * y[:n], V.mu[a] * y[n:]]
        J = J * weight[:, None]
        r = -.5 * np.linalg.lstsq(J.T, c, rcond=1e-7)[0]
        return r[:Z.Q.shape[1]] @ basis

    # D in Zero.eq are u @ Q along orthonormal combinations of the charges: V = 1/4 |u P|^2, weight 1; products: F weight 1, roots 1/sqrt2
    _u, s, vt = np.linalg.svd(V.P[a], full_matrices=False)
    basis = vt[s > 1e-9]
    m0 = len(Z.eq(np.ones(2 * n)))
    nq, nr = Z.Q.shape[1], 2 * len(Z.E)
    weight = np.r_[np.ones(nq), np.ones(m0 - nq - nr), np.full(nr, 1 / np.sqrt(2))]
    who = no_right
    mass = lambda y: V.mu[who] + V.P[who] @ shift(y)
    x = np.r_[z["phi"].real, z["phi"].imag]
    print("start: masses^2", {int(V.F[i]): round(float(v), 4) for i, v in zip(who, mass(x), strict=True)}, flush=True)
    rng, best = np.random.default_rng(6), None

    def val(y):
        y = y / np.linalg.norm(y)
        return mass(y).min() - 5 * np.maximum(.002 - y[:n]**2 - y[n:]**2, 0).sum()
    for run in range(int(starts)):
        y = x if run == 0 else Z.sharp(x + .1 * rng.normal(size=2 * n))
        y, h = y / np.linalg.norm(y), .05
        for _ in range(int(steps)):
            s, Vt = np.linalg.svd(np.vstack([Z.jac(y), 2 * y]))[1:]
            d = (rng.normal(size=(len(Vt) - (s > 1e-7).sum())) @ Vt[(s > 1e-7).sum():])
            d /= np.linalg.norm(d)
            for c in (h, -h, h / 4, -h / 4):
                q = Z.sharp(y + c * d, 6)
                q = q / np.linalg.norm(q)
                if np.abs(Z.eq(q)).max() < 1e-11 and val(q) > val(y):
                    y, h = q, min(abs(c) * 2, .2)
                    break
            else:
                h = max(h / 1.5, 1e-3)
        u = y[:n]**2 + y[n:]**2
        print("   run", run, "least coloured mass^2", round(float(mass(y).min()), 4), {int(V.F[i]): round(float(v), 4) for i, v in zip(who, mass(y), strict=True)}, "| u from", u.min().round(4), "slope", round(float(V.mu[a] @ u), 4), flush=True)
        if best is None or val(y) > val(best):
            best = y
            pickle.dump(dict(z, phi=best[:n] + 1j * best[n:]), open(out, "wb"))


def stop():
    """the six fields 46, 52, 595, 610, 673, 679 with equal a = g phi: V = -6 m a^2 + (6 a^2)^2 / (64 pi^2) [B ln(6 a^2) + S + B c] + 6 lam^2 a^10 / g^2, last term from build-hold; does the fourth order move the stop?"""
    k = (-.2462, -.0873, .0721, .0946)
    B = .6914 + 32 * sum(x**2 for x in k)
    S = .0284 + 32 * sum(x**2 * np.log(abs(x)) for x in k)
    print("B", round(B, 2), "S / B", round(S / B, 2), "| eights negative from sum |phi|^2 =", round(.088 / .2462, 2), ", each phi =", round(float(np.sqrt(.088 / .2462 / 6)), 2))
    a = np.geomspace(1e-3, 3, 300001)
    for lam in (.1, 1, 10):
        out = []
        for c in (None, -1, 0, .22, 1):
            V = -6 * .0023 * a**2 + 6 * lam**2 * a**10 / .37
            if c is not None:
                V = V + (6 * a**2)**2 / 64 / np.pi**2 * (B * np.log(6 * a**2) + S + B * c)
            i = int(np.argmin(V))
            out.append(("without" if c is None else c, round(float(a[i]), 3), round(float(a[i] / .61), 2), float(f"{V[i]:.1e}")))
        print("lambda", lam, "| (c, a = g phi, phi / M_s, V / M_s^4)", out)


if __name__ == "__main__":
    dict(space=space, quartic=quartic, real=real, beta=beta, eights=eights, cross=cross, safe=safe, shape=shape, start=start, coloured=coloured, colour=colour, stop=stop)[sys.argv[1]](*sys.argv[2:])
