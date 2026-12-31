# ruff: noqa: E501, E741
"""build-twosizes: pairs light because their charge is broken late: complete search  (report build-twosizes.md)

string445 PATH OUT FACTORS : writes the problem of (29,90,254,0,445) for build_twosizes.cpp; FACTORS: errors allowed to the brake, 1 or .2 1 5
string72 PATH OUT FACTORS : the same for M72 (PATH = data/build_pure8.txt)
right PATH : do the left charges decide alone which products are allowed at some order?
MOTHER=13,26,31 place I,J,M,E,Q OUT FACTORS : the same for a place of build-nine31
need PROBLEM : how many light pairs of every kind the forces ask
sizes PROBLEM FOUND : for the sets written by build_twosizes with LIST=1, the sizes that come out of the brake and the miss with them
"""
import collections
import sys
import warnings

import build_lepton as BL
import build_m74 as A
import numpy as np
from scipy.optimize import linear_sum_assignment, linprog
from sixth_susy_parity import coordinates

warnings.filterwarnings("ignore")


def kinds(c, w, y):
    """{(colour 3 or 1, weak 2 or 1, 6Y): (copies, mirrors)} of every kind with a mirror"""
    out = {}
    for col in (3, 1):
        for wk in (2, 1):
            I = np.flatnonzero((c == ((1, 0) if col == 3 else (0, 0))).all(1) & (w == wk - 1))
            J = np.flatnonzero((c == ((-1, 0) if col == 3 else (0, 0))).all(1) & (w == 1 - wk))
            for v in sorted({*y[I], *(-y[J])}):
                if col == 1 and (v < 0 or v == 0 and wk == 1):
                    continue
                a, b = I[abs(y[I] - v) < .02], J[abs(y[J] + v) < .02]
                if len(a) and len(b):
                    out[col, wk, float(v)] = a, b
    return out


def number(k, I, J):
    """extra pairs of a kind: one pair (1, 2, 3) is the light Higgs; (1, 2, 0) is its own mirror"""
    return len(I) // 2 if k == (1, 2, 0.) else min(len(I), len(J)) - (k == (1, 2, 3.))


def forces(kY, cox, ks, factor=(1.,), step=.05):
    """[(log10 m, inverse couplings minus that of the brake, shift of one pair of each kind that weighs m)]"""
    k, out, L, l10 = np.array([1, 1, kY]), [], np.log10, np.log(10) / 2 / np.pi
    a0 = np.array([1 / .1180, 127.95 * .23122, 127.95 * (1 - .23122)])
    # a light hidden pair N + N* lowers the scale of the brake by (mass / M)^(1 / C): the same as three equal shifts of the other sign (kind (0, 0, 0))
    S = np.array([(w if c == 3 else 0, c if w == 2 else 0, 2 * c * w * (y / 6)**2) if c else -k for c, w, y in ks]) / k * l10
    for m in np.arange(6., 12.55, step):
        for f in factor:
            lo, hi = .5, 200.
            for _ in range(60):
                y = (lo + hi) / 2
                lo, hi = (y, hi) if 1.1e18 * y**.5 * np.exp(-2 * np.pi * y / cox) > 10**m * f and y > cox / 12.6 else (lo, y)
            out.append((m, (a0 + l10 * (np.array([7, 19 / 6, -41 / 6]) * (m - L(91.19)) + np.array([3, -1, -11]) * (17.7 - m))) / k - lo, S * (17.7 - m)))
    return out


def problem(P, frame, c, w, y, N, kY, cox, out, factor=(1.,), hidden=None, roots=()):
    """file for build_twosizes.cpp: whole charges of the pairs, kinds of neutral fields (whole and plain charges), forces for every m"""
    _, f = coordinates(P, frame)
    X, F = f(P), kinds(c, w, y)
    if hidden:
        F[0, 0, 0.] = hidden
    full = {k: number(k, *v) for k, v in F.items()}
    F = {k: F[k] for k, n in full.items() if n}
    ks = list(F)
    many = collections.Counter(BL.key(P[i]) for i in N)
    N = np.array(list({BL.key(P[i]): i for i in N}.values()))
    q = np.linalg.svd(P[N])[2][:np.linalg.matrix_rank(P[N], tol=1e-6)]
    A0 = P.sum(0)
    q = q if np.abs(A0).max() < 1e-6 else np.linalg.svd(np.vstack([P[N], A0]))[2][:np.linalg.matrix_rank(np.vstack([P[N], A0]), tol=1e-6)]
    B = forces(kY, cox, ks, factor)
    with open(out, "w") as g:
        print(X.shape[1], len(ks), *[f"{full[k]} {int(k == (1, 2, 0.))}" for k in ks], file=g)
        for K in [K for k in ks for K in F[k]]:
            print(len(K), file=g)
            for i in K:
                print(*X[i], file=g)
        print(len(N), len(q), file=g)
        for i in N:
            print(*X[i], *np.round(P[i] @ q.T, 12), file=g)
        print(*((0,) if np.abs(A0).max() < 1e-6 else (1, *(A0 @ q.T / np.linalg.norm(A0)))), file=g)
        print(len(B), file=g)
        for m, a, D in B:
            print(round(m, 3), *a, *D.ravel(), file=g)
        W = weyl(P[N], roots)
        print(len(W), file=g)
        for t in W:
            print(*t, file=g)
        print(*[many[BL.key(P[i])] for i in N], file=g)                      # copies of every kind; the rest only for `sizes`
        print(kY, cox, *[z for k in ks for z in k], file=g)
    print("kinds (colour, weak, 6Y): extra pairs", {k: full[k] for k in ks}, "kinds of neutral fields", len(N), "hidden rotations of them", len(W), "rank", len(q), "anomaly", round(float(np.linalg.norm(A0)), 4))
    return N


def weyl(p, roots, most=2000):
    """permutations of the kinds of neutral fields made by the reflections in hidden roots (gauge copies of the same choice)"""
    at, gen = {BL.key(v): i for i, v in enumerate(p)}, set()
    for a in roots:
        t = tuple(at.get(BL.key(v - 2 * (v @ a) / (a @ a) * a), -1) for v in p)
        if -1 not in t:
            gen.add(t)
    out = {tuple(range(len(p)))}
    new = list(out)
    while new and len(out) < most:
        new = [z for z in {tuple(t[i] for i in x) for x in new for t in gen} if z not in out]
        out |= set(new)
    return sorted(out) if len(out) <= most else [tuple(range(len(p)))]


def hidden_roots(M):
    ours = np.vstack([M.c, M.w, M.Y[None]])
    return M.g[(np.abs(M.g @ ours.T) < 1e-6).all(1)]


def string445(path, out, *factor):
    M = A.load(path)
    P = M.P
    return problem(P, np.vstack([M.c, M.w]), np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int), np.round(6 * P @ M.Y, 2) + 0., M.at["N"], 13 / 6, 6., out, tuple(map(float, factor)) or (1.,), roots=hidden_roots(M))


def string72(path, out, *factor):
    """M72; PATH = data/build_pure8.txt"""
    import sixth_lattices_tests as T
    M = T.model("d4", next(q for q in T.read(path) if q["V"] == (17, 0, 78, 54, 95, 1) and abs(q["kY"] - 13 / 6) < 1e-3 and q["up"] and (q["xu"], q["xd"], q["xe"]) == (1, 4, 0)))
    P = M.P
    right(M)
    return problem(P, np.vstack([M.c, M.w]), np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int), np.round(6 * P @ M.Y, 2) + 0., M.at["N"], 13 / 6, 6., out, tuple(map(float, factor)) or (1.,), roots=hidden_roots(M))


def right(M):
    """products with no left charge: what they carry on the right (H, k, sector).  If only whole H, sector 0 mod 6 and roots of the right lattice, the left charges decide alone, at all orders"""
    _, f = coordinates(M.P, np.vstack([M.c, M.w]))
    X = f(M.P)
    Z = np.c_[X, np.round(6 * M.h).astype(int), np.asarray(M.K).reshape(-1, 1), np.round(6 * M.k).astype(int)]
    n = X.shape[1]
    R = np.array([b[n:] for c, b in hermite(Z) if c >= n])
    H, K, k = R[:, :3], R[:, 3], R[:, 4:] / 6
    print("products without left charge: generators", len(R), "| H whole", bool((H % 6 == 0).all()), "| sector 0 mod 6", bool((K % 6 == 0).all()), "| k^2 of the generators", collections.Counter((k * k).sum(1).round(3).tolist()), "| products of k whole", bool(np.abs(k @ k.T - np.round(k @ k.T)).max() < 1e-2), "rank of k", int(np.linalg.matrix_rank(k)))
    print("   H/6 and sector of each", R[:, :4].tolist())


def place(o, out, *factor):
    """a place of the mother (13,26,31) of build-nine31, given as i,j,m,e,q; build_line3.py (branch build-excess) must be in the path"""
    import build_line3 as L3
    x = L3.look(tuple(map(int, o.split(","))), L3.classes())[1]
    P, sm = x["X"], x["sm"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    print("hidden force", x["force"], "fields", len(P))
    # hidden matter: one state of each multiplet, the top weight, and the lowest one of the conjugates
    hid = next(b for b in L3.blocks(x["g"]) if abs(b @ x["root"].T).max() > .5)
    h, pos = P @ hid.T, (P @ hid.T) @ np.random.default_rng(0).normal(size=len(hid))
    mult = collections.defaultdict(list)
    for i in np.flatnonzero((abs(h) > .1).any(1)):
        mult[(*np.round(P[i] - np.linalg.pinv(hid) @ h[i], 4), str(x["lab"][i]))].append(int(i))
    top, low = [max(v, key=lambda i: pos[i]) for v in mult.values()], [min(v, key=lambda i: pos[i]) for v in mult.values()]
    up = [a for a in top if abs(pos[a] - max(pos[top])) < 1e-4]
    dn = [b for b in low if abs(h[b] + h[up[0]]).max() < 1e-4] if up else []
    print("hidden multiplets", collections.Counter(len(v) for v in mult.values()), "pairs", len(up), len(dn))
    return problem(P, sm[:3], np.round(s * P @ sm[:2].T).astype(int), np.round(s * P @ sm[2]).astype(int), np.round(s * 6 * P @ sm[3], 2) + 0., np.flatnonzero(x["N"]), 5 / 3, {"SO(8)": 6., "SU(6)": 6., "SU(5)": 5.}[x["force"][0]], out, tuple(map(float, factor)) or (1.,), (np.array(up), np.array(dn)) if up else None)


class Problem:
    def __init__(self, path):
        z = open(path).read().split()
        at = iter(z)
        g = lambda n: np.array([int(next(at)) for _ in range(n)])            # noqa: E731
        self.r, nk = g(2)
        self.full, self.own = g(2 * nk).reshape(nk, 2).T
        self.pairs = []
        for _ in range(nk):
            self.pairs.append([g(int(g(1)[0]) * self.r).reshape(-1, self.r) for _ in range(2)])
        n, k = g(2)
        row = [(g(self.r), [float(next(at)) for _ in range(k)]) for _ in range(n)]
        self.N, self.P = np.array([a for a, _ in row]), np.array([b for _, b in row])
        self.A = np.array([float(next(at)) for _ in range(k)]) if g(1)[0] else None
        for _ in range(int(g(1)[0]) * (4 + 3 * nk)):
            next(at)
        g(int(g(1)[0]) * n)
        self.many = g(n)
        self.kY, self.cox = float(next(at)), float(next(at))
        self.ks = [(int(next(at)), int(next(at)), float(next(at))) for _ in range(nk)]
        self.B = {f: forces(self.kY, self.cox, self.ks, (f,), .1) for f in (.2, 1., 5.)}


def hermite(V):
    rows, out, r = [list(map(int, v)) for v in V], [], len(V[0])
    for c in range(r):
        while True:
            z = [v for v in rows if v[c]]
            if len(z) < 2:
                break
            p = min(z, key=lambda v: abs(v[c]))
            for v in z:
                if v is not p:
                    q = v[c] // p[c]
                    v[:] = [a - q * b for a, b in zip(v, p, strict=True)]
        if z:
            out.append((c, np.array(z[0]) * (1 if z[0][c] > 0 else -1)))
        rows = [v for v in rows if v is not (z[0] if z else None) and any(v)]
    return out


def cls(G, V):
    V = np.array(V).reshape(-1, len(G[0][1])).copy()
    for c, b in G:
        V -= (V[:, c] // b[c])[:, None] * b
    return [tuple(v) for v in V.tolist()]


def true_size(p, S):
    """what the brake alone fixes, for one set S of large fields: light neutral fields, the flat direction that the small ones have, n of its shortest term, amounts of every loose pair, least miss by error of the brake"""
    G = hermite(p.N[S])
    zero = (0,) * p.r
    c, d = cls(G, p.N), cls(G, -p.N)
    cnt = collections.Counter()
    for a, m in zip(c, p.many, strict=True):
        cnt[a] += int(m)
    light = {a: n - cnt.get(d[c.index(a)], 0) for a, n in cnt.items() if a != zero}
    light = {a: n for a, n in light.items() if n > 0}                       # the others weigh M in pairs
    k = list(light)
    # plain charges left whole: the part of P orthogonal to the large ones
    Q = np.linalg.svd(p.P[S])[2][np.linalg.matrix_rank(p.P[S], tol=1e-6):]
    q = np.array([p.P[c.index(a)] @ Q.T for a in k]).reshape(len(k), len(Q))
    on = []
    for i in range(len(k)):
        h = linprog(np.ones(len(k)), A_eq=q.T, b_eq=-q[i], bounds=(0, None), method="highs") if q.shape[1] else None
        if h is None or h.status == 0:
            on.append(i)
    add = lambda a, b: cls(G, [np.add(a, b)])[0]                             # noqa: E731
    small = [k[i] for i in on]
    lev, now = {zero: 0}, [zero]
    n = None
    for b in range(1, 9):
        nxt = []
        for a in now:
            for s in small:
                z = add(a, s)
                if z == zero and n is None:
                    n = b
                if z not in lev:
                    lev[z] = b
                    nxt.append(z)
        now = nxt
        if len(lev) > 4000:
            break
    am = []
    for i, (I, J) in enumerate(p.pairs):
        W = np.array([[lev.get(z, 99) for z in cls(G, -(a + J))] for a in I], float)
        f = np.minimum(W / (n - 2), 1.) if n and n > 2 else (W > 0) * 1.
        if p.own[i]:
            f = f.copy()
        a, b = linear_sum_assignment(f)
        am.append(np.sort(f[a, b])[:int(p.full[i]) * (2 if p.own[i] else 1)].sum() / (2 if p.own[i] else 1))
    am = np.array(am)
    e = {f: min((float(np.abs(a - am @ D).max()), round(float(m), 1)) for m, a, D in B) for f, B in p.B.items()}
    return dict(light=sorted(light.values(), reverse=True), flat=len(on), forces=q.shape[1], n=n, amounts=am.round(2).tolist(), miss=e)


def sizes(path, found, most="100000", secs="60"):
    """sizes that nobody chooses, for every set of `LIST=1 build_twosizes`: the large ones in S, the small ones only in fields that S leaves massless"""
    import time
    p, t0, out = Problem(path), time.time(), []
    lines = [z for z in open(found) if z.startswith("FOUND")][:int(most)]
    for j, z in enumerate(lines):
        if time.time() - t0 > float(secs):
            print("STOPPED at", j, "of", len(lines))
            break
        S = np.array(list(map(int, z.split("fields")[1].split())))
        out.append((true_size(p, S), S))
    print("kinds", p.ks, "sets", len(out))
    print("n of the shortest term of the small flat direction (None: no flat direction among the massless fields)", collections.Counter(o["n"] for o, _ in out))
    for f in (1., .2, 5.):
        out.sort(key=lambda t: t[0]["miss"][f][0])                          # noqa: B023
        print("brake x", f, "| sets under 0.5:", sum(o["miss"][f][0] < .5 for o, _ in out), "under 1:", sum(o["miss"][f][0] < 1 for o, _ in out))
        for o, S in out[:4]:
            print("   ", o, "S", S.tolist())


def need(path, margin=".5"):
    """what the forces ask, charges aside: least and most amount of every kind (in pairs that weigh m) with a miss under the margin"""
    p, out = Problem(path), []
    for j in range(len(p.ks)):
        for s in (1, -1):
            best = None
            for _, a, D in p.B[1.]:
                r = linprog(s * np.eye(len(p.ks))[j], A_ub=np.vstack([D.T, -D.T]), b_ub=np.r_[a + float(margin), float(margin) - a], bounds=[(0, int(n)) for n in p.full], method="highs")
                if r.status == 0 and (best is None or r.fun < best):
                    best = r.fun
            out.append(None if best is None else round(s * best, 2))
    print("needs", {k: (int(n), out[2 * j], out[2 * j + 1]) for j, (k, n) in enumerate(zip(p.ks, p.full, strict=True))}, "(pairs there are, least, most)")


if __name__ == "__main__":
    dict(string445=string445, string72=string72, right=lambda q: right(A.load(q)), place=place, sizes=sizes, need=need)[sys.argv[1]](*sys.argv[2:])
