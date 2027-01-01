# ruff: noqa: E501, E731, E741, N803, N806
"""build-readall: the clean strings of build-freeweak read by what they leave, in any block (report build-readall.md)

Needs the lists quiet_0..8.npy of build_freeweak.py and data/build_freeweak_strings.txt (as strings.txt) in the folder RA (default local/readall).
clean SECONDS        : survivors without tachyon or gravitino, with the fingerprint of the spectrum
rest SECONDS         : the same without hidden SU(2)s in Y, for what read has left; writes all.pkl
read SECONDS         : one string of each spectrum: every SU(3) x SU(2) with net three doublets, every Y with three exact families, way out, lock
who SECONDS MIXES    : for the readings that pass: the first group by the rule, by chance, and the twins without the trace
verdict              : conditions on them
final                : odd scalars and lone charged scalars of those with the neutral group first
one LABEL WHICH      : everything about one reading
exact LABEL IDS SECONDS [NX..] : exact masses of chosen scalars
settle LABEL WHICH   : first group with all the exact masses
join K PAIRS G       : do the forces meet
tally FILE           : counts
known                : the same for the eight strings of build-freeweak (control)
"""
import collections
import os
import pickle
import sys
import time

import build_freeweak as FW
import build_twelve as W
import numpy as np

C = collections.Counter
DIR = os.environ.get("RA", "local/readall") + "/"


def prints(s):
    """two hashes of the massless spectrum without block names: of t and of t^7"""
    x = {k: np.array([np.round(((s.out[k][0] @ np.linalg.pinv(y) @ y)**2).sum(1), 2) for _, y, _ in s.G]).reshape(len(s.G), -1).T for k in "fs"}
    names, out = np.array([n for n, _, _ in s.G]), []
    kind = {n: i for i, n in enumerate(sorted(set(names)))}
    num = np.array([kind[n] for n in names])
    for m in (1, 7):
        c = []
        for k in "fs":
            r, sec = s.out[k][1], s.out[k][2]
            o = np.lexsort((x[k], np.broadcast_to(num, x[k].shape))) if len(num) else np.zeros((len(x[k]), 0), int)
            c.append(C(map(tuple, np.c_[r[:, 6:].sum(1), m * sec[:, 0] % 12, np.round(100 * np.take_along_axis(x[k], o, 1))].astype(int).tolist())))
        out.append(hash((tuple(sorted(names)), *(tuple(sorted(z.items())) for z in c))))
    return out


def clean(seconds="100"):
    t0, R, f = time.time(), W.engine("twelve"), DIR + "clean.pkl"
    done, n, L = pickle.load(open(f, "rb")) if os.path.exists(f) else (0, C(), [])
    K = np.vstack([np.load(DIR + f"quiet_{i}.npy") for i in range(9)])
    while done < len(K) and time.time() - t0 < float(seconds):
        z = tuple(K[done].tolist())
        done += 1
        s = W.Gen(FW.vb(z), 12, R)
        t = s.tachyon()
        if t is not None:
            n["tachyon"] += 1
            continue
        if s.gravitini():
            n["gravitino"] += 1
            continue
        n["clean"] += 1
        s.spectrum()
        assert s.extra == 0
        L.append((z, "+".join(sorted(a for a, _, _ in s.G)), *prints(s)))
    pickle.dump((done, n, L), open(f, "wb"))
    print("done", done, "of", len(K), round(time.time() - t0), "s", dict(n), "spectra", len({x[2] for x in L}), "up to t^7", len({frozenset(x[2:]) for x in L}), flush=True)


KEY = lambda x: np.round(np.asarray(x) + 3.3e-7, 5) + 0.                     # off the half steps


def comps(r):
    """simple parts of a set of roots, as lists of rows"""
    left, out = list(range(len(r))), []
    G = np.abs(r @ r.T) > 1e-6
    while left:
        x = {left[0]}
        while True:
            y = {j for j in left if G[j, list(x)].any()}
            if y == x:
                break
            x = y
        out.append(r[sorted(x)])
        left = [i for i in left if i not in x]
    return out


NAME = {6: "SU3", 2: "SU2", 12: "SU4", 20: "SU5", 30: "SU6", 42: "SU7", 56: "SU8", 24: "SO8", 40: "SO10", 60: "SO12", 84: "SO14", 72: "E6", 126: "E7", 240: "E8"}


def spots(s):
    """(name, a, b, c, rows of the factors that hold them) for every colour and weak force inside the kept roots, one of each kind"""
    F = comps(s.roots)
    for i, r in enumerate(F):
        pr = next(((p, q) for p in r[:1] for q in r if abs(p @ q + 1) < 1e-6), None)
        if pr is None:
            continue
        a, b = pr
        for j, q in enumerate(F):
            x = q[(np.abs(q @ a) < 1e-6) & (np.abs(q @ b) < 1e-6)]
            for k in comps(x) if len(x) else []:
                nm = NAME.get(len(r), len(r))
                yield (str(nm) if i == j else f"{nm} x {NAME.get(len(q), len(q))}"), a, b, k[0], {i, j}, F


def classes(P, a, b, c):
    """weights of every multiplet of colour and weak force, read as left-handed (3,2), (3bar,1), (1,2), (1,1) with sign: conjugates count minus"""
    l = np.round(P @ np.array([a, b, c]).T).astype(int)
    at = lambda *w: P[(l == w).all(1)]
    O = np.linalg.qr(np.array([a, b, c]).T)[0].T
    out = []
    for plus, minus in (((1, 0, 1), (0, 1, 1)), ((0, 1, 0), (1, 0, 0)), ((0, 0, 1), None), ((0, 0, 0), None)):
        X = [(x, 1) for x in at(*plus)] + ([(-x, -1) for x in at(*minus)] if minus else [])
        W_ = np.array([x for x, _ in X]).reshape(-1, P.shape[1])
        out.append((W_ - W_ @ O.T @ O, np.array([m for _, m in X])))
    return out


WANT = ({1 / 6: 3}, {-2 / 3: 3, 1 / 3: 3}, {-1 / 2: 3}, {1: 3})


def group(W_, m, odd):
    """equal weights joined; for the kinds that are their own conjugate a weight and its opposite with minus sign are the same"""
    k = np.array(W_)
    if odd and len(k):
        lead = np.array([next((v for v in x if abs(v) > 1e-4), 0) for x in k])
        k, m = k * np.where(lead < 0, -1, 1)[:, None], m * np.sign(lead).astype(int)
    _, at, i = np.unique(KEY(k), axis=0, return_index=True, return_inverse=True) if len(k) else (k, np.zeros(0, int), np.zeros(0, int))
    u = k[at]                                                               # exact values: rounded ones lose answers
    n = np.bincount(i.ravel(), m, len(u)).round().astype(int) if len(k) else np.zeros(0, int)
    return u[n != 0], n[n != 0]


def solve(K, U, most=3.01, clock=20.):
    """every Y = U^T y with three exact families: closed search by branches; (y0, free directions) of each answer; K = classes()"""
    G = [group(W_ @ U.T, m, t > 1) for t, (W_, m) in enumerate(K)]
    d, t0 = len(U), time.time()
    seen, out, todo = set(), [], [(np.zeros(d), np.eye(d))]
    while todo:
        y0, B = todo.pop()
        if time.time() - t0 > clock:
            return out, True
        pick = None
        bad = False
        for t, (u, n) in enumerate(G):
            v = np.c_[u @ y0, u @ B.T] if len(u) else np.zeros((0, 1 + len(B)))
            v, n = group(v, n, t > 1)
            fix = np.abs(v[:, 1:]).max(1, initial=0) < 1e-4
            if fix.all():
                have = {round(float(x), 4): int(k) for x, k in zip(v[:, 0], n, strict=True) if t < 2 or abs(x) > 1e-4}
                want = {round(x, 4): k for x, k in WANT[t].items()}
                if t > 1:
                    have, want = ({abs(x): k * (1 if x > 0 else -1) for x, k in z.items()} for z in (have, want))
                if have != want:
                    bad = True
                    break
            elif pick is None:
                pick = t, v, n, fix
        if bad:
            continue
        if pick is None:
            out.append((y0, B))
            continue
        t, v, n, fix = pick
        i = int(np.argmax(np.where(fix, -1, np.abs(n))))
        eq = [np.r_[v[i, 0] - x, v[i, 1:]] for x in WANT[t]]
        if t > 1:
            eq += [np.r_[v[i, 0] + x, v[i, 1:]] for x in WANT[t]] + [v[i]]
        for j in range(len(v)):
            if j != i and n[i] * n[j] < 0:
                eq.append(v[i] - v[j])
            if j != i and t > 1 and n[i] * n[j] > 0:
                eq.append(v[i] + v[j])
        for e in eq:
            g = e[1:]
            if g @ g < 1e-8:
                continue
            x = -e[0] * g / (g @ g)
            y = y0 + x @ B
            C_ = np.linalg.svd(g[None])[2][1:] @ B
            y = y - (y @ C_.T) @ C_                                        # least norm
            if 2 * y @ y > most + 1e-6:
                continue
            k = (tuple(KEY(y)), tuple(KEY(C_.T @ C_).ravel()))
            if k not in seen:
                seen.add(k)
                todo.append((y, C_))
    return out, False


def support(P):
    """rows of P that take part in some sum with positive weights equal to zero"""
    from scipy.optimize import linprog
    if not len(P):
        return np.zeros(0, int)
    _, at, i = np.unique(KEY(P), axis=0, return_index=True, return_inverse=True)
    u, k = P[at], len(at)
    A = np.hstack([u.T, u.T])                                               # sizes = t + more, t <= 1
    r = linprog(np.r_[-np.ones(k), np.zeros(k)], A_eq=A, b_eq=np.zeros(len(A)), bounds=[(0, 1)] * k + [(0, None)] * k, method="highs")
    return np.flatnonzero((r.x[:k] > 1e-6)[i.ravel()])


def left_of(s, on, a, c):
    """sizes of the forces that hold colour and the weak force once the fields ON are on"""
    G = comps(s.roots if not len(on) else s.roots[np.abs(s.roots @ on.T).max(1) < 1e-6])
    return [next(len(g) for g in G if np.abs(g - q).sum(1).min() < 1e-6) for q in (a, c)]


def out_of(s, a, b, c, Y, F, hold, P, every):
    """(sets of hidden factors that can lock the fractional charges, way out with the lock kept): least lock sets first"""
    import itertools
    X = np.array([a, b, c])
    l = np.round(every @ X.T).astype(int)
    x = every @ Y + (l[:, 0] + 2 * l[:, 1]) / 3 + l[:, 2] / 2
    odd = every[np.abs(x - np.round(x)) > 1e-4]
    hid = [i for i in range(len(F)) if i not in hold and np.abs(F[i] @ Y).max() < 1e-6]
    norm = {i: np.abs(odd @ F[i].T).max(1, initial=0) > 1e-6 for i in hid}
    Z = P[(np.abs(P @ X.T).max(1) < 1e-6) & (np.abs(P @ Y) < 1e-6)]
    best, locks = None, 0
    for m in range(len(hid) + 1):
        for H in itertools.combinations(hid, m):
            if len(odd) and not np.any([norm[i] for i in H] or [np.zeros(len(odd), bool)], 0).all():
                continue
            locks += 1
            z = Z if not H else Z[np.abs(Z @ np.vstack([F[i] for i in H]).T).max(1) < 1e-6]
            on = z[support(z)]
            size = left_of(s, on, a, c)
            got = (size == [6, 2], tuple(sorted(NAME.get(len(F[i]), len(F[i])) for i in H)), tuple(size), len(np.unique(KEY(on), axis=0)), on)
            if best is None or got[0] and not best[0]:
                best = got
            if got[0]:
                return len(odd), locks, best
        if locks and m > 3:
            break
    return len(odd), locks, best


def reading(z, clock=5., quick=False, plain=False):
    """every reading of one string"""
    s = W.Gen(FW.vb(z), 12, W.engine("twelve")).spectrum()
    f, sc = s.out["f"], s.out["s"]
    P0 = s.fermions()[0]
    P = sc[0][sc[1][:, 6:].sum(1) > 0]
    every = np.vstack([f[0], sc[0]])
    basis = np.linalg.svd(np.vstack([P0, s.roots]), full_matrices=False)
    basis = basis[2][basis[1] > 1e-6]
    res, n, cut = [], C(), 0
    for nm, a, b, c, hold, F in spots(s):
        n["places"] += 1
        K = classes(P0, a, b, c)
        net = int(K[0][1].sum())
        n["net doublets", abs(net)] += 1
        if abs(net) != 3:
            continue
        z0 = P[np.abs(P @ np.array([a, b, c]).T).max(1) < 1e-6]
        way = left_of(s, z0[support(z0)], a, c) == [6, 2]                      # can it be freed at all, before asking for Y
        n["net three", nm, "way out" if way else "closed"] += 1
        if quick or not way:
            continue
        if net < 0:
            a, b, c = -a, -b, -c
            K = classes(P0, a, b, c)
        ans = []
        for one in [None] if plain else [None, *(i for i, x in enumerate(F) if i not in hold and len(x) == 2)]:   # Y with a part in at most one hidden SU(2)
            fix = [a, b, c, *(r for i, x in enumerate(F) if i not in hold and i != one for r in x)]
            q = np.linalg.svd(np.array(fix), full_matrices=False)
            q = q[2][q[1] > 1e-6]
            U = np.linalg.svd(basis - basis @ q.T @ q, full_matrices=False)
            U = U[2][U[1] > 1e-6]
            new, late = solve(K, U, clock=clock)
            cut += late
            ans += [(y0, B, U) for y0, B in new if one is None or np.abs(F[one] @ U.T @ y0).max() > 1e-6]
        n["answers"] += len(ans)
        seen = set()
        for y0, B, U in ans:
            todo = [y0 @ U]
            if len(B):                                                      # free directions: also those that make one neutral scalar neutral
                X = P[np.abs(P @ np.array([a, b, c]).T).max(1) < 1e-6]
                X = X @ U.T
                for p in X[np.unique(KEY(X), axis=0, return_index=True)[1]]:
                    g = B @ p
                    if g @ g > 1e-6:
                        todo.append((y0 - (y0 @ p) / (g @ g) * (g @ B)) @ U)
            for Y in todo:
                kY = round(2 * float(Y @ Y), 3)
                if kY > 3.011:
                    continue
                o = out_of(s, a, b, c, Y, F, hold, P, every)
                key = kY, o[0], o[1], str(o[2][:4]) if o[2] else ""
                if key not in seen:
                    seen.add(key)
                    res.append(dict(place=nm, a=a, b=b, c=c, Y=Y, kY=kY, free=len(B), odd=o[0], locks=o[1], out=o[2]))
        n["net three", nm, "Y" if ans else "no Y"] += 1
    return "+".join(sorted(x for x, _, _ in s.G)), n, res, cut


def line(i, z, r):
    g, n, res, cut = r
    print(i, z, g, "| cut" if cut else "", "| net three", {k[1:]: v for k, v in n.items() if k[0] == "net three"}, "answers", n["answers"], flush=True)
    for x in res:
        print("      ", x["place"], "k_Y", x["kY"], "free", x["free"], "| fractional states", x["odd"], "lock sets", x["locks"], "| out", None if x["out"] is None else x["out"][:4])


def known(*num):
    """strings 0 30 24 26 34 6 8 5 of build-freeweak"""
    for i in map(int, num or (0, 30, 24, 26, 34, 6, 8, 5)):
        t0 = time.time()
        z = labels80()[i]
        line(i, z, reading(z))
        print("      ", round(time.time() - t0, 1), "s")


def labels80():
    import re
    out = {}
    for l in open(DIR + "strings.txt"):
        if l[0] != "#":
            out[int(l.split(" |")[0])] = tuple(int(x) for x in re.findall(r"\d+", re.search(r"\| labels (\([^|]*\))", l)[1].replace("np.int64", "")))
    return out


def rest(seconds="100", clock="20"):
    """after read and read ... 1: the spectra that are left and have a way out, with Y outside the hidden SU(2)s only (fast); joined with read.pkl in all.pkl"""
    t0 = time.time()
    Q, D = (pickle.load(open(DIR + f, "rb")) for f in ("quick.pkl", "read.pkl"))
    f = DIR + "plain.pkl"
    P = pickle.load(open(f, "rb")) if os.path.exists(f) else {}
    todo = [h for h, (_, (_, n, _, _)) in Q.items() if any(k[0] == "net three" and k[2] == "way out" for k in n) and h not in D]
    for h in todo:
        if h in P:
            continue
        if time.time() - t0 > float(seconds):
            break
        P[h] = Q[h][0], reading(Q[h][0], clock=float(clock), plain=True)
    pickle.dump(P, open(f, "wb"))
    pickle.dump({**Q, **P, **D}, open(DIR + "all.pkl", "wb"))
    print("with a way out and not read", len(todo), "done", len(P), "cut", sum(bool(x[1][3]) for x in P.values()), round(time.time() - t0), "s", flush=True)


def read(seconds="100", quick=""):
    """QUICK = only places with net three and whether scalars without colour or weak force can free them"""
    t0, f = time.time(), DIR + ("quick.pkl" if quick else "read.pkl")
    L = pickle.load(open(DIR + "clean.pkl", "rb"))[2]
    one = {}
    for z, _, h, k in L:
        one.setdefault(frozenset((h, k)), z)
    D = pickle.load(open(f, "rb")) if os.path.exists(f) else {}
    for h, z in one.items():
        if h in D:
            continue
        if time.time() - t0 > float(seconds):
            break
        D[h] = z, reading(z, quick=bool(quick))
    pickle.dump(D, open(f, "wb"))
    print("spectra", len(one), "done", len(D), round(time.time() - t0), "s", "cut", sum(bool(x[1][3]) for x in D.values()), flush=True)


def rule(z):
    """string, counting rule of order twelve, mass^2 of every scalar by the rule, multiplets"""
    s = W.Gen(FW.vb(z), 12, W.engine("twelve")).spectrum()
    T12 = FW.rule12()
    s.raw = list(s.G)
    Q = T12.Rule12(s)
    return s, Q, *T12.O.rule_masses(s, Q)


def group_of(Q, mu, far, need=None, limit=8.):
    """least mean mass^2 over sets of ordinary fields with charges that add to zero and no two joined by a product or a root: closed (whole numbers); FAR = fields left out, NEED = fields with a fifth of the weight at least; (value, bound, fields, sizes)"""
    from scipy.optimize import Bounds, LinearConstraint, milp
    g = np.flatnonzero((Q.hand == 6) & ~far)
    n = len(g)
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    I, J = np.nonzero(np.triu(bad, 1))
    X = np.zeros((len(I), 2 * n))
    X[np.arange(len(I)), n + I] = X[np.arange(len(I)), n + J] = 1
    _, sv, vt = np.linalg.svd(Q.p[g], full_matrices=False)
    P = Q.p[g] @ vt[:(sv > 1e-8).sum()].T
    con = [LinearConstraint(np.c_[P.T, 0 * P.T], 0, 0), LinearConstraint(np.r_[np.ones(n), np.zeros(n)][None], 1, 1), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], -np.inf, 0), LinearConstraint(X, -np.inf, 1)]
    if need is not None:
        con.append(LinearConstraint(np.r_[need[g].astype(float), np.zeros(n)][None], .2, np.inf))
    r = milp(np.r_[mu[g], np.zeros(n)], constraints=con, integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, 1), options=dict(time_limit=limit))
    if r.x is None:
        return None
    on = np.flatnonzero(r.x[:n] > 1e-6)
    return r.fun, r.mip_dual_bound, g[on], r.x[on]


def twins(s, Q, a, b, c, Y):
    """{kind: [(box, [values of the scalars that no neutral field tells apart from it: forces + products + odd boxes, without the trace])]} for every chiral fermion of the five kinds; units g^2 M_s^2/48 pi^2"""
    from build_coloursafe import Pairs, four
    f = s.out["f"]
    P = Pairs(f)
    X = np.array([a, b, c, Y])
    O = np.linalg.qr(X.T)[0].T
    off = lambda p: KEY(p - p @ O.T @ O)
    at, memo = collections.defaultdict(list), {}
    for i in np.flatnonzero(Q.hand == 6):
        if np.abs(Q.p[i] @ X.T).max() > 1e-6:
            at[tuple(off(Q.p[i])), tuple(Q.r[i].tolist())].append(int(i))

    def rest(i):
        if i not in memo:
            x = four(Q, None, i, P)
            memo[i] = round(x[0] + x[1] + x[3], 1)
        return memo[i]
    l, y = -np.round(f[0] @ X[:3].T).astype(int), -f[0] @ Y
    out = collections.defaultdict(list)
    one = np.array([0] * 6 + [6] * 3)
    for kind, w, q in (("Q", (1, 0, 1), 1 / 6), ("u", (0, 1, 0), -2 / 3), ("d", (0, 1, 0), 1 / 3), ("L", (0, 0, 1), -1 / 2), ("e", (0, 0, 0), 1)):
        for j in np.flatnonzero((l == w).all(1) & (np.abs(y - q) < 1e-4)):
            i = at.get((tuple(off(-f[0][j])), tuple((one - f[1][j]).tolist())), [])
            out[kind].append((int(f[2][j, 0]), [float(v) for v in sorted({rest(k) for k in i})]))
    return {k: sorted(v) for k, v in out.items()}


def who(seconds="100", mixes="3"):
    """for every reading that passes: who goes first by the rule, the same with the masses dealt at random among the multiplets, and the twins without the trace"""
    t0, f = time.time(), DIR + "who.pkl"
    D = pickle.load(open(DIR + "all.pkl", "rb"))
    F = pickle.load(open(f, "rb")) if os.path.exists(f) else {}
    todo = [(h, z, x) for h, (z, (_, _, res, _)) in D.items() for x in res if x["out"] is not None and x["out"][0]]
    have = None
    for h, z, x in todo:
        k = h, x["place"], x["kY"], x["odd"], x["out"][1], round(float(np.abs(x["Y"]).sum()), 4)
        if k in F:
            continue
        if time.time() - t0 > float(seconds):
            break
        if have != z:
            s, Q, m, comp = rule(z)
            have = z
        feel = np.abs(Q.p @ np.array([x["a"], x["b"], x["c"], x["Y"]]).T).max(1) > 1e-5
        no = np.zeros(len(m), bool)
        r = group_of(Q, m, no), group_of(Q, m, feel), group_of(Q, m, no, feel)
        rng, chance = np.random.default_rng(7), []
        rep = sorted({min(comp[i], comp[Q.conj[i]]) for i in np.flatnonzero(Q.hand == 6)})
        val = np.array([m[np.flatnonzero(comp == q)[0]] for q in rep])
        for _ in range(int(mixes)):
            v, mu = dict(zip(rep, rng.permutation(val), strict=True)), m.copy()
            for i in np.flatnonzero(Q.hand != 0):
                mu[i] = v[min(comp[i], comp[Q.conj[i]])]
            g = group_of(Q, mu, no, limit=4.)
            chance.append(None if g is None else not feel[g[2]].any())
        F[k] = dict(z=z, x=x, first=r, clean=None if r[0] is None else not feel[r[0][2]].any(), chance=chance, twins=twins(s, Q, x["a"], x["b"], x["c"], x["Y"]), odd=round(float(m[Q.hand == 0].min(initial=9)), 4))
        pickle.dump(F, open(f, "wb"))
        w = F[k]
        print(z, k[1:5], "| first", *(None if q is None else (round(q[0], 4), round(q[1], 4)) for q in r), "| neutral first", w["clean"], "| dealt", chance, "| odd", w["odd"], "|", round(time.time() - t0), "s", flush=True)
    print("readings", len(todo), "done", len(F))


def third(tw):
    """the greatest value that the worst twin of the worst of three light fields can have, by kind (d left out: its twins are Higgses)"""
    out = {}
    for k in "QuLe":
        v = sorted((min(x) if x else 99. for _, x in tw.get(k, [])), reverse=True)
        out[k] = v[2] if len(v) > 2 else None
    return out


def verdict():
    """readings that pass, with the conditions 4 (first group) and 5 (twins without the trace)"""
    F, n = pickle.load(open(DIR + "who.pkl", "rb")), C()
    S = collections.defaultdict(list)
    for k, w in F.items():
        v = third(w["twins"])
        low = min(x for x in v.values() if x is not None)
        r = w["first"]
        gap = None if r[1] is None or r[2] is None else round(r[2][0] - r[1][0], 4)
        S[k[0]].append((low, gap))
        n["readings"] += 1
        n["neutral first by the rule", w["clean"]] += 1
        n["twins without the trace", "positive" if low > 0 else "-4 to 0" if low >= -4 else "below -4"] += 1
        n["both", bool(w["clean"] and low >= -4)] += 1
        for c in w["chance"]:
            n["dealt at random, neutral first", c] += 1
        if w["clean"] or low >= -4:
            print(w["z"], *k[1:5], "| fields of the way out", w["x"]["out"][3], "| first", *(None if q is None else round(q[0], 4) for q in r), "| charged minus neutral", gap, "| twins, third best", v, "| odd", w["odd"], "| Q born in", [b for b, _ in w["twins"]["Q"]])
    print("spectra", len(S), "with one reading neutral first", sum(any(g is not None and g > 0 for _, g in v) for v in S.values()), "with twins >= 0", sum(any(x >= 0 for x, _ in v) for v in S.values()))
    for a, b in sorted(n.items(), key=str):
        print("   ", b, a)


def final(every=""):
    """readings with the neutral group first (EVERY = all): odd scalars by what they feel of ours, and the ordinary charged scalars without a partner of the opposite charges (no product can marry them): number, and the greatest value without the trace that the worst of those left can have"""
    from build_coloursafe import Pairs, four
    F, n = pickle.load(open(DIR + "who.pkl", "rb")), C()
    for k, w in F.items():
        if not (w["clean"] or every):
            continue
        x = w["x"]
        s, Q, m, _ = rule(w["z"])
        X, Pa = np.array([x["a"], x["b"], x["c"]]), Pairs(s.out["f"])
        l = np.c_[np.round(Q.p @ X.T), np.round(Q.p @ x["Y"], 3)] + 0.
        odd = sorted({(round(float(m[i]), 4), "neutral" if not l[i].any() else "ours") for i in np.flatnonzero(Q.hand == 0)})
        at = collections.defaultdict(list)
        for i in np.flatnonzero(Q.hand == 6):                               # one weight of each multiplet of ours
            v = l[i]
            if v.any() and tuple(v[:3]) in {(0, 0, 0), (0, 0, 1), (1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)}:
                f = four(Q, None, int(i), Pa)
                at[tuple(v.tolist())].append(round(float(f[0] + f[1] + f[3]), 1))
        net = {}
        for v, a in at.items():
            b = at.get((v[1], v[0], v[2], -v[3] + 0.), [])
            q = len(a) - len(b)
            if q > 0:
                net[v] = q, sorted(a, reverse=True)[q - 1]
        low = min((y for v, (_, y) in net.items() if v[2] == 0 or v[:2] != (0., 0.)), default=99)   # lone weak doublets are Higgses
        n["neutral first" if w["clean"] else "not", "odd scalar of ours negative" if any(y < 0 and q == "ours" for y, q in odd) else "no odd of ours negative", "net scalars", "positive" if low > 0 else "-4 to 0" if low >= -4 else "below -4"] += 1
        print(w["z"], *k[1:5], "| odd, lowest", odd[:3], "lowest of ours", next((y for y in odd if y[1] == "ours"), None), "| scalars without partner (colour, colour, weak, Y): (number, value)", net, flush=True)
    for a, b in sorted(n.items()):
        print("   ", b, *a)


def one(label, which="0"):
    """everything about one reading: content, extra pairs, products of first order of Q u H and Q d H, the two groups field by field"""
    z = tuple(int(x) for x in label.split(","))
    F = [w for w in pickle.load(open(DIR + "who.pkl", "rb")).values() if w["z"] == z]
    w = F[int(which)]
    x = w["x"]
    s, Q, m, comp = rule(z)
    X = np.array([x["a"], x["b"], x["c"]])
    f = s.out["f"]
    lab = lambda p: np.c_[np.round(p @ X.T), np.round(p @ x["Y"], 3)] + 0.
    lf, lb = lab(-f[0]), lab(Q.p)
    print(z, "forces", [(a, b) for a, _, b in s.G], x["place"], "k_Y", x["kY"], "fractional", x["odd"], "lock", x["out"][1], "Y by parts of each force", [round(float(np.abs(r @ x["Y"]).max()), 2) for _, r, _ in s.G])
    top = lambda l: (l[:3] >= 0).all()
    c = C(tuple(v.tolist()) for v in lf if top(v))
    print("  left-handed fermions (colour, colour, weak, Y): number", {k: v for k, v in sorted(c.items()) if any(k[:3]) or k[3]})
    key = lambda a, b: tuple(np.round(72 * a).astype(int).tolist()) + tuple(b.tolist())
    at = collections.defaultdict(list)
    for i in np.flatnonzero(Q.hand == 6):
        at[key(Q.p[i], Q.r[i])].append(int(i))
    one_ = np.array([0] * 6 + [6] * 3)
    fz = one_ - f[1]
    good = f[1][:, 6:].sum(1) == 6
    print("  fermions of ordinary fields", int(good.sum()), "of", len(f[0]))
    pick = lambda w_, y: np.flatnonzero((lf == [*w_, y]).all(1))
    for nm, q, u in (("Q u H", ((1, 0, 1), .167), ((-1, 0, 0), -.667)), ("Q d H", ((1, 0, 1), .167), ((-1, 0, 0), .333)), ("L e H", ((0, 0, 1), -.5), ((0, 0, 0), 1.))):
        got = []
        for i in pick(*q):
            for j in pick(*u):
                for h in at.get(key(f[0][i] + f[0][j], 12 * np.r_[np.zeros(6, int), 1, 1, 1] - fz[i] - fz[j]), []):
                    got.append(((int(i), int(f[2][i, 0])), (int(j), int(f[2][j, 0])), (h, int(Q.sec[h][0]), round(float(m[h]), 4))))
        print("  ", nm, "(number, box), (number, box), (scalar, box, mass^2 by the rule)", got)
    for nm, g in zip(("first", "best neutral", "best charged"), w["first"], strict=True):
        print("  ", nm, round(g[0], 4), [(int(i), int(min(comp[i], comp[Q.conj[i]])), "box", int(Q.sec[i][0]), lb[i].tolist(), round(float(v), 3), round(float(m[i]), 4)) for i, v in zip(g[2], g[3], strict=True)])


def exact(label, ids, seconds="100", *grid):
    """exact one-loop masses (program of build_exact24.py) of chosen scalars of one string; GRID = nx ny NX NY tail as there"""
    import build_exact24 as X24
    z = tuple(int(x) for x in label.split(","))

    def get(_):
        s = W.Gen(FW.vb(z), 12, W.engine("twelve")).spectrum()
        s.raw = list(s.G)
        return s
    X24.get = get
    kw = dict(zip(("nx", "ny", "NX", "NY", "tail"), grid, strict=False))
    X24.exact("n" + label.replace(",", "_"), ids, seconds, **kw)


def settle(label, which="0"):
    """the first group again with the exact masses of every scalar (after exact LABEL all), for one reading; lone charged scalars and odd scalars exact"""
    import re
    z = tuple(int(x) for x in label.split(","))
    w = [w for w in pickle.load(open(DIR + "who.pkl", "rb")).values() if w["z"] == z][int(which)]
    x = w["x"]
    s, Q, m, comp = rule(z)
    e, got = m.copy(), np.zeros(len(m), bool)
    for ln in open(DIR + "exact24_n" + label.replace(",", "_") + ".txt"):
        i, v = re.match(r"\S+ (\d+) box \d+ \| exact (\S+)", ln).groups()
        v_ = (comp == comp[int(i)]) | (comp == comp[Q.conj[int(i)]])
        e[v_], got[v_] = float(v), True
    print("exact", int(got.sum()), "of", len(m), "| exact - rule, root mean square", round(float(np.sqrt(((e - m)[got]**2).mean())), 4), "largest", round(float(np.abs(e - m)[got].max()), 4))
    l = np.c_[np.round(Q.p @ np.array([x["a"], x["b"], x["c"]]).T), np.round(Q.p @ x["Y"], 3)] + 0.
    feel = l.any(1)
    for nm, far, need in (("anything", ~got, None), ("neutral", feel | ~got, None), ("charged", ~got, feel)):
        g = group_of(Q, e, far, need, limit=25.)
        print("  ", nm, "value", round(g[0], 5), "bound", round(g[1], 5), [(int(i), "box", int(Q.sec[i][0]), l[i].tolist(), round(float(v), 3), round(float(e[i]), 4)) for i, v in zip(g[2], g[3], strict=True)])
    for nm, h in (("odd", 0), ("ordinary", 6)):
        kinds = collections.defaultdict(set)
        for i in np.flatnonzero((Q.hand == h) & got):
            kinds["neutral" if not feel[i] else "colour" if l[i][:2].any() else "weak" if l[i][2] else "electric"].add(round(float(e[i]), 4))
        print("  ", nm, {k: sorted(v)[:6] for k, v in kinds.items()})


def join(k="3", pairs="1,1,11,8,9", g=".7"):
    """one loop: do the forces meet at 5.27e17 g GeV with PAIRS of (Q, u, d, L, e) whose masses are free above 1 TeV, for k_Y = K; least mismatch of 1/alpha and the share of the range used"""
    from scipy.optimize import linprog
    k, n, top = float(k), [int(x) for x in pairs.split(",")], 5.27e17 * float(g)
    up = np.array([127.95 * (1 - .2312), 127.95 * .2312, 1 / .118]) - np.array([41 / 6, -19 / 6, -7]) * np.log(top / 91.19) / 2 / np.pi
    up[0] /= k
    lg, r = np.log(top / 1e3) / 2 / np.pi, 4 / 3
    b = np.array([[6 / 36 / k, 1.5, 1], [3 * 4 / 9 / k, 0, .5], [3 / 9 / k, 0, .5], [2 / 4 / k, .5, 0], [1 / k, 0, 0]]).T * r
    m = len(n)
    s = linprog(np.r_[np.zeros(m + 1), 1], A_ub=np.vstack([np.c_[-b, -np.ones(3), -np.ones(3)], np.c_[b, np.ones(3), -np.ones(3)]]), b_ub=np.r_[-up, up], bounds=[(0, x * lg) for x in n] + [(1, None), (0, None)], method="highs")
    print("k_Y", k, "1/alpha of Y, 2, 3 with our particles only", np.round(up, 1).tolist(), "| pairs of Q, u, d, L, e", n, "| least mismatch +-", round(float(s.fun), 2), "at 1/alpha", round(float(s.x[m]), 1), "| pairs x share of the range", np.round(s.x[:m] / lg, 2).tolist())


def tally(name="read.pkl", show="40"):
    """conditions one after another, counted by spectra and by places"""
    D = pickle.load(open(DIR + name, "rb"))
    n, by, rows = C(), C(), []
    for z, (g, c, res, cut) in D.values():
        n["spectra"] += 1
        n["cut"] += bool(cut)
        for what in ("net three", "way out", "Y"):
            hit = {k[1] for k in c if k[0] == "net three" and (what == "net three" or k[2] == what)}
            n[what] += bool(hit)
            for h in hit:
                by[what, h] += 1
        for k, v in c.items():
            if k[0] == "net doublets":
                by["places by net doublets", k[1]] += v
        good = [x for x in res if x["out"] is not None and x["out"][0]]
        n["Y, way out neutral for Y and lock kept"] += bool(good)
        for h in {(x["place"], x["kY"]) for x in good}:
            by["Y, way out, lock", h] += 1
        if good:
            rows.append((z, g, [(x["place"], x["kY"], x["free"], x["odd"], x["out"][1], x["out"][3]) for x in good]))
    for k, v in n.items():
        print(v, k)
    for k, v in sorted(by.items(), key=str):
        print("    ", *k, v)
    for r in rows[:int(show)]:
        print(*r)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
