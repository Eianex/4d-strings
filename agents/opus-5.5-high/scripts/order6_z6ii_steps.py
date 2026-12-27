# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z6-II without the order 3 line: the steps after the list of order6_z6ii.py (task order6; working files in /tmp/order6).

Run in order: python FILE scan3 | scan2 | sum1 | sum3 | dflat | cls | geny | cls2
"""

import pickle
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import order6_class as cl
import order6_full as f
from order6_z6ii import NS, lift, net


def scan3():
    """Net number of Q of all consistent pairs."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    va = [tuple(int(round(q)) % 4 for q in (a @ a, b @ b, 2 * (a @ b))) for a, b in ((lift(c[:, 1], 2) / 3, lift(c[:, 2], 2) / 3) for c in vis)]
    E = f.embed()[3]
    va = []
    for c in vis:
        a, b = lift(c[:, 1], 2) / 3, lift(c[:, 2], 2) / 3
        va.append((round(a @ a) % 4, round(b @ b) % 4, round(a @ b) % 2))
    ha = [(round(A @ A) % 4, round(B @ B) % 4, round(A @ B) % 2) for _, A, B, _ in hid]

    def ok(i, x):
        a, b = va[i], ha[x]
        return (a[0] + b[0]) % 4 == 0 and (a[1] + b[1]) % 4 == 0 and (a[2] + b[2]) % 2 == 0

    # whole count
    byres = defaultdict(list)
    for hs, l in H.items():
        byres[hs[0]].append((hs, l))
    C = Counter()
    three = []
    for vs, vl in V.items():
        want = tuple((2 - x) % 12 for x in vs[0])
        for hs, hl in byres.get(want, []):
            r = net(vs, hs)
            q = r[0] + 3 * (r[1] + r[2])
            for i in vl:
                g = [x for x in hl if ok(i, x)]
                if not g:
                    continue
                X = int((vis[i] == 0).all(1).sum())
                C[abs(q), X > 0] += len(g)
                if abs(q) == 3:
                    three.append((i, g, r))
    print(sum(C.values()), sorted(C.items()))
    D = Counter()
    for i, g, r in three:
        D[r if r[0] + 3 * r[1] + 3 * r[2] > 0 else tuple(-z for z in r), bool((vis[i] == 0).all(1).any())] += len(g)
    print(D)
    pickle.dump(three, open("/tmp/order6/three3.pkl", "wb"))


def scan2():
    """Exactly three families with the SU(5) hypercharge."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    three = pickle.load(open("/tmp/order6/three3.pkl", "rb"))
    hy = [f.hyper(j) for j in range(6)]
    out = []
    n = 0
    C = Counter()
    t0 = time.time()
    near = Counter()
    neg = {k: -v for k, v in f.FAMILY.items()}
    for t, (i, hl, r) in enumerate(three):
        c = vis[i]
        js = []
        for j in range(6):
            if (c[j] != 0).any() and not any((c[j] == c[k]).all() for k in js):
                js.append(j)
        for x in hl:
            S, A, B = f.model(c, hid[x])
            w, I = f.chiral(S)
            n += 1
            for j in js:
                nt = f.netto(f.table(w, I, hy[j]))
                fr = {k: v for k, v in nt.items() if k not in f.FAMILY}
                if nt == f.FAMILY or nt == neg:
                    rr = tuple(abs(z) if r[0] + r[1] + r[2] == z * 1 or True else z for z in r)
                    out.append((i, x, j, r, f.group(S)))
                    C[r if sum((r[0], 3 * r[1], 3 * r[2])) > 0 else tuple(-z for z in r)] += 1
        if t % 500 == 0:
            print(t, n, len(out), round(time.time() - t0), flush=True)
    print(n, len(out), C)
    pickle.dump(out, open("/tmp/order6/exact.pkl", "wb"))
    for o in out[:60]:
        print(o, vis[o[0]].tolist())


def sum1():
    """Size of the simple factors that hold colour and weak."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    ex = pickle.load(open("/tmp/order6/exact.pkl", "rb"))
    a1, a2, b, eps = f.embed()
    z = np.zeros(8)
    C = Counter()
    keep = []
    for i, x, j, r, g in ex:
        S, A, B = f.model(vis[i], hid[x])
        s = f.simple(f.gauge_roots(S))
        comps = f.components(s)

        def comp(a):
            for c in comps:
                t = s[c]
                if np.linalg.matrix_rank(np.r_[t, [np.r_[a, z]]]) == len(c):
                    return len(c)

        rr = tuple(abs(q) for q in r)
        rr = r if r[0] + r[1] + r[2] > 0 else tuple(-q for q in r)
        colr, wk = comp(a1), comp(b)
        # X bosons or fractional charges
        w, I = f.chiral(S)
        t = f.table(w, I, f.hyper(j))
        frac = sum(m for (p, q, l, y), m in t.items() if (y + 4 * (p - q) * 1 - 3 * l) % 6)
        C[rr, colr, wk, frac > 0] += 1
        keep.append((i, x, j, rr, g, colr, wk, frac))
    for k, v in sorted(C.items()):
        print(k, v)
    pickle.dump(keep, open("/tmp/order6/exact2.pkl", "wb"))


def sum3():
    """Where the families sit."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    ex = pickle.load(open("/tmp/order6/exact2.pkl", "rb"))
    a1, a2, b, eps = f.embed()
    z = np.zeros(8)
    K = {
        (1, 0, 1, 1): "Q",
        (0, 1, 1, -1): "Qb",
        (0, 1, 0, -4): "u",
        (1, 0, 0, 4): "ub",
        (0, 1, 0, 2): "d",
        (1, 0, 0, -2): "db",
        (0, 0, 1, -3): "L",
        (0, 0, 1, 3): "Lb",
        (0, 0, 0, 6): "e",
        (0, 0, 0, -6): "eb",
    }
    G = defaultdict(list)
    for i, x, j, r, g, colr, wk, fr in ex:
        S, A, B = f.model(vis[i], hid[x])
        if not f.consistent(A, B):
            continue
        w, I = f.chiral(S)
        d = np.rint(w @ np.array([np.r_[v, z] for v in (a1, a2, b)]).T / 6).astype(int)
        y = np.rint(w @ np.r_[f.hyper(j), z]).astype(int)
        flip = f.netto(f.table(w, I, f.hyper(j)))[(1, 0, 1, 1)] < 0
        cnt = defaultdict(Counter)
        frac = 0
        top = 0
        wq = defaultdict(list)
        for (p, q, l), yy, inf, ww in zip(d.tolist(), y.tolist(), I.tolist(), np.rint(2 * w).astype(int)):
            if flip:
                if max(p, q, l) > 0 and min(p, q, l) < 0:
                    continue
                if (p, q) in ((-1, 0), (0, -1)):
                    pass
            if min(p, q, l) < 0:
                continue
            if flip:
                p, q, yy = q, p, -yy
            if (yy + 2 * (p - q) + 3 * l) % 6:
                frac += inf[2] * inf[6]
            k = K.get((p, q, l, yy))
            if k:
                cnt[k][inf[0]] += inf[2] * inf[6]
        netk = {}
        for k in "QudLe":
            c = Counter(cnt[k])
            c.subtract(cnt[k + "b"])
            netk[k] = (c[0] + c[3], c[1], c[2] + c[4])
        n0 = int(((d == 0).all(1) & (y == 0)).sum())
        key = (r, colr, wk, tuple(netk.values()), tuple(sum(cnt[k].values()) for k in ("Q", "u", "d", "L", "e")), frac)
        G[key].append((i, x, j, g))
    for k, v in sorted(G.items()):
        print(len(v), k, Counter(t[3] for t in v).most_common(3))
    pickle.dump(dict(G), open("/tmp/order6/groups.pkl", "wb"))


def dflat():
    """D = 0 with every neutral state."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    G = pickle.load(open("/tmp/order6/groups.pkl", "rb"))
    a1, a2, b, eps = f.embed()
    z = np.zeros(8)
    good = []
    for key, l in sorted(G.items()):
        res = Counter()
        for i, x, j, g in l:
            S, A, B = f.model(vis[i], hid[x])
            w, I = f.chiral(S)
            Y = f.hyper(j)
            s, fi, un, rk = f.flat(w, I, S, Y)
            T = np.array([np.r_[v, z] for v in (a1, a2, b)])
            # unbroken roots charged under SM beyond SM's own
            ext = [r for r in un if np.linalg.matrix_rank(np.r_[T[:2], [r]]) > 2 and np.linalg.matrix_rank(np.r_[T[2:], [r]]) > 1 and (np.abs(T @ r).max() > 0.1 or abs(r @ np.r_[Y, z]) > 0.01)]
            res[(fi, len(ext) == 0, rk, len(un))] += 1
            if fi and not ext:
                good.append((key, i, x, j, g, rk, len(un)))
        print(key[:5], key[-1], dict(res))
    print(len(good))
    pickle.dump(good, open("/tmp/order6/good.pkl", "wb"))


def cls():
    """Class test with the SU(5) hypercharge."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    good = pickle.load(open("/tmp/order6/good.pkl", "rb"))
    done = set()
    for key, i, x, j, g, rk, nu in good:
        S, A, B = f.model(vis[i], hid[x])
        P, A, B = f.strong(S[0], A, B)
        S = [P + 3 * (a * A + b * B) for a, b in NS]
        w, I = f.chiral(S)
        c = f.half_turn(w, I, P, A, B)
        rows, sing, base = cl.prepare(w, I, c, S, j)
        t0 = time.time()
        try:
            r, st = cl.solve(rows, sing, base)
        except (RuntimeError, AssertionError) as e:
            print(i, x, j, key[0], "ERR", str(e)[:300])
            continue
        n = 0 if r == [] else len(r["G"])
        print(i, x, j, key[:5], g, "->", n, [(a, b, c_) for a, b, c_ in st][:12], round(time.time() - t0, 1), flush=True)


def geny():
    """Twisted triples without fixing the hypercharge."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    three = pickle.load(open("/tmp/order6/three3.pkl", "rb"))
    a1, a2, b, eps = f.embed()
    z = np.zeros(8)
    T = np.array([np.r_[v, z] for v in (a1, a2, b)])
    C = Counter()
    cand = []
    for i, g, r in three:
        if r[1] == 0 and r[2] == 0:
            continue
        if (vis[i] == 0).all(1).any():
            continue
        for x in g:
            S, A, B = f.model(vis[i], hid[x])
            w, I = f.chiral(S)
            s = f.simple(f.gauge_roots(S))
            comps = f.components(s)

            def comp(v):
                for c in comps:
                    if np.linalg.matrix_rank(np.r_[s[c], [v]]) == len(c):
                        return len(c)

            cw = (comp(T[0]), comp(T[2]))
            d = np.rint(w @ T.T / 6).astype(int)
            q = [(tuple(np.rint(2 * v).astype(int)), int(k), int(m * t)) for v, dd, k, m, t in zip(w, d.tolist(), I[:, 0], I[:, 2], I[:, 6]) if dd in ([1, 0, 1], [0, 1, 1])]
            nq = sum(m for *_, m in q)
            s_, fi, un, rk = f.flat(w, I, S, np.zeros(8))
            ext = [u for u in un if np.linalg.matrix_rank(np.r_[T[:2], [u]]) > 2 and np.linalg.matrix_rank(np.r_[T[2:], [u]]) > 1 and np.abs(T @ u).max() > 0.1]
            C[("T1" if r[1] else "T24"), cw, nq, len(ext) == 0] += 1
            if not ext:
                cand.append((i, x, r, cw, nq))
    for k, v in sorted(C.items()):
        print(v, k)
    pickle.dump(cand, open("/tmp/order6/geny.pkl", "wb"))
    print(len(cand))


def cls2():
    """Their class test."""
    vis, V, hid, H = pickle.load(open("/tmp/order6/z6ii.pkl", "rb"))
    cand = pickle.load(open("/tmp/order6/geny.pkl", "rb"))
    C = Counter()
    ok = []
    t0 = time.time()
    for a, (i, x, r, cw, nq) in enumerate(cand):
        S, A, B = f.model(vis[i], hid[x])
        P, A, B = f.strong(S[0], A, B)
        S = [P + 3 * (a_ * A + b * B) for a_, b in NS]
        w, I = f.chiral(S)
        c = f.half_turn(w, I, P, A, B)
        try:
            s, st = cl.solve_free(w, I, c, S)
        except RuntimeError as e:
            C["T1" if r[1] else "T24", "ERR"] += 1
            print(i, x, e)
            continue
        C["T1" if r[1] else "T24", st[-1][0], s is not None] += 1
        if s is not None:
            ok.append((i, x, r, cw, nq, st))
        if a % 100 == 0:
            print(a, round(time.time() - t0), dict(C), flush=True)
    print(C)
    pickle.dump(ok, open("/tmp/order6/cls2.pkl", "wb"))
    for o in ok[:40]:
        print(o)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
