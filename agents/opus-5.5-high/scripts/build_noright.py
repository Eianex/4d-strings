# ruff: noqa: B023, E501, E731, E741, N803, N806
"""build-noright: strings with the lock in SU(8) and without a right-handed force, by who turns on first and by who falls (report build-noright.md)

Needs build_choose.py, build_eleven.py, build_whofirst.py (branch build-nosusytop), build_pot20.py and build_topgap.py.
halves K ...     : all stored strings of the lists K with the lock: net families by half of the division
bound K:NUM ...  : the test of the fall of build_nofall.py (branch build-pure)
first K:NUM ...  : ordinary fields: one-loop masses by the sign rule, and the steepest group with total charge zero and D = F = 0, with and without colour
cure K:NUM ...   : the same after leaving out the charged fields that a neutral one can make heavy
own K:NUM ...    : what the string's own steepest neutral group does to the scalars of the division
half, odd K:NUM  : products that join the two halves; content: multiplets of SU(4); running: the three forces
Run it from a folder that holds the versions of those programs (this folder keeps an older build_choose.py).
"""
import collections
import pickle
import sys
import time

import numpy as np

C = collections.Counter


def load(nm):
    """full potential of string K:NUM read at the place where its three families have the lock, and the sign rule"""
    import build_choose as B
    from build_eleven import anyfull
    s, pl = where(nm)
    old, B.place = B.place, lambda *_: (s, pl)
    V, Q, m, exact = anyfull(*nm.split(":"))
    B.place = old
    return V, Q, m, exact


def kind(S, hid):
    """of one weight: what it feels of our forces"""
    col, weak = S[:2].any(), S[3] != 0
    a = "colour and weak" if col and weak else "colour" if col else "weak" if weak else "charged" if S[2] else "neutral"
    return ("eight, " if hid else "") + a


def halves(*ks):
    """every stored string of the lists KS with the lock in SU(8): right-handed force or not, net families by half of the division"""
    from build_nolock import D, Mother, NoSusy, Place, lock, readings
    for k in ks:
        M, seen = Mother(int(k)), {}
        for num, (_row, d, e, three, _lk) in enumerate(pickle.load(open(D + f"good{k}.pkl", "rb"))):
            s = NoSusy(M, d, *e).spectrum()
            R = readings(s)
            r = [v for v in three if "A7@2" in lock(s, R[v][2])]
            if not r:
                continue
            p, sec = Place(s, R[r[0]]), s.out["f"][2][:, 2]
            net = {q: tuple(int((sec[p.F[q]] == z).sum() - (sec[p.F["~" + q]] == z).sum()) for z in (0, 1)) for q in "QudLe"}
            z = s.out["s"][2][:, 2] == 1
            right = any((np.round(2 * x @ np.array(R[r[0]]).T).astype(int) == w).all() for x in s.roots for w in RIGHT)
            seen.setdefault((right, str(net), int(z.sum()), len(s.out["s"][0])), []).append(num)
        for (right, net, z, n), v in seen.items():
            print(k, v, "right-handed force" if right else "no right-handed force", net, "scalars", n, "division", z, flush=True)


RIGHT = ((0, 0, 4, 0), (0, 0, 2, 0))


def bound(*names):
    """bound of build_nofall.py (branch build-pure), read at the place of load()"""
    import build_choose as B
    import build_nofall as F
    old = B.place
    for nm in names:
        B.place = lambda k, num, nm=nm: where(nm)
        F.bound(nm)
    B.place = old


def where(nm):
    """string K:NUM and the place where its three families have the lock, without a right-handed force if there is one"""
    import build_choose as B
    import build_topgap as T
    from build_nolock import Place, lock, readings
    s = B.string(*nm.split(":"))
    R = readings(s)
    sel = R[s.three[T.spot(s, s.three)]]
    assert "A7@2" in lock(s, sel[2])
    return s, Place(s, sel)


def half(*names):
    """first-order products that join one fermion of each half of the division: families by half, downs and leptons, masses of the extra pairs with the neutral scalars of the division"""
    for nm in names:
        s, p = where(nm)
        sf = s.out["f"][2]
        H = np.vstack([r for _, r, w in s.G if w == 2])
        blind = np.abs(p.f @ H.T).max(1) < 1e-6
        F = {q: [i for i in v if blind[i]] for q, v in p.F.items()}
        hd = p.br[:, 6:].sum(1) == 0
        N = np.flatnonzero((p.lb == 0).all(1) & (np.abs(p.b @ H.T).max(1) < 1e-6))
        print(nm, "fermions by half", {q: tuple(int((sf[v, 2] == z).sum()) for z in (0, 1)) for q, v in F.items()}, "| neutral scalars, ordinary and division", int((~hd[N]).sum()), int(hd[N].sum()))
        import build_topgap as T
        for what, A, B, h in (("up", "Q", "u", T.UP), ("down", "Q", "d", T.DOWN), ("lepton", "L", "e", T.DOWN)):
            h = np.flatnonzero((p.lb == 2 * h).all(1))
            for w, g in (("ordinary", h[~hd[h]]), ("division", h[hd[h]])):
                t = p.terms(F[A], F[B], g)
                print("  ", what, "with a", w, "Higgs:", len(g), "Higgs fields, products", len(t), "| halves", dict(C((int(sf[i, 2]), int(sf[j, 2])) for i, j, _ in t)))
        for q in "QudLe":
            for w, g in (("ordinary", N[~hd[N]]), ("division", N[hd[N]])):
                t = p.terms(F[q], F["~" + q], g)
                m = np.zeros((len(F[q]), len(F["~" + q])))
                for a, (i, j, _) in enumerate(t):
                    m[F[q].index(i), F["~" + q].index(j)] += np.sqrt(2 + a)
                print("   pairs", q, m.shape, "with", w, "neutral scalars: products", len(t), "rank", int(np.linalg.matrix_rank(m)) if m.size else 0, "| halves", dict(C((int(sf[i, 2]), int(sf[j, 2])) for i, j, _ in t)))
        sys.stdout.flush()


def cure(*names):
    """which charged scalars a neutral one can make heavy at first order, and what is the steepest group of those that it cannot"""
    from build_eleven import labels
    from build_whofirst import left, steepest
    for nm in names:
        V, Q, m, _ = load(nm)
        n = len(V.F)
        k = np.array([kind(V.S[i], V.hid[i]) for i in range(n)])
        g = Q.conj[V.F]
        N = Q.N[np.ix_(g, g)] > 0
        bad = N | Q.root[np.ix_(g, g)]
        neu = np.flatnonzero(k == "neutral")
        lab, lone = labels(V), ~N[:, neu].any(1)
        rest = np.flatnonzero(lone & (k != "neutral"))
        print(nm, "fields without a partner through one neutral field", dict(C(k[rest].tolist())), "| negative", dict(C(k[i] for i in rest if V.mu[i] < 0)))
        al = lone | (k == "neutral")
        for what, need in (("colour", np.array(["colour" in x for x in k])), ("weak, no colour", k == "weak"), ("charged", k == "charged")):
            for who, a in (("all", np.ones(n, bool)), ("without partner", al), ("without partner, and alone", lone & (k != "neutral"))):
                if not (need & a).any():
                    print(f"   {what:16s} {who:28s} no field")
                    continue
                b, cut = steepest(V, bad, V.mu, a, need)
                print(f"   {what:16s} {who:28s}", "none" if b is None else f"{b[0]:+.4f} " + str([(int(i), k[i], tuple(V.S[i].tolist()), round(float(V.mu[i]), 4), round(float(u), 2), "no partner" if lone[i] else "partner") for i, u in zip(b[1], b[2], strict=True)]), "(search cut)" if cut else "", "" if b is None else {x: f"{y}/{z}" for x, (y, z) in left(V, lab, b[1], b[2]).items() if y < z and ("colour" in x or "weak" in x)}, flush=True)


def own(*names):
    """the steepest neutral group of the string itself: tree mass^2 (sum of K u) that it gives to every multiplet of the division, and one-loop mass of each"""
    from build_whofirst import steepest
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        V, Q, m, _ = load(nm)
        g = Q.conj[V.F]
        bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
        b, cut = steepest(V, bad, V.mu, V.neutral, None, most=900)
        on, u = g[b[1]], b[2]
        D = np.abs(u @ Q.p[on]).max()
        comp, out = connected_components(Q.root)[1], C()
        for c in sorted({comp[i] for i in np.flatnonzero(Q.hand == 0)}):
            v = np.flatnonzero(comp == c)
            if comp[Q.conj[v[0]]] < c:
                continue
            x = [float(Q.contact(i, on) @ u) for i in v[[0, -1]]]
            out[round(min(x), 3) + 0., int(Q.sec[v[0], 0]), round(float(m[v[0]]), 4)] += 1
        print(nm, f"mean {b[0]:+.4f}", "(search cut)" if cut else "", "fields", [(int(i), round(float(x), 3), round(float(m[Q.conj[i]]), 4)) for i, x in zip(on, u, strict=True)], "D", round(float(D), 6), "| division multiplets (tree mass^2 over sum phi^2, turns, one loop): number", sorted(out.items()), flush=True)


def odd(*names):
    """by left charges and by turns of the sector only (right labels not asked): least number of neutral scalars, exactly one of them of the division, in the product of one fermion of each half (and a Higgs doublet); and neutrino products"""
    import build_topgap as T
    for nm in names:
        s, p = where(nm)
        H = np.vstack([r for _, r, w in s.G if w == 2])
        sf, sb = s.out["f"][2], s.out["s"][2]
        blind = np.abs(p.f @ H.T).max(1) < 1e-6
        F = {q: [i for i in v if blind[i]] for q, v in p.F.items()}
        nu = [i for i in np.flatnonzero((p.lf == 0).all(1)) if blind[i]]
        z = (p.lb == 0).all(1) & (np.abs(p.b @ H.T).max(1) < 1e-6)
        key = lambda v, k: (*np.round(72 * v).astype(int).tolist(), int(k) % 6)
        # the sign of p.f, p.b is turned with respect to the sector label of the list: turn the label too
        kf, kb = -sf[:, 0], -sb[:, 0]
        div, orde = np.flatnonzero(z & (sb[:, 2] == 1)), np.flatnonzero(z & (sb[:, 2] == 0))
        R = [{key(-p.b[i], -kb[i]) for i in div}, set(), {key(-p.b[i], -kb[i]) for i in orde}]
        R[1] = {key(-p.b[i] - p.b[j], -kb[i] - kb[j]) for i in div for j in orde}
        up, dn = (np.flatnonzero((p.lb == 2 * w).all(1)) for w in (T.UP, T.DOWN))

        def least(A, B, hs, halves):
            o = C()
            for i in A:
                for j in B:
                    if (sf[i, 2] + sf[j, 2]) % 2 != halves:
                        continue
                    best = 99
                    for h in hs:
                        v, k = (p.f[i] + p.f[j], kf[i] + kf[j]) if h is None else (p.f[i] + p.f[j] + p.b[h], kf[i] + kf[j] + kb[h])
                        par = 0 if h is None else sb[h, 2]
                        x = key(v, k)
                        if (halves + par) % 2:
                            best = min(best, 1 if x in R[0] else 2 if x in R[1] else 99)
                        else:
                            best = min(best, 0 if not any(x) else 1 if x in R[2] else 99)
                    o[best] += 1
            return dict(sorted(o.items()))
        ordi, dv = (lambda h: h[sb[h, 2] == 0]), (lambda h: h[sb[h, 2] == 1])
        print(nm, "neutral fermions by half", dict(C(sf[nu, 2].tolist())), "| number of neutral scalars: how many pairs (99: more than two)")
        print("   Q d H_d ordinary", least(F["Q"], F["d"], ordi(dn), 1), "| H_d of the division", least(F["Q"], F["d"], dv(dn), 1))
        print("   L e H_d ordinary, L of half 0", least([i for i in F["L"] if sf[i, 2] == 0], F["e"], ordi(dn), 1), "| of the division", least([i for i in F["L"] if sf[i, 2] == 0], F["e"], dv(dn), 1))
        print("   d pairs", least(F["d"], F["~d"], [None], 1), "| L pairs", least(F["L"], F["~L"], [None], 1))
        print("   L nu H_u ordinary, same half", least([i for i in F["L"] if sf[i, 2] == 0], nu, ordi(up), 0), "| neutral fermions of half 0 among themselves", least([i for i in nu if sf[i, 2] == 0], [i for i in nu if sf[i, 2] == 0], [None], 0), flush=True)


def running():
    """one loop, strings 12:1 and 13:3: nine d pairs, nine L pairs and the six bosons of SU(4) that leave colour, all at SIZE x string scale; two Q pairs (and one (3,2) pair) of free mass.  Scalars left out.  Yukawas of the Standard Model at the string scale for comparison"""
    from scipy.optimize import linprog
    T = {1: 0, 3: .5}
    b = lambda c, w, y: np.array([4 / 3 * (y / 6)**2 * c * w * .6, 4 / 3 * c * {1: 0, 2: .5}[w], 4 / 3 * T[c] * w])
    top, a0 = 5.27e17 * .6, np.array([.6 * 127.95 * (1 - .2312), 127.95 * .2312, 1 / .118])
    sm = np.array([41 / 10, -19 / 6, -7])
    L = np.log(top / 91.19)
    up, n, y = a0 - sm * L / 2 / np.pi, 20000, np.array([.935, .0163, .0100])
    for i in range(n):
        g2 = 4 * np.pi / (a0 - sm * L * i / n / 2 / np.pi)
        t, d, l = y**2
        s = 3 * t + 3 * d + l
        y = y * (1 + L / n / 16 / np.pi**2 * np.array([1.5 * (t - d) + s - np.dot((17 / 20, 9 / 4, 8), g2), 1.5 * (d - t) + s - np.dot((1 / 4, 9 / 4, 8), g2), 1.5 * l + s - np.dot((9 / 4, 9 / 4, 0), g2)]))
    print("1 / alpha at", f"{top:.1e} GeV", up.round(1), "| top, bottom, tau", y.round(4), "bottom / top", round(y[1] / y[0], 4), "tau / top", round(y[2] / y[0], 4))
    vec = -7 * np.array([.6 * 3 / 9, 0, .5])                                 # six massive bosons (3, 1, Y = 1/3) with the scalars they eat
    lg = np.log(top / 1e3) / 2 / np.pi
    for what, nd, nl, v in (("d, L and bosons", 9, 9, 1), ("d and bosons", 9, 0, 1), ("d and L", 9, 9, 0), ("only bosons", 0, 0, 1)):
        for x in (1, .1, .024, .014, .005, .001):
            u = up - (nd * b(3, 1, 2) + nl * b(1, 2, 3) + v * vec) * np.log(1 / x) / 2 / np.pi
            B = np.array([b(3, 2, 1), b(3, 2, 5)]).T
            A = np.vstack([np.c_[-B, -np.ones(3), -np.ones(3)], np.c_[B, np.ones(3), -np.ones(3)]])
            r = linprog([0, 0, 0, 1.], A_ub=A, b_ub=np.r_[-u, u], bounds=[(0, 2 * lg), (0, lg), (None, None), (0, None)])
            print("  ", what, "at", x, "| miss", round(r.fun, 2), "1 / alpha", round(r.x[2], 1), "| Q pairs at", f"{top * np.exp(-np.pi * r.x[0]):.0e} GeV", "(3,2) at", f"{top * np.exp(-2 * np.pi * r.x[1]):.0e}")


def content(*names):
    """multiplets of SU(4) x weak of the fermions without SU(8), by half: highest weights of colour and weak with 6 Y"""
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        s, p = where(nm)
        H = np.vstack([r for _, r, w in s.G if w == 2])
        a, b, x, c = p.S
        y = x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2
        r4 = next(r for m, r, w in s.G if m == "D3")
        al = s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(r4) @ r4).max(1) < 1e-6]
        idx = np.flatnonzero(np.abs(p.f @ H.T).max(1) < 1e-6)
        key = lambda v, r: tuple(np.round(72 * v).astype(int).tolist()) + tuple(r.tolist())
        at, G = {key(p.f[i], p.fr[i]): n for n, i in enumerate(idx)}, np.zeros((len(idx),) * 2)
        for r in np.vstack([al, [c, -c]]):
            for n, i in enumerate(idx):
                j = at.get(key(p.f[i] + r, p.fr[i]))
                if j is not None:
                    G[n, j] = 1
        n, cc = connected_components(G)
        out, on = C(), p.flat()[0]
        for k in range(n):
            g = p.f[idx[cc == k]]
            h = np.round(g @ np.array([a, b, c]).T).astype(int)
            t = (h >= 0).all(1)
            out[tuple(sorted((*u.tolist(), round(6 * float(z @ y))) for u, z in zip(h[t], g[t], strict=True))), int(s.out["f"][2][idx[cc == k][0], 2])] += 1
        print(nm, "roots of SU(4) left by all neutral ordinary fields with D = 0:", int((np.abs(al @ p.b[on].T).max(1) < 1e-6).sum()), "of", len(al), "| division neutrals that break it", int(sum(np.abs(al @ p.b[i]).max() > 1e-6 for i in np.flatnonzero((p.lb == 0).all(1) & (s.out["s"][2][:, 2] == 1)))))
        for q, v in sorted(out.items(), key=str):
            print("   ", v, "half", q[1], q[0])


def first(*names):
    from build_eleven import labels
    from build_whofirst import left, steepest
    from scipy.sparse.csgraph import connected_components
    for nm in names:
        t = time.time()
        V, Q, m, exact = load(nm)
        n = len(V.F)
        k = np.array([kind(V.S[i], V.hid[i]) for i in range(n)])
        g = Q.conj[V.F]
        bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
        comp = connected_components(Q.root)[1]
        cf = comp[g]
        print("STRING", nm, "forces", "+".join(sorted(f"{a}@{w}" for a, _, w in V.s.G)), "| ordinary", n, dict(C(k.tolist())), "masses", "exact" if exact else "by the rule")
        for q in sorted(set(k)):
            x = [(round(float(V.mu[np.flatnonzero(cf == c)[0]]), 4)) for c in sorted(set(cf[k == q]))]
            print(f"   mass^2 {q:18s} multiplets {len(x):3d} negative {sum(z < 0 for z in x):3d} least {min(x):+.4f} largest {max(x):+.4f}")
        lab, ok = labels(V), np.ones(n, bool)
        has = lambda w: np.array([w in x for x in k])
        for what, al, need in (("neutral only", k == "neutral", None), ("no colour", ~has("colour"), None), ("with colour", ok, has("colour")), ("with weak", ok, has("weak") & ~has("eight")), ("with eights", ok, has("eight")), ("ANYTHING", ok, None)):
            if need is not None and not need.any():
                continue
            b, cut = steepest(V, bad, V.mu, al, need)
            if b is None:
                print(f"   {what:14s} none", "(search cut)" if cut else "")
                continue
            lf = left(V, lab, b[1], b[2])
            print(f"   {what:14s} {b[0]:+.4f}", "(search cut)" if cut else "", "fields", dict(C(k[b[1]].tolist())), "| forces broken", {a: f"{x}/{y}" for a, (x, y) in lf.items() if x < y})
        z = np.flatnonzero(Q.hand == 0)
        D = C()
        H = np.vstack([r for _, r, w in V.s.G if w == 2])
        for c in sorted({comp[i] for i in z}):
            v = np.flatnonzero(comp == c)
            if comp[Q.conj[v[0]]] < c:
                continue
            S = np.round(2 * Q.p[v] @ np.array(V.p.S).T).astype(int)
            D[("eight, " if np.abs(Q.p[v] @ H.T).max() > 1e-6 else "") + "/".join(sorted({kind(x, False) for x in S})), bool(m[v[0]] < 0)] += 1
        print("   division multiplets (kinds, negative):", dict(D), f"{time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
