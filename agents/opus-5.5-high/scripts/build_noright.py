# ruff: noqa: E501, E731, E741, N803, N806
"""build-noright: strings with the lock in SU(8) and without a right-handed force, by who turns on first and by who falls (report build-noright.md)

Needs build_choose.py, build_eleven.py, build_whofirst.py (branch build-nosusytop), build_pot20.py and build_topgap.py.
first K:NUM ...  : ordinary fields: one-loop masses by the sign rule, and the steepest group with total charge zero and D = F = 0, with and without colour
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
