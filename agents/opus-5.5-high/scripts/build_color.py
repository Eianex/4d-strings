# ruff: noqa: B023, E501, E731, E741
"""build-color: how many sextets of SU(4), and how light, make the three forces of a left-right string meet; the hidden condensate; the string D17.
Also the momentum of the right-movers in the three turned planes, as a test of every three-field term and as the rule for higher orders.
Commands: count, momentum, contents, orders, split, prune, stairs."""
import collections
import itertools
import pickle
import sys
import time

import build_deep as B
import build_nosusytop as N
import numpy as np

C = collections.Counter

A0, BSM = np.array([98.4, 29.6, 8.5]), np.array([41 / 6, -19 / 6, -7.])     # 1/a at M_Z (hypercharge, weak, colour); one Higgs, three families
G, S6, H22, L8, R8 = 2 / 3 * np.array([6, 4, 6]), np.array([0, 2 / 3, 0]), np.array([2 / 3, 0, 2 / 3]), np.array([16 / 3, 0, 0]), np.array([0, 0, 16 / 3])
BASE = np.array([-22 / 3, -44 / 3, -22 / 3]) + 4 + np.array([1 / 3, 0, 1 / 3]) + np.array([0, 2 / 3, 4 / 3])
TRI = 2 / 3 * np.array([2 / 3, 0, 1])                                          # one sextet below M_R: a triplet and its mirror, |Y| = 1/3
lx = lambda m: np.log(m / 91.2) / 2 / np.pi
GRID = np.arange(.4, 5.7, .003)


def meet(extra=(), n6=0, m6=None):
    """one loop, string scale 5.27e17 g GeV imposed, M_R fixed by the hypercharge; extra = [(b, mass)] on above M_R and its mass; n6 sextets of mass m6 (None: M_R).
    Returns M_R, string scale, 1/a weak, 1/a colour"""
    x, X = GRID, np.full(len(GRID), 5.67)
    s = x if m6 is None else np.full(len(x), lx(m6))
    for _ in range(14):
        a = A0 - np.outer(x, BSM) - np.outer(np.maximum(0, x - s), n6 * TRI)
        v = np.stack([a[:, 1], a[:, 2], a[:, 0] - 2 / 3 * a[:, 2]], 1) - np.outer(np.maximum(X - x, 0), BASE) - np.outer(np.maximum(0, X - np.maximum(x, s)), n6 * S6)
        for b, m in extra:
            v = v - np.outer(np.maximum(0, X - np.maximum(x, lx(m))), b)
        X = lx(5.27e17 * (4 * np.pi / np.maximum(v[:, 0], 1))**.5)
    d = np.abs(v[:, 2] + 2 / 3 * v[:, 1] - 5 / 3 * v[:, 0])
    d[(v.min(1) <= 1) | (x > X)] = 1e9
    i = d.argmin()
    return (91.2 * np.exp(2 * np.pi * x[i]), 91.2 * np.exp(2 * np.pi * X[i]), v[i, 0], v[i, 1]) if d[i] < .1 else None


def tell(r):
    return "no solution for M_R" if r is None else f"M_R {r[0]:.1e}, string {r[1]:.1e}, 1/a weak {r[2]:.1f}, SU(4) {r[3]:.1f}: off {r[3] - r[2]:+.1f} ({100 * (r[3] / r[2] - 1):+.0f} %)"


CASES = (("clean: nothing hidden, no spare (2,2)", 0 * G), ("sister: one spare (2,2)", H22), ("D16 reading 1: (2L;8) x 2", L8), ("D16 reading 2: (2R;8) x 2", R8), ("five-sextet content: (2R;8) x 2 and 3 spare (2,2)", R8 + 3 * H22))


def count():
    r = meet([(H22, 1), (G, 1)], 3)
    print("control against build-deep (sister, M_R 9.5e13, off +4.7):", tell(r))
    for t, ex in CASES:
        for m, tag in ((1, "massless"), (1e15, "at 1e15"), (1e19, "at the string scale")):
            row = []
            for m6 in (None, 1e10, 1e6, 2e3):
                n = next((n for n in range(41) if (r := meet([(ex, 1), (G, m)], n, m6)) and r[3] <= r[2]), None)
                row.append(f"{'M_R' if m6 is None else format(m6, '.0e')}: {n}" + (f" (M_R {r[0]:.0e})" if n is not None else ""))
            print(f"{t} | (6,2,2) {tag} | {tell(meet([(ex, 1), (G, m)]))} | sextets needed by their mass:", "; ".join(row), flush=True)
    print("-- mass that closes the forces for the numbers the strings have")
    for t, ex, n in (("sister, 3 sextets", H22, 3), ("5 sextets, (2R;8) x 2, 3 spare (2,2) light", R8 + 3 * H22, 5), ("5 sextets, (2R;8) x 2, spare (2,2) at the string scale", R8, 5), ("3 sextets, (2R;8) x 2 (the one without ups)", R8, 3), ("3 sextets, (2L;8) x 2", L8, 3)):
        for m in (1, 1e15, 1e19):
            print("  ", t, "| (6,2,2) mass", f"{m:.0e}", "|", closes([(ex, 1), (G, m)], n), flush=True)


def closes(ex, n):
    """bisection in the common mass of the n sextets"""
    f = lambda e: (lambda r: -1 if r is None else r[3] - r[2])(meet(ex, n, 10**e))
    a, b = np.log10(2e3), 17.
    if f(a) > 0:
        return "not even at 2 TeV: " + tell(meet(ex, n, 2e3))
    if f(b) <= 0:
        return "already met with the sextets at the string scale: " + tell(meet(ex, n, 1e17))
    for _ in range(12):
        c = (a + b) / 2
        a, b = (a, c) if f(c) > 0 else (c, b)
    return f"sextets at {10**a:.1e} GeV: {tell(meet(ex, n, 10**a))}"


# ---------------------------------------------------------------- right-moving momentum
def right(o, fermion):
    """momentum of each field in the three planes, in sixths; right spinor +-(1/2, 1/2, 1/2)"""
    out = np.zeros((len(o.nm), 3), int)
    for i, n in enumerate(o.nm):
        z = -1 if fermion and o.s[i] == 1 else 1
        if n == "G":
            out[i] = 3 * z
            continue
        if n == "U":
            R = 6 * np.eye(3, dtype=int)[int(o.ph[i, 1]) * (1 if o.ph[i, 0] % 3 == 1 else -1) % 3]
        else:
            a, c = -z * o.sec[i]
            R = 2 * np.array([(a + k * c) % 3 for k in range(3)])
        out[i] = z * (R - 3) if fermion else R
    return out


OLD = N.Terms.ok


def ok(self, L):
    """the rule used until now, without three fields of one and the same class w, wt or wtt: in the plane that does not turn their momentum adds to -1"""
    s = {tuple((z * o.sec[i]) % 3) for o, i, z in L}
    return OLD(self, L) and not (len(s) == 1 and next(iter(s))[1])


N.Terms.ok = ok
LIST = {"D17": (("B", 16, 77, 2323, 2, 0), 0), "D16 first": (("B", 16, 66, 280, 1, 0), 0), "D16 second": (("B", 16, 66, 280, 1, 0), 5), "sister": (("B", 16, 239, 279, 0, 1), 0)}


def momentum():
    for e in sorted({e for e, _ in LIST.values()}):
        st, c = B.make(*e), C()
        for rule in (OLD, ok):
            N.Terms.ok = rule
            T, hf, hb = N.Terms(st), right(st.f, True), right(st.b, False)
            for i in range(len(st.f.nm)):
                for j in range(i, len(st.f.nm)):
                    z = 1 if (st.f.s[i] == 0) == ((st.f.nm[i] == "G") + (st.f.nm[j] == "G") == 0) else -1
                    for h in T.mass(i, j):
                        c["old rule" if rule is OLD else "new rule", "momentum lost" if (hf[i] + hf[j] + z * hb[h]).any() else "kept"] += 1
        print(e, dict(c))


def contents(part="0", of="1"):
    """the 25 contents with SU(4) x SU(2) x SU(2)R again with the corrected rule"""
    con = B.store("content")[0]
    keys = [k for k in con if k[0] == 16 and any(n in k[2] for n in ("A7", "A5", "D3"))]
    for k in keys[int(part)::int(of)]:
        e, z = con[k][0]
        st, q = B.make(*e), B.reading(e[0], e[1], z)
        on, rt, rk, pr, T = B.ours(st, q)
        L = {B.NM.get(a, str(a)): v[0] for a, v in B.light(st, pr, B.six(q)).items() if v[0]}
        up = {a: n for a, n in B.higgs(st, q, pr, T)["up"].items() if a[1]}
        c = {a: n for a, n in sorted(B.left_right(st, q)[2].items()) if a != (1, 1, 1)}
        print("  ", k[1].split("|", 1)[1], "|", e, z, "| ups by Higgs", up or "none", "| our vacuum: spare d", min(L.get("d", 0), L.get("d*", 0)), "spare doublets", min(L.get("L", 0), L.get("H", 0)), "hidden-charged (2L), (2R)", L.get("(0, 0, 1, 0)", 0), L.get("(0, 0, 0, 3)", 0),
              "| left-right (2L, 4, 2R)", c, "|", tell(meet([(B.beta(c) - S6 * c.get((1, 6, 1), 0), 1)], c.get((1, 6, 1), 0))), flush=True)


# ---------------------------------------------------------------- orders of the masses
def ranks(st, on, I, J, pr, hf, hb):
    """rank of the mass matrix with the terms of one and of three scalars that charges, labels and right-moving momentum allow, free sizes.  Two scalars never: one unit of momentum would be left over"""
    if not I:
        return 0, 0, 0
    pt, rng = np.random.default_rng(3).normal(size=25), np.random.default_rng(4)
    v, w = np.hstack([st.b.X[on], hb[on] / 6]), np.hstack([st.f.X, hf / 6])
    S = np.unique(np.round(np.vstack([v, -v]), 7), axis=0)
    V = S @ pt
    P = (V[:, None] + V[None]).ravel()
    order2 = np.argsort(P)
    s2 = P[order2]

    def three(i, j):
        """is there a set of three scalars whose 22 charges and 3 momenta add up; every candidate of the projection is checked on the 25 numbers"""
        t = -(w[i] + w[j])
        lo, hi = (np.searchsorted(s2, t @ pt - V + d) for d in (-1e-5, 1e-5))
        for u in np.flatnonzero(hi > lo):
            x, y = np.divmod(order2[lo[u]:hi[u]], len(V))
            if (np.abs(S[x] + S[y] + S[u] - t).max(1) < 1e-5).any():
                return True
        return False
    a, b = (np.repeat(L, st.f.m[L]) for L in (np.array(I), np.array(J)))
    ca, cb = (np.concatenate([np.arange(st.f.m[i]) for i in L]) for L in (a[np.r_[True, a[1:] != a[:-1]]], b[np.r_[True, b[1:] != b[:-1]]]))
    out, M = [], np.zeros((len(a), len(b)))
    for order in (1, 3):
        good = {}
        for i, j in itertools.product(I, J):
            if st.f.s[i] == st.f.s[j]:
                good[i, j] = ((i, j) in pr or (j, i) in pr) if order == 1 else three(i, j)
        for x, i in enumerate(a):
            for y, j in enumerate(b):
                if order == 1 and good.get((i, j)):                      # the copies are in the matrices of build_deep.matrix
                    M[x, y] = pr[i, j][ca[x], cb[y]] if (i, j) in pr else pr[j, i][cb[y], ca[x]]
                elif good.get((i, j)):
                    M[x, y] = rng.normal()
        out.append(int(np.linalg.matrix_rank(M)))
    return len(a), *out


def words(r):
    return f"{r[0]}, massive by one scalar {r[1]}, by three {r[2]}" if r[0] else "none"


def setting(name, every=False):
    """string, breakable scalars and the kinds of fermions followed"""
    e, z = LIST[name]
    st, q = B.make(*e), B.reading(e[0], e[1], z)
    H, T, hf, hb = B.big(st), N.Terms(st), right(st.f, True), right(st.b, False)
    al = [(n, a) for n, a in B.algebra(st.roots) if np.abs(a[:, :8]).max() > 1e-6]
    a4 = next(a for n, a in al if n == "D3")
    w, r = (next(a for n, a in al if n == "A1" and np.abs(a @ v).max() > 1e-6) for v in (q[2], q[3]))
    PS = np.vstack([w, a4, r])
    m = next(i for i in range(3) if (np.round(a4 @ a4.T)[i] != 0).sum() == 3)
    W, hid = np.round(st.f.X @ PS.T).astype(int), np.abs(st.f.X @ H.T).max(1) > 1e-6
    ne = B.neutral(st, PS)
    F = np.round(st.b.X[ne] @ H.T).astype(int)
    plain, G = ne[~F.any(1)], np.linalg.inv(np.round(H @ H.T))
    ch = [i for i, x in zip(ne, F, strict=True) if x.any()]
    f = {i: x for i, x in zip(ne, F, strict=True)}
    four = next((c for c in itertools.combinations(ch, 4) if not sum(f[i] for i in c).any() and all(f[i] @ G @ f[j] < 0 for i, j in itertools.combinations(c, 2))), ()) if len(H) == 7 else ()
    six = [0] * 5
    six[1 + m] = 1
    kinds, KNOWN = {}, (("(6,1,1)", six, False), ("(2,1,2)", [1, 0, 0, 0, 1], False), ("(6,2,2)", [1, *six[1:4], 1], False), ("hidden (2L;8)", [1, 0, 0, 0, 0], True), ("hidden (2R;8)", [0, 0, 0, 0, 1], True))
    seen = {(tuple(int(v) for v in x), h) for _, x, h in KNOWN}
    more = sorted({(tuple(x), bool(h)) for x, h in zip(W.tolist(), hid, strict=True) if any(x) and min(x) >= 0} - seen) if every else []
    for nm, x, h in (*KNOWN, *((f"{'hidden ' if h else ''}{x}", list(x), h) for x, h in more)):
        kinds[nm] = [[i for i in range(len(W)) if (g * W[i] == x).all() and hid[i] == h] for g in (1, -1)]
    print("==", name, e, z, st.name())
    return st, T, hf, hb, plain, np.array(four, int), kinds


def orders(name):
    st, T, hf, hb, plain, four, kinds = setting(name)
    for tag, s in (("hidden force kept", plain), ("SU(8) -> Sp(8): the scalar (28) on along the four weights that add to zero", np.r_[plain, four])):
        if len(s) == len(plain) and tag[0] == "S":
            continue
        on, fi = B.point(st, st.b.X[s])
        on = s[on]
        pr = B.matrix(st, on, T)
        print("  --", tag, "| scalars on", len(on), "of them hidden", int(np.isin(on, four).sum()), "| one-loop D term", round(fi, 3))
        for nm, (I, J) in kinds.items():
            print("    ", nm, words(ranks(st, on, I, J, pr, hf, hb)), "| classes", dict(C(st.f.nm[i] for i in np.repeat(I, st.f.m[I]))) if I else "")


def split(first="0", step="1"):
    """D17: only some classes of scalars take the large value.  Which leave the sextets light and give mass to the rest?"""
    st, T, hf, hb, plain, four, kinds = setting("D17")
    names = ("U", "t", "w", "wt", "wtt")
    for keep in [k for n in (4, 3, 2) for k in itertools.combinations(names, n)][int(first)::int(step)]:
        s = np.r_[[i for i in plain if st.b.nm[i] in keep], four].astype(int)
        on, fi = B.point(st, st.b.X[s])
        on = s[on]
        rt, rk = B.stay(st, on) if len(on) else (st.roots, 22)
        pr = B.matrix(st, on, T)
        print("  large:", " ".join(keep), "| on", len(on), "hidden", int(np.isin(on, four).sum()), "roots, rank left", len(rt), rk, "|", "; ".join(nm + " " + words(ranks(st, on, I, J, pr, hf, hb)) for nm, (I, J) in kinds.items() if nm != "hidden (2L;8)"), flush=True)


def prune(seconds="100", back="0"):
    """D17: large scalars taken away one by one, in the order of the list, while everything except the sextets keeps its mass"""
    st, T, hf, hb, plain, four, kinds = setting("D17", True)
    f, t0 = B.SCR / f"color_prune_{back}.pkl", time.time()
    s = np.r_[plain, four]
    on = s[B.point(st, st.b.X[s])[0]]
    pr = B.matrix(st, on, T)
    need = {nm: ranks(st, on, *x, pr, hf, hb) for nm, x in kinds.items() if nm != "(6,1,1)"}
    print("  to be kept (number, one scalar, three scalars):", need)

    def test(s, sextets=False):
        on, fi = B.point(st, st.b.X[s])
        on = s[on]
        if not set(four) <= set(on):
            return None
        pr = B.matrix(st, on, T)
        for nm in need:
            r = ranks(st, on, *kinds[nm], pr, hf, hb)
            if r[1] < need[nm][1] or r[2] < need[nm][2]:
                return None
        return on, fi, ranks(st, on, *kinds["(6,1,1)"], pr, hf, hb)
    s, size, k = pickle.loads(f.read_bytes()) if f.exists() else (np.r_[plain[::-1] if back == "1" else plain, four], 16, 0)
    while size and time.time() - t0 < float(seconds):
        out = [i for i in s[k:k + size] if i not in four]
        if k >= len(s):
            size, k = size // 2, 0
            continue
        new = s[~np.isin(s, out)]
        r = test(new) if out else None
        if r:
            s = np.array([i for i in new if i in set(r[0])])
        else:
            k += size
    f.write_bytes(pickle.dumps((s, size, k)))
    on, fi, r = test(s)
    rt, rk = B.stay(st, on)
    print("  large scalars", len(on), "of them hidden", len(four), "| chunk", size, "(0: finished) | classes", dict(C(st.b.nm[i] for i in on)), "| D term", round(fi, 3), "| roots, rank left", len(rt), rk, "| (6,1,1)", words(r))


def final():
    """D17 with its large scalars and, below, the breaker with its mirror: forces, ups, what is left; the string itself"""
    e, z = LIST["D17"]
    st, T, hf, hb, plain, four, kinds = setting("D17", True)
    print("  V1", [v.tolist() for v in st.V1], "V2", [v.tolist() for v in st.V2], "d", [v.tolist() for v in st.d], "phase", st.t)
    print("  tachyons in the three phases", [len(B.make(*e[:4], t, e[5]).tachyons) for t in range(3)], f"; cubic sums {st.anomaly()[0]:.0e}; depth in w, wt, wtt by block", [B.deep(st.V1[b], st.V2[b], np.array(st.d[b])[None], b == 2)[0].tolist() for b in range(3)])
    q = B.reading(e[0], e[1], z)
    s, size, _ = pickle.loads((B.SCR / "color_prune_1.pkl").read_bytes())
    ne = B.neutral(st, q, B.big(st))
    br = np.array([i for i in ne if i not in set(plain)])                 # neutral under ours, charged under SU(4) x SU(2)R: breaker and mirror
    print("  net families of label 0 and 1 (Q u d L e):", B.netof(st, q), "; breakers", dict(C(st.b.nm[i] for i in br)))
    for i in s:
        print("   large scalar", st.b.nm[i], "copies", int(st.b.m[i]), "hidden" if i in four else "", (4 * np.sort(np.abs(st.b.raw[i].ravel() / 108)) ** 2).sum().round(3))
    large, s = s[B.point(st, st.b.X[s])[0]], np.r_[s, br]
    on, fi = B.point(st, st.b.X[s])
    on = s[on]
    rt, rk = B.stay(st, on)
    vis = rt[(np.abs(rt[:, 8:]) < 1e-7).all(1)]
    pr = B.matrix(st, on, T)
    print("  with the breaker: scalars on", len(on), "breakers on", int(np.isin(on, br).sum()), "| visible roots left", len(vis), "of them with Y", int((np.abs(vis @ q[3]) > 1e-6).sum()), "| hidden roots", len(rt) - len(vis), "| rank", rk)
    print("  light at first order (number, all):", {B.NM.get(a, str(a)): v for a, v in B.light(st, pr, B.six(q)).items() if v[0]})
    print("  masses from each Higgs component:", B.higgs(st, q, pr, T))
    W, hid = np.round(st.f.X @ B.six(q).T).astype(int), np.abs(st.f.X @ B.big(st).T).max(1) > 1e-6
    for x, nm in B.NM.items():
        I, J = ([i for i in range(len(W)) if (g * W[i] == x).all() and not hid[i]] for g in (1, -1))
        a, b = (int(st.f.m[L].sum()) for L in (I, J))
        if a and any(x):
            r = ranks(st, large, I, J, pr, hf, hb)
            print(f"   {nm}: {a} against {b} mirrors; pairs without mass after one scalar {min(a, b) - r[1]}, after three large ones too {min(a, b) - r[2]}")
    free = [i for i in range(len(W)) if not W[i].any() and not hid[i]]
    rs = st.roots[(np.abs(st.roots[:, 8:]) < 1e-7).all(1)]
    lost = rs[(np.abs(rs @ q[2]) < 1e-6) & (np.abs(rs @ q[3]) > 1e-6) & (np.abs(rs @ q[:2].T) < 1e-6).all(1) & (np.abs(rs @ st.b.X[large].T) < 1e-6).all(1)]      # the roots W_R+-, W_R-
    nu = [i for i in free if abs(st.f.X[i] @ lost[0]) > 1e-6]
    for g in (1, -1):
        I = [i for i in nu if g * (st.f.X[i] @ lost[0]) > 0]
        J = [j for j in range(len(W)) if not W[j].any() and not hid[j]]
        oj, M, rng = np.r_[0, np.cumsum(st.f.m[J])], [], np.random.default_rng(8)
        for i in I:
            M.append(np.zeros((int(st.f.m[i]), int(oj[-1]))))
            for y, j in enumerate(J):
                if (i, j) in pr or (j, i) in pr:
                    M[-1][:, oj[y]:oj[y + 1]] = rng.normal(size=(int(st.f.m[i]), int(st.f.m[j])))
        print(f"   neutral fermions with weak right-handed isospin of sign {g} (nu^c or mirrors, neutral members of (2,1,2) are not here): {len(np.vstack(M))}, joined at first order to a partner {np.linalg.matrix_rank(np.vstack(M))}; labels", dict(C(int(st.f.s[i]) for i in np.repeat(I, st.f.m[I]))))


# ---------------------------------------------------------------- the stairs of D17
BELOW = {"six": TRI, "two": 2 / 3 * np.array([1, 1, 0]), "big": 2 / 3 * np.array([26 / 3, 6, 4]), "hid": np.array([16 / 3, 0, 0])}      # (hypercharge, weak, colour) under M_R
ABOVE = {"six": S6, "two": H22, "big": G, "hid": R8}


def stair(F):
    """as meet, with fields F = [(kind, number above M_R, number under M_R, mass)] followed under M_R too"""
    x, X = GRID, np.full(len(GRID), 5.67)
    for _ in range(14):
        a = A0 - np.outer(x, BSM) - sum(np.outer(np.maximum(0, x - lx(m)), n * BELOW[k]) for k, _, n, m in F)
        v = np.stack([a[:, 1], a[:, 2], a[:, 0] - 2 / 3 * a[:, 2]], 1) - np.outer(np.maximum(X - x, 0), BASE) - sum(np.outer(np.maximum(0, X - np.maximum(x, lx(m))), n * ABOVE[k]) for k, n, _, m in F)
        X = lx(5.27e17 * (4 * np.pi / np.maximum(v[:, 0], 1))**.5)
    d = np.abs(v[:, 2] + 2 / 3 * v[:, 1] - 5 / 3 * v[:, 0])
    d[(v.min(1) <= 1) | (x > X)] = 1e9
    i = d.argmin()
    return (91.2 * np.exp(2 * np.pi * x[i]), 91.2 * np.exp(2 * np.pi * X[i]), v[i, 0], v[i, 1]) if d[i] < .1 else None


def stairs():
    """four sextets light (two under M_R, the other two take the breaker as partner), everything else spare at m: five sextets, three (2,1,2), the (6,2,2) and (2R;8) x 2"""
    f = lambda m6, m: stair([("six", 4, 2, m6), ("six", 5, 5, m), ("two", 3, 3, m), ("big", 1, 1, m), ("hid", 1, 1, m)])
    print("everything spare at one mass m:")
    for e in (13, 14, 15, 16, 17):
        print(f"   m 1e{e}:", tell(f(10.**e, 10.**e)))
    print("four sextets lighter, where the forces meet:")
    for e in (12, 13, 14, 14.5, 15, 15.5, 16, 16.5, 17):
        g = lambda y, e=e: (lambda r: 9 if r is None else r[3] - r[2])(f(10**y, 10.**e))
        a, b = np.log10(2e3), float(e)
        if g(a) > 0 or g(b) < 0:
            print(f"   m {10**e:.1e}: no; with the four at 2 TeV", tell(f(2e3, 10.**e)))
            continue
        for _ in range(14):
            c = (a + b) / 2
            a, b = (a, c) if g(c) > 0 else (c, b)
        r = f(10**a, 10.**e)
        big, small = ((x / r[1])**(1 / 3) for x in (10.**e, 10**a))
        print(f"   m {10**e:.1e}: four sextets at {10**a:.1e} | M_R {r[0]:.1e}, string {r[1]:.1e}, common 1/a {r[2]:.1f} | m = v^3 / Ms^2 gives v / Ms {big:.2f}; for the four {small:.4f}: {big / small:.0f} times less")
    print("the coupling at M_Z of the strong force moved by its error (1/a 8.5 -> 8.4, 8.6), m 1e16:")
    for d in (-.1, .1):
        A0[2] += d
        g = lambda y: (lambda r: 9 if r is None else r[3] - r[2])(f(10**y, 1e16))
        a, b = np.log10(2e3), 16.
        for _ in range(14):
            c = (a + b) / 2
            a, b = (a, c) if g(c) > 0 else (c, b)
        print(f"   {A0[2]:.1f}: four sextets at {10**a:.1e}, M_R {f(10**a, 1e16)[0]:.1e}")
        A0[2] -= d


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
