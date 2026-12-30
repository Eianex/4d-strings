# ruff: noqa: E501, E741
r"""core-onehiggs: strings with an exact Z4R (one light Higgs pair, W -> -W): can F = D = 0 hold at every order?  (report core-onehiggs.md, R13720 to R13739)

A zero with only class-0 fields on has W = 0; the only equations are those of the neutral fields of class 2.
balance = (class-0 fields - broken class-0 generators) - (class-2 fields - broken class-2 generators);  negative: no zero for generic coefficients;  0: isolated;  positive: flat directions for ever.
D.pkl: output of few_values_m45_data.py for one row of z4r_shift.json (row 159 = M45); every command writes the .pkl named OUT; one process, about a minute each.
labels CLASSES.json ROW D.pkl L.pkl     sector numbers and right-moving numbers of every field (rows of parent 4 were renumbered 1006 and 1007 in a local copy)
balance D B [SECS]                      every set of D, all of class 0 on that D = 0 allows: U(1) left, hidden group left, balance
refine D B [P SECS FIRST TOP]           the same with one more exact symmetry of order P
masses D B M [LOW]                      nine masses and light extra states by classes, for balance >= LOW
rules D L B SET                         the same with every label; control on the cubic couplings
first D L SET [T SECS]                  number of fields of the first product of each F equation
late D L M [LOW SECS]                   directions minus the equations born up to N fields
orders D L B SET OUT [SKIP SUPPORT]     number of fields of the first product that gives mass to each extra pair
forces OUT [OUT2]                       do the forces meet with the pairs at those sizes?
tops D [D ...]                          cubic up matrices: second quark against the first
pushes D L SET T POINTS [SECS]          at those zeros: equations nobody fixes and the order at which each is pushed
nine D L SET SUPPORT                    number of fields of the first Yukawa products at a point
singles D SET OUT                       copy of D without the exchanged pairs of fields
terms D L SET TOP T                     all products of the F equations, hidden groups included, coefficients left free
everything D L SET T OUT [SECS LOW]     all on, random starts: zeros order by order and how far the next one moves the values
dominant, support, point, binomial, climb   zeros: which equations are reached; smallest sets (integer programme); solutions order by order
Reproduce: 438 set 118, 390 sets 4 and 174, 159 (M45) sets 82, 98, 232.  T with six or seven fields.
Run: PYTHONPATH=SHARED/src:SHARED/agents/opus-5.5-high/scripts:. python core_onehiggs.py <command>
"""
import contextlib
import io
import itertools
import os
import pickle
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from math import factorial

import numpy as np
from generic_count_lib import hnf, reduce
from scipy.linalg import expm
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

rk = lambda m: int(np.linalg.matrix_rank(m, tol=1e-6)) if np.size(m) else 0   # noqa: E731


def closure(R):
    """All roots of a simply laced group from its simple roots."""
    A = {tuple(np.round(s * r, 6) + 0.) for r in R for s in (1, -1)}
    while True:
        X = np.array(sorted(A))
        G = X @ X.T
        i, j = np.nonzero(np.abs(G + G[0, 0] / 2) < 1e-4)
        new = {tuple(np.round(X[a] + X[b], 6) + 0.) for a, b in zip(i, j, strict=True)}
        new = {t for t in new if np.abs(X - np.array(t)).max(1).min() > 1e-4}
        if not new:
            return X
        A |= new


def lattice(v):
    return np.array([r for _, r in hnf(np.unique(np.asarray(v, dtype=np.int64), axis=0).tolist())], dtype=np.int64)


class String:
    def __init__(s, f):
        D = s.D = pickle.load(open(f, "rb"))
        s.q, s.q0, s.B, s.lab = D["q"], D["q0"], D["B"], D["lab"]
        s.hid = [k for k in range(len(D["alg"])) if k not in (D["c"], D["w"])]
        s.R = {k: closure(D["alg"][k][2]) for k in s.hid}
        s.neu = [i for i, l in enumerate(s.lab) if l == (0, 0, 0, 0)]
        s.tr = s.q.sum(0) @ s.B.T
        s.at = defaultdict(list)
        for i in s.neu:
            s.at[tuple(np.round(s.q[i], 4) + 0.)].append(i)
        s.pinv = np.linalg.pinv(s.q)                                           # q.T x = v  ->  x = v @ pinv
        s.im = {}

    def flat(s, o):
        """largest set of the orbits o that D = 0 (Cartan) allows"""
        A, n = np.array([s.q[list(x)].sum(0) for x in o]) @ s.B.T, len(o)
        r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=np.c_[A.T, 0 * A.T], b_eq=-s.tr, A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, 1e5)] * n + [(0, 1)] * n, method="highs")
        return None if r.status else [x for x, z in zip(o, r.x[:n], strict=True) if z > 1e-6]

    def fixed(s, img):
        """roots left alone by the half turn, with pairs of fields that tell their class"""
        k = tuple(img)
        if k not in s.im:
            a = np.array(img)
            out = []
            for h in s.hid:
                for r in s.R[h]:
                    if np.abs((r @ s.pinv) @ s.q[a] - r).max() < 1e-5:
                        out.append((h, r, [(i, j) for i in s.neu if a[i] == i for j in s.at.get(tuple(np.round(s.q[i] + r, 4) + 0.), ()) if a[j] == j]))
            s.im[k] = out
        return s.im[k]

    def balance(s, on, n0, n2, img, cls, even=None):
        """on: orbits switched on; n0, n2: all neutral orbits of class 0 and 2; even(root): does the extra symmetry leave this generator alone? -> what is left, balance"""
        S = sorted({i for o in on for i in o})
        Q = s.q[S]
        left = [[s.D["alg"][k][0], s.D["alg"][k][1], rk(w), len(w)] for k in s.hid if len(w := s.R[k][np.abs(s.R[k] @ Q.T).max(1) < 1e-6])]
        u1 = len(s.B) - 4 - rk(Q) - sum(x[2] for x in left)
        t = float(np.trace(np.linalg.pinv(Q, 1e-8) @ s.q[np.array(img)[S]]))
        rt, no = 0, 0
        for _, r, pr in s.fixed(img):
            if np.abs(Q @ r).max() < 1e-6 or (even and not even(r)):
                continue
            c = Counter((cls[j][0] - cls[i][0]) % 4 for i, j in pr)
            x = c.most_common(1)[0][0] if c else None
            assert len(c) < 2, c
            rt += {0.: 1, 2.: -1}.get(x, 0)
            no += x is None
        return dict(on=len(on), U1=u1, hidden=left, n0=len(n0), n2=len(n2), broken=round(t + rt, 3), balance=round(len(n0) - len(n2) - t - rt, 3), unknown=no)


def labels(classes, row, f, out):
    """sector numbers n, right-moving numbers r and picture vectors of the fields of a row, in the order of the couplings file"""
    import json

    import z4r_shift_classes as zs
    zp = zs.zp
    zs.turn("turn")
    zs.co.vectors = zs.vectors
    zs.fast()
    r = next(x for x in json.load(open(classes))["rows"] if x["row"] == int(row))
    fl = zs.load(zp.lats()[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432, r["kappa"], r["c"], r["w"], r["Y"])
    assert [x.lab for x in fl.f] == pickle.load(open(f, "rb"))["lab"]
    pickle.dump(dict(n=[x.n for x in fl.f], r=np.array([x.r for x in fl.f]), pr=np.array([x.pr for x in fl.f]), s=[(np.array(a), np.array(b)) for a, b in fl.s], lev=[x.lev for x in fl.f], odd=[x.odd for x in fl.f], ro=[tuple(x.ro) for x in fl.f], copy=[x.copy for x in fl.f]), open(out, "wb"))


def balance(f, out, secs="55"):
    s, t0, res = String(f), time.time(), []
    memo = {}
    for a, e in enumerate(s.D["sets"]):
        if time.time() - t0 > float(secs):
            print("CLOCK", a, "of", len(s.D["sets"]))
            break
        k = e["n0"]
        if k not in memo:
            memo[k] = s.flat(k) if k else None
        on = memo[k]
        r = dict(set=a, D=on is not None)
        if on:
            r |= s.balance(on, e["n0"], e["n2"], e["image"], e["classes"]) | dict(fields=on)
        res.append(r)
    pickle.dump(res, open(out, "wb"))
    c = Counter((r["U1"], bool(r["hidden"]), r["balance"]) for r in res if r["D"])
    print(f, "sets", len(res), "without D = 0:", sum(not r["D"] for r in res), "| unknown roots", max([r.get("unknown", 0) for r in res]))
    print("  (U(1) left, hidden group left, balance): sets", dict(sorted(c.items(), key=lambda x: (x[0][0], x[0][1], -x[0][2]))[:25]), round(time.time() - t0), "s")

def null(A, p, n):
    """basis of {k : A k = 0 mod p}, p prime"""
    A = np.unique(np.array(A, np.int64).reshape(-1, n) % p, axis=0)
    piv, r = [], 0
    for c in range(n):
        i = np.flatnonzero(A[r:, c])
        if not len(i):
            continue
        A[[r, r + i[0]]] = A[[r + i[0], r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        k = A[:, c].copy()
        k[r] = 0
        A = (A - k[:, None] * A[r]) % p
        piv.append(c)
        r += 1
        if r == len(A):
            break
    out = []
    for c in range(n):
        if c not in piv:
            v = np.zeros(n, np.int64)
            v[c] = 1
            for i, z in enumerate(piv):
                v[z] = -A[i, c] % p
            out.append(v)
    return np.array(out, np.int64).reshape(-1, n)


class Refine:
    """one more unbroken symmetry P of prime order p, commuting with the half turn: balance of the fields that P leaves alone, for every P"""
    def __init__(s, st):
        s.s = st
        b = lattice(st.q0[st.neu]).astype(float)
        s.n, s.pin = len(b), np.linalg.pinv(b)
        s.c = np.round(st.q0 @ s.pin).astype(np.int64)
        assert np.abs(s.c[st.neu] @ b - st.q0[st.neu]).max() < 1e-3
        s.back = st.pinv @ st.q0 @ s.pin                                       # Euclidean root -> coordinates

    def all(s, e, n0, n2, trace, p, rows=(), top=6, cap=2**19, seed=5):
        """rows: characters already imposed (their fields are out of n0, n2)"""
        st, img = s.s, np.array(e["image"])
        d = np.array([s.c[i] - s.c[img[i]] for i in st.neu])
        K = null(d, p, s.n)
        tot = p**len(K)
        x = np.arange(1, tot) if tot <= cap else np.random.default_rng(seed).integers(1, tot, cap)
        rt, sg, cl = [], [], e["classes"]
        for _, r, pr in st.fixed(e["image"]):
            z = (cl[pr[0][1]][0] - cl[pr[0][0]][0]) % 4
            co = r @ s.back
            assert np.abs(co - np.round(co)).max() < 1e-3
            co = np.round(co).astype(np.int64)
            if z in (0, 2) and not any((co @ k) % m for k, m in rows):
                rt.append(co)
                sg.append(-1 if z == 0 else 1)
        C = np.array([s.c[o[0]] for o in (*n0, *n2)] + rt)
        w = np.array([1] * len(n0) + [-1] * len(n2) + sg)
        base = int(w.sum()) - round(trace)
        A = (K @ C.T % p).astype(np.float32)
        bal = np.empty(len(x), np.int64)
        for a in range(0, len(x), 2**14):
            y = (x[a:a + 2**14, None] // p**np.arange(len(K)) % p).astype(np.float32)
            bal[a:a + 2**14] = (np.round(y @ A).astype(np.int64) % p == 0) @ w - round(trace)
        o = np.argsort(-bal, kind="stable")
        out = []
        for i in o[:top]:
            k = (x[i] // p**np.arange(len(K)) % p) @ K % p
            out.append((int(bal[i]), k, p))
        return base, out, int((bal >= 0).sum()), len(K), len(x) == tot

    def keep(s, o, k, p):
        return tuple(x for x in o if (s.c[x[0]] @ k) % p == 0)


def signature(st, e):
    """products of the charges of the class-0 and class-2 orbits, each row sorted: the same for sets related by a reflection"""
    v0, v2 = (np.array([st.q[list(o)].mean(0) for o in e[k]]) for k in ("n0", "n2"))
    rows = lambda a: tuple(sorted(tuple(np.sort(np.round(x, 2) + 0.)) + tuple(np.sort(np.round(y, 2) + 0.)) for x, y in zip(a @ v0.T, a @ v2.T, strict=True)))   # noqa: E731
    return hash((rows(v0), rows(v2)))


def refine(f, out, p="2", secs="55", first="0", top="400"):
    """for every set with D = 0 and no U(1): the symmetries P of order p with balance >= 0, D = 0 and no U(1) left"""
    st, p, t0, res, memo = String(f), int(p), time.time(), [], {}
    s, c, exact, same = Refine(st), Counter(), True, set()
    for a, e in enumerate(st.D["sets"]):
        if a < int(first):
            continue
        if time.time() - t0 > float(secs):
            print("CLOCK", a, "of", len(st.D["sets"]))
            break
        k0 = e["n0"]
        if k0 not in memo:
            memo[k0] = st.flat(k0) if k0 else None
        on = memo[k0]
        if not on or rk(st.q[[i for o in on for i in o]]) < len(st.B) - 4:
            continue
        S = [i for o in on for i in o]
        sig = signature(st, e)
        if sig in same:                                                        # same products of all charges: a reflection of a hidden group
            c["repeated"] += 1
            continue
        same.add(sig)
        t = float(np.trace(np.linalg.pinv(st.q[S], 1e-8) @ st.q[np.array(e["image"])[S]]))
        base, best, n, dim, full = s.all(e, e["n0"], e["n2"], t, p, top=int(top))
        exact &= full
        c["sets"] += 1
        c["best without D", best[0][0]] += 1
        ok, seen = None, set()
        for b, k, _ in best:
            n0, n2 = s.keep(e["n0"], k, p), s.keep(e["n2"], k, p)
            if (n0, n2) in seen or not n0:
                continue
            seen.add((n0, n2))
            if ok is not None and b < 0:
                break
            q = st.flat(n0)
            if q is None or rk(st.q[[i for o in q for i in o]]) < len(st.B) - 4:
                continue
            r = st.balance(q, n0, n2, e["image"], e["classes"], lambda v, k=k: not (np.round(v @ s.back).astype(np.int64) @ k) % p)
            if not r["U1"]:
                assert r["hidden"] or r["balance"] == b, (r, b)                # two ways to count
                ok = b if ok is None else ok
                res.append(dict(set=a, k=k, p=p, fields=q, N0=n0, N2=n2) | r)
        c["best with D = 0 and no U(1)", ok] += 1
    pickle.dump(res, open(out, "wb"))
    print(f, "order", p, "every symmetry looked at:", exact, dict(sorted(c.items(), key=str)), "kept", len(res), "balances", sorted(Counter(r["balance"] for r in res).items(), reverse=True)[:6], round(time.time() - t0), "s")


def light(st, S, cls):
    """What the unbroken symmetry (class and coset of the charge by the lattice of the fields S that are on) leaves without partner; any number of values.
    -> {kind: [(coset, class), ...]} of light states, number of states without partner that are not three families and one Higgs pair, ranks of the three Yukawa matrices"""
    b = lattice(st.q0[S]).astype(float)
    X = st.q0 @ np.linalg.pinv(b)
    m = 1                                                                      # exact common denominator
    for x in X.ravel():
        if abs(x * m - round(x * m)) > 1e-5 * m:
            m = int(np.lcm(m, Fraction(float(x)).limit_denominator(4000).denominator))
    assert np.abs(X * m - np.round(X * m)).max() < .05, (m, np.abs(X * m - np.round(X * m)).max())
    X = np.round(X * m).astype(np.int64) % m
    by = defaultdict(Counter)
    for i, l in enumerate(st.lab):
        if l[0] or not any(l):
            continue
        c = cls[i]
        if len(c) == 2:                                                        # exchanged pair: one state of each class
            j = st.img[i]
            c = (c[0],) if i < j else (c[1],)
        by[l][tuple(X[i]), c[0] % 4] += 1
    neg = lambda k: (tuple((-np.array(k[0])) % m), (2 - k[1]) % 4)          # noqa: E731

    def net(l):
        a, z = by[l], by[tuple(-x + 0. if isinstance(x, float) else -x for x in l)]
        return Counter({k: n - z[neg(k)] for k, n in a.items() if n > z[neg(k)]})
    out, extra = {}, {}
    for l in list(by):
        if l[1] < 0 and l[2] == 0 and l[3] in (-4, 2) or l in ((0, 1, 1, 1), (0, 0, 0, 6), (0, 0, -1, -3), (0, 0, 1, -3), (0, 0, -1, 3)):
            out[l] = net(l)
        elif l[2] < 1 and l != (0, 1, -1, 1):                                  # one weight of every weak doublet
            extra[l] = sum(net(l).values())
    extra = {k: v for k, v in extra.items() if v}
    want = {(0, 1, 1, 1): 3, (0, -1, 0, -4): 3, (0, -1, 0, 2): 3, (0, 0, 0, 6): 3, (0, 0, -1, -3): 4, (0, 0, -1, 3): 1}
    n = {l: sum(out.get(l, {}).values()) for l in want}
    more = sum(extra.values()) + sum(n[l] - w for l, w in want.items())
    if any(n[l] < w for l, w in want.items()):
        return out, extra | {"too few": n}, None

    def rank(A, B, hs):
        A, B = list(A.elements()), list(B.elements())
        w = np.array([[any(not (sum(np.array(x[0]) for x in (a, b, h)) % m).any() and abs((a[1] + b[1] + h[1] - 2 + 2) % 4 - 2) < 1e-6 for h in hs) for b in B] for a in A], int)
        return int((maximum_bipartite_matching(csr_matrix(w)) >= 0).sum()) if w.any() else 0
    hd = [k for k in out[0, 0, -1, -3] if k[1] == 0]
    y = [rank(out[0, 1, 1, 1], out[0, -1, 0, -4], [k for k in out[0, 0, -1, 3]]), rank(out[0, 1, 1, 1], out[0, -1, 0, 2], hd), rank(Counter({k: v for k, v in out[0, 0, 1, -3].items() if k[1] != 0}), out[0, 0, 0, 6], hd)]
    return out, extra | {str(l): n[l] - w for l, w in want.items() if n[l] != w}, y if not more else [*y, "extra"]


def masses(f, rf, out, low="0"):
    """nine masses and extra pairs for the sets of refine with balance >= low"""
    st, t0, c, good = String(f), time.time(), Counter(), []
    R = [r for r in pickle.load(open(rf, "rb")) if r.get("D", True) and not r["U1"] and r["balance"] >= int(low)]
    for r in R:
        e = st.D["sets"][r["set"]]
        st.img = e["image"]
        _, x, y = light(st, sorted({i for o in r["fields"] for i in o}), e["classes"])
        r["extra"], r["yukawa"] = x, y
        c[r["balance"], bool(r["hidden"]), "extra light: " + str(sum(v for v in x.values() if isinstance(v, int))), str(y)] += 1
        good.append(r)
        if time.time() - t0 > 80:
            print("CLOCK", len(good), "of", len(R))
            break
    pickle.dump(good, open(out, "wb"))
    ok = [r for r in good if not r["extra"] and r["yukawa"] == [3, 3, 3]]
    print(f, rf, "looked at", len(good), "| nine masses, no extra state light:", len(ok), "balances", sorted(Counter(r["balance"] for r in ok).items(), reverse=True), round(time.time() - t0), "s")
    for k, v in sorted(c.items(), key=lambda x: (-x[1], str(x)))[:12]:
        print("   ", k, v)



def full_labels(st, L):
    """charges, sector numbers and right-moving numbers of every field; W; what is counted as zero (rules S, G, H, P of a2cubed_rules.py; the sign rule N, which can only forbid more, is left out)"""
    x = np.hstack([st.q0, np.array(L["n"], np.int64)[:, :2], L["r"], L["pr"]]).astype(np.int64)
    t = np.zeros(33, np.int64)
    t[24:27] = 6
    m = [np.eye(33, dtype=np.int64)[22] * 6, np.eye(33, dtype=np.int64)[23] * 3]
    for i, (e, _) in enumerate(L["s"]):
        for z in e:
            v = np.zeros(33, np.int64)
            v[24 + i] = 6
            v[27:33] = -z
            m.append(v)
    return x, t, [v.tolist() for v in m]


def rules(f, lf, bf, a):
    """set a of BALANCE.pkl with every rule: is W inside the lattice of the fields that are on, do all class-0 and class-2 fields belong, control on the cubic couplings, light states"""
    st, L, r = String(f), pickle.load(open(lf, "rb")), next(z for z in pickle.load(open(bf, "rb")) if z["set"] == int(a))
    e = st.D["sets"][int(a)]
    x, t, mods = full_labels(st, L)
    b0 = hnf(mods)
    z0 = reduce(b0, 0 * t)
    print("cubic couplings", len(st.D["c3"]), "that break the full rule:", sum(reduce(b0, x[list(c)].sum(0) - t) != z0 for c in st.D["c3"]))
    S = sorted({i for o in r["fields"] for i in o})
    b = hnf([*x[S].tolist(), *mods])
    red = lambda v: reduce(b, v)                                               # noqa: E731
    z, tt = red(0 * t), red(t)
    print("on", len(r["fields"]), "| W inside the lattice of the fields on:", tt == z, "| class-0 fields inside:", sum(red(x[o[0]]) == z for o in e["n0"]), "of", len(e["n0"]), "| class-2 fields with an equation:", sum(red(x[o[0]]) == tt for o in e["n2"]), "of", len(e["n2"]))
    st.img, key = e["image"], [red(v) for v in x]
    print("light states:", light_full(st, key, x, red, t, e["classes"]))


def light_full(st, key, x, red, t, cls):
    """as light(), with the full labels; one weight of colour and of the weak force each"""
    by, rep = defaultdict(Counter), {}
    for i, l in enumerate(st.lab):
        if l[0] or not any(l):
            continue
        c = cls[i]
        k = (key[i], (c[0] if len(c) == 1 or i < st.img[i] else c[1]) % 4)
        by[l][k] += 1
        rep[key[i]] = x[i]
    par = lambda k: (red(t - rep[k[0]]), (2 - k[1]) % 4)                       # noqa: E731
    out, bad = {}, {}
    for l in list(by):
        z = by[tuple(-v for v in l)]
        n = Counter({k: m - z[par(k)] for k, m in by[l].items() if m > z[par(k)]})
        if n:
            out[l] = n
    want = {(0, 1, 1, 1): 3, (0, 1, -1, 1): 3, (0, -1, 0, -4): 3, (0, -1, 0, 2): 3, (0, 0, 0, 6): 3, (0, 0, -1, -3): 4, (0, 0, 1, -3): 4, (0, 0, -1, 3): 1, (0, 0, 1, 3): 1}
    for l in {*want, *out}:
        n = sum(out.get(l, {}).values())
        if n != want.get(l, 0):
            bad[l] = n - want.get(l, 0)

    def rank(a, b, h):
        A, B, H = (list(out.get(v, Counter()).elements()) for v in (a, b, h))
        w = np.array([[any(red(rep[p[0]] + rep[q[0]] + rep[k[0]] - t) == red(0 * t) and abs((p[1] + q[1] + k[1] - 2 + 2) % 4 - 2) < 1e-6 for k in {*H}) for q in B] for p in A], int)
        return int((maximum_bipartite_matching(csr_matrix(w)) >= 0).sum()) if w.any() else 0
    return dict(not_three_families_and_one_H=bad, up=rank((0, 1, 1, 1), (0, -1, 0, -4), (0, 0, -1, 3)), down=rank((0, 1, 1, 1), (0, -1, 0, 2), (0, 0, -1, -3)), lepton=rank((0, 0, 1, -3), (0, 0, 0, 6), (0, 0, -1, -3)),
                classes_of_H_u=[k[1] for k in out.get((0, 0, -1, 3), {})], mu_allowed=rank2(out, rep, red, t))


def rank2(out, rep, red, t):
    return any(red(rep[p[0]] + rep[q[0]] - t) == red(0 * t) and abs((p[1] + q[1] - 2 + 2) % 4 - 2) < 1e-6 for p in out.get((0, 0, -1, 3), {}) for q in out.get((0, 0, 1, -3), {}))



GL, FI = 1.12 * 2.235260532105804, 1 / (48 * np.pi**2)                         # size of one more field and of the Fayet-Iliopoulos term, as in m1_m4_vacuum.py


class Hidden:
    """multiplets of the neutral fields under the hidden groups and raising operators (standard signs: every field may be rephased)"""
    def __init__(s, st, L):
        s.st, n = st, len(st.lab)
        key = [(tuple(L["n"][i]), tuple(L["r"][i]), tuple(L["pr"][i])) for i in range(n)]
        s.gen, link = [], []
        for h in st.hid:
            for r in st.D["alg"][h][2]:
                E, used = [], set()
                for i in st.neu:
                    c = [j for j in st.at.get(tuple(np.round(st.q[i] + r, 4) + 0.), ()) if key[i] == key[j] and j not in used]
                    if c:                                                      # two copies: keep the order of the list
                        lev = round(2 * float(st.q[i] @ r / (r @ r)))
                        j = c[0]
                        used.add(j)
                        E.append((i, j, {-1: 1., -2: 2**.5, 0: 2**.5}[lev]))
                s.gen.append((h, r, E))
                link += [(i, j) for i, j, _ in E]
        p = list(range(n))

        def root(i):
            while p[i] != i:
                i = p[i]
            return i
        for i, j in link:
            p[root(i)] = root(j)
        s.of = [root(i) for i in range(n)]
        s.mem = defaultdict(list)
        for i in st.neu:
            s.mem[s.of[i]].append(i)

    def invariants(s, ms):
        """ms: sorted multiplets (with repetition) -> monomials of weight zero, basis of invariant polynomials (columns)"""
        st = s.st
        M = {}
        for c in itertools.product(*(s.mem[m] for m in ms)):
            if not st.q0[list(c)].sum(0).any():
                M.setdefault(tuple(sorted(c)), len(M))
        rows = defaultdict(dict)
        for g, (_, _, E) in enumerate(s.gen):
            to = {i: (j, z) for i, j, z in E}
            for m, a in M.items():
                for i in set(m):
                    if i in to:
                        l = list(m)
                        l.remove(i)
                        k = (g, tuple(sorted([*l, to[i][0]])))
                        rows[k][a] = rows[k].get(a, 0.) + m.count(i) * to[i][1]
        A = np.zeros((len(rows), len(M)))
        for a, r in enumerate(rows.values()):
            for b, z in r.items():
                A[a, b] = z
        if not len(A):
            return list(M), np.eye(len(M))
        _, w, v = np.linalg.svd(A)
        return list(M), v[int((w > 1e-9).sum()):].T


def terms(f, lf, a, top, out):
    """all invariant terms with one class-2 field and up to TOP - 1 class-0 fields of set a: {number of fields: [(coefficient number, y, xs, weight)]}"""
    st, L, t0 = String(f), pickle.load(open(lf, "rb")), time.time()
    e, H = st.D["sets"][int(a)], Hidden(st, L)
    x, t, mods = full_labels(st, L)
    b0 = hnf(mods)
    X, Y = [o[0] for o in e["n0"]], [o[0] for o in e["n2"]]
    cls = {i: c[0] for i, c in enumerate(e["classes"])}
    rng = np.random.default_rng(3)
    h = rng.integers(-2**40, 2**40, 33)
    red = np.array([reduce(b0, v) for v in x], np.int64)
    del red
    G = x[:, :22]
    gh = G @ h[:22]
    res = {}
    X = np.array(X)
    for N in range(3, int(top) + 1):                                           # halves meet in the middle on the gauge charge
        k = N - 1
        a1, a2 = k // 2, k - k // 2
        combos = lambda m: np.array(list(itertools.combinations_with_replacement(range(len(X)), m)), np.int32).reshape(-1, m)   # noqa: E731
        A, B = combos(a1), combos(a2)
        sb = gh[X[B]].sum(1)
        o = np.argsort(sb)
        sb = sb[o]
        found = defaultdict(set)
        for y in Y:
            w = -gh[y] - gh[X[A]].sum(1)
            lo, hi = np.searchsorted(sb, w), np.searchsorted(sb, w, "right")
            for i in np.flatnonzero(hi > lo):
                for j in o[lo[i]:hi[i]]:
                    m = tuple(sorted([*X[A[i]].tolist(), *X[B[j]].tolist()]))
                    if m in found[y]:
                        continue
                    if not G[[y, *m]].sum(0).any() and not any(reduce(b0, x[[y, *m]].sum(0) - t)):
                        found[y].add(m)
        blocks = sorted({tuple(sorted(H.of[i] for i in (y, *m))) for y in found for m in found[y]})
        T, n, zero = [], 0, 0
        for ms in blocks:
            M, V = H.invariants(ms)
            hit = {m: i for i, m in enumerate(M)}
            sm = {(y, m) for y in found for m in found[y] if tuple(sorted(H.of[i] for i in (y, *m))) == ms}
            if not V.shape[1]:
                zero += len(sm)
                continue
            new = [(n, y, m, w.tolist()) for y, m in sorted(sm) if np.abs(w := V[hit[tuple(sorted((y, *m)))]]).max() > 1e-9]
            zero += len(sm) - len(new)                                         # products that no invariant contains
            T += new
            n += V.shape[1] if new else 0
        res[N] = dict(terms=T, coefficients=n)
        print(N, "fields: products", sum(map(len, found.values())), "forbidden by the hidden group", zero, "left", len(T), "free coefficients", n, "| equations with a term", len({z[1] for z in T}), round(time.time() - t0), "s", flush=True)
        pickle.dump(res, open(out, "wb"))
    assert all(cls[i] == 0 for i in X)



def first(f, lf, a, tf="", secs="12"):
    """fewest fields of a product allowed by every label in each equation (integer programme; the hidden non-abelian groups are left out, so the true order can be higher)"""
    st, L, t0 = String(f), pickle.load(open(lf, "rb")), time.time()
    e = st.D["sets"][int(a)]
    x, t, mods = full_labels(st, L)
    X, M = [o[0] for o in e["n0"]], np.array(mods).T
    T = pickle.load(open(tf, "rb")) if tf else {}
    low = {}
    for N in sorted(T):
        for _, y, _, _ in T[N]["terms"]:
            low.setdefault(y, N)
    out = {}
    A = np.hstack([x[X].T, M]).astype(float)
    n, m = len(X), M.shape[1]
    b0 = hnf(mods)
    for o in e["n2"]:
        y = o[0]
        if y in low:
            out[y] = low[y]
            continue
        b = (t - x[y]).astype(float)
        r = milp(np.r_[np.ones(n), np.zeros(m)], constraints=LinearConstraint(A, b, b), integrality=np.ones(n + m), bounds=Bounds(np.r_[np.zeros(n), -400 * np.ones(m)], np.r_[60 * np.ones(n), 400 * np.ones(m)]), options=dict(time_limit=float(secs)))
        if r.x is None:
            print(y, "no product found:", r.message[:60])
            out[y] = None
            continue
        k = np.round(r.x[:n]).astype(int)
        assert not any(reduce(b0, x[y] + k @ x[X] - t))
        out[y] = int(k.sum()) + 1
        print("equation", y, "fields", out[y], "proved least" if r.status == 0 else f"at least {int(np.ceil(r.mip_dual_bound)) + 1}", {X[i]: int(k[i]) for i in np.flatnonzero(k)}, round(time.time() - t0), "s", flush=True)
    print("equations by the number of fields of their first product:", dict(sorted(Counter(v if v else 99 for v in out.values()).items())))
    return out



def least(x, M, cols, b, secs=2.5, cap=60):
    """fewest fields of `cols` whose labels add up to b -> (number or None, proved lower bound or None when there is no product at all, the product)"""
    n, m = len(cols), M.shape[1]
    r = milp(np.r_[np.ones(n), np.zeros(m)], constraints=LinearConstraint(np.hstack([x[cols].T, M]).astype(float), b.astype(float), b.astype(float)), integrality=np.ones(n + m), bounds=Bounds(np.r_[np.zeros(n), -400 * np.ones(m)], np.r_[cap * np.ones(n), 400 * np.ones(m)]), options=dict(time_limit=float(secs)))
    if r.x is None:
        return None, None if r.status == 2 else 1, {}
    k = np.round(r.x[:n]).astype(int)
    assert not (x[cols].T @ k + M @ np.round(r.x[n:]).astype(int) - b).any()
    return int(k.sum()), int(k.sum()) if r.status == 0 else int(np.ceil(r.mip_dual_bound - 1e-6)), {cols[i]: int(k[i]) for i in np.flatnonzero(k)}


def orders(f, lf, bf, a, out, skip="", sf="", secs="50"):
    """number of fields of the first product that gives mass to each extra pair (every label, all class-0 fields of the set on, or only those of the file sf): rank of the mass matrices order by order, with the proved most"""
    st, L, t0 = String(f), pickle.load(open(lf, "rb")), time.time()
    r = next(z for z in pickle.load(open(bf, "rb")) if z["set"] == int(a))
    e = st.D["sets"][int(a)]
    x, t, mods = full_labels(st, L)
    M, img, cls = np.array(mods).T, e["image"], e["classes"]
    on = sorted({i for o in r["fields"] for i in o}) if not sf else pickle.load(open(sf, "rb"))["on"]
    print("fields on", len(on), "all left alone by the half turn:", all(img[i] == i for i in on), "| balance", r["balance"])
    b0 = hnf(mods)
    res, seen = {}, {}
    for l in sorted({l for l in st.lab if any(l) and not l[0]}):
        neg = tuple(-u for u in l)
        A, B = [i for i, q in enumerate(st.lab) if q == l], [i for i, q in enumerate(st.lab) if q == neg]
        if l <= neg or not A or not B or str(l) in skip:
            continue
        O, low = np.full((len(A), len(B)), 999), np.full((len(A), len(B)), 999)
        for p, i in enumerate(A):
            for q, j in enumerate(B):
                if len(cls[i]) == len(cls[j]) == 1 and (cls[i][0] + cls[j][0] - 2) % 4:
                    continue
                b = t - x[i] - x[j]
                k = tuple(reduce(b0, b))
                if k not in seen:
                    seen[k] = least(x, M, on, b)[:2] if time.time() - t0 < float(secs) else (None, 1)
                n, m = seen[k]
                O[p, q], low[p, q] = 999 if n is None else n + 2, 999 if m is None else m + 2

        def rank(W, N):
            return int((maximum_bipartite_matching(csr_matrix((W <= N).astype(int))) >= 0).sum()) if (W <= N).any() else 0
        step = lambda W: [(N, rank(W, N)) for N in range(3, 80) if rank(W, N) != (rank(W, N - 1) if N > 3 else -1)]  # noqa: E731
        res[l] = dict(shape=O.shape, found=step(O), most=step(low))
        print(l, O.shape, "rank by number of fields", res[l]["found"], "| proved most", res[l]["most"] if res[l]["most"] != res[l]["found"] else "the same", round(time.time() - t0), "s", flush=True)
    pickle.dump(res, open(out, "wb"))


A0 = np.array([127.95 * (1 - .23122), 127.95 * .23122, 1 / .1180])              # 1/alpha of hypercharge (not rescaled), weak force, colour at M_Z; conventions of core_check70.py
SM, LOW, SUSY = np.array([41 / 6, -19 / 6, -7]), np.array([2 / 3, 2, 2]), np.array([11., 1, -3])
PAIR = {(0, 1, 0, -2): (2 / 3, 0, 1), (0, 1, 0, 1): (1 / 6, 0, 1), (0, 0, 1, -3): (1, 1, 0), (0, 0, 0, 3): (1 / 2, 0, 0), (0, 0, 1, 0): (0, 1, 0)}


def miss(P, ms, x, f, v, G, below=False):
    """largest error of 1/alpha at M_Z (one loop, scalars at ms, gauginos at 3 TeV, 1/alpha = x at the string scale); a pair whose first product has n fields weighs G^(n-3) v^(n-2) string scales, within a factor f both ways (below: anything from ms up to that)"""
    top = 5.27e17 * (4 * np.pi / x)**.5
    r = A0 - x * np.array([5 / 3, 1, 1]) - (SM * np.log(ms / 91.19) + LOW * np.log(ms / 3e3) + SUSY * np.log(top / ms)) / 2 / np.pi
    S, m = np.array([PAIR[l] for l, _ in P]), np.array([min(top, top * G**(n - 3) * v**(n - 2)) for _, n in P])
    lo, hi = np.log(top / np.clip(f * m, ms, top)) / 2 / np.pi, np.log(top / np.clip(m / f, ms, top)) / 2 / np.pi
    if below:
        hi = 0 * hi + np.log(top / ms) / 2 / np.pi
    return linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)]).fun


def forces(*files):
    """do the three forces meet with every extra pair at the size of its first product? files: outputs of `orders` for one set (the last one wins)"""
    R, P = {}, []
    for f in files:
        R |= pickle.load(open(f, "rb"))
    for l, o in R.items():
        if l not in PAIR:                                                      # the conjugate weight of a doublet
            continue
        n = [N for (N, r), q in zip(o["found"], [0, *(r for _, r in o["found"])], strict=False) for _ in range(r - q)]
        P += [(l, N) for N in (n[::2] if l == (0, 0, 1, 0) else n)]            # both weights of a doublet of Y = 0 are in the matrix
    print(files, "pairs", dict(Counter(l for l, _ in P)))
    grid = np.arange(6, 41, 2.)
    for G, v in ((2.5, .225), (2.5, .3), (1., .3)):
        for ms in (3e3, 1e8):
            at = [round(min(miss(P, ms, x, f, v, G) for x in grid), 2) for f in (1.0001, 3, 10)]
            need = next((f for f in (20, 50, 100, 200, 500, 1000, 3000, 10000) if min(miss(P, ms, x, f, v, G) for x in grid) <= .5), "more than 10000") if at[-1] > .5 else "10 or less"
            print(f"growth {G} value {v} m_S {ms:.0e}: miss as they are, within 3, within 10", at, "| common factor that brings it to 0.5:", need, "| any mass below its size:", round(min(miss(P, ms, x, 1, v, G, True) for x in grid), 2), flush=True)


def tops(*rows):
    """cubic up matrices of each light-Higgs candidate: is the second quark as heavy as the first for every mixture?"""
    rng = np.random.default_rng(0)
    for f in rows:
        D = pickle.load(open(f, "rb"))
        Q, U, H = ([i for i, l in enumerate(D["lab"]) if l == w] for w in ((0, 1, 1, 1), (0, -1, 0, -4), (0, 0, -1, 3)))
        Y = np.zeros((len(H), len(Q), len(U)))
        for c, v in D["c3"].items():
            h, q, u = ([i for i in c if i in z] for z in (H, Q, U))
            if len(h) == len(q) == len(u) == 1:
                Y[H.index(h[0]), Q.index(q[0]), U.index(u[0])] = abs(v)
        Y = Y[Y.any((1, 2))]
        r = []
        for _ in range(3000):
            a = (rng.normal(size=len(Y)) + 1j * rng.normal(size=len(Y))) * np.exp(rng.normal(0, 1.5, len(Y)))
            w = np.linalg.svd(np.tensordot(a, Y, 1), compute_uv=False)
            r.append(w[1] / w[0])
        print(f, "H_u with a cubic up coupling", len(Y), "ranks", [rk(y) for y in Y], "| second / first quark over mixtures: least", round(min(r), 4), "median", round(float(np.median(r)), 3), flush=True)


class Zero:
    """F of the class-2 fields (three fields: size of the exact couplings, phases drawn; more fields: drawn with the usual size, whole hidden group respected) and D = 0"""
    def __init__(s, f, lf, a, tf, seed, top):
        st, L = String(f), pickle.load(open(lf, "rb"))
        e, H = st.D["sets"][int(a)], Hidden(st, L)
        s.X, s.Y = [o[0] for o in e["n0"]], [o[0] for o in e["n2"]]
        at, ay, rng = {i: k for k, i in enumerate(s.X)}, {i: k for k, i in enumerate(s.Y)}, np.random.default_rng(seed)
        s.n, T = len(s.X), pickle.load(open(tf, "rb"))
        rows, s.c, s.deg = [], [], []
        ex = {tuple(sorted(k)): abs(v) for k, v in st.D["c3"].items()}
        for N in range(3, top + 1):
            z = rng.normal(size=T[N]["coefficients"]) + 1j * rng.normal(size=T[N]["coefficients"])
            by = defaultdict(list)
            for q in T[N]["terms"]:
                by[q[0]].append(q)
            for k, qs in by.items():
                w = np.array([q[3] for q in qs])
                v = w @ z[k:k + w.shape[1]]
                sym = np.array([np.prod([factorial(c) for c in Counter(q[2]).values()]) for q in qs])
                big = np.abs(v * sym).max()
                if N == 3:
                    g = [ex.get(tuple(sorted((q[1], *q[2]))), 0) for q in qs]
                    v = v / big * max(g) / (1 if big else 1)
                    if len(qs) == 1 or w.shape[1] == 1:
                        v = v / np.abs(v).max() * max(g)
                else:
                    v = v / big * GL**(N - 3)
                for q, c in zip(qs, v, strict=True):
                    rows.append((ay[q[1]], np.bincount([at[i] for i in q[2]], minlength=s.n)))
                    s.c.append(c)
                    s.deg.append(N)
        s.y, s.E, s.c, s.deg = np.array([r[0] for r in rows]), np.array([r[1] for r in rows], float), np.array(s.c), np.array(s.deg)
        Q = st.q[s.X] @ st.B.T
        u = np.linalg.svd(Q - 0, full_matrices=False)
        P = u[2][u[1] > 1e-6]                                                  # directions of the charges that are broken
        s.Q, s.d = Q @ P.T, st.tr @ P.T * FI
        assert np.abs(st.tr - st.tr @ P.T @ P).max() < 1e-6
        # class-0 generators of the hidden groups on the class-0 fields
        s.G = s.matrices(st, H, s.X)

    @staticmethod
    def matrices(st, H, X):
        n, G = len(st.lab), []
        for h in st.hid:
            g = []
            for k, _, E in H.gen:
                if k == h:
                    m = np.zeros((n, n))
                    for i, j, z in E:
                        m[j, i] = z
                    g.append(m)
            if len(g) == 2:
                g.append(g[0] @ g[1] - g[1] @ g[0])
            G += g
        G = [m[np.ix_(X, X)] for m in G]
        return [m for m in G if np.abs(m).max() > 1e-9]

def dominant(f, lf, a, tf, seed="1"):
    """is there a zero with every class-0 field on, for generic coefficients of the products up to N fields?  x is drawn, the coefficients are chosen with F(x) = 0, and the derivative by x must reach every equation (then zeros exist for almost all coefficients)"""
    z, T = Zero(f, lf, a, tf, int(seed), max(pickle.load(open(tf, "rb")))), pickle.load(open(tf, "rb"))
    at, ay, rng = {i: k for k, i in enumerate(z.X)}, {i: k for k, i in enumerate(z.Y)}, np.random.default_rng(int(seed))
    x = np.exp(rng.normal(0, .3, z.n) + 1j * rng.uniform(-3, 3, z.n))
    rows, off = [], 0
    for N in sorted(T):
        rows += [(N, ay[q[1]], np.bincount([at[i] for i in q[2]], minlength=z.n), off + q[0], np.array(q[3])) for q in T[N]["terms"]]
        off += T[N]["coefficients"]
        A = np.zeros((len(z.Y), off), complex)
        for _, y, E, k, w in rows:
            A[y, k:k + len(w)] += w * np.prod(x**E)
        use = np.flatnonzero(np.abs(A).max(1) > 1e-12)
        A = A[use] / np.abs(A[use]).max(1)[:, None]
        r = rk(A)
        c = rng.normal(size=off) + 1j * rng.normal(size=off)
        c = c - np.linalg.pinv(A, 1e-10) @ (A @ c)                             # F(x) = 0 with these
        dead = [z.Y[use[i]] for i in range(len(use)) if np.abs(A[i] * c).max() < 1e-9]
        J = np.zeros((len(z.Y), z.n), complex)
        for _, y, E, k, w in rows:
            J[y] += (w @ c[k:k + len(w)]) * np.prod(x**E) * E
        print(f"to {N} fields: equations {len(use)}, independent as conditions on the coefficients {r}, reached by the derivative {rk(J[use])}, equations whose every term must vanish {len(dead)} {dead}")



class Support:
    """integer programme: which class-0 fields are on at full size (X = |v|^2 / (12 FI) between floor and cap), D = 0 (Cartan; two no single mixed term of a hidden generator), no F equation with one single term up to TOP fields"""
    def __init__(s, f, lf, a, tf, top, floor=.05, cap=6., least=False, near=0, mixed=True):
        s.near = near
        s.st, s.L = String(f), pickle.load(open(lf, "rb"))
        st = s.st
        s.e, s.H = st.D["sets"][int(a)], Hidden(st, s.L)
        s.x, s.t, s.mods = full_labels(st, s.L)
        s.X, T = [o[0] for o in s.e["n0"]], pickle.load(open(tf, "rb"))
        s.at, s.n = {i: k for k, i in enumerate(s.X)}, len(s.X)
        s.nv, s.rows, s.lo, s.hi, s.y = 2 * s.n + 1, [], [], [], {}            # last: largest X
        n = s.n
        Q, b = st.q[s.X] @ st.B.T, -st.tr / 12
        w = np.linalg.svd(np.vstack([Q, b]), full_matrices=False)
        P = w[2][w[1] > 1e-6]
        Q, b = Q @ P.T, P @ b
        for j in range(len(b)):
            s.add({n + i: Q[i, j] for i in range(n)}, b[j], b[j])
        for i in range(n):
            s.add({n + i: 1, i: -cap}, -np.inf, 0)
            s.add({n + i: 1, i: -floor}, 0, np.inf)
            s.add({n + i: 1, 2 * n: -1}, -np.inf, 0)
        pairs = []
        for m in Zero.matrices(st, s.H, s.X):
            pairs.append({tuple(sorted((int(i), int(j)))) for i, j in zip(*np.nonzero(np.abs(m) > 1e-9), strict=True)})
        eq = defaultdict(dict)
        for N in sorted(T):
            if N <= top:
                for _, y, m, w in T[N]["terms"]:
                    if max(map(abs, w)) > 1e-9:
                        eq[y].setdefault(tuple(sorted(s.at[i] for i in m)), N)
        s.eq = eq
        if not mixed:                                                          # no pair at all: then D = 0 of the charges is the whole D = 0
            for z in pairs:
                for i, j in z:
                    s.add({i: 1, j: 1}, -np.inf, 1)
            pairs = []
        for ms in [*eq.values(), *({p: 0 for p in z} for z in pairs)]:         # no single term, neither in F nor in the mixed part of D = 0: every product needs another one with at most `near` more fields, not the same one times a neutral product
            for m, N in ms.items():
                d = {s.mono(q): 1 for q, M in ms.items() if q != m and N - 9 < M <= N + s.near and Counter(m) - Counter(q)}
                d[s.mono(m)] = d.get(s.mono(m), 0) - 1
                s.add(d, 0, np.inf)
        s.least = least

    def var(s):
        s.nv += 1
        return s.nv - 1

    def add(s, d, lo, hi):
        s.rows.append(d)
        s.lo.append(lo)
        s.hi.append(hi)

    def mono(s, m):
        m = tuple(sorted(set(m)))
        if len(m) == 1:
            return m[0]
        if m not in s.y:
            s.y[m] = v = s.var()
            for f in m:
                s.add({v: 1, f: -1}, -np.inf, 0)
            s.add({v: -1, **dict.fromkeys(m, 1)}, -np.inf, len(m) - 1)
        return s.y[m]

    def solve(s, secs):
        r = [(a, b, c) for a, d in enumerate(s.rows) for b, c in d.items()]
        A = csr_matrix(([z[2] for z in r], ([z[0] for z in r], [z[1] for z in r])), shape=(len(s.rows), s.nv))
        integ = np.ones(s.nv)
        integ[s.n:] = 0
        c = np.zeros(s.nv)
        c[2 * s.n] = 1
        c[:s.n] = 1e-3 if s.least else .05
        up = np.ones(s.nv)
        up[s.n:2 * s.n + 1] = 50
        r = milp(c, constraints=LinearConstraint(A, s.lo, s.hi), integrality=integ, bounds=Bounds(np.zeros(s.nv), up), options=dict(time_limit=float(secs), mip_rel_gap=s.gap))
        return r if r.x is not None else None, r.status, r.message

    def loose(s, on):
        """symmetries left by the fields `on` beyond those left by all class-0 fields: the fields they act on (one row for every generator)"""
        k = hnf([*s.x[[s.X[i] for i in on]].tolist(), *s.mods])
        out = [i for i in range(s.n) if any(reduce(k, s.x[s.X[i]]))]
        return out, k


def support(f, lf, a, tf, top="7", secs="50", floor=".02", least="", gap=".02", near="0", mixed="1", cap="6"):
    t0, s = time.time(), Support(f, lf, a, tf, int(top), float(floor), least=bool(least), near=int(near), mixed=mixed == "1", cap=float(cap))
    s.gap, cf = float(gap), f"cuts_{a}.pkl"
    cuts = pickle.load(open(cf, "rb")) if os.path.exists(cf) else []
    for z in cuts:
        s.add({i: 1 for i in z}, 1, np.inf)
    print("programme:", s.nv, "unknowns", len(s.rows), "conditions", round(time.time() - t0, 1), "s")
    for k in range(40):
        r, st, msg = s.solve(max(5, float(secs) - time.time() + t0))
        if r is None:
            print("round", k, "no set:", st, msg[:90], round(time.time() - t0), "s")
            return None
        on = [i for i in range(s.n) if r.x[i] > .5]
        X = r.x[s.n:2 * s.n]
        out, _ = s.loose(on)
        q = s.st.q[[s.X[i] for i in on]]
        print("round", k, "on", len(on), "rank", rk(q), "largest value", round(float((X.max() * 12 * FI)**.5), 3), "fields that feel a symmetry left", len(out), "proved" if st == 0 else "not proved", round(time.time() - t0), "s", flush=True)
        if not out:
            pickle.dump(dict(on=[s.X[i] for i in on], X=X[on], top=int(top)), open(f"support_{a}_{top}{'' if mixed == '1' else 'c'}.pkl", "wb"))
            print("   fields", [s.X[i] for i in on])
            return on
        s.add({i: 1 for i in out}, 1, np.inf)                                  # at least one of them must be on
        cuts.append(out)
        pickle.dump(cuts, open(cf, "wb"))
        if time.time() - t0 > float(secs):
            print("CLOCK")
            return None



class Plain(Zero):
    """the same equations in the fields themselves (values may be zero)"""
    def __init__(s, *a):
        super().__init__(*a)
        w = int(s.E.sum(1).max())
        s.I = np.full((len(s.E), w), s.n)
        for a, e in enumerate(s.E):
            l = [i for i in range(s.n) for _ in range(int(e[i]))]
            s.I[a, :len(l)] = l

    def FJ(s, x, g):
        """F and dF/dx with the products of the mask g"""
        X = np.r_[x, 1.][s.I[g]]
        c, y = s.c[g], s.y[g]
        f, J = np.zeros(len(s.Y), complex), np.zeros((len(s.Y), s.n + 1), complex)
        np.add.at(f, y, c * X.prod(1))
        for p in range(X.shape[1]):
            np.add.at(J, (y, s.I[g][:, p]), c * np.delete(X, p, 1).prod(1))
        return f, J[:, :-1]

    def DJ(s, x):
        a = np.abs(x)**2
        f, J = [a @ s.Q + s.d], [np.vstack([2 * x.real[:, None] * s.Q, 2 * x.imag[:, None] * s.Q]).T]
        for m in s.G:
            z = np.conj(x) @ m @ x
            l, r = np.conj(x) @ m, m @ x                                       # d z = dx* . r + l . dx
            f.append([z.real, z.imag])
            J.append(np.array([np.r_[(l + r).real, (1j * (l - r)).real], np.r_[(l + r).imag, (1j * (l - r)).imag]]))
        return np.concatenate(f), np.vstack(J)

    def newton(s, x, g, steps=60, weight=None):
        """least change that solves F = D = 0; weight: how easily each field moves"""
        w = np.ones(s.n) if weight is None else weight
        W = np.r_[w, w]
        for _ in range(steps):
            f, J = s.FJ(x, g)
            d, K = s.DJ(x)
            A, b = np.vstack([np.hstack([J.real, -J.imag]), np.hstack([J.imag, J.real]), K * 5]), np.r_[f.real, f.imag, d * 5]
            z = -W * np.linalg.lstsq(A * W, b, rcond=1e-7)[0]
            z *= min(1, .15 / np.abs(z).max())
            x = x + z[:s.n] + 1j * z[s.n:]
            if np.abs(b).max() < 1e-14:
                break
        f, _ = s.FJ(x, g)
        d, _ = s.DJ(x)
        return x, float(max(np.abs(f).max(), np.abs(d).max()))


def point(f, lf, a, tf, sf, seed="1", secs="55", tries="6"):
    """from a set of `support`: zeros to its order; neutral masses; then the products with more fields switched on one order after another"""
    t0, P = time.time(), pickle.load(open(sf, "rb"))
    top = max(pickle.load(open(tf, "rb")))
    z, rng, out = Plain(f, lf, a, tf, int(seed), top), np.random.default_rng(int(seed)), []
    on = np.array([z.X.index(i) for i in P["on"]])
    print("fields on", len(on), "equations with a term", len({*z.y}), flush=True)
    for _ in range(int(tries)):
        x = np.zeros(z.n, complex)
        x[on] = np.sqrt(P["X"] * 12 * FI) * np.exp(1j * rng.uniform(-np.pi, np.pi, len(on)) + rng.normal(0, .15, len(on)))
        w = np.full(z.n, 1e-3)
        w[on] = 1
        rec = []
        for N in range(P["top"], top + 1):
            y, b = z.newton(x, z.deg <= N, 150 if N == P["top"] else 60, w if N == P["top"] else None)
            _, J = z.FJ(y, z.deg <= N)
            v = np.linalg.svd(J, compute_uv=False)
            j, q = np.abs(y - x), np.abs(y)
            rec.append(dict(order=N, residual=b, largest=float(q.max()), smallest_on=float(q[on].min()), others=float(np.delete(q, on).max()), moved=float(j.max()) if N > P["top"] else None, moved_relative=float((j[on] / np.maximum(np.abs(x[on]), 1e-12)).max()) if N > P["top"] else None,
                            massive=int((v > 1e-9).sum()), lightest=[float(u) for u in v[v > 1e-9][-3:]], size=[float(np.linalg.norm(z.FJ(y, z.deg == M)[0])) for M in range(3, top + 1)]))
            if b > 1e-9:
                break
            x = y
        out.append((rec, x))
        for r in rec:
            print("  ", {k: ([float(f"{q:.2g}") for q in v] if isinstance(v, list) else float(f"{v:.3g}") if v is not None else None) for k, v in r.items()}, flush=True)
        print("   --", round(time.time() - t0), "s")
        if time.time() - t0 > float(secs):
            break
    pickle.dump(out, open(f"point_{a}_{seed}.pkl", "wb"))



def binomial(f, lf, a, tf, sf, seed="1", out="binom.pkl", tries="30"):
    """a set whose F equations have two terms each: |values| from log-linear equations and D = 0; least possible largest value; phases; then every class-0 field may move and all products to the top order are on"""
    P, z = pickle.load(open(sf, "rb")), None
    z = Plain(f, lf, a, tf, int(seed), max(pickle.load(open(tf, "rb"))))
    on = np.array([z.X.index(i) for i in P["on"]])
    off = np.setdiff1d(np.arange(z.n), on)
    use = z.E[:, off].sum(1) == 0
    A, b, ph = [], [], []
    for y in sorted({*z.y[use]}):
        k = np.flatnonzero(use & (z.y == y))
        k = k[z.deg[k] <= z.deg[k].min()]
        assert len(k) == 2, (z.Y[y], len(k))
        A.append((z.E[k[0]] - z.E[k[1]])[on])
        r = -z.c[k[1]] / z.c[k[0]]
        b.append(np.log(abs(r)))
        ph.append(np.angle(r))
    A, b, ph = np.array(A), np.array(b), np.array(ph)
    print("two-term equations", len(A), "independent", rk(A), "consistent sizes", rk(np.c_[A, b]) == rk(A), "| charges broken", rk(z.Q[on]), "| free complex directions", len(on) - rk(A) - rk(z.Q[on]))
    N = np.linalg.svd(np.vstack([A, z.Q[on].T]))[2][rk(np.vstack([A, z.Q[on].T])):]
    mix = [(int(i), int(j)) for m in z.G for i, j in zip(*np.nonzero(np.abs(m[np.ix_(on, on)]) > 1e-9), strict=True)]
    print("free real sizes", len(N), "| pairs in the mixed part of D = 0:", [(z.X[on[i]], z.X[on[j]]) for i, j in mix])
    rng, best = np.random.default_rng(int(seed)), None
    pin = np.linalg.pinv(A)
    Q, t0 = z.Q[on], time.time()
    assert np.abs(A @ Q).max() < 1e-6                                          # two-term equations are gauge invariant

    def dzero(u):
        """the only point with D = 0 (Cartan) in the orbit of u: convex problem"""
        t = np.zeros(Q.shape[1])
        for _ in range(200):
            e = np.exp(2 * (u + Q @ t))
            g = Q.T @ e + z.d
            if np.abs(g).max() < 1e-14:
                break
            h = -np.linalg.solve(2 * (Q.T * e) @ Q + 1e-15 * np.eye(len(t)), g)
            h *= min(1, 1 / max(1e-9, np.abs(Q @ h).max()))
            t = t + h
        return u + Q @ t, float(np.abs(g).max())

    def cost(s, u0, p=24):
        u, bad = dzero(u0 + N.T @ s)
        return np.log(np.exp(p * u).sum()) / p + 1e3 * min(bad, 1)
    for _ in range(int(tries)):
        u = rng.normal(-1.9, .4, len(on))
        u = u - pin @ (A @ u - b)
        r = minimize(cost, np.zeros(len(N)), args=(u,), method="Powell", options=dict(maxiter=40, ftol=1e-7))
        u, bad = dzero(u + N.T @ r.x)
        bad = max(bad, np.abs(A @ u - b).max())
        if bad < 1e-9 and (best is None or u.max() < best[-1] - 1e-4):
            best = np.r_[u, u.max()]
            print("largest value", round(float(np.exp(best[-1])), 4), "smallest", round(float(np.exp(best[:-1].min())), 5), "median", round(float(np.median(np.exp(best[:-1]))), 4), "failure", f"{bad:.1e}", round(time.time() - t0, 1), "s", flush=True)
        if time.time() - t0 > 40:
            break
    if best is None:
        print("no point with F = D = 0")
        return
    x = np.zeros(z.n, complex)
    ind = []
    for i in range(len(A)):
        if rk(A[[*ind, i]]) > len(ind):
            ind.append(i)
    th = np.linalg.lstsq(A[ind], ph[ind], rcond=None)[0]
    x[on] = np.exp(best[:-1] + 1j * th)
    print("phases consistent", np.abs(np.exp(1j * (A @ th - ph)) - 1).max())
    for m in z.G:
        print("   generator", [(z.X[i], z.X[j], round(float(m[i, j]), 2), np.round(np.conj(x[i]) * m[i, j] * x[j], 4)) for i, j in zip(*np.nonzero(np.abs(m) > 1e-9), strict=True) if x[i] and x[j]])
    y, bad, gen = orbit(z, x)
    print("after the mixed part: D", f"{bad:.1e}", "largest", round(float(np.abs(y).max()), 3), "fields on", int((np.abs(y) > 1e-6).sum()), "class-0 generators broken", gen, "of", z.Q.shape[1] + 2 * len(z.G))
    pickle.dump(dict(on=P["on"], x=x, y=y, best=best, seed=int(seed), A=A), open(out, "wb"))
    for n in range(3, z.deg.max() + 1):
        g_ = z.deg <= n
        fv, J = z.FJ(x, g_)
        d, _ = z.DJ(x)
        w = np.linalg.svd(J, compute_uv=False)
        print("to", n, "fields: F", f"{np.abs(fv).max():.1e}", "D", f"{np.abs(d).max():.1e}", "| neutral class-2 fields with a mass", int((w > 1e-7).sum()), "lightest", [float(f"{q:.2g}") for q in w[w > 1e-7][-3:]])
    print("values", {z.X[i]: round(float(abs(x[i])), 3) for i in on})



def orbit(z, x, steps=400):
    """D = 0 for the Cartan and the mixed part inside the complexified orbit of x (F = 0 is kept); returns point, failure of D, generators still broken"""
    A = [np.diag(q).astype(complex) for q in z.Q.T] + [m + m.T for m in z.G] + [1j * (m - m.T) for m in z.G]
    A, c = np.array(A), np.r_[z.d, np.zeros(2 * len(z.G))]
    for _ in range(steps):
        v = A @ x
        D = (v @ x.conj()).real + c
        if np.abs(D).max() < 1e-14:
            break
        K = 2 * np.real(v @ v.conj().T)
        u = -np.linalg.lstsq(K, D, rcond=1e-11)[0]
        m = np.tensordot(u, A, 1)
        u *= min(1, .5 / max(1e-9, np.abs(m).max()))
        x = expm(np.tensordot(u, A, 1)) @ x
    gen = [q * x for q in z.Q.T] + [m @ x for m in z.G] + [m.T @ x for m in z.G]
    return x, float(np.abs(D).max()), rk(np.array(gen))



def everything(f, lf, a, tf, out, secs="45", low="4", last="0"):
    """all class-0 fields on, random starts: zeros of F and of the whole D to LOW, LOW + 1, ... fields, each order starting at the zero of the one before; how far the next order moves the values"""
    t0, top, R, n = time.time(), int(last) or max(pickle.load(open(tf, "rb"))), [], 0
    Z = [Plain(f, lf, a, tf, s, top) for s in (1, 2, 3)]
    while time.time() - t0 < float(secs):
        n += 1
        z, rng, r = Z[n % 3], np.random.default_rng(n), []
        x = .18 * np.exp(rng.normal(0, .3, z.n) + 1j * rng.uniform(0, 6.28, z.n))
        for N in range(int(low), top + 1):
            y, b = z.newton(x, z.deg <= N, 120)
            if b > 1e-8:
                break
            v = np.linalg.svd(z.FJ(y, z.deg <= N)[1], compute_uv=False)
            r.append(dict(order=N, largest=float(np.abs(y).max()), median=float(np.median(np.abs(y)[np.abs(y) > 1e-3])), small=int((np.abs(y) < 1e-3).sum()), moved=float(np.abs(y - x).max()), masses=int((v > 1e-7).sum()), lightest=float(v[v > 1e-7][-1]), equations=len({*z.y[z.deg <= N]}), size=[float(np.linalg.norm(z.FJ(y, z.deg == m)[0])) for m in range(3, top + 1)]))
            x = y
        if r:
            r[-1]["broken"] = [orbit(z, x)[2], z.Q.shape[1] + 2 * len(z.G)]
        R.append(dict(start=n, table=n % 3 + 1, steps=r, x=x, on=[z.X[i] for i in range(z.n) if abs(x[i]) > 1e-3]))
    pickle.dump(R, open(out, "wb"))
    C = Counter(r["steps"][-1]["order"] if r["steps"] else 0 for r in R)
    print("starts", n, "| last order solved:", dict(sorted(C.items())))
    good = [r for r in R if r["steps"] and r["steps"][-1]["order"] == top]
    for N in range(int(low) + 1, top + 1):
        m = [r["steps"][N - int(low)]["moved"] for r in R if len(r["steps"]) > N - int(low)]
        if m:
            print("  adding", N, "fields: zeros", len(m), "largest change of a value, quartiles", np.round(np.quantile(m, [0, .25, .5, .75, 1]), 3).tolist())
    for r in sorted(good, key=lambda r: r["steps"][-1]["moved"] + r["steps"][-1]["largest"])[:6]:
        q = r["steps"][-1]
        print("  start", r["start"], {k: (float(f"{v:.2g}") if isinstance(v, float) else v if not isinstance(v, list) else [float(f"{u:.1g}") for u in v]) for k, v in q.items()}, "fields on", len(r["on"]))


def nine(f, lf, a, sf, secs="50"):
    """number of fields of the first product Q u H_u, Q d H_d, L e H_d with only the fields of the file sf on (necessary: which d, L and H mixtures stay light is not looked at)"""
    st, L, t0 = String(f), pickle.load(open(lf, "rb")), time.time()
    x, t, mods = full_labels(st, L)
    M, cls, on, b0, seen = np.array(mods).T, st.D["sets"][int(a)]["classes"], pickle.load(open(sf, "rb"))["on"], hnf(mods), {}
    w = lambda l: [i for i, q in enumerate(st.lab) if q == l]                  # noqa: E731
    for name, A, B, H in (("up", (0, 1, 1, 1), (0, -1, 0, -4), (0, 0, -1, 3)), ("down", (0, 1, 1, 1), (0, -1, 0, 2), (0, 0, -1, -3)), ("lepton", (0, 0, 1, -3), (0, 0, 0, 6), (0, 0, -1, -3))):
        A, B, H = w(A), w(B), [h for h in w(H) if 0 in cls[h]]
        O = np.full((len(A), len(B)), 999)
        for p, i in enumerate(A):
            for q, j in enumerate(B):
                for h in H:
                    if len(cls[i]) == len(cls[j]) == 1 and (cls[i][0] + cls[j][0] - 2) % 4:
                        continue
                    k = tuple(reduce(b0, t - x[i] - x[j] - x[h]))
                    if k not in seen:
                        seen[k] = 3 if not any(k) else least(x, M, on, t - x[i] - x[j] - x[h])[0] if time.time() - t0 < float(secs) else None
                        seen[k] = seen[k] if not seen[k] or not any(k) else seen[k] + 3
                    O[p, q] = min(O[p, q], seen[k] or 999)
        r = lambda N: int((maximum_bipartite_matching(csr_matrix((O <= N).astype(int))) >= 0).sum()) if (O <= N).any() else 0   # noqa: B023,E731
        print(name, O.shape, "rank by number of fields", [(N, r(N)) for N in range(3, 80) if r(N) != (r(N - 1) if N > 3 else -1)], round(time.time() - t0), "s", flush=True)


def pushes(f, lf, a, tf, ef, secs="45", zero="1e-6"):
    """at the zeros of `everything`: equations that no neutral mass fixes, and number of fields of the first product of the fields that are on that pushes each of them"""
    t0, st, L = time.time(), String(f), pickle.load(open(lf, "rb"))
    x, t, mods = full_labels(st, L)
    M, b0, top, C = np.array(mods).T, hnf(mods), max(pickle.load(open(tf, "rb"))), []
    Z = [Plain(f, lf, a, tf, s, top) for s in (1, 2, 3)]
    R = [r for r in pickle.load(open(ef, "rb")) if r["steps"] and r["steps"][-1]["order"] == top]
    for r in sorted(R, key=lambda r: -r["steps"][-1]["masses"]):
        z = Z[r["start"] % 3]
        on = [z.X[i] for i in range(z.n) if abs(r["x"][i]) > float(zero)]
        J = np.abs(z.FJ(np.where(np.abs(r["x"]) > float(zero), r["x"], 0), z.deg <= top)[1]).sum(1)
        free = [y for y, w in zip(z.Y, J, strict=True) if w < 1e-9]
        o = [least(x, M, on, t - x[y]) for y in free]
        n = sorted(q[0] + 1 if q[0] else 999 for q in o)
        left = hnf([*x[on].tolist(), *mods])
        C.append(n[0] if n else 999)
        print("start", r["start"], "on", len(on), "neutral masses", r["steps"][-1]["masses"], "of", len(z.Y), "| equations without any mass term", len(free), "their first push, fields (999: never)", n, "| class-0 fields that feel a symmetry left", sum(any(reduce(left, x[i])) for i in z.X), flush=True)
        if time.time() - t0 > float(secs):
            break
    print("first push over the points:", dict(sorted(Counter(C).items())), "lattice rank", len(b0))


def singles(f, a, out):
    """copy of the couplings file with only the fields of set a that the half turn leaves alone (pairs of exchanged fields off)"""
    D = pickle.load(open(f, "rb"))
    e = D["sets"][int(a)]
    e["n0"] = [o for o in e["n0"] if len(o) == 1]
    pickle.dump(D, open(out, "wb"))
    print(out, len(e["n0"]), "fields")


def late(f, lf, mf, low="-2", secs="50"):
    """directions minus the equations born up to N fields, for the sets of `masses` that keep the nine masses and leave nothing light"""
    t0, C = time.time(), defaultdict(list)
    for r in pickle.load(open(mf, "rb")):
        if r["extra"] or r["yukawa"] != [3, 3, 3] or r["balance"] < int(low):
            continue
        with contextlib.redirect_stdout(io.StringIO()):
            o = first(f, lf, r["set"], "", "1.5")
        C[r["balance"], r["n2"], tuple(sorted(v or 999 for v in o.values()))].append(r["set"])
        if time.time() - t0 > float(secs):
            print("CLOCK")
            break
    for (b, n, o), a in sorted(C.items(), key=lambda z: -len(z[1])):
        print(len(a), "sets, e.g.", a[0], "directions", b + n, "equations", n, "| directions minus equations born up to N:", {N: int(b + n - sum(v <= N for v in o)) for N in (3, 5, 7, 9, 12, 15, 18, 21, 25, 40)}, "last", o[-6:], flush=True)


def climb(f, lf, a, tf, sf, secs="45"):
    """from the fields of `support`: zeros of F and of the whole D to 3, 4, 5 ... fields, starting each order at the zero of the one before"""
    t0, P, sd = time.time(), pickle.load(open(sf, "rb")), 0
    top, C = max(pickle.load(open(tf, "rb"))), []
    while time.time() - t0 < float(secs):
        sd += 1
        z, rng = Plain(f, lf, a, tf, sd % 3 + 1, top), np.random.default_rng(sd)
        on, x = np.array([z.X.index(i) for i in P["on"]]), np.zeros(z.n, complex)
        x[on] = np.sqrt(np.maximum(P["X"], .02) * 12 * FI) * np.exp(rng.normal(0, .2, len(on)) + 1j * rng.uniform(0, 2 * np.pi, len(on)))
        r = []
        for N in range(3, top + 1):
            y, b = z.newton(x, z.deg <= N, 120)
            if b > 1e-8:
                r.append((N, "not solved", round(b, 3)))
                break
            v = np.linalg.svd(z.FJ(y, z.deg <= N)[1], compute_uv=False)
            r.append((N, "largest", round(float(np.abs(y).max()), 3), "below 1e-3", int((np.abs(y) < 1e-3).sum()), "generators broken", orbit(z, y)[2], "of", z.Q.shape[1] + 2 * len(z.G), "neutral masses", int((v > 1e-7).sum())))
            x = y
        C.append(r[-1][0])
        print("start", sd, r, flush=True)
    print("starts", sd, "first order not solved", dict(Counter(C)))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
