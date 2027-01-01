# ruff: noqa: E501, E731, E741, N803, N806
"""build-nextlattice: which left lattice gives the scalars that break the large force with both hands (report build-nextlattice.md)
Operation t of order twelve, right turn (1,7,4)/12 and one whole turn more, as in build_twelve.py.

ways TYPE         : every shift of order twelve of one block (E6, E7, E8, D5..D10); colour SU(3) and weak SU(2) among the forces kept;
                    is there a way out (fields neutral for both, charges adding to zero, nothing else non-abelian left) with the scalars of box 0 alone?
"""
import collections
import functools
import itertools
import os
import pickle
import sys
import time

import numpy as np
from nosusy_z3_class import algebra
from scipy.optimize import linprog

C = collections.Counter
DIR = os.environ.get("FW", "local/freeweak") + "/next_"
whole = lambda x: np.abs(np.asarray(x) - np.round(x)) < 1e-5
SCALAR = (1, 4, 7)                                                        # box 0: a root of phase x/12 is a scalar of hand + for these x (and its opposite, of hand -)


@functools.lru_cache(None)
def roots(ty):
    k, n = ty[0], int(ty[1:])
    I = np.eye(n + 1 if k == "A" else 8 if k == "E" else n)
    if k == "A":
        return np.array([I[i] - I[j] for i in range(n + 1) for j in range(n + 1) if i != j])
    d = [s * I[i] + t * I[j] for i in range(len(I)) for j in range(i) for s in (1, -1) for t in (1, -1)]
    if k == "D":
        return np.array(d)
    r = np.array(d + [np.array(s) / 2 for s in itertools.product((1, -1), repeat=8) if np.prod(s) == 1])
    for v in ([I[6] + I[7]], [I[6] + I[7], I[5] - I[6]])[7 - n] if n < 8 else []:
        r = r[np.abs(r @ v) < 1e-9]
    return r


@functools.lru_cache(None)
def frame(ty):
    """simple roots, marks, coweights"""
    (_, s), = algebra(roots(ty))
    w = np.linalg.pinv(s).T
    co = np.round(roots(ty) @ w.T).astype(int)
    return s, co[co.sum(1).argmax()], w


@functools.lru_cache(None)
def alcove(ty, n=12):
    _, m, w = frame(ty)
    out, stack = [], [((), 0)]
    for a in m:
        stack = [((*t, x), q + a * x) for t, q in stack for x in range((n - q) // a + 1)]
    out = [(n - q, *t) for t, q in stack]
    return out, np.array([np.array(t[1:]) @ w / n for t in out])


def phases(ty, v):
    return np.round(12 * roots(ty) @ v).astype(int) % 12


def sides(R):
    """(a, b, c): colour and weak force among the roots R, one of each pair of subalgebras"""
    ip, seen, out = np.round(R @ R.T).astype(int), set(), []
    code = {tuple(np.round(2 * x).astype(int).tolist()): i for i, x in enumerate(R)}
    for i in range(len(R)):
        for j in np.flatnonzero(ip[i] == -1):
            k = code[tuple(np.round(2 * (R[i] + R[j])).astype(int).tolist())]
            n = [code[tuple(np.round(-2 * R[x]).astype(int).tolist())] for x in (i, j, k)]
            key = frozenset((i, j, k, *n))
            if key in seen:
                continue
            seen.add(key)
            for c in np.flatnonzero((ip[i] == 0) & (ip[j] == 0)):
                if R[c][np.abs(R[c]) > 1e-6][0] > 0:
                    out.append((R[i], R[j], R[c]))
    return out


def live(P):
    """rows of P that can be on with sizes > 0 and sum zero"""
    left = np.arange(len(P))
    while len(left):
        A = P[left].T
        z = linprog(-np.ones(len(left)), A_eq=A, b_eq=np.zeros(len(A)), bounds=(0, 1), method="highs")
        on = z.x > 1e-7
        if on.all():
            break
        if not on.any():
            return left[:0]
        # those at zero in a solution of largest sum may still be possible: one by one
        extra = [q for q in np.flatnonzero(~on) if linprog(-np.eye(len(left))[q], A_eq=A, b_eq=np.zeros(len(A)), bounds=(0, 1), method="highs").fun < -1e-7]
        keep = on.copy()
        keep[extra] = True
        if keep.all():
            break
        left = left[keep]
    return left


def way(R, P, abc):
    """what is left of the kept roots R when every scalar charge of P neutral for a, b, c that can be on with sum zero is on; None if something else non-abelian stays"""
    Z = np.array(abc)
    Q = np.unique(np.round(P[np.abs(P @ Z.T).max(1) < 1e-6], 6), axis=0) if len(P) else P
    Q = Q[live(Q)] if len(Q) else Q
    k = R[np.abs(R @ Q.T).max(1) < 1e-6] if len(Q) else R
    return len(k) == 8, len(k), int(np.linalg.matrix_rank(Q, 1e-6)) if len(Q) else 0


def ways(ty):
    lab, V = alcove(ty)
    r, n, rows = roots(ty), C(), []
    for l, v in zip(lab, V, strict=True):
        x = phases(ty, v)
        R = r[x == 0]
        n["shifts"] += 1
        G = algebra(R)
        name = "+".join(sorted(a for a, _ in G))
        big = [a for a, _ in G if a != "A1"]
        if not big or len(R) < 8:
            continue
        kinds = {}
        for s in sides(R):
            key = tuple(sorted(C(tuple(np.round(6 * (R @ np.array(s).T)).astype(int).tolist()[i]) for i in range(len(R))).items())), tuple(sorted(C((int(a), *b) for a, b in zip(x.tolist(), np.abs(np.round(r @ np.array(s).T)).astype(int).tolist(), strict=True)).items()))
            kinds.setdefault(key, s)
        if not kinds:
            continue
        n["colour and weak in the block"] += 1
        P = r[np.isin(x, SCALAR)]
        good = [s for s in kinds.values() if way(R, P, s)[0] and len(R) > 8]
        if len(R) == 8:
            n["already alone"] += 1
            rows.append((name, l))
        elif good:
            n["larger force WITH a way out in box 0"] += 1
            rows.append((name, l))
        else:
            n["larger force without it"] += 1
    print(ty, dict(n))
    print("   forces kept of those with a way out, or already alone:", C(a for a, _ in rows).most_common(14))
    pickle.dump(rows, open(DIR + f"ways_{ty}.pkl", "wb"))
    return rows


# the lattice D10 x E7 x A5: coordinates 10 + 8 + 6, filled with zeros up to 33 as the old programs expect
TY, OFFS = ("D10", "E7", "A5"), (0, 10, 18, 24)
WORD = [((0, 0, 2 * k), k) for k in range(3)] + [((2, 1, 2 * k), k) for k in range(3)] + [((3, 0, (3 + 2 * k) % 6), k) for k in range(3)] + [((1, 1, (3 + 2 * k) % 6), k) for k in range(3)]   # D10 classes 0, v, s, c = 0, 1, 2, 3


def klass(ty, y):
    """class of a weight"""
    if ty[0] == "A":
        return round(-int(ty[1:]) * y[0] - y[0]) % (int(ty[1:]) + 1)
    if ty == "E7":
        return int(abs((y[0] - y[6]) % 1 - .5) < 1e-6)
    return round(y.sum()) % 2 if whole(y[0]) else 2 + round(y.sum() - len(y) / 2) % 2


def vecs(ty, g, s, cap=2.):
    """vectors of class g + s with norm up to cap"""
    s = np.asarray(s, float)
    n, out = len(s), []
    if ty[0] == "A":
        off = [np.full(n, -g / n)]
    elif ty == "E7":
        h = np.r_[np.zeros(6), -g / 2, -g / 2]
        off = [h, h + .5]
    else:
        off = [np.full(n, 0. if g < 2 else .5)]
    for o in off:
        A, m = np.zeros((1, 0)), np.zeros(1)
        for i in range(n):
            x = np.arange(np.ceil(-np.sqrt(cap) - o[i] - s[i] - 1e-7), np.sqrt(cap) - o[i] - s[i] + 1e-7) + o[i]
            q = m[:, None] + (x + s[i])[None]**2
            I, J = np.nonzero(q < cap + 1e-6)
            A, m = np.c_[A[I], x[J]], q[I, J]
        t = A.sum(1)
        if ty[0] == "A":
            on = np.abs(t) < 1e-6
        elif ty == "E7":
            on = (np.abs(A[:, 6] + A[:, 7]) < 1e-6) & (np.round(t + g).astype(int) % 2 == 0)
        else:
            on = np.round(t - (0 if g < 2 else n / 2)).astype(int) % 2 == g % 2
        out.append(A[on] + s)
    return np.vstack(out)


def control():
    """sizes of the smallest shells of every class, and the glue"""
    for ty, cl in zip(TY, (4, 2, 6), strict=True):
        n = OFFS[TY.index(ty) + 1] - OFFS[TY.index(ty)]
        for g in range(cl):
            x = vecs(ty, g, np.zeros(n), 2.6)
            m = np.round((x * x).sum(1), 4)
            print(ty, "class", g, "least norm", m[m > 0].min() if g == 0 else m.min(), "how many", int((m == (m[m > 0].min() if g == 0 else m.min())).sum()), "class read back", {klass(ty, y) for y in x[:40]})
    low = {(ty, g): min((x @ x for x in vecs(ty, g, np.zeros(OFFS[i + 1] - OFFS[i]), 2.6)), default=9) for i, ty in enumerate(TY) for g in range((4, 2, 6)[i])}
    print("norm of the words mod 2, should be 0 or 4/3 for the class of the right E6:", [(w, k, round(sum(low[t, g] for t, g in zip(TY, w, strict=True)) % 2, 4)) for w, k in WORD])


UN = 1728                                                                 # norms in units 1/1728
TOP = UN * 11 // 6


def normset(ty, g, s):
    x = vecs(ty, g, s, 11 / 6)
    k = np.round(UN * (x * x).sum(1))
    assert np.abs(UN * (x * x).sum(1) - k).max(initial=0) < 1e-3
    return np.unique(k.astype(int))


def normset_d(s, half):
    """D_n by one coordinate at a time: (class 0 or s, class v or c) as whole numbers used as bit sets"""
    b = [1, 0]
    mask = (1 << (TOP + 1)) - 1
    for y in s:
        x = np.arange(np.ceil(-1.4 - y - half), 1.4 - y - half) + half
        n = np.round(UN * (x + y)**2).astype(int)
        q = [0, 0]
        for u, m in zip(np.round(x - half).astype(int) % 2, n, strict=True):
            for p in (0, 1):
                q[(p + u) % 2] |= (b[p] << int(m)) & mask
        b = q
    return b


def bits(b):
    out = np.zeros(TOP + 1, bool)
    a = np.frombuffer(b.to_bytes(TOP // 8 + 1, "little"), np.uint8)
    out[:] = np.unpackbits(a, bitorder="little")[:TOP + 1]
    return np.flatnonzero(out)


def norms():
    """norms up to 11/6 of every class + aV, a = 1, 5, for D10 and A5"""
    t0 = time.time()
    for ty in ("D10", "A5"):
        V = alcove(ty)[1]
        out = {}
        for a in (1, 5):
            L = []
            for v in V:
                if ty == "A5":
                    L.append([normset(ty, g, a * v) for g in range(6)])
                else:
                    p, q = normset_d(a * v, 0.), normset_d(a * v, .5)
                    L.append([bits(p[0]), bits(p[1]), bits(q[0]), bits(q[1])])
            out[a] = L
        pickle.dump(out, open(DIR + f"norms_{ty}.pkl", "wb"))
        print(ty, len(V), round(time.time() - t0), "s", flush=True)


def dclass(ty):
    V = alcove(ty)[1]
    return np.array([klass(ty, 12 * v) for v in V]), np.round(UN * (V * V).sum(1)).astype(int)


def turned(ty, c):
    """label after adding a vector of class c (a symmetry of the extended diagram): index of the new label"""
    lab, V = alcove(ty)
    s, m, w = frame(ty)
    at = {t: i for i, t in enumerate(lab)}
    R = roots(ty)
    u = next(x for x in w if klass(ty, x) == c and np.abs(R @ x).max() < 1 + 1e-6)   # a weight of that class with r.u = 0, 1, -1
    out = []
    for v in V:
        x = v + u
        for _ in range(500):                                              # back to the alcove
            k = s @ x
            th = m @ s
            if k.min() < -1e-9:
                r = s[k.argmin()]
                x = x - (x @ r) * r
            elif th @ x > 1 + 1e-9:
                x = x - (x @ th - 1) * th
            else:
                break
        a = np.round(12 * (s @ x)).astype(int)
        out.append(at[(12 - int(a @ m), *a.tolist())])
    return np.array(out)


def table(ty):
    """yes or no: box 1 or 5, label, class, norm"""
    L = pickle.load(open(DIR + f"norms_{ty}.pkl", "rb"))
    M = np.zeros((2, len(L[1]), len(L[1][0]), TOP + 1), bool)
    for h, a in enumerate((1, 5)):
        for i, r in enumerate(L[a]):
            for g, x in enumerate(r):
                M[h, i, g, x] = True
    return M


def quiet(seconds="100"):
    """closed list: E7 label of `ways`, class and level, and no left vector of norm 11/6 in the boxes 1 and 5"""
    t0, path = time.time(), DIR + "quiet.pkl"
    good = {l for _, l in pickle.load(open(DIR + "ways_E7.pkl", "rb"))}
    lab, VE = alcove("E7")
    turn = turned("E7", 1)
    es = [i for i, l in enumerate(lab) if l in good and i <= turn[i]]
    ND, NA = table("D10"), table("A5")
    (cD, vD), (cE, vE), (cA, vA) = (dclass(ty) for ty in TY)
    half = np.arange(len(cA)) <= turned("A5", 3)
    done, n, keep = pickle.load(open(path, "rb")) if os.path.exists(path) else (0, C(), [])
    words = [w for w, _ in WORD]
    while done < len(es) and time.time() - t0 < float(seconds):
        e = es[done]
        done += 1
        NE = {(a, g): normset("E7", g, a * VE[e]) for a in (1, 5) for g in (0, 1)}
        for d_, a_ in (((0, 0), (3, 3)) if cE[e] == 0 else ((2, 0), (1, 3))):
            iD, iA = np.flatnonzero(cD == d_), np.flatnonzero((cA == a_) & half)
            rD, rA = (vD[iD] + vE[e]) % 288, (-vA[iA]) % 288
            both = np.intersect1d(rD, rA)
            iD, iA = iD[np.isin(rD, both)], iA[np.isin(rA, both)]
            rD, rA = (vD[iD] + vE[e]) % 288, (-vA[iA]) % 288
            P, Q = [], []
            for h, a in enumerate((1, 5)):
                for w in words:
                    q = np.zeros((len(iA), TOP + 1), bool)                # q[t] : E7 + A5 reach 11/6 - t
                    for m in NE[a, w[1]].tolist():
                        q[:, :TOP + 1 - m] |= NA[h, iA, w[2], :TOP + 1 - m][:, ::-1]
                    p = ND[h, iD, w[0]]
                    on = p.any(0) & q.any(0)
                    P.append(p[:, on].astype(np.float32))
                    Q.append(q[:, on].astype(np.float32))
            P, Q = np.hstack(P), np.hstack(Q)
            for r in both:
                x, y = np.flatnonzero(rD == r), np.flatnonzero(rA == r)
                n["class and level"] += len(x) * len(y)
                i, j = np.nonzero(P[x] @ Q[y].T < .5)
                n["no tachyon in the boxes 1, 5, 7, 11"] += len(i)
                keep.append(np.c_[iD[x[i]], np.full(len(i), e), iA[y[j]]].astype(np.int32))
    pickle.dump((done, n, keep), open(path, "wb"))
    print("E7 shifts", done, "of", len(es), dict(n), round(time.time() - t0), "s", flush=True)


@functools.lru_cache(None)
def engine():
    """the old programs (build_oneturn, build_twelve) on this lattice"""
    import types

    import build_oneturn as T
    import build_twelve as W
    pad = lambda ty, x: np.pad(x, ((0, 0), (0, 9))) if ty == "A5" else x
    T.L = types.SimpleNamespace(star=WORD, words={w for w, k in WORD if k == 0})
    T.TYPES, T.OFF = TY, np.array([0, 10, 18, 33])
    T.ROOT = [np.pad(pad(ty, roots(ty)), ((0, 0), (T.OFF[i], 33 - T.OFF[i + 1]))) for i, ty in enumerate(TY)]
    T.R = np.vstack(T.ROOT)
    T.B.short = lambda ty, g, s: pad(ty, vecs(ty, g, s[:6] if ty == "A5" else s))
    T.BLOCK.clear()
    return T, W, W.engine("twelve")


def string(z):
    T, W, R = engine()
    V = [alcove(ty)[1][i] for ty, i in zip(TY, z, strict=True)]
    return W.Gen([V[0], V[1], np.r_[V[2], np.zeros(9)]], 12, R)


def triples(s, f, R):
    """colour and weak force among the roots R with net 3 in (3, 2) and 6 in 3bar: one of each kind"""
    P = np.round(f @ R.T).astype(np.int8)
    code = {tuple(np.round(6 * x).astype(int).tolist()): i for i, x in enumerate(R)}
    out = {}
    for a, b, c in sides(R):
        A, B, D = (P[:, code[tuple(np.round(6 * x).astype(int).tolist())]] for x in (a, b, c))
        q = int(((A == 1) & (B == 0) & (D == 1)).sum()) - int(((A == 0) & (B == 1) & (D == 1)).sum())
        if abs(q) != 3:
            continue
        t = int(((A == 1) & (B == 0) & (D == 0)).sum()) - int(((A == 0) & (B == 1) & (D == 0)).sum())
        if t != -2 * q:
            continue
        key = tuple(sorted(C(map(tuple, np.sort(np.abs(np.round(R @ np.array([a, b, c]).T)).astype(int), 1).tolist())).items()))
        out.setdefault(key, (a, b, c) if q > 0 else (b, a, c))
    return list(out.values())


def exact(part="0", of="1", seconds="100"):
    """survivors: no tachyon, no gravitino, net three families' worth of colour and weak force in the E7 block"""
    T, W, _ = engine()
    _, _, keep = pickle.load(open(DIR + "quiet.pkl", "rb"))
    K, path, t0 = np.vstack(keep)[int(part)::int(of)], DIR + f"exact_{part}_{of}.pkl", time.time()
    done, n, good = pickle.load(open(path, "rb")) if os.path.exists(path) else (0, C(), [])
    while done < len(K) and time.time() - t0 < float(seconds):
        z = tuple(K[done].tolist())
        done += 1
        if done % 500 == 0:
            T.BLOCK.clear()
        s = string(z)
        assert s.level()
        n["survivors"] += 1
        t = s.tachyon()
        if t is not None:
            n["tachyon in", t] += 1
            continue
        g = s.gravitini()
        n["no tachyon, gravitini", g] += 1
        if g:
            continue
        R = T.ROOT[1][whole(T.ROOT[1] @ s.v)]
        f = s.fermions()[0]
        tr = triples(s, f, R)
        n["clean: net three in the E7 block", bool(tr)] += 1
        good.append((z, tr))
    pickle.dump((done, n, good), open(path, "wb"))
    print("done", done, "of", len(K), round(time.time() - t0), "s", "clean", len(good), sorted(n.items(), key=str), flush=True)


def readall():
    """the closed search of build_readall.py (branch build-excess: every colour and weak force, every Y with three families, way out, lock) on this lattice"""
    import build_readall as RA
    T, W, R = engine()
    RA.FW.vb = lambda z: [alcove("D10")[1][z[0]], alcove("E7")[1][z[1]], np.r_[alcove("A5")[1][z[2]], np.zeros(9)]]
    return RA


def kinds(seconds="100"):
    """clean strings joined by spectrum"""
    RA, (_, W, R) = readall(), engine()
    path, t0 = DIR + "kinds.pkl", time.time()
    _, _, L = pickle.load(open(DIR + "exact_0_1.pkl", "rb"))
    D = pickle.load(open(path, "rb")) if os.path.exists(path) else {}
    for z, tr in sorted(L, key=lambda y: not y[1]):
        if z in D:
            continue
        if time.time() - t0 > float(seconds):
            break
        s = W.Gen(RA.FW.vb(z), 12, R).spectrum()
        D[z] = "+".join(sorted(a for a, _, _ in s.G)), frozenset(RA.prints(s)), len(s.out["f"][0]), len(s.out["s"][0]), bool(tr), s.extra
    pickle.dump(D, open(path, "wb"))
    print("clean", len(L), "done", len(D), "spectra", len({x[1] for x in D.values()}), "with net three in the E7 block", len({x[1] for x in D.values() if x[4]}), "extra vectors", C(x[5] for x in D.values()), round(time.time() - t0), "s", flush=True)


def read(seconds="100", clock="5"):
    """one string of each spectrum, first those with net three in the E7 block: every reading"""
    RA = readall()
    path, t0 = DIR + "read.pkl", time.time()
    D = pickle.load(open(DIR + "kinds.pkl", "rb"))
    one = {}
    for z, x in sorted(D.items(), key=lambda y: not y[1][4]):
        one.setdefault(x[1], z)
    F = pickle.load(open(path, "rb")) if os.path.exists(path) else {}
    for h, z in one.items():
        if h in F:
            continue
        if time.time() - t0 > float(seconds):
            break
        F[h] = z, RA.reading(z, clock=float(clock))
        if len(F) % 20 == 0:
            pickle.dump(F, open(path, "wb"))
    pickle.dump(F, open(path, "wb"))
    print("spectra", len(one), "done", len(F), round(time.time() - t0), "s", flush=True)


def anomalies(step="40"):
    """cubic anomaly of every SU(n) over a sample of the clean strings: should be zero"""
    from build_sixsplit import cubic
    _, _, L = pickle.load(open(DIR + "exact_0_1.pkl", "rb"))
    m = []
    for z, _ in L[::int(step)]:
        s = string(z)
        m.append(cubic(s.fermions()[0], [(a, r) for a, r, _ in s.G if a[0] == "A"]))
    print("strings", len(m), "largest anomaly", max(m))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
