# ruff: noqa: E501, E731, E741, N803, N806
"""build-freeweak: strings of ONE generator of order twelve, turn (1,7,4)/12 with a whole turn more, in N(E6^4) minus an SU(3), that leave only SU(3) x SU(2) in our block (report build-freeweak.md)

labels           : all shifts of order twelve of the blocks, those of our block that leave only our forces, size of the closed list
norms, quiet     : left norms of the boxes, and the filter without tachyon or gravitino over the whole closed list, word by word
check            : the filter against the full spectrum for shifts kept and thrown
exact            : full spectrum of what is left: tachyon, gravitino, families, lock; keeps the clean ones
table, show      : the 80 strings: pairs, boxes, products, forces, half charges, groups
strings          : data file of the 80 strings
first, ours_first: who goes first at the origin by the rule of build-onetest12 (ours_first: neutral counted for our three forces only)
old, compare     : the same for the strings with lock of E8 + E8 + E6 (list of build-threeplanes)
detail, last, wed: light Higgs, bottom and tau by charges, forces with the chosen masses, pairs married at first order
env FW           : working folder with the intermediate files
"""
import collections
import functools
import itertools
import os
import pickle
import re
import sys
import time

import build_oneturn as T
import build_twelve as W
import numpy as np
from build_nolock import whole

T.other("E6E6E6A2A2")
C = collections.Counter
DIR = os.environ.get("FW", "local/freeweak") + "/"
E = T.E
WORDS = sorted(T.L.words)


@functools.lru_cache(None)
def alcove(ty):
    """order-twelve shifts of a block up to its Weyl group: Kac labels, vectors, class of 12 V, and the label after the rotation that adds a vector of class 1"""
    _, s, m, w, _ = E.comp(ty)
    m = np.array(m)
    lab = [(12 - int(np.dot(a, m)), *a) for a in itertools.product(*[range(12 // k + 1) for k in m]) if np.dot(a, m) <= 12]
    V = np.array([np.array(a[1:]) @ w / 12 for a in lab])
    cl = np.array([E.klass(ty, 12 * v) for v in V])
    th = m @ s
    n = np.vstack([-th, s])
    A = np.round(n @ n.T).astype(int)
    marks = np.r_[1, m]
    rot = None
    for p in itertools.permutations(range(len(n))):
        if all(marks[list(p)] == marks) and (A[np.ix_(p, p)] == A).all() and p[0] and E.klass(ty, w[p[0] - 1]) == 1 and len({p[i] for i in range(len(p)) if marks[i] == 1 and p[i] != i}) == 3 and p[p[p[0]]] == 0 and all(p[p[p[i]]] == i for i in range(len(p))):
            rot = p
            break
    at = {a: i for i, a in enumerate(lab)}
    r = []
    for a in lab:
        b = [0] * len(a)
        for i, x in enumerate(a):
            b[rot[i]] = x
        r.append(at[tuple(b)])
    return lab, V, cl, np.array(r)


def reps(ty):
    r = alcove(ty)[3]
    i = np.arange(len(r))
    return np.flatnonzero((i <= r) & (i <= r[r]))


@functools.lru_cache(None)
def ours():
    """shifts of our block: exactly the six roots of colour and the two of the weak force kept, a root of phase 1/2 that joins them"""
    V, r = alcove("E6")[1], E.comp("E6")[0]
    return [(i, W.spots("E6", V[i])) for i in reps("E6") if whole(r @ V[i]).sum() == 8 and W.spots("E6", V[i])]


def groups():
    """A = (ours, second E6), B = (third E6, A2, A2): lists by class and V^2, one of each set joined by the words of the lattice"""
    e, a = alcove("E6"), alcove("A2")
    s2 = lambda X: np.round(216 * (X * X).sum(1)).astype(int)              # V^2 in units 1/216
    e2, a2 = s2(e[1]), s2(a[1])
    A, B = collections.defaultdict(list), collections.defaultdict(list)
    for i, _ in ours():
        for j in reps("E6"):
            A[e[2][i], e[2][j]].append((i, j, e2[i] + e2[j]))
    for k in range(len(e[0])):
        for l in reps("A2"):
            for m in range(len(a[0])):
                B[e[2][k], a[2][l], a[2][m]].append((k, l, m, e2[k] + a2[l] + a2[m]))
    return {k: np.array(v) for k, v in A.items()}, {k: np.array(v) for k, v in B.items()}


def labels():
    for ty in ("E6", "A2"):
        x = alcove(ty)
        print(ty, "labels", len(x[0]), "up to rotations", len(reps(ty)), "classes", C(x[2].tolist()))
    o = ours()
    print("our block, only SU(3) x SU(2) and V.x = 1/2:", len(o), "places", C(len(x) for _, x in o), [alcove("E6")[0][i] for i, _ in o][:40])
    A, B = groups()
    n = 0
    for g in WORDS:
        a, b = A.get(g[:2]), B.get(g[2:])
        if a is None or b is None:
            continue
        ca, cb = C((a[:, -1] % 36).tolist()), C((b[:, -1] % 36).tolist())
        n += sum(x * cb[(-k) % 36] for k, x in ca.items())
    print("closed list (classes and level):", n)


TOP = 396                                                                    # 11/6, the only tachyon level of the boxes 1, 5, 7, 11, in units 1/216


def norms():
    """norms below 11/6 reached by class g + aV in every block, as rows of zeros and ones; a = 1, 5"""
    out = {}
    for ty in ("E6", "A2"):
        V = alcove(ty)[1]
        for a in (1, 5):
            X = np.zeros((len(V), 3, TOP + 1), bool)
            for i, v in enumerate(V):
                for g in range(3):
                    x = T.B.short(ty, g, a * v)
                    n = 216 * (x * x).sum(1)
                    k = np.round(n).astype(int)
                    assert np.abs(n - k).max(initial=0) < 1e-3
                    X[i, g, k[k <= TOP]] = True
            out[ty, a] = X
    pickle.dump(out, open(DIR + "norms.pkl", "wb"))
    print({k: (v.shape, round(float(v.sum(2).mean()), 2)) for k, v in out.items()})


def conv(X, Y):
    """sums of two sets of norms, row by row"""
    Z = np.zeros_like(X)
    for k in np.flatnonzero(Y.any(0)):
        on = Y[:, k]
        Z[on, k:] |= X[on, :TOP + 1 - k]
    return Z


def quiet(part="0", seconds="100"):
    """closed list without a tachyon in the boxes 1 and 5 (and 11, 7): no left vector of norm 11/6"""
    N, (A, B), t0, n = pickle.load(open(DIR + "norms.pkl", "rb")), groups(), time.time(), C()
    g = WORDS[int(part)]
    a, b = A[g[:2]], B[g[2:]]
    keep = []
    for r in range(36):
        x, y = a[a[:, -1] % 36 == r], b[b[:, -1] % 36 == (-r) % 36]
        if not len(x) or not len(y):
            continue
        n["level"] += len(x) * len(y)
        F = {}
        for s in (1, 5):
            P, Q = [], []
            for w, _ in T.L.star:
                p = conv(N["E6", s][x[:, 0], w[0]], N["E6", s][x[:, 1], w[1]])
                q = conv(conv(N["E6", s][y[:, 0], w[2]], N["A2", s][y[:, 1], w[3]]), N["A2", s][y[:, 2], w[4]])[:, ::-1]
                on = p.any(0) & q.any(0)
                P.append(p[:, on])
                Q.append(q[:, on])
            F[s] = np.hstack(P).astype(np.float32), np.hstack(Q).astype(np.float32)
        for k in range(0, len(y), 20000):
            M = F[1][0] @ F[1][1][k:k + 20000].T < .5
            i, j = np.nonzero(M)
            n["no tachyon in 1, 11"] += len(i)
            if len(i):
                ok = np.concatenate([np.einsum("ij,ij->i", F[5][0][i[c:c + 20000]], F[5][1][k + j[c:c + 20000]]) < .5 for c in range(0, len(i), 20000)])
                i, j = i[ok], j[ok]
                n["nor in 5, 7"] += len(i)
                keep.append(np.c_[x[i, :2], y[k + j, :3]].astype(np.int16))
        if time.time() - t0 > float(seconds):
            print("CLOCK at", r)
            break
    K = np.vstack(keep)
    np.save(DIR + f"quiet_{part}.npy", K)
    print("word", g, dict(n), round(time.time() - t0), "s", flush=True)


def vb(z):
    return [alcove(ty)[1][i] for ty, i in zip(T.TYPES, z, strict=True)]


@functools.lru_cache(None)
def locked(i):
    return W.locks("E6", alcove("E6")[1][i])


def check(n="60"):
    """the test by norms against the exact one: random shifts of the closed list, and survivors"""
    A, B = groups()
    rng, c, R = np.random.default_rng(5), C(), W.engine("twelve")
    K = np.load(DIR + "quiet_0.npy")
    kept = set(map(tuple, K.tolist()))
    g = WORDS[0]
    a, b = A[g[:2]], B[g[2:]]
    for q in range(2 * int(n)):
        if q % 2:
            z = tuple(K[rng.integers(len(K))].tolist())
        else:
            x = a[rng.integers(len(a))]
            y = b[b[:, -1] % 36 == (-x[-1]) % 36]
            z = (*x[:2].tolist(), *y[rng.integers(len(y))][:3].tolist())
        s = W.Gen(vb(z), 12, R)
        assert s.level()
        c["kept" if z in kept else "thrown", "tachyon in", s.tachyon()] += 1
    print(sorted(c.items(), key=str))


def exact(part="0", of="1", seconds="100"):
    """survivors: no tachyon at all, gravitino, lock, three families"""
    R, t0 = W.engine("twelve"), time.time()
    f = DIR + f"exact_{part}_{of}.pkl"
    done, n, good = pickle.load(open(f, "rb")) if os.path.exists(f) else (0, C(), [])
    K = np.vstack([np.load(DIR + f"quiet_{i}.npy") for i in range(9)])[int(part)::int(of)]
    sp = dict(ours())
    while done < len(K) and time.time() - t0 < float(seconds):
        z = tuple(K[done].tolist())
        done += 1
        n["survivors"] += 1
        lk = [(b + 1, locked(z[b])) for b in (1, 2) if locked(z[b])]
        s = W.Gen(vb(z), 12, R)
        t = s.tachyon()
        n["tachyon in", t] += 1
        if t is not None:
            continue
        g = s.gravitini()
        n["no tachyon, gravitini", g, "lock", bool(lk)] += 1
        S = np.pad(sp[z[0]][0][2], ((0, 0), (0, T.OFF[-1] - T.OFF[1])))
        m = T.nets(s.fermions(range(0, 12, 2))[0], S)
        n["clean: Q + u", abs(m[0] + m[1])] += 1
        if len(set(m)) == 1:
            n["clean: equal families", abs(m[0]), "lock", bool(lk)] += 1
            if abs(m[0]) == 3 and not g:
                good.append((z, lk, S))
    pickle.dump((done, n, good), open(f, "wb"))
    print("done", done, "of", len(K), round(time.time() - t0), "s", "good", len(good))
    for a, b in sorted(n.items(), key=str):
        print("   ", b, a)


def string(z, lk, S):
    """string with labels: our block 1, the forces of the lock 2, the rest 3 (as the programs of the sign rule read it), and Our of build-onebest"""
    from build_onebest import Our
    s = W.Gen(vb(z), 12, W.engine("twelve")).spectrum()
    assert s.extra == 0
    lk = sorted(((b, x) for b, v in lk for x in v), key=lambda y: (y[1].count("+"), y))[:1]
    o = Our((s.vb, (0,), lk, 0, S), s)
    s.sel, s.raw = np.array(S), list(s.G)
    o.names = list(s.G)
    return s, o, lk


def relabel(s, o):
    on = {n for n in o.lockers}
    s.G = [(a, r, 1 if w == 1 else 2 if n in on else 3) for n, (a, r, w) in enumerate(s.raw)]


def seen(s):
    """norms of every massless left vector under every force, by kind, hand and box"""
    o = []
    for k in "fs":
        p, r, sec = s.out[k]
        c = np.array([np.round(((p @ np.linalg.pinv(x) @ x)**2).sum(1), 2) for _, x, _ in s.raw]).T
        o.append(tuple(sorted(C(tuple(a) + (int(h), int(q)) for a, h, q in zip(c.tolist(), r[:, 6:].sum(1), sec[:, 0], strict=True)).items())))
    return hash((tuple((a, w > 1) for a, _, w in s.raw), *o))


def read():
    out = []
    for f in sorted(os.listdir(DIR)):
        if f.startswith("exact_"):
            out += pickle.load(open(DIR + f, "rb"))[2]
    return out


def table(seconds="100"):
    """every clean string: products of Q u H, families by box and plane, pairs, forces, odd scalars, half charges"""
    import contextlib
    import io

    from build_nofall import miss
    from build_onebest import forces
    t0, L = time.time(), read()
    f = DIR + "table.pkl"
    D = pickle.load(open(f, "rb")) if os.path.exists(f) else {}
    for i, (z, lk, S) in enumerate(L):
        if i in D:
            continue
        if time.time() - t0 > float(seconds):
            break
        s, o, k = string(z, lk, S)
        d = o.summary()
        with contextlib.redirect_stdout(io.StringIO()):
            forces(o)
        at, _ = W.products(o)
        d |= dict(seen=seen(s), lk=k, boxes={a: n for a, n in W.boxes12(o).items() if any(n)}, forces=miss(o.pairs[False])[:2], with_lock=miss(o.pairs[False] + o.pairs[True])[:2])
        for q in "QudLe":
            d["born " + q] = sorted((W.born(o, j) for j in o.p.F[q]), key=str)
            d["born ~" + q] = sorted((W.born(o, j) for j in o.p.F["~" + q]), key=str)
        d["products"] = sorted([sorted(((W.born(o, a), W.born(o, b)) for a, b in v), key=str) + [("H", int(s.out["s"][2][h, 0]))] for h, v in at.items()], key=str)
        d["vis"], d["downs"] = len(o.vis), W.downs(o)
        D[i] = d
    pickle.dump(D, open(f, "wb"))
    print("strings", len(L), "done", len(D), round(time.time() - t0), "s")


def show():
    D, by, c = pickle.load(open(DIR + "table.pkl", "rb")), collections.defaultdict(list), C()
    L = read()
    for i, d in D.items():
        by[d["seen"]].append(i)
        assert d["vis"] == 8 and d["net"] in ([3] * 5, [-3] * 5)
    print("strings", len(D), "different spectra", len(by), "different contents", len({str({k: v for k, v in d.items() if k != "seen"}) for d in D.values()}))
    for v in by.values():
        d = D[v[0]]
        pl = {k: sorted((C(x for x in d["born " + k] if x[1] != "lost") - C(x for x in d["born ~" + k] if x[1] != "lost")).elements()) for k in "Que"}
        c["ranks of Q u per Higgs", str(sorted(C(d["tops"][1]).items()))] += 1
        print("STRING", v[0], "copies", len(v), "labels", [alcove(ty)[0][j] for ty, j in zip(T.TYPES, L[v[0]][0], strict=True)], "| group", d["group"], "| lock", d["lk"], "| pairs", d["pairs"], "| boxes", d["boxes"], "| net born", pl, "| products", d["products"], "| odd scalars", (d["odd_scalars"], d["odd_coloured"], d["odd_weak"]), "half charges", (d["half"], d["half_coloured"], d["half_weak"]), "| first-order Q d H_d, L e H_d", d["downs"], "| forces", d["forces"], d["with_lock"], "| D = 0 leaves", d["breaker"])
    for a, b in sorted(c.items(), key=str):
        print("   ", b, a)


KIND = {1: (0, 1, 2, 3, 4, 13, 18, 23), 2: (30, 31, 38, 39, 60, 62, 66, 67), 3: (24, 46, 64, 74, 25, 47, 65, 75), 4: (26, 28, 42, 44, 52, 54, 70, 72), 5: (34, 35, 48, 50, 56, 58, 76, 77), 6: (6, 7, 15, 16), 7: (8, 14), 8: (5, 17)}


def strings():
    """the closed list: one line per shift, with V and k in whole numbers and the yes or no columns"""
    D, L, by = pickle.load(open(DIR + "table.pkl", "rb")), read(), {}
    for i, d in D.items():
        by.setdefault(d["seen"], i)
    print("# one operation of order twelve, right turn (1,7,4)/12 plus one whole turn, left lattice N(E6^4) minus SU(3): blocks E6, E6, E6, SU(3), SU(3)")
    print("# V = V216 / 216 and the place of our forces S = place36 / 36, in the coordinates of build_twelve.py (TYPES, other lattice E6E6E6A2A2); labels: of order 12, affine node first")
    print("# the same for all 80: class and level close yes | no tachyon yes | no gravitino yes | lock yes | lock inside one force no | no right-handed force yes | only SU(3) x SU(2) x hypercharge on our side yes | k_Y 5/3 yes | three families yes | three right planes different yes | swap of colour and weak by t^7 no | neutral group first by more than the error of the rule no")
    for i, (z, _, S) in enumerate(L):
        d, V = D[i], vb(z)
        V = np.concatenate([np.ravel(v) for v in V])
        v, p = np.round(216 * V).astype(int), np.round(36 * np.array(S)).astype(int)
        assert np.abs(v / 216 - V).max() < 1e-9 and np.abs(p / 36 - S).max() < 1e-9
        kind = next(k for k, x in KIND.items() if by[d["seen"]] in x)
        up = [(h[-1][1], [x for x in h[:-1]]) for h in d["products"]]
        yn = lambda b: "yes" if b else "no"
        print(i, "| kind", kind, "| one heavy up quark per Higgs", yn(d["products"] and max(d["tops"][1]) == 1), "| free top of box 0", yn(any(h == 0 for h, _ in up)), "| behind for sure", yn(kind == 4), "| extra pairs", d["pairs"], "| labels", z, "| group", d["group"], "| place36", p.tolist(), "| V216", v.tolist())


def rule12():
    """the order-twelve rule of build-onetest, kept on this lattice"""
    import build_onetest12 as T12
    T.other("E6E6E6A2A2")
    return T12


def start(s, o, most=40, falls=True):
    """who goes first at the origin: {kind: least mean mass^2 over sets with charge zero and no first-order product between them}, masses of the Higgs and of the odd scalars, falls of the odd scalars"""
    from build_whofirst import kinds, steepest
    T12 = rule12()
    if o is not None:
        relabel(s, o)
    Q = T12.Rule12(s)
    m, comp = T12.O.rule_masses(s, Q)
    V = T12.O.Small(s, Q, m, 12)
    k, _ = kinds(V, Q)
    g, zero = Q.conj[V.F], np.flatnonzero(Q.hand == 0)
    bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
    ok, col = np.ones(len(V.F), bool), V.S[:, :2].any(1)
    weak, el = ~col & (V.S[:, 3] != 0), ~col & (V.S[:, 3] == 0) & (V.S[:, 2] != 0)
    out = {"multiplets": {str(x): (round(float(V.mu[k == x].min()), 4), int((V.mu[k == x] < 0).sum())) for x in sorted(set(k.tolist()))}, "odd": sorted({round(float(m[x]), 4) for x in zero})}
    for what, al, need in (("neutral", V.neutral, None), ("Higgs", ~col & ~el, weak), ("electric", ~col, el), ("colour", ok, col)):
        b, cut = steepest(V, bad, V.mu, al, need, most=most) if al.any() and (need is None or need.any()) else (None, False)
        out[what] = None if b is None else (round(float(b[0]), 4), dict(C(str(x) for x in k[b[1]])), "cut" if cut else "")
        if what == "neutral" and b is not None and len(zero):
            x = np.array([Q.contact(i, g[b[1]]) @ b[2] for i in zero])
            out["odd along the neutral set"] = round(float(x.min()), 3)
    free = np.zeros_like(bad)
    for what, al in (("bound neutral", V.neutral), ("bound no colour", ~col), ("bound all", ok)):
        b, _ = steepest(V, free, V.mu, al)
        out[what] = None if b is None else round(float(b[0]), 4)
    us = (V.S == 0).all(1)
    for what, b, al, ne in (("neutral for us", bad, us, None), ("bound neutral for us", free, us, None), ("touches our forces", bad, ok, ~us)):
        b, cut = steepest(V, b, V.mu, al, ne, most=most if "bound" not in what else 300)
        out[what] = None if b is None else (round(float(b[0]), 4), dict(C(str(x) for x in k[b[1]])), "cut" if cut else "")
    if falls:
        x, rows, n = T12.O.tree(s, Q)
        out["falls"], out["neutral fields"] = x, n
    return out


def first(seconds="100", *only):
    """start() on one string of every different spectrum"""
    t0, L = time.time(), read()
    D = pickle.load(open(DIR + "table.pkl", "rb"))
    f = DIR + "first.pkl"
    F = pickle.load(open(f, "rb")) if os.path.exists(f) else {}
    one = {}
    for i, d in D.items():
        one.setdefault(d["seen"], i)
    todo = [i for i in one.values() if i not in F and (not only or str(i) in only)]
    while todo and time.time() - t0 < float(seconds):
        i = todo.pop(0)
        s, o, _ = string(*L[i])
        F[i] = start(s, o)
        pickle.dump(F, open(f, "wb"))
        print(i, round(time.time() - t0), "s", F[i], flush=True)
    print("left", len(todo))


def old(path, seconds="100", most="15", only=""):
    """the same start() for the strings with lock of E8 + E8 + E6 (list of build-threeplanes), every place"""
    import ast

    import build_onetest12  # noqa: F401  (puts the lattice E8 + E8 + E6 back)
    import build_whofirst  # noqa: F401
    global rule12
    rule12 = lambda: build_onetest12
    assert T.TYPES[0] == "E8"
    from build_onebest import Our
    assert T.TYPES[0] == "E8"
    t0, f = time.time(), DIR + ("old_short.pkl" if not only else "old_long.pkl")
    F = pickle.load(open(f, "rb")) if os.path.exists(f) else {}
    L = [l for l in open(path) if l[0] != "#" and "| lock []" not in l]
    for l in L:
        nm = l.split(" |")[0]
        if nm in F or (only and nm not in only.split(",")) or time.time() - t0 > float(seconds):
            continue
        V = np.array(ast.literal_eval(l.split("| V72 ")[1].strip())) / 72
        S = np.array(ast.literal_eval(l.split("| place36 ")[1].split(" | V72")[0])) / 36
        lk = ast.literal_eval(re.search(r"\| lock (\[\(.*?\)\]) \| group", l)[1])
        s = W.Gen([V[:12], V[12:24], V[24:]], 12, W.engine("twelve")).spectrum()
        s.sel, s.raw = S, list(s.G)
        w = T.where(S[:1])
        o = Our((s.vb, (w - 1,), lk, 0, S), s)
        on = set(o.lockers)
        o.own = w
        s.G = [(a, r, 1 if b == w else 2 if n in on else 3) for n, (a, r, b) in enumerate(s.raw)]
        F[nm] = start(s, None, most=int(most), falls=False) | {"right": "no right-handed force yes" in l, "one": "one heavy up quark per Higgs yes" in l}
        pickle.dump(F, open(f, "wb"))
    print("places with lock", len(L), "done", len(F), round(time.time() - t0), "s")


def compare():
    """places of E8 + E8 + E6: neutral for our forces against what touches them; ahead and behind only beyond the error of the rule, 0.0085"""
    F, G = (pickle.load(open(DIR + f, "rb")) for f in ("old_short.pkl", "old_long.pkl"))
    sig = lambda d: str([d[k] for k in ("multiplets", "odd", "bound all", "one", "right")] + [(d["bound neutral for us"] or [0])[0]])
    deep, N = collections.defaultdict(list), collections.defaultdict(list)
    for n, d in G.items():
        deep[sig(F[n])].append(d)
    for n, d in F.items():
        v = [[x[k][0] for x in [d, *deep.get(sig(d), [])] for k in ks if x.get(k)] for ks in (("neutral for us", "neutral"), ("touches our forces", "Higgs", "electric", "colour"))]
        a, b = (min(x) if x else None for x in v)
        low = (d["bound neutral for us"] or [9])[0]
        w = "undecided" if b is None else "behind" if low - b > .0085 else "ahead" if a is not None and a - b < -.0085 else "undecided"
        N["neutral " + w, "no right-handed force" if d["right"] else "right-handed force", "one heavy up quark per Higgs" if d["one"] else "-"].append((n, a, low, b, d["bound all"]))
    for k, v in sorted(N.items()):
        print(len(v), *k, "| place, neutral found, neutral bound, charged found, bound of everything", v)


def ours_first(most="200", *num):
    """who goes first counted for our three forces only: a field with hidden charges is neutral for us"""
    from build_whofirst import kinds, steepest
    T12, L = rule12(), read()
    for i in map(int, num or (0, 30, 24, 26, 34, 6, 7, 8, 5)):
        t0 = time.time()
        s, o, _ = string(*L[i])
        relabel(s, o)
        Q = T12.Rule12(s)
        m, _ = T12.O.rule_masses(s, Q)
        V = T12.O.Small(s, Q, m, 12)
        k, _ = kinds(V, Q)
        g = Q.conj[V.F]
        bad, free = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)], np.zeros((len(g),) * 2, bool)
        ok, out = (V.S == 0).all(1), {}
        need = ~ok
        for nm, b, al, ne in (("neutral for us", bad, ok, None), ("neutral for us, bound", free, ok, None), ("touches our forces", bad, np.ones(len(ok), bool), need), ("everything, bound", free, np.ones(len(ok), bool), None)):
            r, cut = steepest(V, b, V.mu, al, ne, most=int(most))
            out[nm] = None if r is None else (round(float(r[0]), 4), dict(C(str(x) for x in k[r[1]])), "cut" if cut else "")
        print("FIRST FOR US", i, out, round(time.time() - t0), "s", flush=True)


def detail(*num):
    """first-order products of one string with the scalars in them, their mass^2 by the rule, and the fields of the lowest Higgs set"""
    from build_nolock import FIVE
    from build_whofirst import kinds, steepest
    T12, L = rule12(), read()
    for i in map(int, num):
        s, o, lk = string(*L[i])
        relabel(s, o)
        Q = T12.Rule12(s)
        m, comp = T12.O.rule_masses(s, Q)
        p, box = o.p, s.out["s"][2][:, 0]
        at = lambda l, w: np.flatnonzero((l == 2 * np.array(w)).all(1))
        what = lambda h, comp=comp, Q=Q, box=box, m=m: (int(comp[h]), int(comp[Q.conj[h]]), "box", int(box[h]), "m2", round(float(m[h]), 4))
        print("STRING", i, lk)
        for a, b, h in p.tops()[2]:
            print("   up   Q", W.born(o, a), "u", W.born(o, b), "H_u", what(h), W.dims(o, p.b[h]))
        for name, rows in (("down Q", p.terms(at(p.lf, FIVE[0] + FIVE[4]), p.F["d"], at(p.lb, -FIVE[4]))), ("lepton L", p.terms(p.F["L"], p.F["e"], at(p.lb, -FIVE[3])))):
            for r, n in sorted(C((W.born(o, a), W.born(o, b), what(h), W.dims(o, p.b[h]), W.dims(o, p.f[a]), W.dims(o, p.f[b])) for a, b, h in rows).items(), key=str):
                print("  ", name, r, "x", n)
        V = T12.O.Small(s, Q, m, 12)
        k, _ = kinds(V, Q)
        g = Q.conj[V.F]
        bad = (Q.N[np.ix_(g, g)] > 0) | Q.root[np.ix_(g, g)]
        col = V.S[:, :2].any(1)
        weak, el = ~col & (V.S[:, 3] != 0), ~col & (V.S[:, 3] == 0) & (V.S[:, 2] != 0)
        for nm, al, need in (("neutral", V.neutral, None), ("Higgs", ~col & ~el, weak)):
            b, _ = steepest(V, bad, V.mu, al, need, most=40)
            if b is not None:
                print("   lowest", nm, round(float(b[0]), 4), [(str(k[x]), (int(comp[V.F[x]]), int(comp[g[x]])), "box", int(box[V.F[x]]), round(float(V.mu[x]), 4), round(float(y), 3), W.dims(o, V.P[x])) for x, y in zip(b[1], b[2], strict=True)])
        odd = s.out["s"][2][:, 0] % 2 == 1
        print("   odd scalars", dict(C((int(box[h]), round(float(m[h]), 4), W.dims(o, p.b[h])) for h in np.flatnonzero(odd))))


def last(*num):
    """pairs (colour, weak, 6Y) with and without the lock, the masses that join the forces, the same string read with t^7, rank of the products with one H_d"""
    import contextlib
    import io

    from build_onebest import forces
    L = read()
    al = {ty: {tuple(a): i for i, a in enumerate(alcove(ty)[0])} for ty in ("E6", "A2")}
    print("labels", len(al["E6"]), len(al["A2"]))
    D = pickle.load(open(DIR + "table.pkl", "rb"))

    def turned(s, m):
        """counts of the massless states by box with a -> m a, and group, as a fingerprint"""
        c = C()
        for k in "fs":
            p, r, sec = s.out[k]
            x = np.array([np.round(((p @ np.linalg.pinv(y) @ y)**2).sum(1), 2) for _, y, _ in s.raw]).T
            c.update((k, int(h), int(m * q % 12), *sorted(zip([n for n, _, _ in s.raw], a, strict=True))) for a, h, q in zip(x.tolist(), r[:, 6:].sum(1), sec[:, 0], strict=True))
        return hash(tuple(sorted(c.items(), key=str)))
    one = {}
    for i, d in D.items():
        one.setdefault(d["seen"], i)
    P = {i: [turned(string(*L[i])[0], m) for m in (1, 7)] for i in one.values()}
    at = collections.defaultdict(list)
    for i, v in P.items():
        at[v[0]].append(i)
    print("t -> t^7 takes", {i: at.get(v[1]) for i, v in P.items()})
    sets = {frozenset((v[0], v[1])) for v in P.values()}
    print("fingerprints", len(at), "up to t^7", len(sets))
    for i in map(int, num):
        s, o, _ = string(*L[i])
        with contextlib.redirect_stdout(io.StringIO()):
            forces(o)
        print(i, "pairs without the lock", dict(o.pairs[False]), "with", dict(o.pairs[True]), "| join", W.weakest(o.pairs[False]))


def wed(*num):
    """first-order masses of the extra pairs with every neutral field on, generic numbers: for each kind, fields against antifields, rank, and which boxes keep light fields"""
    from scipy.optimize import linear_sum_assignment
    L = read()
    for i in map(int, num):
        s, o, _ = string(*L[i])
        p = o.p
        for k in "QudLe":
            a, b = p.F[k], p.F["~" + k]
            if not len(b):
                print("  ", i, k, "no pairs: light", C(W.born(o, x) for x in a))
                continue
            M = np.zeros((len(a), len(b)))
            A, B_ = {x: n for n, x in enumerate(a)}, {x: n for n, x in enumerate(b)}
            for x, y, _ in p.terms(a, b, o.neutral):
                M[A[x], B_[y]] = 1
            r = lambda X: int(X[linear_sum_assignment(-X)].sum()) if min(X.shape) else 0
            full = len(a) - r(M)
            born = [W.born(o, x) for x in a]
            out = {}
            for q in sorted(set(born), key=str):
                off = np.array([z != q for z in born])
                out[q] = (born.count(q), full - (int(off.sum()) - r(M[off])))
            lost = [W.born(o, b[n]) for n in range(len(b)) if not M[:, n].any()]
            print("  ", i, k, len(a), "against", len(b), "marry", r(M), "light", full, "| (box, plane): (fields, light ones that need them)", out, "| antifields without any first-order mass", C(lost))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
