# ruff: noqa: E501, E731, E741, N803, N806
r"""build-pure53: a pure hidden force, k_Y = 5/3 and a Higgs in two copies (report build-pure53.md)

half TAG SCAN [SECS] : readings with k_Y = 5/3: is there a root X = (3b,2)_{+-5/6} of the left lattice, its phase X.V, and the number of up masses at first order
lists CASE OUT       : input of sixth_lattices_orbits.cpp for N(A5^4 D4) minus an A2 of an A5 (rest J5): colour in the first block, one block whole.  Cases:
                       1 colour A5, D4 whole;  2 colour J5, D4 whole;  3 colour A5, A5 whole;  4 colour J5, A5 whole;  5 colour D4, A5 whole
check CASE LIST      : 100 random admissible shifts: is one of their orbit in the list?
tables NAME OUT      : tables of sixth_lattices_scan.cpp for the orders x (A5 first), y (J5 first), z (D4 first)
proton               : least number of values in front of the terms that break B or L
one, cand            : the tests of build_pure8.py on this lattice
grade TAG SCAN [N]   : third-turn fields: number of copies against the phase of 3V on them, relative to one field of the same string
"""
import collections
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings("ignore")
C = collections.Counter


ORDER = {"x": ("A5", "A5", "A5", "D4", "J5"), "y": ("J5", "A5", "A5", "A5", "D4"), "z": ("D4", "A5", "A5", "A5", "J5")}
AT = {"x": (0, 1, 2, 4, 3), "y": (3, 0, 1, 2, 4), "z": (4, 0, 1, 2, 3)}          # letters of the glue word (three A5, the A5 that lost its A2, D4) in this order
CASES = {"1": ("x", 3), "2": ("y", 4), "3": ("x", 1), "4": ("y", 1), "5": ("z", 1)}


def install():
    """the new left lattices, under the tags x, y, z"""
    import sixth_lattices_engine as Q
    G = sorted({(*w[:4], w[4] // 3) for w, _ in Q.EXTRA["A5^4"][1]})
    for n, o in AT.items():
        Q.EXTRA["J5" + n] = ORDER[n], [(tuple(3 * g[i] + k if i == 3 else g[i] for i in o), k) for g in G for k in range(3)]
        Q.SCAN.NAME[n] = "J5" + n
    return Q


def lab5(Q):
    """labels of J5 up to the Weyl group of its A2: function vector -> label, and the labels kept"""
    import itertools
    r, s, _, _, lab = Q.E.comp("J5")
    P, at = np.linalg.pinv(s), {}
    k = lambda x: tuple(np.round((x @ P) * 648).astype(int) % 648)
    for i, (_, v, _) in enumerate(lab):
        at[k(v)] = i
    assert len(at) == len(lab)
    W = [np.eye(6)]
    for g in W:
        for a in r:
            h = g @ (np.eye(6) - np.outer(a, a))
            if all(np.abs(h - y).max() > 1e-6 for y in W):
                W.append(h)
    assert len(W) == 6 and len(r) == 6 and itertools
    low = np.array([min(at[k(v @ g)] for g in W) for _, v, _ in lab])
    return lambda x: int(low[at[k(x)]]), low


def setting(case):
    import itertools

    from nosusy_e6_list import alcove
    from nosusy_z3_class import algebra
    from sixth_lattices_d4 import class_map, s3
    Q = install()
    E, (n, pure) = Q.E, CASES[case]
    ty, name = ORDER[n], "J5" + n
    j5, low = lab5(Q)
    label = lambda t, x: j5(x) if t == "J5" else alcove(t, x)
    kind = {t: [[a for a, _ in algebra(E.comp(t)[0][np.abs(E.comp(t)[0] @ v - np.round(E.comp(t)[0] @ v)) < 1e-6])] for _, v, _ in E.comp(t)[4]] for t in set(ty)}
    S3 = s3()
    cm = [class_map(g) for g in S3]
    big = [np.kron(np.diag([1, 0, 0]), np.eye(3)) + np.kron(np.diag([0, 1, 1]), g) for g in S3]
    turn = {"D4": [np.array([alcove("D4", v @ b) for _, v, _ in E.comp("D4")[4]]) for b in big]} | {t: [np.array([label(t, e * v) for _, v, _ in E.comp(t)[4]]) for e in (1, -1)] for t in ("A5", "J5")}
    move = {t: [np.array([label(t, v + min(E.lattice(t, g), key=lambda y: y @ y)) for _, v, _ in E.comp(t)[4]]) for g in range(Q.NCLASS[t])] for t in ("A5", "J5", "D4")}
    H = {(*w[:4], w[4] // 3) for w, _ in Q.EXTRA["A5^4"][1]}
    o, auts = AT[n], []
    for q in itertools.permutations(range(3)):
        p = (*q, 3, 4)
        P = [o.index(p[i]) for i in o]                                                # source position of each position
        if P[0] != 0 or P[pure] != pure:
            continue
        for e in itertools.product((0, 1), repeat=4):
            for m in range(6):
                if all((*((1 - 2 * e[i]) * h[p[i]] % 6 for i in range(4)), cm[m][h[4]]) in H for h in H):
                    auts.append((P, [m if i == 4 else e[i] for i in o]))
    G = [(P, [move[t][w[i]][turn[t][m[i]]] for i, t in enumerate(ty)]) for P, m in auts for w, _ in Q.EXTRA[name][1]]
    whole = lambda t, k: kind[t][k] == [t]
    keep = [[(x[2] if (i != pure or whole(t, k)) and (t != "J5" or low[k] == k) else 99) for k, x in enumerate(E.comp(t)[4])] for i, t in enumerate(ty)]
    return Q, ty, name, pure, kind, keep, G, len(auts)


def lists(case, path):
    Q, ty, name, pure, kind, keep, G, na = setting(case)
    n = len(ty)
    print("case", case, ty, "whole block at", pure, "automorphisms", na, "group", len(G), "labels", [sum(x != 99 for x in k) for k in keep])
    with open(path, "w") as f:
        print(n, file=f)
        print(0, *sorted(range(1, n), key=lambda i: -sum(x != 99 for x in keep[i])), file=f)
        for i, t in enumerate(ty):
            print(len(keep[i]), file=f)
            for k, x in enumerate(Q.E.comp(t)[4]):
                print(keep[i][k], x[1] @ x[1], int(i != pure and "A1" in kind[t][k]), file=f)
        c = [k for k, a in enumerate(kind[ty[0]]) if "A2" in a and keep[0][k] != 99]
        print(len(c), *c, file=f)
        w = [w for w, j in Q.EXTRA[name][1] if j == 0]
        print(len(w), file=f)
        for x in w:
            print(*x, file=f)
        print(len(G), file=f)
        for p, m in G:
            print(*p, file=f)
            for x in m:
                print(*x, file=f)


def check(case, path, tot="100"):
    Q, ty, name, pure, kind, keep, G, _ = setting(case)
    have, rng, got, n = {l.strip() for l in open(path)}, np.random.default_rng(3), 0, 0
    zero = [w for w, j in Q.EXTRA[name][1] if j == 0]
    q = [np.array([x[1] @ x[1] for x in Q.E.comp(t)[4]]) for t in ty]
    while n < int(tot):
        w = zero[rng.integers(len(zero))]
        a = [int(rng.choice([k for k in range(len(keep[i])) if keep[i][k] == w[i]] or [-1])) for i in range(len(ty))]
        if min(a) < 0 or "A2" not in kind[ty[0]][a[0]] or not any("A1" in kind[t][k] for i, (t, k) in enumerate(zip(ty, a, strict=True)) if i != pure):
            continue
        z = 3 * sum(q[i][k] for i, k in enumerate(a))
        if abs(z - round(z)) > 1e-6:
            continue
        n += 1
        got += any(" ".join(str(int(m[i][a[p[i]]])) for i in range(len(ty))) in have for p, m in G)
    print("case", case, "found", got, "of", n)


def tables(n, path):
    Q = install()
    Q.dump("J5" + n, path)


def one(path, V, kY="2.16667", extra="0,2,0"):
    """build_pure8.one on the new lattice (order x): masses by charges, exact parity, what is left"""
    import build_pure8 as P
    import sixth_lattices_parity as PA
    import sixth_lattices_tests as T
    install()
    f = T.model
    T.model = lambda t, r: f("x", r)
    PA.model = T.model
    P.one(path, kY, extra, str(tuple(map(int, V.split(",")))))


def proton(path, V, kY="2.16667", extra="0,2,0", most="6"):
    """least number of values in front of u d d, Q L d, L L e, L Hu, Q Q Q L, u u d e: charges, whole H momentum (each plane at least one unit) of the sum; all neutral fields on.  A lower bound of the true order"""
    import itertools

    import sixth_lattices_tests as T
    install()
    r = next(r for r in T.read(path) if r["V"] == tuple(map(int, V.split(","))) and abs(r["kY"] - float(kY)) < 1e-3 and (r["xu"], r["xd"], r["xe"]) == tuple(map(int, extra.split(","))) and r["up"])
    M = T.model("x", r)
    a, S = M.at, np.vstack([M.c, M.w])
    out = np.eye(M.P.shape[1]) - np.linalg.pinv(S) @ S
    k = lambda p, h: np.round(np.r_[p, h % 1 % (1 - 1e-6)] * 360).astype(np.int32).tobytes()
    P = M.P @ out
    one = {k(P[i], M.h[i]): (P[i], M.h[i]) for i in a["N"]}
    lev = [{k(0 * P[0], 0 * M.h[0]): (0 * P[0], 0 * M.h[0])}]
    for _ in range(int(most) // 2):
        lev.append({k(p + q, h + g): (p + q, (h + g) % 1) for p, h in lev[-1].values() for q, g in one.values()})
    print("sums of 0, 1, 2 ... values:", [len(x) for x in lev])
    arr = [(np.array([p for p, _ in x.values()]), np.array([h for _, h in x.values()])) for x in lev]

    def order(p, h):
        for n in range(int(most) + 1):
            i = n // 2
            A, B = arr[n - i], lev[i]
            if any(k(-p - x, -h - y) in B for x, y in zip(*A, strict=True)):
                return n
        return None
    for nm, ks in {"u d d": ("u", "d", "d"), "Q L d": ("Q+", "L-", "d"), "L L e": ("L-", "L-", "e"), "L Hu": ("L-", "Hu-"), "Q Q Q L": ("Q+",) * 3 + ("L-",), "u u d e": ("u", "u", "d", "e")}.items():
        kinds = [list({k(P[i], M.h[i]): int(i) for i in a[z]}.values()) for z in ks]
        c = C()
        for f in itertools.islice(itertools.product(*kinds), 60):
            c[str(order(P[list(f)].sum(0), M.h[list(f)].sum(0)))] += 1
        print("  ", nm, "values in front (first 60 combinations)", dict(sorted(c.items())), flush=True)


def cand(path, kmax="2.2"):
    import build_pure8 as P
    install()
    P.cand("x", path, "6", kmax)


def rows(tag, path, k=5 / 3):
    import sixth_lattices_tests as T
    return [r for r in T.read(path) if abs(r["kY"] - k) < 1e-3]


def half(tag, path, secs="100"):
    import sixth_lattices_engine as Q
    import sixth_lattices_tests as T
    E, L, t0, out, n = Q.E, Q.E.Left(Q.SCAN.NAME[tag]), time.time(), C(), 0
    for r in rows(tag, path):
        if time.time() - t0 > float(secs):
            break
        n += 1
        ph = "none"
        if r["c"][0] == r["w"][0]:
            t = L.types[r["c"][0]]
            R, S = E.comp(t)[:2]
            v = E.comp(t)[4][r["V"][r["c"][0]]][1]
            o = sum(len(E.comp(x)[1]) for x in L.types[:r["c"][0]])
            Y = r["y"][o:o + len(S)] @ S
            g = T.model(tag, r)
            z = slice(L.off[r["c"][0]], L.off[r["c"][0] + 1])
            c, w = g.c[:, z], g.w[:, z]
            X = [x for x in R if np.abs(x @ c.T).max() > .5 and np.abs(x @ w.T).max() > .5 and abs(abs(x @ Y) - 5 / 6) < 1e-3]
            ph = str(sorted({round(6 * abs(x @ v)) % 6 for x in X}))
        out[ph, r["up"]] += 1
    print(tag, "readings", n, "of", len(rows(tag, path)))
    for (ph, u), m in sorted(out.items()):
        print("   6 X.V =", ph, "| up masses at first order", u, "| readings", m)


def grade(tag, path, most="40"):
    import sixth_lattices_tests as T
    from nosusy_e6_engine import vec
    out = C()
    for r in rows(tag, path)[:int(most)]:
        M = T.model(tag, r)
        V, I = vec(M.L, M.V), np.flatnonzero(M.K == 2)
        g = collections.defaultdict(int)
        for i in I:
            g[tuple(np.round(M.P[i] * 720).astype(int).tolist())] += 1
        p = np.array([M.P[i] for i in I])
        n = np.array([g[tuple(np.round(x * 720).astype(int).tolist())] for x in p])
        for x, m in zip(p, n, strict=True):
            out[int(m), round(6 * float(x @ V) % 6, 2) % 6] += 1
    print(tag, "third-turn fields: (copies, 6 p.V mod 6): number", dict(sorted(out.items())))


if __name__ == "__main__":
    print("==", *sys.argv[1:3])
    dict(half=half, grade=grade, lists=lists, check=check, tables=tables, one=one, cand=cand, proton=proton)[sys.argv[1]](*sys.argv[2:])
