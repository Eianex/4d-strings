# ruff: noqa: E501, E741
r"""core-bridge4: review of Astra's R8393 (three planes + one against three colours + lepton)  (report core-bridge4.md, R12340 to R12352)

Own code: nothing of agents/astra is imported.  Read: core_check56_input.json (M56 as products with 22 vectors), strings4d.front_a7 and niemeier_glue (the frame of front-b-43).
Run: python core_bridge4.py [frame | axes | hyper | level]     (no argument: all; under a minute)
"""
import itertools as it
import json
import sys
from collections import Counter
from fractions import Fraction as Q

import core_check56 as K
import numpy as np

F = K.F
C4 = np.array([[Q(x) for x in r] for r in K.D4], dtype=object)           # centre and three arms
I4 = K.inverse(C4)
INP = json.loads((K.DATA / "core_check56_input.json").read_text())
ROOTS = [F(x) for x in it.product(range(-2, 3), repeat=4) if F(x) @ C4 @ F(x) == 2]      # coordinates in the simple roots
PROD = {k: K.CI @ F(INP[k]) for k in ("V", "d", "u")}                    # coordinates in the 22 vectors
ip = lambda a, b: a @ C4 @ b                                            # noqa: E731
whole = lambda v: all(Q(x).denominator == 1 for x in v)                  # noqa: E731


def a2s():
    """the A2 systems inside D4, as pairs of simple roots; one for each"""
    out = {}
    for a, b in it.combinations(ROOTS, 2):
        if ip(a, b) == -1:
            out.setdefault(frozenset(tuple(s * x) for x in (a, b, a + b) for s in (1, -1)), (a, b))
    return out


BOX = np.array(list(it.product(range(-4, 5), repeat=4)))
CN = np.array(K.D4)


def plane(a, b):
    """basis of the lattice of D4 orthogonal to the A2 (a, b), and its Gram matrix (integers)"""
    n = BOX[(BOX @ CN @ np.array([a, b], dtype=int).T == 0).all(1) & BOX.any(1)]
    no = ((n @ CN) * n).sum(1)
    n, m = n[no == no.min()], int(no.min())                              # the shortest vectors
    u = n[0]
    v = n[n @ CN @ u == -m // 2][0]
    g = [[int(p @ CN @ q) for q in (u, v)] for p in (u, v)]
    assert g[0][0] * g[1][1] - g[0][1] ** 2 == 12                        # 4 x 3 = det D4 x det A2: the whole orthogonal lattice (A2 primitive, index one in the dual)
    return F(u.tolist()), F(v.tolist()), g


def weyl():
    """W(D4) as permutations of the 24 roots"""
    r = np.array(ROOTS, dtype=int)
    ix = {tuple(x): i for i, x in enumerate(r.tolist())}
    g = [tuple(ix[tuple(x)] for x in (r - np.outer(r @ CN @ q, q)).tolist()) for q in r]
    seen, todo = {tuple(range(24))}, [tuple(range(24))]
    while todo:
        x = todo.pop()
        for y in g:
            z = tuple(y[i] for i in x)
            if z not in seen:
                seen.add(z)
                todo.append(z)
    return ix, seen


def frame():
    from strings4d.front_a7 import d4_6_element, d4_6_plane
    from strings4d.niemeier_glue import code, niemeier
    A, (ix, W) = a2s(), weyl()
    sets = [frozenset(ix[r] for r in s) for s in A]
    orbit = {frozenset(w[i] for i in sets[0]) for w in W}
    print("A2 systems in D4:", len(A), "| one orbit of W(D4), order", len(W), ":", orbit == set(sets), "| Gram of the orthogonal plane:", {str(plane(*p)[2]) for p in A.values()})
    # the parent: explicit isometry front-b-43 -> M56.  D4 there: e1-e2, e2-e3, e3-e4, e3+e4, classes [1],[2],[3] = weights of the nodes 4, 1, 3
    b, form = niemeier("D4^6")
    b = np.array([[Q(int(x.p), int(x.q)) for x in r] for r in b.tolist()], dtype=object)
    w4 = K.inverse(K.D4)
    full = [F([int(i == j) for j in range(24)]) for i in range(24)]
    for a_, b_, c_ in it.product(range(4), repeat=3):
        w = [K.f4(a_, K.f4(x, x)) ^ K.f4(b_, x) ^ c_ for x in range(4)] + [a_, b_]
        full.append(np.concatenate([w4[x] if x else F([0] * 4) for x in w]))
    M = K.basis(full)                                                    # M56's parent, rank 24
    MI = K.inverse(M)
    CC = np.kron(np.eye(6, dtype=int).astype(object), C4)
    node = [2, 0, 3, 1]                                                  # node i there -> node here (0 centre)
    there = code("D4^6")                                                 # words of front-b-43, order (a, b, c, f(1), f(w), f(w^2))
    here = {tuple([K.f4(a_, K.f4(x, x)) ^ K.f4(b_, x) ^ c_ for x in range(4)] + [a_, b_]) for a_, b_, c_ in it.product(range(4), repeat=3)}
    maps = [(r, pos) for r in it.permutations((1, 2, 3)) for pos in it.permutations(range(6)) if {tuple((0, *r)[x[pos.index(i)]] for i in range(6)) for x in there} == here]
    print("glue: words", len(there), len(here), "| same label rule in the six blocks: maps", len(maps), "by rule", dict(Counter(r for r, _ in maps)), "| labels untouched and order (c, f1, fw, fw2, a, b):", ((1, 2, 3), (4, 5, 0, 1, 2, 3)) in maps)
    print("   sets of four blocks that carry the words (x,x,x,x) up to relabelling (weight-four supports):", len({tuple(i for i in range(6) if x[i]) for x in here if sum(q > 0 for q in x) == 4}), "of 15")
    pos = (4, 5, 0, 1, 2, 3)
    T = np.full((24, 24), Q(0), dtype=object)
    for i, j in it.product(range(6), range(4)):
        T[4 * i + j, 4 * pos[i] + node[j]] = Q(1)
    G = np.array([[Q(int(x)) for x in r] for r in form.tolist()], dtype=object)
    assert (T @ CC @ T.T == G).all() and round(np.linalg.det(np.array(M @ CC @ M.T, float)), 6) == 1 and all(whole(r) for r in b @ T @ MI)
    print("   explicit map: component (a,b,c,f1,fw,fw2) of front-b-43 -> block", pos, "of M56, nodes e1-e2,e2-e3,e3-e4,e3+e4 -> ", node, "(0 centre): isometry, lattice onto lattice")
    w = np.array([[Q(int(x)) for x in r] for r in d4_6_element().tolist()], dtype=object)
    t = K.inverse(T) @ w @ T                                             # the turn of front-b-43 in the blocks of M56 (rows = images)
    three = [i for i in range(6) if (np.linalg.matrix_power(t[4 * i:4 * i + 4, 4 * i:4 * i + 4], 3) == np.eye(4, dtype=int)).all()]
    k = np.array([[Q(int(x.p), int(x.q)) for x in r] for r in (d4_6_plane()[0].tolist() + d4_6_plane()[1].tolist())], dtype=object) @ T
    print("   blocks with the three-cycle:", three, "| plane removed there as spacetime: block", {i // 4 for r in k for i, x in enumerate(r) if x})
    # colour block of M56
    col = [K.CI @ F(c) for c in INP["colour"]]
    assert not any(x for c in col for x in c[4:])
    a, b2 = col[0][:4], col[1][:4]
    u, v, g = plane(a, b2)
    t0 = t[:4, :4]
    tplane = [F(x) for x in it.product(range(-2, 3), repeat=4) if any(x) and (F(x) @ t0 == F(x)).all() and ip(F(x), F(x)) == 4]
    same = all(ip(x, a) == 0 == ip(x, b2) for x in tplane)
    moved = frozenset(tuple(r) for r in ROOTS if all(ip(r, x) == 0 for x in tplane))
    colour = frozenset(tuple(r) for r in ROOTS if ip(r, u) == 0 == ip(r, v))
    n = sum(1 for g_ in W if frozenset(g_[ix[r]] for r in moved) == frozenset(ix[r] for r in colour))
    print("colour: complement in D4 has Gram", str(g), "| literally the fixed plane of the turn as written:", same, "| Weyl elements of that block (symmetries of the parent, five blocks untouched) that make it so:", n, "of", len(W))
    print("   roots that the turn moves in that block =", "colour" if moved == colour else "another A2", "| after alignment = the six colour roots")
    # what survives in the daughter lattice of M56
    S = K.String(INP)
    d = PROD["d"]
    print("d norm", d @ K.C @ d, "| blocks where d is not zero:", [i for i in range(6) if any(d[4 * i:4 * i + 4])])
    keep = {}
    for i in range(5):
        x = [plane(*p)[:2] for p in A.values()]
        emb = lambda y, i=i: F([0] * (4 * i) + list(y) + [0] * (18 - 4 * i))    # noqa: E731
        ok = [all(S_in(S, emb(y)) for y in p) for p in x]
        keep[i] = sum(ok)
    keep[5] = int(all(S_in(S, F([int(j == k_) for j in range(22)])) for k_ in (20, 21)))
    print("A2(2) planes of each block that stay whole in M56 (16 per block; block 5 has one left, its A2 was removed):", keep)
    print("   sets of four blocks with a plane in each:", [q for q in it.combinations(range(6), 4) if all(keep[i] for i in q)])
    # intersection of the daughter with the real plane of colour's complement
    P = [F([*y, *([0] * 18)]) for y in (u, v)]
    pts = [(i, j, m) for m in (2, 3, 4, 6) for i, j in it.product(range(m), repeat=2) if (i or j) and S_in(S, (P[0] * i + P[1] * j) / m)]
    print("   the daughter meets that plane exactly in A2(2):", not pts, "| the whole D4 of colour is in the daughter:", all(S_in(S, F([int(j == k_) for j in range(22)])) for k_ in range(4)))


def S_in(S, x):
    """x in the daughter lattice"""
    return whole(x @ K.C @ S.B.T @ S.GI)


def local():
    a, b = (K.CI @ F(c) for c in INP["colour"])
    a, b = a[:4], b[:4]
    u, v, _ = plane(a, b)
    W = (PROD["V"] + PROD["u"])[:4]
    Y = (K.CI @ F([Q(y).limit_denominator(36) for y in INP["Y stored"]]))[:4]
    return a, b, u, v, W, Y


def triples(a, b):
    """the 18 roots outside the A2 as six triples (each a colour triplet or antitriplet)"""
    out = {}
    for r in ROOTS:
        p = (ip(r, a), ip(r, b))
        pr = r - sum((c * x for c, x in zip(np.array([[Q(2, 3), Q(1, 3)], [Q(1, 3), Q(2, 3)]], dtype=object) @ F(p), (a, b), strict=True)), F([0] * 4))
        if any(pr):
            out.setdefault(tuple(pr), []).append(r)
    return out


def axes():
    a, b, u, v, W, Y = local()
    t = triples(a, b)
    print("projected roots:", {str(ip(F(k), F(k))) for k in t}, "in", len(t), "groups of", {len(x) for x in t.values()})
    assert all(ip(x, y) == 0 for x in (W, Y) for y in (a, b))
    pos = [k for k in t if next(x for x in k if x) > 0]
    # A3 systems of D4
    a3 = set()
    for x, y, z in it.permutations(ROOTS, 3):
        if ip(x, y) == -1 == ip(y, z) and ip(x, z) == 0:
            s = {tuple(e * q) for q in (x, y, z, x + y, y + z, x + y + z) for e in (1, -1)}
            a3.add(frozenset(s))
    col = {tuple(e * q) for q in (a, b, a + b) for e in (1, -1)}
    with_c = [s for s in a3 if col <= s]
    print("A3 systems in D4:", len(a3), "| that contain colour:", len(with_c), "| each = colour + one axis:", sorted(sum(any(tuple(r) in s for r in t[k]) for k in pos) for s in with_c))
    for k in pos:
        print("   axis: phase of the operation", sorted({str(ip(r, W) % 1) for r in t[k]}), "| of its square", sorted({str(ip(r, W) * 2 % 1) for r in t[k]}), "| local Y on it, axis/2 = +-Y:", tuple(F(k) / 2) in (tuple(Y), tuple(-Y)))
    print("Y local norm", ip(Y, Y), "-> k_Y part", 2 * ip(Y, Y))
    # every operation of order dividing six on a D4 that leaves this SU(3) x U(1)^2 and nothing more
    pat, count = Counter(), Counter()
    k1, k2 = next((x, y) for x, y in it.product(t, repeat=2) if tuple(F(x) + F(y)) in t)
    for x, y in it.product(range(6), repeat=2):
        ph = (x, y, (x + y) % 6)
        if all(ph):
            abs_ = tuple(sorted(min(q, 6 - q) for q in ph))
            pat[abs_] += 1
            count["one axis survives in g^2" if 3 in ph else "g^2 keeps no axis"] += 1
    print("local phases (in sixths, sign apart) that keep exactly SU(3) x U(1)^2 in a D4:", dict(pat), dict(count))
    print("   three pairs of opposite triples add to zero:", tuple(-(F(k1) + F(k2))) in t, "-> the sum rule needs the three axes of D4; an A3 has one axis only")


def hyper():
    M = K.M56()
    _, _, u, v, _, _ = local()
    nm = lambda p: K.NAMES.get(M.ours(p))                                # noqa: E731
    P = [K.F([*y, *([0] * 18)]) for y in (u, v)]
    t = Counter()
    for a, p, m in M.P:
        if nm(p) in ("Q", "u", "d", "anti-d", "e", "L or Hd", "Hu", "neutral"):
            t[nm(p), a, str(F(p) @ P[0] / 36), str(F(p) @ P[1] / 36)] += m
    print("light fields by their two charges on the plane (with u, v), sector: copies")
    for k, m in sorted(t.items()):
        print("   ", *k, m)
    # which hypercharges give the same charges to Q, u, e; is the part on the plane fixed?
    import sympy as sp
    rows, rhs = [], []
    for r in M.R:
        rows.append(F(r) / 36 @ K.CI)
        rhs.append(Q(0))
    want = {"Q", "u", "e"}
    for _, p, _ in M.P:
        if nm(p) in want:
            rows.append(F(p) / 36 @ K.CI)
            rhs.append(M.ours(p)[2])
    R = lambda A: sp.Matrix([[sp.Rational(int(Q(x).numerator), int(Q(x).denominator)) for x in r] for r in A])  # noqa: E731
    seen = sorted({(tuple(r), h) for r, h in zip(rows, rhs, strict=True)})      # equal rows once
    rows, rhs = [list(r) for r, _ in seen], [h for _, h in seen]
    A = R(rows)
    Pm = R([K.CI @ (K.C @ x) for x in P])                                # y.P in terms of products y
    for name, extra in (("Q, u, e", ()), ("Q, u, e and all d, anti-d", ("d", "anti-d")), ("Q, u, e, d, anti-d and all doublets", ("d", "anti-d", "L or Hd", "Hu"))):
        B = A.col_join(R([F(p) / 36 @ K.CI for p in sorted({p for _, p, _ in M.P if nm(p) in extra})])) if extra else A
        ra = B.rank()
        print("hypercharges with the charges of", name, ": free directions", 22 - ra, "| of them seen on the plane:", B.col_join(Pm).rank() - ra)
    # least k_Y among them
    Cq = R(K.C)
    rh = sp.Matrix([sp.Rational(int(x.numerator), int(x.denominator)) for x in map(Q, rhs)])
    keep = list(A.T.rref()[1])
    A1, r1 = A.extract(keep, list(range(22))), rh.extract(keep, [0])
    y = Cq * A1.T * (A1 * Cq * A1.T).inv() * r1                          # products
    print("shortest hypercharge for Q, u, e alone: k_Y =", 2 * (y.T * R(K.CI) * y)[0], "| equal to the stored one:", list(y) == list(R([M.Y / 1])[0, :]))
    y4 = [Q(int(x.p), int(x.q)) for x in y[:4]]
    print("   its part in the colour block (products):", *y4)


def level():
    # invariant gluons under the colour cycle dressed by any diagonal phases: eigenvalues of the 3 x 3 matrix are the three cube roots of its determinant
    x = np.roll(np.eye(3), 1, 0)
    rng = [np.diag(np.exp(2j * np.pi * np.array(p) / 6)) @ x for p in it.product(range(6), repeat=3)]
    inv = Counter(9 - 1 - np.linalg.matrix_rank(np.kron(m, m.conj()) - np.eye(9), 1e-9) for m in rng)
    print("gluons left by the literal cycle of three colours, with any of 216 sets of phases:", dict(inv))
    cyc = np.kron(np.roll(np.eye(3), 1, 0), np.eye(8))
    print("gluons left by the cycle of three blocks:", 24 - np.linalg.matrix_rank(cyc - np.eye(24)), "| level = sum of the three = 3")
    # cost of colour at level k: C2 / (k + 3)
    c2 = lambda p, q: Q(p * p + q * q + p * q + 3 * p + 3 * q, 3)          # noqa: E731
    dim = lambda p, q: (p + 1) * (q + 1) * (p + q + 2) // 2               # noqa: E731
    for k in (1, 3):
        print("   level", k, ": colour faces and cost", {dim(p, q): str(c2(p, q) / (k + 3)) for p in range(k + 1) for q in range(p + 1) if p + q <= k})
    print("whole charges: W^2 = k_Y/2 + 2 k_3/3 + k_2/2 even.  (k_3, k_2): k_Y")
    for k3, k2 in ((1, 1), (3, 1), (3, 3)):
        print("   ", (k3, k2), [str(2 * (2 * n - Q(2 * k3, 3) - Q(k2, 2))) for n in range(1, 5) if 2 * n > Q(2 * k3, 3) + Q(k2, 2)])
    for lv in ((1, 1, Q(5, 3)), (3, 1, Q(5, 3)), (3, 1, Q(3)), (3, 3, Q(5))):
        k3, k2, ky = lv
        out = []
        for p in range(k3 + 1):
            for q in range(k3 + 1 - p):
                for j in range(k2 + 1):
                    for y6 in range(0, 25):
                        y = Q(y6, 6)
                        h = c2(p, q) / (k3 + 3) + Q(j * (j + 2), 4) / (k2 + 2) + y * y / ky
                        if h <= 1 and (y + Q(j, 2) - Q(2, 3) * (p - q)) % 1 == 0:
                            out.append((dim(p, q), j + 1, p - q, y))
        n = sorted({(a, b, str(y)) if a in (1, 8) else (("anti-" if c % 3 == 2 else "") + str(a), b, str(y)) for a, b, c, y in out if y >= 0}, key=str)
        print("levels (k3, k2, kY) =", k3, k2, ky, ": kinds with whole free charge that can be massless, Y >= 0 (faces of colour, of the weak force, Y):", len(n), *n)
    # one loop: at the string scale 1/alpha_i is proportional to k_i
    for name, b2, b3 in (("known particles", Q(-19, 6), -7), ("with superpartners", 1, -3)):
        a2, a3 = 29.6, 8.5                                               # measured 1/alpha at M_Z, rounded
        for r in (1, 3):
            s = (r * a2 - a3) / ((r * float(b2) - float(b3)) / (2 * np.pi))    # a_i(t) = a_i - b_i t / 2 pi ; a3 = r a2
            print("   ", name, "k3/k2 =", r, ": colour and weak meet at log10(E/GeV) =", round(np.log10(91.2) + s / np.log(10), 1) if s > 0 else "never above M_Z")
    # the cycle of three blocks as a symmetry of the parent: what it does to the other two
    code = {tuple([K.f4(a, K.f4(x, x)) ^ K.f4(b, x) ^ c for x in range(4)] + [a, b]) for a, b, c in it.product(range(4), repeat=3)}
    perm = (0, 2, 3, 1, 4, 5)                                            # blocks 1, 2, 3 in a cycle; 0, 4 and 5 stay
    order = {(1, 2, 3): 1, (2, 3, 1): 3, (3, 1, 2): 3}                   # relabellings of the three classes; the other three are swaps
    S3, words = list(it.permutations((1, 2, 3))), list(code)
    full = Counter()
    for m1, m2, m3 in it.product(S3, repeat=3):
        for s0 in S3:
            for s4, s5 in it.product(S3, repeat=2):
                m = [(0, *s0), (0, *m1), (0, *m2), (0, *m3), (0, *s4), (0, *s5)]
                if all(tuple(m[i][w[perm[i]]] for i in range(6)) in code for w in words[:12]) and all(tuple(m[i][w[perm[i]]] for i in range(6)) in code for w in words):
                    full[tuple(order.get(x, 2) for x in (s0, s4, s5))] += 1
    print("three blocks in a cycle: symmetries of the glue, by order of what they do to the classes of the three blocks that stay:", dict(full))
    tri = Q(2, 9) / 2                                                    # one plane turned by a third: (1/3)(2/3)/2
    print("   left vacuum: -1 + 4 planes (three blocks) =", -1 + 4 * tri, "| with one plane in each of two of the blocks that stay =", -1 + 6 * tri, "| order-three right turn asks a multiple of 1/3")


if __name__ == "__main__":
    for f in sys.argv[1:] or ["frame", "axes", "hyper", "level"]:
        print("==", f)
        globals()[f]()
