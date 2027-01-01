# ruff: noqa: E501, E731, E741, N803, N806
"""build-corner: strings of order twelve written at the corner t = 4 of their exact modulus: right lattice SO(8) x SU(3), one left plane turned by a third (report build-corner.md)

Needs build_exactmin.py and what it needs
spectrum NAME IDS ANGLE : states without mass at the corner (ANGLE = 0 or 60 degrees): those that stay and the new ones of boxes 0, 3, 6, 9, by representation of the force that holds colour; counts against the origin
way NAME IDS ANGLE      : can the scalars of the corner that are neutral for our forces break the force that holds colour with D = 0
"""
import collections
import contextlib
import io
import itertools
import sys

import build_exactmin as X
import build_stopfall as F
import numpy as np
from scipy.optimize import linprog

C = collections.Counter
SH4 = np.array([.5, .25, .25, 0])
DC = np.array([[0, 0, 0, 0], [1, 0, 0, 0], [.5, .5, .5, .5], [.5, .5, .5, -.5]])
W3 = np.array([1, 1 / 12, 7 / 12, -8 / 12])
CORNER = np.arcsinh(1.)
whole = lambda x: np.abs(x - np.round(x)) < 1e-5


def block(t, g, s, top):
    """vectors of class g + s with norm < top: short ones, then closed by roots"""
    from build_noswap import T
    x, R = T.B.short(t, g, s), T.B.E.comp(t)[0]
    key = {tuple(np.round(216 * v).astype(int)) for v in x}
    new = x
    while len(new):
        y = (new[:, None] + R[None]).reshape(-1, x.shape[1])
        y = y[(y * y).sum(1) < top]
        z = []
        for v in y:
            k = tuple(np.round(216 * v).astype(int))
            if k not in key:
                key.add(k)
                z.append(v)
        new = np.array(z)
        if z:
            x = np.vstack([x, new])
    return x


def rest(s, al, a):
    """box a: [(g, j, R)], R = left charge without the plane, R^2 <= 2; j = class of the part in the plane"""
    be = (al[0] - al[1]) / 3
    _, d, v = np.linalg.svd(al, full_matrices=False)
    pr = v[d > 1e-6].T @ v[d > 1e-6]
    off, out = [0, 12, 24, 33], []
    k = next(i for i in range(3) if np.abs(al[:, off[i]:off[i + 1]]).max() > 1e-6)
    for g in range(3):
        tab = [(np.zeros(0), 0.)]
        for i, t in enumerate(("E8", "E8", "E6")):
            o = slice(off[i], off[i + 1])
            x = block(t, g if i == 2 else 0, a * s.v[o], 2.7 if i == k else 2.01)
            j = x @ be[o]
            r = x - x @ pr[o, o]
            n = (r * r).sum(1)
            _, one = np.unique(np.round(np.c_[r, j % 1 % 1 if i == k else 0 * j], 4), axis=0, return_index=True)
            one = [q for q in one if n[q] < 2.001]
            # j of the plane kept as last entry of the block
            tab = [(np.r_[A, r[q], [j[q]] if i == k else []], m + n[q]) for A, m in tab for q in one if m + n[q] < 2.001]
        at = off[k + 1]
        for A, m in tab:
            c = A[at] * 3
            assert whole(c)
            out.append((g, int(round(c)) * 2 % 3, np.delete(A, at), m))
    return out


def rights(a, d):
    """right states without mass in box a (multiple of three) when the plane has no momentum: (kind, p4, r)"""
    aa = a if a <= 6 else a - 12
    D = np.array([z for z in itertools.product(range(-3, 4), repeat=4) if sum(z) % 2 == 0], float) + DC[d] + aa // 3 * SH4
    D = D[(D * D).sum(1) < 1.001]
    N = np.array(list(itertools.product(range(-2, 3), repeat=4)), float) - np.round(aa * W3)
    out = []
    for kind, M in (("b", N[N.sum(1) % 2 == 1]), ("f", N + .5)):
        if kind == "f":
            M = M[np.round(M.sum(1)).astype(int) % 2 == 0]
        r = M + aa * W3
        r = r[(r * r).sum(1) < 1.001]
        for p in D:
            for q in r:
                if abs(p @ p + q @ q - 1) < 1e-5:
                    out.append((kind, p, q))
    return out


def planes(eta, ang, top=9.):
    """{(j, g, d): [(u^2 - v^2, u != 0)]} of the vectors with no right momentum at the point"""
    c, h, ph = np.cosh(eta), np.sinh(eta), np.exp(1j * ang)
    z = lambda a: a[:, 0] + 1j * a[:, 1]
    out = collections.defaultdict(list)
    for j in range(3):
        u = z(X.cu(j))
        u = u[abs(u)**2 < top]
        for g in range(3):
            for d in range(4):
                v = z(X.cv(g, d))
                v = v[abs(v)**2 < top]
                a, b = np.nonzero(abs(c * v[None] + h * ph.conjugate() * u[:, None]) < 1e-5)
                for x, y in zip(a, b, strict=True):
                    out[j, g, d].append(round(abs(u[x])**2 - abs(v[y])**2, 5))
    return out


def light(s, al, eta, ang):
    """states without mass of boxes 0, 3, 6, 9 with momentum in the plane, after the three images are put together: (kind, box, R, r)"""
    be, out, S = (al[0] - al[1]) / 3, [], planes(eta, ang)
    for a in (0, 3, 6, 9):
        aa = a if a <= 6 else a - 12
        L = collections.defaultdict(list)
        for g, j, R, m in rest(s, al, aa):
            L[g, j, round(m, 3)].append(R)
        for d in range(2):                                               # the turn carries d = 1 to 2 and 3: one of the three; d = 0 goes to itself: a third
            M = rights(a, d)
            for (j, g, e), qs in S.items():
                if e != d:
                    continue
                for q, n in C(qs).items():
                    if q < 1e-4:
                        continue
                    for (gg, jj, m), Rs in L.items():
                        if (gg, jj) == (g, j) and abs(m + q - 2) < 2e-3:
                            assert d or n % 3 == 0
                            for R in Rs:
                                for kind, p, r in M:
                                    ph = 3 * s.v @ (R + j * be) - 3 * W3 @ r - p @ SH4 + 3 * aa * (W3 @ W3 - s.V2) / 2 + aa / 3 * (SH4 @ SH4) / 2
                                    if whole(ph):
                                        out += [(kind, a, R, r)] * (n if d else n // 3)
    return out


def sort(st):
    """scalars (h = 0), left-handed fermions, vectors (h > 0)"""
    return {"s": [x for x in st if x[0] == "b" and abs(x[3][0]) < .01], "f": [x for x in st if x[0] == "f" and x[3][0] < 0], "v": [x for x in st if x[0] == "b" and x[3][0] > .01]}


def names(s):
    """functions: representation under the force that holds colour; others; our charges"""
    a = s.sel[0]
    G = [(t, r, w) for t, r, w in s.raw]
    big = next(i for i, (_, r, _) in enumerate(G) if np.abs(a - a @ np.linalg.pinv(r) @ r).max() < 1e-6)
    O = X.ours(s)
    P = [np.linalg.pinv(r) @ r for _, r, _ in G]
    r = G[big][1]
    sm = r                                                                   # simple roots
    A = np.round(sm @ sm.T).astype(int)                                      # chain order
    end = next(i for i in range(len(sm)) if (A[i] == -1).sum() == 1)
    ch = [end]
    while len(ch) < len(sm):
        ch.append(next(i for i in range(len(sm)) if A[ch[-1], i] == -1 and i not in ch))
    sm = sm[ch]

    def rep(p):
        q = p @ P[big]
        n = round(q @ q, 3)
        k = int(round(sum((i + 1) * (p @ x) for i, x in enumerate(sm)))) % (len(sm) + 1)
        dim = {0.: "1", .833: {1: "6", 5: "6b"}.get(k), 1.333: {2: "15", 4: "15b"}.get(k), 1.5: "20", 2.: "35"}.get(n, f"norm {n} class {k}")
        rest = "+".join(f"{t}@{w}" for i, ((t, _, w), Pi) in enumerate(zip(G, P, strict=True)) if i != big and np.abs(p @ Pi).max() > 1e-6)
        mine = " ".join(x for x in ("colour", "weak", "Y", "lock") if np.abs(O[x] @ p).max() > 1e-6) or "neutral"
        return dim, rest, mine
    return rep, G, big


def gather(name, ids, ang):
    with contextlib.redirect_stdout(io.StringIO()):
        s, Q, _ = F.load(name)
    al = Q.p[[int(i) for i in ids.split(",")]]
    new = sort(light(s, al, CORNER, np.radians(float(ang))))
    old = sort(light(s, al, 0., 0.))
    return s, Q, al, new, old


def spectrum(name, ids, ang="0"):
    s, Q, al, new, old = gather(name, ids, ang)
    feel = lambda p: np.abs(p @ al.T).max(1) > 1e-6
    # test at the origin: states with momentum in the plane, counted here and in the spectrum
    lost = {}
    for k in "sfv":
        p, _, sec = s.out[k]
        m = (sec[:, 0] % 3 == 0) & feel(p) if len(p) else np.zeros(0, bool)
        lost[k] = C(sec[m][:, 0].tolist())
    print(name, ids, "test at the origin, boxes of the states with momentum in the plane: here", {k: dict(C(x[1] for x in v)) for k, v in old.items()}, "| spectrum", {k: dict(v) for k, v in lost.items()}, "plus roots", int(feel(s.roots).sum()))
    print("    new at the corner", ang, {k: dict(C(x[1] for x in v)) for k, v in new.items()})
    n0 = {k: len(s.out[k][0]) for k in "sfv"}
    ro = int(feel(s.roots).sum())
    b = lambda q: q["s"] + 2 * q["v"] - 2 * q["f"]
    gone = {k: sum(lost[k].values()) for k in "sfv"}
    print("    bosons - fermions: origin", b(n0) + 44 + 4, "corner", b(n0) + 44 + 4 - b(gone) - 4 + 2 - 4 * 0 + b({k: len(v) for k, v in new.items()}), "| roots lost", ro)
    rep, G, big = names(s)
    print("    forces", [f"{t}@{w}" for t, _, w in G], "colour in", G[big][0])
    for what, k in (("scalars", "s"), ("left-handed fermions", "f")):
        p, r, sec = s.out[k]
        stay = ~((sec[:, 0] % 3 == 0) & feel(p))
        tab = C()
        for x, l, b_ in zip(p[stay], r[stay], sec[stay], strict=True):
            if k == "f" or l[6:].sum() > 0:
                tab["stays", *rep(x), int(b_[0])] += 1
        odd = C()
        for x, l, b_ in zip(p[stay], r[stay], sec[stay], strict=True):
            if k == "s" and l[6:].sum() == 0:
                odd["odd", *rep(x), int(b_[0])] += 1
        for _, a, R, q in new[k]:
            if k == "f" or q[1:].sum() > .01:
                tab["new", *rep(R), a] += 1
            elif abs(q[1:].sum()) < .01:
                odd["odd new", *rep(R), a] += 1
        small = C()
        for (w, dim, rs, _, bx), n in (tab + odd).items():
            small[w, dim, rs, bx] += n
        print("   ", what, "(one hand)")
        for key, n in sorted(small.items(), key=str):
            print("       ", *key, "| states", n, flush=True)


def way(name, ids, ang="0"):
    """the new force; the triangle's mass by the rule at the corner; and sizes with every charge zero for the neutral scalars that feel the force of colour"""
    s, Q, al, new, old = gather(name, ids, ang)
    feel = lambda p: np.abs(p @ al.T).max(1) > 1e-6
    rep, G, big = names(s)
    # triangle: M^2 = q / 2 g^2 phi^2 for a state of left norm q in the plane
    st = sum((1 if k == "s" else 2 if k == "v" else -2) * (2 - x[2] @ x[2]) / 2 for k, v in new.items() for x in v)
    print(name, ids, ang, "| triangle at the corner by the rule", round(F.U * st / 2, 4))
    nr = np.unique(np.round([x[2] for x in new["v"]], 6), axis=0) if new["v"] else np.zeros((0, 33))
    print("    new roots", len(nr), "norm", sorted(set(np.round((nr * nr).sum(1), 3).tolist())), "level", [round(2 / float(n), 2) for n in sorted(set(np.round((nr * nr).sum(1), 3).tolist()))], "inside", {rep(x)[1:] for x in nr})
    p, r, sec = s.out["s"]
    on = ~((sec[:, 0] % 3 == 0) & feel(p)) & (r[:, 6:].sum(1) > 0)
    pr = np.linalg.pinv(al) @ al
    L = [(x - x @ pr, int(b), "stays", i) for i, (x, b) in enumerate(zip(p, sec[:, 0], strict=True)) if on[i]] + [(x[2], x[1], "new", -1) for x in new["s"] if x[3][1:].sum() > .01]
    L = [(x, b, w, i, rep(x)) for x, b, w, i in L]
    neu = [q for q in L if q[4][2] == "neutral"]
    P = np.array([q[0] for q in neu])
    six = np.array([q[4][0] != "1" for q in neu])
    print("    neutral scalars", len(neu), "of them in", dict(C((q[4][0], q[2]) for q in neu if q[4][0] != "1")))
    for what, use in (("those of the origin that stay", np.array([q[2] == "stays" for q in neu])), ("all", np.ones(len(neu), bool))):
        A, m = P[use], six[use]
        r_ = linprog(-m.astype(float), A_eq=np.r_[A.T, np.ones((1, len(A)))], b_eq=np.r_[np.zeros(33), 1.], bounds=[(0, None)] * len(A))
        if r_.status or -r_.fun < 1e-9:
            print("    with", what, "| weight on the force of colour", "none: trapped")
            continue
        # every field that can take part
        part = []
        for i in range(len(A)):
            if m[i]:
                c = np.zeros(len(A))
                c[i] = -1
                z = linprog(c, A_eq=np.r_[A.T, np.ones((1, len(A)))], b_eq=np.r_[np.zeros(33), 1.], bounds=[(0, None)] * len(A))
                if -z.fun > 1e-7:
                    part.append(i)
        w = A[part] @ np.linalg.pinv(G[big][1]) @ G[big][1]
        left = [x for x in inside(s, G[big][1]) if np.abs(w @ x).max() < 1e-6]
        print("    with", what, "| fields that feel it and can take part", len(part), "| rank broken", np.linalg.matrix_rank(w, tol=1e-6), "| roots of it left", len(left), "of which colour", sum(abs(round(float(x @ s.sel[0]))) + abs(round(float(x @ s.sel[1]))) > 0 for x in left))
        best = None
        rng = np.random.default_rng(0)
        for _ in range(300):
            c = rng.uniform(.2, 1, len(A))
            z = linprog(c, A_eq=np.r_[A.T, [m.astype(float)]], b_eq=np.r_[np.zeros(33), 1.], bounds=[(0, None)] * len(A))
            k = np.flatnonzero(z.x > 1e-7)
            w = A[k] @ np.linalg.pinv(G[big][1]) @ G[big][1]
            n = np.linalg.matrix_rank(w, tol=1e-6)
            if best is None or (-n, len(k)) < best[0]:
                best = (-n, len(k)), k, z.x[k]
        _, k, x = best
        B = A[k]
        T = s.roots[np.abs(s.roots @ al.T).max(1) < 1e-6]
        print("    of the whole force, roots left by the example", [(t, int(sum(np.abs(x @ np.linalg.pinv(r)).max() > 1e-6 and np.abs(x - x @ np.linalg.pinv(r) @ r).max() < 1e-6 for x in T[np.abs(T @ B.T).max(1) < 1e-6]))) for t, r, _ in G], "| products of two fields", np.round(B @ B.T, 2).tolist())
        ch = [q for q, u in zip(neu, use, strict=True) if u]
        print("    example, rank broken", -best[0][0], [(ch[i][4][0], ch[i][4][1], "box", ch[i][1], ch[i][2], round(float(y), 3)) for i, y in zip(k, x, strict=True)], flush=True)


def inside(s, sm):
    """roots of the force with simple roots sm"""
    return s.roots[np.abs(s.roots - s.roots @ np.linalg.pinv(sm) @ sm).max(1) < 1e-6]


def four(name, ids, ang="0"):
    """left roots of the lattice at the corner, whatever t does to them; partners of the modulus under the new SU(2); four new fields A = 1, B = eps: two pairs of opposite charge, D = F = 0"""
    s, Q, al, new, _ = gather(name, ids, ang)
    off, on = [0, 12, 24, 33], planes(CORNER, np.radians(float(ang)))
    Rs = C()
    for g, j, R, m in rest(s, al, 0):
        n = sum(1 for q in on[j, g, 0] if abs(q + m - 2) < 2e-3)
        b = tuple(i for i in range(3) if np.abs(R[off[i]:off[i + 1]]).max() > 1e-6)
        Rs[b, round(m, 3)] += n
    print(name, "left roots of the lattice by (blocks, R^2)", {k: v for k, v in Rs.items() if v})
    beta = np.unique(np.round([x[2] for x in new["v"]], 6), axis=0)
    ph = [x for x in new["s"] if x[1] == 0 and x[3][1:].sum() > .01]
    print("    new fields of box 0: (plane of the right label, R . beta / beta^2, R^2)", sorted(C((int(np.argmax(np.abs(x[3][1:]))) + 1, round(float(x[2] @ beta[0] / (beta[0] @ beta[0])), 2), round(float(x[2] @ x[2]), 2)) for x in ph).items()))
    rep, G, big = names(s)
    f = [(x[2], rep(x[2])) for x in new["s"] if x[1] == 6 and x[3][1:].sum() > .01]
    f = [(R, r[0]) for R, r in f if r[0] in ("15", "15b") and r[2] == "neutral"]
    b = lambda R: round(float(R @ beta[0] / (beta[0] @ beta[0])), 2)
    print("    neutral pieces: (kind, charge under the new SU(2))", [(k, b(R)) for R, k in f])
    for i, j in itertools.combinations([q for q in range(len(f)) if f[q][1] == "15"], 2):
        op = [next((q for q in range(len(f)) if np.abs(f[q][0] + f[e][0]).max() < 1e-4), None) for e in (i, j)]
        if None in op or b(f[i][0]) == b(f[j][0]):
            continue
        W = np.array([f[q][0] for q in (i, j, *op)])
        d = [round(float((x - y) @ (x - y)), 2) for x, y in itertools.combinations(W, 2)]
        T = s.roots[np.abs(s.roots @ al.T).max(1) < 1e-6]
        keep = T[np.abs(T @ W.T).max(1) < 1e-6]
        print("    four fields", [(f[q][1], b(f[q][0])) for q in (i, j, *op)], "sum of charges", round(float(np.abs(W.sum(0)).max()), 6), "| norms of the differences", d, "| rank broken", np.linalg.matrix_rank(W, tol=1e-6), "| roots left", [(t, w, int(sum(np.abs(x - x @ np.linalg.pinv(r) @ r).max() < 1e-6 for x in keep))) for t, r, w in G], flush=True)


def higgs(*names_):
    """triangles that feel the weak force (H and two partners): mean mass^2 at the origin, exact (second difference of the whole energy), by kind"""
    tau, wt = X.points()
    e = .06
    dB = X.sums(tau, e, .3) - X.sums(tau, 0., 0.)
    for name in names_:
        with contextlib.redirect_stdout(io.StringIO()):
            s, Q, _ = F.load(name)
        rep, G, big = names(s)
        weak, kinds = s.sel[3], {}
        for t in X.triangles(Q):
            P = Q.p[list(t)]
            if np.abs(P @ weak).max() > 1e-6:
                kinds.setdefault((tuple(sorted(" ".join(rep(x)[::2]) for x in P)), round(F.rule(Q, t, np.ones(3)), 4)), t)
        if not kinds:
            print(name, "no triangle feels the weak force", flush=True)
        for (k, rl), t in kinds.items():
            V, _ = X.energy(wt, X.coefs(s, Q, list(t), tau), dB)
            print(name, t, k, "| mean mass^2 exact", round(V / (4 * np.sinh(e)**2), 4), "rule", rl, "| tachyon on the way", "yes" if X.tachyons(X.rests(name, t)) else "no", flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
