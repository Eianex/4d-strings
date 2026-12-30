# ruff: noqa: E501, E731, E741
r"""CORE-55: do Wilson lines spoil 'colour and weak force both whole, hence D = 4'?  (report core-lineas.md, R11780 to R11799)

An abelian group S of phases on E8 x E8 (the operation V together with the lines A_i) keeps the roots p with p.s whole for all s in S.
second  : orders 2, 3, 4 once more WITHOUT Kac labels: all classes of E8/nE8, and all multisets of 16 phases for Spin(32)/Z2
groups  : how many independent elements of order 2 or of order 3 an E8 needs to leave SU(3), SU(2) or both as whole simple factors
string  : the D = 6 string R11080 written as E8 x E8 (or Spin(32)/Z2) on T^4/Z3: number and order of its lines, spectrum with a torus of any size
short   : E8 x E8 on T^4/Z3 with ONE line of order 3, and on T^4/Z2 with lines of order 2, both forces whole, full massless count
Checks: levels at every fixed point, H - V = 244, exact gauge anomaly.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_lineas.py [second|groups|string|short]      ('string' needs the stored data asym_planes.json)
"""
import itertools
import json
import os
import sys
from collections import Counter
from pathlib import Path

import numpy as np

TOL = 1e-7
DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parent.parent / "data")) / "asym_planes.json"


def e8():
    r = [s * np.eye(8)[i] + t * np.eye(8)[j] for i in range(8) for j in range(i) for s in (1, -1) for t in (1, -1)]
    r += [np.array(s) / 2 for s in itertools.product((1, -1), repeat=8) if np.prod(s) > 0]
    return np.array(r, float)


R = e8()
f = R @ (10. ** -np.arange(8) + np.arange(8) * 1e-3)
pos = R[f > 0]
B8 = np.array([r for r in pos if not any((np.abs(pos - (r - q)).max(1) < TOL).any() for q in pos if 0 < (r - q) @ (r - q) < 3)])
assert B8.shape == (8, 8) and abs(abs(np.linalg.det(B8)) - 1) < TOL


def parts(K):
    """simple factors (lists of roots)"""
    G, left, out = np.abs(K @ K.T) > .5, set(range(len(K))), []
    while left:
        c, st = set(), [next(iter(left))]
        while st:
            x = st.pop()
            if x not in c:
                c.add(x)
                st += [int(y) for y in np.flatnonzero(G[x]) if y not in c]
        left -= c
        out.append(K[sorted(c)])
    return sorted(out, key=lambda c: -len(c))


def name(c):
    r, n = np.linalg.matrix_rank(c, tol=1e-6), len(c)
    if n == r * (r + 1):
        return f"SU({r + 1})"
    return {72: "E6", 126: "E7", 240: "E8"}.get(n) if r > 5 and n in (72, 126, 240) and 2 * r * (r - 1) != n else f"SO({2 * r})"


def forces(K):
    return [name(c) for c in parts(K)] if len(K) else []


def small(K):
    """(has a whole SU(3), has a whole SU(2)): quick test on a set of roots"""
    n = (np.abs(K @ K.T) > .5).sum(1)
    a1 = bool((n == 2).any())
    a2 = False
    for i in np.flatnonzero(n == 6):                                          # an A2 component: 6 roots, each touching just those 6
        s = np.abs(K @ K[i]) > .5
        a2 |= bool((n[s] == 6).all() and np.linalg.matrix_rank(K[s], tol=1e-6) == 2)
    return a2, a1


def whole(x):
    return np.abs(x - np.round(x)) < 1e-6


def second():
    pair = np.round(R @ B8.T).astype(int)
    for n in (2, 3, 4):
        seen, have = {}, Counter()
        for m in itertools.product(range(n), repeat=8):
            z = pair @ np.array(m) % n
            k = (z == 0).tobytes()
            if k not in seen:
                seen[k] = small(R[z == 0])
            have[seen[k]] += 1
        print(f"E8, all {n**8} classes of E8/{n}E8: (SU(3) whole, SU(2) whole) ->", dict(have))
    for n in (2, 3, 4):
        have = Counter()
        for half in (0, 1):
            # phases x/n with x whole or all half-odd; up to signs and order; D16+ asks an even sum of x (vectors) or of x - 1/2 (spinors): a sign change of one x moves that sum by an odd or even number
            vals = [v / 2 for v in range(half, n + 1, 2)]                        # x and -x and x + n give the same roots
            for c in itertools.product(range(17), repeat=len(vals) - 1):
                if sum(c) > 16:
                    continue
                c = (*c, 16 - sum(c))
                odd = sum(k for k, v in zip(c, vals, strict=True) if (v % 2 == 1)) % 2
                free = half or (n % 2)                                          # some x can be replaced by x + n or -x and the parity flips without touching any phase on the roots
                if odd and not free:
                    continue
                f = []
                for k, v in zip(c, vals, strict=True):
                    f += ([] if k < 2 else ["A1", "A1"] if k == 2 else ["A3"] if k == 3 else [f"D{k}"]) if v in (0, n / 2) else [f"A{k - 1}"] if k > 1 else []
                have["A2" in f, "A1" in f] += 1
        print(f"Spin(32)/Z2, order {n}, all lists of 16 phases: (SU(3) whole, SU(2) whole) ->", dict(have))


def groups():
    pair = np.round(R @ B8.T).astype(int)
    el = np.array(list(itertools.product(range(3), repeat=8)))
    Z = pair @ el.T % 3 == 0
    first = {}
    for j in range(1, len(el)):
        first.setdefault(int(Z[:, j].sum()), j)                                   # the four classes of order 3 keep 72, 78, 84, 126 roots
    print("order 3, one element:", {n: forces(R[Z[:, j]]) for n, j in first.items()})
    c, ex = Counter(), {}
    for j in first.values():                                                       # ALL pairs up to conjugation: the first element runs over the classes
        for k in range(1, len(el)):
            K = R[Z[:, j] & Z[:, k]]
            t = small(K)
            c[t] += 1
            if t not in ex:
                ex[t] = " x ".join(forces(K))
    print("order 3, two elements, all pairs: (SU(3) whole, SU(2) whole) ->", {t: (n, ex[t]) for t, n in c.items()})
    # order 2: subspaces of E8/2E8 with p.p/2 odd on the roots.  Kept space U of dimension 8 - r; an SU(3) {a, b, a + b} is whole iff the part of U orthogonal to it has only odd vectors
    e2 = np.array(list(itertools.product(range(2), repeat=8)))
    lat = e2 @ B8
    q = np.round((lat * lat).sum(1) / 2).astype(int) % 2
    P = np.round(lat @ lat.T).astype(int) % 2
    n0 = [i for i in range(1, 256) if q[i]]
    a = n0[0]
    b = next(i for i in n0 if P[a, i])
    W = [i for i in range(1, 256) if not P[a, i] and not P[b, i]]                      # six dimensions
    odd = [i for i in W if q[i]]
    ix = {tuple(x): i for i, x in enumerate(e2)}
    three = [(i, j) for i in odd for j in odd if i < j and q[ix[tuple((e2[i] + e2[j]) % 2)]]]
    four = sum(q[ix[tuple((e2[i] + e2[k]) % 2)]] and q[ix[tuple((e2[j] + e2[k]) % 2)]] and q[ix[tuple((e2[i] + e2[j] + e2[k]) % 2)]] for i, j in three for k in odd if k not in (i, j, ix[tuple((e2[i] + e2[j]) % 2)]))
    print("order 2: odd planes orthogonal to an SU(3):", len(three), "of them with two orthogonal generators:", sum(P[i, j] == 0 for i, j in three), "| odd spaces of three dimensions:", four)
    print("   so SU(3) whole needs a kept space of 2, 3 or 4 dimensions = 6, 5 or 4 elements of order 2: SU(3), SU(3) x SU(2), SU(3) x SU(3)")


def cosets(gen, cap):
    """all vectors of E8 + gen (8 numbers) with norm <= cap + TOL"""
    out = []
    for half in (0, .5):
        o = gen + half
        X, no = np.zeros((1, 0)), np.zeros(1)
        for i in range(8):
            v = np.arange(np.ceil(-cap**.5 - o[i] - 1e-9), np.floor(cap**.5 - o[i] + 1e-9) + 1) + o[i]
            a, b = np.nonzero(no[:, None] + v[None]**2 < cap + TOL)
            X, no = np.c_[X[a], v[b]], no[a] + v[b]**2
        ok = np.round((X - gen).sum(1)).astype(int) % 2 == 0
        out.append(X[ok])
    return np.vstack(out)


def six(V, lines, n, text, both=("SU(3)", "SU(2)")):
    """E8 x E8 on T^4/Zn (n = 2, 3), torus of any size: full massless count.  V, lines: 16 numbers"""
    R16 = np.vstack([np.c_[R, 0 * R], np.c_[0 * R, R]])
    ok = np.all([whole(R16 @ a) for a in lines], 0) if len(lines) else np.ones(480, bool)
    ph = np.round(n * (R16 @ V)).astype(int) % n
    vec = R16[ok & (ph == 0)]
    P, w = [R16[ok & (ph == 1)]], [np.ones((ok & (ph == 1)).sum())]
    vac = 2 * (1 - {2: 1 / 4, 3: 2 / 9}[n])                                          # P.P + 2 x oscillators = this number
    osc = {2: {0: 1, 1: 4}, 3: {0: 1, 1: 2, 2: 5}}[n]                                 # oscillators of total 1/n, 2/n: 5 = 3 pairs + 2 single
    rep = 1 if n == 3 else .5                                                    # n = 2: a sector is its own opposite
    fixed = list(itertools.product(range(n), repeat=len(lines)))
    times = {2: 16, 3: 9}[n] / len(fixed)
    for x in fixed:
        W = V + sum((k * a for k, a in zip(x, lines, strict=True)), np.zeros(16))
        z = n * (W @ W - {2: 1 / 2, 3: 2 / 9}[n]) / 2
        assert whole(z), "levels"
        L, M = cosets(W[:8], vac), cosets(W[8:], vac)
        no = (L * L).sum(1)[:, None] + (M * M).sum(1)[None]
        for k, m in osc.items():
            a, b = np.nonzero(np.abs(no - vac + 2 * k / n) < 1e-6)
            P.append(np.c_[L[a], M[b]])
            w.append(np.full(len(a), times * m * rep))
    ch, w = np.vstack(P), np.concatenate(w)
    H, Vn = w.sum() + (4 if n == 2 else 2), len(vec) + 16
    worst = 0.
    for h in np.random.default_rng(0).normal(size=(20, 16)):
        S = lambda k, h=h: (w * (ch @ h)**k).sum() - ((vec @ h)**k).sum()
        worst = max(worst, abs(S(4) - h @ h * S(2) / 2 + 6 * (h @ h)**2) / (h @ h)**2)
    fac = [("a", c) if np.abs(c[:, :8]).max() > TOL else ("b", c) for c in parts(vec)]
    print(f"   {text}: levels right at all fixed points; matter {H:g} - forces {Vn} = {H - Vn:g}; anomaly remainder {worst:.0e}")
    print("     forces, first E8:", " x ".join(name(c) for k, c in fac if k == "a"), "| second E8:", " x ".join(name(c) for k, c in fac if k == "b"), f"| U(1)^{16 - sum(np.linalg.matrix_rank(c, tol=1e-6) for _, c in fac)}")
    assert abs(H - Vn - 244) < 1e-6 and worst < 1e-8
    assert all(any(name(c) == q for _, c in fac) for q in both)
    U = np.array([len(x) for x in P])
    sector = np.repeat(np.arange(len(P)), U)
    for ka, c in fac:
        for kb, d in fac:
            if name(c) == "SU(3)" and name(d) == "SU(2)":
                q3, q2 = np.linalg.svd(c)[2][:2], np.linalg.svd(d)[2][:1]
                s = (np.abs(((ch @ q3.T)**2).sum(1) - 2 / 3) < 1e-6) & (np.abs(((ch @ q2.T)**2).sum(1) - 1 / 2) < 1e-6)
                print(f"     colour in E8 {ka}, weak in E8 {kb}: fields (3,2) or (3bar,2): {w[s].sum() / 6:g}, of them unturned {w[s & (sector == 0)].sum() / 6:g}")
    return vec


def lll(B, form=None):
    """reduce a basis given by rows (exact enough for these small lattices)"""
    B = np.array(B, float)
    k, n = 1, len(B)

    def gs():
        Q, mu = B.copy(), np.eye(n)
        for i in range(n):
            for j in range(i):
                mu[i, j] = B[i] @ Q[j] / (Q[j] @ Q[j])
                Q[i] = Q[i] - mu[i, j] * Q[j]
        return Q, mu
    Q, mu = gs()
    while k < n:
        for j in range(k - 1, -1, -1):
            t = round(mu[k, j])
            if t:
                B[k] -= t * B[j]
                Q, mu = gs()
        if Q[k] @ Q[k] >= (.75 - mu[k, k - 1]**2) * (Q[k - 1] @ Q[k - 1]):
            k += 1
        else:
            B[[k, k - 1]] = B[[k - 1, k]]
            Q, mu = gs()
            k = max(k - 1, 1)
    return B


def span(rows, scale):
    """basis of the lattice generated by the rows (coordinates in Z/scale)"""
    A = [list(map(int, r)) for r in np.round(np.array(rows) * scale)]
    assert np.abs(np.array(rows) * scale - np.array(A)).max() < 1e-5
    out, col = [], 0
    while A and col < len(A[0]):
        while True:
            nz = sorted((r for r in A if r[col]), key=lambda r: abs(r[col]))
            if len(nz) < 2:
                break
            p = nz[0]
            A = [r if r is p or not r[col] else [x - (r[col] // p[col]) * y for x, y in zip(r, p, strict=True)] for r in A]
            A = [r for r in A if any(r)]
        if nz:
            out.append(nz[0])
            A = [r for r in A if r is not nz[0]]
        col += 1
    return lll(np.array(out, float) / scale)


def short_vectors(B, cap):
    """all vectors of the lattice (rows B) with norm <= cap"""
    G = B @ B.T
    C = np.linalg.cholesky(G).T
    q, n, out = np.diag(C)**2, len(B), []
    mu = C / np.diag(C)[:, None]
    x = np.zeros(n)

    def go(i, left):
        if i < 0:
            out.append(x.copy())
            return
        c = -(mu[i, i + 1:] @ x[i + 1:])
        m = (left / q[i])**.5
        for v in range(int(np.ceil(c - m - 1e-9)), int(np.floor(c + m + 1e-9)) + 1):
            x[i] = v
            go(i - 1, left - q[i] * (v - c)**2 + 1e-12)
        x[i] = 0
    go(n - 1, cap + 1e-6)
    return np.array(out) @ B


def string():
    from asym_planes_lattice import NIEMEIER, code, vectors
    m = json.loads(DATA.read_text())["model k_Y 8/3, vacuum of the rule"]
    types = NIEMEIER["A5^4D4"][0]
    x = [np.round(18 * np.array(v)) / 18 for v in m["x"]]
    V = np.concatenate(x) / 3
    o = np.cumsum([0, *[len(v) for v in x]])
    gens = []
    for w in code("A5^4D4"):                                                       # glue vectors, one shortest per component, plus all roots
        v = []
        for t, g in zip(types, w, strict=True):
            d = 6 if t[0] == "A" else 4
            y, no = vectors(t, g, np.zeros(d), 2.)
            v.append(y[np.argmin(no)])
        gens.append(np.concatenate(v))
    for i, t in enumerate(types):
        d = 6 if t[0] == "A" else 4
        y, no = vectors(t, 0, np.zeros(d), 2.)
        for r in y[no > 1.9]:
            z = np.zeros(o[-1])
            z[o[i]:o[i + 1]] = r
            gens.append(z)
    N = span(gens, 6)
    print("   Niemeier lattice: rank", len(N), "det", round(np.linalg.det(N @ N.T)))
    e = np.eye(o[-1])

    def a2(i, q):
        return [e[o[i] + q[0]] - e[o[i] + q[1]], e[o[i] + q[1]] - e[o[i] + q[2]]]
    cut = a2(4, (0, 1, 2)) + a2(2, (0, 1, 2))
    # the block x[1] = (1,-1,1,-1,0,0)/3: phases 1/3, 0, -1/3, two of each = the turn by 1/3 of the two triangles {0,4,1} and {2,5,3}
    turned = a2(1, (0, 4, 1)) + a2(1, (2, 5, 3))
    print("   phases of V on the block that becomes the torus:", np.round(V[o[1]:o[2]], 4))
    T = np.array(cut + turned)
    ker = N @ T.T                                                                     # whole numbers: the lattice orthogonal to the four A2
    from sympy import Matrix
    ns = Matrix(np.round(ker).astype(int).T.tolist()).nullspace()
    K = np.array([[float(v) for v in z] for z in ns])
    den = np.array([[int(v.q) for v in z] for z in ns]).max()
    # primitive: all whole combinations; take the saturation through the projection of the dual (N unimodular: the dual of I is the projection of N)
    q = np.linalg.svd(K @ N)[2][:16]
    dual = span(N @ q.T @ q, 6 * 6)
    I = lll(np.linalg.pinv(dual).T)
    det = round(np.linalg.det(I @ I.T))
    print(f"   I = part of the left lattice that the torus version does not touch: rank {len(I)}, det {det}", "even:", all(round(float(b @ b)) % 2 == 0 for b in I), "(denominators", den, ")")
    v = V @ q.T @ q
    print("   v = V on I:  3 v in I:", bool(whole(3 * v @ dual.T).all() and whole(np.linalg.solve(I @ I.T, I @ (3 * v))).all()), "| 9 v.v =", round(9 * float(v @ v), 6), "| V - v = turn of the torus, (V - v)^2 =", round(float((V - v) @ (V - v)), 6), "(two triangles: 2 x 2/9)")
    cl = {}
    for c in itertools.product(range(3), repeat=16):
        if sum(1 for y in c if y) > 2:
            continue
        z = np.array(c) @ dual
        k = tuple(np.round(3 * (z @ dual.T)).astype(int) % 3)
        cl.setdefault(k, z)
    print("   classes of I*/I reached:", len(cl))
    reps = [z for z in cl.values()]
    iso = [z for z in reps if np.abs(3 * (z @ dual.T) - np.round(3 * (z @ dual.T))).max() < 1e-6 and whole(z @ z / 2) and not whole(z @ dual.T).all()]
    done = set()
    need = {9: 1, 81: 2}[det]
    for S in itertools.combinations(iso, need):
        if need == 2 and not whole(S[0] @ S[1]):
            continue
        U = span([*I, *S], 36)
        if round(np.linalg.det(U @ U.T)) != 1:
            continue
        rt = short_vectors(U, 2.)
        rt = rt[(rt * rt).sum(1) > 1]
        nm = tuple(forces(rt))
        if nm in done:
            continue
        done.add(nm)
        # lines: the characters of U/I = classes of I*/U
        lines = []
        for z in reps:
            if not whole(z @ U.T).all() and np.linalg.matrix_rank(np.array([*[l @ U.T for l in lines], z @ U.T]) * 3 % 3, tol=1e-6) > len(lines) and len(lines) < need:
                g = {tuple(np.round(3 * (sum((a * l for a, l in zip(c, lines, strict=True)), np.zeros(len(z))) @ U.T)).astype(int) % 3) for c in itertools.product(range(3), repeat=len(lines))}
                if tuple(np.round(3 * (z @ U.T)).astype(int) % 3) not in g:
                    lines.append(z)
        print(f"   parent {' x '.join(nm)} ({len(rt)} roots), lines: {len(lines)}, 3 A in the parent lattice:", all(whole(3 * l @ U.T).all() for l in lines))
        elems = {tuple(np.round(3 * ((a * v + sum((k * l for k, l in zip(c, lines, strict=True)), 0 * v)) @ U.T)).astype(int) % 3) for a in range(3) for c in itertools.product(range(3), repeat=len(lines))}
        print("     group generated by the operation and the lines: order", len(elems), ", every element has order 1 or 3")
        if len(nm) == 2:
            blocks = parts(rt)
            frames = []
            for b in blocks:                                                        # coordinates of our E8 model
                s = simple8(b)
                frames.append(np.linalg.solve(s @ s.T, s).T @ simple8(R))
            F = np.hstack(frames)
            print("     levels 9 (v + k A)^2 modulo 6:", sorted({round(float(9 * ((w := v + sum((k * l for k, l in zip(c, lines, strict=True)), 0 * v)) @ w)), 4) % 6 for c in itertools.product(range(3), repeat=len(lines))}))
            v16, l16 = v @ F, [l @ F for l in lines]
            v16, l16 = fix(v16, l16)
            vec = six(v16, l16, 3, "same string, torus of any size")
            col = [e[0] - e[1], e[1] - e[2], e[3] - e[4]]
            print("     our colour and weak roots are roots of the parent:", [bool(whole(c @ dual.T).all() and np.abs(c @ q.T @ q - c).max() < 1e-9) for c in col], "in E8 number", [1 + int(np.abs((c @ F)[8:]).max() > .1) for c in col])
            for t, z in (("V", v16), *[(f"A{i + 1}", l) for i, l in enumerate(l16)]):
                print(f"     3 {t} =", (np.round(3 * z, 3) + 0.).tolist())
            only = [forces(np.vstack([np.c_[R, 0 * R], np.c_[0 * R, R]])[whole(np.vstack([np.c_[R, 0 * R], np.c_[0 * R, R]]) @ z)]) for z in (v16, *l16)]
            print("     forces left by each element alone:", only)
            R16 = np.vstack([np.c_[R, 0 * R], np.c_[0 * R, R]])
            keep = R16[np.all([whole(R16 @ l) for l in l16], 0)]
            for i, t in ((0, "first"), (8, "second")):
                print(f"     the two lines alone leave in the {t} E8:", " x ".join(forces(keep[np.abs(keep[:, i:i + 8]).max(1) > TOL])))
            print("     hypercharge of R11080 on I (survives at any torus size):", bool(np.abs(np.array(m["w"]) @ q.T @ q - np.array(m["w"])).max() < 1e-6))
            assert len(vec)


def fix(v, lines):
    """levels fix the lines modulo I*; nothing to do if v + k A already has them"""
    for sh in itertools.product(range(3), repeat=len(lines)):
        w = v + sum((k * l for k, l in zip(sh, lines, strict=True)), 0 * v)
        if whole((9 * w @ w - 2) / 6):
            return w, lines
    raise ValueError


def simple8(c):
    """simple roots of an E8 root set in the order of a fixed Dynkin diagram"""
    h = c @ np.random.default_rng(5).normal(size=c.shape[1])
    p = c[h > 0]
    hp = h[h > 0]
    G = p @ p.T
    s = p[~((G > .5) & (G < 1.5) & (hp[None] < hp[:, None])).any(1)]
    assert len(s) == 8
    A = (np.abs(s @ s.T + 1) < 1e-6)
    j = int(np.flatnonzero(A.sum(1) == 3)[0])
    arms = []
    for a in np.flatnonzero(A[j]):
        arm, old = [int(a)], j
        while True:
            nx = [int(y) for y in np.flatnonzero(A[arm[-1]]) if y != old]
            if not nx:
                break
            old = arm[-1]
            arm.append(nx[0])
        arms.append(arm)
    arms.sort(key=len)
    return s[[j, *arms[0], *arms[1], *arms[2]]]


def short():
    el = np.array(list(itertools.product(range(3), repeat=8))) @ B8
    pair = np.round(R @ el.T).astype(int) % 3
    reps = {}
    for j in range(len(el)):
        reps.setdefault(int((pair[:, j] == 0).sum()), j)
    reps = list(reps.values())
    # one line: in each E8 a pair (v, a).  Levels: 9(v + k a)^2 = 2 mod 6 for k = 0, 1, 2 in the sum of both E8
    tab = {}
    for i in reps:
        keep = pair[:, i] == 0
        sub = pair[keep] == 0
        sz = sub.sum(0)
        for j in range(len(el)):
            lv = tuple(round(float((el[i] + k * el[j]) @ (el[i] + k * el[j]))) % 6 for k in range(3))
            tab.setdefault((lv, i, int(sz[j]), int((pair[:, j] == 0).sum())), j)
    rows = []
    for (lv, i, *_), j in tab.items():
        rows.append((lv, i, j, small(R[(pair[:, i] == 0) & (pair[:, j] == 0)])))
    print("one line of order 3: types kept per E8", len(rows), "| SU(3) and SU(2) whole in the same E8:", any(all(s) for *_, s in rows))
    hits = [(a, b) for a in rows for b in rows if all((x + y) % 6 == 2 for x, y in zip(a[0], b[0], strict=True)) and (a[3][0] or b[3][0]) and (a[3][1] or b[3][1])]
    print("   pairs of types with the levels right and both forces whole:", len(hits), "| of them with both in the same E8:", sum(all(a[3]) or all(b[3]) for a, b in hits))
    if hits:
        a, b = sorted(hits, key=lambda h: (not all(h[0][3]),))[0]
        six(np.r_[el[a[1]], el[b[1]]] / 3, [np.r_[el[a[2]], el[b[2]]] / 3], 3, "T^4/Z3 with ONE line of order 3")
        print("     3 V =", np.r_[el[a[1]], el[b[1]]].tolist(), " 3 A =", np.r_[el[a[2]], el[b[2]]].tolist())
    # order 2: five elements of the first E8 = the orthogonal of <a, b, c> = SU(3) + SU(2) in E8/2E8; the lines are those that leave alone a root r of type (3,2), the operation gives it -1
    e2 = np.array(list(itertools.product(range(2), repeat=8)))
    lat = e2 @ B8
    P2 = np.round(lat @ lat.T).astype(int) % 2
    q = np.round((lat * lat).sum(1) / 2).astype(int) % 2
    a = B8[0]
    b = next(r for r in R if round(float(r @ a)) == -1)
    c = next(r for r in R if abs(r @ a) < TOL and abs(r @ b) < TOL)
    r = next(r for r in R if [round(float(r @ y)) for y in (a, b, c)] == [1, 0, 1])
    odd = lambda y: np.round(lat @ y).astype(int) % 2
    perp = [int(i) for i in np.flatnonzero((odd(a) == 0) & (odd(b) == 0) & (odd(c) == 0))]
    assert len(perp) == 32
    idx = {tuple(x): i for i, x in enumerate(e2)}
    s, sp = [next(i for i in perp if odd(r)[i])], {0}
    for i in perp:
        if not odd(r)[i] and i not in sp:
            sp |= {idx[tuple((e2[i] + e2[j]) % 2)] for j in sp}
            s.append(i)
    assert len(s) == 5

    def go(t):                                                                     # second E8: q2 = q1 + (1 for the operation, 0 for the lines), b2 = b1
        n = len(t)
        if n == 5:
            return t
        for j in range(256):
            if q[j] == (q[s[n]] + (n == 0)) % 2 and all(P2[j, k] == P2[s[n], l] for k, l in zip(t, s[:n], strict=True)):
                if u := go([*t, j]):
                    return u
        return None
    g = [np.r_[lat[i], lat[j]] / 2 for i, j in zip(s, go([]), strict=True)]
    six(g[0], g[1:], 2, "T^4/Z2 with FOUR lines of order 2")
    print("     2 V =", (2 * g[0]).tolist())
    for i, z in enumerate(g[1:]):
        print(f"     2 A{i + 1} =", (2 * z).tolist())


if __name__ == "__main__":
    six(np.r_[1, 1, np.zeros(14)] / 3, [], 3, "control, T^4/Z3, standard", ())
    six(np.r_[1, 1, np.zeros(14)] / 2, [], 2, "control, T^4/Z2, standard", ())
    for w in sys.argv[1:] or ("second", "groups", "string", "short"):
        print("==", w)
        globals()[w]()
