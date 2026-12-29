# ruff: noqa: E501, E741
r"""CORE-21: M50 with Wilson lines of order 3  (report core-m50.md, R11100 to R11119)

M50 = SO(16) x SO(16) string, thirds in the three planes, V = (X, X) in E8 x E8, order six (core_one.four).
A line A = lam / 3, lam in E8 x E8 modulo 3: consistent when lam^2/2 = 0 and lam.(6V) = 0 modulo 3 (every element V + nA then matches levels) and A.(3V) can be made whole.
Torus of any size: no inner momentum, no winding.  27 fixed points = 27 / 3^w for each of the 3^w local shifts V + nA.

  count    classes of one line: orbits on each E8 of the group that keeps X, constraint, forces
  floor    lowest left energy of every sector (k; n), k = 0..5
  one      colour x weak as simple factors, whole charges (W^2 = 4), net families, spectrum
  survivors  the classes of `one` with three net families: origin of each field, Higgs doublets, first-order mass terms (needs `one`)
  two      complete list of two lines with every twisted sector at zero or above, then the same questions
  check    independent count of N_b - N_f, element at each fixed point, M50 itself (needs `survivors` and `two`)
  store    small summary in data/core_m50.json
Intermediate files in /tmp/core-m50 (30 minutes in all).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_m50.py count | one | survivors | two | check | store
"""
import itertools
import json
import os
import sys
import time
from collections import Counter

import core_one as C
import numpy as np
import turn_theorem_spectrum as T
from origin22_half import components, factors

L8, TOL = T.L8, 1e-6
R8 = L8.R
B8 = L8.S                                                                      # rows: basis of E8
DUAL = np.linalg.inv(B8).T                                                     # coordinates of x: x @ DUAL.T
X, _Y = C.shifts()
V = np.array([X, X])
TW = np.array([1., 1 / 3, 1 / 3, -2 / 3])
R16 = np.r_[np.c_[R8, 0 * R8], np.c_[0 * R8, R8]]
whole = lambda z: np.abs(z - np.round(z)) < TOL  # noqa: E731


def coords(x):
    return np.round(x @ np.linalg.inv(B8)).astype(int)


def orbits():
    """orbits of E8 / 3 E8 under the reflections that keep X modulo E8; representatives as short vectors, sizes"""
    keep = R8[whole(R8 @ X)]
    G = B8 @ B8.T
    pw = 3**np.arange(8)
    allc = np.array(list(itertools.product(range(3), repeat=8)))[:, ::-1]
    idx = allc @ pw
    assert (idx == np.arange(3**8)).all()
    lab = np.arange(3**8)
    perms = []
    for r in C.simple_roots(np.c_[keep, 0 * keep])[:, :8]:
        c = coords(r)
        m = np.round(allc @ G @ c).astype(int)                                  # products with r
        perms.append(((allc - np.outer(m, c)) % 3) @ pw)
    while True:
        new = lab
        for p in perms:
            new = np.minimum(new, new[p])
        if (new == lab).all():
            break
        lab = new
    reps, sizes = np.unique(lab, return_counts=True)
    vec = {}
    n = (L8.X**2).sum(1)
    big = (L8.X[np.abs(n - 4) < TOL][:, None] + L8.X[np.abs(n - 4) < TOL][:200]).reshape(-1, 8)
    big = big[np.abs((big**2).sum(1) - 8) < TOL]
    pool = np.r_[L8.X[np.argsort(n, kind="stable")], big]
    cc = coords(pool) % 3 @ pw
    for i in np.sort(np.unique(cc, return_index=True)[1]):
        vec.setdefault(int(cc[i]), pool[i])
    best = {}
    for c, x in vec.items():
        l = int(lab[c])
        if l not in best or x @ x < best[l] @ best[l] - TOL:
            best[l] = x
    return [(best[int(r)], int(s)) for r, s in zip(reps, sizes, strict=True)]


def norm8(y):
    z = L8.reduce(y)
    return float(z @ z)


def lines():
    """all consistent pairs of orbits (a on the first E8, b on the second), up to exchange of the blocks and A -> -A"""
    orb = orbits()
    v3 = -6 * X
    q = np.array([round(a @ a / 2) % 3 for a, _ in orb])
    p = np.array([round(a @ v3) % 3 for a, _ in orb])
    out = []
    for i, j in itertools.combinations_with_replacement(range(len(orb)), 2):
        if (q[i] + q[j]) % 3 == 0 and (p[i] + p[j]) % 3 == 0 and (i or j):
            out.append((i, j))
    return orb, out


def floors(vs):
    """lowest left energy of k V + n A without winding energy, k = 1, 2, 3 and n = 0, 1, 2 (n given by vs = V + nA)"""
    return {(k, n): (norm8(k * v[0]) + norm8(k * v[1])) / 2 - 1 + (1 / 3 if k % 3 else 0) for n, v in enumerate(vs) for k in (1, 2)}


def floor3(As):
    """k = 0 and 3 with winding: lowest P^2/2 - 1 over 3V + nA and nA"""
    out = {}
    for n in itertools.product(range(3), repeat=len(As)):
        if any(n):
            a = sum(k * x for k, x in zip(n, As, strict=True))
            for k in (0, 3):
                out[(k, *n)] = sum(norm8(k * X + a[i]) for i in (0, 1)) / 2 - 1
    return out


def tachyon_norm(As):
    """smallest P^2 (when below 2) that a right state of energy -1/2 + p_R^2/2 can meet in the sign sector with winding, lines n.A: P = 3V + A + lam with the sign of the projection.
    A tachyon appears for some size of the torus exactly when it is below 2 (section 3 of the report).  None: no tachyon at any size."""
    best = {}
    for n in itertools.product(range(3), repeat=len(As)):
        if not any(n):
            continue
        a = 4 * sum(k * x for k, x in zip(n, As, strict=True))                 # same line modulo the lattice, A.3V in thirds of 2
        W = 3 * V
        z = float((W * a).sum())
        assert abs(1.5 * z - round(1.5 * z)) < TOL
        U = W + a
        P = [L8.near(U[i], 2.) for i in (0, 1)]
        nn = [(p * p).sum(1) for p in P]
        par = [(p - U[i]) @ W[i] for i, p in enumerate(P)]
        c = .5 - (W * W).sum() / 2 - z / 2
        tot, sg = nn[0][:, None] + nn[1], par[0][:, None] + par[1] - c
        ok = (tot < 2 - TOL) & whole(sg)
        best[n] = round(float(tot[ok].min()), 4) if ok.any() else None
    return best


os.makedirs("/tmp/core-m50", exist_ok=True)
RIGHT = {k: C.right_states(k, TW) for k in range(6)}


def twisted(v, k, mult):
    """massless states of sector k at a fixed point with local shift v (all fixed points with it: mult)"""
    v = np.asarray(v)
    V2 = (v * v).sum() - TW @ TW
    assert abs(3 * V2 - round(3 * V2)) < TOL, "level matching"
    th = (k / 3) % 1
    d = 1 / 3
    out, cache = [], {}
    for bos, r in RIGHT[k]:
        er = r @ r / 2 - .5 + d
        assert er > -TOL
        if er > TOL:
            continue
        for e, ph, num in ((0, 0, 1), (th, 1 / 3, 3), (1 - th, -1 / 3, 3), (2 * th, 2 / 3, 6), (2 - 2 * th, -2 / 3, 6), (1, 0, 9)):
            norm = round(2 * (1 - d - e), 6)
            if norm < -TOL:
                continue
            if norm not in cache:
                cache[norm] = C.left_vectors(v, k, norm)
            P = cache[norm]
            if not len(P):
                continue
            keep = whole(P @ v.ravel() - r @ TW - k * V2 / 2 + ph)
            if k in (1, 5):
                assert keep.all()
            out += [(k, bos, r, p, num * mult, e > 0) for p in P[keep]]
    return out


def untwisted(As):
    """sectors 0 and 3 without winding: M50's own rules plus A.P whole (up to the half that makes the order three)"""
    out = []
    v = V.ravel()
    V2 = v @ v - TW @ TW
    P3 = C.left_vectors(V, 3, 2.)
    for k, P in ((0, R16), (3, P3)):
        ok = np.ones(len(P), bool)
        for a in As:
            ok &= whole(2 * (P @ np.ravel(a)))
        P = P[ok]
        for bos, r in RIGHT[k]:
            if abs(r @ r / 2 - .5) > TOL or not len(P):
                continue
            keep = whole(P @ v - r @ TW - k * V2 / 2)
            out += [(k, bos, r, p, 1, False) for p in P[keep]]
    return out


def shifts_of(As):
    return [V + sum(k * a for k, a in zip(n, As, strict=True)) for n in itertools.product(range(3), repeat=len(As))]


def spectrum(As):
    st = untwisted(As)
    vs = shifts_of(As)
    for v in vs:
        for k in (1, 2, 4, 5):
            st += twisted(v, k, 27 // len(vs))
    return st


def split(st):
    """gauge roots, Weyl fermions (left-handed copy only) and complex scalars (each once with its partner)"""
    vec = np.array([p for k, b, r, p, m, o in st if b and abs(r[0] - 1) < TOL])
    fer = [(k, r, p, m) for k, b, r, p, m, o in st if not b and r[0] > 0]
    sca = [(k, r, p, m) for k, b, r, p, m, o in st if b and abs(r[0]) < TOL]
    return vec, fer, sca


def anomaly(fer):
    n = np.array([m for *_, m in fer], float)
    P = np.array([p for _, _, p, _ in fer])
    T_ = n @ P
    tt = np.random.default_rng(1).normal(size=(8, 16))
    c, l = np.array([n @ (P @ t)**3 for t in tt]), np.array([(T_ @ t) * (t @ t) for t in tt])
    k = c @ l / (l @ l) if l @ l > 1e-9 else 0.
    return float(np.abs(c - k * l).max()), float(k), float(np.abs(T_).max())


def names(R):
    return "+".join(sorted(f for f, _ in factors(np.c_[R, np.zeros((len(R), 8))]))) if len(R) else ""


SM = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e"}
CJ = lambda a: (a[1], a[0], a[2], -a[3])  # noqa: E731


def table(states, c1, c2, t, y):
    """net copies by (colour, weak, 6Y) of highest weights"""
    P = np.array([p for _, _, p, _ in states])
    m = np.array([m for *_, m in states])
    lab = np.round(np.c_[P @ c1, P @ c2, P @ t]).astype(int)
    hi = (lab >= 0).all(1)
    z = np.round(6 * (P[hi] @ y), 3)
    out = Counter()
    for a, b, k in zip(lab[hi], z, m[hi], strict=True):
        out[(*map(int, a), round(float(b), 3) + 0.)] += int(k)
    return out


def families(fer, c1, c2, t, y):
    tab = table(fer, c1, c2, t, y)
    net = {a: tab[a] - tab.get(CJ(a), 0) for a in tab if tab[a] - tab.get(CJ(a), 0) > 0}
    for sign in (1, -1):
        want = {a if sign == 1 else CJ(a) for a in SM}
        want = {(*a[:3], float(a[3])) for a in want}
        if set(net) == want and len(set(net.values())) == 1:
            return next(iter(net.values())), sign, tab
    return 0, 0, tab


W4 = None


def w_pool():
    """W of norm 4 in E8 x E8 with whole product with V"""
    global W4
    if W4 is None:
        n = (L8.X**2).sum(1)
        a, b = L8.X[np.abs(n - 4) < TOL], R8
        i, j = np.meshgrid(range(240), range(240), indexing="ij")
        W4 = np.r_[np.c_[a, 0 * a], np.c_[0 * a, a], np.c_[b[i.ravel()], b[j.ravel()]]]
        W4 = W4[whole(W4 @ V.ravel())]
    return W4


def standard(As, vec, fer, five=False):
    """places for colour (a factor SU(3)) and weak force (a factor SU(2)), all W of norm 4 (or roots, k_Y = 5/3, charges not whole in general)"""
    S = [np.array(c) for c in components(np.c_[vec, np.zeros((len(vec), 8))])]
    S = [s[:, :16] for s in S]
    three = [C.chain(s, [0, 1]) and s for s in S if len(s) == 2]
    two = [s for s in S if len(s) == 1]
    U = R16 if five else w_pool()
    if not five:
        for a in As:
            U = U[whole(U @ np.ravel(a))]
    out = []
    for i, s in enumerate(three):
        c1, c2 = s
        lam = (2 * c1 + c2) / 3
        for j, w in enumerate(two):
            t = w[0]
            ok = whole(U @ c1 - 1) & (np.abs(U @ c1 - 1) < TOL) & (np.abs(U @ c2) < TOL) & (np.abs(U @ t - 1) < TOL)
            for u in U[ok]:
                y = u - lam - t / 2
                n, sign, tab = families(fer, c1, c2, t, y)
                if n:
                    out.append((i, j, n, sign, u, (c1, c2, t, y), tab))
    return out


def count():
    orb, pairs = lines()
    print("orbits on one E8:", len(orb), "sizes", sorted(s for _, s in orb), "norms", sorted(Counter(round(a @ a) for a, _ in orb).items()))
    tot = sum(orb[i][1] * orb[j][1] * (1 if i == j else 2) for i, j in pairs)
    print("consistent classes of one line (pairs of orbits up to exchange):", len(pairs), "; vectors modulo 3:", tot, "of", 3**16 - 1)
    forces, keep3, res = Counter(), 0, []
    for i, j in pairs:
        A = np.array([orb[i][0], orb[j][0]]) / 3
        root = R16[whole(R16 @ V.ravel()) & whole(R16 @ A.ravel())]
        f = names(root)
        fl = floors(shifts_of([A]))
        assert all(abs(6 * x - round(6 * x)) < 1e-4 for x in fl.values())
        good = min(fl.values()) > -TOL
        f3 = floor3([A])
        res.append(dict(i=i, j=j, forces=f, floor=round(min(fl.values()), 4), floor3=round(min(v for k, v in f3.items() if k[0] == 3), 4), floor0=round(min(v for k, v in f3.items() if k[0] == 0), 4)))
        forces[f, good] += 1
        keep3 += good
    print("distinct forces:", len({f for f, _ in forces}), "; classes whose twisted sectors all start at zero or above:", keep3)
    print("lowest left energy, twisted sectors:", sorted(Counter(r["floor"] for r in res).items()))
    print("lowest left energy, sign sector with winding:", sorted(Counter(r["floor3"] for r in res).items()))
    print("lowest left energy, pure winding:", sorted(Counter(r["floor0"] for r in res).items()))
    return orb, res


def split_ok(f):
    x = f.split("+")
    return "A2" in x and "A1" in x


def one():
    t0 = time.time()
    orb, res = count()
    cand = [r for r in res if split_ok(r["forces"])]
    print("classes with a factor SU(3) and a factor SU(2):", len(cand), "; of them with twisted sectors >= 0:", sum(r["floor"] > -TOL for r in cand), flush=True)
    out = []
    for n, r in enumerate(cand):
        A = np.array([orb[r["i"]][0], orb[r["j"]][0]]) / 3
        vec, fer, sca = split(spectrum([A]))
        an = anomaly(fer)
        assert an[0] < 1e-6, an
        r["bosons"], r["fermions"] = 2 * (len(vec) + 16) + 4 + sum(m for *_, m in sca) + 18, 2 * sum(m for *_, m in fer)
        for five in (False, True):
            hits = standard([A], vec, fer, five)
            r["five" if five else "whole"] = {f"{k[0]}{k[1]}:{k[2]}": c for k, c in Counter((h[0], h[1], h[2]) for h in hits).items()}
        out.append(r)
        if n % 100 == 0:
            print(n, round(time.time() - t0), flush=True)
    json.dump(out, open("/tmp/core-m50/one.json", "w"))
    for key in ("whole", "five"):
        fam = Counter()
        for r in out:
            for h in r[key]:
                fam[int(h.split(":")[1]), r["floor"] > -TOL] += 1
        print(key, "net families (n, floor kept): places", sorted(fam.items()))


def key(p):
    return tuple(np.round(6 * p).astype(int))


def pick(states, c1, c2, t, y, cls, sign, hw=True):
    """states whose colour, weak and 6Y labels are those of cls (conjugate if sign = -1); hw: highest weights only, else all weights with this 6Y and representation"""
    a = cls if sign == 1 else CJ(cls)
    tr = {(0, 0): {(0, 0)}, (1, 0): {(1, 0), (-1, 1), (0, -1)}, (0, 1): {(0, 1), (1, -1), (-1, 0)}}[a[:2]]
    P = np.array([f[2] for f in states])
    ok = np.abs(6 * (P @ y) - a[3]) < 1e-3
    q = np.round(np.c_[P @ c1, P @ c2, P @ t]).astype(int)
    ok &= (q == np.array(a[:3])).all(1) if hw else np.array([(u, v) in tr and abs(w) == a[2] for u, v, w in q])
    return [states[i] for i in np.nonzero(ok)[0]]


def couplings(fer, sca, frame, sign, left, right, w=0):
    """first-order fermion fermion scalar terms allowed by charge, momentum of the right fermions and sector, without left oscillators: sectors -> (number of pairs of charges, copies)"""
    c1, c2, t, y = frame
    S = {}
    for k, r, p, m in sca:
        S.setdefault((k, key(p), key(r[1:])), 0)
        S[k, key(p), key(r[1:])] += m
    out = Counter()
    g = pick(fer, *frame, right, sign, False)
    for k, r, p, _ in pick(fer, *frame, left, sign):
        for kk, rr, pp, _ in g:
            h = -k - kk
            z = h % 6, key(-p - pp), key(-r[1:] - rr[1:])
            if z in S:
                out[k, kk, h % 6] += 1
    return {str(a): n for a, n in sorted(out.items())}


def detail(As, first=True, show=print):
    st = [s for s in spectrum(As)]
    vec, fer, sca = split(st)
    sca0 = [(k, r, p, m) for k, b, r, p, m, o in st if b and abs(r[0]) < TOL and not o]
    hits = standard(As, vec, fer)
    seen, res = set(), []
    for i, j, n, sign, _u, fr, tab in hits:
        by = {}
        for a, nm in SM.items():
            c = Counter()
            for (k, _r, _p, m) in pick(fer, *fr, a, sign):
                c[k] += m
            d = Counter()
            for (k, _r, _p, m) in pick(fer, *fr, a, -sign):
                d[k] += m
            by[nm] = {k: (c[k], d[k]) for k in sorted(set(c) | set(d))}
        stab = table(sca, *fr)
        H = {k: 0 for k in range(6)}
        for a in ((0, 0, 1, 3), (0, 0, 1, -3)):
            for (k, _r, _p, m) in pick(sca, *fr, a, 1):
                H[k] += m
        up, dn, el = (couplings(fer, sca0, fr, sign, *z) for z in (((0, 1, 1, 1), (1, 0, 0, -4)), ((0, 1, 1, 1), (1, 0, 0, 2)), ((0, 0, 1, -3), (0, 0, 0, 6))))
        extra = sum(k * (a[0] + 1) * (a[1] + 1) * (a[0] + a[1] + 2) // 2 * (a[2] + 1) for a, k in tab.items() if a[:3] != (0, 0, 0) or a[3])
        colsc = sum(k for a, k in stab.items() if a[0] or a[1])
        sig = (i, j, n, str(by), str(sorted(H.items())), str(up), str(dn), str(el), extra)
        if sig in seen:
            continue
        seen.add(sig)
        res.append(dict(colour=i, weak=j, n=n, fields=by, higgs={k: v // 2 for k, v in H.items() if v}, up=up, down=dn, electron=el, extra=extra - 15 * n, coloured_scalars=colsc // 2, frame=[np.round(6 * x, 3).tolist() for x in fr], table={str(a): k for a, k in sorted(tab.items())}, scalars={str(a): k for a, k in sorted(stab.items())}))
    return vec, fer, sca, res


def orbits_keeping(a):
    """labels of the classes modulo 3 of one E8 under the reflections that keep X and a/3"""
    keep = R8[whole(R8 @ X) & whole(R8 @ a / 3)]
    allc = np.array(list(itertools.product(range(3), repeat=8)))[:, ::-1]
    pw, G, lab, perms = 3**np.arange(8), B8 @ B8.T, np.arange(3**8), []
    for r in C.simple_roots(np.c_[keep, 0 * keep])[:, :8] if len(keep) else []:
        c = coords(r)
        perms.append(((allc - np.outer(np.round(allc @ G @ c).astype(int), c)) % 3) @ pw)
    while perms:
        new = lab
        for p in perms:
            new = np.minimum(new, new[p])
        if (new == lab).all():
            break
        lab = new
    return lab


def second_lines():
    """complete list of two lines (A, B) with every twisted sector k(V + nA + mB) at zero or above on the left: A from the list of one line; B up to the reflections that keep V and A, B -> -B and B -> B + nA"""
    def red(y):
        y = y.copy()
        while True:
            m = y @ R8.T
            i = m.argmax(1)
            k = m[np.arange(len(y)), i] > 1 + 1e-9
            if not k.any():
                return y
            y[k] -= R8[i[k]]
    allc = np.array(list(itertools.product(range(3), repeat=8)))[:, ::-1]
    pw, vec = 3**np.arange(8), allc @ B8
    tab = {k: np.round(36 * (red(k * X + vec / 3)**2).sum(1)).astype(int) for k in (1, 2)}
    q, p = np.round((vec**2).sum(1) / 2).astype(int) % 3, np.round(vec @ (-6 * X)).astype(int) % 3
    G = np.round(B8 @ B8.T).astype(int)
    orb, prs = lines()
    out, raw, total = [], 0, 0
    for i, j in prs:
        a, b = orb[i][0], orb[j][0]
        if min(floors(shifts_of([np.array([a, b]) / 3])).values()) < -TOL:
            continue
        ca, cb = coords(a) % 3, coords(b) % 3
        r, c = np.nonzero(((q[:, None] + q) % 3 == 0) & ((p[:, None] + p) % 3 == 0) & (((allc @ G @ ca)[:, None] + allc @ G @ cb) % 3 == 0))
        for m, n, k in itertools.product((1, 2), range(3), (1, 2)):
            g = tab[k][((k * m * allc + k * n * ca) % 3) @ pw][r] + tab[k][((k * m * allc + k * n * cb) % 3) @ pw][c] >= 48
            r, c = r[g], c[g]
        raw += len(r)
        la, lb, best = orbits_keeping(a), orbits_keeping(b), None
        for s, n in itertools.product((1, 2), range(3)):
            x = la[((s * allc[r] + n * ca) % 3) @ pw] * 3**8 + lb[((s * allc[c] + n * cb) % 3) @ pw]
            best = x if best is None else np.minimum(best, x)
        for z in np.unique(best):
            u, v = divmod(int(z), 3**8)
            if u or v:
                total += 1
                out.append([np.array([a, b]) / 3, np.array([vec[u], vec[v]]) / 3])
    return out, raw, total


def two():
    L, raw, total = second_lines()
    print("two lines with every twisted sector >= 0: vectors", raw, "; classes", total)
    forces, out, t0 = Counter(), [], time.time()
    for As in L:
        ok = whole(R16 @ V.ravel())
        for a in As:
            ok &= whole(R16 @ a.ravel())
        f = names(R16[ok])
        if not split_ok(f):
            continue
        forces[f] += 1
        vec, fer, sca, res = detail(As)
        an = anomaly(fer)
        assert an[0] < 1e-6
        tn = [x for x in tachyon_norm(As).values() if x]
        nb, nf = 2 * (len(vec) + 16) + 4 + sum(m for *_, m in sca) + 18, 2 * sum(m for *_, m in fer)
        out.append(dict(A=[np.round(3 * a, 3).tolist() for a in As], forces=f, floor=0., bosons=nb, fermions=nf, weyl=nf // 2, tachyon_norm=min(tn, default=None), readings=res))
        if len(out) % 40 == 0:
            print(len(out), round(time.time() - t0), flush=True)
            json.dump(out, open("/tmp/core-m50/two_out.json", "w"))
    json.dump(out, open("/tmp/core-m50/two_out.json", "w"))
    print("with a factor SU(3) and a factor SU(2):", len(out), dict(forces))
    print("net families (classes that have a reading):", sorted(Counter(n for r in out for n in {z["n"] for z in r["readings"]}).items()))


def check():
    """independent count for the strings kept: N_b - N_f = (light states of SO(16) x SO(16) that the lines leave)/3 - 160; and the element at each fixed point"""
    sg = whole(R16 @ (3 * V).ravel())
    P3 = C.left_vectors(V, 3, 2.)
    kinds, seen = Counter(), set()
    for f in ("one", "two"):
        L = json.load(open(f"/tmp/core-m50/{'survivors' if f == 'one' else 'two_out'}.json"))
        n = bad = 0
        for r in L:
            if r["floor"] < -TOL:
                continue
            As = [np.array(a) / 3 for a in ([r["A"]] if f == "one" else r["A"])]
            ok, o3 = np.ones(480, bool), np.ones(len(P3), bool)
            for a in As:
                ok &= whole(R16 @ a.ravel())
                o3 &= whole(2 * (P3 @ a.ravel()))
            N = 8 * (24 + (ok & sg).sum()) - 8 * (ok & ~sg).sum() - 8 * o3.sum()
            n += 1
            bad += abs(N / 3 - 160 - (r["bosons"] - r["fermions"])) > TOL
            for v in shifts_of(As):
                kinds[tuple(names(R16[whole(R16 @ (k * v).ravel())]) for k in (1, 2, 3))] += 1
        print(f, "strings", n, "failures", bad)
    for k, m in kinds.most_common():
        print("  forces left by the element of a fixed point, its square, its cube:", k, m)
    vec, fer, sca = split(spectrum([]))
    c = Counter()
    for r in json.load(open("/tmp/core-m50/survivors.json")):
        for z in r["readings"]:
            fr = tuple(np.array(x) / 6 for x in z["frame"])
            k = tuple(tuple(np.round(x, 3)) for x in fr)
            if k in seen:
                continue
            seen.add(k)
            n, sign, _ = families(fer, *fr)
            g = [couplings(fer, sca, fr, sign or 1, *x) for x in (((0, 1, 1, 1), (1, 0, 0, -4)), ((0, 1, 1, 1), (1, 0, 0, 2)))]
            c[n, str(g[0]), str(g[1])] += 1
            if len(seen) >= 150:
                break
        if len(seen) >= 150:
            break
    print("M50 itself read with the first 150 of those colours, weak forces and hypercharges: (families, up terms, down terms): readings", dict(c))


def survivors():
    orb, _ = lines()
    data = [r for r in json.load(open("/tmp/core-m50/one.json"))]
    keep = [r for r in data if any(h.split(":")[1] == "3" for h in r["whole"])]
    print("classes with three net families and whole charges:", len(keep), "; with twisted sectors >= 0:", sum(r["floor"] > -TOL for r in keep))
    out = []
    for r in keep:
        A = np.array([orb[r["i"]][0], orb[r["j"]][0]]) / 3
        vec, fer, sca, res = detail([A])
        res = [z for z in res if z["n"] == 3]
        out.append(dict(A=np.round(3 * A, 3).tolist(), forces=r["forces"], floor=r["floor"], floor3=r["floor3"], tachyon_norm=min((x for x in tachyon_norm([A]).values() if x), default=None), bosons=r["bosons"], fermions=r["fermions"], weyl=sum(m for *_, m in fer), readings=res))
        print(r["i"], r["j"], r["forces"], "floor", r["floor"], "Nb-Nf", r["bosons"] - r["fermions"], "readings", len(res), "with H", sum(bool(z["higgs"]) for z in res), "with up mass", sum(bool(z["up"]) for z in res), flush=True)
    json.dump(out, open("/tmp/core-m50/survivors.json", "w"))


def store():
    out = {}
    for f, g in (("one line", "survivors"), ("two lines", "two_out")):
        rows = []
        for r in json.load(open(f"/tmp/core-m50/{g}.json")):
            z3 = [z for z in r["readings"] if z["n"] == 3]
            if not z3:
                continue
            z = min(z3, key=lambda z: (not (z["up"] and z["down"] and z["electron"]), z["extra"]))
            rows.append({**{k: r[k] for k in ("A", "forces", "floor", "tachyon_norm", "bosons", "fermions")}, "readings with three families": len(z3), "best": {k: z[k] for k in ("fields", "higgs", "up", "down", "electron", "extra", "coloured_scalars", "frame")}})
        out[f] = rows
    out["conventions"] = "A = 3 x line in E8 x E8; frame = 6 x (colour roots, weak root, Y); fields: sector -> [copies, conjugates] of highest weights; extra = charged Weyl fermions besides 45; k_Y = 17/3 always"
    json.dump(out, open("agents/opus-5.5-high/data/core_m50.json", "w"), separators=(",", ":"))


if __name__ == "__main__":
    {"count": count, "one": one, "survivors": survivors, "two": two, "check": check, "store": store}[sys.argv[1]]()
