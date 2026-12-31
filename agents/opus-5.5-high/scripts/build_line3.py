# ruff: noqa: E501, E741
"""build-line3: the string (6,14,119) of build_nextmother.py (turn (1,1,2)/6, three 27 of E6, hidden SU(6)) with a line of order three  (R17895-R17899, R17930-R17939)

A line is a shift W of the left side alone (report, A.1), 3W a root vector of E8 + E8 + E6, up to the reflections that keep V.  Sector (a, b): p in L* + a V + b W, p^2 = 2.
    t_V = p.V + right phase - a V^2 / 2 - b z / 2,   t_W = p.W + a z / 2 - a V.W - b W^2 / 2,   both whole;   z = 0, 2/3, 4/3 are the three relative phases
list            : the classes of W in each block and how many triples close
count OUT a b   : part a of b: net Q, u, d, L, e of every place of our forces in the first E8; keeps those with three of each
rules IN OUT a b: rules b and c for them; b as build-anombrake asks: no hidden matter without a partner, and the rest of index below 3 C
bosons IN       : of those with three, how many keep the twelve bosons of SU(5)
total           : net Q + u + e when the line breaks SU(5): always the number of families without the line
nolines IN      : the same for the 227 strings without a line (output of build_nextmother.py one)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_line3.py list     (needs sixth_susy_engine.py and nosusy_e6_engine.py)
"""
import collections
import itertools
import pickle
import sys
import time

import numpy as np
import sixth_susy_engine as SS
from nosusy_e6_engine import comp, lattice

C = collections.Counter
T = ("E8", "E8", "E6")
START = (6, 14, 119)
VV = [comp(t)[4][i][1] for t, i in zip(T, START, strict=True)]
V2 = sum(float(v @ v) for v in VV) - SS.ST.x @ SS.ST.x - SS.ST.s @ SS.ST.s
ZZ = (0, 2 / 3, 4 / 3)


def simple(R):
    f = R @ np.random.default_rng(1).normal(size=R.shape[1])
    P, f = R[f > 0], f[f > 0]
    return P[~((abs(P @ P.T - 1) < .01) & (f[None] < f[:, None])).any(1)]


def orbits(t, V):
    r, s = comp(t)[:2]
    n, K = len(s), np.round(s @ s.T).astype(int)
    W = np.array(list(itertools.product(range(3), repeat=n)))
    co = np.round(np.linalg.lstsq(s.T, simple(r[abs(r @ V - np.round(r @ V)) < 1e-6]).T, rcond=None)[0].T).astype(int)
    lab = np.arange(3**n)
    G = [((W - np.outer(W @ K @ c, c)) % 3) @ 3**np.arange(n - 1, -1, -1) for c in co]
    while True:
        old = lab.copy()
        for g in G:
            lab = np.minimum(lab, lab[g])
        if (lab == old).all():
            break
    return [w @ s / 3 for w in W[np.unique(lab)]]


def near(t, g, s):
    """vectors of class g + s with norm at most 2"""
    B = lattice(t, 0)
    B = B[(B * B).sum(1) < 4.1]
    while True:
        x = B + s
        y = x[(x * x).sum(1).argmin()]
        if y @ y > s @ s - 1e-9:
            break
        s = y
    x = lattice(t, g) + s
    return x[(x * x).sum(1) < 2 + 1e-6]


def roots1(w):
    """roots of the E6 of the first E8 that the turn and the line leave"""
    r = comp("E8")[0]
    r = r[abs(r @ VV[0] - np.round(r @ VV[0])) < 1e-6]
    big = r[[(abs(r @ x) > 1e-6).sum() > 40 for x in r]]           # E6 has 42 roots not orthogonal to a given one, SU(3) has 6
    assert len(big) == 72
    return big, big[abs(big @ w - np.round(big @ w)) < 1e-6]


def places(w):
    """every place of our forces in the first E8: colour, a weak root and the hypercharge of one SU(5) that holds both (six for each)"""
    r = comp("E8")[0]
    R = r[(abs(r @ VV[0] - np.round(r @ VV[0])) < 1e-6) & (abs(r @ w - np.round(r @ w)) < 1e-6)]
    B, out = blocks(R), []
    for x, y in itertools.product(range(len(B)), repeat=2):
        s = simple(B[x])
        z = np.argwhere(abs(s @ s.T + 1) < 1e-6)
        if not len(z):
            continue
        for n, a in enumerate((s[z[0]], s[z[0]][::-1])):             # both names of the 3: they differ when the block is SU(3) only by a sign of everything
            k = B[y][(abs(B[y] @ a.T) < 1e-6).all(1)]
            if n or not len(k):
                continue
            c = r @ a.T
            for v in r[(abs(c - (1, 0)) < 1e-6).all(1) & (abs(r @ k[0] - 1) < 1e-6)]:
                Y = v - np.linalg.lstsq(np.vstack([a, k[:1]]).T, v, rcond=None)[0] @ np.vstack([a, k[:1]])
                if not any(np.allclose(Y, -q[2]) and np.allclose(q[0], a) and np.allclose(q[1], k[0]) for q in out):
                    out.append((a, k[0], -Y))
    return out


KINDS = dict(Q=(1, 0, 1, 1), u=(0, 1, 0, -4), d=(0, 1, 0, 2), L=(0, 0, 1, -3), e=(0, 0, 0, 6))


def rights(a):
    c = C()
    for j, _, r, b, e, ph in SS.RIGHT[a]:
        if not b and r[0] > 0 and abs(e) < 1e-6 and not (a == 0 and (r + SS.FLOW)[1:].sum() > 2.9):
            c[j, int(round(36 * ph)) % 36] += 1
    return dict(c)


def code(x, V, W):
    n = np.round(18 * (x * x).sum(1)).astype(int)
    p, q = np.round(36 * (x @ V)).astype(int) % 36, np.round(36 * (x @ W)).astype(int) % 36
    return n * 1296 + p * 36 + q


def classes():
    return [orbits(t, v) for t, v in zip(T, VV, strict=True)]


def closing(O):
    n = [np.array([w @ w for w in o]) for o in O]
    m = [np.array([w @ v for w in o]) for o, v in zip(O, VV, strict=True)]
    W2 = n[0][:, None, None] + n[1][None, :, None] + n[2][None, None]
    vw = m[0][:, None, None] + m[1][None, :, None] + m[2][None, None]
    ok = (abs(1.5 * W2 - np.round(1.5 * W2)) < 1e-5) & (abs(6 * vw - np.round(6 * vw)) < 1e-5)
    return W2, vw, ok


def lines():
    O = classes()
    W2, vw, ok = closing(O)
    print("classes of W in each block", [len(o) for o in O], "; triples that close", int(ok.sum()), "of", ok.size)
    for i, w in enumerate(O[0]):
        big, R = roots1(w)
        r = comp("E8")[0]
        k = r[(abs(r @ VV[0] - 1 / 3 - np.round(r @ VV[0] - 1 / 3)) < 1e-6) & (abs(r @ w - np.round(r @ w)) < 1e-6)]
        print("  ", i, "roots left of E6", len(R), "of the first E8", int(((abs(r @ VV[0] - np.round(r @ VV[0])) < 1e-6) & (abs(r @ w - np.round(r @ w)) < 1e-6)).sum()), "fields let through of 81:", len(k), "| places of colour, weak force and hypercharge", len(places(w)), "| closing", int(ok[i].sum()))


def table(t, k, w, a, b, g):
    """keys (norm x 18, p.V x 36, p.W x 36) of the vectors of one block"""
    x = near(t, g, a * VV[k] + b * w)
    return x, code(x, VV[k], w)


def combos(A, codes, target, V, W):
    """all sums of one vector of each block with norm 2 and the two phases asked"""
    out = []
    n = [(x * x).sum(1) for x in A]
    pv, pw = [x @ v for x, v in zip(A, V, strict=True)], [x @ w for x, w in zip(A, W, strict=True)]
    i, j = np.nonzero(n[0][:, None] + n[1][None] < 2 + 1e-6)
    s, f, g = n[0][i] + n[1][j], pv[0][i] + pv[1][j], pw[0][i] + pw[1][j]
    for k in range(len(A[2])):
        q = np.flatnonzero(abs(s + n[2][k] - 2) < 1e-6)
        if len(q):
            a = f[q] + pv[2][k] - target[0]
            b = g[q] + pw[2][k] - target[1]
            q = q[(abs(a - np.round(a)) < 1e-5) & (abs(b - np.round(b)) < 1e-5)]
            out.append(np.hstack([A[0][i[q]], A[1][j[q]], np.repeat(A[2][k:k + 1], len(q), 0)]))
    return np.vstack(out) if out else np.zeros((0, 33))


def count(path, a="0", b="1", limit="100"):
    """net Q, u, d, L, e of every place, by adding keys only: p.V, p.W and the norm are sums over the blocks"""
    t0 = time.time()
    O = classes()
    W2, vw, ok = closing(O)
    SEC = [(s, u) for s in range(6) for u in range(3)]
    R = [rights(s) for s in range(6)]
    pl = [places(w) for w in O[0]]
    A1, B, D = {}, {}, {}
    for i, w in enumerate(O[0]):
        for s, u in SEC:
            x, c = table("E8", 0, w, s, u, 0)
            c, inv = np.unique(c, return_inverse=True)
            z = []
            for col, k, Y in pl[i]:
                q = np.round(np.c_[x @ col.T, x @ k, 6 * x @ Y], 3)
                for v in KINDS.values():
                    f = (q == v).all(1) * 1 - (q == (v[1], v[0], v[2], -v[3])).all(1)
                    z.append(np.bincount(inv, f, len(c)))
            z = np.array(z).reshape(-1, len(c))
            keep = z.any(0)
            A1[i, s, u] = c[keep], z[:, keep]
    for j, w in enumerate(O[1]):
        for s, u in SEC:
            B[j, s, u] = np.unique(table("E8", 1, w, s, u, 0)[1], return_counts=True)
    for m, w in enumerate(O[2]):
        for s, u in SEC:
            for g in range(3):
                D[m, s, u, g] = np.unique(table("E6", 2, w, s, u, g)[1], return_counts=True)
    print("tables", round(time.time() - t0), "s; places of our forces for each W of the first block", [len(x) for x in pl], flush=True)
    out, tot, S23 = [], C(), [(j, m) for j in range(len(O[1])) for m in range(len(O[2]))][int(a)::int(b)]
    for n, (j, m) in enumerate(S23):
        if time.time() - t0 > float(limit):
            print("STOPPED at", n, "of", len(S23))
            break
        I = [i for i in np.flatnonzero(ok[:, j, m]).tolist() if pl[i]]
        if not I:
            continue
        H = {}
        for s, u in SEC:
            x, nx = B[j, s, u]
            for g in {g for g, _ in R[s]}:
                y, ny = D[m, s, u, g]
                if len(x) and len(y):
                    a_, b_ = x[:, None], y[None]
                    z = ((a_ // 1296 + b_ // 1296) * 1296 + (a_ // 36 % 36 + b_ // 36 % 36) % 36 * 36 + (a_ % 36 + b_ % 36) % 36).ravel()
                    f = z < 37 * 1296
                    H[s, u, g] = np.bincount(z[f], (nx[:, None] * ny[None]).ravel()[f], 37 * 1296)
        for i in I:
            for e, zz in enumerate(ZZ):
                net = np.zeros(5 * len(pl[i]))
                for s, u in SEC:
                    c, q = A1[i, s, u]
                    if not len(c):
                        continue
                    pw = round(36 * (-s * zz / 2 + s * vw[i, j, m] + u * W2[i, j, m] / 2))
                    for (g, ph), mult in R[s].items():
                        if (s, u, g) in H:
                            pv = round(36 * (s * V2 / 2 + u * zz / 2)) - ph
                            need = (36 - c // 1296) * 1296 + (pv - c // 36 % 36) % 36 * 36 + (pw - c % 36) % 36
                            net += mult * (q @ H[s, u, g][need])
                net = np.round(net).astype(int).reshape(-1, 5)
                tot["strings"] += 1
                three = [q for q in range(len(net)) if len(set(net[q])) == 1 and abs(net[q][0]) == 3]
                tot["three clean families in some place"] += bool(three)
                tot[f"class {i:2d}"] += bool(three)
                out += [(i, j, m, e, q) for q in three]
    pickle.dump(out, open(path, "wb"))
    print(dict(tot), "; places", len(out))


class Line:
    def __init__(self, W, z):
        self.W, self.z = W, z
        self.W2, self.vw = sum(float(w @ w) for w in W), sum(float(w @ v) for w, v in zip(W, VV, strict=True))
        self.store = {}

    def sector(self, a, b, g, ph):
        if (a, b, g) not in self.store:
            self.store[a, b, g] = [near(t, g if k == 2 else 0, a * VV[k] + b * self.W[k]) for k, t in enumerate(T)]
        return combos(self.store[a, b, g], None, (a * V2 / 2 + b * self.z / 2 - ph, -a * self.z / 2 + a * self.vw + b * self.W2 / 2), VV, self.W)

    def gauge(self):
        return np.vstack([self.sector(0, b, 0, 0) for b in range(3)])

    def fields(self):
        """[(a, b, p, H momentum, k)] of the massless left-handed fields with left oscillators off"""
        lab, P = [], []
        for a in range(6):
            rows = collections.defaultdict(list)
            for g, k, r, bo, e, ph in SS.RIGHT[a]:
                h = r + SS.FLOW
                if not bo and r[0] > 0 and abs(e) < 1e-6 and not (a == 0 and h[1:].sum() > 2.9):
                    rows[g, round(36 * ph) % 36 / 36].append((h[1:], k))
            for b in range(3):
                for (g, ph), rr in rows.items():
                    p = self.sector(a, b, g, ph)
                    for h, k in rr:
                        P.append(p)
                        lab += [(a, b, tuple(np.round(h, 4)), tuple(np.round(k, 4)))] * len(p)
        return lab, np.vstack(P)


def blocks(R):
    left, out = set(range(len(R))), []
    G = abs(R @ R.T) > 1e-6
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop()
            c.append(a)
            n = left & set(np.flatnonzero(G[a]).tolist())
            left -= n
            st += n
        out.append(R[c])
    return out


NAME = {(6, 2): ("SU(3)", 3), (12, 3): ("SU(4)", 4), (20, 4): ("SU(5)", 5), (30, 5): ("SU(6)", 6), (24, 4): ("SO(8)", 6), (40, 5): ("SO(10)", 8), (72, 6): ("E6", 12), (2, 1): ("SU(2)", 2), (42, 6): ("SU(7)", 7), (56, 7): ("SU(8)", 8), (126, 7): ("E7", 18), (240, 8): ("E8", 30),
        (60, 6): ("SO(12)", 10), (84, 7): ("SO(14)", 12), (112, 8): ("SO(16)", 14), (72, 8): ("SU(9)", 9), (90, 9): ("SU(10)", 10), (144, 9): ("SO(18)", 16), (180, 10): ("SO(20)", 18), (110, 10): ("SU(11)", 11), (132, 11): ("SU(12)", 12)}


def name(R):
    k = len(R), int(np.linalg.matrix_rank(R, tol=1e-6))
    return NAME.get(k, (str(k), 0))


def split(X, r):
    """index of the matter of one force: (part without partner, part in pairs)"""
    n = C(map(tuple, np.round(X @ simple(r).T).astype(int).tolist()))
    x = {tuple(w): float(v) for w, v in zip(np.round(X @ simple(r).T).astype(int).tolist(), (X @ r[0])**2 / 4, strict=True)}
    # one weight has the same (w.root)^2 in every copy
    alone = sum(max(m - n[tuple(-a for a in w)], 0) * x[w] for w, m in n.items())
    return round(alone, 2), round(sum(m * x[w] for w, m in n.items()) - alone, 2)


def look(o, O):
    """one string and one place: what the rules b and c say, for every hidden force of C = 5 or 6"""
    from scipy.optimize import linprog
    i, j, m, e, q = o
    L = Line([O[0][i], O[1][j], O[2][m]], ZZ[e])
    col, k, Y = places(O[0][i])[q]
    sm = np.hstack([np.vstack([col, k, Y]), np.zeros((4, 21))])
    g = L.gauge()
    free = [r for r in blocks(g) if name(r)[1] in (5, 6) and not (abs(r @ sm.T) > 1e-6).any()]
    out = dict(o=o, group=sorted(name(r)[0] for r in blocks(g)), seen=sorted(name(r)[0] for r in blocks(g) if (abs(r @ sm.T) > 1e-6).any()))
    if not free:
        return "b: no hidden force of C 5 or 6 outside ours", out
    lab, X = L.fields()
    t = X.sum(0)
    if abs(sm[3] @ t) > 1e-5:
        return "c: hypercharge anomalous", out
    h = [(r, *split(X, r)) for r in free]
    out["hidden"] = [(name(r)[0], a, b) for r, a, b in h]
    h = [x for x in h if x[1] + x[2] < 3 * name(x[0])[1] - .01]
    if not h:
        return "b: too much hidden matter to grow", out
    h = [x for x in h if not x[1]]
    if not h:
        return "b: hidden matter without a partner", out
    c, l, y = X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]
    neutral = (abs(np.c_[c, l, y]) < 1e-6).all(1)
    why = "c: a boson that feels our forces and no neutral field makes heavy"
    for r, _, b in h:
        N = neutral & ~(abs(X @ r.T) > 1e-6).any(1)
        ours = (abs(g @ sm.T) > 1e-6).any(1)
        stuck = ours & ~(abs(g @ X[N].T) > 1e-6).any(1)
        if stuck.sum() > 8:
            continue
        val = linprog(np.ones(N.sum()), A_eq=X[N].T, b_eq=-t / 12, method="highs")
        if val.status:
            why = "c: D = 0 impossible with the hidden force whole"
            continue
        Z = np.round(np.c_[c, l, y], 3)
        n = C(map(tuple, Z.tolist()))
        left = {w: v - n[(w[1], w[0], w[2], -w[3])] for w, v in n.items() if v > n[(w[1], w[0], w[2], -w[3])] and min(w[:3]) >= 0}
        whole = np.round(y + 2 * (c[:, 0] - c[:, 1]) - 3 * l, 3) % 6 == 0
        out.update(line=L, lab=lab, X=X, g=g, sm=sm, N=N, root=r, force=(name(r)[0], b), values=round(float(val.fun), 2), left=left, odd=int((~whole).sum()), n=n)
        return "PASS", out
    return why, out


def rules(path, out, a="0", b="1", limit="100"):
    t0, O, tot, good = time.time(), classes(), C(), []
    todo = pickle.load(open(path, "rb"))[int(a)::int(b)]
    for n, o in enumerate(todo):
        if time.time() - t0 > float(limit):
            print("STOPPED at", n, "of", len(todo))
            break
        why, x = look(o, O)
        tot[why, "/".join(x["seen"])] += 1
        if why == "PASS":
            x["o"] = o
            good.append({k: v for k, v in x.items() if k in ("o", "group", "seen", "hidden", "force", "values", "left", "odd")})
    pickle.dump((tot, good), open(out, "wb"))
    print("places", len(todo), round(time.time() - t0), "s")
    for k, n in C({w: sum(v for (z, _), v in tot.items() if z == w) for w in {z for z, _ in tot}}).most_common():
        print("  ", n, k, dict(C({v: x for (z, v), x in tot.items() if z == k}).most_common(6)))


def bosons(path):
    """do the places with three clean families keep the twelve bosons of SU(5)?"""
    O, r, K = classes(), comp("E8")[0], []
    for w in O[0]:
        R = r[(abs(r @ VV[0] - np.round(r @ VV[0])) < 1e-6) & (abs(r @ w - np.round(r @ w)) < 1e-6)]
        K.append([int((np.round(6 * abs(R @ Y)) == 5).sum()) for _, _, Y in places(w)])
    print("places by number of SU(5) bosons:", dict(C(x for z in K for x in z)), "; places with three clean families:", dict(C(K[o[0]][o[4]] for o in pickle.load(open(path, "rb")))))


def total(n="6"):
    """places where the line breaks SU(5): net Q + u + e, from the fields themselves, in n strings spread over the list"""
    O, rng, seen = classes(), np.random.default_rng(5), C()
    W2, vw, ok = closing(O)
    r = comp("E8")[0]
    for i in (1, 4, 5, 11, 21):                                    # one or more lines of each kind that breaks E6
        jm = np.argwhere(ok[i])
        for j, m in jm[rng.choice(len(jm), int(n), replace=False)]:
            L = Line([O[0][i], O[1][j], O[2][m]], ZZ[int(rng.integers(3))])
            X = L.fields()[1]
            for col, k, Y in places(O[0][i]):
                v = r[(np.round(6 * abs(r @ Y)) == 5)]
                if abs(v @ VV[0] - np.round(v @ VV[0])).max() > 1e-6 or not abs(v @ O[0][i] - np.round(v @ O[0][i])).max() > 1e-6:
                    continue                                       # the turn breaks SU(5), or the line does not
                q = np.round(np.c_[X[:, :12] @ col.T, X[:, :12] @ k, 6 * X[:, :12] @ Y], 3)
                net = [int((q == w).all(1).sum() - (q == (w[1], w[0], w[2], -w[3])).all(1).sum()) for w in KINDS.values()]
                seen[i, net[0] + net[1] + net[4]] += 1
    print("(line class, net Q + u + e): places", dict(seen))


def nolines(path):
    """the 227 strings without a line: is the matter of the hidden SU(6) or SO(8), in the second E8 or in the third block, all in pairs?"""
    L, out = SS.left("E8E8E6"), C()
    for V, f, _ in pickle.load(open(path, "rb")):
        X, g = np.array([p for _, p, _, _ in SS.chirals(L, V)]), SS.gauge(L, V)
        for h in blocks(g):
            if name(h)[1] == 6 and (abs(h[:, 12:]) > 1e-6).any():
                a, b = split(X, h)
                out[name(h)[0], a == 0, a + b < 18, tuple(sorted((z[0], z[1]) for z in f)), a, b] += 1
    print("hidden forces, not strings; only pairs:", sum(n for k, n in out.items() if k[1]), "of", sum(out.values()), "; and index under 18:", sum(n for k, n in out.items() if k[1] and k[2]))
    for k, n in sorted(out.items(), key=str):
        if k[1] and k[2] or any(z[1] == 3 for z in k[3]) or k[1] and k[0] == "SU(6)":
            print("  ", n, *k)


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True)
    t0 = time.time()
    {"list": lines, "count": count, "rules": rules, "nolines": nolines, "bosons": bosons, "total": total}[sys.argv[1]](*sys.argv[2:])
    print(round(time.time() - t0), "s")
