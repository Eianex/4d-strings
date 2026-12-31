# ruff: noqa: E501, E741
"""build-line3: the string (6,14,119) of build_nextmother.py (turn (1,1,2)/6, three 27 of E6, hidden SU(6)) with a line of order three  (R17895-R17899, R17930-R17939)

A line is a shift W of the left side alone (report, A.1), 3W a root vector of E8 + E8 + E6, up to the reflections that keep V.  Sector (a, b): p in L* + a V + b W, p^2 = 2.
    t_V = p.V + right phase - a V^2 / 2 - b z / 2,   t_W = p.W + a z / 2 - a V.W - b W^2 / 2,   both whole;   z = 0, 2/3, 4/3 are the three relative phases
list            : the classes of W in each block and how many triples close
count OUT a b   : part a of b: net Q, u, d, L, e of every place of our forces in the first E8; keeps those with three of each
rules IN OUT a b: rules b and c for them; b as build-anombrake asks: no hidden matter without a partner, and the rest of index below 3 C
exam IN OUT a b : for those that pass: first-order couplings, extra pairs, which can have a mass
onetop i j m e q: one place: which Q and u the extra pairs take away, and the up couplings left
sheet i j m e q : data of one string, anomalies, ceiling of the brake, room for the forces (decades below 5e17 GeV summed over each kind of pair)
doublets i j m e q: gauge doublets behind the top and the masses, and the shortest longer masses
parity i j m e q: (parity1: only one of the two top Higgs even) matter parities of one place, and whether D = 0 and the masses survive
leftover i j m e q: the U(1) left by the largest sets of even fields, and what feels it
bosons IN       : of those with three, how many keep the twelve bosons of SU(5)
total           : net Q + u + e when the line breaks SU(5): always the number of families without the line
nolines IN      : the same for the 227 strings without a line (output of build_nextmother.py one)
MOTHER=13,26,31 in the environment takes another string without a line (build-nine31, R17930-R17938); default 6,14,119
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_line3.py list     (needs sixth_susy_engine.py and nosusy_e6_engine.py)
"""
import collections
import itertools
import os
import pickle
import sys
import time

import numpy as np
import sixth_susy_engine as SS
from nosusy_e6_engine import comp, lattice

C = collections.Counter
T = ("E8", "E8", os.environ.get("THIRD", "E6"))                             # D4A2: build_turn123.py puts its own third block and right turn
START = tuple(map(int, os.environ.get("MOTHER", "6,14,119").split(",")))   # indices of the three shifts of the string without the line
OLD = T[2] == "E6" and START[0] == 6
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
    out = [w @ s / 3 for w in W[np.unique(lab)]]
    return out if t != "D4A2" else [w for w in out if not (abs(w[:4]) > 1e-6).any()]     # the SO(8) stays whole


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


def broken(w):
    """the places where no boson of the SU(5) of the place is left in the first E8 (with one of them the string is dead: no adjoint)"""
    r = comp("E8")[0]
    R = r[(abs(r @ VV[0] - np.round(r @ VV[0])) < 1e-6) & (abs(r @ w - np.round(r @ w)) < 1e-6)]
    return [q for q in places(w) if not (np.round(6 * abs(R @ q[2])) == 5).any()] if not OLD else places(w)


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
    print("mother", START, "classes of W in each block", [len(o) for o in O], "; triples that close", int(ok.sum()), "of", ok.size)
    if not OLD:
        return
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
    pl = [broken(w) for w in O[0]]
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
            for g in range(3 if T[2] == "E6" else 12):
                D[m, s, u, g] = np.unique(table(T[2], 2, w, s, u, g)[1], return_counts=True)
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
    col, k, Y = broken(O[0][i])[q]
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


def flat(P, t):
    """neutral fields that can be on together with D = 0 (sum X p = -t / 12, X >= 0): indices, or None"""
    from scipy.optimize import linprog
    n = len(P)
    if not n:
        return None
    # maximise the number of fields that are on: 0 <= s <= 1, s <= X
    A = np.hstack([P.T, np.zeros((P.shape[1], n))])
    r = linprog(np.r_[np.full(n, 1e-6), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), A_eq=np.hstack([A]), b_eq=-t / 12, bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
    return np.flatnonzero(r.x[n:] > 1e-6) if r.status == 0 else None


def judge(x):
    """first-order couplings, extra pairs and which of them can have a mass, for an output of look that passes"""
    X, lab, sm = x["X"], x["lab"], x["sm"].copy()
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1          # hand of the families
    q = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    H, K = np.array([z[2] for z in lab]), np.array([z[3] for z in lab])
    at = lambda *w: np.flatnonzero((q == w).all(1))                            # noqa: E731
    def cubic(A, B, D):
        out = []
        for a, b in itertools.product(A, B):
            d = D[(abs(X[D] + X[a] + X[b]).max(1) < 1e-4) & (abs(H[D] + H[a] + H[b] - 1).max(1) < 1e-2) & (abs(K[D] + K[a] + K[b]).max(1) < 1e-2)]
            out += [(int(a), int(b), int(z)) for z in d]
        return out
    Q, u, d1, d2, L1, L0, e = at(1, 0, 1, 1), at(-1, 0, 0, -4), at(1, -1, 0, 2), at(0, 1, 0, 2), at(0, 0, 1, -3), at(0, 0, -1, -3), at(0, 0, 0, 6)
    up, h = cubic(Q, u, at(0, 0, -1, 3)), {}
    for a, b, z in up:
        h.setdefault(z, []).append((a, b))
    down, udd, lle = cubic(Q, at(-1, 0, 0, 2), L0), cubic(u, d1, d2), cubic(L1, L0, e)
    # tops for one Higgs: most Q and u that can be joined one to one
    from scipy.optimize import linear_sum_assignment
    def rank(pairs_):
        A, B = sorted({a for a, _ in pairs_}), sorted({b for _, b in pairs_})
        M = np.zeros((len(A), len(B)))
        for a, b in pairs_:
            M[A.index(a), B.index(b)] = 1
        i, j = linear_sum_assignment(-M)
        return int(M[i, j].sum())
    N = np.flatnonzero(x["N"])
    on = flat(X[N], X.sum(0))
    S = X[N[on]] if on is not None and len(on) else np.zeros((0, 33))
    U = np.linalg.svd(S, full_matrices=False) if len(S) else None
    basis = U[2][U[1] > 1e-6] if U is not None else np.zeros((0, 33))
    def joined(A, B):
        """largest number of pairs whose charge the fields that are on can pay"""
        if not len(A) or not len(B):
            return 0
        Z = (X[A][:, None] + X[B][None]).reshape(-1, 33)
        R = (abs(Z - Z @ basis.T @ basis).max(1) < 1e-4).reshape(len(A), len(B)) * 1.
        i, j = linear_sum_assignment(-R)
        return int(R[i, j].sum())
    # every kind of field of our forces, by highest weight; half of each pair of conjugates
    kinds, light = {}, {}
    for w in sorted({tuple(z) for z in q.tolist()}):
        if min(w[:3]) < 0 or w == (0, 0, 0, 0):
            continue
        bar = tuple(z + 0. for z in (-w[0], -w[1], -w[2], -w[3]))
        A, B = at(*w), at(*bar)
        three = w[0] - w[1] > 0 or (w[0] == w[1] and w[3] > 0) or (w[:2] == (0, 0) and w[3] == 0 and w[2] > 0)
        if not three:
            continue
        n = min(len(A), len(B))
        if n:
            kinds[w] = n
            m = joined(A, B)
            if w[2] == 1 and w[:2] == (0, 0) and w[3] == 0:            # a doublet without hypercharge pairs with itself
                n, m = len(A), m
            if m < n:
                light[w] = n - m
    root = x["root"]
    r = dict(o=x["o"], group=x["group"], seen=x["seen"], force=x["force"], values=x["values"], anomalous=round(float(X.sum(0) @ X.sum(0)), 2), left=sorted(x["left"].values()), up=len(up), tops=sorted(rank(v) for v in h.values()), higgs=len(h), down=len(down), udd=len(udd), lle=len(lle), kinds=kinds, light=light, neutral=len(N), on=0 if on is None else len(on), rank=len(basis), root=root)
    return r


def exam(path, out, a="0", b="1", limit="100"):
    t0, O, good = time.time(), classes(), []
    todo = [x["o"] for x in pickle.load(open(path, "rb"))[1]][int(a)::int(b)]
    for n, o in enumerate(todo):
        if time.time() - t0 > float(limit):
            print("STOPPED at", n, "of", len(todo))
            break
        good.append(judge(look(o, O)[1]))
    pickle.dump(good, open(out, "wb"))
    print("places", len(good), "; with a top at first order", sum(r["up"] > 0 for r in good), "; every extra pair can have a mass by charges", sum(not r["light"] for r in good), "; both", sum(r["up"] > 0 and not r["light"] for r in good))


def least(X, on, target, most=4):
    """least number of fields (from on) whose charges add up to -target, up to most; None if none"""
    S = X[on]
    key = lambda Z: [r.tobytes() for r in np.round(Z * 72).astype(np.int32)]       # noqa: E731
    if abs(target).max() < 1e-6:
        return 0
    one = set(key(S))
    if key(-target[None])[0] in one:
        return 1
    two = -target - S
    if any(k in one for k in key(two)):
        return 2
    if most >= 3:
        for s in S:
            if any(k in one for k in key(two - s)):
                return 3
    if most >= 4:
        n = len(S)
        i, j = np.triu_indices(n)
        P = S[i] + S[j]
        pair = set(key(P))
        if any(k in pair for k in key(-target - P)):
            return 4
    return None


def onetop(*o):
    """one place: every Q and u, their first-order top terms, and how many values join each to the extra ones of the other hand"""
    x = look(tuple(map(int, o)), classes())[1]
    X, lab, sm = x["X"], x["lab"], x["sm"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    q = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    at = lambda *w: np.flatnonzero((q == w).all(1))                            # noqa: E731
    H, K = np.array([z[2] for z in lab]), np.array([z[3] for z in lab])
    N = np.flatnonzero(x["N"])
    on = N[flat(X[N], X.sum(0))]
    Q, u, h, Qb, ub = at(1, 0, 1, 1), at(-1, 0, 0, -4), at(0, 0, -1, 3), at(-1, 0, -1, -1), at(1, 0, 0, 4)
    print("place", o, "visible", x["seen"], "hidden", x["force"], "neutral on", len(on))
    print("  Q (sector a, line b, plane)", [(int(i), lab[i][0], lab[i][1], lab[i][2]) for i in Q])
    print("  u", [(int(i), lab[i][0], lab[i][1], lab[i][2]) for i in u], " Hu", len(h))
    top = [(int(a), int(b), int(c)) for a in Q for b in u for c in h if abs(X[a] + X[b] + X[c]).max() < 1e-4 and abs(H[a] + H[b] + H[c] - 1).max() < 1e-2 and abs(K[a] + K[b] + K[c]).max() < 1e-2]
    print("  top terms (Q, u, H)", top)
    A = [[least(X, on, X[a] + X[b]) for a in Q] for b in Qb]
    B = [[least(X, on, X[a] + X[b]) for a in u] for b in ub]
    print("  values that join each extra Q of the other hand to the Q:", A, "; the same for u:", B, flush=True)
    rng, out = np.random.default_rng(1), []
    if any(v is None for r in A + B for v in r):
        print("  (None: more than four)")
    for _ in range(200):
        def light(M, n):
            Z = np.array([[0 if v is None else .3**v * rng.normal() for v in r] for r in M], float).reshape(len(M), n)
            return np.linalg.svd(Z)[2][len(M):] if len(M) else np.eye(n)
        res = []
        for z in sorted({c for _, _, c in top}):
            Y = np.zeros((len(Q), len(u)))
            for a, b, c in top:
                Y[list(Q).index(a), list(u).index(b)] += c == z
            res.append(np.linalg.svd(light(A, len(Q)) @ Y @ light(B, len(u)).T)[1][:2].tolist())
        out.append(res)
    print("  two largest up couplings for each H, over g; median of 200 drawn strengths:", np.round(np.median(np.array(out), 0), 3).tolist(), "; 10 and 90 % of the second:", np.round(np.quantile(np.array(out)[:, :, 1], (.1, .9), axis=0), 3).tolist())


def design(path):
    """for the places of exam with exactly three families: who separates the forces, where the families sit, which sectors and planes make the first-order top, and the down Higgs that comes with it"""
    O, r = classes(), comp("E8")[0]
    tot = C()
    for x in (y for f in path.split(",") for y in pickle.load(open(f, "rb"))):
        if tuple(x["left"]) != (3,) * 5:
            continue
        i, j, m, e, q = o = x["o"]
        col, k, Y = broken(O[0][i])[q]
        v = r[np.round(6 * abs(r @ Y)) == 5]
        who = "turn" if abs(v @ VV[0] - np.round(v @ VV[0])).max() > 1e-6 else "line"
        lab, X = Line([O[0][i], O[1][j], O[2][m]], ZZ[e]).fields()
        z = np.round(np.c_[X[:, :12] @ col.T, X[:, :12] @ k, 6 * X[:, :12] @ Y], 3) + 0.
        c = {n: C() for n in KINDS}
        for f, (a, b, h, _) in zip(z, lab, strict=True):
            for n, w in KINDS.items():
                g = int(np.allclose(f, w)) - int(np.allclose(f, (w[1], w[0], w[2], -w[3])))
                if g:
                    c[n][(f"U{1 + int(np.argmax(h))}" if a == 0 else f"T{a}") + "'" * b] += g
        s = 1 if sum(c["Q"].values()) > 0 else -1
        z = z * s
        at = lambda *w, z=z: np.flatnonzero((z == w).all(1))                       # noqa: E731
        H, K = np.array([w[2] for w in lab]), np.array([w[3] for w in lab])
        pl = lambda n, H=H, lab=lab: (f"U{1 + int(np.argmax(H[n]))}" if lab[n][0] == 0 else f"T{lab[n][0]}") + "'" * lab[n][1]    # noqa: E731
        up, Hd = [], []
        for a, b in itertools.product(at(1, 0, 1, 1), at(-1, 0, 0, -4)):
            d = at(0, 0, -1, 3)
            for h in d[(abs(X[d] + X[a] + X[b]).max(1) < 1e-4) & (abs(H[d] + H[a] + H[b] - 1).max(1) < 1e-2) & (abs(K[d] + K[a] + K[b]).max(1) < 1e-2)]:
                up.append((pl(a), pl(b), pl(h), int(a), int(b), int(h)))
                Hd.append([pl(n) for n in np.flatnonzero(abs(X + X[h]).max(1) < 1e-4)])
        tot[who, tuple(sorted(x["tops"]))] += 1
        print(o, who, x["force"], "values", x["values"], "| net by sector", {n: {a: s * b for a, b in sorted(w.items()) if b} for n, w in c.items()})
        print("      tops", up, "| conjugate of that Higgs in", Hd)
        # the down Higgs that is the conjugate of an unturned top Higgs: what it touches at first order
        hu = sorted({h for *_, h in up if lab[h][0] == 0})
        weak = np.r_[k, np.zeros(X.shape[1] - 12)]
        hd = [int(n) for h in hu for n in np.flatnonzero(abs(X + X[h] + s * weak).max(1) < 1e-4) if lab[n][0] == 0]      # the component that Q and d ask
        dn = []
        for h in hd:
            for a, d in itertools.product(at(1, 0, 1, 1), at(-1, 0, 0, 2)):
                if abs(X[a] + X[h] + X[d]).max() < 1e-4 and abs(H[a] + H[h] + H[d] - 1).max() < 1e-2 and abs(K[a] + K[h] + K[d]).max() < 1e-2:
                    dn.append((int(a), int(d), h, pl(a), pl(d)))
        print("      unturned up Higgs", hu, "down", hd, "couplings Q d Hd of these", dn, "| doublets (0,0,-1,3) by place", dict(C(pl(n) for n in at(0, 0, -1, 3))), "of the other hand", dict(C(pl(n) for n in at(0, 0, -1, -3))))
    print(dict(tot))


def bare(path, a="0", b="1"):
    """strict mass test with no parity at all, for one place of each content of exam with exactly three families and an unturned pair of Higgs doublets with a first-order top"""
    seen = {}
    for x in (y for f in path.split(",") for y in pickle.load(open(f, "rb"))):
        if tuple(x["left"]) == (3,) * 5 and x["up"]:
            seen.setdefault((tuple(sorted(x["kinds"].items())), tuple(x["tops"]), x["down"], x["udd"], x["lle"], x["values"]), []).append(x["o"])
    for n, (k, os_) in enumerate(sorted(seen.items(), key=str)[int(a)::int(b)]):
        t0, x = time.time(), look(os_[0], classes())[1]
        X, sm = x["X"], x["sm"]
        s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
        y = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
        at = lambda *w: np.flatnonzero((y == w).all(1))                        # noqa: E731,B023
        print(n, os_[0], "strings", len(os_), "tops", k[1], "down udd LLe", k[2:5], "pairs", sum(v for _, v in k[0]), "| unpaid, hidden, values, fields on", *strict(x, y, integers(X), np.zeros(len(X), int), at), round(time.time() - t0), "s", flush=True)


def dterm(*o):
    """equal soft masses m for all fields, only D = 0 to pay: the neutral values settle where the cost sum of |N|^2 is least, and the D-terms left shift every mass by m^2 (1 - y.X), y = dual of that program.  Shift of the unturned Higgs doublets, over all dual solutions"""
    from scipy.optimize import linprog
    x = look(tuple(map(int, o)), classes())[1]
    X, lab, sm = x["X"], x["lab"], x["sm"]
    z = np.round(np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    B = np.linalg.svd(X, full_matrices=False)[2][:22]
    A, t = X[x["N"]] @ B.T, -X.sum(0) @ B.T / 12
    still = np.linalg.svd(np.vstack([sm, x["root"]]) @ B.T, full_matrices=False)     # the forces that stay whole have no D-term
    E = still[2][still[1] > 1e-6]
    fix = dict(A_eq=E, b_eq=np.zeros(len(E)), bounds=[(None, None)] * 22, method="highs")
    best = linprog(-t, A_ub=A, b_ub=np.ones(len(A)), **fix)
    print("least cost", round(-best.fun, 4), "of the primal", x["values"])
    for n in np.flatnonzero((z[:, :2] == 0).all(1) & (abs(z[:, 2]) == 1) & (z[:, 2] == 1) & (abs(z[:, 3]) == 3)):
        if lab[n][0] == 0 and lab[n][2][2] > .9:
            v = X[n] @ B.T
            r = [linprog(s * v, A_ub=np.vstack([A, -t]), b_ub=np.r_[np.ones(len(A)), best.fun + 1e-7], **fix) for s in (1, -1)]
            print("   unturned doublet", n, "6Y", int(z[n, 3]), "anomalous charge", round(float(X[n] @ X.sum(0)) / 12, 3), "mass^2 / m^2 between", [round(float(1 - s * q.fun), 3) if q.status == 0 else "free" for s, q in zip((-1, 1), r[::-1], strict=True)])


def bottom(i, j, m, e, q, fields, most="4"):
    """with the even neutral fields given (comma list): least number of values in each term Q d Hd, for the unturned Hd, by charges alone"""
    x = look(tuple(map(int, (i, j, m, e, q))), classes())[1]
    X, lab, sm, on = x["X"], x["lab"], x["sm"], list(map(int, fields.split(",")))
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    y = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    at = lambda *w: np.flatnonzero((y == w).all(1)).tolist()                    # noqa: E731
    for name_, hs, ds in (("Q d Hd", [n for n in at(0, 0, -1, -3) if lab[n][0] == 0], at(-1, 0, 0, 2)), ("Q u Hu", [n for n in at(0, 0, -1, 3) if lab[n][0] == 0], at(-1, 0, 0, -4))):
        for a in at(1, 0, 1, 1):
            print("  ", name_, "Q", a, f"sector {lab[a][0]}", {h: {d: k for d in ds if (k := least(X, on, X[a] + X[d] + X[h], int(most))) is not None} for h in hs}, flush=True)
    # the extra d: which can become heavy, and the first-order ones among them
    down, up_ = at(-1, 0, 0, 2), at(1, 0, 0, -2)
    print("   d", {d: f"sector {lab[d][0]}" for d in down}, "| mass terms d dbar, least number of values:")
    for b in up_:
        print("      dbar", b, f"sector {lab[b][0]}", {d: k for d in down if (k := least(X, on, X[d] + X[b], int(most))) is not None})


def sheet(*o):
    """the data of one string: shift, line, anomalies, first-order mass terms of the extra Q and u, ceiling of the brake, room for the forces"""
    from scipy.optimize import linprog
    o = tuple(map(int, o))
    O = classes()
    x = look(o, O)[1]
    X, lab, sm, g = x["X"], x["lab"], x["sm"], x["g"]
    r = judge(x)
    print("mother", START, "V x 6 (Kac labels)", [comp(z)[4][i][0] for z, i in zip(T, START, strict=True)])
    for k, z in enumerate(T):
        s = comp(z)[1]
        print("   block", k, z, "line: 3 W in simple roots", np.round(np.linalg.lstsq(s.T, 3 * O[k][o[k]], rcond=None)[0]).astype(int).tolist(), "norm", round(float(O[k][o[k]] @ O[k][o[k]]), 4))
    print("   W^2", round(x["line"].W2, 4), "V.W", round(x["line"].vw, 4), "phase z", round(ZZ[o[3]], 4))
    print("   forces", x["group"], "and", 22 - sum(int(np.linalg.matrix_rank(b, tol=1e-6)) for b in blocks(g)), "U(1); fields", len(X))
    t = X.sum(0)
    B = np.vstack([sm, blocks(g)[0][:1], x["root"][:2]])
    q = X @ B.T
    print("   anomalies: largest sum over fields of q q q for our forces and the hidden one", round(float(abs(np.einsum("ni,nj,nk->ijk", q, q, q)).max()), 5), "; of q", round(float(abs(q.sum(0)).max()), 5))
    # one anomalous U(1) only: sum q^3 along any direction = 1/4 |a|^2 (a.t) x const; measured by the residue of sum p (p.a)(p.b) after taking out t and the metric
    M = np.einsum("ni,nj,nk->ijk", X, X, X)
    basis = np.linalg.svd(X, full_matrices=False)[2][:22]
    M, tt = np.einsum("ijk,ai,bj,ck->abc", M, basis, basis, basis), basis @ t
    E = np.eye(22)
    G = np.einsum("a,bc->abc", tt, E) + np.einsum("b,ac->abc", tt, E) + np.einsum("c,ab->abc", tt, E)
    c = float((M * G).sum() / (G * G).sum()) if abs(tt).max() > 1e-6 else 0.
    print("   all cubic sums against one anomalous charge: factor", round(c, 5), "largest residue", round(float(abs(M - c * G).max()), 5), "of", round(float(abs(M).max()), 3), "; the oscillator fields without charge do not enter")
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    y = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    at = lambda *w: np.flatnonzero((y == w).all(1))                            # noqa: E731
    H, K = np.array([z[2] for z in lab]), np.array([z[3] for z in lab])
    N = np.flatnonzero(x["N"])
    N = N[flat(X[N], t)]
    for n, a, b in (("Q", at(1, 0, 1, 1), at(-1, 0, -1, -1)), ("u", at(-1, 0, 0, -4), at(1, 0, 0, 4))):
        print("   first-order masses of", n, [(int(i), int(j), int(k)) for j in b for i in a for k in N if abs(X[i] + X[j] + X[k]).max() < 1e-4 and abs(H[i] + H[j] + H[k] - 1).max() < 1e-2 and abs(K[i] + K[j] + K[k]).max() < 1e-2])
    kinds = {tuple(int(v) for v in k): v for k, v in r["kinds"].items()}
    print("   extra pairs", kinds, "first order: top", r["up"], "down or QLd", r["down"], "udd", r["udd"], "LLe", r["lle"], "| values asked by D = 0:", r["values"])
    C_, idx = name(x["root"])[1], x["force"][1]
    cost = .2**(1 / 21)                                                        # build-m56brake: 21 values lower the gravitino by 0.2 at best
    for m in (4e7, 1e8, 4e8):
        f = 23.
        for _ in range(60):
            f = C_ / (2 * np.pi) * (np.log(1.1e18 * np.sqrt(f) / m) + r["values"] * np.log(cost) * 6 / C_)
        need = np.array([(v - f) * 2 * np.pi / np.log(10) for v in (26.4, 32.5, 34.7)])
        P = list(kinds)
        b = np.array([[1.2 * (w[3] / 6)**2 * (3 if w[0] + w[1] == 1 else 1) * (2 if w[2] else 1) if w[3] else 0., w[2] * (3 if w[0] + w[1] == 1 else 1) * (1. if w[3] or w[0] + w[1] else .5), (2 if w[2] else 1) if w[0] + w[1] == 1 else 0.] for w in P]).T
        dec = np.log10(5e17 / m)
        z = linprog(np.zeros(len(P)), A_eq=b, b_eq=need, bounds=[(0, kinds[w] * dec) for w in P], method="highs")
        lim = [linprog(sg * np.array([w == v for w in P], float), A_eq=b, b_eq=need, bounds=[(0, kinds[w] * dec) for w in P], method="highs") for v in P for sg in (1, -1)] if z.status == 0 else []
        print("   gravitino", m, "GeV: ceiling of 1/alpha", round(f, 1), "; decades x coefficient asked (Y, weak, colour)", need.round(1).tolist(), "; room:", z.status == 0, {P[i // 2]: (round(lim[i].fun, 1), round(-lim[i + 1].fun, 1)) for i in range(0, len(lim), 2)}, "hidden index", idx)


def doublets(*o):
    """do the fields of the first-order top and of the first-order masses form doublets of a gauge SU(2)?  and the shortest longer masses of the extra Q and u (charges, and a whole number of at least one unit of H momentum in every plane)"""
    x = look(tuple(map(int, o)), classes())[1]
    X, lab, sm, g = x["X"], x["lab"], x["sm"], x["g"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    y = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    at = lambda *w: np.flatnonzero((y == w).all(1))                            # noqa: E731
    H, K = np.array([z[2] for z in lab]), np.array([z[3] for z in lab])
    N = np.flatnonzero(x["N"])
    N = N[flat(X[N], X.sum(0))]
    key = lambda Z: [r.tobytes() for r in np.round(Z * 72).astype(np.int32)]       # noqa: E731
    root = set(key(g))
    root_of = lambda a, b: key((X[a] - X[b])[None])[0] in root                 # noqa: E731
    Q, u, h, Qb, ub = at(1, 0, 1, 1), at(-1, 0, 0, -4), at(0, 0, -1, 3), at(-1, 0, -1, -1), at(1, 0, 0, 4)
    show = lambda i: (int(i), lab[i][0], lab[i][1], tuple(np.round(H[i] * 6).astype(int).tolist()))      # noqa: E731
    print("place", *o, "; (field, sector a, line b, 6 x H)")
    ok = lambda i, j, k: abs(X[i] + X[j] + X[k]).max() < 1e-4 and abs(H[i] + H[j] + H[k] - 1).max() < 1e-2 and abs(K[i] + K[j] + K[k]).max() < 1e-2      # noqa: E731
    top = [(int(i), int(j), int(k)) for i in Q for j in u for k in h if ok(i, j, k)]
    mass = {n: [(int(i), int(j), int(k)) for i in A for j in B for k in N if ok(i, j, k)] for n, A, B in (("Q", Q, Qb), ("u", u, ub))}
    used = sorted({i for z in top + mass["Q"] + mass["u"] for i in z})
    print("   top", top, "masses", mass)
    print("   joined by a gauge boson:", [(a, b) for a, b in itertools.combinations(used, 2) if root_of(a, b)])
    one = {}
    for n in N:
        one.setdefault(key(X[n][None])[0], []).append(n)
    def longer(i, j):
        need = -X[i] - X[j]
        h0 = H[i] + H[j]
        good = lambda z: bool((abs(z - np.round(z)) < 1e-2).all() and (z > .5).all())      # noqa: E731
        r = [(int(n),) for n in one.get(key(need[None])[0], []) if good(h0 + H[n])]
        if r:
            return 1, r
        r = {tuple(sorted((int(a), int(b)))) for a, k in zip(N, key(need - X[N]), strict=True) for b in one.get(k, []) if good(h0 + H[a] + H[b])}
        if r:
            return 2, sorted(r)
        r = set()
        for a in N:
            for b, k in zip(N, key(need - X[a] - X[N]), strict=True):
                for c in one.get(k, []):
                    if a <= b <= c and good(h0 + H[a] + H[b] + H[c]):
                        r.add((int(a), int(b), int(c)))
        return (3, sorted(r)) if r else (None, [])
    for n, A, B in (("Q", Q, Qb), ("u", u, ub)):
        for j in B:
            print("   extra", n, "of the other hand", show(j))
            for i in A:
                m, r = longer(i, j)
                print("       with", show(i), "least values", m, "products", len(r), r[:6])


def integers(X):
    """whole coordinates of the charges in a basis of the lattice they span (exact, by reduction of the rows)"""
    from cypari2 import Pari
    pari = Pari()
    P = np.linalg.svd(X, full_matrices=False)[2][:int(np.linalg.matrix_rank(X, tol=1e-6))]
    ind, r = [], 0                                                 # rows that span the space
    for i in range(len(X)):
        if np.linalg.matrix_rank(X[ind + [i]], tol=1e-6) > r:
            ind.append(i)
            r += 1
    co = X @ P.T @ np.linalg.inv(X[ind] @ P.T)
    den = next(d for d in range(1, 2000) if abs(co * d - np.round(co * d)).max() < 1e-5)
    Z = np.round(co * den).astype(int)
    U = np.unique(Z, axis=0)
    m = pari.matrix(len(U), r, [int(v) for v in U.ravel()]).mattranspose()
    n = m.mathnf()
    h = np.array([[int(n[i, j]) for i in range(r)] for j in range(r)])          # rows: the basis
    c = np.round(Z @ np.linalg.inv(h)).astype(int)
    assert (c @ h == Z).all()
    return c


def strict(z, y, c, P, at):
    """can every extra pair, and every hidden octet, be paid by a product of even neutral fields: whole combination of their charges, and no negative powers?"""
    from cypari2 import Pari
    from scipy.optimize import linear_sum_assignment, linprog
    pari, X = Pari(), z["X"]
    N = np.flatnonzero(z["N"])
    N = N[flat(X[N], X.sum(0))]
    S = c[N]
    m = pari.matrix(len(S), S.shape[1], [int(v) for v in S.ravel()]).mattranspose()
    n = m.mathnf()
    B = np.array([[int(n[i, j]) for i in range(S.shape[1])] for j in range(int(pari.matsize(n)[1]))])     # rows: basis of the charges of the even fields
    pinv, memo = np.linalg.pinv(B.astype(float)), {}
    def pays(v):
        k = tuple(v.tolist())
        if k not in memo:
            a = v @ pinv
            r = np.round(a)
            memo[k] = bool(abs(a - r).max() < 1e-6 and (r @ B == v).all()) and (not v.any() or linprog(np.ones(len(S)), A_eq=S.T, b_eq=-v, method="highs").status == 0)
        return memo[k]
    bad = {}
    for w in sorted({tuple(q) for q in y.tolist()}):
        bar = tuple(-q + 0. for q in w)
        if w >= bar and w != bar or w == (0, 0, 0, 0):
            continue
        A, D = at(*w), at(*bar)
        if len(A) and len(D):
            M = np.array([[P[i] == P[j] and pays(c[i] + c[j]) for j in D] for i in A]) * 1.
            i, j = linear_sum_assignment(-M)
            got = int(M[i, j].sum())
            if got < min(len(A), len(D)):
                bad[tuple(int(q) for q in w)] = min(len(A), len(D)) - got
    r = z["root"]
    hid = np.flatnonzero((abs(X @ r.T) > 1e-6).any(1))
    M = np.array([[P[i] == P[j] and pays(c[i] + c[j]) for j in hid] for i in hid]) * 1.
    i, j = linear_sum_assignment(-M)
    val = linprog(np.ones(len(N)), A_eq=X[N].T, b_eq=-X.sum(0) / 12, method="highs")
    return bad, f"{int(M[i, j].sum())} of {len(hid)}", round(float(val.fun), 2), len(N)


def parity(*o, higgs=None, only=None):
    """matter parities (a sign for each charge) of one place: every Q and u odd, the top Higgs even, three net odd d, L and e, none even; what they leave on"""
    x = look(tuple(map(int, o)), classes())[1]
    X, lab, sm = x["X"], x["lab"], x["sm"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    y = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    at = lambda *w: np.flatnonzero((y == w).all(1))                            # noqa: E731
    whole = integers(X)
    c, tight = whole % 2, C()
    r = c.shape[1]
    H, K = np.array([z[2] for z in lab]), np.array([z[3] for z in lab])
    ok = lambda i, j, k: abs(X[i] + X[j] + X[k]).max() < 1e-4 and abs(H[i] + H[j] + H[k] - 1).max() < 1e-2 and abs(K[i] + K[j] + K[k]).max() < 1e-2      # noqa: E731
    Q, u, h, d, L_, e = at(1, 0, 1, 1), at(-1, 0, 0, -4), at(0, 0, -1, 3), at(-1, 0, 0, 2), at(0, 0, 1, -3), at(0, 0, 0, 6)
    Qb, ub, db, Lb, eb = at(-1, 0, -1, -1), at(1, 0, 0, 4), at(1, 0, 0, -2), at(0, 0, -1, 3), at(0, 0, 0, -6)
    top = [(i, j, k) for i in Q for j in u for k in h if ok(i, j, k)]
    N = np.flatnonzero(x["N"])
    used = sorted({k for n, A, B in (("Q", Q, Qb), ("u", u, ub)) for i in A for j in B for k in N if ok(i, j, k)})
    if higgs is not None:
        top = [z for z in top if (lab[z[2]][0] == 0 if higgs == "unturned" else z[2] == sorted({q[2] for q in top})[higgs])]
    v = ((np.arange(2**r)[:, None] >> np.arange(r)) & 1).astype(np.uint8)       # every sign rule
    odd = lambda i: (v @ c[i].astype(np.uint8)) & 1                        # noqa: E731
    keep = np.ones(len(v), bool)
    for rows, want in (([*Q, *u, *Qb, *ub], 1), ([k for _, _, k in top] + used, 0)):
        for i in rows:
            f = odd(i) == want
            keep, v = keep[f], v[f]
    n = [len(v)]
    net = lambda A, B: (sum(odd(i).astype(int) for i in A) - sum(odd(i).astype(int) for i in B))      # noqa: E731
    f = (net(d, db) == 3) & (net(L_, Lb) == 3) & (net(e, eb) == 3)
    v = v[f]
    n.append(len(v))
    print("place", *o, "rank", r, "; sign rules with Q, u odd and the top Higgs even", n[0], "; with three odd d, L, e", n[1], flush=True)
    # rules that differ only on fields that are neither neutral nor pairs give the same answer: one of each kind of even neutral set
    even = np.array([odd(i) for i in N]).T
    _, first = np.unique(even, axis=0, return_index=True)
    size = (even[first] == 0).sum(1)
    order = first[np.argsort(-size, kind="stable")]                # most even neutral fields first
    print("   different sets of even neutral fields", len(order), "; their sizes", sorted(size.tolist(), reverse=True)[:12], flush=True)
    res, best, t0 = C(), None, time.time()
    if only:
        return None, v[order[0]]
    for w in v[order]:
        if time.time() - t0 > float(os.environ.get("LIMIT", "60")):
            print("   STOPPED after", sum(res.values()))
            break
        P = (c @ w) % 2
        z = dict(x, N=x["N"] & (P == 0), o=o)
        if flat(X[np.flatnonzero(z["N"])], X.sum(0)) is None:
            res["D = 0 impossible with the even fields"] += 1
            continue
        # pairs must join fields of the same sign: judge on each sign apart
        j = judge(z)
        bad = {k: q for k, q in j["light"].items()}
        res["D = 0", "forces left beyond ours and the hidden one: " + str(14 - j["rank"]), "without mass " + str({tuple(int(a) for a in k): q for k, q in bad.items()})] += 1
        got = strict(z, y, whole, P, at)
        if not got[0] and not sum(q for (f, b), q in tight.items() if b == str(got)):
            Hd = lambda A: [int(i) for i in A if lab[i][0] == 0]                # noqa: E731
            print("   passes: even neutral fields", np.flatnonzero(z["N"]).tolist(), "| first-order terms by parity (total sign 0 = allowed): u d d", dict(C(int(P[i] ^ P[q] ^ P[k]) for i in u for q, k in itertools.combinations(at(1, -1, 0, 2).tolist() + at(0, 1, 0, 2).tolist() + at(-1, 0, 0, 2).tolist(), 2) if ok(i, q, k))), "unturned Hu, Hd parity", [int(P[i]) for i in Hd(h)], [int(P[i]) for i in Hd(at(0, 0, -1, -3))], flush=True)
        if best is None or (14 - j["rank"], len(bad)) < best[0]:
            best = ((14 - j["rank"], len(bad)), w, int(z["N"].sum()), j["on"], j["values"])
        tight[14 - j["rank"], str(got)] += 1
    for k, q in res.most_common(8):
        print("   ", q, k)
    print("   strict test, (forces left beyond ours and the hidden one; what stays without mass, hidden components paid, values asked, even fields on): sets")
    for k, q in sorted(tight.items(), key=str):
        print("     ", q, *k)
    if best:
        print("   best", best[0], "even neutral", best[2], "on", best[3])
    return best


def leftover(*o):
    """the U(1) that the largest sets of even neutral fields leave besides ours and the hidden force: what feels it"""
    x = look(tuple(map(int, o)), classes())[1]
    X, sm = x["X"], x["sm"]
    s = 1 if any(tuple(w) == (0, 0, 0, 6) for w in x["left"]) else -1
    y = np.round(s * np.c_[X @ sm[:2].T, X @ sm[2], 6 * X @ sm[3]], 3) + 0.
    b = parity(*o, only=1)
    P = (integers(X) @ b[1]) % 2
    N = np.flatnonzero(x["N"] & (P == 0))
    N = N[flat(X[N], X.sum(0))]
    keep = np.vstack([X[N], sm, blocks_of(x["root"], x["g"])])
    full_ = np.linalg.svd(X, full_matrices=False)[2][:22]
    R = np.linalg.svd(keep @ full_.T)
    r = int((R[1] > 1e-6).sum())
    v = R[2][r:] @ full_
    print("   directions left", len(v), "; anomaly of each", (v @ X.sum(0)).round(6).tolist())
    z = X @ v[0]
    z = z / min(abs(q) for q in z if abs(q) > 1e-6)
    print("   charges (smallest = 1): kind, sign of the parity, sector: {charge: how many}")
    names = dict(Q=(1, 0, 1, 1), u=(-1, 0, 0, -4), d=(-1, 0, 0, 2), L=(0, 0, 1, -3), Hu=(0, 0, 1, 3), e=(0, 0, 0, 6), neutral=(0, 0, 0, 0), half=(0, 0, 0, 3), Qbar=(-1, 0, -1, -1), ubar=(1, 0, 0, 4), dbar=(1, 0, 0, -2), ebar=(0, 0, 0, -6))
    for n, w in names.items():
        i = np.flatnonzero((y == w).all(1) & (~(abs(X @ blocks_of(x["root"], x["g"]).T) > 1e-6).any(1)))
        print("     ", n, {q: dict(sorted(C(np.round(z[[k for k in i if P[k] == q]], 2).tolist()).items())) for q in (0, 1)})


def blocks_of(root, g):
    return next(b for b in blocks(g) if (abs(b - root).max(1) < 1e-6).any())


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
    {"list": lines, "count": count, "rules": rules, "exam": exam, "onetop": onetop, "sheet": sheet, "bottom": bottom, "dterm": dterm, "bare": bare, "design": design, "doublets": doublets, "parity": parity, "parity0": lambda *o: parity(*o, higgs="unturned"), "leftover": leftover, "parity1": lambda *o: [parity(*o, higgs=n) for n in (0, 1)], "nolines": nolines, "bosons": bosons, "total": total}[sys.argv[1]](*sys.argv[2:])
    print(round(time.time() - t0), "s")
