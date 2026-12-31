# ruff: noqa: E501, E741
"""build-turn123: strings with the turn (1,2,3)/6 on the right alone, left lattice E8 + E8 + D4 + A2 (R17939, R18010-R18019, R18070-R18079)

Narain lattice {(p; k)}: p in E8 + E8 + (D4 + A2)*, k in (D4 + A2)*, same class.  The right turn is the Coxeter turn of D4 (1/6, 1/2) and of A2 (1/3); it is written as the
shift x = (rho/6, rho/3), and s = (0, 1/6, 1/3, -1/2) on the right fermions.  V = (v; x, s), 6v in the root lattice, 6 V^2 / 2 whole.  D4 of the left stays whole: v there is 0 or the vector class.
Sector a: p in L* + a v, p^2 = 2, p.v - k.x - r.s - a V^2 / 2 whole.  With a line W (3W a root vector of E8 + E8 + A2) as in build_line3.py.
check       : right side by sector, supersymmetry, anomalies of some strings
line I,J,D,M COMMAND ... : the commands of build_line3.py (list, count, rules, exam, sheet, ...) for one of these strings
mothers OUT : every v: net families of the SU(5), SO(10) or E6 of the first E8
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_turn123.py mothers OUT.pkl
"""
import collections
import functools
import itertools
import pickle
import sys
import time

import numpy as np

C = collections.Counter
S_ = np.array([0, 1 / 6, 1 / 3, -1 / 2])
CAP = {"E8": 6., "D4": 6., "A2": 5.}


def e8():
    e = np.eye(8)
    return np.array([(e[0] + e[7] - e[1:7].sum(0)) / 2, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(6)])


SIMPLE = {"E8": e8(), "D4": np.array([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1.]]), "A2": np.array([[1, -1, 0], [0, 1, -1.]])}
REPS = {"E8": np.zeros((1, 8)), "D4": np.array([[0, 0, 0, 0], [1, 0, 0, 0], [.5, .5, .5, .5], [.5, .5, .5, -.5]]), "A2": np.array([[0, 0, 0], [2, -1, -1], [1, 1, -2]]) / 3}


@functools.lru_cache(None)
def vecs(t):
    """vectors of the root lattice up to the norm needed"""
    if t == "E8":
        z = np.array([x for x in itertools.product((-2, -1, 0, 1, 2), repeat=8) if sum(y * y for y in x) <= 6 and sum(x) % 2 == 0], float)
        h = np.array([x for x in itertools.product((-1.5, -.5, .5, 1.5), repeat=8) if sum(y * y for y in x) <= 6 and sum(x) % 2 == 0], float)
        return np.vstack([z, h])
    if t == "D4":
        return np.array([x for x in itertools.product((-2, -1, 0, 1, 2), repeat=4) if sum(y * y for y in x) <= 6 and sum(x) % 2 == 0], float)
    return np.array([a * SIMPLE["A2"][0] + b * SIMPLE["A2"][1] for a in range(-4, 5) for b in range(-4, 5) if 2 * (a * a + b * b - a * b) <= 6.1])


@functools.lru_cache(None)
def comp(t):
    x, s = vecs(t), SIMPLE[t]
    r = x[abs((x * x).sum(1) - 2) < 1e-9]
    w = np.linalg.pinv(s).T
    m = np.round(r @ w.T).astype(int)
    m = m[m.sum(1).argmax()]
    lab = [(a, np.array(a) @ w / 6) for a in itertools.product(*[range(6 // k + 1) for k in m]) if np.dot(a, m) <= 6]
    lab = [(a, v) for a, v in lab if abs(6 * v @ w.T - np.round(6 * v @ w.T)).max() < 1e-6]             # 6v in the root lattice
    return r, w, lab


def near(t, g, s, top=2.):
    """vectors of class g + s with norm at most top"""
    B = vecs(t)
    s = s + REPS[t][g]
    r = np.vstack([comp(t)[0], np.zeros((1, len(s)))])
    while True:
        y = r + s
        y = y[(y * y).sum(1).argmin()]
        if y @ y > s @ s - 1e-9:
            break
        s = y
    x = B + s
    return x[(x * x).sum(1) < top + 1e-6]


@functools.lru_cache(None)
def right():
    """RIGHT[a] = [((class of D4, class of A2), k, r, boson, phase -k.x - r.s)] with E_R = 0; asserts that no state of the right side below zero survives a lift by itself"""
    x4, x2 = comp("D4")[1].sum(0) / 6, comp("A2")[1].sum(0) / 3
    assert abs(x4 @ x4 + x2 @ x2 - 22 / 36) < 1e-9
    out = []
    F = np.array(list(itertools.product(range(-3, 4), repeat=4)), float)
    for a in range(6):
        rows = []
        for b in (True, False):
            r = F + (0 if b else .5)
            r = r[np.round(r.sum(1)).astype(int) % 2 == (1 if b else 0)] + a * S_                         # vector and spinor class
            r = r[(r * r).sum(1) < 1 + 1e-6]
            for g4, g2 in itertools.product(range(4), range(3)):
                K = [np.r_[p, q] for p in near("D4", g4, a * x4, 1.) for q in near("A2", g2, a * x2, 1.)]
                for k, y in itertools.product(K, r):
                    if abs(k @ k + y @ y - 1) < 1e-6:
                        rows.append(((g4, g2), k, y, b, -(k @ np.r_[x4, x2]) - y @ S_))
        out.append(rows)
    return out


def hand():
    """RC[a] = {(class, phase in 1/36): copies} for the left-handed chiral fields; and the full rows"""
    fl, RC, rows = np.array([-.5, .5, .5, .5]), [], []
    for a, R in enumerate(right()):
        z = []
        for g, k, r, b, ph in R:
            if b or r[0] < 0:
                continue
            h = r + fl
            if a == 0 and h[1:].sum() > 2.9:
                continue
            z.append((g, round(36 * ph) % 36, h[1:], k))
        rows.append(z)
        RC.append(C((g, p) for g, p, _, _ in z))
    return RC, rows


def table(t, g, a, v):
    """keys (norm x 18, p.v x 36) of the vectors of one block in sector a"""
    x = near(t, g, a * v)
    return x, np.round(18 * (x * x).sum(1)).astype(int) * 36 + np.round(36 * x @ v).astype(int) % 36


def conv(p, q):
    """histogram over (norm, phase) of the sum of two blocks, norm at most 2"""
    out = np.zeros((37, 36))
    for n, m in np.argwhere(p):
        for n2, m2 in np.argwhere(q[:37 - n]):
            out[n + n2, (m + m2) % 36] += p[n, m] * q[n2, m2]
    return out


def hist(keys):
    return np.bincount(keys, minlength=37 * 36)[:37 * 36].reshape(37, 36).astype(float)


def V2_of(vs):
    return sum(float(v @ v) for v in vs) - 1.


def blocks(R):
    left, out, G = set(range(len(R))), [], abs(R @ R.T) > 1e-6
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


def base(R):
    f = R @ np.random.default_rng(1).normal(size=R.shape[1])
    P, f = R[f > 0], f[f > 0]
    return P[~((abs(P @ P.T - 1) < .01) & (f[None] < f[:, None])).any(1)]


def sample(R):
    """for a block SU(5), SO(10) or E6: a chain a-b-c-d of SU(5) roots inside it, so that ten and five are read by Dynkin labels"""
    s = base(R)
    A = (s @ s.T < -.5)
    n = len(s)
    ch = []

    def grow(c):
        if len(c) == 4:
            ch.append(c)
            return
        for j in range(n):
            if j not in c and A[c[-1], j] and not any(A[i, j] for i in c[:-1]):
                grow([*c, j])
    for i in range(n):
        grow([i])
    return s[ch[0]]


def visible(v):
    """blocks SU(5), SO(10), E6 of the first E8 that v leaves"""
    r = comp("E8")[0]
    g = r[abs(r @ v - np.round(r @ v)) < 1e-6]
    return [b for b in blocks(g) if (len(b), np.linalg.matrix_rank(b, tol=1e-6)) in ((20, 4), (40, 5), (72, 6))]


def mothers(path):
    t0, (RC, _) = time.time(), hand()
    A, B = comp("E8")[2], comp("A2")[2]
    D = [np.zeros(4), np.array([1., 0, 0, 0])]
    # third part: D4 + A2, by class and sector
    T3 = {}
    for d, v4 in enumerate(D):
        for m, (_, v2) in enumerate(B):
            for a in range(6):
                for g in {g for g, _ in RC[a]}:
                    T3[d, m, a, g] = conv(hist(table("D4", g[0], a, v4)[1]), hist(table("A2", g[1], a, v2)[1]))
    T2 = {(j, a): hist(table("E8", 0, a, v)[1]) for j, (_, v) in enumerate(A) for a in range(6)}
    F = []
    for i, (_, v) in enumerate(A):
        for b in visible(v):
            s = sample(b)
            for a in range(6):
                x, k = table("E8", 0, a, v)
                q = np.round(x @ s.T).astype(int)
                ten = (q == (0, 1, 0, 0)).all(1) * 1 - (q == (0, 0, 1, 0)).all(1)
                five = (q == (0, 0, 0, 1)).all(1) * 1 - (q == (1, 0, 0, 0)).all(1)
                F.append((i, len(b), a, *[np.bincount(k, w, minlength=37 * 36)[:37 * 36].reshape(37, 36) for w in (ten, five)]))
    print("shifts", len(A), 2 * len(B), "; visible blocks", len(F) // 6, round(time.time() - t0), "s", flush=True)
    key = lambda i, j, d, m: 3 * (V2_of([A[i][1], A[j][1], D[d], B[m][1]]))    # noqa: E731
    out, H = [], {}
    P = np.arange(36)
    for n in range(0, len(F), 6):
        i, size = F[n][:2]
        for j, d, m in itertools.product(range(len(A)), range(2), range(len(B))):
            z = key(i, j, d, m)
            if abs(z - round(z)) > 1e-6:
                continue
            V2, net, by = z / 3, np.zeros(2), []
            for a in range(6):
                one = np.zeros(2)
                for (g, ph), mult in RC[a].items():
                    if (j, d, m, a, g) not in H:
                        H[j, d, m, a, g] = conv(T2[j, a], T3[d, m, a, g])
                    h = H[j, d, m, a, g]
                    need = (round(18 * a * V2) - ph - P) % 36            # phase the rest must have for each phase of the first block
                    G = h[::-1][:, need]                                 # norm 36 - n, that phase
                    one += [mult * (F[n + a][3] * G).sum(), mult * (F[n + a][4] * G).sum()]
                net += one
                by.append(tuple(np.round(one).astype(int).tolist()))
            out.append((i, j, d, m, size, tuple(np.round(net).astype(int).tolist()), by))
        if time.time() - t0 > 540:
            print("STOPPED at block", n // 6, "of", len(F) // 6)
            break
    pickle.dump(out, open(path, "wb"))
    print("strings x blocks", len(out), round(time.time() - t0), "s; (ten, five-bar) differ in", sum(o[5][0] != o[5][1] for o in out))
    print("roots of the block, families:", sorted(C((o[4], abs(o[5][0])) for o in out).items()))


def patch():
    """gives build_line3.py (import it after this, with THIRD=D4A2) the third block D4 + A2 and the right side of this turn"""
    import nosusy_e6_engine as NE
    import sixth_susy_engine as SS
    comp0, lat0 = NE.comp, NE.lattice

    @functools.lru_cache(None)
    def lattice(t, g):
        if t != "D4A2":
            return lat0(t, g)
        c = lambda t: vecs(t)                                              # noqa: E731
        x, y = c("D4") + REPS["D4"][g // 3], c("A2") + REPS["A2"][g % 3]
        i, j = np.nonzero((x * x).sum(1)[:, None] + (y * y).sum(1)[None] < 7.3)
        return np.hstack([x[i], y[j], np.zeros((len(i), 2))])

    @functools.lru_cache(None)
    def comp2(t):
        if t != "D4A2":
            return comp0(t)
        z = lambda a, b: np.hstack([a, np.zeros((len(a), 5))]) if b == 0 else np.hstack([np.zeros((len(a), 4)), a, np.zeros((len(a), 2))])     # noqa: E731
        s = np.vstack([z(SIMPLE["D4"], 0), z(SIMPLE["A2"], 1)])
        lab = [((d, *a), np.r_[d, 0, 0, 0, v, 0, 0], 0) for d in (0, 1) for a, v in comp("A2")[2]]
        return np.vstack([z(comp("D4")[0], 0), z(comp("A2")[0], 1)]), s, None, np.linalg.pinv(s).T, lab
    NE.comp, NE.lattice = comp2, lattice
    SS.RIGHT = [[(3 * g[0] + g[1], np.r_[k, 0.], r, b, 0., ph) for g, k, r, b, ph in R] for R in right()]
    SS.ST.x, SS.ST.s = np.r_[comp("D4")[1].sum(0) / 6, comp("A2")[1].sum(0) / 3], S_


def index(i, j, d, m):
    """my shifts of the two E8 as indices of nosusy_e6_engine (other coordinates): same phases of the 240 roots and same norm"""
    import nosusy_e6_engine as NE
    f = lambda r, v: (round(float(v @ v), 6), tuple(np.bincount(np.round(6 * (r @ v)).astype(int) % 6, minlength=6)))    # noqa: E731
    r, mine, r2, their = comp("E8")[0], comp("E8")[2], NE.comp("E8")[0], NE.comp("E8")[4]
    k = [f(r2, x[1]) for x in their]
    z = [f(r, mine[q][1]) for q in (i, j)]
    assert all(k.count(q) == 1 for q in z), [k.count(q) for q in z]
    return k.index(z[0]), k.index(z[1]), 10 * d + m


def check():
    RC, rows = hand()
    for a in range(6):
        print("sector", a, "left-handed fields: (class, phase x 36): copies", dict(RC[a]), "H", C(tuple(np.round(6 * h).astype(int).tolist()) for *_, h, _ in rows[a]))


if __name__ == "__main__":
    if sys.argv[1] == "line":                                              # line MOTHER command ...: the commands of build_line3.py for this lattice
        import os
        import runpy
        patch()
        z = index(*map(int, sys.argv[2].split(",")))
        os.environ.update(THIRD="D4A2", MOTHER=",".join(map(str, z)))
        sys.argv = ["build_line3.py", *sys.argv[3:]]
        runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "build_line3.py"), run_name="__main__")
    else:
        {"check": check, "mothers": mothers}[sys.argv[1]](*sys.argv[2:])
