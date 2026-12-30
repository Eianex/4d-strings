# ruff: noqa: E501, E741, B023, B905
r"""CORE-51: only our forces?  M50 with three Wilson lines of order 3, and the one-line strings that core-m53 did not look at  (report core-triple.md, R11700 to R11719)

  lines    complete list of three lines (A, B, C) with the 27 fixed points at zero or above: every two-line class of core_m50.py times every C (4 minutes)
  classes  those with SU(3) and SU(2) as factors, in classes by a label that no change of basis, of base point or Weyl reflection moves; 12 of each class compared by their full spectrum
  blocked  test that does not choose Y: a commuting charge without anomaly that no scalar without colour and weak force feels, and that acts on the net quarks; one, two and three lines
  five     every hypercharge with k_Y <= 5/3 (search of core_hyper.py, Y also inside hidden forces) in the three-line strings
  big      the same with colour and weak force anywhere inside the larger forces, three lines
  hidden   readings of core_hyper.py with k_Y <= 5/3 and Y partly inside hidden forces: extra charges left with every neutral scalar on, and with those of D = 0 only
  best     the string kept (one line, class 2)
  mass     its first-order masses, field by field
  store    lines of the 17 + 7 three-line classes and of the string kept in data/core_triple.json
  second   its spectrum again with the program of core_m53.py (whole numbers, vacuum phases fixed by the anomalies)
Needs /tmp/core-m50/{one,two_out}.json (core_m50.py one, two); `hidden` needs /tmp/core-hyper/scan_1.6667_hid.pkl (core_hyper.py scan 5/3 hid).  Intermediate files in /tmp/core-triple.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_triple.py lines | classes | blocked | five | big | hidden | best | mass | second | store
"""
import hashlib
import itertools
import json
import os
import pickle
import sys
import time
from collections import Counter, defaultdict

import core_hyper as H
import core_m50 as M
import numpy as np
from scipy.optimize import linprog

TOL = 1e-6
W = "/tmp/core-triple/"
os.makedirs(W, exist_ok=True)
R8, R16, B8, X = M.R8, M.R16, M.B8, M.X
ALL = np.array(list(itertools.product(range(3), repeat=8)))[:, ::-1]
PW, G8 = 3**np.arange(8), np.round(B8 @ B8.T).astype(int)
VEC = ALL @ B8
rank = lambda A: int(np.linalg.matrix_rank(A, 1e-4)) if len(A) else 0  # noqa: E731


# ---------------------------------------------------------------- the list
def table():
    """36 |k X + vec/3|^2 of the shortest vector of the class modulo E8"""
    def red(y):
        y = y.copy()
        while True:
            m = y @ R8.T
            i = m.argmax(1)
            k = m[np.arange(len(y)), i] > 1 + 1e-9
            if not k.any():
                return y
            y[k] -= R8[i[k]]
    return {k: np.round(36 * (red(k * X + VEC / 3)**2).sum(1)).astype(int) for k in (1, 2)}


def lines():
    tab, t0 = table(), time.time()
    q, p = np.round((VEC**2).sum(1) / 2).astype(int) % 3, np.round(VEC @ (-6 * X)).astype(int) % 3
    neg = np.array([sum((-(x // 3**j) % 3) * 3**j for j in range(4)) for x in range(81)])
    two, _, _ = M.second_lines()
    out, tot = [], 0
    for A, B in two:
        a, b = M.coords(3 * A) % 3, M.coords(3 * B) % 3
        # level matching of C, and products with V, A and B: four equations modulo 3, solved block by block
        key = [q + 3 * p + 9 * (ALL @ G8 @ a[i] % 3) + 27 * (ALL @ G8 @ b[i] % 3) for i in (0, 1)]
        bucket = [np.flatnonzero(key[1] == x) for x in range(81)]
        r = np.concatenate([np.full(len(bucket[neg[k]]), i) for i, k in enumerate(key[0])])
        c = np.concatenate([bucket[neg[k]] for k in key[0]])
        for m, n, l, k in itertools.product((1, 2), range(3), range(3), (1, 2)):
            T = [tab[k][(k * (m * ALL + n * a[i] + l * b[i]) % 3) @ PW] for i in (0, 1)]
            g = T[0][r] + T[1][c] >= 48
            r, c = r[g], c[g]
        best = None                                                             # modulo A, B and sign
        for s, n, l in itertools.product((1, 2), range(3), range(3)):
            x = ((s * ALL[r] + n * a[0] + l * b[0]) % 3) @ PW * 6561 + ((s * ALL[c] + n * a[1] + l * b[1]) % 3) @ PW
            best = x if best is None else np.minimum(best, x)
        best = np.unique(best)
        best = best[best > 0]
        tot += len(best)
        out.append((A, B, best))
    print("two-line classes", len(two), "; triples (A, B; C modulo A, B and sign)", tot, round(time.time() - t0), "s")
    count, keep, large = Counter(), [], []
    for A, B, best in out:
        ok = M.whole(R16 @ M.V.ravel()) & M.whole(R16 @ A.ravel()) & M.whole(R16 @ B.ravel())
        R, C = R16[ok], np.c_[VEC[best // 6561], VEC[best % 6561]] / 3
        u, inv = np.unique(M.whole(C @ R.T), axis=0, return_inverse=True)
        f = [M.names(R[x]) for x in u]
        for i, k in enumerate(inv.ravel()):
            count[f[k]] += 1
            if M.split_ok(f[k]):
                keep.append((A, B, C[i].reshape(2, 8)))
            elif subsystems(R[u[k]]):
                large.append((A, B, C[i].reshape(2, 8)))
    print("forces:", dict(count.most_common()))
    print("with SU(3) and SU(2) as factors:", len(keep), "; with SU(3) x SU(2) only inside larger ones:", len(large))
    pickle.dump(dict(keep=keep, large=large), open(W + "list.pkl", "wb"))


def subsystems(R):
    """all SU(3) (two simple roots) and SU(2) orthogonal to it inside a root system"""
    G, out = np.round(R @ R.T).astype(int), []
    seen = set()
    for i, j in zip(*np.nonzero(G == -1)):
        plane = frozenset(tuple(np.round(6 * x).astype(int)) for x in (R[i], R[j], R[i] + R[j], -R[i], -R[j], -R[i] - R[j]))
        if plane in seen:
            continue
        seen.add(plane)
        done = set()
        for k in np.flatnonzero((G[i] == 0) & (G[j] == 0)):
            a = tuple(np.round(6 * R[k]).astype(int))
            if a not in done:
                done |= {a, tuple(-x for x in a)}
                out.append((R[i], R[j], R[k]))
    return out


# ---------------------------------------------------------------- classes
N3 = np.array(list(itertools.product(range(3), repeat=3)))
ADD = np.array([[int((x + y) % 3 @ [9, 3, 1]) for y in N3] for x in N3])
DOT = N3 @ N3.T % 3
U = np.uint64
_n = (M.L8.X**2).sum(1)
SHELL = [R8, M.L8.X[np.abs(_n - 4) < TOL]]                                       # 240 + 2160 vectors of E8
PHASE = [np.round(6 * v @ X).astype(int) % 6 for v in SHELL]
MULT = np.random.default_rng(0).integers(1, 2**63, size=12, dtype=U) | U(1)


def mix(x):
    x = x.astype(U)
    x = (x ^ (x >> U(30))) * U(0xbf58476d1ce4e5b9)
    x = (x ^ (x >> U(27))) * U(0x94d049bb133111eb)
    return x ^ (x >> U(31))


def label(As):
    """numbers of vectors of the first two shells of each E8 with every set of phases under (V; A, B, C), up to a change of basis of the lines and of base point (hash)"""
    h, ks = [], []
    for e in (0, 1):
        t = np.zeros((2, 27, 6), int)
        for q, v in enumerate(SHELL):
            ch = np.round(3 * np.stack([v @ a[e] for a in As], 1)).astype(int) % 3
            np.add.at(t[q], (ch @ [9, 3, 1], PHASE[q]), 1)
        h.append(np.concatenate(list(t), 1))
    with np.errstate(over="ignore"):
        for b in range(27):
            idx = (np.arange(6)[None] - 2 * DOT[b][:, None]) % 6
            cs = [mix((np.concatenate([np.take_along_axis(t[:, :6], idx, 1), np.take_along_axis(t[:, 6:], idx, 1)], 1).astype(U) * MULT).sum(1, dtype=U)) for t in h]
            c = mix(mix(cs[0]) + mix(cs[1]) ^ mix(mix(cs[0] ^ U(77)) * mix(cs[1] ^ U(77))))
            for _ in range(3):
                c = mix(c * U(3) + mix(c[None, :] * U(0x9e3779b97f4a7c15) + c[ADD] * U(0xc2b2ae3d27d4eb4f)).sum(1, dtype=U))
            ks.append(int(mix(c).sum(dtype=U)))
    return tuple(sorted(ks))


def string(As, kind="three"):
    st = M.spectrum(As)
    vec, fer, sca = M.split(st)
    assert M.anomaly(fer)[0] < TOL
    return dict(kind=kind, As=As, vec=vec, fer=fer, sca=sca, sca0=[(k, r, p, m) for k, b, r, p, m, o in st if b and abs(r[0]) < TOL and not o])


def finger(s):
    """forces, numbers of states and all products between charges, as sorted lists"""
    o = [M.names(s["vec"]), sum(m for *_, m in s["fer"]), sum(m for *_, m in s["sca"])]
    for S in (s["fer"], s["sca"]):
        P, m = np.array([p for _, _, p, _ in S]), np.array([m for *_, m in S], float)
        G = np.abs(P @ P.T)
        o += [tuple(np.round(np.linalg.eigvalsh((P.T * m) @ P), 3) + 0.), tuple(sorted(Counter(np.round(G**4 @ m + 17 * G @ m, 2)).items()))]
    return o, hashlib.md5(repr(o).encode()).hexdigest()[:8]


def classes():
    L, rng, reps = pickle.load(open(W + "list.pkl", "rb")), np.random.default_rng(1), {}
    for kind in ("keep", "large"):
        D, reps[kind] = defaultdict(list), []
        for i, As in enumerate(L[kind]):
            D[label(As)].append(i)
        print(kind, "candidates", len(L[kind]), "; classes", len(D))
        for _, v in sorted(D.items(), key=lambda x: (len(x[1]), x[0])):
            f = [finger(string(L[kind][i])) for i in rng.permutation(v)[:12]]
            s = string(L[kind][v[0]])
            print("  ", f[0][0][0], "Weyl fermions", f[0][0][1], "scalars", f[0][0][2], "; copies in the list", len(v), "; different spectra among", len(f), "of them:", len({x[1] for x in f}), flush=True)
            reps[kind].append(s)
    pickle.dump(reps, open(W + "st.pkl", "wb"))


# ---------------------------------------------------------------- a test that does not choose Y
def kernel(A):
    _, sv, vt = np.linalg.svd(A)
    return vt[(sv > 1e-5).sum():]


def netquarks(s, sm):
    """[(kind, charge orthogonal to colour and weak force, net copies)]: Q = (3bar, 2), q = 3 without weak force, or the conjugate choice"""
    F, mu = np.array([p for _, _, p, _ in s["fer"]]), np.array([m for *_, m in s["fer"]])
    l, prj, out = np.round(F @ sm.T).astype(int), np.eye(16) - np.linalg.pinv(sm) @ sm, []
    for nm, a, b in (("Q", (0, 1, 1), (1, 0, 1)), ("q", (1, 0, 0), (0, 1, 0))):
        net, v = Counter(), {}
        for sg, x in ((1, a), (-1, b)):
            for i in np.flatnonzero((l == x).all(1)):
                t = tuple(np.round(sg * prj @ F[i], 4) + 0.)
                net[t] += sg * int(mu[i])
                v[t] = sg * prj @ F[i]
        out += [(nm, v[t], m) for t, m in net.items() if m]
    return out


def trace(s):
    return sum(m * p for *_, p, m in s["fer"])


def verdict(s, sm, more=False):
    """None: not three net quark doublets.  blocked: some charge without anomaly, which cannot be Y, acts on the net quarks and no scalar without colour and weak force feels it.  open: not so"""
    L = netquarks(s, sm)
    n = sum(m for k, _, m in L if k == "Q")
    if abs(n) != 3:
        return None
    P, T = np.array([p for _, _, p, _ in s["sca"]]), trace(s)
    K = kernel(np.concatenate([P[(np.abs(P @ sm.T) < TOL).all(1)], sm, T[None]]))
    own = Counter()                                                             # copies that differ only in charges that can be switched off cancel here
    for k, q, m in L:
        own[(k, *(np.round(K @ q, 4) + 0.))] += m
    L = [(k[0], np.array(k[1:]), m) for k, m in own.items() if m]
    v = np.array([q for _, q, _ in L]).reshape(len(L), -1)
    r = rank(v) if len(K) else 0
    pat = ""
    if r == 1:
        x = v @ np.linalg.svd(v)[2][0]
        q = [y for y, l in zip(x, L) if l[0] == "Q"][0]
        x, net = x / (q if abs(q) > 1e-4 else np.abs(x).max()), Counter()
        for y, l in zip(x, L):
            net[l[0], round(float(y), 2) + 0.] += int(l[2] * np.sign(n))
        pat = tuple(sorted((*k, m) for k, m in net.items() if m))
        if abs(q) < 1e-4 and pat[1][1] < 0 and -pat[1][1] == pat[2][1]:
            pat = "0 on Q, + on one kind of light antiquark, - on the other"
        elif pat == (("Q", 1., 3), ("q", -1., 6)):
            pat = "1 on Q, -1 on every light antiquark (baryon number on quarks)"
    like_y = r == 1 and pat == (("Q", 1., 3), ("q", -4., 3), ("q", 2., 3))
    res = "open" if r == 0 or like_y else "blocked"
    return (res, len(K), r, pat) if more else res


def load():
    old = W + "h_st.pkl"
    if not os.path.exists(old):
        H.W = W + "h_"
        H.prep()
    return pickle.load(open(old, "rb"))


def places(s):
    G = H.groups(s)
    for (i, (f, c)), (j, (g, w)) in itertools.product(enumerate(G), repeat=2):
        if f == "A2" and g == "A1":
            yield i, j, np.array([*c, w[0]])


def blocked():
    S = load()
    five = {(r["n"], r["colour"], r["weak"]) for r in pickle.load(open("/tmp/core-hyper/scan_1.6667_u1.pkl", "rb"))}
    c, cl, tot = Counter(), defaultdict(set), Counter()
    for n, s in enumerate(S + pickle.load(open(W + "st.pkl", "rb"))["keep"]):
        for i, j, sm in places(s):
            v = verdict(s, sm, True)
            tot[s["kind"], "three net Q" if v else "other"] += 1
            if v:
                k = s["kind"], "k_Y = 5/3 found by core-hyper" if (n, i, j) in five else "", *v
                c[k] += 1
                cl[k].add(n)
    print("places (class, colour, weak):", dict(tot))
    print("lines | verdict, charges without anomaly that no such scalar feels, how many act on net quarks, how: places, classes")
    for k, m in sorted(c.items(), key=str):
        print("  ", *k[:3], "|", *k[3:], ":", m, len(cl[k]))


def five():
    for n, s in enumerate(pickle.load(open(W + "st.pkl", "rb"))["keep"]):
        G = H.groups(s)
        for i, j, sm in places(s):
            net, L = H.level1(s, sm[:2], sm[2])
            if L:
                for hid in (False, True):
                    sol, _, ok = H.staged(H.start([*sm] + ([] if hid else [x for k, (_, h) in enumerate(G) if k not in (i, j) for x in h]), trace(s)), L, 5 / 6)
                    print("   class", n, [f for f, _ in G], "net Q", net, "; Y inside hidden forces allowed", hid, "; readings", len(sol), "k_Y", sorted({round(2 * float(z.y0 @ z.y0), 3) for z in sol})[:3], "; search complete", ok, flush=True)


def big():
    c = Counter()
    for s in pickle.load(open(W + "st.pkl", "rb"))["large"]:
        f, v = M.names(s["vec"]), Counter()
        for x in subsystems(s["vec"]):
            v[verdict(s, np.array(x))] += 1
        print("  ", f, dict(v))
        c.update(v)
    print("three lines, colour and weak force inside larger forces, places:", dict(c))


# ---------------------------------------------------------------- readings with Y partly inside hidden forces
def half(s):
    """each complex scalar once, all with the same power of the turn: these charges, not their opposites, enter D"""
    v = M.V.ravel()
    P = np.array([p for k, _, p, _ in s["sca"] if k == 2 or (k == 0 and M.whole(p @ v - 1 / 3))])
    assert 2 * len(P) == len(s["sca"])
    return P


def flat(N, T):
    """those that take part in some solution of D = 0 for every charge without anomaly: sum of c N along T, c >= 0"""
    n, Z = len(N), np.round(12 * N)
    if not n:
        return N
    t = T / max(np.abs(T).max(), 1e-9) if np.abs(T).max() > TOL else 0 * T
    a = dict(A_eq=np.c_[Z.T, np.zeros((16, n)), t[:, None]], b_eq=np.zeros(16), A_ub=np.c_[-np.eye(n), np.eye(n), np.zeros(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0, 1)] * n + [(None, None)])
    for m in ("highs-ds", "highs-ipm"):
        o = linprog(np.r_[np.zeros(n), -np.ones(n), 0], method=m, **a)
        if o.status == 0:
            return N[o.x[n:2 * n] > TOL]
    raise ValueError(o.message)


def left(s, fr, y, only_flat):
    """commuting charges without anomaly that stay, apart from Y and from the Cartan directions of hidden non-abelian forces that Y does not use"""
    sm, P = np.array([*fr, y]), half(s)
    N = np.unique(np.round(P[(np.abs(P @ sm.T) < 1e-4).all(1)], 6), axis=0).reshape(-1, 16)
    N = flat(N, trace(s)) if only_flat else N
    hid = np.array([a for a in s["vec"] if (np.abs(sm @ a) < 1e-4).all()]).reshape(-1, 16)
    return 16 - rank(np.concatenate([N, sm, hid, trace(s)[None] / 36])), N, hid


def hidden():
    S, R, memo, c, cl = load(), pickle.load(open("/tmp/core-hyper/scan_1.6667_hid.pkl", "rb")), {}, Counter(), defaultdict(set)
    for r in R:
        s, k = S[r["n"]], (r["n"], r["colour"], r["weak"])
        G = H.groups(s)
        fr = *G[k[1]][1], G[k[2]][1][0]
        if k not in memo:
            memo[k] = verdict(s, np.array(fr))
        a = left(s, fr, r["y0"], False)[0]
        assert memo[k] == "open" or a
        if a:
            c["blocked for any Y" if memo[k] == "blocked" else "some extra charge left"] += 1
            continue
        b = left(s, fr, r["y0"], True)[0]
        z = "no extra charge left", "k_Y", round(r["kY"], 4), "; left with D = 0", b
        c[z] += 1
        cl[z].add(r["n"])
    for k, m in sorted(c.items(), key=str):
        print("  ", m, "readings", k, sorted(cl[k]) if k in cl else "")


# ---------------------------------------------------------------- the string kept
Y56 = np.array([-1.5, 1.5, -1.5, -1.5, -1.5, -1.5, -1.5, 1.5, 0, 0, -2, -2, -2, 0, 0, 0]) / 6


def best():
    s = load()[2]
    G = H.groups(s)
    fr, T = (*G[1][1], G[4][1][0]), trace(s)
    print("forces", [f for f, _ in G], "; 3 x line", np.round(3 * s["As"][0], 2).tolist(), "; 6Y", (6 * Y56).tolist(), "; k_Y", 2 * Y56 @ Y56, "; T.Y", T @ Y56, "; smallest P^2 of the sign sector with winding", M.tachyon_norm(s["As"]))
    assert M.families(s["fer"], *fr, Y56)[0] == 3 and min(M.floors(M.shifts_of(s["As"])).values()) > -TOL
    tab = [M.table(s[x], *fr, Y56) for x in ("fer", "sca")]
    for nm, t in zip(("fermions", "scalars (both signs)"), tab):
        print("  ", nm, "; ".join(f"{m} x ({a[0]}{a[1]}|{a[2]})_{a[3] / 6:.3g}" for a, m in sorted(t.items())))
    print("   first-order terms up, down, electron", [sum(M.couplings(s["fer"], s["sca0"], (*fr, Y56), M.families(s["fer"], *fr, Y56)[1], *x).values()) for x in (((0, 1, 1, 1), (1, 0, 0, -4)), ((0, 1, 1, 1), (1, 0, 0, 2)), ((0, 0, 1, -3), (0, 0, 0, 6)))])
    print("   fractional fermions that first-order terms can make heavy at most, of", H.heavy(s, fr, Y56)[:2])
    for only in (False, True):
        a, N, hid = left(s, fr, Y56, only)
        free = np.array([x for x in hid if np.abs(N @ x).max() < TOL]).reshape(-1, 16)
        print("   fields", "of D = 0" if only else "all neutral", len(N), "; extra charges left", a, "; hidden forces left", M.names(free) or "none")
        if only:
            K = kernel(np.concatenate([N, *[z[None] for z in (*fr, Y56)], free, T[None]]))[0]
            rest = left(s, fr, Y56, False)[1]
            z = rest @ K
            print("   the last charge, in units where the fields that break it have -1:", sorted(Counter(np.round(z / np.abs(z).max() * np.sign(-z[np.abs(z).argmax()]), 3).tolist()).items()), "; hidden charges of those fields", np.round(rest[np.abs(z) > 1e-4] @ free.T).astype(int).tolist())
    fam, cnt, ex = {(.1667, 2, 3): 3, (.6667, 1, 3): 3, (.3333, 1, 3): 3, (.5, 2, 1): 3, (1., 1, 1): 3}, Counter(), []
    for t, w in zip(tab, (1, .25)):
        for a, m in t.items():
            cnt[round(abs(a[3]) / 6, 4), a[2] + 1, 3 if a[0] + a[1] else 1] += m * w
    for k, m in cnt.items():
        if (k[0] or k[1] > 1) and m > fam.get(k, 0):
            ex.append((*k, (m - fam.get(k, 0)) / 2))
    print("   k_Y / k_2 that the couplings admit with its own matter, masses from 1 TeV up", H.window(ex), "; from 1e10 GeV up", H.window(ex, 1e10))


def mass():
    """generic rank of fermion fermion scalar (charges, right momenta and sectors add to 0; coefficients drawn once, so upper bounds), between the states of one weight and its opposite"""
    s = load()[2]
    G = H.groups(s)
    fr = *G[1][1], G[4][1][0]
    fe = [(k, r, p, m, (*np.round(np.array(fr) @ p).astype(int).tolist(), round(6 * float(p @ Y56)))) for k, r, p, m in s["fer"]]
    for only in (False, True):
        N, sc, rng, out = {tuple(np.round(e * 12 * n).astype(int)) for n in left(s, fr, Y56, only)[1] for e in (1, -1)}, set(), np.random.default_rng(5), {}
        for k, r, p, _ in s["sca0"]:
            q = tuple(np.round(12 * p).astype(int))
            if q in N:
                sc.add((k, q, tuple(np.round(6 * r[1:]).astype(int))))
        for nm, a in (("Q", (1, 0, 1, -1)), ("L", (0, 0, 1, -3)), ("doublets of charge 1/2", (0, 0, 1, 0)), ("singlets of charge 1/2", (0, 0, 0, 3))):
            A, B = [f for f in fe if f[4] == a], [f for f in fe if f[4] == tuple(-x for x in a)]
            Z = np.array([[((-f[0] - g[0]) % 6, tuple(np.round(-12 * (f[2] + g[2])).astype(int)), tuple(np.round(-6 * (f[1][1:] + g[1][1:])).astype(int))) in sc for g in B] for f in A])
            Z = np.repeat(np.repeat(Z, [f[3] for f in A], 0), [g[3] for g in B], 1)
            out[nm] = f"{Z.shape[0]} and {Z.shape[1]} opposite, {np.linalg.matrix_rank(Z * rng.normal(size=Z.shape))} pairs heavy"
        print("   fields", "of D = 0:" if only else "all neutral:", out)


def store():
    r = pickle.load(open(W + "st.pkl", "rb"))
    f = lambda s: dict(forces=M.names(s["vec"]), three_lines=[np.round(3 * a, 2).tolist() for a in s["As"]], weyl=sum(m for *_, m in s["fer"]), scalars=sum(m for *_, m in s["sca"]) // 2)  # noqa: E731
    out = dict(conventions="three_lines = 3 x line in E8 x E8, V = (X, X) of core_one.py; scalars = complex", separate=[f(s) for s in r["keep"]], larger=[f(s) for s in r["large"]], kept=dict(one_line=np.round(3 * load()[2]["As"][0], 2).tolist(), six_Y=(6 * Y56).tolist()))
    json.dump(out, open("agents/opus-5.5-high/data/core_triple.json", "w"), separators=(",", ":"))


def second():
    import core_m53 as Z
    s = load()[2]
    assert np.abs(12 * M.V.ravel() - Z.V6).max() < 1e-9
    Z.A1 = np.round(12 * s["As"][0].ravel()).astype(int)
    Z.A2 = 0 * Z.A1
    _, _, good = Z.fix(True)
    st = Z.states()
    for nm, bos in (("fer", False), ("sca", True)):
        a, b = Counter(), Counter()
        for k, _, x, r, p, _ in st:
            if x == bos and (r[0] == 0 if bos else r[0] > 0):
                a[k, tuple(p)] += Z.mult((k,))
        for k, _, p, m in s[nm]:
            b[k, tuple(np.round(12 * p).astype(int))] += m
        print("  ", nm, sum(a.values()), sum(b.values()), "equal, sector by sector and charge by charge:", a == b)


if __name__ == "__main__":
    for c in sys.argv[1:]:
        print("---", c, flush=True)
        globals()[c]()
