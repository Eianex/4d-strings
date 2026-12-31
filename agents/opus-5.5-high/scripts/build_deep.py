# ruff: noqa: E501, E702, E703, E731, E741, B023, B905, C408
r"""build-deep: how deep can the visible block be, and which one lets the right-handed force break?  (report build-deep.md)

Same strings as build_notachyon: left E8 + E8 + E6*, two order-three shifts, s = (-1)^F exp 2 pi i d.p.  Visible block = first E8 with ANY pair of shifts and any d (build_notachyon used only one V1 and one family lock).
Depth of a block in a door: 36 x least norm of V_g + d.  Rule: the three blocks add to 72 or more in the three doors.

blocks          : every (pair, d) of E8 and E6*, depths; which E8 blocks keep colour x weak x W_R with k_Y = 5/3; strings inside the rule (depth.pkl); layer A: least door 30 or more, layer B: 26 to 29
tables LAYER    : hidden tables of that layer
net LAYER I ..  : net families for each label for all hidden partners, three phases, blocks I of the layer
count LAYER     : three families, balance label by label, control against the full spectrum
mirror LAYER SECONDS : is there a visible charge of one sign on every neutral scalar? (then D = 0 cannot finish the breaking)
dzero SECONDS   : layer B: visible roots left by D = 0;  content: loose charges and distinct contents;  vacuum: first-order masses;  ups: masses for each Higgs;  stages: forces with left-right kept
chosen          : the chosen string from its shifts alone (no stored file needed)
forces          : thresholds
Stored files in $NOSUSY13.  Run: NOSUSY13=<scratch> PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_deep.py <command>
"""
import collections
import json
import pickle
import sys
import time
from functools import reduce
from math import gcd

import numpy as np
from build_nosusy13 import A0, BSM, confined
from build_nosusytop import NoSusy, Terms, block, classes
from build_notachyon import SCR, deep, tables
from build_planefam import KIND, NAME, ROOTS, fix, forces
from nosusy_z3_class import algebra
from scipy.optimize import linprog

C = collections.Counter
NM = {tuple(v): k for k, v in NAME.items()}
KK = np.array(list(KIND.values()))
U_ = 11664
MOD = np.array([216, 216, 108])


def store(name, x=None):
    f = SCR / f"deep_{name}.pkl"
    if x is None:
        return pickle.load(open(f, "rb"))
    pickle.dump(x, open(f, "wb"))


class Lazy:
    """stored lists, read when first asked"""
    def __getattr__(self, n):
        if n in ("B", "P8", "P6", "g8", "g6", "H"):
            self.B, self.P8, self.P6, self.g8, self.g6, self.H = store("depth")
        elif n == "layer":
            self.layer = {}
        return self.__dict__[n]

    def use(self, y):
        if y not in self.layer:
            u = store("layer_" + y)
            T8, T6, pp, rp = store("tab_" + y)
            self.layer[y] = u, T8, T6, pp, {k[2]: v[0] for k, v in rp.items()}, {k[3]: v[1] for k, v in rp.items()}
        return self.layer[y]


Q = Lazy()


# ---------------------------------------------------------------- the visible blocks
def rep(v1):
    """representative of V1 (modulo the lattice) with some root of odd 3 V1.r"""
    if ((ROOTS @ v1) // 12 % 2).any():
        return v1
    return next(u for u in (v1 + 9 * r for r in ROOTS) if ((ROOTS @ u) // 12 % 2).any())


def comps(R):
    left, out = list(range(len(R))), []
    while left:
        c = [left.pop(0)]
        for a in c:
            n = [b for b in left if R[a] @ R[b]]
            left = [b for b in left if b not in n]
            c += n
        out.append(R[sorted(c)])
    return out


def gauge(v1, v2, d):
    return ROOTS[(ROOTS @ v1 % 36 == 0) & (ROOTS @ v2 % 36 == 0) & (ROOTS @ d % 8 == 0)]


def readings(R):
    """colour A2, weak A1 and Y from a regular SU(5) of E8, up to the reflections in R; kept if some root of R is a W_R (6Y = 6, no colour, no weak charge)"""
    out = []
    for K in comps(R):
        if len(K) < 6:
            continue
        a = K[0]
        b = K[K @ a == -4][0]
        for J in comps(R[(R @ a == 0) & (R @ b == 0)]):
            w = J[0]
            for x in ROOTS[(ROOTS @ a == 0) & (ROOTS @ b == -4) & (ROOTS @ w == -4)]:
                S = np.array([a, b, x, w]) / 2
                y = np.round(6 * np.linalg.solve(S @ S.T, [0, 0, -5, 0]) @ S).astype(int)      # 6 x the vector of 6Y
                n = R[(R @ a == 0) & (R @ b == 0) & (R @ w == 0)]
                if (np.abs(np.abs(n @ y / 12) - 6) < 1e-9).any():
                    out.append((a, b, w, y))
    return out


def blocks():
    T, B = tables(), {}
    for six in (False, True):
        B[six] = []
        for n, (v1, v2) in enumerate(T[six][0]):
            c = classes(v1, v2, six)
            m = deep(v1, v2, np.array([d for d, _ in c]), six)
            B[six] += [(n, d, x, tuple(y), (int(v1 @ v1), int(v2 @ v2), int(v1 @ v2))) for (d, x), y in zip(c, m.tolist(), strict=True)]
        print("E6*" if six else "E8", "pairs", len(T[six][0]), "; (pair, d)", len(B[six]), "; least door: number", dict(sorted(C(min(b[3]) for b in B[six]).items())), flush=True)
    P8, P6 = T[False][0], T[True][0]
    R = {i: readings(gauge(*P8[b[0]], b[1])) for i, b in enumerate(B[False]) if min(b[3]) >= 20}
    print("E8 blocks of depth 20 or more with colour x weak x W_R, k_Y 5/3, by least door", dict(sorted(C(min(B[False][i][3]) for i, r in R.items() if r).items())))

    def group(six):
        g = collections.defaultdict(list)
        for i, b in enumerate(B[six]):
            g[tuple((np.array(b[4]) % MOD).tolist()) + (int(16 * b[2]),) + b[3]].append(i)
        return g
    g8, g6 = group(False), group(True)
    K8, K6, H = np.array(list(g8)), np.array(list(g6)), []
    k8, k6 = list(g8.values()), list(g6.values())
    for a in range(len(K8)):
        if any(R.get(i) for i in k8[a]) and min(K8[a, 4:]) >= 26:
            P = K8[:, None] + K6[None] + K8[a]
            ok = (P[..., 4:] >= 72).all(2) & (P[..., :3] % MOD == 0).all(2) & (P[..., 3] % 16 == 0) & (P[..., 3] >= 32)
            H += [(a, int(j), int(k)) for j, k in zip(*np.nonzero(ok), strict=True)]
    store("depth", (B, P8, P6, g8, g6, H))
    part = collections.defaultdict(set)
    for a, j, k in H:
        part[a].add((j, k))
    for y, lo, hi in (("A", 30, 99), ("B", 26, 30)):
        seen, use, hp, tot = set(), [], set(), 0
        for a in part:
            for i in k8[a]:
                b = B[False][i]
                if not (R.get(i) and lo <= min(b[3]) < hi):
                    continue
                t = forces(ROOTS[ROOTS @ P8[b[0]][0] % 36 == 0])
                k = (tuple(sorted(b[3])), b[2], forces(gauge(*P8[b[0]], b[1])), t, len(R[i]))
                if y == "B" and len(set(b[3])) > 1 and k in seen:          # the three doors in another order: the same strings with w called wt or wtt
                    continue
                seen.add(k)
                n = sum(len(k8[j]) * len(k6[m]) for j, m in part[a])
                print("  layer", y, "block", len(use), "depths", b[3], "d^2", b[2], "forces", k[2], "| V1", t, "| readings", len(R[i]), "| hidden partners", n)
                use.append((i, a, R[i]))
                hp |= part[a]
                tot += n
        store("layer_" + y, use)
        store("hp_" + y, sorted(hp))
        print("layer", y, "blocks", len(use), "strings inside the rule", tot, flush=True)


# ---------------------------------------------------------------- net families from the blocks
def dist(v1, v2, d, six):
    """for each sector U t w wt wtt and s = 0, 1: vectors, 36 n, phase modulo 486, class, parity, phase of V1"""
    out = []
    for g, h in ((0 * v1, v2), (v1, v2), (v2, v1), (v2 + v1, v1), (v2 + 2 * v1, v1)):
        for s in (0, 1):
            P, c = block(tuple((2 * g + 9 * s * d).tolist()), six, 72)
            out.append((P, 36 * (P**2).sum(1), (P @ h - 3 * int(g @ h)) % 486, c, P @ d % 144, P @ v1 % 486))
    return out


def hidden_tables(y):
    B, k8, k6, hp = Q.B, list(Q.g8.values()), list(Q.g6.values()), store("hp_" + y)

    def tab(idx, P, six):
        kinds, name = {}, {}
        for i in idx:
            b = B[six][i]
            t = [C(zip(*(a.tolist() for a in x[1:]), strict=True)) for x in dist(*P[b[0]], b[1], six)]
            name[i] = kinds.setdefault(tuple(frozenset(x.items()) for x in t), (len(kinds), t))[0]
        return name, [t for _, t in sorted(kinds.values(), key=lambda z: z[0])]
    n8, T8 = tab([i for j in sorted({j for j, _ in hp}) for i in k8[j]], Q.P8, False)
    n6, T6 = tab([i for k in sorted({k for _, k in hp}) for i in k6[k]], Q.P6, True)
    pp, rp = C(), {}
    for j, k in hp:
        for x in k8[j]:
            for z in k6[k]:
                pp[j, k, n8[x], n6[z]] += 1
                rp.setdefault((j, k, n8[x], n6[z]), (x, z))
    store("tab_" + y, (T8, T6, pp, rp))
    print("layer", y, "tables E8", len(T8), "E6*", len(T6), "hidden pairs", len(pp))


def net_scan(y, *which):
    use, T8, T6, pp, REP8, REP6 = Q.use(y)
    T = [k for t in (*T8, *T6) for x in t for k in x]
    uS, uP = reduce(gcd, [v for k in T for v in (k[1], k[4])], 486), reduce(gcd, [k[3] for k in T], 144)
    nS, nP, t0 = 486 // uS, 144 // uP, time.time()

    def dense(T, six):
        A = np.zeros((len(T), 10, 73, nS, 3 if six else 1, nP), np.float32)
        for i, t in enumerate(T):
            for x, c in enumerate(t):
                for (n, S, cl, p, S1), m in c.items():
                    assert n % U_ == 0
                    A[i, x, n // U_, (S1 if x < 2 else S) // uS, cl if six else 0, p // uP] += m
        return A
    A8, A6 = dense(T8, 0), dense(T6, 1)
    Z8, Z6 = (A8 != 0).any((0, 3, 4, 5)), (A6 != 0).any((0, 3, 4, 5))
    F8, F6 = (np.fft.rfftn(A, axes=(3, 5)).astype(np.complex64) for A in (A8, A6))
    keys, part, res = collections.defaultdict(list), collections.defaultdict(list), []
    for (j, k, a, b) in pp:
        keys[j, k].append((a, b))
    for a, j, k in Q.H:
        part[a] += keys.get((j, k), [])
    for ub in map(int, which):
        i, a, rd = use[ub]
        b = Q.B[False][i]
        v1, v2, d = rep(Q.P8[b[0]][0]), Q.P8[b[0]][1], b[1]
        R, r0 = gauge(v1, v2, d), next(r for r in ROOTS if r @ rep(Q.P8[b[0]][0]) // 12 % 2)
        for odd in (0, 1):                                               # a root added to V2 so that 3 V1.V2 is even
            w2, sel = v2 + 9 * r0 * odd, []
            for x, z in part[a]:
                dt = int(v1 @ w2 + sum(p[0] @ p[1] for p in (Q.P8[Q.B[False][REP8[x]][0]], Q.P6[Q.B[True][REP6[z]][0]])))
                assert dt % 108 == 0
                if dt // 108 % 2 == 0:
                    sel.append((x, z))
            pw, Vv = np.array(sel), dist(v1, w2, d, False)
            if not len(pw):
                continue
            ns, Ws = [sorted(set((v[1] // U_).tolist())) for v in Vv], []
            for ca, cb, cw, y6 in rd:
                LR = R[(R @ ca == 0) & (R @ cb == 0) & (R @ cw == 0)]
                LR, W = LR[np.abs(np.abs(LR @ y6 / 12) - 6) < 1e-9], []
                for x, (P, n, S, _, p, S1) in enumerate(Vv):
                    sec, s, Sx = x // 2, x % 2, S1 if x < 2 else S
                    q = np.c_[P @ ca / 216, P @ cb / 216, P @ cw / 216, P @ y6 / 648]
                    kind = sum(sg * (np.abs(q[:, None] - sg * KK[None]) < .01).all(2).astype(float) for sg in (1, -1))
                    neu = (np.abs(q) < .01).all(1) & (P @ LR.T != 0).any(1)
                    w = np.zeros((3, len(ns[x]), nS, 3, nP, 11), np.float32)
                    for t in np.flatnonzero(kind.any(1) | neu):
                        for Sh in range(nS):
                            tot = Sx[t] + Sh * uS
                            for ph2 in range(nP):
                                pt = p[t] + ph2 * uP
                                if tot % 162 or pt % 72:
                                    continue
                                ph, f = int(tot // 162 % 3), pt // 72 % 2 == 1
                                for tor in range(3):
                                    for cl in range(3):
                                        z = (ph - tor) % 3
                                        m, sg = (int(cl == 0 and ph == 1), 1) if sec == 0 else (1 if cl else 3 * ((ph + tor) % 3 == 0), 1) if sec == 1 else (int(z > 0), 1 if z == 1 else -1)
                                        I = (tor, ns[x].index(int(n[t] // U_)), Sh, cl, ph2)
                                        if s:
                                            w[I][5:10] -= sg * m * kind[t]
                                        elif f:
                                            w[I][:5] += sg * m * kind[t]
                                        elif neu[t]:
                                            w[I][10] += m
                    W.append(w)
                Ws.append(W)
            out = np.zeros((len(pw), len(rd), 3, 11), np.float32)
            for lo in range(0, len(pw), 1500):
                x8, x6 = pw[lo:lo + 1500].T
                for x in range(10):
                    for iz, nv in enumerate(ns[x]):
                        nn = 72 - nv
                        if nn < 0 or (x == 0 and nn) or not any(W[x][:, iz].any() for W in Ws):
                            continue
                        g = sum(F8[x8, x, n1] * F6[x6, x, nn - n1] for n1 in range(nn + 1) if Z8[x, n1] and Z6[x, nn - n1])
                        if isinstance(g, int):
                            continue
                        G = np.fft.irfftn(g, s=(nS, nP), axes=(1, 3))
                        for z, W in enumerate(Ws):
                            out[lo:lo + 1500, z] += np.einsum("aScp,tScpo->ato", G, W[x][:, iz], optimize=True)
            res.append((ub, odd, pw, np.round(out).astype(np.int16)))
        store(f"net_{y}_{ub}", res)
        res = []
        print("layer", y, "block", ub, b[3], round(time.time() - t0), "s", flush=True)


def three(out):
    v = out[..., :10]
    tot = v[..., :5] + v[..., 5:]
    return (np.abs(tot) == 3).all(-1) & (np.abs(tot.sum(-1)) == 15), v


def make(y, ub, x, z, tor, odd):
    use, *_, REP8, REP6 = Q.use(y)
    p, q, r = Q.B[False][use[ub][0]], Q.B[False][REP8[x]], Q.B[True][REP6[z]]
    v1 = rep(Q.P8[p[0]][0])
    r0 = next(r for r in ROOTS if r @ v1 // 12 % 2)
    return NoSusy([v1, Q.P8[q[0]][0], Q.P6[r[0]][0]], [Q.P8[p[0]][1] + 9 * odd * r0, Q.P8[q[0]][1], Q.P6[r[0]][1]], tor, [p[1], q[1], r[1]])


def reading(y, ub, z):
    """colour, colour, 2 T3, Y as rows in the 22 orthonormal charges"""
    q = np.zeros((4, 22))
    a, b, w, y6 = Q.use(y)[0][ub][2][z]
    q[:, :8] = np.array([a / 2, b / 2, w / 2, y6 / 36])
    return q


def six(q):
    return q * np.array([1, 1, 1, 6])[:, None]


def netof(st, q):
    W = np.round(st.f.X @ six(q).T, 3)
    return [int(sum(g * st.f.m[(np.abs(W - g * k) < .01).all(1) & (st.f.s == s)].sum() for g in (1, -1))) for s in (0, 1) for k in KK]


def layer_nets(y):
    return [r for ub in range(len(Q.use(y)[0])) for r in store(f"net_{y}_{ub}")]


def count(y):
    rng, tot = np.random.default_rng(1), C()
    for ub, odd, pw, out in layer_nets(y):
        th, v = three(out)
        bal = th & (v[..., :5].max(-1) == v[..., :5].min(-1))
        n, bad, some = len({(a, t) for a, _, t in np.argwhere(th)}), 0, 0
        for _ in range(6):
            a, z, t = rng.integers(len(pw)), rng.integers(v.shape[1]), rng.integers(3)
            st = make(y, ub, *pw[a], int(t), odd)
            assert not st.tachyons and st.anomaly()[0] < 1e-9
            m = netof(st, reading(y, ub, z))
            bad += m != (-v[a, z, t]).tolist()                           # the charge of a field is minus its left vector: one sign for all
            some += any(m)
        tot["strings x phases"] += 3 * len(pw)
        tot["with three families"] += n
        tot["readings with three families"] += int(th.sum())
        tot["of them balanced label by label"] += int(bal.sum())
        tot["controls with a net content"] += some
        tot["control wrong"] += bad
        if n:
            print("  layer", y, "block", ub, "variant", odd, "three families (strings x phases)", n, "; readings", int(th.sum()), "balanced", int(bal.sum()), "with a breaker", int((th & (out[..., 10] > 0)).sum()))
    print("layer", y, dict(tot))


def good(y):
    for ub, odd, pw, out in layer_nets(y):
        th, _ = three(out)
        for a, t in sorted({(a, t) for a, _, t in np.argwhere(th)}):
            yield (y, ub, int(pw[a][0]), int(pw[a][1]), int(t), odd), [int(z) for z in np.flatnonzero(th[a, :, t])]


# ---------------------------------------------------------------- D = 0
def mirror(y, seconds="50"):
    f, t0 = SCR / f"deep_mirror_{y}.pkl", time.time()
    res, n = store("mirror_" + y) if f.exists() else {}, 0
    for e, zs in good(y):
        n += 1
        if e in res or time.time() - t0 > float(seconds):
            continue
        st = make(*e)
        V = np.vstack([a for _, a in algebra(st.roots) if np.abs(a[:, :8]).max() > 1e-6])
        G, lab, r = np.linalg.inv(np.round(V @ V.T)), np.round(st.roots @ V.T).astype(int), set()
        lab = lab[lab.any(1)]
        for z in zs:
            ne = (np.abs(st.b.X @ reading(y, e[1], z).T) < 1e-7).all(1)
            P = np.unique(np.round(st.b.X[ne] @ V.T).astype(int), axis=0)
            s = linprog(-P.sum(0).astype(float), A_ub=-P.astype(float), b_ub=np.zeros(len(P)), bounds=[(-1, 1)] * len(V), method="highs")
            off = P @ s.x > 1e-7                                         # one sign: cannot be on with D = 0
            r.add((bool(off.any()), len(np.unique(lab[(np.abs(lab @ G @ P[~off].T) < 1e-6).all(1)], axis=0)) if (~off).any() else len(lab)))
        res[e] = r
    store("mirror_" + y, res)
    print("layer", y, "done", len(res), "of", n)
    print("   (block, some neutral scalar has no mirror, least number of visible roots left over the readings; ours has 8): strings x phases", dict(sorted(C((e[1], all(x[0] for x in r), min(x[1] for x in r)) for e, r in res.items()).items())))


def point(st, X):
    """as many of these scalars on as D = 0 allows"""
    tr = st.f.m @ st.f.X
    U, i = np.unique(np.round(X, 6), axis=0, return_inverse=True)
    k = len(U)
    _, sv, Vt = np.linalg.svd(np.vstack([U, tr]), full_matrices=False)
    A = Vt[sv > 1e-4] @ np.hstack([U.T, tr[:, None]])
    A[np.abs(A) < 1e-9] = 0
    z = linprog(np.r_[np.zeros(k + 1), -np.ones(k)], A_ub=np.hstack([-np.eye(k), np.zeros((k, 1)), np.eye(k)]), b_ub=np.zeros(k), A_eq=np.hstack([A, np.zeros((len(A), k))]), b_eq=np.zeros(len(A)),
                bounds=[(0, 60)] * k + [(-60, 60)] + [(0, 1)] * k, method="highs-ds")
    assert z.x is not None and np.abs(z.x[:k] @ U + z.x[k] * tr).max() < 1e-3, z.message
    return (z.x[:k] > 1e-6)[i.ravel()], float(z.x[k])


def neutral(st, *rows):
    return np.flatnonzero((np.abs(st.b.X @ np.vstack(rows).T) < 1e-7).all(1))


def stay(st, on):
    r = st.roots[(np.abs(st.roots @ st.b.X[on].T) < 1e-7).all(1)]
    return r, 22 - int(np.linalg.matrix_rank(st.b.X[on], tol=1e-6))


def dzero(seconds="60"):
    t0, f, n = time.time(), SCR / "deep_dzero.pkl", 0
    res = store("dzero") if f.exists() else {}
    for e, zs in good("B"):
        if e[1] in (6, 7, 8):                                            # no mirror: see `mirror`
            continue
        n += 1
        if e in res or time.time() - t0 > float(seconds):
            continue
        st, r, seen = make(*e), [], {}
        for z in zs:
            q = reading("B", e[1], z)
            k = np.sort(np.round(np.vstack([st.b.X, st.roots]) @ q[2:].T * 6).astype(int) @ [100, 1]).tobytes()
            if k not in seen:
                ne = neutral(st, q)
                on, _ = point(st, st.b.X[ne])
                rt, rk = stay(st, ne[on])
                rt = rt[(np.abs(rt[:, 8:]) < 1e-7).all(1)]
                seen[k] = len(rt), int((np.abs(rt @ q[3]) > 1e-6).sum()), rk
            r.append(seen[k])
        res[e] = zs, r
    store("dzero", res)
    print("D = 0 done", len(res), "of", n)
    print("   (block, visible roots left, of them with Y): strings x phases", dict(sorted(C(x for e, (_, r) in res.items() for x in {(e[1], a, b) for a, b, _ in r}).items())))


def content(seconds="100"):
    """loose charges, the hidden factor that confines them, distinct contents"""
    t0, f = time.time(), SCR / "deep_content.pkl"
    K, done, n = store("content") if f.exists() else ({}, set(), 0)
    L = [(e, z) for e, (zs, r) in store("dzero").items() for z, x in dict.fromkeys(zip(zs, r, strict=True)) if x[:2] == (8, 0)]
    for e, z in L:
        if (e, z) in done or time.time() - t0 > float(seconds):
            continue
        done.add((e, z))
        st, q = make(*e), reading(e[0], e[1], z)
        P = np.vstack([st.f.X, st.b.X])
        x = P @ q[2] / 2 + P @ q[3] - 2 * (P @ (q[0] + 2 * q[1])) / 3
        x -= np.round(x)
        cf = confined(P, x, [(m, a) for m, a in algebra(st.roots) if np.abs(a[:, :8]).max() < 1e-6]) if (np.abs(x) > .01).any() else []
        c = [C(map(tuple, np.repeat(np.round(o.X @ six(q).T).astype(int), o.m, 0).tolist())) for o in (st.f, st.b)]
        if c[0][1, 0, 1, 1] < c[0][0, 1, 1, -1]:
            c = [C({(a[1], a[0], -a[2], -a[3]): k for a, k in o.items()}) for o in c]
        K.setdefault((e[1], st.name(), str(cf), *(tuple(sorted((NM.get(a, str(a)), k) for a, k in o.items() if min(a[:3]) >= 0)) for o in c)), []).append((e, z))
    store("content", (K, done, n))
    print("strings x phases x readings that reach exactly our forces", len(done), "of", len(L), "; distinct contents", len(K), "; loose charges confined by", dict(C(k[2] for k in K)), "; by block", dict(C(k[0] for k in K)))


# ---------------------------------------------------------------- masses
def matrix(st, on, T):
    """pairs of fermions joined at first order by the scalars that are on, with free sizes"""
    f, keys, ons, pr, rng = st.f, collections.defaultdict(list), set(map(int, on)), {}, np.random.default_rng(1)
    for i, x in enumerate(T.rf.tolist()):
        keys[tuple(x)].append(i)
    for c in sorted(ons):
        for z in (1, -1):
            for i, x in enumerate(T.rf):
                for j in keys.get(tuple((-z * T.rb[c] - x).tolist()), []):
                    if i <= j and (i, j) not in pr and any(y in ons for y in T.mass(i, j)):
                        pr[i, j] = rng.normal(size=(f.m[i], f.m[j]))
    return pr


def null(st, pr, W, w):
    """fermions of weight w: (list, offsets, combinations left without mass)"""
    f = st.f
    I, J = ([i for i in range(len(W)) if tuple((s * W[i]).tolist()) == tuple(w)] for s in (1, -1))
    oi, oj = (np.r_[0, np.cumsum([int(f.m[i]) for i in L], dtype=int)] for L in (I, J))
    M = np.zeros((oi[-1], oj[-1]))
    for a, i in enumerate(I):
        for b, j in enumerate(J):
            M[oi[a]:oi[a + 1], oj[b]:oj[b + 1]] += pr[i, j] if (i, j) in pr else pr[j, i].T if (j, i) in pr else 0
    if not M.size:
        return I, oi, np.eye(oi[-1])
    u, s, _ = np.linalg.svd(M)
    return I, oi, u[:, int((s > 1e-9).sum()):]


def light(st, pr, A):
    W, out = np.round(st.f.X @ A.T).astype(int), {}
    for w in sorted({tuple(x) for x in W.tolist() if min(x[:3]) >= 0}):
        _, o, N = null(st, pr, W, w)
        out[w] = N.shape[1], int(o[-1])
    return out


def big(st):
    """the hidden factors that are kept"""
    return np.vstack([a for n, a in algebra(st.roots) if n in ("A7", "A5", "D3") and np.abs(a[:, :8]).max() < 1e-6])


def ours(st, q):
    """vacuum with exactly our forces, scalars without charge under the confining group: (scalars on, roots, rank, masses)"""
    ne = neutral(st, q, big(st))
    on, fi = point(st, st.b.X[ne])
    T = Terms(st)
    return ne[on], *stay(st, ne[on]), matrix(st, ne[on], T), T


def vacuum():
    S = {}
    for k, v in store("content")[0].items():
        if any(n in k[2] for n in ("A7", "A5", "D3")):
            e, z = v[0]
            st, q = make(*e), reading(e[0], e[1], z)
            on, rt, rk, pr, _ = ours(st, q)
            vis = rt[(np.abs(rt[:, 8:]) < 1e-7).all(1)]
            S[k] = len(vis), int((np.abs(vis @ q[3]) > 1e-6).sum()), rk - len(big(st)), {NM.get(a, str(a)): b for a, b in light(st, pr, six(q)).items()}
    store("vacuum", S)
    print("contents", len(S), "; (visible roots left, with Y, rank left besides the confining group)", dict(C(v[:3] for v in S.values())))
    for k, v in sorted(S.items(), key=lambda x: sum(b[0] for a, b in x[1][3].items() if a != "n")):
        print("  block", k[0], k[1], "| left without first-order mass", {a: b[0] for a, b in v[3].items() if b[0]})


FIELDS = (("up", (1, 0, 1, 1), (-1, 0, 0, -4), (0, 0, -1, 3)), ("down", (1, 0, -1, 1), (-1, 0, 0, 2), (0, 0, 1, -3)), ("lepton", (0, 0, 0, 6), (0, 0, -1, -3), (0, 0, 1, -3)))


def higgs(st, q, pr, T):
    """how many of the light ups, downs, leptons each Higgs component makes heavy: {kind: {(class, how many): components}}"""
    f, b, rng, out = st.f, st.b, np.random.default_rng(5), {}
    sg = 1 if sum(netof(st, q)[::5]) > 0 else -1
    W, Bw = (sg * np.round(o.X @ six(q).T).astype(int) for o in (f, b))
    for nm, x, y, g in FIELDS:
        (A, oa, Na), (K, ob, Nb), r = null(st, pr, W, x), null(st, pr, W, y), C()
        for h in np.flatnonzero((Bw == g).all(1)):
            M = np.zeros((oa[-1], ob[-1]))
            for a, i in enumerate(A):
                for c, j in enumerate(K):
                    if h in T.mass(i, j):
                        M[oa[a]:oa[a + 1], ob[c]:ob[c + 1]] = rng.normal(size=(f.m[i], f.m[j]))
            r[b.nm[h], int(np.linalg.matrix_rank(Na.T @ M @ Nb, tol=1e-7)) if M.any() else 0] += int(b.m[h])
        out[nm] = dict(r)
    return out


def ups():
    S, R = store("vacuum"), {}
    for k in S:
        e, z = store("content")[0][k][0]
        st, q = make(*e), reading(e[0], e[1], z)
        *_, pr, T = ours(st, q)
        R[k] = higgs(st, q, pr, T)
        x = S[k][3]
        print("  block", k[0], k[1], "| spare d", min(x.get("d", (0,))[0], x.get("d*", (0,))[0]), "| hidden-charged", sum(b[0] for a, b in x.items() if a.startswith(("(0, 0", "(0, 1, 0", "(1, 0, 0"))), "|", R[k], flush=True)
    store("ups", R)
    one = [k for k, r in R.items() if max(n for _, n in r["up"]) == 1 and min(S[k][3].get("d", (0,))[0], S[k][3].get("d*", (0,))[0]) == 0]
    print("contents with one up for each Higgs that couples and no spare d:", len(one))


# ---------------------------------------------------------------- forces
def left_right(st, q):
    """D = 0 with the scalars that keep SU(4) x SU(2) x SU(2)R: simple factors left, rank, light fermions as (2L, 4, 2R)"""
    al = [(n, a) for n, a in algebra(st.roots) if np.abs(a[:, :8]).max() > 1e-6]
    a4 = next(a for n, a in al if n == "D3")
    w, r = (next(a for n, a in al if n == "A1" and np.abs(a @ v).max() > 1e-6) for v in (q[2], q[3]))
    PS = np.vstack([w, a4, r])
    ne = neutral(st, PS, big(st), q)
    on, fi = point(st, st.b.X[ne])
    rt, rk = stay(st, ne[on])
    L = light(st, matrix(st, ne[on], Terms(st)), PS)
    G = np.round(a4 @ a4.T)
    m = next(i for i in range(3) if (G[i] != 0).sum() == 3)
    o, c = [i for i in range(3) if i != m], C()
    for x, (n, _) in L.items():
        if n and min(x) >= 0:
            c[x[0] + 1, {(0, 0, 0): 1, (1, 0, 0): 4, (0, 0, 1): -4, (0, 1, 0): 6}[x[1 + o[0]], x[1 + m], x[1 + o[1]]], x[4] + 1] += n
    return [n for n, _ in algebra(rt)], rk, dict(c)


T2, T4 = {1: 0, 2: .5}, {1: 0, 4: .5, 6: 1}
BASE_B = np.array([-22 / 3, -44 / 3, -22 / 3]) + 4 + np.array([1 / 3, 0, 1 / 3]) + np.array([0, 2 / 3, 4 / 3])      # vectors, three families, one (2, 2) Higgs, breaker and mirror (4, 2R)


def beta(c):
    """fermions beyond the three families, (weak, SU(4), right-handed weak)"""
    return sum((2 / 3 * n * np.array([T2[l] * abs(f) * r, T4[abs(f)] * l * r, T2[r] * abs(f) * l]) for (l, f, r), n in c.items()), np.zeros(3)) - 4


def meet(ths):
    """one loop; scale M_R from the hypercharge, string scale 5.27e17 g GeV imposed; ths = [(b, mass)], on above M_R and the mass.  (M_R, string scale, 1/a weak, 1/a colour)"""
    lx, best = lambda m: np.log(m / 91.2) / 2 / np.pi, None
    for x in np.arange(0, 5.7, .004):
        X = 5.67
        for _ in range(30):
            a = A0 - BSM * min(x, X)
            v = np.array([a[1], a[2], a[0] - 2 / 3 * a[2]]) - BASE_B * (X - min(x, X)) - sum(np.array(b) * max(0, X - max(x, lx(m))) for b, m in ths)
            if v.min() <= 1:
                break
            X = lx(5.27e17 * (4 * np.pi / v[0])**.5)
        d = abs(v[2] + 2 / 3 * v[1] - 5 / 3 * v[0])
        if v.min() > 1 and (best is None or d < best[0]):
            best = d, 91.2 * np.exp(2 * np.pi * x), 91.2 * np.exp(2 * np.pi * X), v[0], v[1]
    return best[1:]


def tell(r):
    return f"M_R {r[0]:.1e}, string {r[1]:.1e} GeV, 1/a weak {r[2]:.1f}, colour {r[3]:.1f}: off by {r[3] - r[2]:+.1f} ({100 * (r[3] / r[2] - 1):.0f} %)"


def stages():
    for k in store("vacuum"):
        if k[0] == 16:
            e, z = store("content")[0][k][0]
            left, rk, c = left_right(make(*e), reading(e[0], e[1], z))
            print("  ", k[1], "| forces left", left, "rank", rk, "| fermions (2L, 4, 2R)", {a: n for a, n in sorted(c.items()) if a != (1, 1, 1)}, "|", tell(meet([(beta(c), 1)])), flush=True)


def force_table():
    g = 2 / 3 * np.array([6, 4, 6])                                      # one Weyl (2, 6, 2)
    for tag, extra in (("chosen, first reading: (2L; 8)", [(16 / 3, 0, 0)]), ("chosen, second reading: (2R; 8)", [(0, 0, 16 / 3)]), ("sister with hidden SU(6) x SU(2): three (6), one (2, 2)", [(0, 2, 0), (2 / 3, 0, 2 / 3)])):
        for m in (1, 1e16, 1e19):
            print("  ", tag, "| (2, 6, 2) mass", {1: "none", 1e16: "1e16", 1e19: "string scale"}[m], "|", tell(meet([(b, 1) for b in extra] + [(g, m)])))


# ---------------------------------------------------------------- the chosen string
CHOSEN = dict(V1=[[3, 3, 3, 3, 3, -3, 9, 3], [3] * 8, [6, 0, -12, -6, 0, 0, 0, 0]], V2=[[0, 0, 0, -6, 6, 0, 0, 0], [0] * 8, [0, 0, 0, 0, -6, 6, 6, 6]],
              d=[[0, 0, 0, 0, 0, 2, 0, 2], [0, 0, 0, 0, 2, -2, 2, 2], [0, 0, 2, 2, 0, 0, 0, 0]], phase=1)


def chosen(save=None):
    V1, V2, d = ([np.array(v) for v in CHOSEN[k]] for k in ("V1", "V2", "d"))
    V2 = fix(V1, V2)
    print("depth of the blocks in the doors w, wt, wtt:", [deep(V1[b], V2[b], d[b][None], b == 2)[0].tolist() for b in range(3)], "; d^2", [float(x @ x) / 16 for x in d])
    st = NoSusy(V1, V2, CHOSEN["phase"], d)
    print(st.name(), "; tachyons in the three phases", [len(NoSusy(V1, V2, t, d).tachyons) for t in range(3)], f"; cubic sums {st.anomaly()[0]:.0e}", "; Weyl fermions", int(st.f.m.sum()), "complex scalars", int(st.b.m.sum()), "vectors", len(st.roots) + 22)
    done, res = [], {"string": CHOSEN, "forces": st.name()}
    for a, b, w, y6 in readings(gauge(V1[0], V2[0], d[0])):
        q = np.zeros((4, 22))
        q[:, :8] = np.array([a / 2, b / 2, w / 2, y6 / 36])
        n = netof(st, q)
        on, rt, rk, pr, T = ours(st, q)
        c = {NM.get(x, str(x)): v[0] for x, v in light(st, pr, six(q)).items() if v[0]}
        if sorted(map(abs, n)) != [0] * 5 + [3] * 5 or c in done:
            continue
        done.append(c)
        vis, r = rt[(np.abs(rt[:, 8:]) < 1e-7).all(1)], st.roots[(np.abs(st.roots @ q[:3].T) < 1e-7).all(1) & (np.abs(st.roots @ q[3]) > 1e-6)]
        P = np.vstack([st.f.X, st.b.X])
        x = P @ q[2] / 2 + P @ q[3] - 2 * (P @ (q[0] + 2 * q[1])) / 3
        H = big(st)
        print(f"== reading {len(done)}: k_Y {2 * q[3] @ q[3]:.3f}; net Q u d L e with label 0, 1:", n, "; loose charges confined by", confined(P, x - np.round(x), [(m, a) for m, a in algebra(st.roots) if np.abs(a[:, :8]).max() < 1e-6]))
        print("   breakers (class, W_R charge, 36 x norm in the three blocks): number", dict(C((st.b.nm[i], int(round(st.b.X[i] @ r[0])), tuple(round(36 * float((st.b.raw[i][k]**2).sum()) / 108**2) for k in range(3))) for i in neutral(st, q, H) if abs(st.b.X[i] @ r[0]) > 1e-6)))
        print("   D = 0 with breaker and mirror: visible roots left", len(vis), "with Y", int((np.abs(vis @ q[3]) > 1e-6).sum()), "; rank left besides SU(8)", rk - len(H))
        h = higgs(st, q, pr, T)
        print("   left without first-order mass", c, "\n   masses from each Higgs component", h)
        left, rk2, c2 = left_right(st, q)
        f = meet([(beta(c2), 1)])
        print("   left-right kept: forces", left, "rank", rk2, "; fermions (2L, 4, 2R)", dict(sorted(c2.items())), "\n   ", tell(f))
        res[f"reading {len(done)}"] = {"light": c, "left-right fermions": {str(a): n for a, n in c2.items()}, "Higgs": {a: {str(k): v for k, v in x.items()} for a, x in h.items()}, "forces": [float(f"{x:.4g}") for x in f]}
    a = H[0] / 2                                                          # SU(8): one-loop b with every field
    f, s = float((st.f.m * (st.f.X @ a)**2).sum()), float((st.b.m * (st.b.X @ a)**2).sum())
    print(f"SU(8): T(fermions) {f:.1f}, T(scalars) {s:.1f}, b = {88 / 3 - 2 / 3 * f - s / 3:.2f}")
    if save:
        json.dump(res, open(save, "w"), indent=1)


if __name__ == "__main__":
    {"blocks": blocks, "tables": hidden_tables, "net": net_scan, "count": count, "mirror": mirror, "dzero": dzero, "content": content, "vacuum": vacuum, "ups": ups, "stages": stages, "forces": force_table, "chosen": chosen}[sys.argv[1]](*sys.argv[2:])
