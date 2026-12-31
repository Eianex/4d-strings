# ruff: noqa: E501, E741
r"""build-notachyon: strings without superpartners whose tachyon is excluded by the depth of the shift (report build-notachyon.md)

Right energy of the only dangerous state (class O of the sectors of s = (-1)^F x exp 2 pi i d.p), turn angles th in units of a full turn:  E = (th1 + th2 + th3) / 2 - 1/2 for th1 + th2 = th3 <= 1/2, one unit of
helicity more if an angle folds.  A left vector with p^2 = 2 + 2 E in V_g + d is needed.  Depth rule: V_g + d further than that from every lattice point, in every open sector.

doors   : open energies for turns of order 1, 2, 3, 6; every pair of independent order-three turns that keep the hand leaves planes still
hand    : the 63 (build-nosusy13) and the 18 (build-nosusytop) tachyon-free cases against the rule
depth   : least norm of E8 + v and E6* + v for every (pair of order-three shifts, d) of a block, and the largest value possible
list    : every string inside the rule (writes rule.pkl in $NOSUSY13), by the depth of the first block
spectra : DEPTH1 START SECONDS, spectra of that part of the list (asserts: no tachyon, cubic sums zero)
read    : KMAX CAP SECONDS, other hypercharges; look [IDX..]: contents, masses, confinement
right   : scalars with right-handed weak charge; vacuum IDX: D = 0 and what stays; forces IDX: one loop; save FILE
"""
import collections
import functools
import itertools
import json
import os
import pickle
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

C = collections.Counter
SCR = Path(os.environ.get("NOSUSY13", "."))                              # scratch folder


def energy(turn):
    """lowest right energy of class O (sector of s) and of class V, for r in Z^4 + (0, turn)"""
    out = {}
    for name, par in (("O", 0), ("V", 1)):
        out[name] = min(sum((Fr(n) + t)**2 for n, t in zip(r, turn, strict=True)) / 2 + sum(abs(t - round(t)) * (1 - abs(t - round(t))) for t in turn) / 2 - Fr(1, 2) for r in itertools.product(range(-2, 3), repeat=3) if (sum(r) - par) % 2 == 0)
    return out


def doors():
    for nm, t in (("none", (0, 0, 0)), ("order 2, one plane still", (Fr(1, 2), Fr(-1, 2), 0)), ("order 3, all planes", (Fr(1, 3), Fr(1, 3), Fr(-2, 3))), ("order 3, one plane still", (Fr(1, 3), Fr(-1, 3), 0)),
                  ("order 6", (Fr(1, 6), Fr(1, 6), Fr(-1, 3))), ("order 6 squared", (Fr(1, 3), Fr(1, 3), Fr(-2, 3))), ("order 6 cubed", (Fr(1, 2), Fr(1, 2), -1)), ("order 6'", (Fr(1, 6), Fr(1, 3), Fr(-1, 2))), ("order 4", (Fr(1, 4), Fr(1, 4), Fr(-1, 2)))):
        e = energy(t)["O"]
        print(f"{nm:26s} E = {e!s:5s}", "closed" if e > 0 else "massless at most" if e == 0 else f"open: needs p^2 = {2 + 2 * e}")
    seen = set()
    for a, b in itertools.product(itertools.product(range(3), repeat=3), repeat=2):
        if sum(a) % 3 or sum(b) % 3:
            continue
        G = frozenset(tuple((i * x + j * y) % 3 for x, y in zip(a, b, strict=True)) for i in range(3) for j in range(3))
        if len(G) == 9:
            seen.add(G)
    print("groups of two independent order-three turns with sum 0:", len(seen), "; planes still in each non-trivial element", [dict(C(g.count(0) for g in G if any(g))) for G in seen])


@functools.lru_cache(None)
def relevant(six):
    """vectors that cut out the Voronoi cell, units 1/108: E8 norms 2 and 4; E6* norms up to 10/3 (more than needed)"""
    from build_planefam import Z, vecs
    P, _ = vecs(Z, six, 4 if not six else 10 / 3)
    P = 2 * P
    return P[(P != 0).any(1)]


def least(X, six):
    """least norm (as 9 x norm x 4 = 36ths) of every row of X (units 1/108) modulo E8 or E6*"""
    R = relevant(six)
    r2, X = (R * R).sum(1), X.copy()
    todo = np.arange(len(X))
    while len(todo):
        g = 2 * X[todo] @ R.T + r2                                       # |x + r|^2 - |x|^2
        j = g.argmin(1)
        on = g[np.arange(len(todo)), j] < 0
        X[todo[on]] += R[j[on]]
        todo = todo[on]
    n = (X * X).sum(1)
    assert (n * 36 % 108**2 == 0).all()
    return n * 36 // 108**2


def deep(v1, v2, H, six):
    """36 x least norm of V_g + d for g = w, wt, wtt (rows d in H, units 1/4)"""
    return np.stack([least(6 * (v2 + a * v1) + 27 * H, six) for a in range(3)], 1)


def tables():
    from build_nosusytop import halves
    from build_planefam import pairs
    return {six: (pairs(six), np.array(halves(six))) for six in (False, True)}


def rparity():
    """d of the first block: colour, weak kept, Q and u of the three families odd"""
    from build_nosusytop import halves
    from build_planefam import KIND, ROOTS, SM, F
    H = np.array([h for h in halves() if (h @ (SM[:3] * 2).T % 8 == 0).all()])
    qu = np.array([r for r in ROOTS for k in "Qu" if (r @ SM.T == 2 * np.array(KIND[k])).all() and (F @ r).any()])
    return H[(H @ qu.T % 8 == 4).all(1)]


def depth():
    from build_planefam import V1A, locks
    T = tables()
    H1 = rparity()
    print("36 x least norm in the doors w, wt, wtt; the rule asks a sum of 72 or more in each (60 is the tachyon)")
    c = C(tuple(sorted(x)) for v in locks()[::2] for x in deep(V1A, v, H1, False).tolist())
    print("first E8 (lock and R-parity):", len(H1), "d ;", dict(c))
    for six, nm in ((False, "second E8"), (True, "E6, least over the three classes")):
        P, H = T[six]
        c = C()
        for v1, v2 in P:
            for x in {tuple(x) for x in deep(v1, v2, H, six).tolist()}:
                c[min(x)] += 1
        print(nm, len(P), "pairs x", len(H), "d; least of the three doors: number of (pair, depths)", dict(sorted(c.items())), flush=True)


def rule_list():
    """complete list inside the rule: lock x hidden pairs x d that close, with d^2 >= 2 and every door of depth 2 or more"""
    from build_nosusytop import classes
    from build_planefam import ROOTS, V1A, forces, keep, locks, sep
    T, H1, L = tables(), rparity(), {}
    for v in locks()[::2]:
        for d in H1:
            m = tuple(deep(V1A, v, d[None], False)[0].tolist())
            L.setdefault((sep(v), forces(keep(V1A, v, ROOTS)), m, int(v @ v) % 216), (v, d))
    print("kinds of first block:", [(k, ) for k in L])
    B = {}
    for six in (False, True):
        B[six] = []
        for n, (v1, v2) in enumerate(T[six][0]):
            c = classes(v1, v2, six)
            m = deep(v1, v2, np.array([d for d, _ in c]), six)
            B[six] += [(n, d, x, tuple(y)) for (d, x), y in zip(c, m.tolist(), strict=True)]
        print("E6" if six else "second E8", "(pair, d up to reflections):", len(B[six]), flush=True)
    sq = {six: [(int(a @ a), int(b @ b), int(a @ b)) for a, b in T[six][0]] for six in (False, True)}
    out = []
    M6 = np.array([y for *_, y in B[True]])
    S6 = np.array([sq[True][n] for n, *_ in B[True]])
    X6 = np.array([x for _, _, x, _ in B[True]])
    for key, (v, d) in L.items():
        s1 = np.array([V1A @ V1A, v @ v, V1A @ v])
        for n, d2, x2, y2 in B[False]:
            ok = ((M6 + np.array(y2) + np.array(key[2]) >= 72).all(1)) & (((S6 + np.array(sq[False][n]) + s1) % [216, 216, 108]) == 0).all(1)
            t = X6 + x2 + float(d @ d) / 16
            ok &= (t >= 2) & (np.abs(t - np.round(t)) < 1e-9)
            for k in np.flatnonzero(ok):
                out.append((key, v, d, n, d2, B[True][k][0], B[True][k][1], tuple((M6[k] + np.array(y2) + np.array(key[2])).tolist())))
    print("strings inside the rule (before the three phases):", len(out), "; by first block", dict(C((o[0][0], o[0][2][0]) for o in out)), "; by depth of the shallowest door x 36", dict(C(min(o[7]) for o in out)))
    pickle.dump((out, T[False][0], T[True][0]), open(SCR / "rule.pkl", "wb"))


def build(o, P8, P6, tor):
    from build_nosusytop import NoSusy
    from build_planefam import V1A, fix
    _, v, d, n, d2, m, d6, _ = o
    V1 = [V1A, P8[n][0], P6[m][0]]
    return NoSusy(V1, fix(V1, [v, P8[n][1], P6[m][1]]), tor, [d, d2, d6])


def spectra(depth1="20", start="0", seconds="90"):
    """content of the strings inside the rule whose first block has this depth, colour and weak apart (sense 1); three phases"""
    from build_nosusytop import content, loose, net
    from build_planefam import BASE, SM
    out, P8, P6 = pickle.load(open(SCR / "rule.pkl", "rb"))
    use = [o for o in out if o[0][0] == 1 and o[0][2][0] == int(depth1)]
    D = np.vstack([BASE, np.r_[SM[3], np.zeros(14)]])
    f, t0 = SCR / f"spec{depth1}.pkl", time.time()
    res = pickle.load(open(f, "rb")) if start != "0" else {}
    i = int(start)
    while i < len(use) and time.time() - t0 < float(seconds):
        for tor in range(3):
            st = build(use[i], P8, P6, tor)
            c = content(st.f, D)
            assert not st.tachyons, "the rule fails"
            res[i, tor] = (use[i][7], st.name(), net(c), loose(c) + loose(content(st.b, D)), st.anomaly()[0])
        i += 1
    pickle.dump(res, open(f, "wb"))
    print("first block depth", depth1, ": strings done", i, "of", len(use), "; spectra", len(res), "; tachyons 0 in all ; worst cubic sum", f"{max(r[4] for r in res.values()):.0e}")
    q = C()
    for r in res.values():
        fam = {k: r[2].get(k, 0) for k in "QudLe"}
        q["whole families " + str(fam["Q"]) if len(set(fam.values())) == 1 and set(r[2]) <= set("QudLe") else f"net Q {fam['Q']}, other"] += 1
    print("  ", dict(q))
    T = [(k, r[1], r[3]) for k, r in res.items() if all(r[2].get(x) == 3 for x in "QudLe") and set(r[2]) == set("QudLe")]
    print("   three clean families with the usual Y:", len(T), "; loose", sorted(C(t[2] for t in T).items())[:6], T[:4], flush=True)


def distinct():
    """strings of the chosen construction (first block SU(3)^3, depth 20) with net Q = 3, one for each content of charges"""
    from build_nosusytop import content
    from build_planefam import BASE, SM
    out, P8, P6 = pickle.load(open(SCR / "rule.pkl", "rb"))
    use = [o for o in out if o[0][0] == 1 and o[0][2][0] == 20]
    D = np.vstack([BASE, np.r_[SM[3], np.zeros(14)]])
    seen = {}
    for (i, tor), r in pickle.load(open(SCR / "spec20.pkl", "rb")).items():
        if r[2].get("Q", 0) != 3:
            continue
        st = build(use[i], P8, P6, tor)
        k = (st.name(), tuple(sorted(content(st.f, D).items())), tuple(sorted(content(st.b, D).items())))
        seen.setdefault(k, []).append(((i, tor), st, r))
    return [v[0] + (len(v),) for v in seen.values()]


def read(kmax="1.7", cap="4000", seconds="90"):
    """every hypercharge with exactly three net families and k_Y <= kmax; do the fractions confine?"""
    from build_nosusy13 import confined
    from build_planefam import BASE, SM, orth
    from nosusy_e6_scan import solve, species
    from nosusy_z3_class import algebra
    t0, keep = time.time(), []
    Yu = orth(np.r_[SM[3] / 6, np.zeros(14)][None])[0]
    B = orth(BASE)
    for key, st, r, mult in distinct():
        F = np.repeat(st.f.X, st.f.m, 0)
        S = st.b.X
        al = algebra(st.roots)
        c, w = B[:2], B[2:3]
        hid = [(n, x) for n, x in al if np.abs(x @ B.T).max() < 1e-6]
        R = np.vstack([x for _, x in al])
        U = np.linalg.svd(R)[2][np.linalg.matrix_rank(R):]
        U = np.linalg.qr(np.random.default_rng(7).normal(size=(len(U), len(U))))[0] @ U
        sol, cut = solve(species(F, c, w, U), len(U), F.sum(0) @ U.T, cap=int(cap), kmax=float(kmax))
        rows = []
        for y, fr in sol:
            Y = y @ U
            P = np.vstack([F, S])
            q = P @ w[0] / 2 + P @ Y - 2 * (P @ (c[0] + 2 * c[1])) / 3
            q = q - np.round(q)
            rows.append((round(float(2 * Y @ Y), 4), len(fr), int((np.abs(q) > 1e-3).sum()), str(confined(P, q, hid)), Y))
        rows.sort(key=lambda t: (t[3] == "None", t[0], t[1], t[2]))
        keep.append((key, rows))
        q = F @ w[0] / 2 + F @ Yu - 2 * (F @ (c[0] + 2 * c[1])) / 3
        print(key, "x", mult, st.name(), "u1", len(U), "| usual Y: fractions", dict(C(np.abs(np.round(q - np.round(q), 3)).tolist())), "confined by", confined(F, q - np.round(q), hid), "| net", r[2], "|", len(sol), "hypercharges", "cut" if cut else "all", [t[:4] for t in rows[:3]], flush=True)
        if time.time() - t0 > float(seconds):
            print("stopped")
            break
    pickle.dump(keep, open(SCR / f"read{kmax}.pkl", "wb"))


def charge(P, Y):
    """electric charge a state would have after colour confinement, minus the nearest whole number"""
    from build_planefam import BASE, orth
    B = orth(BASE)
    q = P @ B[2] / 2 + P @ Y - 2 * (P @ (B[0] + 2 * B[1])) / 3
    return q - np.round(q)


def look(*idx):
    """strings of the chosen construction in full, usual Y"""
    from build_nosusy13 import confined
    from build_nosusytop import content, flat, short, tops
    from build_planefam import BASE, SM, orth
    from nosusy_z3_class import algebra
    Y = orth(np.r_[SM[3] / 6, np.zeros(14)][None])[0]
    D = np.vstack([BASE, np.r_[SM[3], np.zeros(14)]])
    for key, st, r, mult in distinct():
        if idx and str(key[0]) not in idx:
            continue
        al = algebra(st.roots)
        hid = [(n, x) for n, x in al if np.abs(x @ orth(BASE).T).max() < 1e-6]
        P = np.vstack([st.f.X, st.b.X])
        print("##", key, "x", mult, st.name(), "| depths x 36", r[0], "| tachyons", len(st.tachyons), "| fractions confined by", confined(P, charge(P, Y), hid))
        cf, cb = content(st.f, D), content(st.b, D)
        lf = {k: v for k, v in short(cf).items() if not isinstance(k, tuple)}
        print("   fermions", lf, "\n   scalars (complex)", {k: v for k, v in short(cb).items() if not isinstance(k, tuple)})
        print("   with other charges: fermions", {k: v for k, v in short(cf).items() if isinstance(k, tuple)}, "scalars", {k: v for k, v in short(cb).items() if isinstance(k, tuple)})
        print("   net", r[2], "| first-order masses (kind, number for one Higgs component): how many", dict(tops(st, D)))
        print("   D = 0 with neutral scalars (rank left, roots left, fields):", flat(st, Y), flush=True)


def vacuum(idx="138"):
    """scalars neutral under colour, weak, Y and the three confining SU(3): what they are, D = 0 for the 22 charges and what stays unbroken; and where the Higgs scalars live"""
    from build_nosusy13 import confined
    from build_planefam import BASE, SM, orth
    from nosusy_z3_class import algebra
    from scipy.optimize import linprog
    Y = orth(np.r_[SM[3] / 6, np.zeros(14)][None])[0]
    B = orth(BASE)
    for key, st, _, _ in distinct():
        if str(key[0]) != idx:
            continue
        al = algebra(st.roots)
        P = np.vstack([st.f.X, st.b.X])
        hid = [(n, x) for n, x in al if np.abs(x @ B.T).max() < 1e-6]
        three = np.vstack([x for n, x in hid if n == "A2"])
        print(key, st.name(), "confined by", confined(P, charge(P, Y), hid), "with", sum(n == "A2" for n, _ in hid), "hidden SU(3)")
        X = st.b.X
        h = (np.abs(X @ B[:2].T) < 1e-7).all(1) & (np.abs(X @ B[2]) > .1) & (np.abs(6 * np.abs(X @ Y) - 3) < 1e-6)
        print("   Higgs scalars by sector", dict(C((st.b.nm[i], tuple(st.b.sec[i].tolist()), int(st.b.m[i])) for i in np.flatnonzero(h))))
        n = (np.abs(X @ np.vstack([B, Y]).T) < 1e-7).all(1)
        s1 = n & (np.abs(X @ three.T) < 1e-7).all(1)
        r2 = [x for nm, x in hid if nm == "A1"]
        R = next(x for x in r2 if np.abs(x @ Y).max() > 1e-6)            # the right-handed weak force: the hidden one that carries Y
        print("   neutral scalars", int(st.b.m[n].sum()), "; also neutral under the three SU(3)", int(st.b.m[s1].sum()), "of which with right-handed weak charge", int(st.b.m[s1 & (np.abs(X @ R[0]) > .1)].sum()), {k: v for k, v in C((st.b.nm[i], tuple(np.round(np.array([X[i] @ x[0] for x in r2]), 2).tolist())) for i in np.flatnonzero(s1)).items()})
        tr = st.f.m @ st.f.X
        Q, k, an = X[s1], int(s1.sum()), np.linalg.norm(tr) > 1e-6
        r = linprog(np.r_[np.zeros(k + 1), -np.ones(k)], A_ub=np.hstack([-np.eye(k), np.zeros((k, 1)), np.eye(k)]), b_ub=np.zeros(k), A_eq=np.hstack([Q.T, tr[:, None], np.zeros((22, k))]), b_eq=np.zeros(22), bounds=[(0, None)] * k + [(None, None) if an else (0, 0)] + [(0, 1)] * k, method="highs")
        print("   anomalous U(1) trace", round(float(np.linalg.norm(tr)), 3), "; D = 0 (Cartan part):", r.message if r.status else "yes")
        if r.status == 0:
            on = Q[r.x[k + 1:] > .5]
            rt = st.roots[(np.abs(st.roots @ on.T) < 1e-7).all(1)]
            left = np.linalg.svd(on)[2][np.linalg.matrix_rank(on, tol=1e-6):]
            print("   fields on", len(on), "; unbroken roots", [a for a, _ in algebra(rt)], "; rank left", len(left), "; U(1) left besides Y:", len(left) - sum(len(x) for _, x in algebra(rt)) - 1)


def right():
    """scalars with charge under the unbroken right-handed weak force: only a neutral one could break it above the weak scale"""
    from build_planefam import BASE, SM, orth
    from nosusy_z3_class import algebra
    Y, B = orth(np.r_[SM[3] / 6, np.zeros(14)][None])[0], orth(BASE)
    for key, st, r, mult in distinct():
        R = [x for _, x in algebra(st.roots) if np.abs(x @ B.T).max() < 1e-6 and np.abs(x @ Y).max() > 1e-6]
        X, m = st.b.X, st.b.m
        q = np.abs(X @ R[0][0]) > .1
        white, weak = (np.abs(X @ B[:2].T) < 1e-7).all(1), np.abs(X @ B[2]) > .1
        ne = q & white & ~weak & (np.abs(X @ Y) < 1e-7)
        print(key[0], "x", mult, "| scalars with right-handed weak charge", int(m[q].sum()), "| Higgs components", int(m[q & white & weak].sum()), "| neutral", int(m[ne].sum()), dict(C(st.b.nm[i] for i in np.flatnonzero(ne))), "| net", r[2])


def forces(idx="138"):
    """one loop with the string's own fields at one common mass (W_R included), tree-level string scale; nothing fitted.  Also massless bosons minus fermions"""
    from build_nosusy13 import A0, BSM
    from build_planefam import BASE, SM, orth
    Y = orth(np.r_[SM[3] / 6, np.zeros(14)][None])[0]
    for key, st, _, _ in distinct():
        if str(key[0]) != idx:
            continue
        G = np.vstack([Y, BASE[2] / 2, BASE[0] / 2])                      # Y, T3, colour T3 (roots of norm 2)
        sq = lambda X, m=1, G=G: (((X @ G.T)**2) * np.reshape(m, (-1, 1))).sum(0)    # noqa: E731
        known = np.array([41 / 6, 4 + 1 / 6, 4.])
        wr = np.array([1, 0, 0]) * sq(st.roots)
        parts = {"fermions": 2 / 3 * sq(st.f.X, st.f.m), "scalars": sq(st.b.X, st.b.m) / 3, "W_R": -11 / 3 * wr}
        db = sum(parts.values()) - known
        nb, nf = 2 * (22 + len(st.roots)) + 4 + 2 * int(st.b.m.sum()), 2 * int(st.f.m.sum())
        print(key[0], {k: v.round(3).tolist() for k, v in parts.items()}, "| beyond the known particles", db.round(3).tolist(), "| massless bosons - fermions", nb, "-", nf, "=", nb - nf)
        X = lambda m: np.log(m / 91.2) / 2 / np.pi                          # noqa: E731
        for m in (1e3, 1e10, 1e13, 1e15, 1e16, 1e17):
            M = 2.7e17
            for _ in range(200):
                a = A0 - BSM * X(M) - db * max(0, X(M) - X(m))
                if a.min() <= 0:
                    break
                M = 5.27e17 * (4 * np.pi / a[1])**.5
            z = next((x for x in np.arange(0, 6, .001) if (A0 - BSM * x - db * max(0, x - X(m))).min() <= 0), None)
            print(f"   extra fields at {m:.0e}: " + (f"a coupling blows up at {91.2 * np.exp(2 * np.pi * z):.1e} GeV" if a.min() <= 0 else f"string scale {M:.1e}, 1/a {a.round(1).tolist()}, 1/a_Y asked {5 / 3 * a[1]:.1f}, misses {5 / 3 * a[1] - a[0]:+.1f}; 1/a_3 - 1/a_2 {a[2] - a[1]:+.1f}"))


def save(out):
    """the distinct contents of the chosen construction with their defining data"""
    rows = []
    for key, st, r, mult in distinct():
        rows.append({"number": int(key[0]), "copies": int(mult), "key": repr(key), "depths36": np.array(r[0]).tolist(), "net": {str(k): int(v) for k, v in r[2].items()}, "V1_18": [np.array(x).tolist() for x in st.V1], "V2_18": [np.array(x).tolist() for x in st.V2], "d_quarters": [np.array(x).tolist() for x in st.d]})
    json.dump(rows, open(out, "w"))


def orbs(X, roots, unit=1.):
    """number of orbits of the rows of X under the reflections in the roots (given with norm 2 x unit^2)"""
    key = {tuple(np.round(x, 5).tolist()): i for i, x in enumerate(X + 0.)}
    left, n = set(range(len(X))), 0
    while left:
        st, n = [left.pop()], n + 1
        while st:
            x = X[st.pop()]
            for y in x - (roots @ x / unit**2)[:, None] * roots if len(roots) else ():
                j = key[tuple((np.round(y, 5) + 0.).tolist())]
                if j in left:
                    left.discard(j)
                    st.append(j)
    return n


def hand():
    """the tachyon-free cases of the two earlier reports against the rule"""
    from build_nosusy13 import STR, E, coset, string
    from build_nosusytop import sector
    from build_planefam import R6, ROOTS, keep
    D = Path(__file__).resolve().parents[1] / "data"
    tot = C()
    for nm, z in json.load(open(D / "build_nosusy13.json")).items():
        assert nm in STR
        M = string(nm)
        V, out = E.vec(M.L, M.V), []
        for k in z["kept"]:
            if k["tachyons"]:
                continue
            d = np.array(k["d times 60"]) / 60
            n = {j: sum(len(coset(M.L, w, V + d, j / 3)) for w, _ in M.L.star) for j in range(6)}
            r = M.g @ d
            X = np.vstack([coset(M.L, w, V + d, 5 / 3) for w, _ in M.L.star])
            if not n[5]:
                print(nm, 'no vector of norm 5/3; vectors of norm j/3:', n)
            out.append(("depth" if not any(n.values()) else "empty at 5/3" if not n[5] else "phase only", orbs(X, M.g[np.abs(r - np.round(r)) < 1e-5])))
        tot += C(out)
        print(nm, "(how, orbits of vectors of norm 5/3):", dict(sorted(C(out).items())), flush=True)
    print("the 63:", dict(C(a for a, m in tot.items() for _ in range(m))), "; orbits when saved by the phase", dict(sorted(C(a[1] for a, m in tot.items() for _ in range(m) if a[0] == "phase only").items())))
    out = C()
    for r in json.load(open(D / "build_nosusytop.json")):
        V1, V2, d = ([np.array(x) for x in r[k]] for k in ("V1_18", "V2_18", "d_quarters"))
        m = sum(deep(V1[b], V2[b], d[b][None], b == 2)[0] for b in range(3))
        G = []
        for b in range(3):
            g = keep(V1[b], V2[b], ROOTS if b < 2 else R6)
            G += [np.eye(3, dtype=int)[b][:, None] * x for x in g[(g @ d[b]) % 8 == 0]]
        G = np.array(G).reshape(len(G), -1) / 2
        o = []
        for a in range(3):
            P, _ = sector([V2[b] + a * V1[b] for b in range(3)], d, V1, V2, 60)
            o.append(orbs(P.reshape(len(P), -1) / 108, G) if len(P) else 0)
        out["depth" if min(m) >= 72 else "phase only", tuple(m.tolist()), tuple(o)] += 1
    print("the 18 (how, 36 x depth in the three doors, orbits):", dict(out))


if __name__ == "__main__":
    {"doors": doors, "depth": depth, "list": rule_list, "spectra": spectra, "read": read, "look": look, "vacuum": vacuum, "hand": hand, "right": right, "forces": forces, "save": save}[sys.argv[1]](*sys.argv[2:])
