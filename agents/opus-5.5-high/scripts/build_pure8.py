# ruff: noqa: E501, E741
"""build-pure8: a second operation of order three on the 27 strings of build_pure.py  (report build-pure8.md)

phases : free phases of the pair (1,1,2)/6 and a turn of a third, and what an order-three cut leaves of the hidden E6
pure NAME SCAN OUT.json [A B]: strings of sixth_lattices_scan.cpp (NAME = D4^5, A5^4, A4^5) with one block that the turn leaves whole: matter of that block
cand TAG SOL CMAX KMAX : for the pure strings (TAG d4, a5, a4; SOL = output of the scan with PURE set): what D = 0 leaves, loose charges, first-order u d d, Q L d, L L e, and whether forces and brake agree
light, one, meet : first-order terms by Higgs, vacuum with parity, and meeting of the forces of single strings
turns  : which turns of the E6 lattice commute with (1,1,2)/6 and keep one supersymmetry (all 51840 elements of the Weyl group)
"""
import collections
import itertools
import sys

import numpy as np

C = collections.Counter


def e6():
    e = np.eye(8)
    return np.array([(e[0] + e[7] - e[1:7].sum(0)) / 2, e[0] + e[1]] + [e[i + 1] - e[i] for i in range(4)])


def phases():
    for w in ((0, 1, 2), (1, 2, 0)):
        pl = [(a, b) for a, b in zip((1, 1, 4), w, strict=True)]
        no = {((s * a) % 6, (s * b) % 3) for a, b in pl for s in (1, -1)} | {(0, 0)}
        free = [x for x in itertools.product(range(6), range(3)) if x not in no]
        print("second turn", w, "/3: matter phases", sorted(no - {(0, 0)}), "free", free)
        print("   phases (0, any) and (3, any) free:", all((a, b) in free for a in (0, 3) for b in range(3) if (a, b) != (0, 0)))


def weyl():
    S = e6()
    G = S @ S.T
    gen = []
    for i in range(6):                                                            # in the basis of simple roots, on the coefficients
        M = np.eye(6, dtype=int)
        M[:, i] -= np.round(G[:, i]).astype(int)
        gen.append(M)
    seen, new = {np.eye(6, dtype=int).tobytes()}, [np.eye(6, dtype=int)]
    allm = list(new)
    while new:
        nxt = []
        for m in new:
            for g in gen:
                x = m @ g
                k = x.tobytes()
                if k not in seen:
                    seen.add(k)
                    nxt.append(x)
        allm += nxt
        new = nxt
    return np.array(allm)


def poly(M):
    return tuple(np.round(np.poly(M)).astype(int).tolist())


def angles(M):
    a = np.sort(np.round(np.angle(np.linalg.eigvals(M)) / 2 / np.pi * 6, 3) % 6)
    return tuple(np.round(a).astype(int).tolist())


def turns():
    W = weyl()
    print("elements of the Weyl group", len(W))
    want = tuple(sorted((1, 1, 2, 4, 5, 5)))
    tr = np.trace(W, axis1=1, axis2=2)
    th = next(m for m in W[tr == 1] if angles(m) == want and (np.linalg.matrix_power(m, 6) == np.eye(6)).all())
    for name, H in (("proper", W), ("with minus one (needs a turn on the left)", -W)):
        Z = H[(H @ th == th @ H).all((1, 2))]
        w, U = np.linalg.eig(th.astype(float))
        print(name, ": commute with the turn", len(Z))
        hol = [np.abs(w - np.exp(2j * np.pi * q)) < 1e-6 for q in (1 / 6, 1 / 3)]        # holomorphic: the two planes at 1/6 and the one at -1/3
        c = C()
        for z in Z:
            n = next(k for k in range(1, 40) if (np.linalg.matrix_power(z, k) == np.eye(6)).all())
            A = np.linalg.inv(U) @ z @ U
            two, one = np.linalg.eigvals(A[np.ix_(hol[0], hol[0])]), np.conj(A[np.ix_(hol[1], hol[1])][0, 0])
            susy = abs(two.prod() * one - 1) < 1e-6
            ph = tuple(sorted(np.round(np.angle(two) / 2 / np.pi * 36).astype(int) % 36)), int(np.round(np.angle(one) / 2 / np.pi * 36)) % 36
            c[n, ph, bool(susy)] += 1
        for k, m in sorted(c.items()):
            print("    order", k[0], "turn of the two equal planes and of the third, in 36ths", k[1], "one supersymmetry kept" if k[2] else "breaks it", m)


def pure(name, path, out, a="0", b="1", secs="100"):
    import json
    import time

    import sixth_lattices_engine as Q
    from sixth_susy_engine import chirals
    t0, L = time.time(), Q.E.Left(name)
    rows = collections.defaultdict(list)
    for l in open(path):
        rows[tuple(map(int, l.split("|")[0].split()))].append(l.strip())
    keys = sorted(rows)[int(a)::int(b)]
    size = {t: len(Q.E.comp(t)[0]) for t in set(L.types)}
    full = {t: {i for i, x in enumerate(Q.E.comp(t)[4]) if (abs(Q.E.comp(t)[0] @ x[1] - np.round(Q.E.comp(t)[0] @ x[1])) < 1e-6).all()} for t in ("D4", "A5", "A4") if t in size}
    c, good = C(), []
    for n, V in enumerate(keys):
        if time.time() - t0 > float(secs):
            print("STOPPED at", n, "of", len(keys))
            break
        X = np.array([x[1] for x in chirals(L, V)])
        best = None
        for i, t in enumerate(L.types):
            if t in full and V[i] in full[t]:
                r = Q.E.comp(t)[0][0]
                m = round(float(((X[:, L.off[i]:L.off[i + 1]] @ r)**2).sum()) / 2, 2)
                best = m if best is None else min(best, m)
        c[best] += 1
        if best == 0:
            good.append((V, float(abs(X.sum(0)).max()), rows[V]))
    print(name, "shifts with a whole block and three families", len(keys), "seconds", round(time.time() - t0), "; index of the matter of the whole block:", sorted(c.items(), key=str)[:12])
    print("   without matter", len(good), "hypercharges", C(round(float(l.split("|")[4].split()[0]), 3) for g in good for l in g[2]).most_common(20))
    json.dump(good, open(out, "w"))


def rise(m, pairs, kY, cox, top=17.7, factor=1.):
    """least error of the three forces with superpartners at m (GeV), the coupling asked by the pure force, and one free mass for every kind of extra pair; one loop.  pairs: (b3, b2, bY, number)"""
    from scipy.optimize import linprog
    l10, L = np.log(10) / 2 / np.pi, np.log10
    a = np.array([1 / .1180, 127.95 * .23122, 127.95 * (1 - .23122)])
    a = a + l10 * (np.array([7, 19 / 6, -41 / 6]) * (L(m) - L(91.19)) + np.array([3, -1, -11]) * (top - L(m)))
    lo, hi = .5, 200.
    for _ in range(100):                                                          # 1/alpha from the brake: m = 1.1e18 sqrt(y) exp(-2 pi y / C)
        y = (lo + hi) / 2
        lo, hi = (y, hi) if 1.1e18 * y**.5 * np.exp(-2 * np.pi * y / cox) > m * factor and y > cox / 12.6 else (lo, y)
    k = np.array([1, 1, kY])
    B = np.array([[p[i] / k[i] * l10 for p in pairs] for i in range(3)])
    n, span = len(pairs), top - L(m)
    r = linprog(np.r_[np.zeros(n), 1], A_ub=np.block([[B, -np.ones((3, 1))], [-B, -np.ones((3, 1))]]), b_ub=np.r_[a / k - y, y - a / k], bounds=[(0, p[3] * span) for p in pairs] + [(0, None)], method="highs")
    return y, a / k, r.x[-1], r.x[:-1]


def cand(tag, path, cmax="6", kmax="2.7"):
    import warnings

    import sixth_lattices_tests as T
    from nosusy_e6_scan import fractional
    from scipy.optimize import linprog
    from sixth_susy_yukawa import masses
    warnings.filterwarnings("ignore")
    T.Q.SCAN.NAME.setdefault("a4", "A4^5")
    seen = set()
    for r in T.read(path):
        M0 = r["V"], tuple(np.round(r["y"], 5))
        if r["kY"] > float(kmax) or M0 in seen:
            continue
        seen.add(M0)
        M = T.model(tag, r)
        X, Y, g = M.P, M.Y, M.g
        ours = np.vstack([M.c, M.w, Y])
        N = X[(abs(X @ ours.T) < 1e-6).all(1)]
        n = len(N)
        q = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), A_eq=np.hstack([N.T, np.zeros((N.shape[1], n))]), b_eq=np.zeros(N.shape[1]), bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
        on = N[q.x[n:] > .5]
        keep = g[(abs(g @ on.T) < 1e-5).all(1)]
        rank = 22 - int(np.linalg.matrix_rank(on, tol=1e-5))
        fr = fractional(X, M.c, M.w, Y)
        P = X[:, None] @ np.array([M.c[0], M.c[1], M.w[0], 6 * Y]).T
        P = np.round(P[:, 0], 2) + 0.
        cnt = C(map(tuple, P.tolist()))
        # kinds of extra pairs: (colour, weak, 6Y)
        dim = {}
        for (a, b, w, y), k in cnt.items():
            if (a, b) in ((1, 0), (0, 1), (0, 0)) and w >= 0:
                t = {(1, 0): 3, (0, 1): -3, (0, 0): 1}[int(a), int(b)], int(w) + 1, y
                dim[t] = dim.get(t, 0) + k
        for t in list(dim):
            if t[1] == 1 and abs(t[0]) == 1:
                pass
        pairs, names = [], []
        for (c3, w, y), k in sorted(dim.items()):
            o = (-c3 if abs(c3) == 3 else 1, w, -y + 0.)
            if (o, (c3, w, y)) in names or o == (c3, w, y) and y == 0 and c3 == 1 and w == 1:
                continue
            m = k / 2 if o == (c3, w, y) else min(k, dim.get(o, 0))
            if (c3, w, y) in ((1, 2, 3.), (1, 2, -3.)):
                m -= 1                                                            # one Higgs pair stays light
            if m > 0:
                names.append(((c3, w, y), o))
                d3 = abs(c3)
                pairs.append(((w if d3 == 3 else 0), (d3 if w == 2 else 0), 2 * d3 * w * (y / 6)**2, m))
        # u d d with the three colours, all copies
        at = M.at
        d1 = {z: np.flatnonzero((np.round(X @ M.c.T) == z).all(1) & (abs(X @ M.w[0]) < .1) & (abs(6 * X @ Y - 2) < 1e-3)) for z in ((1, -1), (0, 1))}
        udd, qld, lle = len(M.cubic(at["u"], d1[1, -1], d1[0, 1])), M.cubic(at["Q-"], at["d"], at["L+"]), M.cubic(at["e"], at["L-"], at["L+"])
        ms = masses(M)
        print(r["V"], "k_Y", round(r["kY"], 3), "extra Q u d e", r["Qb"], r["xu"], r["xd"], r["xe"], "| trace", round(float(abs(X.sum(0)).max()), 9), "| D = 0 leaves rank", rank, [len(b) for b in blocks(keep)], "roots per force; fields on", len(on), "| loose", int(fr.sum()), "without hidden charge", r["loose"],
              "| up down lepton at first order (any Higgs, one Higgs)", ms["up"][:2], ms["down"][:2], ms["lepton"][:2], "| terms u d d", udd, "Q L d", len(qld), "with doublets", len({z[2] for z in qld}), "L L e", len(lle), flush=True)
        best = min(((e, m, y, a, t) for m in 10**np.arange(6., 13., .2) for y, a, e, t in [rise(m, pairs, r["kY"], float(cmax))]), key=lambda z: (z[0] > .5, z[1] if z[0] <= .5 else z[0]))
        e, m, y, a, t = best
        print("    forces and brake together: least error", round(e, 2), "at superpartners", f"{m:.1e}", "GeV, 1/alpha", round(y, 1), "; without extra pairs", a.round(1).tolist(), "; decades x number asked", {str(nm[0]): round(float(z), 1) for nm, z in zip(names, t, strict=True) if z > .05})


def meet(kY, cox, *pairs):
    """Window of superpartner masses for given pairs "colour weak 6Y number", the brake good to a factor 5."""
    P = []
    for t in pairs:
        c, w, y, n = map(float, t.split(","))
        P.append((w if c == 3 else 0, c if w == 2 else 0, 2 * c * w * (y / 6)**2, n))
    for f in (.2, .5, 1., 2., 5.):
        r = [(m, *rise(m, P, float(kY), float(cox), factor=f)) for m in 10**np.arange(5., 13., .1)]
        b, ok = min(r, key=lambda z: z[3]), [z[0] for z in r if z[3] <= .3]
        print("brake x", f, "| least error", round(b[3], 2), "at", f"{b[0]:.1e}", "1/alpha", round(b[1], 1), "decades x number", b[4].round(1).tolist(), "| error under 0.3 for superpartners", (f"{min(ok):.1e}", f"{max(ok):.1e}") if ok else None)


def one(path, kY, extra, only=""):
    """One pure string (row of the scan with this k_Y, these extra pairs "u,d,e" and one top at first order): masses of every pair with all the neutral fields of D = 0 on, fractional ones included; then with an exact parity (sixth_lattices_parity.study)."""
    import warnings

    import sixth_lattices_parity as PA
    import sixth_lattices_tests as T
    from nosusy_e6_scan import fractional
    from sixth_susy_vacuum import Vac
    warnings.filterwarnings("ignore")
    x = tuple(map(int, extra.split(",")))
    for r in T.read(path):
        if abs(r["kY"] - float(kY)) > 1e-3 or (r["xu"], r["xd"], r["xe"]) != x or not r["up"] or only and str(r["V"]) != only:
            continue
        M = T.model("d4", r)
        v = Vac(M, ())
        print(r["V"], r["kY"], "Y", r["y"].round(4).tolist(), "solvable", v.solvable())
        v.prepare()
        print("  pairs", v.pairs(), "quarks", v.quarks())
        X, S = M.P, np.vstack([M.c, M.w])
        fr = np.flatnonzero(fractional(X, M.c, M.w, M.Y))
        cl = {}
        for i in fr:
            q = tuple(np.round(np.r_[X[i] @ S.T, 6 * X[i] @ M.Y], 3) + 0.)
            cl.setdefault(q, []).append(i)
        bad = 0
        for q, I in cl.items():
            J = cl.get(tuple(-np.array(q) + 0.), [])
            m = v.match(v.table(np.array(I), np.array(J))) if J else 0
            bad += len(I) - m
        print("  fractional", len(fr), "without a mass term at any order", bad, "electric charges", dict(C(np.round(abs(X[fr] @ (M.Y + M.w[0] / 2)), 3).tolist())))
        o = {k: r[k] for k in ("V", "c", "w", "kY")} | {"y": r["y"].tolist(), "confining": [f"{n}:{i}" for i, (n, s) in enumerate(M.al) if i not in (M.ic, M.iw) and np.abs(M.P @ s.T).max() < 1e-6]}
        print("  forces without matter", o["confining"])
        out = PA.study("d4", o, most=60, keep=1, fast=False)
        for m in out["models"]:
            if m["leftover"] == 1:
                left(M, np.array(m["z"]), o["confining"])
            print("   model", {k: m[k] for k in m if k not in ("z", "rules", "pairs")})


def light(path, *which):
    """Strings "V;kY;u,d,e": first-order up terms Higgs by Higgs, and what D = 0 leaves when every neutral field that gives a coloured or a hypercharge-free pair its first-order mass is off."""
    import warnings

    import sixth_lattices_tests as T
    from scipy.optimize import linprog
    warnings.filterwarnings("ignore")
    rows = T.read(path)
    for t in which:
        V, k, x = t.split(";")
        r = next(r for r in rows if r["V"] == tuple(map(int, V.split(","))) and abs(r["kY"] - float(k)) < 1e-3 and (r["xu"], r["xd"], r["xe"]) == tuple(map(int, x.split(","))) and r["up"])
        M = T.model("d4", r)
        X, a = M.P, M.at
        print(r["V"], r["kY"], x)
        by = {}
        for i, j, h in M.cubic(a["Q+"], a["u"], a["Hu-"]):
            by.setdefault(int(h), []).append((int(i), int(j)))
        print("   up terms by Higgs (of", len(a["Hu-"]), "):", by)
        c, w, y = np.round(X @ M.c.T).astype(int), np.round(X @ M.w[0]).astype(int), np.round(6 * X @ M.Y, 2) + 0.
        kinds = {}
        for nm, z, zb, wb in (("(3,1)", (1, 0), (-1, 0), 0), ("(1,2)", (0, 0), (0, 0), -1)):
            I, J = np.flatnonzero((c == z).all(1) & (w == -wb)), np.flatnonzero((c == zb).all(1) & (w == wb))
            for v in sorted(set(y[I])):
                if nm == "(1,2)" and v != 0:
                    continue
                A, B = I[y[I] == v], J[y[J] == -v]
                if len(A) and len(B):
                    kinds[nm, float(v)] = len(A), len(B), {int(q[2]) for q in M.cubic(A, B, a["N"])}
        off = set().union(*(q[2] for q in kinds.values()))
        print("   pairs: copies, mirrors, neutral fields that give them mass at first order", {k: (*q[:2], len(q[2])) for k, q in kinds.items()}, "of", len(a["N"]))
        for nm, F in (("all neutral", set()), ("none of those", off)):
            N = X[[i for n, i in enumerate(a["N"]) if n not in F]]
            n = len(N)
            q = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]), b_ub=np.zeros(n), A_eq=np.hstack([N.T, np.zeros((N.shape[1], n))]), b_eq=np.zeros(N.shape[1]), bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
            on = N[q.x[n:] > .5]
            print("   ", nm, "on:", len(on), "of", n, "| rank left", 22 - (int(np.linalg.matrix_rank(on, tol=1e-5)) if len(on) else 0), "ours and the pure one take 8")


def left(M, z, names):
    """The one U(1) besides hypercharge that the even neutral fields leave: charge of every kind of field, scaled to 1 on the lepton singlets."""
    from sixth_lattices_parity import parities
    from sixth_susy_parity import Even
    X = parities(M)[1]
    odd = (X @ z % 2).astype(bool)
    v = Even(M, odd, names).prepare()
    S = np.vstack([M.c, M.w, v.p[v.i], *[M.al[int(n.split(":")[1])][1] for n in names]])
    _, w, V = np.linalg.svd(np.vstack([S, M.Y]))
    full = np.linalg.svd(np.vstack([M.g, M.P]), full_matrices=False)[2][:22]
    Z = full.T @ np.linalg.svd(np.vstack([S, M.Y]) @ full.T)[2][-1]
    q = M.P @ Z
    q = q / np.abs(q[M.at["e"]]).max()
    # add hypercharge so that the quark doublets have 1/3 of the lepton singlets
    a, Y = M.at, M.P @ M.Y
    A = np.array([[q[a["Q+"][odd[a["Q+"]]]].mean(), Y[a["Q+"][0]]], [q[a["e"][odd[a["e"]]]].mean(), Y[a["e"][0]]]])
    b = np.linalg.solve(A, [1 / 3, 1])
    B = b[0] * q + b[1] * Y
    print("   the U(1) left, on odd and on even fields:", {k: [dict(C(np.round(B[a[k][odd[a[k]] == o]], 3).tolist())) for o in (True, False)] for k in ("Q+", "u", "d", "e", "L-", "Hu-", "N")}, "trace", round(float(B.sum()), 6))


def blocks(R):
    left, out = list(range(len(R))), []
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop()
            c.append(a)
            n = [b for b in left if abs(R[a] @ R[b]) > 1e-4]
            left = [b for b in left if b not in n]
            st += n
        out.append(R[c])
    return sorted(out, key=len, reverse=True)


if __name__ == "__main__":
    print("==", sys.argv[1], flush=True)
    dict(phases=phases, turns=turns, pure=pure, cand=cand, one=one, meet=meet, light=light)[sys.argv[1]](*sys.argv[2:])
