# ruff: noqa: E501, E741
r"""core-cut: how many forces are really left at the working points of M56, M60, M1 and M43, counted without a fixed cut  (report core-cut.md, R12660 to R12679)

hand : why a cut fails: at a point where D = 0 is solved to an error e, a force that is whole shows a size up to sqrt(e)
m56  : M56 at the 28 values of core-point56, the 27 of core-m56 and the 24 stored sets of core-forces (12 parities, W to three or four fields)
m60  : M60 at A, B, Ac, Bc, Azc (needs `core_third.py build` once in the same CORE_TMP)
baryon : M60: the neutral fields that feel baryon number
m1   : M1 at its 35 stored values
m43  : M43 at its stored 15 values
generic : the generic D = 0 points of core-forces for ten strings of version B: the gap that the old cut did not show
daughter [part parts] : the same for daughter 51 of M43 (= M56), its good parities
Three steps, no cut: (1) charges: integer rank of the charges of the fields that are on; (2) roots: a root r moves a value of charge p only if p + r is the charge of a state of the same multiplet; roots that share no target state with another generator are independent, whatever the sizes;
(3) only where targets are shared, singular values, block by block, and the gap is printed.
Run: PYTHONPATH=../../../src:. CORE_TMP=<scratch> python core_cut.py <command>        (each under a minute)
"""
import json
import os
import sys
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("CORE_DATA", Path(__file__).resolve().parents[1] / "data"))


def load(f):
    return json.loads((DATA / f).read_text())


def rank(A):
    """exact rank of an integer matrix"""
    A = [[Fraction(int(x)) for x in r] for r in A]
    k = 0
    for c in range(len(A[0]) if A else 0):
        p = next((i for i in range(k, len(A)) if A[i][c]), None)
        if p is None:
            continue
        A[k], A[p] = A[p], A[k]
        for i in range(k + 1, len(A)):
            if A[i][c]:
                f = A[i][c] / A[k][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[k], strict=True)]
        k += 1
    return k


def blocks(rows):
    """rows {generator: {target: size}} sorted into groups that share targets"""
    left, out = {g: set(t) for g, t in rows.items() if t}, []
    while left:
        g, t = left.popitem()
        G = [g]
        while m := [h for h, s in left.items() if s & t]:
            for h in m:
                t = t | left.pop(h)
                G.append(h)
        out.append((sorted(G), sorted(t)))
    return out


def gap(s):
    """(number of sizes above the widest gap, last size above, first below); s in falling order"""
    s = np.maximum(np.r_[s, 0.], 1e-17)
    k = int(np.argmax(s[:-1] / s[1:])) + 1
    return k, float(s[k - 1]), float(s[k])


def count(tag, P, on, roots, move, ours):
    """P: integer charges; on: {field: value}; move(r, i): [(target, element)]; ours: number of our generators that act on no value"""
    c = rank([P[i] for i in on])
    n = rank(P)                                                              # commuting forces that act on something
    rows = {a: {} for a in range(len(roots))}
    for a, r in enumerate(roots):
        for i, v in on.items():
            for j, x in move(r, i):
                rows[a][j] = rows[a].get(j, 0) + x * v
    still = [a for a, t in rows.items() if not t]
    B = blocks(rows)
    broken, shared, _worst = 0, [], None
    for G, t in B:
        if len(G) == 1:
            broken += 1
            continue
        s = np.linalg.svd(np.array([[rows[g].get(j, 0) for j in t] for g in G]), compute_uv=False)
        k, hi, lo = gap(s)
        if lo > 1e-9 * hi:
            k = len(s)
        shared.append((len(G), [float(f"{x:.1e}") for x in s]))
        broken += k
    # do roots and commuting charges mix? only if a target of a root is itself a value that is on
    mix = sum(any(j in on for j in t) for t in rows.values())
    print(f"{tag}: values {len(on)}, smallest {min(abs(v) for v in on.values()):.0e}, commuting charges broken {c} of {n} (integer rank) | roots {len(roots)}: untouched by weights {len(still)}, broken {broken}, targets shared by several roots: {shared} | roots whose target is itself on: {mix} | forces left {n - c + len(roots) - broken}, ours {ours}")
    return n - c + len(roots) - broken, still


def hand():
    print("one charge q on two fields of opposite charge: D = |a|^2 - |b|^2 + (rest) = e; with a = b = 0 in truth, a program leaves |a| up to sqrt(e)")
    for e in (1e-14, 1e-20, 1e-24, 1e-30, 1e-60):
        print(f"   error {e:.0e} -> size {e**.5:.0e}")


def m56():
    import core_check70 as C
    at = {}
    for i in range(len(C.P)):
        k = (int(C.K[i]), int(C.SG[i]), int(C.CL[i]), *C.KR[i].tolist(), *C.P[i].tolist())
        at.setdefault(k, []).append(i)
    assert all(len(v) == 1 for v in at.values())
    # by hand: every field and every root has p^2 = 2, so p + r is again massless only if p.r = -1
    pr = C.P @ C.G @ C.ROOTS.T
    print("p^2 of the fields", set(np.round(np.einsum("ia,ab,ib->i", C.P, C.G, C.P), 6)), "| p.r", sorted(set(np.round(pr, 6).ravel().tolist())))
    R = [tuple(r) for r in C.ROOTS]

    def move(r, i):
        j = at.get((int(C.K[i]), int(C.SG[i]), int(C.CL[i]), *C.KR[i].tolist(), *(C.P[i] + np.array(r)).tolist()))
        assert (j is not None) == (round(float(C.P[i] @ C.G @ np.array(r))) == -1)
        return [(j[0], 1.)] if j else []
    d = load("core_m56.json")
    pts = {"28 values (core-point56)": dict(zip(C.ON, C.V.tolist(), strict=True)), "27 values (core-m56)": {int(i): x**.5 for i, x in d["the same with F to 4 fields solved (coefficients 1): [miss at 1e10, X, miss by m_S, proton]"][1].items()}}
    for n, s in enumerate(load("core_forces_51.json")["sets"]):
        pts[f"stored set {n}"] = {int(i): x**.5 for i, x in s["X"].items()}
    kinds = {"Q": (1, 0, 1, 1), "u": (-1, 0, 0, -4), "d": (-1, 0, 0, 2), "L, H_d": (0, 0, 1, -3), "H_u": (0, 0, 1, 3), "e": (0, 0, 0, 6)}
    assert all((C.Q == v).all(1).any() for v in kinds.values())
    for tag, on in pts.items():
        assert not C.Q[list(on)].any()
        # exact: smallest and next size of the commuting part
        n, still = count("M56, " + tag, C.P, on, R, move, 12)
        S = np.array([C.ROOTS[a] for a in still])
        ours = [r for r in S if (abs(r @ C.G @ C.OUR.T) > 1e-9).any()]
        hid = np.array([r for r in S if not (abs(r @ C.G @ C.OUR.T) > 1e-9).any()]).reshape(-1, 22)
        base = np.vstack([C.P[list(on)], C.ROOTS[[tuple(r) in {tuple(x) for x in ours} for r in C.ROOTS]], C.Y[None], hid]).astype(int)
        # commuting charges left that are not ours nor of the hidden roots left: orthogonal to all of these; integer kernel
        ex = 22 - rank(base)
        U = np.linalg.svd(base @ C.G)[2][22 - ex:] if ex else np.zeros((0, 22))
        q = C.P @ C.G @ U.T
        on_ = {k: int((abs(q[(C.Q == v).all(1)]) > 1e-9).any()) if ex else 0 for k, v in kinds.items()}
        hq = {k: int((abs(C.P[(C.Q == v).all(1)] @ C.G @ hid.T) > 1e-9).any()) if len(hid) else 0 for k, v in kinds.items()}
        A = C.P.sum(0)
        print("     ours: roots", len(ours), "| hidden roots left", len(hid), "of rank", rank(hid.astype(int)) if len(hid) else 0, "| extra commuting charges", ex, "acts on", {k for k, v in on_.items() if v} or "no field with the numbers of quark, lepton or Higgs", "| the hidden roots act on", {k for k, v in hq.items() if v} or "none of them", "| D error", f"{abs(np.array([abs(v)**2 for v in on.values()]) @ C.P[list(on)] / 36 + A / 432).max():.0e}")


def m60():
    import core_third as T
    N = T.Neutral()
    P, a = np.round(24 * N.s["P"]).astype(int), T.at(N.s, N.r)
    assert abs(P - 24 * N.s["P"]).max() < 1e-9
    PN = P[[j for _, j in N.w]]
    L, inv, link = T.lines(N), {v: k for k, v in T.NAMES.items()}, {}
    for n, (_, e) in enumerate(L):
        for i, j in e:
            x = T.element(N, L[n][0], i, j)
            link.setdefault((n, 1, i), []).append((j, x))
            link.setdefault((n, -1, j), []).append((i, x))
    roots = [(n, s) for n in range(len(L)) for s in (1, -1)]
    for name, d in load("core_charm60.json")["points"].items():
        on = {(N.find(inv[q], c), k): v for q, c, k, v in d["values [multiplet, component, copy, value]"]}
        Q = np.array([PN[i] for i, _ in on])
        x = np.array(list(on.values()))
        D = max(abs(x**2 @ np.array([N.P[i] for i, _ in on]) + N.anom / 12))
        R = max(abs(sum(T.element(N, r, i, j) * on.get((i, k), 0) * on.get((j, k), 0) for i, j in e for k in range(3))) for r, e in L)
        # the whole matrix: 22 charges of the string and the hidden roots
        rows = {r: {} for r in roots}
        for (i, k), v in on.items():
            for r in roots:
                for j, e in link.get((*r, i), []):
                    rows[r][j, k] = rows[r].get((j, k), 0) + e * v
        B, still = blocks(rows), [r for r, t in rows.items() if not t]
        c = rank(Q)
        print(f"M60, {name}: values {len(on)}, smallest {abs(x).min():.0e}; D error: charges {D:.0e}, roots {R:.0e} | integer rank of the charges {c} of 22 | hidden roots {len(roots)}: untouched by weights {len(still)}")
        # all generators together, charges written on the fields that are on
        U = np.linalg.svd(N.s["P"])[2][:22]
        ix = {f: n for n, f in enumerate(sorted({t for r in rows.values() for t in r} | set(on)))}
        M = np.zeros((22 + len(roots), len(ix)))
        for f, v in on.items():
            M[:22, ix[f]] = U @ N.P[f[0]] * v
        for n, r in enumerate(roots):
            for t, v in rows[r].items():
                M[22 + n, ix[t]] = v
        u, s, _ = np.linalg.svd(M)
        s = np.r_[s, np.zeros(len(M) - len(s))]
        k, hi, lo = gap(s)
        K = u[:, k:].T
        print("     sizes around the gap:", [f"{z:.0e}" for z in s[max(0, k - 3):k + 3]], "| forces left in all:", len(M) - k + 8, "(8 of colour and weak force added), ours 12 | blocks of roots", [len(g) for g, _ in B])
        # which: action of what is left on Q, u, d, L, e and on the neutral fields; baryon number by exact charges
        our = np.vstack([N.r["c"], N.r["w"], N.r["Y"]])
        for n, q in enumerate(K):
            K[n] = q
        rest = np.linalg.svd(np.vstack([(U @ our.T).T @ K[:, :22].T, np.zeros((1, len(K)))]))[2][len(our):] @ K
        rt = [max(abs(q[22:])) for q in np.linalg.svd(rest[:, 22:], full_matrices=False)[2]] if len(rest) else []
        acts = {}
        for m in ("Q", "u", "d", "L", "e", "Hu"):
            v = np.array([abs(rest[:, :22] @ U @ N.s["P"][i]).max() for i in a[m]])
            acts[m] = v.max().round(3)
        b = np.zeros(22)
        ok, b, _ = T.baryon(N, list(on))
        print("     besides ours:", len(rest), "generators; charge on", acts, "| rank of their root part", int((np.linalg.svd(rest[:, 22:])[1] > 1e-6).sum()) if len(rest) else 0, "| baryon number exact on every value:", ok, exact_b(P, PN, a, on, N) if ok else "", len(rt))


def baryon():
    """M60: which neutral fields feel baryon number, are they on, and does the hidden SU(2) left act on ordinary matter"""
    from collections import Counter, defaultdict

    import core_third as T
    N = T.Neutral()
    a, pts = T.at(N.s, N.r), load("core_charm60.json")["points"]
    P = np.round(24 * N.s["P"]).astype(int)
    on = {n: {(N.find({v: k for k, v in T.NAMES.items()}[q], c)) for q, c, _, _ in d["values [multiplet, component, copy, value]"]} for n, d in pts.items()}
    k = {(N.find({v: k for k, v in T.NAMES.items()}[q], c), z): 1. for q, c, z, _ in pts["Azc"]["values [multiplet, component, copy, value]"]}
    b = T.baryon(N, list(k))[1]
    # hidden roots that no value feels, by integers
    G = np.round(24 * np.array([r for r, _ in T.lines(N)])).astype(int)
    print("p.r of all fields and hidden roots:", sorted(set(np.round(N.s["P"] @ G.T / 24, 6).ravel().tolist())))
    for n, s in on.items():
        S = [r for r in G if not (P[[N.w[i][1] for i in s]] @ r).any()]
        print(n, "hidden roots that no value feels:", len(S), "x 2; fields of ordinary matter kind that feel them:", {m: int(sum((P[i] @ r != 0) for i in a[m] for r in S)) for m in ("Q", "u", "d", "L", "e", "Hu", "~d")}, "of", {m: len(a[m]) for m in ("Q", "u", "d", "L", "e", "Hu", "~d")})
    S = next(r for r in G if not (P[[N.w[i][1] for i in on["Azc"]]] @ r).any()) / 24
    D = defaultdict(list)
    for i, (m, _) in enumerate(N.w):
        D[m].append(i)
    out = Counter()
    for m, I in D.items():
        q = Counter(round(float(N.P[i] @ (b - (b @ S) / 2 * S)), 4) + 0. for i in I)
        su2 = sum(abs(N.P[i] @ S) > .5 for i in I)
        out.update({k: 3 * v for k, v in q.items()})
        if any(q):
            print("   ", T.NAMES.get(m, m), "| force left at Azc, charge: components", dict(q), "| members of doublets of the SU(2) left", su2, "| on at", [n for n, s in on.items() if s & set(I)] or "no point")
    print("neutral states by charge under the force left at Azc:", dict(out), "| sum over all fields", round(float(3 * (N.s["P"] @ b).sum()), 6))
    P24 = P[[j for _, j in N.w]]
    V = [P24[i] for i in on["Azc"]]
    print("rank at Azc", rank(V), "| with E:", {f"{T.NAMES.get(m, m)}": rank([*V, *[P24[i] for i in D[m][:1]]]) for m in D if T.NAMES.get(m) in ("E", "E'", "G", "G'")})


def exact_b(P, PN, a, on, N):
    """baryon number is a rational combination of the charges: integer rank of [charges | wanted value] equals the rank of the charges"""
    rows = [[*PN[i], 0] for i, _ in on]
    for k, v in {"Q": 1, "u": -1, "d": -1, "L": 0, "e": 0, "Hu": 0}.items():
        rows += [[*P[i], v] for i in a[k]]
    A = np.array(rows)
    return "by integer ranks: " + str(rank(A[:, :-1]) == rank(A))


def sizes(G, z):
    """sizes of all generators of a core_forces.Group on the values z: (falling singular values, number of generators)"""
    gen = [np.diag(G.M.P @ u) for u in G.U] + [x for m in G.E.values() for x in (m, m.T)]
    s = np.linalg.svd(np.array([m @ z for m in gen]).T)[1]
    return np.r_[s, np.zeros(max(0, len(gen) - len(s)))]


def generic(seeds="1"):
    """the generic D = 0 points behind R11720 and R11722: count at the widest gap against the old cut of 1e-6"""
    import core_forces as F
    from sixth_susy_parity import parities
    for n, M, Z in F.strings():
        G, sm = F.Group(M), np.vstack([M.c, M.w, M.Y[None]])
        N = np.flatnonzero((np.abs(M.P @ sm.T) < 1e-6).all(1))
        for z0 in [None, *Z]:
            on = N if z0 is None else N[~(parities(M)[1] @ np.array(z0) % 2).astype(bool)[N]]
            for seed in range(int(seeds) if n != "M43" else 4):
                v, z = G.solve(on, seed=seed)
                s = sizes(G, z)
                k, hi, lo = gap(s)
                print(n, "all neutral fields" if z0 is None else "even under the parity", len(on), f"| relative error of D^2 {v:.0e} | forces left: old cut {int((s < 1e-6).sum())}, at the gap {len(s) - k} of {len(s)} | sizes at the gap {hi:.0e}, {lo:.0e}", flush=True)


def m43():
    """the stored set of 15 values of M43 (R11723): integer rank and roots by weights"""
    import core_forces as F
    M = next(m for n, m, _ in F.strings() if n == "M43")
    on = sorted(map(int, F.load("few_values.json")["M43 one free scale, after swaps (few_values_swap.py, stopped after 381 tries)"][0]["X"]))
    P, at = np.round(720 * M.P).astype(int), {}
    assert abs(P - 720 * M.P).max() < 1e-6
    for i in range(len(P)):
        at[tuple(np.round(720 * np.r_[M.P[i], M.k[i], M.h[i]]).astype(int))] = i
    R = [tuple(r) for r in np.round(720 * M.g).astype(int)]

    def move(r, i):
        j = at.get(tuple(np.round(720 * np.r_[M.P[i] + np.array(r) / 720, M.k[i], M.h[i]]).astype(int)))
        return [] if j is None else [(j, 1.)]
    x = F.load("few_values.json")["M43 one free scale, after swaps (few_values_swap.py, stopped after 381 tries)"][0]["X"]
    count("M43, 15 values", P, {i: x[str(i)]**.5 for i in on}, R, move, 12)


def daughter(part="0", parts="1", seed="0"):
    """daughter 51 of M43 = M56: the generic D = 0 points of the good parities (every extra d odd)"""
    from collections import Counter

    import core_forces as F
    from one_heavy_children_screen import build
    from scipy.optimize import linprog
    from sixth_lattices_tests import model
    from sixth_susy_parity import parities
    D = F.load("m43_shift.json")
    p, r = D["parent"], next(r for r in D["daughters"] if r["content"] == 51)
    M0 = model("d4", p | {"y": np.array(p["y"]), "V": tuple(p["V"])})
    M = build(M0.L, tuple(p["V"]), np.array(r["l"]), r["k"], M0.c, M0.w, np.array(r["Y"]))
    _, X, Z = parities(M)
    G, N, seen, T = F.Group(M), M.at["N"], {}, Counter()
    known = np.concatenate([M.at[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")])
    for z in Z:
        o = (X @ z % 2).astype(bool)
        if o[M.at["d"]].all() and o[M.at["~d"]].all():
            seen.setdefault((o[N].tobytes(), o[known].tobytes()), o)
    sets = sorted({tuple(N[~o[N]].tolist()) for o in seen.values()})
    print("parities with every d odd", len(seen), "| different sets of even neutral fields", len(sets), flush=True)
    k0 = F.known_matter(M)
    E = [x[np.ix_(k0, k0)] for m in G.E.values() for x in (m, m.T)]
    probe = np.random.default_rng(5).normal(size=(len(k0), 6))
    dia = np.array([((M.P[k0] @ u)[:, None] * probe).ravel() for u in G.U])
    A = np.vstack([dia, [(x @ probe).ravel() for x in E]])                                   # action of every generator on ordinary matter, seen by six random vectors
    inside = [i for i, x in enumerate(x for x in G.E for _ in (0, 1)) if abs((q := np.array(x) / 720) @ M.Y) < 1e-6 and F.in_sm(M, q)]
    ours = np.vstack([np.vstack([M.c, M.w, M.Y[None]]) @ G.U.T @ dia, A[len(G.U):][inside]])
    gen = [np.diag(M.P @ u) for u in G.U] + [x for m in G.E.values() for x in (m, m.T)]
    worst = (1., 0.)
    for a, on in enumerate(sets):
        if a % int(parts) != int(part):
            continue
        on = np.array(on)
        H, b = G.U @ M.P[on].T, -G.U @ G.anom / 12
        if linprog(np.zeros(len(on)), A_eq=H, b_eq=b, bounds=[(0, None)] * len(on)).status == 2:
            T[len(on), "no D = 0 already for the commuting charges"] += 1
            continue
        for t in range(4):
            v, z = G.solve(on, tries=1, seed=int(seed) + 10 * t)
            if v < 1e-20:
                break
        else:
            T[len(on), "no D = 0 found in 4 starts"] += 1
            continue
        V, s, _ = np.linalg.svd(np.array([m @ z for m in gen]))
        s = np.r_[s, np.zeros(len(gen) - len(s))] if len(s) < len(gen) else s
        k, hi, lo = gap(s)
        L = V[:, k:].conj().T @ A
        act = tuple(int(np.linalg.matrix_rank(x, tol=1e-6)) for x in (ours, np.vstack([ours, L])))
        T[len(on), f"old cut {int((s < 1e-6).sum())}, gap {len(s) - k}", "independent on ordinary matter: ours, all", act] += 1
        worst = min(worst[0], hi), max(worst[1], lo)
    print(*sorted(T.items(), key=str), sep="\n")
    print("smallest size counted as broken, largest counted as whole:", worst)


def m1():
    d, v = load("a2cubed_551D40AD725A_fields.json"), load("m1_exact_vacuum.json")
    gens, f, G = load("chosen_551d_quartic.json")["generators"], d["fields"], np.array(d["gram"])
    q = np.array([x["charge"] for x in f])
    name = [f"{x['m']}.{x['h']}" for x in f]
    on = {name.index(n): np.exp(complex(*x)) for n, x in zip(v["names"], v["vevs"], strict=True)}
    link = {}
    for a, (_, l) in enumerate(gens):
        for i, j, re, im in l:
            link.setdefault((a, int(j)), []).append((int(i), complex(re, im)))
    n, still = count("M1, 35 values", q, on, list(range(16)), lambda r, i: link.get((r, i), []), 12)
    sm = np.array(d["sm roots a, b, w"])
    ours = [a for a in range(16) if (abs(np.array(gens[a][0]) @ G @ sm.T) > 1e-6).any()]
    print("     ours: roots", len(ours), "all untouched:", set(ours) <= set(still), "| hidden roots untouched", [gens[a][0][:6] for a in still if a not in ours])
    y = np.array(d["6Y functional (6 q gram y / 432)"])
    Y = np.round(3 * y * 432 * 1).astype(int)
    base = np.vstack([q[list(on)], sm, Y[None]])
    print("     sum of ranks: values", rank(q[list(on)]), "+ colour 2 + weak 1 + Y 1; all together", rank(np.vstack([q[list(on)], sm])), "(with colour and weak),", rank(base), "(and Y) of 22")
    ch = np.array(v["check"]["charges"]).T
    print("     stored charge table agrees with the fields:", bool((ch == q[list(on)]).all()))


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    globals()[sys.argv[1]](*sys.argv[2:])
