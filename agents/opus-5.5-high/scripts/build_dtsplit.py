# ruff: noqa: E501, E731, E741, N803, N806
"""build-dtsplit: one-loop masses of the forced triplets and of the Higgs where the families are planes (report build-dtsplit.md)

Needs build_onetest.py (branch build-nosusytop), build_onebest.py, build_oneturn.py and its list build_oneturn_strings.txt (branch build-excess) on the path
rule LIST NUMBERS   : counting rule, term by term, for T1, T2, H3 of the strings (numbers, or a-b)
pairs LIST N ..     : fermion pairs joined by T1 and H3, by box and name, and clashes with the odd scalars
exact LIST N IDS .. : exact one-loop masses of scalars IDS of string N
twelve LIST NUM:PLACE: string of order twelve (build_twelve.py and its list): scalars of box 0 made by Q Q and u e, ordinary part of the rule
groups LIST N       : rule for every scalar; least mean mass of the groups of total charge zero, with and without colour, with each of the three
"""
import ast
import collections
import itertools
import sys
import time

import build_loop20 as L20
import build_onetest as OT
import numpy as np
from build_choose import Rule
from build_planeamp import Matter, strings

C = collections.Counter


def get(path, num):
    z = next(r for r in strings(path) if r[0] == int(num))
    return Matter(z[2], z[3])


def trio(M):
    """weights of T1, T2, H3: as sums of two left-handed fields of the tens"""
    out = {}
    for i, j in itertools.combinations(np.flatnonzero(M.plane), 2):
        a, b = sorted((M.name[i], M.name[j]))
        k = {("Q2", "Q3"): "T1", ("Q1", "Q3"): "T2", ("Q1", "u2"): "H3"}.get((a, b))
        if k and k not in out and abs(M.P[i] @ M.P[j] + 1) < 1e-6:
            out[k] = tuple(M.w[i] + M.w[j]), tuple(M.lab[i] + M.lab[j])
    return out


def find(M, Q):
    """indices in the scalar list of Rule (signs of M.P are those of Place: turned)"""
    o = {}
    for k, (w, _r) in trio(M).items():
        for i in np.flatnonzero((Q.w == -np.array(w)).all(1)):
            l = Q.r[i][6:]
            if np.abs(Q.r[i][:6]).max() < 1e-9 and np.argmax(np.abs(l)) == {"T1": 0, "T2": 1, "H3": 2}[k] and abs(l).sum() == 6:
                o[k] = int(i)
    return o


def parts(M, Q, i):
    """S ordinary split: trace, force partners, products, itself; odd; force; pairs by boxes"""
    import build_choose as B
    h = Q.hand[i]
    o = np.flatnonzero(Q.hand == (h or 6))
    tr, ro, n = (Q.p[o] @ Q.p[i]).sum() / 2, Q.root[i, o].sum() / 2, Q.N[i, o].sum()
    a, b = Q.scalars(i)
    return dict(trace=tr, partners=ro, products=n, own=1., check=a - tr - ro - n - 1, odd=b, C=Q.C[i], F=Q.F[i], m=(a + b + 1.5 * Q.C[i] - 2 * Q.F[i]), m2=B.U * (a + b + 1.5 * Q.C[i] - 2 * Q.F[i]))


def rule(path, *nums):
    t0 = time.time()
    for x in nums:
        for n in range(int(x.split("-")[0]), int(x.split("-")[-1]) + 1):
            try:
                M = get(path, n)
            except StopIteration:
                continue
            if not (M.plane > 0).any():
                continue
            Q = Rule(M.p.s)
            f = find(M, Q)
            D = {k: parts(M, Q, i) for k, i in sorted(f.items())}
            print(n, "|", " | ".join(k + f" id {f[k]} " + " ".join(f"{a} {float(v):.3f}" for a, v in d.items()) for k, d in D.items()), "|", round(time.time() - t0), "s", flush=True)


def pairs(path, *nums):
    for n in nums:
        M = get(path, n)
        Q = Rule(M.p.s)
        pf, rf, sf = M.p.s.out["f"]
        w = np.round(72 * pf).astype(int)
        at = {tuple(a) + tuple(b): i for i, (a, b) in enumerate(zip(w.tolist(), rf.tolist(), strict=True))}
        for k, i in sorted(find(M, Q).items()):
            out = C()
            for s in (1, -1):
                W, R = s * Q.w[i], s * Q.r[i]
                for a in range(len(w)):
                    b = at.get(tuple((W - w[a]).tolist()) + tuple((R - rf[a]).tolist()))
                    if b is not None and b > a:
                        out[tuple(sorted((int(sf[a, 0]), int(sf[b, 0])))), tuple(sorted((M.name[a], M.name[b])))] += 1
            z = np.array([j for j in np.flatnonzero(Q.hand == 0) if j < Q.conj[j]])
            K = Q.contact(i, z) + 1.5 * (Q.root[i, z] | Q.root[i, Q.conj[z]])
            print(n, k, "pairs", dict(out), "| odd contacts", C(np.round(K, 3).tolist()), "boxes", C(Q.sec[z][:, 0].tolist()), flush=True)


def exact(path, num, only, n1="8", n2="16", nx="5", ny="3", NX="8", NY="6", tail="3", d="2e-3"):
    """exact one-loop masses, program of build-onetest (masses), for the scalars asked"""
    M = get(path, num)
    s, t0 = M.p.s, time.time()
    S, Q = OT.Loop(s), Rule(s)
    _, r6, cur = L20.current()
    p = s.out["s"][0]
    R = np.c_[s.out["s"][1][:, :6] / 6 @ np.linalg.inv(S.SR).T, np.zeros(len(p)), s.out["s"][1][:, 6:] / 6]
    G = L20.Grid(int(n1), int(n2), float(tail), nx=int(nx), ny=int(ny), NX=int(NX), NY=int(NY))
    if float(d) != G.d:
        e, G.d = float(d) / G.d, float(d)
        z = G.z.reshape(-1, G.n)
        z[:, 1:4] *= e
        G.z = z.ravel()
    lt, rt = L20.Theta(G.tau, G.z), L20.Theta(-G.tau.conj(), -G.z.conj())
    fr = lambda P: np.r_[P[:6] @ S.FR, P[6:]]
    last = None
    f = {v: k for k, v in find(M, Q).items()}
    todo = sorted((int(x) for x in only.split(",")), key=lambda a: tuple(np.round(R[a], 4))) if only != "trio" else sorted(f)
    for a in todo:
        k = tuple(np.round(R[a], 4))
        if k != last:
            Ps, _ = L20.picture(R[a, :6], R[a, 6:], r6, cur, S.x)
            rt.memo.clear()
            tab, last = [S.rights(rt, [(fr(P), w) for P, w in Ps]), S.rights(rt, [(fr(R[a]), 1.)])], k
        lt.memo.clear()
        A = S.lefts(lt, p[a] @ S.FL)
        m, c, *_ = G.total(*[sum(A[q] * X[q] for q in A) for X in tab])
        print(num, f.get(a, ""), a, "box", int(s.out["s"][2][a, 0]), "| exact", round(-(m + c).real / (128 * np.pi**4), 6), "rule", round(float(Q.mass(a)[0]), 5), "| pole", f"{G.c:.0e}", "grid", n1, n2, nx, ny, NX, NY, tail, d, "|", round(time.time() - t0), "s", flush=True)


def invariance(path, num):
    """Z at tau, tau + 1, -1 / tau, and the massless count"""
    s = get(path, num).p.s
    t = .23 + 1.07j
    z = L20.Zfun(OT.Loop(s), [t, t + 1, -1 / t])
    n = [len(s.out[q][0]) for q in "fsv"]
    av = [(L20.Zfun(OT.Loop(s), (np.arange(24) + .5) / 24 - .5 + 1j * y) * y).mean().real for y in (2., 3., 4.)]
    print(num, "Z", np.round(z, 7), "| bosons - fermions", n[1] + 2 * (n[2] + 22) + 4 - 2 * n[0], "| tau2 x average of Z at 2, 3, 4", np.round(av, 4))


def groups(path, num, least=".1"):
    """groups of ordinary scalars with total charge zero (D = 0, diagonal part): least mean of 48 pi^2 m^2 / g^2; F terms not asked"""
    import build_choose as B
    from scipy.optimize import linprog
    from scipy.sparse.csgraph import connected_components
    M = get(path, num)
    Q = Rule(M.p.s)
    f = find(M, Q)
    _, comp = connected_components(Q.root)
    o = np.flatnonzero(Q.hand == 6)
    mc = {c: float(Q.mass(o[comp[o] == c][0])[0] / B.U) for c in sorted(set(comp[o]))}
    m = np.array([mc[c] for c in comp[o]])
    a, b, x, c = np.array(M.p.S)
    g = np.round(2 * Q.p[o] @ np.array([a, b, x, c]).T).astype(int)
    col, weak = (g[:, :2] != 0).any(1), g[:, 3] != 0
    e = Q.p[o] @ (x - (x @ a) * (2 * a + b) / 3 - (x @ b) * (a + 2 * b) / 3 - (x @ c) * c / 2)
    kind = lambda i: ("colour " if col[i] else "") + ("weak " if weak[i] else "") + ("" if col[i] or weak[i] else "neutral " if abs(e[i]) < 1e-6 else "charged ")
    tab = collections.defaultdict(C)
    for c_ in mc:
        i = np.flatnonzero(comp[o] == c_)[0]
        tab[kind(i), int(Q.sec[o[i]][0])][round(mc[c_], 1)] += 1
    print(num, "multiplets by kind, box: rule masses in units 1/48 pi^2")
    for k, v in sorted(tab.items()):
        print("   ", k, dict(sorted(v.items())))
    pos = {int(j): i for i, j in enumerate(o)}
    def ask(name, ok, need=None):
        v = np.flatnonzero(ok)
        bounds = [(0, None)] * len(v)
        A = [np.ones(len(v))]
        if need is not None:
            bounds[list(v).index(need)] = (float(least), None)
        r = linprog(m[v], A_eq=np.vstack([Q.p[o[v]].T, A]), b_eq=np.r_[np.zeros(33), 1.], bounds=bounds, method="highs")
        if r.x is None:
            print("  ", name, "none")
            return
        on = np.flatnonzero(r.x > 1e-7)
        print("  ", name, "least mean", round(float(r.fun), 2), "|", [(round(float(r.x[i]), 3), kind(v[i]).strip(), "box", int(Q.sec[o[v[i]]][0]), round(float(m[v[i]]), 1)) + tuple(k for k, z in f.items() if comp[z] in (comp[o[v[i]]], comp[Q.conj[o[v[i]]]])) for i in on], flush=True)
    every = np.ones(len(o), bool)
    ask("all", every)
    ask("no colour", ~col)
    ask("no colour, charge or weak force", ~col & ~weak & (np.abs(e) < 1e-6))
    # F = 0 in every product by itself: no two members whose product is a light field; D = 0 also off the diagonal: no two members joined by a root
    from scipy.optimize import Bounds, LinearConstraint, milp

    def flat(name, ok, seconds=25):
        v = np.flatnonzero(ok)
        n = len(v)
        bad = [(i, j) for i in range(n) for j in range(i, n) if Q.N[o[v[i]], o[v[j]]] or Q.root[o[v[i]], o[v[j]]]]
        A = np.zeros((len(bad), 2 * n))
        for r, (i, j) in enumerate(bad):
            A[r, n + i] += 1
            A[r, n + j] += 1
        eq = np.c_[np.vstack([Q.p[o[v]].T, np.ones(n)]), np.zeros((34, n))]
        r = milp(np.r_[m[v], np.zeros(n)], integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, 1), options=dict(time_limit=seconds),
                 constraints=[LinearConstraint(eq, np.r_[np.zeros(33), 1.], np.r_[np.zeros(33), 1.]), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], -np.inf, 0), LinearConstraint(A, -np.inf, 1)])
        if r.x is None:
            print("   D = F = 0", name, "none:", r.message)
            return
        on = np.flatnonzero(r.x[:n] > 1e-6)
        print("   D = F = 0", name, "least mean", round(float(r.fun), 2), "bound", round(float(r.mip_dual_bound), 2), "|", [(round(float(r.x[i]), 3), kind(v[i]).strip(), "box", int(Q.sec[o[v[i]]][0]), round(float(m[v[i]]), 1), "plane", int(np.argmax(Q.r[o[v[i]]][6:])) + 1, "id", int(o[v[i]])) for i in on], flush=True)
    flat("all", every)
    flat("no colour", ~col)
    flat("no colour, charge or weak force", ~col & ~weak & (np.abs(e) < 1e-6))
    for k, z in f.items():
        z = z if z in pos else int(Q.conj[z])
        ask(f"with {k} (weight at least {least})", every, pos[z])


def twelve(path, num):
    """three different planes: which light coloured scalars join Q Q and u e, and the part of the rule without the odd boxes"""
    import re

    import build_twelve as T12
    from build_nolock import Place
    z = next(r for r in open(path) if r.startswith(num + " "))
    V, S = (np.array(ast.literal_eval(re.search(k + r" (\[.*?\](?:\])?)(?: \||$)", z.strip()).group(1))) for k in ("V72", "place36"))
    V = V / 72
    T12.T.other("E8E8E6")
    s = T12.Gen([V[0:12], V[12:24], V[24:33]], 12, T12.engine("twelve")).spectrum()
    p = Place(s, S / 36)
    print(num, "+".join(f"{a}@{w}" for a, _, w in s.G), {k: v for k, v in p.n.items() if v})
    sec = s.out["f"][2][:, 0]
    lab = -p.fr[:, 6:]
    nm = {}
    l2 = np.round(2 * p.f @ np.array(p.S).T).astype(int) * p.g
    a, b, x, c = np.array(p.S)
    col = (2 * a + b) / 3, (a + 2 * b) / 3
    y = x - (x @ a) * col[0] - (x @ b) * col[1] - (x @ c) * c / 2
    Y = np.round(6 * p.f @ y * p.g).astype(int)
    tri = (l2[:, 0] // 2 - l2[:, 1] // 2) % 3
    t0 = tri[p.F["Q"][0]]
    Y = Y * Y[p.F["Q"][0]]
    for i in np.flatnonzero(sec == 0):
        k = {(1, True, 1): "Q", (2, False, -4): "u", (0, False, 6): "e", (2, False, 2): "d", (0, True, -3): "L"}.get((int(tri[i] if t0 == 1 else -tri[i] % 3), bool(l2[i, 3]), int(Y[i])))
        if k and len(set(np.round(lab[i], 3))) > 1:
            pl = int(np.argmin(lab[i]) if (np.round(lab[i], 3) < 0).sum() == 1 else np.argmax(lab[i])) + 1
            nm[i] = k + str(pl)
    print("box 0:", C(nm.values()))
    w, r = np.round(72 * p.f).astype(int), np.round(p.fr).astype(int)
    have = {tuple(a) + tuple(b) for a, b in zip(np.round(72 * p.b).astype(int).tolist(), np.round(p.br).astype(int).tolist(), strict=True)}
    by = collections.defaultdict(C)
    for i, j in itertools.combinations(nm, 2):
        k = tuple((w[i] + w[j]).tolist()) + tuple((r[i] + r[j]).tolist())
        if tuple(-q for q in k) in have or k in have:
            by[k][" ".join(sorted((nm[i], nm[j])))] += 1
    ord_ = C()
    for k, v in by.items():
        lr = np.array(k[33:])
        ord_[tuple(sorted(v)), int(np.argmax(np.abs(lr[6:]))) + 1] += 1
    for k, v in sorted(ord_.items(), key=str):
        if any({a[0], b[0]} in ({"Q"}, {"u", "e"}, {"Q", "u"}) for a, b in (q.split() for q in k[0])):
            print("   light scalar, plane", k[1], ":", k[0], "| weights", v)
    of = lambda n: [i for i, z in nm.items() if z == n]
    for q in "Que":
        on = sorted({z for z in nm.values() if z[0] == q})
        print("   overlaps, same weight of ours,", q, {(a, b): round(max(float(p.f[i] @ p.f[j]) for i in of(a) for j in of(b)), 2) for a, b in itertools.combinations(on, 2)})
    # ordinary part of the rule: labels in sixths; the clash with the odd boxes is left out (the supercurrent of Rule is that of order six)
    s.out = {k: (v[0], v[1] / 2, v[2]) for k, v in s.out.items()}
    Q = Rule(s)
    Q.contact = lambda i, js: np.zeros(len(js))
    for k, v in sorted(by.items(), key=str):
        i = [j for j in range(len(Q.p)) if (Q.w[j] == -np.array(k[:33])).all() and np.abs(Q.r[j] * 2 + np.array(k[33:])).max() < .01]
        if i and any(q in v for q in ("Q1 Q2", "e1 u3", "e2 u3", "Q1 u3", "Q2 u3")):
            d = parts(M=None, Q=Q, i=i[0])
            print("   ", sorted(v), "ordinary part", {a: round(float(d[a]), 2) for a in ("trace", "partners", "products", "C", "F", "m")})
    print("    odd scalars", int((Q.hand == 0).sum()))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
