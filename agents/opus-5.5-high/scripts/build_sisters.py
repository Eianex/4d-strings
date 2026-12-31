# ruff: noqa: E501, E701, E702, E731, E741, N801, N803, N806
r"""build-sisters: the 25 contents with two copies of our forces through the filters that M64 failed, and content 23 (report build-sisters.md)

The selection rules are the exact ones of build_17.py (right momentum, any number of fields).  Coefficients are not computed.

table [i..] : per content, hidden forces and their charged matter without partner, pairs never heavy at first order, up and down terms by Higgs
why         : content 23, where the hidden charges live
parity      : content 23, parities with D = 0 and what they leave of the hidden force without partner
down        : content 23, with the top kept, can the down Higgs of its plane be heavy at first order?
top         : content 23, which first-order top survives the mass terms and the joins
search HIDDEN PARITY HIGGS SECONDS : one structured search (mixed-integer program) with that top kept
scan I HIDDEN : one vacuum try per class of parity, F to three fields
point       : a stored point (POINT=su3, su4 or late): D, F, rank, order of every mass
forces      : the three forces with those masses, one overall size
hidden      : masses of the hidden matter and where the hidden force becomes strong
plane       : fewest values for the doublet masses with every value that respects the top
bottom      : per content, can the down Higgs of the plane of the top be heavy at first order?
yukawa      : up and down masses and the light down Higgs
proton      : least orders of the proton terms
Run: OLD=<folder with the old scripts, for forces> PYTHONPATH=<repo>/src:. python build_sisters.py <command>
"""
import collections
import json
import os
import sys
import time
from pathlib import Path

import build_17 as G
import build_onetop as T
import numpy as np
from build_planefam import locks, pairs, sep
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_matrix

C, MP = collections.Counter, 2.435e18
HERE = Path(__file__).resolve().parents[1] / "data"
STORE = HERE / "build_sisters_points.json"
KIND = {"Q": (1, 0, 1, 1), "u": (0, 1, 0, -4), "d": (0, 1, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6)}
ALL = {**KIND, "octet": (1, 1, 0, 0), "triplet": (0, 0, 2, 0)}
SHIFT = {**G.SH, "octet": (0, 0, 3), "triplet": (0, 2, 0)}
NM = {(0, 0, 0): {6: "e", -6: "e*"}, (0, 0, 1): {3: "L*", -3: "L"}, (0, 1, 0): {2: "d", -4: "u"}, (1, 0, 0): {-2: "d*", 4: "u*"}, (1, 0, 1): {1: "Q"}, (0, 1, 1): {-1: "Q*"}}
neg = lambda z: tuple(-x for x in z)


# ---- strings and their hidden forces
def strings(which=None):
    q = json.loads(STORE.read_text())["labels"]
    LL, P8, P6 = [v for v in locks() if sep(v)], pairs(False), pairs(True)
    S2 = {six: T.second(six, 2)[0] for six in (False, True)}
    return {i: T.Two([bool(r[0]), *r[1:]], LL, P8, P6, S2) for i, r in enumerate(q) if which is None or i in which}


def orient(s):
    c = s.content()
    return 1 if c[KIND["Q"]] > c[neg(KIND["Q"])] else -1


def model(s):
    """copies with the exact rule; the phase of the twisted classes is fixed by the string"""
    r0 = 3 * ((s.t + sum(int(np.array(a) @ np.array(b)) for a, b in zip(s.V1, s.s.V2, strict=True)) // 108 + 2) % 3)
    return M_(s, 1, r0)


M_ = G.M64


def comps(s):
    R = s.s.roots
    left, out = {i for i in range(len(R)) if (abs(R[i] @ s.D.T) < 1e-6).all()}, []
    while left:
        st, c = [left.pop()], []
        while st:
            a = st.pop(); c.append(a)
            n = [q for q in left if abs(R[a] @ R[q]) > 1e-6]
            left -= set(n); st += n
        out.append(sorted(c))
    return sorted(out, key=lambda c: (-len(c), c))


def sub(s, c, n):
    """one SU(n) inside a larger SU"""
    R, ch = s.s.roots, [c[0]]
    while len(ch) < n - 1:
        for a in c:
            if abs(R[a] @ R[ch[-1]] + 1) < 1e-6 and all(abs(R[a] @ R[x]) < 1e-6 for x in ch[:-1]):
                ch.append(a); break
    P = np.linalg.svd(R[ch])[2][: n - 1]
    return [a for a in c if np.linalg.norm(R[a] - R[a] @ P.T @ P) < 1e-6]


def loose(s, c):
    """index, least index at any order and matter with our charges and no opposite, with the hidden force c whole"""
    K = s.s.roots[c]; rk = np.linalg.matrix_rank(K, tol=1e-7); q = np.linalg.svd(K)[2][:rk].T
    pr = np.round(s.s.X @ q, 4) + 0.0; m, net = s.s.m, C()
    for p, w, k in zip(pr.tolist(), s.w.tolist(), m.tolist(), strict=True):
        if any(p): net[tuple(p), tuple(w)] += k
    lone = {z: n - net.get((tuple(-x + 0.0 for x in z[0]), neg(z[1])), 0) for z, n in net.items()}
    lone = {z: n for z, n in lone.items() if n > 0}
    ours = C()
    for (_, w), n in lone.items():
        if any(w) and min(w[:3]) >= 0: ours[NM.get(w[:3], {}).get(w[3], w)] += n
    return round(float((m * (s.s.X @ K[0] / 2) ** 2).sum())), round(sum(n * float(np.array(z[0]) @ (K[0] @ q) / 2) ** 2 for z, n in lone.items())), dict(ours)


def bottom(*which):
    """for each first-order top: the down Higgs that gives its Q a first-order bottom, and the up doublets that can give that down Higgs a first-order mass"""
    for i, s in strings([int(x) for x in which] or None).items():
        o, m = orient(s), model(s); w = s.w[m.fa]; key = collections.defaultdict(list)
        for a, x in enumerate(m.raw.tolist()): key[tuple(x)].append(a)
        sel = lambda z: np.nonzero((w == o * np.array(z)).all(1))[0].tolist()  # noqa: B023
        nm = lambda h: s.s.nm[m.fa[h]] + str(m.copy[h][1]).replace(" ", "")  # noqa: B023
        cub = lambda A, B: [(a, b, h) for a in A for b in B for h in key.get(tuple((-m.raw[a] - m.raw[b]).tolist()), []) if m.right((a, b, h))]  # noqa: B023
        Q = sel((1, 0, 1, 1)); up, dn = cub(Q, sel((-1, 0, 0, -4))), cub(Q, sel((-1, 0, 0, 2))); out = set()
        lad = [r for r in s.s.roots if tuple(np.round(s.D @ r).astype(int)) == (0, 0, 2 * o, 0)]
        for a, _b, hu in up:
            ups = sel((0, 0, -1, 3))
            tw = [x for x in ups if any(np.linalg.norm(s.s.X[m.fa[x]] - s.s.X[m.fa[hu]] - e * r) < 1e-6 for r in lad for e in (0, 1, -1)) and s.s.nm[m.fa[x]] == s.s.nm[m.fa[hu]] and m.copy[x] == m.copy[hu]]
            for hd in {x[2] for x in dn if x[0] == a}:
                W = [r for r in lad if any(np.linalg.norm(s.s.X[m.fa[y]] - s.s.X[m.fa[hd]] - r) < 1e-6 for y in sel((0, 0, 1, -3)))]
                lo = [y for y in sel((0, 0, 1, -3)) if any(np.linalg.norm(s.s.X[m.fa[y]] - s.s.X[m.fa[hd]] - r) < 1e-6 for r in W) and s.s.nm[m.fa[y]] == s.s.nm[m.fa[hd]] and m.copy[y][1] == m.copy[hd][1]]
                ms = [(nm(x), nm(c), "join" if s.w1[m.fa[c], :3].any() else "") for y in lo for x in ups for c in key.get(tuple((-m.raw[y] - m.raw[x]).tolist()), []) if not w[c].any() and m.right((y, x, c))]
                mu = [(nm(y), nm(c)) for x in tw for y in sel((0, 0, 1, -3)) for c in key.get(tuple((-m.raw[y] - m.raw[x]).tolist()), []) if not w[c].any() and m.right((y, x, c))]
                out.add((nm(hu), nm(hd), tuple(sorted(set(ms))), tuple(sorted({z[1] for z in mu}))))
        if which: print("==", i, *(f"\n   top on {a}, bottom on {b}: masses of the down Higgs with {list(c)}; values that give mass to the up Higgs {list(d)}" for a, b, c, d in sorted(out)), flush=True)
        r = {}
        for a, b, c, d in out:
            if a == b: r.setdefault(a, set()).update(x[:2] + x[2:] for x in c if x[1] not in d)
        print(i, "top Higgs: ways to make the down Higgs of the same plane heavy at first order without touching it", {a: [f"{x[0]} by {x[1]} {x[2]}".strip() for x in sorted(c)] for a, c in sorted(r.items())}, "| tops with no same-plane bottom", sorted({a for a, *_ in out} - set(r)), flush=True)


def table(*which):
    for i, s in strings([int(x) for x in which] or None).items():
        o, m = orient(s), model(s); w = s.w[m.fa]; key = collections.defaultdict(list)
        for a, x in enumerate(m.raw.tolist()): key[tuple(x)].append(a)
        sel = lambda z: np.nonzero((w == o * np.array(z)).all(1))[0].tolist()  # noqa: B023
        cub = lambda A, B: [(a, b, h) for a in A for b in B for h in key.get(tuple((-m.raw[a] - m.raw[b]).tolist()), []) if m.right((a, b, h))]  # noqa: B023
        print(f"== {i} reading {'AB'[s.six]} {s.s.name()}", "anomalous U(1)" if np.linalg.norm(s.s.m @ s.s.X) > 1e-6 else "no anomalous U(1)")
        for c in comps(s):
            for n_, cc in [(None, c)] + ([(4, sub(s, c, 4)), (3, sub(s, c, 3))] if len(c) == 30 else []):
                ix, low, l = loose(s, cc); print("   hidden", {2: "SU(2)", 6: "SU(3)", 12: "SU(4)", 30: "SU(6)"}.get(len(cc), len(cc)), "part of SU(6)" if n_ else "", "index", ix, "least", low, "ours without partner", l)
        r = {}
        for k, z in KIND.items():
            A, B = sel(z), sel(neg(z)); M = np.zeros((len(A), len(B))); rng = np.random.default_rng(2)
            for a, b, h in cub(A, B):
                if not w[h].any(): M[A.index(a), B.index(b)] = rng.uniform(0.5, 1.5)
            r[k] = (len(B), len(B) - (int(np.linalg.matrix_rank(M)) if M.size else 0))
        print("   pairs (all, never heavy at first order)", r)
        nm = lambda h: s.s.nm[m.fa[h]] + str(m.copy[h][1]).replace(" ", "")  # noqa: B023
        up, dn = cub(sel((1, 0, 1, 1)), sel((-1, 0, 0, -4))), cub(sel((1, 0, 1, 1)), sel((-1, 0, 0, 2)))
        dh = {t[2] for t in dn}
        print("   up terms by Higgs", dict(C(nm(t[2]) for t in up)), "| down doublets with no first-order down term", len([h for h in sel((0, 0, -1, -3)) if h not in dh]), "| for each top, the down Higgs of the same Q", [(nm(t[2]), sorted({nm(x[2]) for x in dn if x[0] == t[0]})) for t in up], flush=True)


# ---- one string with a hidden group kept
def make(i, hidden):
    s = strings([i])[i]
    G.load17 = lambda: (s, None); G.M64 = lambda q, *a: model(q)
    v = G.V(); v.o = orient(s); f = v.f
    v.K = keep = sub(s, comps(s)[0], hidden)
    v.ch = (abs(v.X @ f.roots[keep].T) > 1e-6).any(1); v.kr = hidden - 1
    v.i = i
    _, v.ns, v.bits = G.parities(s); v.lib = G.coords(G.lattice_basis(f.raw), v.m.raw)
    v.lab = lambda a: f"{a}:" + f.nm[v.m.fa[a]] + str(v.m.copy[a][1]).replace(" ", "") + ("/2" if v.w1[a, :3].any() else "")
    return v


def setp(v, h):
    v.h2 = h; v.p = G.par(v.bits & h)[v.m.fa]; v.even = np.nonzero(v.neu & (v.p == 0) & ~v.ch)[0].tolist()


def flat(v, E):
    """largest set of E that can be on with D = 0"""
    N = np.array(E); k = len(N); sup = np.zeros(k, bool)
    for _ in range(12):
        r = linprog(np.where(sup, 0, -1.0), A_eq=v.X[N].T, b_eq=np.zeros(22), bounds=[(0, 1)] * k) if np.linalg.norm(v.tr) < 1e-6 else None
        if r is None or r.x is None: return []
        new = (r.x > 1e-7) & ~sup
        if not new.any(): break
        sup |= new
    return N[sup].tolist()


def only_ours(v, E):
    return bool(E) and 22 - np.linalg.matrix_rank(v.X[E], tol=1e-7) == 4 + v.kr


def good(v):
    """order-two symmetries with three odd of each family field and at least one colour and one weak join even, D = 0 leaving ours and the hidden group"""
    s, f = v.s, v.f; H = np.array([0], dtype=np.int64)
    for q in v.ns: H = np.concatenate([H, H ^ q])
    sg = {k: np.array([int(m) * ((tuple(w) == tuple(v.o * x for x in z)) - (tuple(w) == tuple(-v.o * x for x in z))) for w, m in zip(s.w.tolist(), f.m, strict=True)]) for k, z in KIND.items()}
    lk = [(a, f.nm[a] + ("c" if s.w1[a, :2].any() else "w")) for a in s.links]; out, seen, n3 = [], {}, 0
    for h in H.tolist():
        p = G.par(v.bits & h)
        if any((g * p).sum() != 3 or (g * (1 - p)).sum() for g in sg.values()): continue
        n3 += 1; ev = tuple(sorted({l for a, l in lk if p[a] == 0}))
        if len({e[-1] for e in ev}) < 2: continue
        setp(v, h); E = tuple(v.even)
        if E not in seen: x = flat(v, E); seen[E] = x if only_ours(v, x) else None
        if seen[E]: out.append((h, ev, seen[E]))
    return len(H), n3, out


def hsect(v):
    """one weight of each hidden multiplet that is charged: (share of the index, fields, opposite fields)"""
    q = np.linalg.svd(v.f.roots[v.K])[2][: v.kr].T; pr = np.round(v.X @ q, 4) + 0.0; out = {}
    for u in {tuple(x) for x in pr[(abs(pr) > 1e-3).any(1)].tolist()}:
        a, b = (np.nonzero((abs(pr - e * np.array(u)) < 1e-3).all(1))[0].tolist() for e in (1, -1))
        out.setdefault((round(float(np.array(u) @ u), 2), len(a)), (a, b))
    return out


def unpaired(v, h):
    """multiplets of the hidden group left without partner by the parity, per kind: (norm of the weight, number)"""
    p = G.par(v.bits & h)[v.m.fa]
    return tuple((k[0], len(a) - min(int(p[a].sum()), int(p[b].sum())) - min(int((1 - p[a]).sum()), int((1 - p[b]).sum()))) for k, (a, b) in sorted(hsect(v).items()))


def parity():
    for n in (4, 3):
        v = make(23, n); H, n3, g = good(v); print(f"hidden SU({n}) whole: symmetries {H}, three odd of each {n3}, with D = 0 {len(g)}; joins", dict(C(len(x[1]) for x in g)), "; hidden multiplets left without partner (norm of weight, number)", dict(C(unpaired(v, x[0]) for x in g)), flush=True)


def tops(v):
    out = []
    for a in G.sel(v, (1, 0, 1, 1), 1):
        for b in G.sel(v, (-1, 0, 0, -4), 1):
            out += [(a, b, c) for c in v.byh.get(int(-v.h[a] - v.h[b]), []) if v.p[c] == 0 and v.m.right((a, b, c))]
    return out


def eats(v, t):
    """values that, when on, give a first-order mass to the Q, the u or the Higgs of the term t"""
    es, o = set(v.even), []
    cl = lambda x, B: {c for b in B for c in v.byh.get(int(-v.h[x] - v.h[b]), []) if c in es and v.m.right((x, int(b), c))}
    for x, z in zip(t, ((1, 0, 1, 1), (-1, 0, 0, -4), None), strict=True):
        o.append(cl(x, G.sel(v, neg(z) if z else (0, 0, 1, -3), int(v.p[x]))))
    return o


def top():
    """a join is a group of values that go on together"""
    for n in (4, 3):
        v = make(23, n); g = good(v)[2]; seen = set()
        for h, ev, _ in g:
            setp(v, h)
            if "wc" not in ev or (n, ev, len(v.even)) in seen: continue
            seen.add((n, ev, len(v.even)))
            for t in tops(v):
                e = eats(v, t); off = set().union(*e); left = [x for x in v.even if x not in off]
                for j in v.joins:
                    if off & set(j): left = [x for x in left if x not in j]
                jo = [any(set(j) <= set(left) and bool(v.w1[j[0], :2].any()) == c for j in v.joins) for c in (True, False)]
                print(f"SU({n}) parity {h} joins {ev} top {[v.lab(x) for x in t]} off for Q, u, Higgs {[len(x) for x in e]}", "LOST, a join gives the mass" if not all(jo) else "D = 0 with only ours and the hidden force: " + str(only_ours(v, flat(v, left))), flush=True)


def down(*which):
    """with the top kept: can the down Higgs of its plane get a first-order mass from an allowed value? (all parities, planes not renamed)"""
    for n in [int(x) for x in which] or (4, 3):
        v = make(23, n); seen, had = {}, {}
        for h, ev, _ in good(v)[2]:
            setp(v, h); L3 = (tuple(v.even), v.p[v.w.any(1) & (v.w[:, :2] == 0).all(1) | (abs(v.w[:, 3]) == 4) | (abs(v.w[:, 3]) == 1)].tobytes(), unpaired(v, h))  # same even values and same odd Q, u, doublets
            if L3 in had:
                for k in had[L3]: seen[k][0] += 1
                continue
            had[L3] = []
            for t in tops(v):
                e = eats(v, t); left = {x for x in v.even if x not in set().union(*e)}
                for j in v.joins:
                    if not set(j) <= left: left -= set(j)
                if not all(any(set(j) <= left and bool(v.w1[j[0], :2].any()) == c for j in v.joins) for c in (True, False)) or not only_ours(v, flat(v, sorted(left))): continue
                lb = v.lab(t[2]).split(":")[1]; a = next(a for a in G.sel(v, (0, 0, 1, -3), 0) if v.lab(a).split(":")[1] == lb)
                lv = sum(1 for b in G.sel(v, (0, 0, -1, 3), 0) for c in v.byh.get(int(-v.h[a] - v.h[b]), []) if c in left and v.m.right((a, b, c)))
                k = (len(ev), lb[0], L3[2], lv); seen.setdefault(k, [0, h, lb])[0] += 1; had[L3].append(k)
        for k, x in sorted(seen.items()): print(f"SU({n}) joins {k[0]} top on {k[1]}-type Higgs, hidden without partner {k[2]}: first-order masses of the down Higgs of the same plane {k[3]}; cases {x[0]}, one: parity {x[1]} {x[2]}", flush=True)


# ---- vacuum: one mixed-integer program, one term at a time
WT = {("Q", 1): 3, ("Q", 0): 1.5, ("e", 1): 3, ("e", 0): 3, ("u", 1): 2, ("u", 0): 2}


def minimal(S):
    out = []
    for x in sorted(S, key=len):
        if not any(set(y) <= set(x) for y in out): out.append(x)
    return out


def fcuts(v, order):
    S = set()
    for k, M in G.allterms(v)[0].items():
        for x in M.tolist() if k <= order else []:
            c, s = C(x), set(x)
            for a in s: S.add(tuple(sorted(s - {a} if c[a] == 1 else s)))
    return minimal(S)


def first(v, E):
    out = {}
    for k, z in KIND.items():
        for p in (1, 0):
            A, B = G.sel(v, z, p), G.sel(v, neg(z), p); prs = [(a, b) for a in A for b in B]; keep, g = [], collections.defaultdict(set)
            if prs:
                G.terms(v, E, prs, 1, keep)
                for j, _n, mon in keep: g[prs[j]].add(mon[0])
                out[k, p] = (A, B, g)
    return out


def vacuum(v, E, cuts, tl, hu, MS=None, floor=0.003, must=(), alt=()):
    N = np.array(E); k = len(N); P = v.X[N]; pos = {int(a): x for x, a in enumerate(N)}; R, lo, hi = [], [], []; n = 2 * k; wz = {}
    def lc(r, a, b): R.append(r); lo.append(a); hi.append(b)
    for key, (A, B, g) in (MS or {}).items():
        Z = {}
        for (a, b), sup in g.items():
            if b == hu:
                for x in sup: lc([(k + pos[x], 1)], 0, 0)
                continue
            Z[a, b] = n; wz[n] = WT.get(key, 1); lc([(n, 1)] + [(k + pos[x], -1) for x in sup], -np.inf, 0); n += 1
        for i, L_ in ((0, A), (1, B)):
            for a in L_:
                r = [(z, 1) for q, z in Z.items() if q[i] == a]
                if r or a in must: lc(r, 1 if a in must else 0, 1)
    for x in range(k):
        lc([(x, 1), (k + x, -1)], -np.inf, 0); lc([(x, 1), (k + x, -floor)], 0, np.inf)
        for y in range(x + 1, k):
            if v.m.copy[N[x]][1] == v.m.copy[N[y]][1] and tuple(np.round(P[x] - P[y], 4).tolist()) in v.rk: lc([(k + x, 1), (k + y, 1)], -np.inf, 1)
    for g in v.joins:
        on = [a for a in g if a in pos]
        for a in on:
            if len(on) < len(g): lc([(k + pos[a], 1)], 0, 0)
            elif a != g[0]: lc([(pos[g[0]], 1), (pos[a], -1)], 0, 0); lc([(k + pos[g[0]], 1), (k + pos[a], -1)], 0, 0)
    Pd = getattr(v, "PD", v.X)[N]                                         # with an anomalous U(1) (build_su4) its own charge only has to be negative
    for i in range(22): lc([(x, Pd[x, i]) for x in range(k) if abs(Pd[x, i]) > 1e-9], 0, 0)
    if hasattr(v, "an"): lc([(x, v.an[N[x]]) for x in range(k)], -np.inf, -1e-2)
    for r in np.delete(v.f.roots, v.K, 0): lc([(k + x, 1) for x in range(k) if abs(P[x] @ r) > 1e-7], 1, np.inf)
    for c in cuts:
        if all(a in pos for a in c): lc([(k + pos[a], 1) for a in c], -np.inf, len(c) - 1)
    if alt:  # at least one of these sets of values wholly on
        z0 = n; n += len(alt); lc([(z0 + i, 1) for i in range(len(alt))], 1, np.inf)
        for i, a in enumerate(alt):
            for x in a: lc([(z0 + i, 1), (k + pos[x], -1)], -np.inf, 0)
    kr = v.kr + len(getattr(v, "extra", [])); q = np.linalg.svd(np.vstack([v.s.D, v.f.roots[v.K], *getattr(v, "extra", [])]))[2][: 4 + kr]; rng, t0 = np.random.default_rng(0), time.time()
    cost = np.zeros(n); cost[k : 2 * k] = 0.004 * (1 + 0.3 * rng.random(k)); ig = np.ones(n); ig[:k] = 0
    for z, w in wz.items(): cost[z] = -w
    while True:
        A = coo_matrix(([c for r in R for _, c in r], ([i for i, r in enumerate(R) for _ in r], [j for r in R for j, _ in r])), shape=(len(R), n)).tocsr()
        r = milp(cost, integrality=ig, constraints=LinearConstraint(A, lo, hi), bounds=Bounds(0, 1), options={"time_limit": max(3, tl - (time.time() - t0)), "mip_rel_gap": 0.02})
        if r.x is None: return None, r.message
        on = np.nonzero(r.x[k : 2 * k] > 0.5)[0]; null = np.linalg.svd(P[on])[2][np.linalg.matrix_rank(P[on], tol=1e-7) :]
        if len(null) == 4 + kr: return (N[on].tolist(), r.x[on].tolist()), "ok"
        ex = np.linalg.svd(null - null @ q.T @ q)[2][0]; lc([(k + x, 1) for x in range(k) if abs(P[x] @ ex) > 1e-7], 1, np.inf)
        if time.time() - t0 > tl: return None, "time"


def search(hidden, h, hu, tl="25", order="4", down="1"):
    """down = 1 (4) asks a first-order (up to four values) mass for the down Higgs of the plane of the top"""
    v = make(23, int(hidden)); setp(v, int(h)); t = next(t for t in tops(v) if t[2] == int(hu)); off = set().union(*eats(v, t)); E = flat(v, [x for x in v.even if x not in off])
    cu = fcuts(v, int(order)); MS = first(v, E); lb = v.lab(int(hu)).split(':')[1]; hd = [a for a in MS['L', 0][0] if v.lab(a).split(':')[1] == lb]
    print('down Higgs of the plane of the top', [(v.lab(a), [(v.lab(b), [v.lab(x) for x in g]) for (c, b), g in MS['L', 0][2].items() if c == a]) for a in hd])
    alt = []
    if down == "4":  # a mass with up to four values
        keep, prs = [], [(hd[0], b) for b in G.sel(v, (0, 0, -1, 3), 0) if b != int(hu)]; G.terms(v, E, prs, 4, keep); alt = [a for a in minimal({tuple(sorted(set(m))) for *_, m in keep}) if not any(set(c) <= set(a) for c in cu)]; print("sets of up to four values that give it a mass and are compatible with F = 0:", len(alt), "of", len({tuple(sorted(set(m))) for *_, m in keep}))
        if not alt: return
    r, msg = vacuum(v, E, cu, float(tl), int(hu), MS, must=hd if down == "1" else (), alt=alt); print("fields that can be on", len(E), "off for the top", sorted(off), "F conditions", len(cu), msg)
    if r: print(json.dumps(dict(content=23, hidden=int(hidden), parity=int(h), top=t, fields=r[0], size=[round(x, 6) for x in r[1]])))


def scan(i, hidden, tl="5"):
    """one try per class of parity: D = 0, F = 0 one term at a time to three fields, only ours and the hidden force left; nothing asked of masses or top"""
    import contextlib
    import io
    v = make(int(i), int(hidden)); H, n3, g = good(v); cl, res = {}, C()
    for h, ev, E in g:
        setp(v, h); cl.setdefault((ev, len(E), tuple(sorted(C((v.f.nm[v.m.fa[a]], bool(v.w1[a].any())) for a in E).items()))), (h, E))
    for h, E in cl.values():
        setp(v, h)
        with contextlib.redirect_stdout(io.StringIO()): cu = fcuts(v, 3)
        r, msg = vacuum(v, E, cu, float(tl), -1, floor=0.001); res["point" if r else "infeasible" if "nfeasible" in msg else "time"] += 1
    print(f"content {i} hidden SU({hidden}): parities {len(g)} of {n3}, classes {len(cl)}", dict(res), flush=True)


# ---- the stored points
def stored():
    q = json.loads(STORE.read_text())[os.environ.get("POINT", "su3")]; v = make(q["content"], q["hidden"]); setp(v, q["parity"]); v.on, v.t = q["fields"], q["top"]
    A, x = eqs(v), np.array(q["size"]); x -= np.linalg.lstsq(A, A @ x, rcond=None)[0]
    v.x = np.sqrt(x / x.max()); return v


def eqs(v):
    N = np.array(v.on); k = len(N); pos = {a: i for i, a in enumerate(v.on)}
    return np.vstack([v.X[N].T, *[np.eye(k)[pos[g[0]]] - np.eye(k)[pos[y]] for g in v.joins if g[0] in pos for y in g[1:]]])


class Masses:
    """shortest mass term of every pair that carries our charges; the pairs eaten by the heavy gauge bosons are projected out"""

    def __init__(s, v, seed=4, z=None):
        s.v, s.hu, s.b, m, rng, Vv = v, v.t[2], {}, v.m, np.random.default_rng(seed), G.vectors(v)
        for k, z in ALL.items():
            for p in (1, 0):
                A, B = G.sel(v, z, p), G.sel(v, neg(z), p)
                if not B: continue
                ent, g, rows = [], [], [r for r in Vv if tuple(r[2]) == z and r[3] == p]
                for i, a in enumerate(A):
                    for j, b in enumerate(B):
                        mon = None if b == s.hu else G.least(v, v.on, (a, b), tl=2)[1]
                        if mon: ent.append((i, j, [v.on.index(x) for x in mon]))
                for q, r in enumerate(rows):
                    for o, a0 in enumerate(v.on):
                        g += [(0, q, j, o) for j, b in enumerate(B) if (m.raw[b] == m.raw[a0] - r[1]).all() and m.copy[b][1] == m.copy[a0][1]]
                        g += [(1, q, i, o) for i, a in enumerate(A) if (m.raw[a] == m.raw[a0] + r[1]).all() and m.copy[a][1] == m.copy[a0][1]]
                s.b[k, p] = (A, B, ent, len(rows), g)
        s.draw(rng)

    def draw(s, rng):
        s.co = {k: rng.uniform(0.6, 1.4, len(b[2])) * rng.choice([-1, 1], len(b[2])) for k, b in s.b.items()}

    def spec(s, S, x, c=3.5):
        g, out = G.scale(x)[0], {}
        for key, (A, B, ent, n, gg) in s.b.items():
            M, mv = np.zeros((len(A), len(B))), []
            for (i, j, mon), z in zip(ent, s.co[key], strict=True): M[i, j] = z * g * MP * np.prod(S[mon]) * c ** (len(mon) - 1)
            if n:
                R = [np.zeros((n, len(B))), np.zeros((n, len(A)))]
                for t, q, j, o in gg: R[t][q, j] += g * MP * S[o]
                rk = np.linalg.matrix_rank(R[0]); assert rk == np.linalg.matrix_rank(R[1]) and (rk == n or key[0] in ("octet", "triplet"))
                mv = np.sqrt(np.linalg.eigvalsh(R[0] @ R[0].T / 2 + R[1] @ R[1].T / 2)[n - rk :]).tolist(); pr = [np.linalg.svd(z)[2][rk:] for z in R]; M, n = pr[1] @ M @ pr[0].T, rk
            out[key] = (np.sort(np.linalg.svd(M, compute_uv=False))[::-1][: len(B) - n - (s.hu in B)], mv)
        return out

    def miss(s, S, x, ms, c=3.5):
        """what is missing in 1/alpha for hypercharge (over 5/3), weak and colour"""
        M, t = G.scale(x)[1], np.zeros(3)
        for (k, _), (sv, mv) in s.spec(S, x, c).items(): t += np.array(SHIFT[k]) * (np.log(M / np.clip(sv, 1e3, M)).sum() - 2 * np.log(M / np.clip(mv, 1e3, M)).sum()) / 2 / np.pi
        return (G.bare(x, ms, 3e3 if ms > 3e3 else None) - t) / np.array([5 / 3, 1, 1]) - x

    def meet(s, shape, ms=1e7, c=3.5, tops=None):
        """one overall size and one common strength"""
        best = None
        for top in np.arange(0.1, 0.62, 0.02) if tops is None else tops:
            x = 20.0
            for _ in range(30):
                y = s.miss(shape * top, x, ms, c); d = (y.max() + y.min()) / 2; x = max(2.0, x + 0.7 * d)
                if abs(d) < 0.01: break
            y = s.miss(shape * top, x, ms, c); z = (round(float(np.abs(y).max()), 2), round(float(top), 2), round(float(x), 1), np.round(y, 1).tolist())
            if best is None or z[0] < best[0]: best = z
        return best


def ladder(v, A, B):
    M = np.array([[(lambda n: n if isinstance(n, int) else 99)(G.least(v, v.on, (a, b), tl=1.5)[0]) for b in B] for a in A]); W, r = np.random.default_rng(1).uniform(0.5, 1.5, M.shape), []
    for n in sorted(set(M.ravel().tolist()) - {99}): r += [n] * (int(np.linalg.matrix_rank(np.where(M <= n, W, 0))) - len(r))
    return r


def point():
    v = stored(); on = v.on; A = eqs(v)
    print("fields on", len(on), "D", f"{np.abs(A @ v.x**2).max():.0e}", "free sizes", len(on) - np.linalg.matrix_rank(A), "rank left", 22 - np.linalg.matrix_rank(v.X[on], tol=1e-7), "= ours 4 + hidden", v.kr, "; roots left besides the hidden ones", int((abs(v.X[on] @ np.delete(v.f.roots, v.K, 0).T) < 1e-7).all(0).sum()), "; smallest over largest", round(v.x.min(), 2))
    print("F terms with 3 to 7 fields", [len(v.monos(on, k, v.even)) for k in range(2, 7)], "; top", [v.lab(a) for a in v.t], "values that would eat it and are on", sorted(set().union(*eats(v, v.t)) & set(on)))
    e = C(tuple(r[2]) for r in G.vectors(v)); print("eaten pairs", {k: e[z] for k, z in KIND.items()})
    for k, z in ALL.items(): print("  ", k, "orders odd", ladder(v, G.sel(v, z, 1), G.sel(v, neg(z), 1)), "even", ladder(v, G.sel(v, z, 0), [b for b in G.sel(v, neg(z), 0) if b != v.t[2]]), flush=True)
    q = sorted((G.least(v, on, (a, v.t[2]), tl=2) for a in G.sel(v, (0, 0, 1, -3), 0)), key=lambda z: z[0] if z[1] else 99)[:3]
    S = v.x * float(os.environ.get("TOP", "0.38")); print("the Higgs of the top gets its first mass with", [n for n, _ in q], "values; rough size", [f"{MP * np.prod(S[[on.index(z) for z in m]]) * 3.5 ** (n - 1):.0e}" for n, m in q if m], "GeV")


def plane():
    """fewest values that give the down Higgs of the plane of the top a mass, with every value that respects the top; and the same for its first down coupling of the other doublets"""
    v = stored(); lb = v.lab(v.t[2]).split(":")[1]; left = [x for x in v.even if x not in set().union(*eats(v, v.t))]; left = flat(v, [x for x in left if all(set(j) <= set(left) for j in v.joins if x in j)])
    for A in G.sel(v, (0, 0, 1, -3), 0): print("  ", v.lab(A), "<- top's plane" if v.lab(A).split(":")[1] == lb else "", "least orders", sorted(G.least(v, left, (A, b), tl=3)[0] for b in G.sel(v, (0, 0, -1, 3), 0) if b != v.t[2])[:4], flush=True)
    for h in G.sel(v, (0, 0, -1, -3), 0): print("   bottom of the top's Q on", v.lab(h), min((x for x in (G.least(v, left, (v.t[0], d, h), tl=3)[0] for d in G.sel(v, (-1, 0, 0, 2), 1)) if isinstance(x, int)), default=None), flush=True)


def forces():
    v = stored(); s = Masses(v); f = lambda r: f"miss {r[0]} at largest value {r[1]}, 1/alpha {r[2]}, each {r[3]}"
    for ms in (3e3, 1e7, 1e10): print(f"  superpartners {ms:.0e}:", f(s.meet(v.x, ms)))
    for c in (2.0, 5.0): print(f"  {c} per value:", f(s.meet(v.x, c=c)))
    b = s.meet(v.x); print("  masses", {k[0] + (" odd" if k[1] else " even"): [f"{a:.0e}" for a in sv] for k, (sv, _) in s.spec(v.x * b[1], b[2]).items()}, f"string scale {G.scale(b[2])[1]:.1e}", flush=True)
    A, rg, out = eqs(v), np.random.default_rng(7), []
    for _ in range(8):
        x = np.mean([linprog(rg.normal(size=len(v.on)), A_eq=A, b_eq=np.zeros(len(A)), bounds=(0.03, 1)).x for _ in range(6)], 0); out.append(s.meet(np.sqrt(x / x.max()), tops=np.arange(0.2, 0.62, 0.04))[0])
    print("  eight other relative sizes, miss", sorted(out), flush=True); out = []
    for i in range(8): s.draw(np.random.default_rng(100 + i)); out.append(s.meet(v.x, tops=np.arange(0.2, 0.62, 0.04))[0])
    print("  eight other sets of coefficients, miss", sorted(out))
    s.draw(np.random.default_rng(4))
    for nm, drop in (("without octets and triplets", ("octet", "triplet")), ("without the light Q", ("Q",))):
        old = s.spec; s.spec = lambda S, x, c=3.5, d=drop: {k: ((np.clip(z[0], 1e18, None) if k[0] in d else z[0]), z[1]) for k, z in old(S, x, c).items()}  # noqa: B023
        print(" ", nm, "at the same size", np.round(s.miss(v.x * b[1], b[2], 1e7), 1).tolist()); s.spec = old


def hidden():
    v = stored(); top, x = float(os.environ.get("TOP", "0.38")), float(os.environ.get("X", "20.3")); S, (g, M) = v.x * top, G.scale(x); N = v.kr + 1
    L_ = []; print("without partner, by the parity (norm of the weight, number)", unpaired(v, v.h2))
    for key, (a, b) in hsect(v).items():
        Mx, rng = np.zeros((len(a), len(b))), np.random.default_rng(3)
        for i, p in enumerate(a):
            for j, r in enumerate(b):
                mon = G.least(v, v.on, (p, r), tl=1)[1]
                if mon: Mx[i, j] = rng.uniform(0.6, 1.4) * rng.choice([-1, 1]) * g * MP * np.prod(S[[v.on.index(z) for z in mon]]) * 3.5 ** (len(mon) - 1)
        sv = np.linalg.svd(Mx, compute_uv=False); L_ += sv.tolist(); print("  weights of norm", key, "orders", ladder(v, a, b), "masses", [f"{z:.0e}" for z in sv])
    # index: one per pair of fundamentals (and per real 6 of SU(4)); one over the visible 1/alpha counts two copies, the hidden one a single copy
    inv, cur, th = x / 2, M, sorted([m for m in L_ if 1e3 < m < M], reverse=True); light = sum(m < M for m in L_)
    for m in [*th, 0.0]:
        b_ = 3 * N - light
        if b_ > 0 and inv <= b_ / 2 / np.pi * np.log(cur / max(m, 1e-9)): lam = cur * np.exp(-2 * np.pi * inv / b_); print(f"  strong at {lam:.0e} GeV with {light} light; Lambda^3/M_P^2 = {lam**3 / MP**2:.0e} GeV"); return
        inv -= b_ / 2 / np.pi * np.log(cur / max(m, 1e-9)); cur, light = m, light - 1


def yukawa():
    v = stored(); O, hu = v.on, v.t[2]; S = v.x * float(os.environ.get("TOP", "0.38")); val = lambda m: np.prod(S[[O.index(z) for z in m]]) * 3.5 ** len(m); lst = lambda *a: G.least(v, O, a, tl=1.5)[1]
    Q, U, D = G.sel(v, (1, 0, 1, 1), 1), G.sel(v, (-1, 0, 0, -4), 1), G.sel(v, (-1, 0, 0, 2), 1); A, B = G.sel(v, (0, 0, 1, -3), 0), [b for b in G.sel(v, (0, 0, -1, 3), 0) if b != hu]; H = G.sel(v, (0, 0, -1, -3), 0); assert [v.lab(a).split(":")[1] for a in A] == [v.lab(a).split(":")[1] for a in H]
    mm = {k: ([[lst(a, b) for b in G.sel(v, neg(z), 1)] for a in G.sel(v, z, 1)]) for k, z in (("Q", (1, 0, 1, 1)), ("u", (-1, 0, 0, -4)), ("d", (-1, 0, 0, 2)))}
    MH = [[lst(a, b) for b in B] for a in A]; yu = [[lst(a, b, hu) for b in U] for a in Q]; yd = [[[lst(a, b, h) for b in D] for a in Q] for h in H]
    n = lambda M: [[None if m is None else len(m) for m in r] for r in M]
    print("orders of the up couplings", n(yu)); print("least order of a down coupling by down Higgs", {v.lab(h): min(len(m) for r in y for m in r if m is not None) for h, y in zip(H, yd, strict=True)})
    print("orders of the masses of the doublets (row: down Higgs)", {v.lab(a): r for a, r in zip(A, n(MH), strict=True)})
    q = next(i for i, a in enumerate(A) if v.lab(a).split(":")[1] == v.lab(hu).split(":")[1]); E, rn, sh, S0 = eqs(v), np.random.default_rng(7), [], S
    for _ in range(10):
        x = np.mean([linprog(rn.normal(size=len(O)), A_eq=E, b_eq=np.zeros(len(E)), bounds=(0.01, 1)).x for _ in range(4)], 0); S = S0.max() * np.sqrt(x / x.max()); rg = np.random.default_rng(0)
        sh.append(round(abs(float(np.linalg.svd(np.array([[0.0 if m is None else rg.uniform(0.6, 1.4) * rg.choice([-1, 1]) * val(m) for m in r] for r in MH]).T)[2][-1][q])), 3))
    S = S0; print("share of the down Higgs of the plane of the top in the light one, ten sets of relative sizes", sorted(sh), flush=True)
    for sd in range(3):
        rg = np.random.default_rng(sd); num = lambda M: np.array([[0.0 if m is None else rg.uniform(0.6, 1.4) * rg.choice([-1, 1]) * val(m) for m in r] for r in M])  # noqa: B023
        P = {k: np.linalg.svd(num(M).T)[2][len(M[0]) :] for k, M in mm.items()}; hd = np.linalg.svd(num(MH).T)[2][-1]
        u = np.linalg.svd(P["Q"] @ num(yu) @ P["u"].T); d = np.linalg.svd(P["Q"] @ sum(c * num(y) for c, y in zip(hd, yd, strict=True)) @ P["d"].T)
        print("  up", [f"{z / u[1][0]:.0e}" for z in u[1]], "top coupling", round(u[1][0], 2), "| down over top, equal Higgs values", [f"{z / u[1][0]:.0e}" for z in d[1]], "| mixing top-bottom", round(abs(float(u[0][:, 0] @ d[0][:, 0])), 2), "| light down Higgs", {v.lab(a).split(":")[1]: round(float(abs(z)), 2) for a, z in zip(A, hd, strict=True) if abs(z) > 0.3}, flush=True)


def proton():
    v = stored(); f = lambda *a: G.comp(v, *a)
    G.orders(v, "u d d", [f("u", 1, 0), f("d", 1, 1), f("d", 1, 2)], tmax=6)
    G.orders(v, "Q Q Q L", [f("Q", 1, 0, 1), f("Q", 1, 1, 1), f("Q", 1, 2, -1), f("L", 1, None, -1)], tmax=9)
    G.orders(v, "u u d e", [f("u", 1, 0), f("u", 1, 1), f("d", 1, 2), f("e", 1)], tmax=9)
    G.orders(v, "Q Q with an even d pair", [f("Q", 1, 0, 1), f("Q", 1, 1, -1), f("D", 0, 2)], tmax=6)
    G.orders(v, "Q L with an even d pair", [f("Q", 1, 0, 1), f("L", 1, None, -1), G.sel(v, (-1, 0, 0, 2), 0)], tmax=6)


def why():
    s = strings([23])[23]; c = comps(s)[0]; K = s.s.roots[c]; q = np.linalg.svd(K)[2][:5].T; n = np.round(((s.s.X @ q) ** 2).sum(1), 2); t = C()
    for a in range(len(n)): t[s.s.nm[a], "neutral to ours" if not s.w1[a].any() and not s.w[a].any() else "ours", float(n[a])] += int(s.s.m[a])
    print("states by class, our charges and norm of the hidden SU(6) weight", dict(sorted(t.items())))


if __name__ == "__main__":
    c = sys.argv[1]; print("==", *sys.argv[1:], os.environ.get("POINT", ""), flush=True)
    dict(table=table, bottom=bottom, why=why, parity=parity, top=top, down=down, search=search, scan=scan, point=point, forces=forces, hidden=hidden, yukawa=yukawa, plane=plane, proton=proton)[c](*sys.argv[2:])
