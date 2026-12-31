#!/usr/bin/env python3
# ruff: noqa: B023, E402, E501, E701, E702, E731, E741, N803, N806
"""build-six2: turn (1,2,3)/6, left E8 + E8 + D4 + A2, a line of ORDER TWO that cuts a hidden E7 to SU(8) (report build-six2.md)

C74 (environment): folder with build_turn123.py and build_line3.py of the branch build-excess; their code for a line of order three is read with 3 -> 2 where the order of the line enters.
M (environment)  : string without a line, indices of build_turn123.py (default 9,1,0,3)
lines OUT        : every line that cuts E7 to SU(8): places with three families
vacuum PLACE     : strict count of the forces with SU(8) whole
parity PLACE     : matter parities with SU(8) whole
relax PLACE      : masses the forces ask for, and fields switched off one by one
off PLACE        : fields of the parity switched off by the miss itself, waiting pairs followed up to eight fields
facts PLACE      : size of the values, terms of SU(8), H_d and proton with the parity
anomaly PLACE    : index of the odd fields for each force
stop PLACE       : terms that can stop the chiral SU(8)
held PLACE [ON]  : strict miss at the least size that D = 0 allows
rules IN         : forces, unpaired matter, matter of SU(8), check of the lock on every field, first-order tops
"""
import collections
import itertools
import os
import pathlib
import pickle
import re
import sys
import time
import types

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching as match

sys.path[:0] = [os.environ.get("C74", "."), str(pathlib.Path(__file__).resolve().parent), os.environ.get("PURE", ".")]
import build_turn123 as TT

M0 = tuple(map(int, os.environ.get("M", "9,1,0,3").split(",")))
TT.patch(); os.environ.update(THIRD="D4A2", MOTHER=",".join(map(str, TT.index(*M0))))


def order_two():
    """build_line3.py for a line of order two: ranges of b, reductions of W, closing (W^2 whole), relative phases 0 and 1; W on D4 may be any of the four centres of SO(8)"""
    t = pathlib.Path(TT.__file__).with_name("build_line3.py").read_text()
    new = [("ZZ = (0, 2 / 3, 4 / 3)", "ZZ = (0, 1)"), ("itertools.product(range(3), repeat=n)", "itertools.product(range(2), repeat=n)"), ("np.arange(3**n)", "np.arange(2**n)"),
           ("% 3) @ 3**np.arange(n - 1, -1, -1)", "% 2) @ 2**np.arange(n - 1, -1, -1)"), ("w @ s / 3 for w", "w @ s / 2 for w"), ("if not (abs(w[:4]) > 1e-6).any()]", "if (abs(r[:, :4] @ w[:4] - np.round(r[:, :4] @ w[:4])) < 1e-6).all()]"),
           ("for u in range(3)]", "for u in range(2)]"), ("abs(1.5 * W2 - np.round(1.5 * W2))", "abs(W2 - np.round(W2))"), ("self.sector(0, b, 0, 0) for b in range(3)", "self.sector(0, b, 0, 0) for b in range(2)"), ("            for b in range(3):\n                for (g, ph), rr", "            for b in range(2):\n                for (g, ph), rr")]
    for a, b in new: assert t.count(a) == 1, (a, t.count(a)); t = t.replace(a, b)
    assert not re.search(r"for b in range\(3\)|for u in range\(3\)", t)
    m = types.ModuleType("build_line3"); m.__file__ = "build_line3 (order two)"; sys.modules["build_line3"] = m; exec(compile(t, "build_line3_order2", "exec"), m.__dict__); return m


L = order_two(); C = collections.Counter
R8 = L.comp("E8")[0]
E7 = max(L.blocks(R8[abs(R8 @ L.VV[1] - np.round(R8 @ L.VV[1])) < 1e-6]), key=len); assert len(E7) == 126


def left(w):
    r = E7[abs(E7 @ w - np.round(E7 @ w)) < 1e-6]; return "+".join(sorted(L.name(b)[0] for b in L.blocks(r)))


def lines(out):
    O = L.classes(); t = [left(w) for w in O[1]]; W2, vw, ok = L.closing(O); full = L.classes
    print("string", M0, "| classes of the line in each block", [len(o) for o in O], "; triples that close", int(ok.sum()), "|", {k: (n, int(ok[:, [i for i, z in enumerate(t) if z == k]].sum())) for k, n in C(t).items()})
    j = [i for i, z in enumerate(t) if z == "SU(8)"]; L.classes = lambda: [O[0], [O[1][i] for i in j], O[2]]; t0 = time.time(); L.count(out, limit="100"); L.classes = full
    r = [(o[0], j[o[1]], *o[2:]) for o in pickle.load(open(out, "rb"))]; pickle.dump(r, open(out, "wb")); print("SU(8): places with three families", len(r), "; strings", len({z[:4] for z in r}), round(time.time() - t0), "s", r[:4], flush=True)


def hidden(o, O, X, g):
    """the SU(8) (roots in 33 coordinates, whole block of the forces that holds it), and the numbers of 8, 8bar, 28, 28bar and others"""
    w = O[1][o[1]]; r = E7[abs(E7 @ w - np.round(E7 @ w)) < 1e-6]; r = np.hstack([np.zeros((len(r), 12)), r, np.zeros((len(r), 9))]); big = next(b for b in L.blocks(g) if (abs(b @ r.T) > 1e-6).any())
    s = L.simple(r); A = np.round(s @ s.T); e = [i for i in range(7) if (A[i] == -1).sum() == 1]; order = [e[0]]
    while len(order) < 7: order.append(next(i for i in range(7) if A[order[-1], i] == -1 and i not in order))
    q = np.round(X @ s[order].T).astype(int); n = {"8": (1, 0, 0, 0, 0, 0, 0), "8b": (0, 0, 0, 0, 0, 0, 1), "28": (0, 1, 0, 0, 0, 0, 0), "28b": (0, 0, 0, 0, 0, 1, 0), "56": (0, 0, 1, 0, 0, 0, 0), "56b": (0, 0, 0, 0, 1, 0, 0), "70": (0, 0, 0, 1, 0, 0, 0), "63": (1, 0, 0, 0, 0, 0, 1)}
    return r, L.name(big)[0], {k: int((q == v).all(1).sum()) for k, v in n.items() if (q == v).all(1).any()}, (q @ np.arange(1, 8)) % 8


def lost(o, O):
    """a visible root x that joins colour and weak force, with W.x half-whole and V.x whole"""
    Y = L.broken(O[0][o[0]])[o[4]][2]; r = R8[np.round(6 * abs(R8 @ Y)) == 5]; w = O[0][o[0]]; z = r @ L.VV[0]
    return r[0] if abs(z - np.round(z)).max() < 1e-6 and (abs(r @ w - np.round(r @ w)) > .4).all() else None


def rules(inp, first="0", last="999"):
    O = L.classes(); seen = {}
    for o in pickle.load(open(inp, "rb"))[int(first):int(last)]:
        why, x = L.look(o, O); ln = L.Line([O[0][o[0]], O[1][o[1]], O[2][o[2]]], L.ZZ[o[3]]); lab, X = ln.fields(); g = ln.gauge(); r, big, n, N8 = hidden(o, O, X, g); v = lost(o, O)
        if v is None: key = ("the turn also separates", why)
        else:
            f = X[:, :12] @ v; half = abs(f - np.round(f)) > 1e-6; bad = int((half != (N8 % 2 == 1)).sum())
            key = [why, "/".join(sorted(L.name(b)[0] for b in L.blocks(g))), "SU(8) in", big, "fields", len(X), "half", int(half.sum()), "lock fails in", bad, "content", tuple(n.items()), "b", 24 - (n.get("8", 0) + n.get("8b", 0) + 6 * (n.get("28", 0) + n.get("28b", 0)) + 15 * (n.get("56", 0) + n.get("56b", 0)) + 20 * n.get("70", 0) + 16 * n.get("63", 0)) / 2, "SO(8)", tuple(x.get("hidden", ())), "D = 0 values", x.get("values"), "left over", tuple(sorted(x.get("left", {}).items())) if why == "PASS" else ""]
            if why == "PASS": j = L.judge(x); key += ["Q u H by Higgs", tuple(j["tops"]), "d", j["down"], "u d d", j["udd"], "L L e", j["lle"], "extra pairs", sum(j["kinds"].values()), tuple(j["kinds"].items())]
            key = tuple(key)
        seen.setdefault(key, []).append(o)
    for k, v in seen.items(): print(len(v), *k, "|", v[:3], flush=True)


def string(o):
    """the String of build_count74.py with the sector of the line counted modulo two; SU(8) of the string in s.eight"""
    import build_count74 as B
    class Two(B.String):
        def good(s, f):
            f = list(f); H, k, a = s.H[f].sum(0), s.K[f].sum(0), s.sec[f].sum(0)
            return not (H % 6).any() and (H >= 6).all() and not a[0] % 6 and not a[1] % 2 and tuple((-k).tolist()) in B.reach(tuple((H // 6 - 1).tolist()))

        def find(s, *f, most=4):
            f = list(map(int, f)); need = -s.h[f].sum(); key = (need, tuple(s.H[f].sum(0)), tuple(s.K[f].sum(0)), tuple(s.sec[f].sum(0) % (6, 2)))
            if key not in s.memo: s.memo[key] = s._find(f, need, most)
            return s.memo[key]
    assert B.L is L; s = Two(o); s.eight, s.big, s.matter, s.N8 = hidden(s.o, L.classes(), s.X, s.x["g"]); return s


def heavy(s, most=4):
    """pairs of 8 with 8bar, and of 28 with 28bar, by number of fields (highest weights by hidden())"""
    n = C(); r = L.simple(s.eight); q = np.round(s.X @ r.T).astype(int)
    for k in {tuple(v) for v in q.tolist() if min(v) >= 0 and any(v)}:
        I, J = np.flatnonzero((q == k).all(1)), np.flatnonzero((q == -np.array(k)).all(1))                  # one weight and its opposite: one state of each pair
        if not len(J): continue
        M = np.array([[min(s.find(i, j, most=most)[0], 5) if s.paid(i, j) else 99 for j in J] for i in I]); z = [int((match(csr_matrix(M <= m), "column") >= 0).sum()) for m in range(1, 6)]; n[(*k, int(abs(((s.X[I[0]] @ np.linalg.svd(s.eight)[2][:7].T)**2).sum() - .875) > .01))] = [*np.diff([0, *z]).tolist(), "never", min(len(I), len(J)) - z[-1], "of", len(I), len(J)]
    return dict(n)


def b8(s):
    n = lambda k: s.matter.get(k, 0); return 24 - (6 * abs(n("28") - n("28b")) + abs(n("8") - n("8b"))) / 2


def cost(pairs):
    """powers of x in the scale of SU(8) to the power b: each pair of 8 counts once and each pair of 28 six times; heavy() lists every pair twice"""
    return sum(n * (i + 1) * (1 if k[-1] == 0 else 6) for k, z in pairs.items() for i, n in enumerate(z[:5]) if isinstance(n, int)) / 2


def score(s, tab, fam, e, load, show=True, xs=(.03, .05, .1, .2, .3)):
    """as score of build_count74.py, with the pairs that are chiral under SU(8) (kind 1, Y = 1/2, never by charges) at the scale of SU(8), b = 24 less half the index of its net matter; load = fields that its heavy pairs cost"""
    import math

    import build_pureworld as PW
    from build_onesize import INV, slope
    PW.SIZE_OF_FORCE[0] = 6.; w = 1 / np.array([5 / 3, 1, 1]); fam, tab = C(fam), {k: dict(v) for k, v in tab.items()}; k = "2", 3.
    if fam[k]: fam[k] -= 1
    else: tab[k][max(q for q, v in tab[k].items() if v)] -= 1
    odd = {k: v for k, v in fam.items() if k in (("1", 3.), ("2", 0.), ("3", 1.))}; low = {k: v for k, v in fam.items() if k not in odd and v}; res = {}
    for x in xs:
        l, best = -math.log(x), (99,)
        for y in np.arange(9, 27, .1):
            for f in (.2, 1., 5.):
                m = PW.brake(y, f) * x**(e / 6)
                if m < 1e3: continue
                T = math.log(PW.string(y) / m); T8 = min(T, (2 * math.pi * y + load * l) / b8(s))
                v = (INV(m) + PW.BS * T / PW.PI2 - sum(slope(k) * u * min(T, n * l) for k, z in tab.items() for n, u in z.items()) / PW.PI2 - sum(slope(k) * u * T for k, u in low.items()) / PW.PI2 - sum(slope(k) * u * T8 for k, u in odd.items()) / PW.PI2) * w - y
                best = min(best, (float(abs(v).max()), round(float(y), 1), float(m), np.round(v, 1).tolist(), PW.string(y) * math.exp(-T8)))
        res[x] = best
    x = min(res, key=lambda q: res[q][0]); b = res[x]
    if show: print("   chiral under SU(8), at its scale:", odd, "| light to the brake", low, "| least miss by x:", {q: round(z[0], 2) for q, z in res.items()}, "| best x", x, "1/alpha", b[1], "m", f"{b[2]:.0e}", "SU(8) at", f"{b[4]:.0e}", "(Y, weak, colour)", b[3], flush=True)
    return b[0], x


def vacuum(o):
    """strict count with the neutral singlets of SU(8) and SO(8) on"""
    import build_count74 as B
    s = string(o); E = s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]; g = s.x["g"]
    print("string", M0, s.o, "SU(8) in", s.big, "matter", s.matter, "| neutral", len(s.A), "singlets of SU(8)", len(E), end=" ")
    if L.flat(s.X[E], s.t) is None: print(": D = 0 impossible with SU(8) whole"); return
    s.set(E); stay = g[(abs(g @ s.X[s.N].T) < 1e-6).all(1)]; print("on", len(s.N), "rank", len(s.B), "| extra U(1)", 22 - 4 - 4 - 7 - len(s.B) - sum(np.linalg.matrix_rank(b, tol=1e-6) for b in L.blocks(stay) if L.name(b)[0] not in ("SO(8)", "SU(8)") and not (abs(b @ s.x["sm"].T) > 1e-6).any()), "| forces whole", sorted(L.name(b)[0] for b in L.blocks(stay)))
    tab, fam, e, how = B.content(s); B.tell(tab, fam, e, how); h = heavy(s); print("   pairs of SU(8) by weight, with 1..4, more fields:", h); load = cost(h); print("   fields that the masses of SU(8) matter cost in all", load); score(s, tab, fam, e, load)


def signs(s, top, most=2**20):
    """{even singlets of SU(8): signs of all fields} for the sign rules that leave our forces, SO(8) and SU(8) alone, with net three odd Q, u, d, L, e, no net even ones, and a first-order top (odd, odd, even); number of rules; top: list of (Q, u, H)"""
    from build_fewloose import solve
    g = s.x["g"]; z = s.x["sm"][:3]; ours = g[abs(g - g @ np.linalg.pinv(z) @ z).max(1) < 1e-6]; assert len(ours) == 8; keep = np.vstack([s.eight, s.root, ours]); Z = L.integers(np.vstack([s.X, keep])); R, Z = Z[len(s.X):], Z[:len(s.X)]; E = s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]
    at = lambda z, w, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))]; o = (0, 0); groups = [(at((1, 0), 1, 1), at((-1, 0), -1, -1)), (at((-1, 0), 0, -4), at((1, 0), 0, 4)), (at((-1, 0), 0, 2), at((1, 0), 0, -2)), (at(o, 1, -3), at(o, -1, 3)), (at(o, 0, 6), at(o, 0, -6))]
    x, k = solve(R, [0] * len(R), 2); out = {}; n = 2**len(k); assert not x.any() and n <= most, n
    for part in range(0, n, 2**14):
        K = (np.arange(part, min(n, part + 2**14))[:, None] >> np.arange(len(k))) & 1; P = (Z @ ((K @ k) % 2).T) % 2; ok = np.all([P[a].sum(0) - P[b].sum(0) == 3 for a, b in groups], 0); up = np.any([(P[q] == 1) & (P[u] == 1) & (P[h] == 0) for q, u, h in top], 0) if top else np.zeros(len(ok), bool)
        for j in np.flatnonzero(ok & up): out.setdefault(tuple(int(i) for i in E if not P[i, j]), P[:, j])
        signs.three = getattr(signs, "three", 0) * (part > 0) + int(ok.sum())
    return out, n


def tops(s):
    at = lambda z, w, y: np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))
    return [(int(q), int(u), int(h)) for q in at((1, 0), 1, 1) for u in at((-1, 0), 0, -4) for h in at((0, 0), -1, 3) if s.h[[q, u, h]].sum() == 0 and s.good([q, u, h])]


def parity(o, secs="50"):
    """matter parities with SU(8) whole and D = 0: extra forces, pairs without a mass, strict miss"""
    import build_count74 as B
    s, t0 = string(o), time.time(); t = tops(s); print("SU(8)", s.matter, "b of its net matter", b8(s)); print("string", M0, s.o, "first-order tops (Q, u, H)", t, "sectors", [[(int(s.sec[i][0]), int(s.sec[i][1])) for i in z] for z in t]); r, n = signs(s, t); seen = {e: [q[2] for q in t if r[e][q[0]] and r[e][q[1]] and not r[e][q[2]]] for e in r if len(e) and L.flat(s.X[list(e)], s.t) is not None}
    print("  sign rules", n, "| with three net odd Q, u, d, L, e", signs.three, "| even sets with a top too", len(r), "sizes", dict(C(len(e) for e in r)), "| with D = 0", len(seen))
    for e in sorted(seen, key=len, reverse=True):
        if time.time() - t0 > float(secs): print("  clock"); break
        s.set(np.array(e)); tab, fam, x, how = B.content(s, 3); q = heavy(s, 3); load = cost(q); m = score(s, tab, fam, x, load, show=False)
        print("  Higgs", seen[e], "even", len(e), "on", len(s.N), "rank", len(s.B), "of 7 | never", {f"{k[0]}({k[1]:g}/6)": v for k, v in fam.items()}, "| SO(8) exponent", x, "| miss", round(m[0], 2), "x", m[1], "least size", size(s, s.N), "|", {f"{k[0]}({k[1]:g}/6)": v for k, v in tab.items()} if m[0] < 4 else "", flush=True)


def bound(s, tab, fam, e, load, xs=(.03, .1, .3)):
    """least miss if coloured and weak pairs could weigh anything between the brake and x^n: which masses the forces ask for"""
    import math

    import build_pureworld as PW
    from build_onesize import INV, slope
    from scipy.optimize import linprog
    PW.SIZE_OF_FORCE[0] = 6.; w = 1 / np.array([5 / 3, 1, 1]); odd = {k: v for k, v in fam.items() if v and k in (("1", 3.), ("2", 0.), ("3", 1.))}; Z = [(k, n, v) for k, z in tab.items() if k[0] != "1" for n, v in z.items() if v]; J = np.array([slope(k) * w * v for k, _, v in Z]).T / PW.PI2; res = {}
    for x in xs:
        l, best = -math.log(x), (99,)
        for y in np.arange(9, 27, .5):
            for f in (.2, 1., 5.):
                m = PW.brake(y, f) * x**(e / 6)
                if m < 1e3: continue
                T = math.log(PW.string(y) / m); T8 = min(T, (2 * math.pi * y + load * l) / b8(s)); v = (INV(m) + PW.BS * T / PW.PI2 - sum(slope(k) * u * min(T, n * l) for k, z in tab.items() if k[0] == "1" for n, u in z.items()) / PW.PI2 - sum(slope(k) * u * T8 for k, u in odd.items()) / PW.PI2) * w - y
                h = linprog(np.r_[np.zeros(len(Z)), 1], A_ub=np.vstack([np.c_[-J, -np.ones(3)], np.c_[J, -np.ones(3)]]), b_ub=np.r_[-v, v], bounds=[(min(T, n * l), T) for _, n, _ in Z] + [(0, None)], method="highs")
                if h.fun is not None and h.fun < best[0] - 1e-6: best = (h.fun, float(y), m, PW.string(y) * math.exp(-T8), {f"{k[0]}({k[1]:g}/6) n={n} x{q:g}": f"{PW.string(y) * math.exp(-t):.0e}" for (k, n, q), t in zip(Z, h.x, strict=False)})
        res[x] = best; print("   free masses, x", x, "miss", round(float(best[0]), 2), "1/alpha", best[1], "m", f"{best[2]:.0e}", "SU(8) at", f"{best[3]:.0e}", "masses in GeV", best[4], flush=True)


def relax(o, secs="45", par="1"):
    """fields switched off one by one, starting from the first parity (par = 1) or from all singlets of SU(8); D = 0 stays"""
    import build_count74 as B
    s, t0, kept, best, step = string(o), time.time(), set(), (99,), 0; r = signs(s, tops(s))[0]; s.set(np.array(next(iter(r))) if int(par) else s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)])
    def now():
        tab, fam, x, _ = B.content(s, 4); q = heavy(s, 4); load = cost(q); return tab, fam, x, load
    c = now(); print("string", M0, s.o, "start: on", len(s.N), {f"{k[0]}({k[1]:g}/6)": v for k, v in c[0].items()}, "exponent", c[2]); score(s, *c); bound(s, *c)
    while True:
        c = now(); m = score(s, *c, show=False); step += 1
        if m[0] < best[0]: best = (m[0], m[1], len(s.N), len(s.B), c, s.N.tolist())
        hit = C()
        for k, (I, J) in B.kinds(s.c, s.w, s.y).items():
            if k[0] == "1": continue
            for i in I:
                for j in J:
                    n, z = s.find(i, j)
                    if n <= 3: hit.update({v: (5 if k[0] == "Q" else 1) * (4 - n) for v in set(z)})
        z = [v for v, _ in sorted(hit.items(), key=lambda q: (-q[1], q[0])) if v not in kept]; old = s.N
        if not z or time.time() - t0 > float(secs): print("  stopped:", "clock" if z else "nothing more", "steps", step); break
        for v in z:
            rest = np.array([q for q in old if q != v])
            if L.flat(s.X[rest], s.t) is not None: s.set(rest); break
            kept.add(v)
        else: print("  D = 0 needs all the rest; steps", step, "on", len(s.N)); break
    print("  best miss", round(best[0], 2), "x", best[1], "on", best[2], "rank", best[3], {f"{k[0]}({k[1]:g}/6)": v for k, v in best[4][0].items()}, "never", {f"{k[0]}({k[1]:g}/6)": v for k, v in best[4][1].items()}, "fields", best[5])


def sums(s, n):
    """sorted sums of the hashes of n fields that are on, with the fields"""
    if not hasattr(s, "bag") or s.bag[0] != tuple(s.N): s.bag = (tuple(s.N), {1: (s.h[s.N], s.N[:, None])})
    d = s.bag[1]
    for k in range(2, n + 1):
        if k in d: continue
        h, f = d[k - 1]; last = np.searchsorted(s.N, f[:, -1]); rows = [np.flatnonzero(last <= j) for j in range(len(s.N))]; d[k] = np.concatenate([h[r] + s.h[s.N[j]] for j, r in enumerate(rows)]), np.vstack([np.c_[f[r], np.full(len(r), s.N[j])] for j, r in enumerate(rows)])
    if ("s", n) not in d: r = np.argsort(d[n][0], kind="stable"); d["s", n] = d[n][0][r], d[n][1][r]
    return d["s", n]


def deep(s, *w, top=8, tries=20000):
    """least number of fields (5 to TOP) that pays the product of the fields W with the rules of the right side; 99 if none"""
    need = -s.h[list(w)].sum()
    for n in range(5, top + 1):
        a, b = n // 2, n - n // 2; ha, fa = sums(s, a); hb, fb = sums(s, b); lo, hi = np.searchsorted(hb, need - ha, "left"), np.searchsorted(hb, need - ha, "right"); t = 0
        for u in np.flatnonzero(hi > lo):
            for r in range(lo[u], hi[u]):
                t += 1
                if s.good([*w, *fa[u], *fb[r]]): return n
            if t > tries: break
    return 99


def content(s, top=8):
    """as content of build_count74.py for coloured and weak pairs, with the waiting ones followed up to TOP fields; loose pairs as there"""
    import build_count74 as B
    tab, fam = {}, C()
    for k, (I, J) in B.kinds(s.c, s.w, s.y).items():
        ok = np.array([[s.paid(i, j) for j in J] for i in I]); n = np.array([[s.find(i, j)[0] if ok[a, b] else 99 for b, j in enumerate(J)] for a, i in enumerate(I)]); f = .5 if k == ("2", 0.) else 1.; full = int((match(csr_matrix(ok), "column") >= 0).sum()); size = lambda q: int((match(csr_matrix(n <= q), "column") >= 0).sum())
        if k[0] != "1" and size(4) < full:
            for a, b in np.argwhere(ok & (n > 4)): n[a, b] = deep(s, int(I[a]), int(J[b]), top=top)
        z = [0, *[size(q) for q in range(1, top + 1)], full]; tab[k] = {q: (z[q] - z[q - 1]) * f for q in range(1, top + 2) if z[q] > z[q - 1]}
        if min(ok.shape) > full: fam[k] = (min(ok.shape) - full) * f
    return tab, fam


def try_off(o, secs="50", start="", par="1"):
    """fields of the parity switched off by the miss itself: at each step the field whose loss lowers the miss most (D = 0 kept, rank 7 kept); START: comma list of fields that are on"""
    import build_count74 as B
    s, t0 = string(o), time.time(); r = {e: P for e, P in signs(s, tops(s))[0].items() if L.flat(s.X[list(e)], s.t) is not None}; s.set(np.array([int(v) for v in start.split(",")] if start else next(iter(r)) if int(par) else s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]))
    rank = len(s.B)

    def now():
        tab, fam = content(s); q = heavy(s); load = cost(q); return tab, fam, B.content(s, 4)[2], load
    f = lambda z: {f"{k[0]}({k[1]:g}/6)": dict(v) for k, v in z.items()}; c = now(); best = score(s, *c, show=False); print("string", M0, s.o, "on", len(s.N), "miss", round(best[0], 2), best[1], f(c[0]), "|", round(time.time() - t0, 1), "s", flush=True)
    while time.time() - t0 < float(secs):
        old, got = s.N.copy(), []
        for v in old:
            rest = old[old != v]
            if L.flat(s.X[rest], s.t) is None: continue
            s.set(rest)
            if len(s.N) < len(rest) or len(s.B) < rank: continue
            c = now(); m = score(s, *c, show=False); got.append((m[0], int(v), m[1], c))
            if time.time() - t0 > float(secs): print("  clock inside a step"); break
        if not got or min(got, key=lambda z: z[0])[0] > best[0] - .02: s.set(old); print("  no single field helps; tried", len(got)); break
        b = min(got, key=lambda z: z[0]); best = b[0], b[2]; s.set(old[old != b[1]]); print("  off", b[1], "on", len(s.N), "miss", round(b[0], 2), "x", b[2], f(b[3][0]), "|", round(time.time() - t0, 1), "s", flush=True)
    print("  on:", ",".join(map(str, s.N.tolist()))); score(s, *now())


def size(s, F):
    """least possible largest value of the fields F with D = 0, in units of the string: x^2 = g^2 M_P^2 p / (16 pi^2 M^2), sum of X p = - t / 12 (the usual one-loop size; it is the formula of build-eight)"""
    import math

    import build_pureworld as PW
    from scipy.optimize import linprog
    n = len(F); r = linprog(np.r_[np.zeros(n), 1], A_ub=np.c_[np.eye(n), -np.ones(n)], b_ub=np.zeros(n), A_eq=np.c_[s.X[F].T, np.zeros(s.X.shape[1])], b_eq=-s.t / 12, bounds=[(0, None)] * (n + 1), method="highs")
    return {y: round(math.sqrt(4 * math.pi / y * r.fun / (16 * math.pi**2)) * 2.435e18 / PW.string(y), 2) for y in (10, 15, 20)} if r.status == 0 else None


def facts(o):
    """best parity: size of the values, terms that stop SU(8), first-order down couplings with the Higgs of the tops, proton"""
    s = string(o); T = tops(s); r = signs(s, T)[0]; print("string", M0, s.o, "all singlets of SU(8): least size at 1/alpha 10, 15, 20", size(s, s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)])); at = lambda z, w, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))]; o0 = (0, 0)
    e0 = L.simple(s.eight); q = np.round(s.X @ e0.T).astype(int); norm = np.round(((s.X @ np.linalg.svd(s.eight)[2][:7].T)**2).sum(1), 3)
    for e, P in r.items():
        s.set(np.array(e)); print(" parity: even", len(e), "on", len(s.N), "rank", len(s.B), "least size", size(s, np.array(e)))
        # antisymmetric table: four weights of it that add up to zero, and each with two eights of opposite weight
        A = np.flatnonzero(abs(norm - 1.5) < .01); E = np.flatnonzero(abs(norm - .875) < .01); W = {tuple(q[i]) for i in A}; a = tuple(q[A[0]])
        four = next(z for z in ((a, b, c, tuple(-(np.array(a) + b + c))) for b in W for c in W) if z[3] in W and len(set(z)) == 4 and all((np.array(u) != -np.array(v)).any() for u in z for v in z)); f = [next(int(i) for i in A if tuple(q[i]) == w) for w in four]; print("   28bar^4: least number of even fields", s.find(*f)[0], "signs", [int(P[i]) for i in f])
        x = q[A[0]]; I = [int(i) for i in E if any((q[i] + q[j] + x == 0).all() for j in E)]; u = tuple(q[I[0]]); I1, I2 = [i for i in I if tuple(q[i]) == u], [i for i in I if tuple(q[i]) == tuple(-x - np.array(u))]; print("   28bar 8 8: electric charge x 2 of the eights", [round(float(s.y[i] / 3), 1) for i in I1], "signs", [int(P[i]) for i in I1], "fields:", [[s.find(int(A[0]), i, j)[0] for j in I2] for i in I1])
        Q1, u1, d1, Hd, Hu = at((1, 0), 1, 1), at((-1, 0), 0, -4), at((-1, 0), 0, 2), at(o0, -1, -3), [h for h in {z[2] for z in T} if not P[h]]
        print("   odd Q", [(i, int(s.sec[i][0]), int(s.sec[i][1])) for i in Q1 if P[i]], "even Q", [i for i in Q1 if not P[i]], "| Higgs of the tops", [(z, [int(P[i]) for i in z]) for z in T])
        conj = {h: [int(j) for j in at(o0, 1, -3) if (abs(s.X[j] + s.X[h] - (s.X[j] + s.X[h]) @ s.B.T @ s.B).max() < 1e-4)] for h in Hu}; mu = {h: sorted((s.find(h, j)[0], j, int(P[j])) for j in v if not P[j])[:4] for h, v in conj.items()}; print("   mass of those Higgs with even (0,0,2,-3): fields", mu)
        print("   first order Q d H_d, all odd odd even:", [(i, j, k) for i in Q1 if P[i] for j in d1 if P[j] for k in Hd if not P[k] and s.h[[i, j, k]].sum() == 0 and s.good([i, j, k])], "| Q d H_d with fields:", {k: min(s.find(i, j, k)[0] for i in Q1 if P[i] for j in d1 if P[j]) for k in Hd if not P[k]})
        Q2, Q3, u2, d3, Lm, ee, D = at((-1, 1), -1, 1), at((0, -1), 1, 1), at((1, -1), 0, -4), at((0, 1), 0, 2), at(o0, -1, -3), at(o0, 0, 6), at((0, -1), 0, -2); odd = lambda v: [i for i in v if P[i]]; ev = lambda v: [i for i in v if not P[i]]
        g = lambda *v: dict(sorted(C(s.find(*z, most=3)[0] for z in itertools.product(*v)).items()))
        print("   proton, odd fields only: Q Q Q L", g(odd(Q1), odd(Q2), odd(Q3), odd(Lm)), "u u d e", g(odd(u1), odd(u2), odd(d3), odd(ee)), "| Q Q D (D even)", g(odd(Q1), odd(Q2), ev(D)), "u e D", g(odd(u1), odd(ee), ev(at((1, 0), 0, -2))), "| u d d must be 99:", g(odd(u1), odd(at((1, -1), 0, 2)), odd(d3)), flush=True)


def anomaly(o):
    """for every parity: index (8 or 3 or 2 = 1) of the odd fields for each force, modulo two; all sign rules with three odd families, top or not, D = 0 or not"""
    s = string(o); T = tops(s); r = signs(s, T)[0]; forces = {"SU(8)": s.eight, "SO(8)": s.root, "weak": s.x["sm"][2:3], "colour": s.x["sm"][:1]}
    for e, P in r.items():
        if L.flat(s.X[list(e)], s.t) is None: continue
        z = {k: round(float(((s.X[P == 1] @ v[0])**2).sum() / 2), 2) for k, v in forces.items()}; s.set(np.array(e)); q = np.round(s.X @ L.simple(s.eight).T).astype(int); hi = [i for i, v in enumerate(q.tolist()) if min(v) >= 0 and any(v)]
        print("string", M0, s.o, "even", len(e), "| index of the odd fields", z, "| SU(8) multiplets (weight, 6Y, sign)", sorted((tuple(q[i].tolist()), int(s.y[i]), int(P[i])) for i in hi), flush=True)


def stop(o):
    """terms that can stop the chiral SU(8): 28bar 8 8, its square in the four net eights, 28bar^4; with all singlets on and with each parity"""
    s = string(o); r = signs(s, tops(s))[0]; e0 = L.simple(s.eight); q = np.round(s.X @ e0.T).astype(int); norm = np.round(((s.X @ np.linalg.svd(s.eight)[2][:7].T)**2).sum(1), 3); every = s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]
    A = {tuple(q[i]): int(i) for i in np.flatnonzero(abs(norm - 1.5) < .01)}; E = [int(i) for i in np.flatnonzero(abs(norm - .875) < .01)]; neg = lambda *v: tuple(-np.sum(v, 0))
    a = next(iter(A)); u = sorted({tuple(q[i]) for i in E if neg(a, q[i]) in {tuple(q[j]) for j in E}}); w1, w2 = u[0], neg(a, u[0]); b = next(b for b in A if b != a and any(neg(b, v) in {tuple(q[j]) for j in E} for v in {tuple(q[j]) for j in E} - {w1, w2}) and {tuple(q[j]) for j in E if neg(b, q[j]) in {tuple(q[k]) for k in E}}.isdisjoint({w1, w2})); v1 = next(tuple(q[j]) for j in E if neg(b, q[j]) in {tuple(q[k]) for k in E}); v2 = neg(b, v1)
    four = next(z for z in ((a, b, c, neg(a, b, c)) for c in A) if z[3] in A and len(set(z)) == 4 and z[2] not in (a, b) and all(tuple(np.add(x, y)) not in A for x, y in itertools.combinations(z, 2)) and np.linalg.matrix_rank(np.array(z)) == 3)
    at = lambda v: [i for i in E if tuple(q[i]) == v]; n4 = lambda f: min(s.find(*f)[0], 99)
    for e, P in [(tuple(every), None), *r.items()]:
        s.set(np.array(e)); f = [A[z] for z in four]; h = n4(f); h = deep(s, *f) if h == 99 else h; one = {(int(s.y[i] / 3), int(s.y[j] / 3), i, j): s.find(A[a], i, j)[0] for i in at(w1) for j in at(w2) if s.find(A[a], i, j)[0] < 99}
        best = {}; free = [k for k in range(len(at(w1))) if P is None or not P[at(w1)[k]]]                      # flavours in the same order for every weight
        for z in itertools.permutations(free, 4):
            if z[0] < z[1] and z[2] < z[3] and z[0] < z[2]: best[z] = n4([A[a], A[b], at(w1)[z[0]], at(w2)[z[1]], at(v1)[z[2]], at(v2)[z[3]]])
        print("string", M0, s.o, "on", len(s.N), "all singlets" if P is None else "parity", "| 28bar^4:", h, "fields | 28bar 8 8:", one, "| (28bar 8 8)^2, four different eights:", dict(C(best.values())), flush=True)


def held(o, on=""):
    """strict miss of a set of fields (default: first parity) at the least size that D = 0 allows for it, for equal values of that size"""
    s = string(o); r = {e: P for e, P in signs(s, tops(s))[0].items() if L.flat(s.X[list(e)], s.t) is not None}; s.set(s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)] if on == "all" else np.array([int(v) for v in on.split(",")] if on else next(iter(r)))); z = size(s, s.N)
    import build_count74 as B
    tab, fam = content(s); e = B.content(s, 4)[2]; q = heavy(s); load = cost(q); print("string", M0, s.o, "on", len(s.N), "least size", z, "SO(8) exponent", e, "load", load); print('b of SU(8)', b8(s)); score(s, tab, fam, e, load, xs=(z[15],))


if __name__ == "__main__": {"lines": lines, "rules": rules, "vacuum": vacuum, "parity": parity, "relax": relax, "off": try_off, "facts": facts, "anomaly": anomaly, "stop": stop, "held": held}[sys.argv[1]](*sys.argv[2:])
