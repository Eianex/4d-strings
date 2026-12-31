#!/usr/bin/env python3
# ruff: noqa: B023, E402, E501, E701, E702, E731, E741, N803, N806
"""build-six2: turn (1,2,3)/6, left E8 + E8 + D4 + A2, a line of ORDER TWO that cuts a hidden E7 to SU(8) (report build-six2.md)

C74 (environment): folder with build_turn123.py and build_line3.py of the branch build-excess; their code for a line of order three is read with 3 -> 2 where the order of the line enters.
M (environment)  : string without a line, indices of build_turn123.py (default 9,1,0,3)
lines OUT        : every line that cuts E7 to SU(8): places with three families
vacuum PLACE     : strict count of the forces with SU(8) whole
parity PLACE     : matter parities with SU(8) whole
relax PLACE      : masses the forces ask for, and fields switched off one by one
rules IN         : forces, unpaired matter, matter of SU(8), check of the lock on every field, first-order tops
"""
import collections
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
        M = np.array([[min(s.find(i, j, most=most)[0], 5) if s.paid(i, j) else 99 for j in J] for i in I]); z = [int((match(csr_matrix(M <= m), "column") >= 0).sum()) for m in range(1, 6)]; n[k] = [*np.diff([0, *z]).tolist(), "never", min(len(I), len(J)) - z[-1], "of", len(I), len(J)]
    return dict(n)


def score(s, tab, fam, e, load, show=True, xs=(.03, .05, .1, .2, .3)):
    """as score of build_count74.py, with the pairs that are chiral under SU(8) (kind 1, Y = 1/2, never by charges) at the scale of SU(8), b = 19; load = fields that its heavy pairs cost"""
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
                T = math.log(PW.string(y) / m); T8 = min(T, (2 * math.pi * y + load * l) / 19)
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
    tab, fam, e, how = B.content(s); B.tell(tab, fam, e, how); h = heavy(s); print("   pairs of SU(8) by weight, with 1..4, more fields:", h); load = sum(n * (i + 1) for k, z in h.items() for i, n in enumerate(z[:5]) if isinstance(n, int)); print("   fields that the masses of SU(8) matter cost in all", load); score(s, tab, fam, e, load)


def signs(s, top, most=2**20):
    """{even singlets of SU(8): signs of all fields} for the sign rules that leave our forces, SO(8) and SU(8) alone, with net three odd Q, u, d, L, e, no net even ones, and a first-order top (odd, odd, even); number of rules; top: list of (Q, u, H)"""
    from build_fewloose import solve
    g = s.x["g"]; keep = np.vstack([s.eight, s.root, g[(abs(g @ s.x["sm"].T) > 1e-6).any(1)]]); Z = L.integers(np.vstack([s.X, keep])); R, Z = Z[len(s.X):], Z[:len(s.X)]; E = s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)]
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
    s, t0 = string(o), time.time(); t = tops(s); print("string", M0, s.o, "first-order tops (Q, u, H)", t, "sectors", [[(int(s.sec[i][0]), int(s.sec[i][1])) for i in z] for z in t]); r, n = signs(s, t); seen = {e: [q[2] for q in t if r[e][q[0]] and r[e][q[1]] and not r[e][q[2]]] for e in r if len(e) and L.flat(s.X[list(e)], s.t) is not None}
    print("  sign rules", n, "| with three net odd Q, u, d, L, e", signs.three, "| even sets with a top too", len(r), "sizes", dict(C(len(e) for e in r)), "| with D = 0", len(seen))
    for e in sorted(seen, key=len, reverse=True):
        if time.time() - t0 > float(secs): print("  clock"); break
        s.set(np.array(e)); tab, fam, x, how = B.content(s, 3); q = heavy(s, 3); load = sum(n * (i + 1) for k, z in q.items() for i, n in enumerate(z[:5]) if isinstance(n, int)); m = score(s, tab, fam, x, load, show=False)
        print("  Higgs", seen[e], "even", len(e), "on", len(s.N), "rank", len(s.B), "of 7 | never", {f"{k[0]}({k[1]:g}/6)": v for k, v in fam.items()}, "| SO(8) exponent", x, "| miss", round(m[0], 2), "x", m[1], "|", {f"{k[0]}({k[1]:g}/6)": v for k, v in tab.items()} if m[0] < 4 else "", flush=True)


def bound(s, tab, fam, e, load, xs=(.03, .1, .3)):
    """least miss if coloured and weak pairs could weigh anything between the brake and x^n: which masses the forces ask for"""
    import math

    import build_pureworld as PW
    from build_onesize import INV, slope
    from scipy.optimize import linprog
    PW.SIZE_OF_FORCE[0] = 6.; w = 1 / np.array([5 / 3, 1, 1]); odd = {("1", 3.): fam.get(("1", 3.), 0)}; Z = [(k, n, v) for k, z in tab.items() if k[0] != "1" for n, v in z.items() if v]; J = np.array([slope(k) * w * v for k, _, v in Z]).T / PW.PI2; res = {}
    for x in xs:
        l, best = -math.log(x), (99,)
        for y in np.arange(9, 27, .5):
            for f in (.2, 1., 5.):
                m = PW.brake(y, f) * x**(e / 6)
                if m < 1e3: continue
                T = math.log(PW.string(y) / m); T8 = min(T, (2 * math.pi * y + load * l) / 19); v = (INV(m) + PW.BS * T / PW.PI2 - sum(slope(k) * u * min(T, n * l) for k, z in tab.items() if k[0] == "1" for n, u in z.items()) / PW.PI2 - sum(slope(k) * u * T8 for k, u in odd.items()) / PW.PI2) * w - y
                h = linprog(np.r_[np.zeros(len(Z)), 1], A_ub=np.vstack([np.c_[-J, -np.ones(3)], np.c_[J, -np.ones(3)]]), b_ub=np.r_[-v, v], bounds=[(min(T, n * l), T) for _, n, _ in Z] + [(0, None)], method="highs")
                if h.fun is not None and h.fun < best[0] - 1e-6: best = (h.fun, float(y), m, PW.string(y) * math.exp(-T8), {f"{k[0]}({k[1]:g}/6) n={n} x{q:g}": f"{PW.string(y) * math.exp(-t):.0e}" for (k, n, q), t in zip(Z, h.x, strict=False)})
        res[x] = best; print("   free masses, x", x, "miss", round(float(best[0]), 2), "1/alpha", best[1], "m", f"{best[2]:.0e}", "SU(8) at", f"{best[3]:.0e}", "masses in GeV", best[4], flush=True)


def relax(o, secs="45", par="1"):
    """fields switched off one by one, starting from the first parity (par = 1) or from all singlets of SU(8); D = 0 stays"""
    import build_count74 as B
    s, t0, kept, best, step = string(o), time.time(), set(), (99,), 0; r = signs(s, tops(s))[0]; s.set(np.array(next(iter(r))) if int(par) else s.A[(abs(s.X[s.A] @ s.eight.T) < 1e-6).all(1)])
    def now():
        tab, fam, x, _ = B.content(s, 4); q = heavy(s, 4); load = sum(n * (i + 1) for z in q.values() for i, n in enumerate(z[:5]) if isinstance(n, int)); return tab, fam, x, load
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


if __name__ == "__main__": {"lines": lines, "rules": rules, "vacuum": vacuum, "parity": parity, "relax": relax}[sys.argv[1]](*sys.argv[2:])
