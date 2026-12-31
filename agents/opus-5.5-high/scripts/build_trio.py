# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-trio: third operations of order three on M65 that treat the three members of each trio of 15 alike (report build-trio.md)

A shift V3 may act on the first E8 too (w), on the hidden E8 (x) and on the block of copy 2 (y), with (move = 1) or without (move = 0) the translation of the planes.
count W [PART OF] : net families and joins of every string of the way W, all phases; strings W : the different ones (stored in data)
flatness : trios and D = 0 of the six contents; early C : pairs with a mass up to three values; later C N, guard C N, families C N : what stays light, and the forces U(1)
proton C N, safe C N : least orders of what would make the proton decay; talk C N : the blocks of the hidden matter
many C N SEED : exact vacua (D = 0 in every direction, F = 0 up to five fields) and the meeting of the forces (stored); brake KEY, close KEY P : hidden triplets, gravitino; vac, measure : first look
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_trio.py <command>
"""
import collections
import functools
import itertools
import json
import sys
import time

import build_half6 as H
import build_onetop as T
import build_quiet as Q
import build_sisters as B
import build_sixthree as Z
import build_su4 as U
import numpy as np
from build_planefam import CT, orth

C = collections.Counter
A3 = np.array([[0, 0, 0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 0, 0, 1, -1]])         # the SU(3) of the first E8 that tells the three members of the second trio apart
ZERO = np.zeros(8, int)


def mother(i=53):
    V1, V2 = H.sister(i); hid = H.keep(V1[1], V2[1], H.ROOTS); com = [r for r in H.ROOTS if not (hid @ r).any()]; b = max(H.simple(np.array(com)), key=len); return V1, V2, hid, b


@functools.cache
def shifts(way):
    """way = (phase step of w on the SU(3) of the first E8, move, step of x on the partner of the hidden SU(6)); every V3 that closes and leaves our colour, weak force and the hidden SU(6) whole"""
    V1, V2, hid, b = mother(); a, move, z = way; B8 = H.basis8(); co = np.array(list(itertools.product(range(3), repeat=8))) @ B8
    W = co[((co @ H.SM[:3].T) // 2 % 3 == 0).all(1) & ((co @ A3.T) // 2 % 3 == a).all(1)]
    X = co[((co @ hid.T) // 4 % 3 == 0).all(1) & ((co @ b.T) // 4 % 3 == z).all(1)]
    r6 = [p for p in H.R6 if tuple(p) > (0,) * 8]; pos = {tuple(p) for p in r6}; B6 = np.array([p for p in r6 if not any(tuple(p - q) in pos for q in r6)])
    Y = np.array([y for y in (np.array(c) @ B6 for c in itertools.product(range(3), repeat=6)) if not ((H.SM[:3] @ y) // 2 % 3).any()]); out = []
    for w in W:
        for x in X:
            ok = ((w @ w + x @ x + (Y * Y).sum(1)) % 12 == 0) & np.all([(w @ v[0] + x @ v[1] + Y @ v[2]) % 36 == 0 for v in (V1, V2)], 0)
            out += [(w, x, y) for y in Y[ok] if move or w.any() or x.any() or y.any()]
    return [V1, V2], out, (len(W), len(X), len(Y))


def third(V, move):
    """states of build_half6.third, for a shift with or without translation"""
    if move: return H.third(V)
    out = []; hv = [[H.d3(a, b) for b in V] for a in V]; assert all(x % 2 == 0 for r in hv for x in r)
    def q(P, n): h = [sum(n[g] * hv[i][g] for g in range(3)) // 2 for i in range(3)]; r = P[:, -5:-2]; assert not (r % 1296).any(); return (r // 1296 - h) % 3
    for k in range(3):
        for n in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 1)):
            P = H.raw([n[0] * V[0][b] + n[1] * V[1][b] + k * V[2][b] for b in range(3)], V)
            if not len(P): continue
            r = q(P, (*n, k)); turn = [(n[0] + n[1] * j) % 3 for j in range(3)]
            if n == (0, 0): ok = P[:, -2] == 0; out.append(("U", (0, 0, k), P[ok], r[ok], (0, 0, 0))); continue
            for cl in range(3):
                at = P[:, -2] == cl
                for c in H.CL[cl] if at.any() else []:
                    if any(m == 0 and x for m, x in zip(turn, c, strict=True)): continue
                    R = r[at].copy(); R[:, 0] += sum(m * x * x for m, x in zip(turn, c, strict=True)); R[:, 1] += c[1] ** 2 * turn[1] + 2 * c[2] ** 2 * turn[2]; out.append(("t" if n == (1, 0) else "w" + "t" * n[0], (*n, k), P[at], R % 3, c))
    return out


def content(rows, e):
    """projection with the three phases: {class: Counter{(copy 1, copy 2): number}}"""
    res = collections.defaultdict(C)
    for nm, (a, b, k), P, R, _ in rows:
        q1, q2, q3 = R[:, 0] - e[0] * b + e[1] * k, R[:, 1] + e[0] * a + e[2] * k, R[:, 2] - e[1] * a - e[2] * b
        if nm == "U": ok = (q3 % 3 == 0) & (q1 % 3 == 1); m = P[:, -1]
        elif nm == "t": ok = (q3 % 3 == 0) & (q2 % 3 == 0) & (q1 % 3 == 0); m = P[:, -1]
        else: ok = q3 % 3 == 0; m = P[:, -1] * np.array([0, 1, -1])[q1 % 3]
        for x, y in zip(P[ok], m[ok], strict=True):
            if y: res[nm][tuple(x[:4].tolist()), tuple(x[4:-5].tolist())] += int(y)
    return res


WAYS = {"no translation, first trio whole": (0, 0, 0), "translation undone on the second trio, sign 1": (1, 1, 0), "translation undone on the second trio, sign 2": (2, 1, 0)}


def count_(n="0", part="0", of="1"):
    name, way = list(WAYS.items())[int(n)]; V, L, size = shifts(way); V = [[-4 * x for x in v] for v in V]; t0 = time.time(); net, bad, ex = C(), 0, {}; print(name, "; w, x, y", size, "; shifts that close", len(L))
    H.CHX[:] = list(H.CH); H.table3.cache_clear()
    for j, (w, x, y) in enumerate(L):
        if j % int(of) != int(part): continue
        rows = third([*V, [H.small(-12 * w, H.ROOTS), H.small(-12 * x, H.ROOTS), H.small(-12 * y, H.R6)]], way[1])
        for e in itertools.product(range(3), repeat=3):
            p = content(rows, e); an = H.anomaly(p); bad += an[:2] != (0, 0); n_ = H.nets(p); key = (H.total(p), H.join(p), tuple((k, n_[k]["sum"][0]) for k in ("U", "t", "w", "wt", "wtt") if k in n_)); net[key] += 1; ex.setdefault(key, (j, e))
        if time.time() - t0 > 100: print("stopped at", j); break
    print("seconds", round(time.time() - t0), "; strings", sum(net.values()), "; anomalous", bad)
    for k, m in sorted(net.items(), key=lambda z: (z[0][0] != (3,) * 5, -z[1]))[:25]: print("  ", m, k, "one:", ex[k])


# ---- the 22 charges of one string
class Str(U.String):
    def __init__(s, V1, V2, L3, e, move=0):
        """as build_quiet.Str, for a pure shift: the new classes of the plane and the new forces of the classes 1 and 2 of the shift are kept"""
        w, x, y = L3; V = [[-4 * z for z in V1], [-4 * z for z in V2], [H.small(-12 * w, H.ROOTS), H.small(-12 * x, H.ROOTS), H.small(-12 * y, H.R6)]]; ct = [np.array(CT[b]) for b in range(3)]
        for b, r in enumerate((slice(0, 8), slice(8, 16), slice(16, 22))): H.CHX[b] = ct[b][r]
        H.table3.cache_clear(); W, s.nm, tag, s.PD, s.PN = [], [], [], [], []
        for nm, (a, b, k), P, R, c in third(V, move):
            q1, q2, q3 = R[:, 0] - e[0] * b + e[1] * k, R[:, 1] + e[0] * a + e[2] * k, R[:, 2] - e[1] * a - e[2] * b
            ok = (q3 % 3 == 0) & ((q1 % 3 == 1) if nm == "U" else (q2 % 3 == 0) & (q1 % 3 == 0) if nm == "t" else q1 % 3 > 0)
            sg = np.where((nm in "Ut") | (q1[ok] % 3 == 1), 1, -1)
            for i, g in enumerate(sg.tolist()):
                D, N = np.zeros((3, 3), int), np.zeros(3, int)
                if nm == "U": j = int(q2[ok][i] % 3); N[j] = 1; g_ = j                    # plane = phase under the second shift
                else:
                    g_ = (nm, k, c)
                    for f in range(3):
                        tw, cl = g * (a + b * f) % 3, -g * c[f]
                        if tw == 1: D[f, -cl % 3] = 1
                        elif tw == 2: D[f, cl % 3] = -1; N[f] = 1
                s.nm.append(nm); tag.append(g_); s.PD.append(D); s.PN.append(N)
            W.append(-sg[:, None] * P[ok][:, :-5] // 2)
        O = [np.zeros(8, int)] * 3; hv = [[H.d3(p, q) for q in V] for p in V]; Rt = []; s.big = 0
        for k in range(3):
            P = H.raw([k * V[2][b] for b in range(3)], V); P = P[P[:, -2] == 0]; r = P[:, -5:-2] // 1296 - np.array([k * hv[i][2] // 2 for i in range(3)]); r = r + np.array([e[1] * k, e[2] * k, 0]); s.big += int(P[r[:, 2] % 3 == 0, -1].sum()); z = P[(r % 3 == 0).all(1)][:, :-5]; Rt.append(z[z.any(1)])
        _ = O; s.raw = np.vstack(W); s.PD, s.PN = np.array(s.PD), np.array(s.PN); s.copy = list(enumerate(tag)); s.m = np.ones(len(s.raw), int); s.X = orth(s.raw / 54); s.s, s.six, s.G2 = s, True, T.gen2(True); s.D = T.GEN1 + s.G2
        s.w, s.w1 = np.round(s.X @ s.D.T).astype(int), np.round(s.X @ T.GEN1.T).astype(int); s.links = [q for q in np.nonzero(~s.w.any(1))[0].tolist() if s.w1[q, :3].any()]; s.roots = orth(np.vstack(Rt) / 108)


def wrap(way, j, e):
    V, L, _ = shifts(WAYS[way] if isinstance(way, str) else list(WAYS.values())[way]); s = Str(*V, L[j], tuple(e)); v = Q.wrap(s); v.f = s
    _, v.ns, v.bits = Q.G.parities(s); v.lib = Q.G.coords(Q.G.lattice_basis(s.raw), v.m.raw); v.lab = lambda a: f"{a}:" + s.nm[a] + (str(s.copy[a][1]) if s.nm[a] == "U" else "".join(map(str, s.copy[a][1][2])) + "k" + str(s.copy[a][1][1])) + ("/2" if v.w1[a, :3].any() else ""); return v


def pairs_of(s, o):
    """(families' side, mirrors) of each kind"""
    c = C(map(tuple, s.w.tolist())); return {k: (c[tuple(o * x for x in z)], c[tuple(-o * x for x in z)]) for k, z in B.ALL.items()}


def strings(way="0"):
    """the different strings of the way: three families and both joins; what tells them apart"""
    w = list(WAYS.values())[int(way)]; V, L, _ = shifts(w); H.CHX[:] = list(H.CH); H.table3.cache_clear(); V4 = [[-4 * x for x in v] for v in V]; ok = []; t0 = time.time()
    for j, (a, x, y) in enumerate(L):
        rows = third([*V4, [H.small(-12 * a, H.ROOTS), H.small(-12 * x, H.ROOTS), H.small(-12 * y, H.R6)]], w[1])
        ok += [(j, e) for e in itertools.product(range(3), repeat=3) if H.total(p := content(rows, e)) == (3,) * 5 and H.join(p) == (True, True)]
    print("three families and both joins:", len(ok), "seconds", round(time.time() - t0), flush=True); seen = collections.defaultdict(list); d = {}
    for j, e in ok:
        v = wrap(int(way), j, e); s = v.s; g = Z.Group(v, s.roots); ours = (abs(s.roots @ s.D.T) > 1e-6).any(1); hid = s.roots[~ours]; h = np.round(np.sort((v.X @ hid.T).astype(float) ** 2, 1).sum(1), 2); key = (tuple(sorted(C(zip(map(tuple, (v.o * s.w).tolist()), h.tolist(), strict=True)).items())), round(v.t0, 2)); _ = g
        if key not in d: d[key] = (j, e, s.big, dict(nets=C(), forces=[n for n, c, x in Q.forces_of(s) if x == "whole"], pairs=pairs_of(s, v.o), classes=dict(C(z for z, q in zip(s.nm, (v.o * s.w == np.array(B.KIND["Q"])).all(1), strict=True) if q))))
        seen[key].append((j, e, s.big))
        if time.time() - t0 > 600: print("stopped"); break
    for k, (j, e, _, z) in d.items(): print("  ", len(seen[k]), "times, first", j, e, "| roots of the lattice", dict(C(x[2] for x in seen[k])), "| anomalous", k[1], "| hidden", z["forces"], "| (family side, mirrors)", z["pairs"], "| Q in", z["classes"], flush=True)
    s = B.strings([23])[23]; m = B.M65 = B.make(23, 6); print("   M65 itself", pairs_of(m.s, m.o)); _ = s
    (B.HERE / f"build_trio_strings_{way}.json").write_text(json.dumps([(j, e, len(seen[k]), k[1]) for k, (j, e, _, z) in d.items()]))


@functools.cache
def load(name):
    """content number (order of the list of strings), or "M65" as the zero shift written in the same way: hidden SU(6) broken to SU(3)"""
    j, e = json.loads((B.HERE / "build_trio_strings_0.json").read_text())[int(name)][:2]; v = wrap(0, j, e); s = v.s; K = next(c for n, c, x in Q.forces_of(s) if (n, x) == ("SU(3)", "in SU(6)"))
    v.K = list(K); v.ch = (abs(v.X @ s.roots[v.K].T) > 1e-6).any(1); v.kr = 2; v.i = name; v.h_ = Z.Group(v); v.g = Z.Group(v, s.roots); return v


def flatness():
    """D = 0 with both joins whole, first keeping the hidden SU(3), then letting the hidden force break"""
    for name in "012345":
        v = load(name); r = []
        for ch in (v.ch, np.zeros(v.n, bool)): N = np.nonzero(v.neu & ~ch)[0].tolist(); E = Q.flat(v, N); r.append((len(N), len(E), len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(E)})))
        g = v.h_; one = lambda m, g=g: min(g.mem[m].values()); f = [m for m in g.mem if g.name.get(m) and g.name[m][2] > 1.2]; k = sum(any(v.m.right(z) and not np.any(v.m.raw[list(z)].sum(0)) for y in g.tensors(q) for z in y) for q in itertools.combinations_with_replacement(f, 3))
        print("content", name, "; 15s", [v.lab(one(m)) for m in f], "; 15 15 15 allowed", k, "; (neutral fields, on with D = 0, kinds of join): hidden SU(3) kept", r[0], "; hidden force free to break", r[1], flush=True)


@functools.cache
def sets(name):
    """parity and top (one per different set of fields) that leave both joins on with D = 0"""
    v = load(name); s = v.s; h_ = np.array([0], dtype=np.int64); out, seen, E0 = [], set(), {}
    for q in v.ns: h_ = np.concatenate([h_, h_ ^ q])
    sg = [((s.w == v.o * np.array(z)).all(1).astype(int) - (s.w == -v.o * np.array(z)).all(1)) for z in B.KIND.values()]; f = B.HERE / f"build_trio_sets_{name}.json"
    if f.exists(): return [(tuple(E), h, tuple(t)) for E, h, t in json.loads(f.read_text())]
    t0 = time.time()
    for h in h_.tolist():
        p = Q.G.par(v.bits & h)
        if any((g * p).sum() != 3 or (g * (1 - p)).sum() for g in sg): continue
        B.setp(v, h); k = tuple(v.even)
        if k in E0 or len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(k)}) < 2: continue
        E0[k] = h
        for t in B.tops(v):
            if time.time() - t0 > 90: break
            off = set().union(*B.eats(v, t)); L = tuple(x for x in k if x not in off)
            if L in seen: continue
            seen.add(L); E = Q.flat(v, L)
            if len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(E)}) == 2 and tuple(E) not in {x[0] for x in out}: out.append((tuple(E), h, tuple(map(int, t))))
    f.write_text(json.dumps([(list(map(int, E)), int(h), t) for E, h, t in out])); print("sets", len(out), "of", len(seen), "seconds", round(time.time() - t0)); return out


SHF = {q: np.array(x) / np.array([5 / 3, 1, 1]) for q, x in B.SHIFT.items()}


def vac(name, first="0", secs="2", seed="0", least="0.01", cap="0.8", most="3"):
    """exact vacua (D = 0 in every direction, F = 0 up to five fields): hidden triplets, P, and the two numbers of the page by hand, lx for the pairs and lb for the heavy bosons, with the forces they give"""
    v = load(name); L = sets(name); print("content", name, "sets", len(L), "fields", sorted(C(len(E) for E, _, _ in L).items()))
    for n in map(int, first.split(",")):
        E, h, t = L[n]; E = list(E); B.setp(v, h); v.t = t; t0 = time.time(); s, out, i = Z.solve(v, E, int(seed), float(secs), float(cap), float(least), int(most)); R = []
        for p in out: R.append((Z.look(v, s, p), p))
        R.sort(key=lambda z: (z[0]["light"], z[0]["extra"], z[0]["largest"])); print(" set", n, "top", [v.lab(x) for x in t], "fields", len(E), "starts", i, "vacua", len(out), "seconds", round(time.time() - t0), "; (hidden without mass, eaten, extra U(1)s)", C((q["light"], tuple(q["eaten"]), q["extra"]) for q, _ in R).most_common(4), flush=True)
        for q, p in R[:1]: print("   ", q, flush=True); measure(v, E, p)


def measure(v, E, p):
    Z.put(v, E, p); S = Z.Vis(v, 4); u = v.S * Z.G.scale(24)[1] / Q.MP; M = Z.G.scale(24)[1]; X, Y = np.zeros(3), np.zeros(3); pr = {}
    for (k, _), (sv, mv) in S.spec(u, 24.0).items(): X += SHF[k] * np.log(M / np.clip(sv, 1e3, M)).sum() / 2 / np.pi; Y += 2 * SHF[k] * np.log(M / np.clip(mv, 1e3, M)).sum() / 2 / np.pi; pr.setdefault(k, []).extend((np.array(sv) / M).tolist()); pr.setdefault("boson " + k, []).extend((np.array(mv) / M).tolist())
    print("     pairs add to 1/alpha (hypercharge, weak, colour)", X.round(1), "; bosons take", Y.round(1), "; net", (X - Y).round(1)); print("     masses", {k: [float(f"{x:.0e}") for x in sorted(z)[::-1]] for k, z in pr.items() if z}, flush=True)


def early(name, secs="95"):
    """every set of parity and top with all its fields on: pairs that charges and planes let have a mass with 1, 2 or 3 values, and those that do not; the eaten ones are inside"""
    v = load(name); L = sets(name); t0 = time.time(); rng = np.random.default_rng(1); seen = {}
    for n, (E, h, t) in enumerate(L):
        if time.time() - t0 > float(secs): print("stopped at set", n, "of", len(L)); break
        E = list(E); B.setp(v, h); v.t = t; r = {}; ex = 22 - 4 - v.kr - int(np.linalg.matrix_rank(v.X[E], tol=1e-7))
        A, Y = max(B.hsect(v).values(), key=lambda z: len(z[0])); S_ = [("hidden", 0, list(A), list(Y))] + [(k, p, Z.G.sel(v, z, p), [b for b in Z.G.sel(v, B.neg(z), p) if b != t[2]]) for k, z in B.ALL.items() for p in (1, 0)]
        for k, p, A, Y in S_:
            if not A or not Y: continue
            T_ = Z.G.terms(v, E, [(a, b) for a in A for b in Y], 3); M = np.full((len(A), len(Y)), 99); W = rng.uniform(0.5, 1.5, M.shape)
            for j, (m, _) in T_.items(): M[j // len(Y), j % len(Y)] = m
            y = [int(np.linalg.matrix_rank(np.where(M <= m, W, 0))) for m in (1, 2, 3)]; r[k + ("-" if p else "")] = (*y, min(len(A), len(Y)))
        key = (ex, len(E), tuple(r.items())); seen.setdefault(key, []).append(n)
    print("content", name, "sets", len(L), "kinds", len(seen), "; each: pairs with a mass up to 1, 2, 3 values, all (- = odd)")
    for (ex, k, r), z in sorted(seen.items(), key=lambda x: (sum(q[1][3] - q[1][2] for q in x[0][2]), x[0][0]))[:6]: print("   set", z[0], "(", len(z), ") extra U(1)s", ex, "fields", k, "late", sum(q[1][3] - q[1][2] for q in r), dict(r), flush=True)


def later(name, n="0"):
    """the pairs without mass up to three values: which they are and the least order that charges and planes allow (none = never, at any order)"""
    v = load(name); E, h, t = sets(name)[int(n)]; E = list(E); B.setp(v, h); v.t = t; rng = np.random.default_rng(1); print("content", name, "set", n, "top", [v.lab(x) for x in t], "joins on", [v.lab(j[0]) for j in v.joins if set(j) <= set(E)])
    for k, z in B.ALL.items():
        for p in (1, 0):
            A, Y = Z.G.sel(v, z, p), [b for b in Z.G.sel(v, B.neg(z), p) if b != t[2]]
            if not A or not Y: continue
            T_ = Z.G.terms(v, E, [(a, b) for a in A for b in Y], 3); M = np.zeros((len(A), len(Y)))
            for j in T_: M[j // len(Y), j % len(Y)] = rng.uniform(0.5, 1.5)
            r = np.linalg.matrix_rank(M); q = min(len(A), len(Y))
            if r == q: continue
            a0 = [x for i, x in enumerate(A) if not M[i].any()]; b0 = [y for i, y in enumerate(Y) if not M[:, i].any()]; print("  ", k, "odd" if p else "even", "late", q - r, "; rows with nothing", [v.lab(x) for x in a0], "columns with nothing", [v.lab(y) for y in b0], "; least orders", {(v.lab(x), v.lab(y)): Z.G.least(v, E, (x, y), tl=2)[0] for x in a0[:4] for y in b0[:4]}, flush=True)


def guard(name, n="0"):
    """the forces U(1) left with every field of the set on: charges of our fields, of the pairs that stay light, and the neutral fields off that would give them a mass"""
    v = load(name); E, h, t = sets(name)[int(n)]; E = list(E); B.setp(v, h); v.t = t; q = np.linalg.svd(v.X[E])[2][np.linalg.matrix_rank(v.X[E], tol=1e-7):]; ours = np.vstack([v.s.D, v.s.roots[v.K][:6]]); u = np.linalg.svd(ours)[2][: np.linalg.matrix_rank(ours, tol=1e-7)]; q = q - q @ u.T @ u; w, r = np.linalg.svd(q)[1:]; q = r[: int((w > 1e-7).sum())]
    print("content", name, "set", n, "forces U(1) left", len(q)); m = v.X @ v.tr; off = [x for x in v.even if x not in E]; rk = lambda I: np.linalg.matrix_rank(np.round(v.X[I] @ q.T, 5), tol=1e-4) if len(I) else 0; _ = m
    print("   neutral even fields off", len(off), "of which charged under them", int((abs(v.X[off] @ q.T) > 1e-5).any(1).sum()), "rank", rk(off)); od = np.nonzero(v.neu & ~v.ch & (v.p == 1))[0].tolist(); print("   neutral odd fields", len(od), "charged", int((abs(v.X[od] @ q.T) > 1e-5).any(1).sum()) if od else 0)
    for k, z in B.KIND.items():
        for p in (1, 0):
            for sg, zz in (("", z), ("mirror ", B.neg(z))):
                I = Z.G.sel(v, zz, p); c = C(tuple((np.round(np.sort(v.X[i] @ q.T @ q @ v.X[I].T), 2) + 0.0).tolist()[:1]) for i in I); print("     ", sg + k, "odd" if p else "even", len(I), "squares of those charges", dict(C(round(float(((v.X[i] @ q.T) ** 2).sum()), 2) for i in I))) if I else None; _ = c
    D, Y = Z.G.sel(v, (0, 1, 0, 2), 0), Z.G.sel(v, (-0, -1, 0, -2), 0); O = v.even; bad = [(x, y) for x in D for y in Y if isinstance(Z.G.least(v, E, (x, y), tl=1)[0], str)][:4]; LL = [(x, y) for x in Z.G.sel(v, (0, 0, 1, -3), 0) for y in Z.G.sel(v, (0, 0, -1, 3), 0)][:4]
    for nm, L in (("d", bad), ("L", LL)):
        for x, y in L:
            r = Z.G.least(v, O, (x, y), tl=2); print("    ", nm, v.lab(x), v.lab(y), "with every neutral even field", r[0], [v.lab(z) + ("" if z in E else " (off)") for z in r[1] or []], flush=True)


def proton(name="3", n="48", cap="25"):
    """least order (fields besides the three) of the couplings of the light pairs D, Dc with two particles, of the terms with three odd ones, and of the bare QQQL and uude, with every field of the set on"""
    v = load(name); E, h, t = sets(name)[int(n)]; E = list(E); B.setp(v, h); v.t = t; K = B.KIND; sel = Z.G.sel; T_ = Z.G.terms(v, E, [(a, b) for a in sel(v, K["d"], 0) for b in sel(v, B.neg(K["d"]), 0)], 3); Y = sel(v, B.neg(K["d"]), 0); hit = {i // len(Y) for i in T_}; Dc = [x for i, x in enumerate(sel(v, K["d"], 0)) if i not in hit]; odd = {k: sel(v, z, 1) for k, z in K.items()}
    odd["Q"], odd["L"] = [[x for x in odd[k] if not any(isinstance(Z.G.least(v, E, (x, y), tl=1)[0], int) for y in sel(v, B.neg(K[k]), 1)[:0])] for k in ("Q", "L")]
    print("light Dc", [v.lab(x) for x in Dc], "; D among", len(Y), "; odd", {k: len(x) for k, x in odd.items()}, flush=True); t0 = time.time()
    def scan(nm, *S):
        c = C()
        for x in itertools.product(*S):
            if time.time() - t0 > float(cap) * 4: break
            if sum(v.p[i] for i in x) % 2: continue
            c[Z.G.least(v, E, x, tl=1)[0]] += 1
        print("  ", nm, "least orders", dict(sorted(c.items(), key=lambda z: str(z[0]))), flush=True)
    one = lambda k: list({tuple(np.round(v.X[x], 3).tolist()) + (str(v.m.copy[x][1]),): x for x in odd[k]}.values())
    u, d, e, q, l = (one(k) for k in ("u", "d", "e", "Q", "L")); scan("Dc u d", Dc, u, d); scan("Dc Q L", Dc[:1], q, l[:9]); scan("D u e", Y, u[:1], e); scan("D Q Q", Y, q[:3], q[:3])


def meeting(v, ms=1e7, seed=4, mf=3e3, s=None):
    """1/alpha at the string and what is missing for the three forces, with the pairs that nothing at the string gives a mass at the superpartner scale ms; masses; P"""
    s = s or Z.Vis(v, seed); x = 24.0
    for _ in range(40):
        g, M = Z.G.scale(x); q = s.spec(v.S * M / Q.MP, x); t = sum(SHF[k] * (np.log(M / np.clip(sv, ms, M)).sum() - 2 * np.log(M / np.clip(mv, ms, M)).sum()) / 2 / np.pi for (k, _), (sv, mv) in q.items()); y = Z.G.bare(x, ms, mf) / np.array([5 / 3, 1, 1]) - t - x; new = min(80, max(3.0, x + 0.5 * (y.max() + y.min()) / 2))
        if abs(new - x) < 1e-3: break
        x = new
    pr = {}
    for (k, _), (sv, mv) in q.items(): pr.setdefault(k, []).extend((np.array(sv) / M).tolist()); pr.setdefault("boson " + k, []).extend((np.array(mv) / M).tolist())
    return round(float(x), 1), np.round(y, 1).tolist(), {k: [float(f"{z:.0e}") for z in sorted(w)[::-1]] for k, w in pr.items() if w}


def many(name="3", n="48", seed="0", secs="80", least="0.05", cap="0.8"):
    """many starting points for one set: how many leave every hidden triplet heavy up to three values, and the best meeting of the forces"""
    v = load(name); E, h, t = sets(name)[int(n)]; E = list(E); B.setp(v, h); v.t = t; s = Z.Sys(v, E, 1.4, int(seed)); rng = np.random.default_rng(int(seed)); J = [j for j in v.joins if set(j) <= set(E)]; W, K = ([j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)); t0 = time.time(); c, R, i = C(), [], 0
    while time.time() - t0 < float(secs):
        w, q = W[i % len(W)], K[(i // len(W)) % len(K)]; i += 1; s.low = [(E.index(w[0]), float(least) ** 2), (E.index(q[0]), float(least) ** 2)]; z, e = Z.newton(s, rng.uniform(-float(cap), float(cap), 2 * s.k), float(cap), 80)
        if e > 1e-11: c["no solution"] += 1; continue
        p = z[: s.k] + 1j * z[s.k :]; k = Z.look(v, s, p); c[k["light"], k["extra"]] += 1
        if k["light"] <= 3 and k["eaten"] == [3, 3] and k["extra"] == 2: R.append((k, p))
    print("content", name, "set", n, "couplings", seed, "F", s.nF, "terms", len(s.T), "starts", i, "; (hidden triplets without mass up to three values, extra U(1)s): vacua", dict(sorted(c.items(), key=str)), flush=True); L = []
    for k, p in R:
        if time.time() - t0 > 2.6 * float(secs): break
        Z.put(v, E, p); L.append((meeting(v), k, p))
    for m, k, _ in sorted(L, key=lambda z: max(map(abs, z[0][1])))[:2]: print("   ", k, "\n      1/alpha", m[0], "missing", m[1], m[2], flush=True)
    print("   all of them: 1/alpha, missing in the weak force less missing in colour, hypercharge less the mean of both, lightest hidden triplet with a mass", sorted((m[0], round(m[1][1] - m[1][2], 1), round(m[1][0] - (m[1][1] + m[1][2]) / 2, 1), float(f"{min(x for x in k['masses'] if x > 1e-9):.0e}")) for m, k, _ in L), flush=True)
    f = B.HERE / "build_trio_points.json"; D = json.loads(f.read_text()) if f.exists() else {}
    if L and f"{name} {n} {seed}" not in D: m, k, p = min(L, key=lambda z: max(map(abs, z[0][1]))); D[f"{name} {n} {seed}"] = dict(parity=int(h), top=list(map(int, t)), fields=list(map(int, E)), re=p.real.tolist(), im=p.imag.tolist(), look={a: str(b) for a, b in k.items()}, forces=m[:2], masses=m[2]); f.write_text(json.dumps(D))


def talk(name="3", n="48", secs="80"):
    """do the two trios talk?  blocks of the hidden matter joined by terms of three fields, and the least order of a mass that joins a triplet of one block to one of the other"""
    v = load(name); E, h, t = sets(name)[int(n)]; E = list(E); B.setp(v, h); v.t = t; A, Y = max(B.hsect(v).values(), key=lambda z: len(z[0])); T_ = Z.G.terms(v, E, [(a, b) for a in A for b in Y], 3); g = v.h_; hid = sorted({int(g.of[x]) for x in [*A, *Y]}); par = {m: m for m in hid}
    def root(m):
        while par[m] != m: m = par[m]
        return m
    for j, (_, mon) in T_.items():
        for x in (Y[j % len(Y)], *[z for z in mon if int(g.of[z]) in par]): par[root(int(g.of[x]))] = root(int(g.of[A[j // len(Y)]]))
    bl = collections.defaultdict(list)
    for m in hid: bl[root(m)].append(m)
    print("content", name, "set", n, "blocks joined by terms of up to five fields", [C((v.s.nm[min(g.mem[m].values())], len(g.mem[m])) for m in z) for z in bl.values()], "orders used", dict(C(k for k, _ in T_.values())), flush=True); c = C(); t0 = time.time()
    for a in A:
        for b in Y:
            if root(int(g.of[a])) != root(int(g.of[b])) and time.time() - t0 < float(secs): c[Z.G.least(v, E, (a, b), tl=2)[0]] += 1
    print("   least order between blocks", dict(sorted(c.items(), key=str)), flush=True)


def brake(key="3 48 0"):
    """a stored point: the three late hidden triplets from the largest product of four values between the blocks (upper estimate, coefficient one), P, and the gravitino at the 1/alpha where the forces are closest"""
    R = json.loads((B.HERE / "build_trio_points.json").read_text())[key]; v = load(key.split()[0]); B.setp(v, R["parity"]); v.t = R["top"]; E = R["fields"]; p = np.array(R["re"]) + 1j * np.array(R["im"]); s = Z.Sys(v, E, 1.4, int(key.split()[2])); Z.put(v, E, p); m, n, mv, _ = Z.triplets(v, s, v.on, v.val)
    A, Y = max(B.hsect(v).values(), key=lambda z: len(z[0])); pos = dict(zip(v.on, abs(v.val), strict=True)); f = lambda X: np.round(X @ np.linalg.svd(v.f.roots[v.K])[2][:2].T, 3) + 0.0; q = np.linalg.svd(v.f.roots[v.K])[2][:2].T; pr = np.round(v.X @ q, 3); kp = []; Z.G.terms(v, v.on, [(x, y) for x in A for y in Y], 1, kp); _ = f
    M = np.zeros((len(A), len(Y)), complex); val = dict(zip(v.on, v.val, strict=True))
    for j, _, mon in kp: M[j // len(Y), j % len(Y)] += s.c([*mon, A[j // len(Y)], Y[j % len(Y)]]) * np.prod([val[x] for x in mon])
    r = v.f.roots[(abs(np.round(v.f.roots @ q, 3) - pr[A[0]]) < 2e-3).all(1)]; N = []
    for L, MM, e in ((A, M.T, 1), (Y, M, -1)): W = np.array([[sum(val[o] * u[1] for o in v.on if (u := v.g.up(o, e * z)) and u[0] == x) for x in L] for z in r], complex); _, w, V = np.linalg.svd(np.vstack([MM, W.conj()])); N.append(V[int((w > 1e-7).sum()) :])
    big = sorted(v.on, key=lambda x: -pos[x])[:34]; four = {}; kq = []; Z.G.terms(v, big, [(x, y) for x in A for y in Y], 4, kq); c = np.zeros((len(A), len(Y)))
    for j, k, mon in kq:
        if k == 4: c[j // len(Y), j % len(Y)] = max(c[j // len(Y), j % len(Y)], np.prod([pos[x] for x in mon]))
    late = np.linalg.svd(N[0] @ (c * np.random.default_rng(1).choice([-1, 1], c.shape)) @ N[1].T, compute_uv=False); _ = four; heavy = np.sort(m)[::-1][: len(m) - len(late)]; P = float((np.prod(heavy) * np.prod(late) / np.prod(mv)) ** (1 / 3))
    print(key, "forces", R["forces"], "eaten", n, "bosons squared", np.round(mv, 2).tolist(), "hidden", [float(f"{z:.0e}") for z in heavy], "late", [f"{z:.0e}" for z in late], "P", f"{P:.0e}")
    for x in (R["forces"][0], 14, 16, 24): M3 = Z.G.scale(x)[1]; g = M3**3 / Q.MP**2 * np.exp(-np.pi * x / 3) * 2 * np.pi * x / 3 / np.sqrt(x / 4 / np.pi); print("    1/alpha", x, "gravitino", f"{g * P:.0e} GeV; hidden scale over the string", f"{P ** (1 / 3) * np.exp(-np.pi * x / 9):.0e}", flush=True)


def safe(name="3", n="48", cap="70"):
    """least order of what makes the proton decay without the pairs D, with every field on and also with the S and the odd neutral fields; and what those break"""
    v = load(name); E, h, t = sets(name)[int(n)]; E = list(E); B.setp(v, h); v.t = t; N = [x for x in v.even if x not in E]; od = np.nonzero(v.neu & ~v.ch & (v.p == 1))[0].tolist(); rk = lambda I: 22 - 4 - 2 - int(np.linalg.matrix_rank(v.X[I], tol=1e-7)); print("U(1)s left: with the set", rk(E), "; with S", rk(E + N), "; with S and the odd neutral fields", rk(E + N + od), "; S", [v.lab(x) for x in N], "odd neutral", [v.lab(x) for x in od])
    one = lambda k: list({tuple(np.round(v.X[x], 3).tolist()): x for x in Z.G.sel(v, B.KIND[k], 1)}.values()); f = {k: one(k) for k in "QudLe"}; print("   different charges", {k: len(z) for k, z in f.items()}); t0 = time.time()
    for nm, ks in (("Q Q Q L", "QQQL"), ("u u d e", "uude"), ("u d d", "udd"), ("Q L d", "QLd"), ("L L e", "LLe")):
        for w, O in (("set", E), ("set + S", E + N), ("set + S + odd", E + N + od)):
            c = C(); sums = {}
            for x in itertools.product(*[f[k] for k in ks]): sums.setdefault(tuple(np.round(v.X[list(x)].sum(0), 3).tolist()), x)
            for x in list(sums.values()):
                if time.time() - t0 > float(cap): c["not tried"] += 1; continue
                A = np.linalg.lstsq(v.X[O].T, -v.X[list(x)].sum(0), rcond=None)[0]; c["none" if abs(v.X[O].T @ A + v.X[list(x)].sum(0)).max() > 1e-6 else Z.G.least(v, O, x, tl=1)[0]] += 1
            print("   ", nm, w, dict(c), flush=True)


def close(key="3 48 0", P="1.1e-2"):
    """superpartners and gravitino at one and the same mass: gauginos at 3 TeV, or 20 times below the superpartners, or with them"""
    R = json.loads((B.HERE / "build_trio_points.json").read_text())[key]; v = load(key.split()[0]); B.setp(v, R["parity"]); v.t = R["top"]; Z.put(v, R["fields"], np.array(R["re"]) + 1j * np.array(R["im"])); print(key, "P", P)
    for seed in (4, 5):
        s = Z.Vis(v, seed)
        for nm, f in (("3 TeV", lambda m: 3e3), ("1/20", lambda m: m / 20), ("same", lambda m: m)):
            for ms in (1e7, 1e8, 1e9, 1e10, 1e11): x, y, _ = meeting(v, ms, seed, f(ms), s); M = Z.G.scale(x)[1]; g = float(P) * M**3 / Q.MP**2 * np.exp(-np.pi * x / 3) * 2 * np.pi * x / 3 / np.sqrt(x / 4 / np.pi); print("   mass coefficients", seed, "gauginos", nm, "superpartners", f"{ms:.0e}", "1/alpha", x, "missing", y, "gravitino", f"{g:.0e}", flush=True)


def families(name="3", n="48"):
    """where the three families live, their charges under the two forces U(1) left, and the test of the 27 of E6: traces and the three couplings 27 27 27"""
    v = load(name); E, h, t = sets(name)[int(n)]; E = list(E); B.setp(v, h); v.t = t; q = np.linalg.svd(v.X[E])[2][np.linalg.matrix_rank(v.X[E], tol=1e-7):]; ours = np.vstack([v.s.D, v.s.roots[v.K][:6]]); u = np.linalg.svd(ours)[2][: np.linalg.matrix_rank(ours, tol=1e-7)]; w, r = np.linalg.svd(q - q @ u.T @ u)[1:]; q = r[: int((w > 1e-7).sum())]
    od = np.nonzero(v.neu & ~v.ch & (v.p == 1))[0].tolist(); S = [x for x in v.even if x not in E and (abs(v.X[x] @ q.T) > 1e-5).any()]; e1 = v.X[S[0]] @ q.T; e1 = e1 / np.linalg.norm(e1); R = np.array([e1, [-e1[1], e1[0]]]); f = lambda x: tuple((np.round(R @ (v.X[x] @ q.T), 3) + 0.0).tolist())
    for nm, L in [(k, Z.G.sel(v, z, 1)) for k, z in B.KIND.items()] + [("D + Dc side Dc", Z.G.sel(v, B.KIND["d"], 0)), ("D side", Z.G.sel(v, B.neg(B.KIND["d"]), 0)), ("Hd", Z.G.sel(v, B.KIND["L"], 0)), ("Hu", Z.G.sel(v, B.neg(B.KIND["L"]), 0)), ("S", S), ("nu", od)]:
        d = collections.defaultdict(list)
        for x in L: d[f(x)].append(v.lab(x).split(":")[1])
        print("  ", nm, {k: (len(z), sorted(set(z))) for k, z in d.items()})


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); dict(count=count_, strings=strings, flatness=flatness, vac=vac, early=early, later=later, guard=guard, proton=proton, many=many, talk=talk, brake=brake, safe=safe, close=close, families=families)[sys.argv[1]](*sys.argv[2:])
