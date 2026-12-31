# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-quiet: a string whose hidden force carries no light matter (report build-quiet.md)

groups       : which hidden groups hold the dilaton near 1/alpha = 20, and the rebate they allow
hits I       : the strings with three families and both joins of the third operation on M65 (I = 53) or on its sister (70)
filter I     : the two filters on the hits: order of the hidden masses, values forced by the anomalous U(1) (stored in data)
two          : the same on the contents with two operations
pick I       : one string per class of survivors: parity, joins, top; rank I A: the same with the filters measured under each top
leastf       : M68, the floor of the values with F = 0 (necessary condition); vac: first try, term by term
exact N / both N / sort N / survey : M68, exact solutions of D = 0 (all directions) and F = 0, and what they leave
final, hidden, result, fterms, forces : the stored point
Run from the root: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_quiet.py <command>
"""
import collections
import contextlib
import functools
import io
import itertools
import json
import sys
import time

import build_17 as G
import build_half6 as H
import build_onetop as T
import build_sisters as B
import build_su4 as U
import numpy as np
from build_planefam import CT, R6, ROOTS, keep, orth
from scipy.optimize import Bounds, LinearConstraint, brentq, least_squares, linprog, milp

C, MP = collections.Counter, 2.435e18
H.shift_list, H.sister = functools.cache(H.shift_list), functools.cache(H.sister)


def groups():
    """m = M^3/M_P^2 P e^-as 2as/sqrt(2s), as = pi x/C (two visible copies, hidden level one)"""
    m = lambda x, c: G.scale(x)[1] ** 3 / MP**2 * np.exp(-np.pi * x / c) * 2 * np.pi * x / c / np.sqrt(x / 4 / np.pi)
    print("group C | gravitino at 1/alpha 20 with P = 1 | P for 1e12, 1e10, 1e8 GeV | fields allowed in P for values 0.37 | constant with P for 1e10 GeV, its order | 1/alpha with P = 1 for 1e12 and 1e8")
    for nm, c in (("SU(2)", 2), ("SU(3)", 3), ("SU(4)", 4), ("SU(5)", 5), ("SU(6), SO(8)", 6), ("SU(7)", 7), ("SO(10)", 8), ("E6", 12)):
        a, g = np.pi * 20 / c, m(20, c); P = [z / g for z in (1e12, 1e10, 1e8)]; w = (1 + 2 * a) * np.exp(-a) * min(P[1], 1); x = [round(brentq(lambda y, z=z, c=c: np.log(m(y, c) / z), 1, 200), 1) for z in (1e12, 1e8)]
        print(f"  {nm:13} {c:3} {g:9.0e} | {P[0]:8.0e} {P[1]:8.0e} {P[2]:8.0e} | {[round(float(np.log(z) / np.log(0.37)), 1) for z in P]} | {w:7.0e} {np.log(w) / np.log(0.37):5.1f} | {x}")


# ---- any string with two copies, with or without the third operation
class Str(U.String):
    def __init__(s, V1, V2, V3, hid3, e, six):
        """the states of build_su4.String for any visible part; hid3 = the roots left in each block"""
        new = V3 is not None; V = [[-4 * z for z in V1], [-4 * z for z in V2], V3 if new else [np.zeros(8, int)] * 3]; ct = [np.array(CT[b]) for b in range(3)]
        for b, r in enumerate((slice(0, 8), slice(8, 16), slice(16, 22))): H.CHX[b] = ct[b][r]
        H.table3.cache_clear(); e12, e13, e23 = e; W, s.nm, tag, s.PD, s.PN = [], [], [], [], []; v = np.array([orth([sum(ct[b] @ z[b] / 18 for b in range(3))])[0] for z in (V1, V2)]).T
        for nm, (a, b, k), P, R, c in H.third(V, new):
            q1, q2, q3 = R[:, 0] - e12 * b + e13 * k, R[:, 1] + e12 * a + e23 * k, R[:, 2] - e13 * a - e23 * b
            ok = np.ones(len(P), bool) if nm == "U" else ((q3 % 3 == 0) | (not new)) & ((q2 % 3 == 0) & ((q1 % 3 == 0) | (not new)) if nm == "t" else q1 % 3 > 0)
            sg = np.where((nm in "Ut") | (q1[ok] % 3 == 1), 1, -1); w = -sg[:, None] * P[ok][:, :-5] // 2
            if nm == "U": ph = np.round(3 * orth(w / 54) @ v).astype(int) % 3; pl = (ph[:, 0] * ph[:, 1] % 3).tolist()
            for i, g in enumerate(sg.tolist()):
                D, N = np.zeros((3, 3), int), np.zeros(3, int)
                if nm == "U": t = pl[i]; N[t] = 1
                else:
                    t = (nm, k, c)
                    for f in range(3):
                        tw, cl = g * (a + b * f) % 3, -g * c[f]
                        if tw == 1: D[f, -cl % 3] = 1
                        elif tw == 2: D[f, cl % 3] = -1; N[f] = 1
                s.nm.append(nm); tag.append(t); s.PD.append(D); s.PN.append(N)
            W.append(w)
        s.raw = np.vstack(W); s.PD, s.PN = np.array(s.PD), np.array(s.PN); s.copy = list(enumerate(tag)); s.m = np.ones(len(s.raw), int); s.X = orth(s.raw / 54); s.s, s.six, s.G2 = s, six, T.gen2(six); s.D = T.GEN1 + s.G2
        s.w, s.w1 = np.round(s.X @ s.D.T).astype(int), np.round(s.X @ T.GEN1.T).astype(int); s.links = [a for a in np.nonzero(~s.w.any(1))[0].tolist() if s.w1[a, :3].any()]; s.roots = np.vstack([orth(r @ ct[b].T / 2) for b, r in enumerate(hid3) if len(r)])


def third(i, j, e):
    V1, V2 = H.sister(i); x, y, _, h = H.shift_list(i)[2][j]
    return Str(V1, V2, [np.zeros(8, int), H.small(-12 * x, ROOTS), H.small(-12 * y, R6)], (keep(V1[0], V2[0], ROOTS), np.vstack([h, -h]) if len(h) else h, H.keep3(keep(V1[2], V2[2], R6), y)), e, True)


def wrap(s):
    G.load17 = lambda: (s, None); G.M64 = lambda q, *a: U.M_(s); v = G.V(); v.o = B.orient(s); t = np.linalg.norm(v.tr); v.t0 = float(t)
    v.PD = v.X - np.outer(v.X @ v.tr, v.tr) / t**2 if t > 1e-6 else v.X; v.an = v.X @ v.tr / t if t > 1e-6 else np.zeros(v.n); return v


def flat(v, E):
    """largest set of E that D = 0 lets on, joins whole"""
    E = list(E)
    while E:
        N = np.array(E); k = len(N); sup = np.zeros(k, bool)
        for _ in range(12):
            r = linprog(np.where(sup, 0, -1.0), A_eq=v.PD[N].T, b_eq=np.zeros(22), A_ub=v.an[N][None] if v.t0 > 1e-6 else None, b_ub=[-1e-3] if v.t0 > 1e-6 else None, bounds=[(0, 1)] * k)
            if r.x is None: return []
            new = (r.x > 1e-7) & ~sup
            if not new.any(): break
            sup |= new
        S = set(N[sup].tolist()); E = [a for a in S if all(set(j) <= S for j in v.joins if a in j)]
        if len(E) == len(S): return sorted(E)
    return []


def biggest(v, E, x=20):
    """least largest value, string units, that D = 0 with the anomalous U(1) forces"""
    if v.t0 < 1e-6: return 0.0
    k = len(E); r = linprog(np.r_[np.zeros(k), 1], A_eq=np.c_[np.vstack([v.PD[E].T, v.an[E][None]]), np.zeros(23)], b_eq=np.r_[np.zeros(22), -U.fi(x) * v.t0], A_ub=np.c_[np.eye(k), -np.ones(k)], b_ub=np.zeros(k), bounds=(0, None))
    return round(float(np.sqrt(r.fun) * MP / G.scale(x)[1]), 2) if r.status == 0 else 99.0


def forces_of(s):
    """hidden groups that can be kept: every simple piece and its SU(n) with n >= 3"""
    for c in B.comps(s):
        R = s.roots[c]; rk = int(np.linalg.matrix_rank(R, tol=1e-7)); nm = {(1, 2): "SU(2)", (2, 6): "SU(3)", (3, 12): "SU(4)", (4, 20): "SU(5)", (5, 30): "SU(6)", (4, 24): "SO(8)", (5, 40): "SO(10)", (6, 72): "E6", (7, 84): "SO(14)"}.get((rk, len(c)), f"rank {rk} roots {len(c)}")
        yield nm, c, "whole"
        for n in range(3, rk + 1):
            z = B.sub(s, c, n)
            if len(z) == n * (n - 1): yield f"SU({n})", z, "in " + nm


def quiet(v, K, kmax=2, E=None):
    """keep the group K: fields on, index of its matter, light index after masses with up to kmax values, forced value, extra U(1)s, C times the exponent of P in values"""
    s = v.s; R = s.roots[K]; ch = (abs(v.X @ R.T) > 1e-6).any(1); E = E or flat(v, np.nonzero(v.neu & ~ch)[0].tolist())
    if not E or len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(E)}) < 2: return None
    rk = int(np.linalg.matrix_rank(R, tol=1e-7)); q = np.linalg.svd(R)[2][:rk].T; f = lambda X: np.round(X @ q, 3) + 0.0; pr = f(v.X); br = s.roots[(abs(s.roots @ v.X[E].T) > 1e-6).any(1)]; bq = f(br); a0 = R[0] @ q / 2; rng = np.random.default_rng(0); idx, lt, reb = 0.0, 0.0, 0.0
    for u in {tuple(z) for z in pr[ch].tolist()}:
        A, Z = (np.nonzero((abs(pr - e * np.array(u)) < 2e-3).all(1))[0].tolist() for e in (1, -1)); T_ = float(np.array(u) @ a0) ** 2; idx += T_ * len(A)
        if T_ < 1e-9: continue
        eat = int((abs(bq - np.array(u)) < 2e-3).all(1).sum()) if len(bq) else 0; old, M = eat, np.full((len(A), len(Z)), 99); reb -= 2 * T_ * eat     # heavy gauge bosons: L_low^b = L^b / v^2 per unit of index
        if Z:
            for j, (n, _) in G.terms(v, E, [(a, b) for a in A for b in Z], kmax).items(): M[j // len(Z), j % len(Z)] = n
        W = rng.uniform(0.5, 1.5, M.shape); W = (W + W.T) / 2 if A == Z else W
        for n in range(1, kmax + 1): h = min(len(A), eat + (int(np.linalg.matrix_rank(np.where(M <= n, W, 0))) if M.size else 0)); reb += T_ * n * (h - old); old = h
        lt += T_ * (len(A) - old)
    A = np.vstack([v.X[E], s.D, R]); return len(E), round(idx), round(lt, 1), biggest(v, E), 22 - int(np.linalg.matrix_rank(A, tol=1e-7)), round(reb, 1)


def hits(i):
    """list of (shift, phases) with three families and both joins"""
    f = B.HERE / f"build_quiet_hits_{i}.json"
    if f.exists(): return json.loads(f.read_text())
    V1, V2 = H.sister(int(i)); V = [[-4 * x for x in V1], [-4 * x for x in V2]]; out = []; H.CHX[:] = list(H.CH); H.table3.cache_clear()
    for j, (x, y, m, h) in enumerate(H.shift_list(int(i))[2]):
        rows = H.third([*V, [np.zeros(8, int), H.small(-12 * x, ROOTS), H.small(-12 * y, R6)]]); nm = H.forces(np.vstack([h, -h])) if len(h) else "-"
        for e in itertools.product(range(3), repeat=3):
            p = H.content(rows, *e)
            if H.total(p) == (3,) * 5 and H.join(p) == (True, True): out.append((j, list(e), nm, m))
    f.write_text(json.dumps(out)); return out


def show(res):
    c = C()
    for nm, r, m in res: c[nm, r] += m
    print("(force kept, where; fields on, index, light index after two values, forced value in string units, extra U(1)s, values in P x C): strings")
    for k, n in sorted(c.items(), key=lambda z: (z[0][1] is None, (z[0][1] or [0] * 9)[2], -z[1])): print("  ", n, *k)


def filt(i, a="0", b="9999"):
    t0, res, rec = time.time(), [], []; L = hits(i)[int(a):int(b)]
    for j, e, nm, _m in L:
        v = wrap(third(int(i), j, tuple(e)))
        for g, K, w in forces_of(v.s):
            if g != "SU(2)": q = quiet(v, K); res.append(((nm, g, w), q, 1)); rec.append((j, e, nm, g, w, np.asarray(K).tolist(), q))
    if a == "0" and b == "9999": (B.HERE / f"build_quiet_filter_{i}.json").write_text(json.dumps(rec))
    print("strings", len(L), "seconds", round(time.time() - t0)); show(res)


def two():
    """the contents of build_sisters with two operations (all 25; one top: 0 to 5, 17, 19, 22 to 24)"""
    res = []
    for i, s in B.strings().items():
        q = Str(s.V1, s.s.V2, None, [keep(s.V1[b], s.s.V2[b], ROOTS if b < 2 else R6) for b in range(3)], (s.t, 0, 0), s.six); v = wrap(q); assert C(map(tuple, q.w.tolist())) == s.content(), i
        for g, K, w in forces_of(q): res.append(((i, "anomalous" if v.t0 > 1e-6 else "no anomalous", g, w), quiet(v, K), 1))
    show(res)


# ---- the survivors
def survivors(i):
    """classes that pass both filters and whose rebate leaves a gravitino over 1e8 GeV with values 0.37: [(result, name, members)]"""
    cap = {3: 2.2, 4: 7.2}; d = collections.defaultdict(list)
    for j, e, nm, g, w, K, q in json.loads((B.HERE / f"build_quiet_filter_{i}.json").read_text()):
        c = int(g[3]) if g[:2] == "SU" and len(g) == 5 else 0
        if q and c in cap and q[2] == 0 and q[3] < 0.4 and q[5] / c <= cap[c]: d[tuple(q), nm, g, w].append((j, tuple(e), K))
    return sorted(d.items(), key=lambda z: z[0][0][5])


def make(i, j, e, K):
    s = third(int(i), j, tuple(e)); s.hid = np.array(K); v = wrap(s); v.f = s; v.K = list(K); v.ch = (abs(v.X @ s.roots[v.K].T) > 1e-6).any(1); v.kr = int(np.linalg.matrix_rank(s.roots[v.K], tol=1e-7)); v.i = f"{i}/{j}/{e}"
    _, v.ns, v.bits = G.parities(s); v.lib = G.coords(G.lattice_basis(s.raw), v.m.raw); v.lab = lambda a: f"{a}:" + s.nm[a] + (str(s.copy[a][1]) if s.nm[a] == "U" else "".join(map(str, s.copy[a][1][2])) + "k" + str(s.copy[a][1][1])) + ("/2" if v.w1[a, :3].any() else ""); return v


def kinds(v):
    """parities with three odd of each family, both joins on, D = 0: (hidden without partner, extra U(1)s, fields on, joins, parity)"""
    s = v.s; h_ = np.array([0], dtype=np.int64); out, seen = [], {}
    for q in v.ns: h_ = np.concatenate([h_, h_ ^ q])
    sg = [((s.w == v.o * np.array(z)).all(1).astype(int) - (s.w == -v.o * np.array(z)).all(1)) for z in B.KIND.values()]; v.nh = len(h_)
    for h in h_.tolist():
        p = G.par(v.bits & h)
        if any((g * p).sum() != 3 or (g * (1 - p)).sum() for g in sg): continue
        B.setp(v, h); E = tuple(v.even)
        if E not in seen: seen[E] = flat(v, E)
        x = seen[E]
        if len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(x)}) == 2: out.append((sum(z[1] for z in B.unpaired(v, h)), 22 - 4 - v.kr - int(np.linalg.matrix_rank(v.X[x], tol=1e-7)), len(x), sum(set(j) <= set(x) for j in v.joins), h))
    return out


def under(v, t):
    """fields that D = 0 lets on once the values that would take the top away are off; joins that remain"""
    off = set().union(*B.eats(v, t)); E = flat(v, [x for x in v.even if x not in off]); return E, {("colour" if v.w1[j[0], :2].any() else "weak") for j in v.joins if set(j) <= set(E)}


def pick(i, a="0", b="99"):
    """one string per class of survivors: parities, tops, tops that stand with D = 0 and both joins"""
    for (q, nm, g, w), L in survivors(i)[int(a):int(b)]:
        t0 = time.time(); v = make(i, *L[0]); k = kinds(v); tp, st, one = 0, C(), None; seen = set()
        for z in sorted(k):
            B.setp(v, z[4]); key = tuple(v.even)
            if key in seen: continue
            seen.add(key)
            for t in B.tops(v):
                tp += 1; E, jo = under(v, t)
                if len(jo) == 2: st[z[0], 22 - 4 - v.kr - int(np.linalg.matrix_rank(v.X[E], tol=1e-7)), len(E)] += 1; one = one or (z[4], t)
        print(i, nm, g, w, q, "strings", len(L), "first", L[0][:2], "| parities", v.nh, "good", len(k), dict(C(z[0] for z in k)), "| tops", tp, "stand", dict(st), "one", one, "| s", round(time.time() - t0), flush=True)


def rank(i, a, kmax="3"):
    """class a of the survivors: every parity and top that stand, with the filters measured again on the fields that the top leaves"""
    (_, *_), L = survivors(i)[int(a)]; t0 = time.time(); v = make(i, *L[0]); seen = {}
    for z in kinds(v):
        if z[0]: continue
        B.setp(v, z[4])
        for t in B.tops(v):
            E, jo = under(v, t); key = tuple(E)
            if len(jo) == 2 and key not in seen: seen[key] = (z[4], t)
    res = []
    for E, (h, t) in seen.items(): B.setp(v, h); res.append((quiet(v, v.K, int(kmax), list(E)), h, tuple(map(int, t))))
    print(i, "class", a, "sets", len(res), "seconds", round(time.time() - t0))
    for q, h, t in sorted(res, key=lambda x: (x[0][2], x[0][4], x[0][5], x[0][3]))[:8]: print("  ", q, h, t)


def m68():
    (_, *_), L = survivors(53)[2]; v = make(53, *L[0]); v.i = "M68"; return v


def conditions(v, E, order):
    """sets of values of E that switch on an F term of any even field, terms of up to `order` fields"""
    Z = set()
    with contextlib.redirect_stdout(io.StringIO()): W = U.monomials(v, v.even, order)
    for M in W.values():
        for x in M.tolist():
            c, u = C(x), set(x)
            for a in u: Z.add(tuple(sorted(u - {a} if c[a] == 1 else u)))
    return [c for c in B.minimal({z for z in Z if set(z) <= set(E)})], {k: len(x) for k, x in W.items()}


def sets():
    """M68: the parities and tops that stand, with what D = 0 leaves on"""
    v, seen = m68(), {}
    for z in sorted(kinds(v)):
        if z[0]: continue
        B.setp(v, z[4])
        for t in B.tops(v):
            E, jo = under(v, t); key = tuple(E)
            if len(jo) == 2 and key not in seen: seen[key] = (z[4], t)
    return v, list(seen.items())


class Prog:
    """program for one set E: sizes x (units: anomalous sum = 1), on or off z, largest size, terms of each F; cancel: an F term may also vanish by two or more terms that cancel"""
    BIG = 60

    def __init__(s, v, E, order, cancel):
        s.v, s.E, s.k = v, E, len(E); k, s.pos, s.F, s.R = s.k, {a: i for i, a in enumerate(E)}, {}, []; pos = s.pos; cu = []
        if cancel:
            with contextlib.redirect_stdout(io.StringIO()): W = U.monomials(v, v.even, order)
            for M in W.values():
                for x in M.tolist():
                    for a in set(x):
                        y = list(x); y.remove(a)
                        if set(y) <= set(E): s.F.setdefault(a, []).append(set(y))
        else: cu, _ = conditions(v, E, order)
        s.n = 2 * k + 1
        for i in range(22): s.add({x: v.PD[E[x], i] for x in range(k)}, 0, 0)
        s.add({x: v.an[E[x]] for x in range(k)}, -np.inf, -1)
        for x in range(k): s.add({x: 1, k + x: -s.BIG}, -np.inf, 0); s.add({x: 1, k + x: -0.01}, 0, np.inf); s.add({x: 1, 2 * k: -1}, -np.inf, 0)
        s.roots = collections.defaultdict(list)                                    # D = 0 of the broken roots: sum of phi_x* phi_y over the pairs of one multiplet that differ by the root
        for x in range(k):
            for y in range(k):
                d = tuple((np.round(v.X[E[x]] - v.X[E[y]], 4) + 0.0).tolist())
                if x != y and v.m.copy[E[x]][1] == v.m.copy[E[y]][1] and d in v.rk and d > tuple(-z for z in d): s.roots[d].append({E[x], E[y]})
        if not cancel: cu = cu + [tuple(z) for L in s.roots.values() for z in L]; s.roots = {}
        for c in cu: s.add({k + pos[a]: 1 for a in c}, -np.inf, len(c) - 1)
        for L in [*s.F.values(), *s.roots.values()]:
            ys = s.new(len(L))
            for y, M in zip(ys, L, strict=True):
                for a in M: s.add({y: 1, k + pos[a]: -1}, -np.inf, 0)
                s.add({y: 1, **{k + pos[a]: -1 for a in M}}, 1 - len(M), np.inf); s.add({y: 1, **{z: -1 for z in ys if z != y}}, -np.inf, 0)
        kd = [[], []]
        for g in v.joins:
            if set(g) <= set(E):
                kd[int(v.w1[g[0], :2].any())].append(pos[g[0]])
                for y in g[1:]: s.add({pos[g[0]]: 1, pos[y]: -1}, 0, 0)
        for q in kd: s.add({k + x: 1 for x in q}, 1, np.inf)

    def add(s, d, a, b): s.R.append((d, a, b))
    def new(s, m): s.n += m; return list(range(s.n - m, s.n))

    def value(s, x): return round(float(np.sqrt(x * U.fi(20) * s.v.t0) / (G.scale(20)[1] / MP)), 2)

    def solve(s, cost, tl):
        A = np.zeros((len(s.R), s.n)); c = np.zeros(s.n); c[list(cost)] = list(cost.values()); ig = np.zeros(s.n); ig[s.k : 2 * s.k] = 1; ub = np.ones(s.n); ub[: s.k] = ub[2 * s.k] = s.BIG
        for i, (d, _, _) in enumerate(s.R): A[i, list(d)] = list(d.values())
        return milp(c, integrality=ig, constraints=LinearConstraint(A, [r[1] for r in s.R], [r[2] for r in s.R]), bounds=Bounds(0, ub), options={"time_limit": tl})


def least_f(order="5", tl="3", cancel="0", a="0", b="144"):
    """M68: for every set, the least largest value (string units) that D = 0 forces when F = 0 is asked and each join is whole; nothing else asked"""
    v, S = sets(); t0, out = time.time(), []
    for n, (E, (h, t)) in list(enumerate(S))[int(a) : int(b)]:
        if time.time() - t0 > 100: print("stopped at", n); break
        B.setp(v, h); q = Prog(v, list(E), int(order), cancel == "1"); x = q.solve({2 * q.k: 1}, float(tl)).x; out.append((99.0 if x is None else q.value(x[2 * q.k]), n, h, tuple(map(int, t)), len(E)))
    print("sets", len(out), "of", len(S), "; least largest value with F = 0 up to", order, "fields:", sorted(C(z[0] for z in out).items())[:12]); [print("  ", z) for z in sorted(out)[:10]]; print("seconds", round(time.time() - t0))


def vac(order="4", tl="12", limit="55", a="0"):
    """M68, first try: D = 0 and F = 0 term by term, both joins, only our forces and the hidden SU(3), the top alone; sizes and hidden masses not asked"""
    v, S = sets(); t0, out = time.time(), C()
    for n, (E, (h, t)) in list(enumerate(S))[int(a) :]:
        if time.time() - t0 > float(limit): print("stopped at", n); break
        B.setp(v, h); E = list(E); cu, W = conditions(v, E, int(order)); r, msg = B.vacuum(v, E, cu, float(tl), t[2], B.first(v, E)); out[msg[:40]] += 1
        if r: print("set", n, "order", order, "terms", W, "conditions", len(cu)); print(json.dumps(dict(parity=int(h), top=list(map(int, t)), fields=r[0], size=[round(x, 6) for x in r[1]]))); break
    print("sets", len(S), dict(out), "seconds", round(time.time() - t0))


def fterms():
    """for each even field, the least number of values of the point in a term that contains it"""
    v = sol(); out = {v.lab(a): U.certified(v, v.on, (a,), 3) for a in v.even}; print("even fields", len(out), "; least values (found, proved): fields", dict(C(out.values())))


def rbreak(v, O, top=60, tl=5):
    """order where the constant can first be born with the fields O on.  While one weight per field gives weight one to every term, F = 0 implies W = 0 (literature 0812.2120);
    greedy: always add the shortest allowed term outside the span of (numbers of fields, 1).  Returns (orders added, order of the failure or None, all proved)"""
    m, O, k = v.m, np.array(O), len(O); A0 = [np.hstack([v.lib[O].T, np.zeros((22, 9))])]; b0 = [np.zeros(22)]
    for i in range(3):
        for f in range(3): r = np.zeros(k + 9); r[:k] = m.D[O][:, i, f] + m.N[O][:, i]; r[k + 3 * i + f] = -3; A0.append(r[None]); b0.append([1.0])
    A0, b0 = np.vstack(A0), np.concatenate(b0); rows, orders, sure = np.zeros((0, k + 1)), [], True
    while True:
        nl = np.linalg.svd(rows, full_matrices=True)[2][np.linalg.matrix_rank(rows, tol=1e-7) :] if len(rows) else np.eye(k + 1)
        if abs(nl[:, -1]).max() < 1e-7: return orders, orders[-1], sure, rows
        q = nl.T @ nl; best = None; rng = np.random.default_rng(len(rows)); tried = [rng.normal(size=len(nl)) @ nl for _ in range(2)]        # a generic direction sees every term outside the span
        for u in tried:
            for s in (1, -1):
                w = s * u; r = milp(np.r_[np.ones(k), np.zeros(9)], integrality=np.ones(k + 9), bounds=Bounds(0, 40), constraints=[LinearConstraint(A0, b0, b0), LinearConstraint(np.r_[w[:k], np.zeros(9)][None], 1e-3 - w[k], np.inf), LinearConstraint(np.r_[np.ones(k), np.zeros(9)][None], 1, top if best is None else best[0])], options={"time_limit": tl})
                if r.x is None: sure &= r.status == 2; continue
                n = np.round(r.x[:k]); sure &= r.status == 0
                if best is None or n.sum() < best[0]: best = (int(n.sum()), n)
        if best is None: return orders, None, sure, rows
        assert np.linalg.norm(q @ np.r_[best[1], 1]) > 1e-6; rows = np.vstack([rows, np.r_[best[1], 1]]); orders.append(best[0])


def constant(a="0", b="144", lim="100"):
    """M68: for every parity and top, with every field that they allow on, the order where the constant can be born"""
    v, S = sets(); t0 = time.time(); c = collections.defaultdict(list)
    for n, (E, (h, _t)) in list(enumerate(S))[int(a) : int(b)]:
        if time.time() - t0 > float(lim): print("stopped at", n); break
        B.setp(v, h); o, f, s, _ = rbreak(v, list(E)); c[f, s, len(E)].append((n, o[-3:]))
    print("(order of the constant, proved, fields): sets"); [print("  ", z, len(L), "one", L[0]) for z, L in sorted(c.items(), key=lambda z: z[0][0] or 999)]; print("seconds", round(time.time() - t0))


def binomials(v, order=5):
    """F terms of the point: {even field: the products of values}, up to `order` fields"""
    with contextlib.redirect_stdout(io.StringIO()): W = U.monomials(v, v.even, order)
    S, F = set(v.on), collections.defaultdict(list)
    for M in W.values():
        for x in M.tolist():
            for a in set(x):
                y = list(x); y.remove(a)
                if set(y) <= S: F[a].append((y, x.count(a)))
    return dict(F)


def final(n="0", cap="0.45", secs="25", least="0.05"):
    """store the exact solution of set n with the least largest value"""
    v, s, z = both(n, cap, least, secs); p = min((x[: s.k] + 1j * x[s.k :] for x in z), key=lambda p: abs(p).max()); i = np.nonzero(abs(p) > 1e-4)[0]; q = dict(M68=dict(parity=int(v.h2), top=list(map(int, v.t)), fields=[int(s.E[a]) for a in i], re=p[i].real.tolist(), im=p[i].imag.tolist()))
    J = s.jac(np.r_[p.real, p.imag]); m = [a + s.k * c for c in (0, 1) for a in i]; print("miss", f"{abs(s.f(np.r_[p.real, p.imag])).max():.0e}", "fields", len(i), "off", sorted(v.lab(s.E[a]) for a in range(s.k) if a not in set(i.tolist())), "; free real directions after the gauge turns", len(m) - np.linalg.matrix_rank(J[:, m], tol=1e-7) - np.linalg.matrix_rank(v.X[[s.E[a] for a in i]], tol=1e-7)); (B.HERE / "build_quiet_point.json").write_text(json.dumps(q))


def sol():
    q = json.loads((B.HERE / "build_quiet_point.json").read_text())["M68"]; v = m68(); B.setp(v, q["parity"]); v.on, v.t = q["fields"], tuple(q["top"]); v.val = np.array(q["re"]) + 1j * np.array(q["im"]); v.S = abs(v.val); v.x = v.S / v.S.max(); return v


def big(v, fixed, tl=4):
    """largest term (string units, coupling one) that closes with the fields fixed: (number of values, size)"""
    m, O, k, fx = v.m, np.array(v.on), len(v.on), list(fixed); A = [np.hstack([v.lib[O].T, np.zeros((22, 9))])]; b = [-v.lib[fx].sum(0)]
    for i in range(3):
        for f in range(3): r = np.zeros(k + 9); r[:k] = m.D[O][:, i, f] + m.N[O][:, i]; r[k + 3 * i + f] = -3; A.append(r[None]); b.append([1 - m.N[fx][:, i].sum() - m.D[fx][:, i, f].sum()])
    A, b = np.vstack(A), np.concatenate(b).astype(float); r = milp(np.r_[-np.log(v.S), np.zeros(9)], integrality=np.ones(k + 9), bounds=Bounds(np.zeros(k + 9), np.full(k + 9, 40)), constraints=LinearConstraint(A, b, b), options={"time_limit": tl})
    if r.x is None: return None, 0.0
    n = np.round(r.x[:k]); return int(n.sum()), float(np.prod(v.val**n).real) or 1e-99


def hidden():
    """M68: masses of the hidden triplets at the point, all orders by their largest term; the rebate"""
    v = sol(); on = v.on; m, n, mv, g = triplets(v, on, v.val); print("terms up to three values: masses", np.round(m, 4).tolist(), "eaten", n, "heavy bosons squared", np.round(mv, 3).tolist(), "; gauge check", f"{g:.0e}"); A, Z = max(B.hsect(v).values(), key=lambda z: len(z[0]))
    T_ = [[big(v, (a, b)) for b in Z] for a in A]; print("values in the largest term, by pair (0 = none at any order):"); [print("   ", v.lab(a), [x[0] or 0 for x in r]) for a, r in zip(A, T_, strict=True)]
    m = heavy5(v, T_); print("the five that are not eaten, every order by its largest term, four sets of couplings between 0.7 and 1.4:"); [print("   ", [f"{x:.0e}" for x in heavy5(v, T_, s)[0]], "P", f"{heavy5(v, T_, s)[1]:.0e}") for s in range(4)]; return v, m


def heavy5(v, T_, seed=0):
    """triplets not eaten and P = (product of the five masses over the product of the squares of the heavy bosons)^(1/3), string units"""
    A, Z = max(B.hsect(v).values(), key=lambda z: len(z[0])); q = np.linalg.svd(v.f.roots[v.K])[2][: v.kr].T; f = lambda X: np.round(X @ q, 3) + 0.0; R = v.f.roots[(abs(f(v.f.roots) - f(v.X)[A[0]]) < 2e-3).all(1)]; pos = dict(zip(v.on, v.val, strict=True)); rng = np.random.default_rng(seed)
    M = np.array([[x[1] for x in r] for r in T_]) * 1.4 ** rng.uniform(-1, 1, (len(A), len(Z))); W = [np.array([[sum(pos[o] for o in v.on if v.m.copy[a][1] == v.m.copy[o][1] and np.allclose(v.X[a], v.X[o] + s * r, atol=1e-4)) for a in L] for r in R], complex) for L, s in ((A, 1), (Z, -1))]
    U_ = [np.linalg.svd(w)[2][3:] for w in W]; m = np.linalg.svd(U_[0].conj() @ M @ U_[1].conj().T, compute_uv=False); mv = np.linalg.eigvalsh(W[0] @ W[0].conj().T / 2 + (W[1] @ W[1].conj().T).conj() / 2); return m, float((np.prod(m) / np.prod(mv)) ** (1 / 3))


def result():
    """the constant of the point, where the dilaton stops and the gravitino, for a rebate given by the hidden masses"""
    v = sol(); o, fail, sure, rows = rbreak(v, v.on); print("terms added by order", o, "; constant born at order", fail, "proved" if sure else "found"); T_ = shortest(v, fail); z = [abs(np.prod(v.val**n)) for n in T_]; print("terms of that order found", len(z), "; largest", [f"{x:.1e}" for x in sorted(z)[::-1][:6]])
    with contextlib.redirect_stdout(io.StringIO()): _, (m, P) = hidden()
    W0 = float(np.sqrt(sum(x * x for x in z)))
    for nm, p, W in (("this point", P, W0), ("this point, constant 100 times larger", P, 100 * W0), ("the same constant if all five had masses of order one (P = 1)", 1, W0)):
        a = brentq(lambda a, p=p, W=W: np.log1p(2 * a) - a + np.log(p / W), 0.6, 200); x = 3 * a / np.pi; print(f"  {nm}: P {p:.0e}, constant {W:.0e}, dilaton stops at 1/alpha {x:.1f}, gravitino {G.scale(x)[1] ** 3 / MP**2 * p * np.exp(-a) * 2 * a / np.sqrt(x / 4 / np.pi):.0e} GeV, scale of the hidden force {G.scale(x)[1] * p ** (1 / 3) * np.exp(-a / 3):.0e} GeV, lightest hidden triplet {G.scale(x)[1] * m[-1]:.0e} GeV")
    return v


def shortest(v, n, most=400):
    """allowed terms of n of the fields on, all of them, whose weight is not the common one"""
    o, _, _, rows = rbreak(v, v.on); k = len(v.on); W = np.linalg.lstsq(rows[:-1, :k], np.ones(len(rows) - 1), rcond=None)[0]; nl = np.linalg.svd(np.c_[rows[:-1, :k], np.ones(len(rows) - 1)])[2]; O = np.array(v.on); a = n // 2; h = v.h[O]
    def half(q):
        L = [np.zeros((1, k), np.int8)]
        for _ in range(q): Z = (L[-1][:, None] + np.eye(k, dtype=np.int8)[None]).reshape(-1, k); L.append(np.unique(Z, axis=0)) if q < 5 else L.append(Z)
        return L[-1]
    _ = (nl, half, a, h, o); out, cuts, m = [], [], v.m; A0 = [np.hstack([v.lib[O].T, np.zeros((22, 9))])]; b0 = [np.zeros(22)]
    for i in range(3):
        for f in range(3): r = np.zeros(k + 9); r[:k] = m.D[O][:, i, f] + m.N[O][:, i]; r[k + 3 * i + f] = -3; A0.append(r[None]); b0.append([1.0])
    A0, b0 = np.vstack(A0), np.concatenate(b0)
    for s in (1, -1):
        cuts = []
        while len(out) < most:
            C_ = [LinearConstraint(A0, b0, b0), LinearConstraint(np.r_[np.ones(k), np.zeros(9)][None], n, n), LinearConstraint(np.r_[s * W, np.zeros(9)][None], s + 1e-3, np.inf), *cuts]; r = milp(np.r_[-np.log(v.S), np.zeros(9)], integrality=np.ones(k + 9), bounds=Bounds(0, 40), constraints=C_, options={"time_limit": 5})
            if r.x is None or len(cuts) > 12: break
            y = np.round(r.x[:k]); out.append(y.astype(int)); cuts.append(LinearConstraint(np.r_[-np.log(v.S), np.zeros(9)][None], float(-np.log(v.S) @ y) + 1e-7, np.inf))
    return out


class Exact:
    """D = 0 in every direction and F = 0 up to `order` fields for all the fields E at once, complex values in string units, zeros allowed; one coupling per invariant of the hidden SU(6)"""

    def __init__(s, v, E, ratio=1.4, seed=0, order=5):
        s.v, s.E, k = v, E, len(E); s.k = k; pos = {a: i for i, a in enumerate(E)}; Ms = G.scale(20)[1] / MP; s.u2 = U.fi(20) * v.t0 / Ms**2; rng = np.random.default_rng(seed); lam = {}; v.on = E; tg = [v.m.copy[a][1] for a in E]
        rt = lambda x, y: tuple((np.round(v.X[x] - v.X[y], 4) + 0.0).tolist()) in v.rk
        top = {a: min([b for b in E if b != a and v.m.copy[b][1] == v.m.copy[a][1] and rt(a, b)] + [a]) for a in E}; al = max(B.hsect(v).values(), key=lambda z: len(z[0])); s.sgn = {}
        for o in E:
            q = {e for e, L in ((1, al[0]), (-1, al[1])) for a in L if v.m.copy[a][1] == v.m.copy[o][1] and rt(a, o)}; s.sgn[o] = q
        T = []                                                                       # terms: (index of the F term, fields, coefficient)
        for a, L in binomials(v, order).items():
            for y, c in L: key = tuple(sorted(top.get(b, b) for b in [*y, a])); lam.setdefault(key, ratio ** rng.uniform(-1, 1) * rng.choice([-1, 1])); T.append((a, [pos[b] for b in y], c * lam[key]))
        ix = {a: i for i, a in enumerate(sorted({z[0] for z in T}))}; s.T = [(ix[a], y, c) for a, y, c in T]; s.nF = len(ix); s.R = collections.defaultdict(list)
        for x in range(k):
            for y in range(k):
                d = tuple((np.round(v.X[E[x]] - v.X[E[y]], 4) + 0.0).tolist())
                if x != y and tg[x] == tg[y] and d in v.rk and d > tuple(-z for z in d): q = s.sgn[E[x]]; assert len(q) == 1, v.lab(E[x]); s.R[d].append((x, y, next(iter(q))))
        g = [(pos[a[0]], pos[y]) for a in v.joins if a[0] in pos for y in a[1:]]; J = np.vstack([v.PD[E].T, v.an[E][None], *[np.eye(k)[a] - np.eye(k)[b] for a, b in g]]); d = np.r_[np.zeros(22), -s.u2, np.zeros(len(g))]; q, w, r = np.linalg.svd(J, full_matrices=False); m = w > 1e-9; s.J, s.d = r[m], (q.T @ d)[m] / w[m]; s.low = []

    def f(s, z):
        p = z[: s.k] + 1j * z[s.k :]; F = np.zeros(s.nF, complex)
        for a, y, c in s.T: F[a] += c * np.prod(p[y])
        R = np.array([sum(e * np.conj(p[x]) * p[y] for x, y, e in L) for L in s.R.values()] or [0j]); return np.r_[s.J @ abs(p) ** 2 - s.d, F.real, F.imag, R.real, R.imag, [max(0.0, b - abs(p[i]) ** 2) for i, b in s.low]]

    def jac(s, z):
        p = z[: s.k] + 1j * z[s.k :]; F = np.zeros((s.nF, s.k), complex)
        for a, y, c in s.T:
            for i, b in enumerate(y): F[a, b] += c * np.prod(p[y[:i] + y[i + 1 :]])
        R = np.zeros((max(1, len(s.R)), 2 * s.k), complex)
        for i, L in enumerate(s.R.values()):
            for x, y, e in L: R[i, x] += e * p[y]; R[i, s.k + x] -= 1j * e * p[y]; R[i, y] += e * np.conj(p[x]); R[i, s.k + y] += 1j * e * np.conj(p[x])
        return np.vstack([np.c_[2 * s.J * p.real, 2 * s.J * p.imag], np.c_[F.real, -F.imag], np.c_[F.imag, F.real], R.real, R.imag, s.jlow(p)])

    def jlow(s, p):
        L = np.zeros((len(s.low), 2 * s.k))
        for n, (i, b) in enumerate(s.low):
            if abs(p[i]) ** 2 < b: L[n, i], L[n, s.k + i] = -2 * p[i].real, -2 * p[i].imag
        return L


def exact(n="59", cap="0.45", secs="40", seed="0"):
    """M68, set n, every field that D = 0 and the top allow in play: solutions of D = 0 and F = 0 with values under cap"""
    v, S = sets(); E, (h, t) = S[int(n)]; B.setp(v, h); v.t = t; s = Exact(v, list(E)); rng = np.random.default_rng(int(seed)); c = float(cap); t0, best, out, i = time.time(), 9, [], 0
    while time.time() - t0 < float(secs):
        i += 1
        try: z = least_squares(s.f, rng.uniform(-c / 2, c / 2, 2 * s.k), jac=s.jac, bounds=(-c, c), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200).x
        except np.linalg.LinAlgError: continue
        e = abs(s.f(z)).max(); best = min(best, e)
        if e < 1e-10: p = abs(z[: s.k] + 1j * z[s.k :]); out.append((p.max(), int((p > 1e-4).sum()), z))
    print("set", n, "fields", len(E), "starts", i, "solutions", len(out), "; nearest miss over the D asked", f"{best / s.u2:.1e}", "; (largest value, fields over 1e-4)", sorted((round(float(a), 2), b) for a, b, _ in out)[:8]); return v, s, out


def triplets(v, on, val, kmax=3):
    """mass matrix of the hidden triplets with the values: (masses of the ones not eaten, number eaten on each side, heavy bosons squared)"""
    q = np.linalg.svd(v.f.roots[v.K])[2][: v.kr].T; f = lambda X: np.round(X @ q, 3) + 0.0; pr = f(v.X); hb = f(v.f.roots); pos = dict(zip(on, val, strict=True)); A, Z = max(B.hsect(v).values(), key=lambda z: len(z[0])); u = pr[A[0]]; M = np.zeros((len(A), len(Z)), complex); kp = []; G.terms(v, on, [(a, b) for a in A for b in Z], kmax, kp)
    for j, _n, mon in kp: M[j // len(Z), j % len(Z)] += np.prod([pos[x] for x in mon])
    R = v.f.roots[(abs(hb - u) < 2e-3).all(1)]; W = [np.zeros((len(R), len(L)), complex) for L in (A, Z)]
    for i, r in enumerate(R):
        for o in on:
            for w, L, s in ((W[0], A, 1), (W[1], Z, -1)):
                for j, a in enumerate(L): w[i, j] += pos[o] * (v.m.copy[a][1] == v.m.copy[o][1] and np.allclose(v.X[a], v.X[o] + s * r, atol=1e-4))
    n = [int(np.linalg.matrix_rank(w, tol=1e-4)) for w in W]; pr = [np.linalg.svd(w)[2][k:] for w, k in zip(W, n, strict=True)]; return np.linalg.svd(pr[0].conj() @ M @ pr[1].conj().T, compute_uv=False), n, np.linalg.eigvalsh(W[0] @ W[0].conj().T / 2 + (W[1] @ W[1].conj().T).conj() / 2), float(max(abs(W[0].conj() @ M).max(), abs(M @ W[1].conj().T).max()))


def types():
    """the 144 sets by type: top, number of fields, triplets light with every field on (up to three values)"""
    f = B.HERE / "build_quiet_types.json"; tup = lambda x: tuple(map(tup, x)) if isinstance(x, list) else x
    if f.exists(): return {tup(k): L for k, L in json.loads(f.read_text())}
    v, S = sets(); d = collections.defaultdict(list)
    for n, (E, (h, t)) in enumerate(S): B.setp(v, h); q = quiet(v, v.K, 3, list(E)); d[q[2], tuple(map(int, t)), len(E), q[5]].append(n)
    f.write_text(json.dumps(sorted(d.items()))); return dict(sorted(d.items()))


def survey(a="0", b="99", cap="0.45", secs="2"):
    """one set of each type, both joins on: exact solutions and what they leave"""
    T_ = list(types().items()); print("types", len(T_)); S_ = sets()
    for k, L in T_[int(a) : int(b)]:
        with contextlib.redirect_stdout(io.StringIO()): v, s, z = both(str(L[0]), cap, "0.05", secs, "0", "1.4", S_)
        c = C(); m_ = 9
        for x in z:
            p = x[: s.k] + 1j * x[s.k :]; i = np.nonzero(abs(p) > 1e-4)[0]; on = [s.E[a] for a in i]; m, e, _, _ = triplets(v, on, p[i]); c["light", int((m < 1e-6).sum()), "extra U(1)s", 22 - 4 - v.kr - int(np.linalg.matrix_rank(v.X[on], tol=1e-7)), "eaten", e[0]] += 1; m_ = min(m_, abs(p).max())
        print("(light with all on, top, fields, P x 3)", k, "sets", len(L), "first", L[0], "| solutions", len(z), "largest value", round(float(m_), 2), dict(c), flush=True)


def sort_(n="59", cap="0.45", secs="30", seed="0", show_="12", least="0"):
    """what the exact solutions leave"""
    if float(least): v, s, z = both(n, cap, least, secs, seed); out = [(abs(x[: s.k] + 1j * x[s.k :]).max(), 0, x) for x in z]
    else: v, s, out = exact(n, cap, secs, seed)
    c = collections.defaultdict(list); E = s.E
    for big, _, z in out:
        p = z[: s.k] + 1j * z[s.k :]; i = np.nonzero(abs(p) > 1e-4)[0]; on = [E[a] for a in i]; jo = "".join(sorted({"c" if v.w1[j[0], :2].any() else "w" for j in v.joins if set(j) <= set(on)})); extra = 22 - 4 - v.kr - int(np.linalg.matrix_rank(v.X[on], tol=1e-7)); fl = np.delete(v.f.roots, v.K, 0); left = int((abs(fl @ v.X[on].T) < 1e-7).all(1).sum())
        m, e, _, _ = triplets(v, on, p[i]); c[jo, extra, left, tuple(e), int((m < 1e-6).sum())].append((round(float(big), 2), len(on), tuple(on)))
    print("(joins on, extra U(1)s, extra roots, triplets eaten on each side, triplets still light with up to three values): solutions, smallest largest value")
    for k, L in sorted(c.items(), key=lambda z: (len(z[0][0]) < 2, z[0][4], z[0][1]))[: int(show_)]: print("  ", k, len(L), min(L)[:2], "constant born at order", rbreak(v, list(min(L)[2]))[1])


def both(n="59", cap="0.45", least="0.05", each="3", seed="0", ratio="1.4", S_=None):
    """M68, set n: exact solutions with one weak and one colour join on, at least `least`; every pair of joins"""
    v, S = S_ or sets(); E, (h, t) = S[int(n)]; B.setp(v, h); v.t = t; E = list(E); s = Exact(v, E, float(ratio), int(seed)); rng = np.random.default_rng(int(seed)); c = float(cap); J = [j for j in v.joins if set(j) <= set(E)]; res = []; t0 = time.time()
    W, K = ([j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)); print("set", n, "weak joins", [[v.lab(a) for a in j] for j in W], "colour", [[v.lab(a) for a in j] for j in K])
    for w in W:
        for q in K:
            s.low = [(E.index(w[0]), float(least) ** 2), (E.index(q[0]), float(least) ** 2)]; t1, best, k, i = time.time(), 9, 0, 0
            while time.time() - t1 < float(each):
                i += 1
                try: z = least_squares(s.f, rng.uniform(-c / 2, c / 2, 2 * s.k), jac=s.jac, bounds=(-c, c), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200).x
                except np.linalg.LinAlgError: continue
                e = abs(s.f(z)).max(); best = min(best, e)
                if e < 1e-10: k += 1; res.append(z)
            print("  ", v.lab(w[0]), v.lab(q[0]), "starts", i, "solutions", k, "nearest miss over the D asked", f"{best / s.u2:.0e}", flush=True)
            if time.time() - t0 > 95: print("stopped"); return v, s, res
    return v, s, res


def forces():
    """our three forces with the masses of the stored point (order-one couplings with fixed seed, 3.5 per value as in build_sisters)"""
    v = sol(); s = B.Masses(v); S = v.S * G.scale(20)[1] / MP
    for ms in (1e6, 1e8, 1e10):
        x = 20.0
        for _ in range(40): y = s.miss(S, x, ms); x = min(90, max(2.0, x + 0.4 * (y.max() + y.min()) / 2))
        print(f"  superpartners {ms:.0e} GeV: common strength 1/alpha {x:.1f}, missing in (hypercharge, weak, colour) {np.round(y, 1).tolist()}", flush=True)


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); dict(groups=groups, hits=lambda i: print(C(z[2] for z in hits(i))), filter=filt, two=two, pick=pick, rank=rank, vac=vac, fterms=fterms, forces=forces, leastf=least_f, constant=constant, final=final, hidden=lambda: hidden() and None, result=lambda: result() and None, sort=sort_, survey=survey, both=lambda *a: both(*a) and None, exact=lambda *a: exact(*a) and None)[sys.argv[1]](*sys.argv[2:])
