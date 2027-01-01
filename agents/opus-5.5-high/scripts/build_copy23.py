# ruff: noqa: B023, E402, E501, E701, E702, E731, E741
"""build-copy23: copy 23 of (8,5,4) (build_one4.py) with the tree-level couplings it inherits from the string with superpartners: a fermion mass takes the scalar FIELD, never its conjugate  (R18300-R18309)

show [NUM]  : the fields on, their hand, sector and exact charge u; which fermions are inherited
parity [NUM]: masses allowed at any order at the point of build-one4
redo NUM [CLOCK FREE] : every exact charge u of one string again, neutral scalars of hand 0 allowed; tree NUM : least orders and forces at its best sets
"""
import collections
import itertools
import sys

import build_one4 as O
import numpy as np

C = collections.Counter


class Point:
    """copy NUM with the exact charge u of build-one4 (2 Q, 3 d, 1 L protected)"""
    def __init__(self, num=23, find=True):
        K, s, p, H, F, E8, Y = O.places("8,5,4,0,9", int(num)); self.K, self.s, self.p, self.H, self.F, self.E8, self.Y = K, s, p, H, F, E8, Y
        self.D4 = next(r for a, r, x in s.G if a == "D4"); self.fsec, self.bsec = s.out["f"][2], s.out["s"][2]; self.hf, self.hb = p.fr[:, 6:].sum(1), p.br[:, 6:].sum(1)
        q8 = lambda x: np.round(x @ H.T).astype(int); one = np.eye(7, dtype=int); self.PH = np.linalg.pinv(H) @ H; self.q8f, self.q8b = q8(p.f), q8(p.b)
        self.S = np.flatnonzero(((self.q8b == one[1]).all(1) | (self.q8b == one[5]).all(1)) & (p.lb == 0).all(1) & (self.hb >= 0)); on, _ = p.neutral(); self.neutral = on[np.abs(p.b[on] @ self.D4.T).max(1) < 1e-6]
        if not find: return
        # u: rule of build-one4, found again as the direction where three SO(8) eights have the charge -1/2 of the bilinear that joins both opposites of Q
        V = np.vstack([p.b[self.neutral], p.b[self.S] @ (np.eye(33) - self.PH)]); w = np.linalg.svd(V, full_matrices=False); B7 = w[2][w[1] > 1e-6]; x = V @ B7.T; best = None
        for c in itertools.combinations(range(len(x) - 1), len(B7) - 2):
            A = x[[*c, -1]]; U = np.linalg.svd(A)
            if U[1][-1] < 1e-6: continue
            u = U[2][-1] @ B7; q = p.f @ u; k = np.abs(q[np.abs(q) > 1e-5]).min(); q = q / k
            if np.allclose(sorted(np.abs(q[F["Q"][0]])), [1, 1, 1, 5, 5]) and np.allclose(np.abs(q[F["Q"][1]]), 3) and abs(abs(u @ p.f.sum(0) / k) - 24) < .01 and self.count(q) == [2, 0, 3, 1, 0]: best = u / k * np.sign(u @ p.f.sum(0)); break
        self.u = best; self.qf, self.qb = np.round(p.f @ best, 3) + 0., np.round(p.b @ best, 3) + 0.; self.on = self.neutral[np.abs(self.qb[self.neutral]) < 1e-6]


    def count(self, q):
        """pairs left by the exact charge q, by kind"""
        out = []
        for a, b in self.F.values(): x, y = C(np.round(q[a], 2).tolist()), C((np.round(-q[b], 2) + 0.).tolist()); out.append(min((x - y).total(), (y - x).total()))
        return out


def show(num="23"):
    q = Point(num); p, s = q.p, q.s
    print("groups", [(a, x) for a, _, x in s.G], "| fermions by (s sector, hand)", C(zip(q.fsec[:, 2].tolist(), q.hf.tolist(), strict=True)), "| scalars", C(zip(q.bsec[:, 2].tolist(), q.hb.tolist(), strict=True)))
    print("28 field", [(int(i), "28" if q.q8b[i, 1] else "28b", tuple(q.bsec[i].tolist()), float(q.qb[i])) for i in q.S], "| fermion 28b hand", [(tuple(q.fsec[i].tolist()), float(q.hf[i]), float(q.qf[i])) for i in np.flatnonzero((q.q8f == np.eye(7, dtype=int)[5]).all(1))])
    A2 = [r for a, r, x in s.G if a == "A2" and np.abs(r @ p.S[:2].T).max() < 1e-6][0]
    ok = (p.lb == 0).all(1) & ~q.q8b.any(1); print("neutral scalars of hand 0 (one of each pair twice)", [(int(i), tuple(q.bsec[i].tolist()), float(q.qb[i]), "SO(8)" if np.abs(p.b[i] @ q.D4.T).max() > 1e-6 else "whole") for i in np.flatnonzero(ok & (q.hb == 0))][:40])
    print("fields of charge 0 (index, sector, weight under the other SU(3))", [(int(i), tuple(q.bsec[i].tolist()), tuple(np.round(p.b[i] @ A2.T).astype(int).tolist())) for i in q.on])
    print("neutral scalars with charge", [(int(i), float(q.qb[i]), tuple(q.bsec[i].tolist())) for i in q.neutral if q.qb[i]])
    for k, (a, b) in q.F.items(): print(k, "fields", [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i]), tuple(np.round(p.f[i] @ A2.T).astype(int).tolist())) for i in a], "| opposites", [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i]), tuple(np.round(p.f[i] @ A2.T).astype(int).tolist())) for i in b])
    print("eights", [(k, [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i])) for i in a], [(int(i), float(q.qf[i]), tuple(q.fsec[i].tolist()), float(q.hf[i])) for i in b]) for k, (a, b) in q.E8.items()])


def snf(A):
    """whole solutions: returns a function that says if t is a whole combination of the rows of A (all whole numbers)"""
    A = [list(map(int, r)) for r in A]; piv = []; c = 0
    while A and c < len(A[0]):
        while True:
            nz = [r for r in A if r[c]]
            if not nz: break
            m = min(nz, key=lambda r: abs(r[c])); rest = [r for r in A if r is not m]; rest = [[a - (r[c] // m[c]) * b for a, b in zip(r, m, strict=True)] for r in rest]
            if not any(r[c] for r in rest): piv.append((c, m)); A = [r for r in rest if any(r)]; break
            A = [m, *rest]
        c += 1

    def inside(t):
        t = list(map(int, t))
        for c, m in piv:
            if t[c] % m[c]: return False
            k = t[c] // m[c]; t = [a - k * b for a, b in zip(t, m, strict=True)]
        return not any(t)
    return inside


def match(A, B, ok):
    """largest number of pairs"""
    from scipy.optimize import linear_sum_assignment
    if not len(A) or not len(B): return 0
    w = np.array([[bool(ok(a, b)) for b in B] for a in A]) * 1; i, j = linear_sum_assignment(-w); return int(w[i, j].sum())


def parity(num="23"):
    """masses allowed at ANY order: total left vector a whole combination of those of the fields on and of the four weights of J (scalar 28)"""
    q = Point(num); p = q.p; z = lambda x: np.round(72 * np.atleast_2d(x)).astype(int)
    al = np.vstack([r for _, r, _ in q.s.G if np.abs(r @ np.vstack([p.S, q.H, q.D4]).T).max() < 1e-6]); print("other simple force broken by the fields:", len(al), "simple roots")
    for name, use in (("fields of charge 0 and the 28", True), ("without the 28", False)):
        J = []                                                                # S = v J: components (1,2), (3,4), (5,6), (7,8) of the 28
        if use:
            i = next(i for i in q.S if q.q8b[i, 1]); w = p.b[i] - p.b[i] @ q.PH; f = [np.eye(7)[k] - (np.eye(7)[k - 1] if k else 0) if k < 7 else -np.eye(7)[6] for k in range(8)]; f = np.array(f) if q.q8b[i, 1] else -np.array(f); D = np.linalg.pinv(q.H).T; J = [w + (f[k] + f[k + 1]) @ D for k in (0, 2, 4, 6)]
        inside = snf(z(np.vstack([p.b[q.on], *([J] if use else [])])).tolist()); ok = lambda a, b: inside(z(p.f[a] + p.f[b])[0])
        print("##", name, "| fields on", len(q.on))
        for k, (a, b) in q.F.items():
            if len(b): print("  ", k, "pairs", min(len(a), len(b)), "allowed by u", match(a, b, lambda i, j: abs(q.qf[i] + q.qf[j]) < .01), "allowed by every charge", match(a, b, ok))
        # eights: components; a mass joins two components with opposite total charge once J is on: any two components of the eights of opposite hypercharge
        e = np.flatnonzero((np.abs(q.q8f).sum(1) == 1) & ((q.q8f[:, 0] == 1) | (q.q8f[:, 6] == 1))); rows = []
        same = lambda i: np.flatnonzero((np.abs(p.f - p.f @ q.PH - (p.f[i] - p.f[i] @ q.PH)).max(1) < 1e-6) & (p.fr == p.fr[i]).all(1) & (q.fsec == q.fsec[i]).all(1))
        up, dn = [i for i in e if q.Y[i] > .1], [i for i in e if q.Y[i] < -.1]; can = lambda i, j: any(inside(z(p.f[a] + p.f[b])[0]) for a in same(i) for b in same(j))
        for i in up: rows.append((int(i), int(q.fsec[i, 2]), float(q.qf[i]), [int(j) for j in dn if can(i, j)]))
        print("   half charges +1/2 (index, c, u, partners allowed)", rows, "| -1/2", [(int(j), int(q.fsec[j, 2]), float(q.qf[j])) for j in dn], "| pairs that can weigh", match(up, dn, can), "of", len(up))
        for w in {tuple(v) for v in np.round(p.f @ q.D4.T).astype(int).tolist() if min(v) >= 0 and any(v)}:
            h = np.flatnonzero((np.round(p.f @ q.D4.T).astype(int) == w).all(1)); neg = lambda i: np.flatnonzero((np.abs(p.f @ q.D4.T + p.f[i] @ q.D4.T).max(1) < 1e-6) & (np.abs(p.f - p.f @ np.linalg.pinv(q.D4) @ q.D4 - (p.f[i] - p.f[i] @ np.linalg.pinv(q.D4) @ q.D4)).max(1) < 1e-6)); print("   SO(8)", w, [(int(i), int(q.fsec[i, 2]), float(q.qf[i])) for i in h], "own or mutual masses", [(int(i), int(j)) for i in h for j in h if i <= j and any(inside(z(p.f[i] + p.f[k])[0]) for k in neg(j))])


def judge(q, on, cond=True):
    """with the scalars ON (indices) and the 28: pairs that no product of any order weighs, half charges, light eights of SO(8), and pairs that not even the condensate of SO(8) reaches"""
    p, z = q.p, lambda x: np.round(72 * np.atleast_2d(x)).astype(int)
    if not hasattr(q, "J"):
        i = q.S[0]; w = p.b[i] - p.b[i] @ q.PH; f = np.array([np.eye(7)[k] - (np.eye(7)[k - 1] if k else 0) if k < 7 else -np.eye(7)[6] for k in range(8)]); D = np.linalg.pinv(q.H).T; q.J = np.array([w + (1 if q.q8b[i, 1] else -1) * (f[k] + f[k + 1]) @ D for k in (0, 2, 4, 6)])
        e = np.flatnonzero((np.abs(q.q8f).sum(1) == 1) & ((q.q8f[:, 0] == 1) | (q.q8f[:, 6] == 1))); q.up, q.dn = [i for i in e if q.Y[i] > .1], [i for i in e if q.Y[i] < -.1]; one = p.f - p.f @ q.PH; q.w8 = f @ D
        q.rest, q.sg = one, {i: (1 if q.q8f[i, 0] == 1 else -1) for i in e}; dw = np.round(p.f @ q.D4.T).astype(int); PD = np.linalg.pinv(q.D4) @ q.D4; q.o8 = [(int(i), p.f[i] - p.f[i] @ PD) for i in np.flatnonzero((dw.min(1) >= 0) & dw.any(1))]; q.tri = {i: tuple(dw[i]) for i, _ in q.o8}
    inside = snf(np.unique(z(np.vstack([p.b[on], q.J])), axis=0).tolist()); memo = {}

    def ok(v):
        k = tuple(z(v)[0]); memo.setdefault(k, None)
        if memo[k] is None: memo[k] = inside(k)
        return memo[k]
    pairs = {k: min(len(a), len(b)) - match(a, b, lambda i, j: ok(p.f[i] + p.f[j])) if len(b) else 0 for k, (a, b) in q.F.items()}
    half = lambda i, j: any(ok(q.rest[i] + q.rest[j] + q.sg[i] * q.w8[a] + q.sg[j] * q.w8[b]) for a, b in ((0, 1), (0, 0), (0, 2)))
    loose = 2 * (len(q.up) - match(q.up, q.dn, half)); free = [(i, v) for i, v in q.o8 if not ok(2 * v)]; best = 0
    for w in set(q.tri.values()):
        g = [v for i, v in free if q.tri[i] == w]; G = [(a, b) for a in range(len(g)) for b in range(a) if ok(g[a] + g[b])]; used = set(); m = 0
        for a, b in G:
            if a not in used and b not in used: used |= {a, b}; m += 2
        best += len(g) - m
    bil = [g + h for a, (i, g) in enumerate(free) for j, h in free[:a + 1] if q.tri[i] == q.tri[j]]; stuck = {}
    if cond:
        for k, (a, b) in q.F.items():
            if pairs[k]: stuck[k] = min(len(a), len(b)) - match(a, b, lambda i, j: ok(p.f[i] + p.f[j]) or any(ok(p.f[i] + p.f[j] + s * x) for x in bil for s in (1, -1)))
    return tuple(pairs.values()), loose, best, sum(stuck.values())


def redo(num, clock="50", free="1"):
    """every exact charge u of one string again, with the neutral scalars of hand 0 (sector of the division) allowed on and masses judged by every charge; free = 1: scalars of hand 0 do not enter D = 0"""
    import time

    from scipy.optimize import linprog
    t0 = time.time(); q = Point(num, False); p, s = q.p, q.s; n = C(); al = (p.lb == 0).all(1) & ~q.q8b.any(1) & (np.abs(p.b @ q.D4.T).max(1) < 1e-6); zero = np.flatnonzero(al & (q.hb == 0))
    if free == "h":                                                           # hidden hands of build_copy23_flat.py: the 28 and the scalars of hand 0 with hand 1, all of them in D = 0
        import os
        h = np.load(f"{os.environ.get('OUT4', '.')}/hand_{num}.npy"); zero = zero[h[zero] == 1]; q.S = [i for i in q.S if h[i] == 1]; free, tag = "0", "h"
    else: tag = free
    idx = np.r_[q.neutral, zero]; S1 = q.S[0]
    V = np.vstack([p.b[idx], p.b[S1] @ (np.eye(33) - q.PH)]); w = np.linalg.svd(V, full_matrices=False); B7 = w[2][w[1] > 1e-6]; x = V @ B7.T; r7 = len(B7); hand = np.r_[q.hb[idx] > 0, q.hb[S1] > 0 or float(free) == 0]; big = np.linalg.norm(x, axis=1) > 1e-6
    d = x[big] / np.linalg.norm(x[big], axis=1)[:, None]; d *= np.sign(d[np.arange(len(d)), (np.abs(d) > 1e-6).argmax(1)])[:, None]; line = np.unique(np.round(d, 6), axis=0); s1 = d[-1]; line = line[np.abs(line - s1).max(1) > 1e-4]; normals = {}; t = B7 @ p.f.sum(0)
    co = np.array(list(itertools.combinations(range(len(line)), r7 - 2)))
    for c in np.array_split(co, max(1, len(co) // 5000)):
        U, w, Vt = np.linalg.svd(np.concatenate([line[c], np.repeat(s1[None, None], len(c), 0)], 1)); nn = Vt[w[:, -1] > 1e-6, -1]; nn = nn * np.sign(nn[np.arange(len(nn)), (np.abs(nn) > 1e-5).argmax(1)])[:, None]
        for v in np.unique(np.round(nn, 5), axis=0): normals.setdefault(tuple((v + 0.).tolist()), None)
    n["charges u"] = len(normals); out = []; seen = {}
    qx, qQ = p.f @ B7.T, q.F["Q"]
    for v in normals:
        if time.time() - t0 > float(clock): n["CLOCK"] += 1; break
        if abs(np.array(v) @ t) < 1e-3: n["a new force"] += 1; continue
        c = qx @ np.array(v); a, b = C(np.round(c[qQ[0]], 2).tolist()), C((np.round(-c[qQ[1]], 2) + 0.).tolist())
        if (b - a).total() < 2: n["fewer than two pairs Q by u"] += 1; continue
        z = np.flatnonzero(np.abs(x @ np.array(v)) < 1e-3); h = z[hand[z]]; m = len(h)
        g = h[linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([x[h].T, np.zeros((r7, m))]), b_eq=np.zeros(r7), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs").x[m:] > .5] if m else h
        g = np.r_[g, z[~hand[z]]] if float(free) else g
        if len(x) - 1 not in g: n["the 28 is off"] += 1; continue
        if np.linalg.matrix_rank(x[g], tol=1e-6) < r7 - 1: n["another U(1) left"] += 1; continue
        if (np.abs(s.roots @ V[g].T).max(1) < 1e-6).sum() != 88: n["another force left"] += 1; continue
        on = tuple(int(i) for i in idx[[i for i in g if i < len(idx)]]); n["judged"] += 1
        if on not in seen: seen[on] = judge(q, list(on))
        k = seen[on]; val = O.join8(dict(zip(q.F, k[0], strict=True)), k[2], k[1]) if k[2] else (99, 0, 0, np.zeros(3)); out.append((round(val[0], 2), k, val[3].round(1).tolist(), f"m {val[1]:.0e} L {val[2]:.0e}", on, v)); n["miss below 1" if val[0] < 1 else "1 to 2" if val[0] < 2 else "above 2"] += 1
    import os
    import pickle
    pickle.dump(sorted(out, key=lambda o: o[0]), open(f"{os.environ.get('OUT4', '.')}/redo_{num}_{tag}.pkl", "wb"))
    print("## copy", num, "| hand of the 28", float(q.hb[S1]), "| neutral of hand 6, 0:", len(q.neutral), len(zero), "| lines", len(line), "| dimension", r7, "| hand 0 free" if float(free) else ("| hidden hands" if tag == "h" else "| hand 0 in D"), dict(n), round(time.time() - t0), "s")
    for o in sorted(out, key=lambda o: o[0])[:5]: print("   miss", o[0], "| (Q, u, d, L, e), half charges, light eights of SO(8), pairs not reached", o[1], "|", *o[2:4], "| on", len(o[4]), C(int(q.bsec[i, 2]) for i in o[4]), "| u", np.round(np.array(o[5]), 3).tolist())


def rules(num, order="3", clock="100"):
    """rules of one prime order for a string with hidden hands: scalars that respect it, D = 0 with those hands, 28 on, no other force; masses by every charge; forces (all sets, and with nothing left out for order 1)"""
    import os
    import pickle
    import time

    from scipy.optimize import linprog
    from sixth_susy_parity import coordinates
    t0 = time.time(); q = Point(num, False); p, s, N = q.p, q.s, int(order); h = np.load(f"{os.environ.get('OUT4', '.')}/hand_{num}.npy"); q.S = [i for i in q.S if h[i] == 1]; al = (p.lb == 0).all(1) & ~q.q8b.any(1) & (np.abs(p.b @ q.D4.T).max(1) < 1e-6) & (h == 1); idx = np.flatnonzero(al); n, out, seen = C(), [], set()
    base = np.vstack([p.S, q.H, q.D4]); X = np.vstack([p.f, p.b]); E_, f = coordinates(X, base)
    if N == 1: Q, co = np.zeros((len(X), 1), int), np.zeros((1, 1), int); N = 2
    else: G = q.K.kernel(f(base), len(E_), N); Q = f(X) @ G.T % N; co = np.array(list(itertools.product(range(N), repeat=len(G)))); co = co[co[np.arange(len(co)), np.argmax(co != 0, 1)] == 1]
    Qb = Q[len(p.f):]
    for c in co:
        if time.time() - t0 > float(clock): n["CLOCK"] += 1; break
        n["rules"] += 1
        if Qb[q.S[0]] @ c % N: n["the 28 breaks the rule"] += 1; continue
        on = idx[Qb[idx] @ c % N == 0]; V = np.vstack([p.b[on], p.b[q.S[0]] @ (np.eye(33) - q.PH)]); m = len(V); g = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([V.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs").x[m:] > .5
        if not g[-1]: n["the 28 is off"] += 1; continue
        if np.linalg.matrix_rank(V[g], tol=1e-6) < 7: n["a U(1) left"] += 1; continue
        if (np.abs(s.roots @ V[g].T).max(1) < 1e-6).sum() != 88: n["another force left"] += 1; continue
        on = tuple(on[g[:-1]].tolist()); n["points"] += 1
        if on in seen: continue
        seen.add(on); k = judge(q, list(on)); v = O.join8(dict(zip(q.F, k[0], strict=True)), k[2], k[1]) if k[2] else (99 if k[0][0] else 98, 0, 0, np.zeros(3)); out.append((round(v[0], 2), k, v[3].round(1).tolist(), "", on, c.tolist()))
    out.sort(key=lambda o: o[0]); pickle.dump(out, open(f"{os.environ.get('OUT4', '.')}/redo_{num}_r{order}.pkl", "wb")); print("## copy", num, "| order", order, "| fields", len(idx), dict(n), "| different", len(out), "| pairs Q left", dict(C(o[1][0][0] for o in out)), round(time.time() - t0), "s")
    for o in out[:3]: print("   miss", o[0], "| (Q, u, d, L, e), half charges, light eights of SO(8), pairs not reached", o[1], o[2], "| on", len(o[4]))


def tree(num, first="0", many="3", tag="h"):
    """the best sets of redo with every pair at its own least order: M x^n (n <= 4 fields; right labels with n - 1 picture changes); pairs of the untwisted part only take fields of hand 6, never their conjugates (those: one loop, 0.0023)"""
    import os
    import pickle

    from scipy.optimize import linear_sum_assignment
    q = Point(num, False); p, K = q.p, q.K; done = 0; seen = set()
    for val, k, _z, _m, on, _v in pickle.load(open(f"{os.environ.get('OUT4', '.')}/redo_{num}_{tag}.pkl", "rb"))[int(first):]:
        if (on, k) in seen: continue
        seen.add((on, k)); on = np.array(on); any_ = K.Orders(p.b[on], p.br[on]); hol = K.Orders(p.b[on], p.br[on]); h6 = on[q.hb[on] > 0]
        with np.errstate(over="ignore"):
            U = np.unique(np.c_[hol.left(p.b[h6]), p.br[h6] @ hol.q], axis=0) if len(h6) else np.zeros((0, 2), np.int64)
            hol.S = {1: U, 2: np.unique((U[:, None] + U[None]).reshape(-1, 2), axis=0) if len(U) else U}; hol.at = {n: collections.defaultdict(set) for n in (1, 2)}
            for n in (1, 2):
                for a, b in hol.S[n].tolist(): hol.at[n][a].add(b)
        table = {}
        for name, (a, b) in q.F.items():
            if not len(b): continue
            T = np.full((len(a), len(b)), 20.)
            for x, i in enumerate(a):
                for y, j in enumerate(b):
                    P, R = p.f[i] + p.f[j], p.fr[i] + p.fr[j]; n = any_.least(P, R); in_ = q.fsec[i, 2] == q.fsec[j, 2] == 0; m = hol.least(P, R) if in_ else n
                    T[x, y] = m if m < 9 else n + 10 if n < 9 else 20              # 10 + n: only with one loop
            i, j = linear_sum_assignment(T); table[name] = sorted(T[i, j].astype(int).tolist())
        res = []
        for x in (.3, .45, .6):
            heavy, low = {}, {}
            for name, o in table.items():
                heavy[name] = [n * np.log(1 / x) if n < 9 else (n - 10) * np.log(1 / x) + np.log(1 / .0023) for n in o if n < 20]; low[name] = sum(n == 20 for n in o)
            far = {name: max(low[name] - v, 0) for name, v in zip(q.F, k[0], strict=True) if name in low}; six = {name: heavy[name] + [6 * np.log(1 / x)] * far[name] for name in heavy}       # allowed by every charge but not up to four fields: six
            res.append((x, forces8(low, heavy, k[2], k[1]), forces8({name: low[name] - far[name] for name in low}, six, k[2], k[1])))
        print("copy", num, "| all orders", k, "miss", val, "| orders of the pairs (10 + n: loop; 20: none up to 4)", table, "| x; miss, 1/alpha with the 20 left to the condensate; the same with the allowed ones at six fields", [(x, round(m[0], 2), m[1].round(1).tolist(), round(m2[0], 2), m2[1].round(1).tolist()) for x, m, m2 in res], "| on", len(on), "hand 6:", len(h6)); done += 1
        if done == int(many): break


def forces8(low, heavy, n, loose, c=1.):
    z0 = O.A - O.SM * np.log(O.MS / O.MZ) / O.PI2 - sum((2 * O.WEYL[k] * sum(v) for k, v in heavy.items()), np.zeros(3)) / O.PI2; b8, u = 22 - 2 / 3 * n, 28.; w = sum((2 * O.WEYL[k] * v for k, v in low.items()), np.zeros(3))
    for _ in range(80):
        l = -np.log(c) + 3 * O.PI2 * u / b8; z = z0 - (w * min(l, np.log(O.MS / 1e2)) + np.array([.8 * loose, 0, 0]) * O.PI2 * u / (49 / 3 - loose / 3)) / O.PI2; u = (u + max(z.mean(), 5)) / 2
    return float(np.ptp(z) / 2), z


if __name__ == "__main__": {"tree": tree, "rules": rules, "show": show, "parity": parity, "redo": redo}[sys.argv[1]](*sys.argv[2:])
