# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-trio: third operations of order three on M65 that treat the three members of each trio of 15 alike (report build-trio.md)

A shift V3 may now act on the first E8 too (w), on the hidden E8 (x) and on the block of copy 2 (y), with (move = 1) or without (move = 0) the translation of the planes.
shifts : how many close, for each way of treating the two trios
count_ : net families, joins and 15s of every string of each way, all phases
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_trio.py <command>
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


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); dict(count=count_, strings=strings)[sys.argv[1]](*sys.argv[2:])
