#!/usr/bin/env python3
# ruff: noqa: B023, E402, E501, E701, E702, E731, E741, N803, N806
"""build-lock3: lines of order three of the string (9,5) (turn (1,2,3)/6, left E8 + E8 + D4 + A2) that also cut the hidden E6 to SU(3)^3 (report build-lock3.md)

C74 (environment): folder with build_turn123.py and build_line3.py of the branch build-excess.
classes          : classes of the line in the hidden E8 by what is left of E6
lines OUT        : every line that cuts E6 to SU(3)^3 (and, to compare, that leaves E6 whole): places with three families
rules IN         : forces, unpaired matter, D = 0, hidden index of each SU(3), check of the lock on every field
twins IN         : every line that leaves E6 whole, plus the piece of norm 2/3 that cuts it
tops IN          : first-order couplings of the places that pass, by content
vacuum PLACE [HOW]: strict count of the forces with only the neutral fields that keep the SU(3) of the three
relax PLACE      : the same, switching fields off one by one
proton PLACE ... : matter parity and first-order couplings that break the proton
parity PLACE     : every sign rule, and D = 0 with its even fields
wide PLACE       : the same with extra pairs of Q and u of any sign
eights PLACE ... : octets of the SU(3) of the three
scale PLACE ...  : where the SU(3) of the three binds
"""
import collections
import itertools
import os
import pathlib
import pickle
import sys
import time

import numpy as np

sys.path[:0] = [os.environ.get("C74", "."), str(pathlib.Path(__file__).resolve().parent), os.environ.get("PURE", ".")]
import build_turn123 as TT

TT.patch(); os.environ.update(THIRD="D4A2", MOTHER=",".join(map(str, TT.index(9, 5, 0, 3))))
import build_line3 as L
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching as match

C = collections.Counter
R8 = L.comp("E8")[0]
E6 = max(L.blocks(R8[abs(R8 @ L.VV[1] - np.round(R8 @ L.VV[1])) < 1e-6]), key=len); assert len(E6) == 72


def left(w):
    """what the line leaves of the hidden E6"""
    r = E6[abs(E6 @ w - np.round(E6 @ w)) < 1e-6]
    return "+".join(sorted(L.name(b)[0] for b in L.blocks(r))) if len(r) else "-"


def classes():
    O = L.classes(); t = [left(w) for w in O[1]]; W2, vw, ok = L.closing(O)
    print("classes of the line in each block", [len(o) for o in O], "; triples that close", int(ok.sum()))
    for k, n in C(t).most_common(): j = [i for i, z in enumerate(t) if z == k]; print("  E6 ->", k, ":", n, "classes; triples", int(ok[:, j].sum()), " index", j[:12])


def lines(out):
    O = L.classes(); t = [left(w) for w in O[1]]; full = L.classes
    for kind in ("SU(3)+SU(3)+SU(3)", "E6"):
        j = [i for i, z in enumerate(t) if z == kind]
        L.classes = lambda j=j: [O[0], [O[1][i] for i in j], O[2]]
        t0 = time.time(); p = f"{out}.{len(j)}"; L.count(p, limit="400"); r = [(o[0], j[o[1]], *o[2:]) for o in pickle.load(open(p, "rb"))]; L.classes = full
        pickle.dump(r, open(out + (".lock" if kind != "E6" else ".whole"), "wb")); print(kind, ": places with three families", len(r), "; strings", len({z[:4] for z in r}), round(time.time() - t0), "s", flush=True)


def lock(w):
    """a root c of the hidden E6 with w.c = -1/3 (mod 1): the lost root that the rule of the report asks for"""
    return E6[abs(E6 @ w + 1 / 3 - np.round(E6 @ w + 1 / 3)) < 1e-6][0]


def lost(o, O):
    """the visible root x that joins colour and weak force (colour 3, weak 2, Y = 5/6), with W.x = 1/3, and the test V.x whole"""
    col, k, Y = L.broken(O[0][o[0]])[o[4]]; r = R8[(np.round(6 * abs(R8 @ Y)) == 5)]; w = O[0][o[0]]
    assert abs(r @ L.VV[0] - np.round(r @ L.VV[0])).max() < 1e-6
    return r[abs(r @ w - 1 / 3 - np.round(r @ w - 1 / 3)) < 1e-6][0]


def rules(inp, show="1"):
    O = L.classes(); tot = C()
    for o in pickle.load(open(inp, "rb")):
        why, x = L.look(o, O); tot[why] += 1; ln = L.Line([O[0][o[0]], O[1][o[1]], O[2][o[2]]], L.ZZ[o[3]]); lab, X = ln.fields(); g = ln.gauge()
        col, k, Y = L.broken(O[0][o[0]])[o[4]]; pad = lambda v, n: np.r_[np.zeros(n), v, np.zeros(33 - n - len(v))]
        z = pad(lost(o, O), 0); f = X @ z; b = np.array([q[1] for q in lab]); text = ""
        if left(O[1][o[1]]) == "SU(3)+SU(3)+SU(3)": c = pad(lock(O[1][o[1]]), 12); bad = abs(f + X @ c - np.round(f + X @ c)) > 1e-6; text = f"| lock fails in {int(bad.sum())} fields"
        frac = abs(f - np.round(f)) > 1e-6; assert (frac == (b > 0)).all()
        idx = [(L.name(r)[0], *L.split(X, r)) for r in L.blocks(g) if abs(r[:, 12:24]).max() > .1 and L.name(r)[0] == "SU(3)" and np.linalg.matrix_rank(np.vstack([r[:, 12:24], E6]), tol=1e-6) == 6]
        print(o, why, "/".join(sorted(L.name(r)[0] for r in L.blocks(g))), "fields", len(X), "fractional", int(frac.sum()), text, "| SO(8)", x.get("force"), "D=0 values", x.get("values"), "left over", sorted(x["left"].items()) if "left" in x else "")
        if idx: print("     hidden SU(3): index (alone, in pairs); b = 9 - sum:", [(a, p, round(9 - a - p, 1)) for _, a, p in idx])
    print(dict(tot))


def twins(whole):
    """every line that leaves E6 whole, plus the piece of norm 2/3 that cuts E6: same net families in the same place?"""
    O = L.classes(); w0 = next(w for w in O[1] if left(w) == "SU(3)+SU(3)+SU(3)"); s = np.linalg.svd(E6)[2][:6]; piece = w0 @ s.T @ s
    n, m = np.round(E6 @ piece * 3).astype(int), C()
    print("piece in E6: norm", round(float(piece @ piece), 4), "V.piece", round(float(piece @ L.VV[1]), 6), "phases x3 of the 72 roots", dict(C((n % 3).tolist()))); bad = []
    for o in pickle.load(open(whole, "rb")):
        net = []
        for add in (0, 1):
            X = L.Line([O[0][o[0]], O[1][o[1]] + add * piece, O[2][o[2]]], L.ZZ[o[3]]).fields()[1]; col, k, Y = L.broken(O[0][o[0]])[o[4]]
            q = np.round(np.c_[X[:, :12] @ col.T, X[:, :12] @ k, 6 * X[:, :12] @ Y], 3)
            if not add: v = R8[np.round(6 * abs(R8 @ Y)) == 5]; sep = "the line alone separates" if (abs(v @ L.VV[0] - np.round(v @ L.VV[0])) < 1e-6).all() else "the turn also separates (V.x not whole)"
            net.append(tuple(int((q == v).all(1).sum() - (q == (v[1], v[0], v[2], -v[3])).all(1).sum()) for v in L.KINDS.values()))
        m[sep, net[0] == net[1]] += 1; bad.append((o, net)) if net[0] != net[1] else None
    print("twins with the same families:", dict(m), "| first differences (Q, u, d, L, e):", bad[:3])


def three(o, O):
    """the three SU(3) of the hidden E6 (simple roots in the 33 coordinates), and the six roots of the SU(3) that turns the three together, with the hands that leave a singlet in the neutral fields"""
    w = O[1][o[1]]; T = [np.hstack([np.zeros((6, 12)), b, np.zeros((6, 9))]) for b in L.blocks(E6[abs(E6 @ w - np.round(E6 @ w)) < 1e-6])]; return T, [L.simple(t) for t in T]


def together(S, X, f):
    """roots of the SU(3) of the three: of the four relative hands, the one under which every neutral field has whole triality, i.e. f = triality / 3 for every field"""
    best = []
    for a in (0, 1):
        for b in (0, 1):
            d = S[0] + S[1][::1 - 2 * a] + S[2][::1 - 2 * b]; t = np.round(X @ d.T).astype(int); t = (t[:, 0] - t[:, 1]) % 3
            for s in (1, -1):
                if (abs(f - s * t / 3 - np.round(f - s * t / 3)) < 1e-6).all(): best.append((np.vstack([d, d.sum(0)]), a, b, s))
    assert len(best) == 1, len(best); return best[0][0]


def vacuum(o, how="diag singlet all"):
    """strict count of the forces with the neutral fields that keep the SU(3) of the three (diag), each SU(3) by itself (singlet), or all of them on (all: nothing left of the lock)"""
    import build_count74 as B
    O = L.classes(); s = B.String(o); T, S = three(s.o, O); f = s.X @ np.r_[lost(s.o, O), np.zeros(21)]; d = together(S, s.X, f); g = s.x["g"]
    print("string", s.o, "| electric fraction = triality / 3 of the SU(3) of the three in all", len(s.X), "fields; neutral", len(s.A))
    for h in how.split():
        r = {"diag": d, "singlet": np.vstack(S), "all": np.zeros((1, 33))}[h]; E = s.A[(abs(s.X[s.A] @ r.T) < 1e-6).all(1)]
        if L.flat(s.X[E], s.t) is None: print(" ", h, ": fields", len(E), ": D = 0 impossible"); continue
        s.set(E); ours = (abs(g @ np.vstack([s.x["sm"], r]).T) > 1e-6).any(1); own = np.linalg.matrix_rank(g, tol=1e-6); keep = g[(abs(g @ s.X[s.N].T) < 1e-6).all(1)]
        print(" ", h, ": fields", len(E), "on", len(s.N), "rank", len(s.B), "| forces that no field on breaks:", sorted(L.name(b)[0] for b in L.blocks(keep)), "of rank", own, "| bosons with our charges or triality that stay whole", int((ours & (abs(g @ s.X[s.N].T) < 1e-6).all(1)).sum()))
        c = B.content(s); B.tell(*c); B.score(*c[:3]); B.free(*c[:3])
        if h == "all": continue
        # triplets of the SU(3) that locks: pairs by number of fields, weights +-(1, 0) of the three together
        for nm, q in (("the three together", d[:2]),) if h == "diag" else [(f"SU(3) number {i + 1}", z) for i, z in enumerate(S)]:
            t = np.round(s.X @ q.T).astype(int); I, J = np.flatnonzero((t == (1, 0)).all(1)), np.flatnonzero((t == (-1, 0)).all(1))
            n = np.array([[s.find(i, j)[0] if s.paid(i, j) else 99 for j in J] for i in I]); z = [0, *[int((match(csr_matrix(n <= k), "column") >= 0).sum()) for k in (1, 2, 3, 4)], int((match(csr_matrix(np.array([[s.paid(i, j) for j in J] for i in I])), "column") >= 0).sum())]
            print("     ", nm, ": weights (1,0)", len(I), "and", len(J), "; pairs with a mass at 1, 2, 3, 4, more fields", np.diff(z).tolist(), "; never", min(len(I), len(J)) - z[-1], flush=True)


def tops(inp):
    """first-order couplings of the places that pass, by content"""
    O, seen = L.classes(), {}
    for o in pickle.load(open(inp, "rb")):
        why, x = L.look(o, O)
        if why != "PASS": continue
        r = L.judge(x); seen.setdefault((len(x["X"]), tuple(r["tops"]), r["down"], r["udd"], r["lle"], tuple(sorted(r["kinds"].items())), tuple(r["light"].items())), []).append(o)
    for k, v in seen.items(): print("fields", k[0], "| Q u H by Higgs", k[1], "| d", k[2], "u d d", k[3], "L L e", k[4], "| extra pairs", sum(n for _, n in k[5]), "| without a mass", k[6], "|", v)


def relax(o, secs="50"):
    """fields that keep the SU(3) of the three, switched off one by one as in build_count74.py relax; least miss with every triplet of that SU(3) still heavy"""
    import build_count74 as B
    s = B.String(o); d = together(three(s.o, L.classes())[1], s.X, s.X @ np.r_[lost(s.o, L.classes()), np.zeros(21)]); t0, best, kept, step = time.time(), (99,), set(), 0; s.set(s.A[(abs(s.X[s.A] @ d.T) < 1e-6).all(1)])
    while True:
        r = B.content(s, 3); m = B.score(*r[:3], show=False); step += 1
        if m[0] < best[0]: best = (m[0], m[1], len(s.N), len(s.B), r, s.N.tolist())
        hit = C()
        for k, (I, J) in B.kinds(s.c, s.w, s.y).items():
            if k[0] == "1": continue
            for i in I:
                for j in J:
                    n, z = s.find(i, j, most=3)
                    if n <= 2: hit.update({v: 3 - n for v in set(z)})
        z = [v for v, _ in sorted(hit.items(), key=lambda q: (-q[1], q[0])) if v not in kept]; old = s.N
        if not z or time.time() - t0 > float(secs): print("string", s.o, "stopped:", "clock" if z else "nothing more to switch off", "after", step, "steps, on", len(s.N)); break
        for v in z:
            rest = np.array([q for q in old if q != v])
            if L.flat(s.X[rest], s.t) is not None: s.set(rest); break
            kept.add(v)
        else: print("string", s.o, "D = 0 needs all the rest; steps", step); break
    print("   best: miss", round(best[0], 2), "x", best[1], "on", best[2], "rank", best[3], "fields", best[5]); s.set(np.array(best[5])); r = B.content(s); B.tell(*r); B.score(*r[:3])


def proton(*places):
    """with every field that keeps the joint SU(3) on: is there a matter parity (Q, u odd, the Higgs of the top even, those fields even), and which couplings among Q, u, d, L, e and triplets appear with no neutral field"""
    import build_count74 as B
    from build_fewloose import solve
    for o in places:
        s = B.String(o); O = L.classes(); d = together(three(s.o, O)[1], s.X, s.X @ np.r_[lost(s.o, O), np.zeros(21)]); s.set(s.A[(abs(s.X[s.A] @ d.T) < 1e-6).all(1)]); Z = L.integers(s.X)
        at = lambda z, w, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))]
        W = [(1, 0), (-1, 1), (0, -1)]; ng = lambda z: (-z[0], -z[1]); Q = [i for z in W for w in (1, -1) for i in at(z, w, 1)]; u = [i for z in W for i in at(ng(z), 0, -4)]
        top = {h for h in at((0, 0), -1, 3) for q in at((1, 0), 1, 1) for v in at((-1, 0), 0, -4) if s.h[[q, v, h]].sum() == 0 and s.good([q, v, h])}
        got = Z.shape[1]; print("string", s.o, "Higgs of the first-order tops", [(h, int(s.sec[h][0])) for h in sorted(top)])
        for nm, H in [("all", sorted(top))] + [(str(h), [h]) for h in sorted(top)]:
            r = solve([*Z[Q], *Z[u], *Z[H], *Z[s.N]], [1] * len(Q + u) + [0] * (len(H) + len(s.N)), 2)
            if r is None: print("   Higgs", nm, ": no sign rule with all these fields on"); continue
            x, k = r; net = lambda P, a, b: int(sum(P[a]) - sum(P[b])); c = C()
            for z in itertools.islice(itertools.product((0, 1), repeat=len(k)), 4096): P = Z @ ((x + (np.array(z, int) @ k if len(k) else 0)) % 2) % 2; c[net(P, at((-1, 0), 0, 2), at((1, 0), 0, -2)), net(P, at((0, 0), 1, -3), at((0, 0), -1, 3)), net(P, at((0, 0), 0, 6), at((0, 0), 0, -6))] += 1
            print("   Higgs", nm, ": rules", 2**len(k), "of", got, "charges; net odd (d, L, e)", dict(c.most_common(4)))
        F = {"Q1": at((1, 0), 1, 1), "Q2": at((-1, 1), -1, 1), "u1": at((-1, 0), 0, -4), "u2": at((1, -1), 0, -4), "d1": at((-1, 0), 0, 2), "d2": at((1, -1), 0, 2), "d3": at((0, 1), 0, 2), "D3": at((0, -1), 0, -2), "D1": at((1, 0), 0, -2), "L": at((0, 0), -1, -3), "e": at((0, 0), 0, 6), "Q3": at((0, -1), 1, 1)}
        z3 = lambda *n: [z for z in itertools.product(*[F[i] for i in n]) if not s.h[list(z)].sum() and s.good(z)]
        print("   first order: u d d", len(z3("u1", "d2", "d3")), "Q L d", len(z3("Q1", "L", "d1")), "Q Q D", len(z3("Q1", "Q2", "D3")), "u e D", len(z3("u1", "e", "D1")), "u u d e", len(z3("u1", "u2", "d3", "e")), "Q Q Q L", len(z3("Q1", "Q2", "Q3", "L")), flush=True)


def scale(*places):
    """where the joint SU(3) binds (one loop): level three, so 1/alpha starts at three times 1/alpha of the string; its triplets weigh x^n; b = 9 above the superpartners, 11 below"""
    import math

    import build_count74 as B
    for o in places:
        s = B.String(o); O = L.classes(); d = together(three(s.o, O)[1], s.X, s.X @ np.r_[lost(s.o, O), np.zeros(21)]); s.set(s.A[(abs(s.X[s.A] @ d.T) < 1e-6).all(1)]); r = B.content(s)
        import build_pureworld as PW
        t = np.round(s.X @ d[:2].T).astype(int); I, J = np.flatnonzero((t == (1, 0)).all(1)), np.flatnonzero((t == (-1, 0)).all(1)); n = np.array([[s.find(i, j)[0] if s.paid(i, j) else 99 for j in J] for i in I]); z = np.diff([0, *[int((match(csr_matrix(n <= k), "column") >= 0).sum()) for k in (1, 2, 3, 4)], len(I)]) @ np.arange(1, 6)
        for x in (.1, .3):
            for y in (14., 18., 22.):
                m = PW.brake(y, 1.) * x**(r[2] / 6); M = PW.string(y); T = math.log(M / m); a = 3 * y - 9 * T / 2 / math.pi
                f = lambda a: m * math.exp(-2 * math.pi * a / 11) if a > 0 else float("nan")
                print("string", s.o, "x", x, "1/alpha", y, "string", f"{M:.0e}", "superpartners", f"{m:.0e}", "GeV | joint SU(3): 1/alpha there", round(a, 1), "without triplets,", round(a + z * -math.log(x) / 2 / math.pi, 1), "with them; binds at", f"{f(a):.0e}", "and", f"{f(a + z * -math.log(x) / 2 / math.pi):.0e}", "GeV", flush=True)


def parity(o):
    """every sign rule with Q, u odd and the Higgs of a first-order top even: three odd d, L, e?  D = 0 with the even fields that keep the joint SU(3)?  which even sets are the largest"""
    import build_count74 as B
    from build_fewloose import solve
    s = B.String(o); O = L.classes(); d = together(three(s.o, O)[1], s.X, s.X @ np.r_[lost(s.o, O), np.zeros(21)]); E = s.A[(abs(s.X[s.A] @ d.T) < 1e-6).all(1)]; Z = L.integers(s.X)
    at = lambda z, w, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))]
    W = [(1, 0), (-1, 1), (0, -1)]; ng = lambda z: (-z[0], -z[1]); Q = [i for z in W for w in (1, -1) for i in at(z, w, 1)]; u = [i for z in W for i in at(ng(z), 0, -4)]
    top = {h for h in at((0, 0), -1, 3) for q in at((1, 0), 1, 1) for v in at((-1, 0), 0, -4) if s.h[[q, v, h]].sum() == 0 and s.good([q, v, h])}; net = lambda P, a, b: int(sum(P[a]) - sum(P[b]))
    for h in sorted(top):
        r = solve([*Z[Q], *Z[u], Z[h]], [1] * len(Q + u) + [0], 2)
        if r is None: print("Higgs", h, ": Q, u odd and that Higgs even: impossible"); continue
        x, k = r; c, sets = C(), C()
        for z in itertools.islice(itertools.product((0, 1), repeat=len(k)), 16384):
            P = Z @ ((x + np.array(z, int) @ k) % 2) % 2; ok = net(P, at((-1, 0), 0, 2), at((1, 0), 0, -2)) == net(P, at((0, 0), 1, -3), at((0, 0), -1, 3)) == net(P, at((0, 0), 0, 6), at((0, 0), 0, -6)) == 3; c["three odd d, L, e" if ok else "not three"] += 1
            if ok: sets[tuple(int(i) for i in E if not P[i])] += 1
        good = [e for e in sets if len(e) and L.flat(s.X[list(e)], s.t) is not None]; print("string", s.o, "Higgs", h, "sector", int(s.sec[h][0]), "| rules", 2**len(k), dict(c), "| even sets", len(sets), "sizes", dict(C(len(e) for e in sets)), "| with D = 0", len(good), [len(e) for e in good][:6], flush=True)
        if h != min(top): continue                                             # the even sets are the same for the other Higgs
        for e in good:
            s.set(np.array(e)); r = B.content(s, 3); m = B.score(*r[:3], show=False); t = np.round(s.X @ d[:2].T).astype(int); I, J = np.flatnonzero((t == (1, 0)).all(1)), np.flatnonzero((t == (-1, 0)).all(1))
            pay = int((match(csr_matrix(np.array([[s.paid(i, j) for j in J] for i in I])), "column") >= 0).sum())
            print("   even", len(e), "on", len(s.N), "rank", len(s.B), "| extra U(1) or rank left", 22 - 4 - 4 - 2 - len(s.B), "| pairs of ours that charges leave massless (one is the Higgs)", sum(r[1].values()), "| triplets of the joint SU(3) with a mass", pay, "of", len(I), "| miss", round(m[0], 1), "x", m[1], flush=True)


def eights(*places):
    """octets of the joint SU(3) in the neutral fields: how many can have a mass"""
    import build_count74 as B
    for o in places:
        s = B.String(o); O = L.classes(); d = together(three(s.o, O)[1], s.X, s.X @ np.r_[lost(s.o, O), np.zeros(21)]); s.set(s.A[(abs(s.X[s.A] @ d.T) < 1e-6).all(1)]); t = np.round(s.X @ d[:2].T).astype(int); I, J = np.flatnonzero((t == (1, 1)).all(1)), np.flatnonzero((t == (-1, -1)).all(1))
        n = np.array([[s.find(i, j)[0] if s.paid(i, j) else 99 for j in J] for i in I]); g = s.x["g"]; r = np.round(g @ d[:2].T).astype(int); eaten = int((r == (1, 1)).all(1).sum()); print("string", s.o, "weights (1,1)", len(I), "(-1,-1)", len(J), "| bosons with that weight, eaten:", eaten, "| pairs with a mass at 1, 2, 3, 4 fields, or some:", [int((match(csr_matrix(n <= k), "column") >= 0).sum()) for k in (1, 2, 3, 4)], int((match(csr_matrix(np.array([[s.paid(i, j) for j in J] for i in I])), "column") >= 0).sum()), flush=True)


def wide(o):
    """as parity, but only the net families must be odd (extra pairs of Q and u may be even): every sign rule that leaves our forces, SO(8) and the joint SU(3) alone (added in the pass build-six2)"""
    import build_count74 as B
    from build_fewloose import solve
    s = B.String(o); O = L.classes(); d = together(three(s.o, O)[1], s.X, s.X @ np.r_[lost(s.o, O), np.zeros(21)]); g = s.x["g"]; z = s.x["sm"][:3]; ours = g[abs(g - g @ np.linalg.pinv(z) @ z).max(1) < 1e-6]; keep = np.vstack([s.root, ours, d]); Z = L.integers(np.vstack([s.X, keep])); R, Z = Z[len(s.X):], Z[:len(s.X)]; E = s.A[(abs(s.X[s.A] @ d.T) < 1e-6).all(1)]
    at = lambda z, w, y: [int(i) for i in np.flatnonzero((s.c == z).all(1) & (s.w == w) & (abs(s.y - y) < .01))]; o0 = (0, 0); groups = [(at((1, 0), 1, 1), at((-1, 0), -1, -1)), (at((-1, 0), 0, -4), at((1, 0), 0, 4)), (at((-1, 0), 0, 2), at((1, 0), 0, -2)), (at(o0, 1, -3), at(o0, -1, 3)), (at(o0, 0, 6), at(o0, 0, -6))]
    top = [(q, u, h) for q in groups[0][0] for u in groups[1][0] for h in at(o0, -1, 3) if s.h[[q, u, h]].sum() == 0 and s.good([q, u, h])]; x, k = solve(R, [0] * len(R), 2); n, sets, tot = 2**len(k), {}, 0; assert not x.any() and n < 2**21, n
    for part in range(0, n, 2**13):
        K = (np.arange(part, min(n, part + 2**13))[:, None] >> np.arange(len(k))) & 1; P = (Z @ ((K @ k) % 2).T) % 2; ok = np.all([P[a].sum(0) - P[b].sum(0) == 3 for a, b in groups], 0); up = np.any([(P[q] == 1) & (P[u] == 1) & (P[h] == 0) for q, u, h in top], 0); tot += int(ok.sum())
        for j in np.flatnonzero(ok & up): sets.setdefault(tuple(int(i) for i in E if not P[i, j]), P[:, j])
    good = [e for e in sets if len(e) and L.flat(s.X[list(e)], s.t) is not None]; print("string", s.o, "sign rules", n, "| three net odd families", tot, "| even sets with a first-order top", len(sets), "| with D = 0", len(good), flush=True)
    for e in sorted(good, key=len, reverse=True)[:3]:
        s.set(np.array(e)); r = B.content(s, 3); m = B.score(*r[:3], show=False); t = np.round(s.X @ d[:2].T).astype(int); I, J = np.flatnonzero((t == (1, 0)).all(1)), np.flatnonzero((t == (-1, 0)).all(1)); pay = int((match(csr_matrix(np.array([[s.paid(i, j) for j in J] for i in I])), "column") >= 0).sum())
        print("   even", len(e), "on", len(s.N), "rank", len(s.B), "of 12 | pairs of ours without a mass (one is the Higgs)", sum(r[1].values()), "| triplets with a mass", pay, "of", len(I), "| miss", round(m[0], 1), flush=True)


if __name__ == "__main__": {"classes": classes, "lines": lines, "rules": rules, "twins": twins, "vacuum": vacuum, "tops": tops, "relax": relax, "proton": proton, "scale": scale, "parity": parity, "eights": eights, "wide": wide}[sys.argv[1]](*sys.argv[2:])
