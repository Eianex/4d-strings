# ruff: noqa: E402, E501, E701, E702, E731, E741
"""build-one4: one step W (-1)^F on the strings 'six over two' of build_six2.py: turn (1,2,3)/6, left E8 + E8 + D4 + A2  (R18263-R18269, R18300-R18309)

The machine is build_nolock.py (branch opus-5.5-high/build-nosusytop) with another left lattice and another right turn.  Folder with build_nolock.py and build_nolock_hand.py in NOLOCK if they are not beside this file.
content              : extra pairs that make the three forces meet at the string without superpartners
check PLACE, scan PLACE SECONDS [PART PARTS] : control, and the complete list of divisions of one string (mother in M as in build_six2.py; files in OUT4)
exam PLACE, point PLACE NUM : the survivors by content; rules of order three with the condensate of SU(8)
whole10 PLACE        : divisions that keep SO(10) or SU(5) whole, counted only
window, lock28 PLACE NUM, own PLACE NUM : pairs weighed by the condensate of SO(8), scalar 28 on: by hand, with rules of order three, with the exact charge of the axion
doors                : sectors and norms of the left vectors where a tachyon can live
"""
import collections
import itertools
import os
import pathlib
import sys
import time

import numpy as np

sys.path[:0] = [str(pathlib.Path(__file__).resolve().parent), os.environ.get("NOLOCK", ".")]
os.environ.setdefault("C74", str(pathlib.Path(__file__).resolve().parent))
import build_six2 as Z  # brings the turn of build_turn123.py and the line of order two
import build_turn123 as TT

C, L = collections.Counter, Z.L


def rights():
    """as rights() of build_ten.py for the turn (1,2,3)/6 of D4 + A2: {(a, alpha): massless [(kind, class, phase of g, phase of s, label)]} and tachyons [(class, phase, phase, norm of the left vector)]"""
    x4, x2 = TT.comp("D4")[1].sum(0) / 6, TT.comp("A2")[1].sum(0) / 3; x, v, f = np.r_[x4, x2], TT.S_, np.array([1., 0, 0, 0])
    S = np.zeros((6, 7)); S[:4, :4], S[4:, 4:] = TT.SIMPLE["D4"], TT.SIMPLE["A2"]
    N = np.array(list(itertools.product(range(-3, 4), repeat=4)), float); bos = N[N.sum(1) % 2 == 1]; N = N + .5; fer = N[N.sum(1) % 2 == 0]; out, tach = {}, {}
    for a, al in itertools.product(range(6), (0, 1)):
        aa = a if a < 4 else a - 6; A, T = [], []
        K = [(3 * g4 + g2, np.r_[p, q]) for g4 in range(4) for g2 in range(3) for p in TT.near("D4", g4, aa * x4, 1.) for q in TT.near("A2", g2, aa * x2, 1.)]
        for kind, R in (("b", bos), ("f", fer)):
            r = R + aa * v + al * f; r = r[(r * r).sum(1) < 1.001]
            for y, (c, k) in itertools.product(r, K):
                e = float(k @ k + y @ y)
                if e > 1.001: continue
                q = c, -k @ x - y @ v + aa / 2 * (x @ x + v @ v), -y @ f + al / 2; lab = tuple(np.round(6 * np.r_[S @ k, y[1:]]).astype(int).tolist()); h = y[0]
                if e < .999: T.append((*q, round(1 + e, 6)))
                elif kind == "b" and abs(h) < .01: A.append(("s", *q, lab))
                elif kind == "b":
                    if h > 0: A.append(("v", *q, lab))
                elif h < 0: A.append(("f", *q, lab))
        out[a, al], tach[a, al] = A, T
    return out, tach


def doors():
    out, tach = rights()
    for (a, c), T in tach.items(): print("sector", a, "with s" if c else "without s", "| massless", dict(C(x[0] for x in out[a, c])), "| doors (class of D4, class of A2, norm): states", {(k[0] // 3, k[0] % 3, k[1]): n for k, n in sorted(C((x[0], x[3]) for x in T).items())})


def machine():
    """build_nolock.py with our lattice, our right turn and our strings"""
    import types

    import build_noexo_pairs as BP
    import build_nolock as K
    import nosusy_e6_engine as NE
    K.E.comp, K.E.lattice = NE.comp, NE.lattice; BP.E.comp, BP.E.lattice = NE.comp, NE.lattice
    K.TYPES, K.RT = ("E8", "E8", "D4A2"), rights(); K.L = types.SimpleNamespace(star=[((0, 0, j), j) for j in range(12)], off=[0, 12, 24, 33]); K.OFF = K.L.off
    r = [NE.comp(q)[0] for q in K.TYPES]; R = np.zeros((sum(map(len, r)), 33)); n = 0
    for i, q in enumerate(r): R[n:n + len(q), K.OFF[i]:K.OFF[i + 1]] = q; n += len(q)
    K.B.R = R; K.B.where = lambda x: 1 + int(np.abs(x[:, :12]).max() < 1e-6) + int(np.abs(x[:, :24]).max() < 1e-6)
    # vectors of the blocks used to tell two shifts apart: roots, and for D4 + A2 the shortest vectors of the other classes too
    low = {"E8": [(0, NE.comp("E8")[0])], "D4A2": [(0, NE.comp("D4A2")[0])] + [(g, x[(x * x).sum(1) < (x * x).sum(1).min() + 1e-6]) for g in range(1, 12) for x in [NE.lattice("D4A2", g)]]}

    class Mother(K.Mother):
        def __init__(self, o):
            O = L.classes(); o = tuple(map(int, o.split(","))) if isinstance(o, str) else o; self.row = self.V = o
            self.vb, self.wb = list(L.VV), [O[0][o[0]], O[1][o[1]], O[2][o[2]]]; self.v, self.W, self.z = np.concatenate(self.vb), np.concatenate(self.wb), L.ZZ[o[3]]; self.V2, self.W2, self.VW = self.v @ self.v, self.W @ self.W, self.v @ self.W; self.memo = {}

        def steps(self):
            out, rng = [], np.random.default_rng(5)
            for t, v, w in zip(K.TYPES, self.vb, self.wb, strict=True):
                s = NE.comp(t)[1]; k = len(s); X = np.stack(np.meshgrid(*[np.arange(2)] * k, indexing="ij"), -1).reshape(-1, k) @ s / 2; f = np.zeros(len(X), np.int64)
                for _, r in low[t]:
                    h = rng.integers(1, 2**61, size=(12, 4, 4), dtype=np.int64); f = f + h[np.round(12 * (r @ v)).astype(int)[None] % 12, np.round(4 * (r @ w)).astype(int)[None] % 4, np.round(4 * (X @ r.T)).astype(int) % 4].sum(1)
                _, i = np.unique(f, return_index=True); out.append(X[np.sort(i)])
            return out

    def tachyon(self):
        for a in (2, 0):
            for b in (0, 1):
                memo = {}
                for cl, g, h, top in {(z[0], round(z[1] % 1, 6), round(z[2] % 1, 6), z[3]) for z in K.RT[1][a, 1]}:
                    if (cl, top) not in memo: memo[cl, top] = self.join(a, b, 1, cl, top, False)[1]
                    q = memo[cl, top]
                    if len(q) and K.whole(self.phases(a, b, 1, q, g, h)).all(1).any(): return a, b
        return None
    K.Mother = Mother; K.NoSusy.tachyon = tachyon; return K


def check(o, *d):
    """without s: the chiral fields of the supersymmetric string; with a few d: anomalies"""
    K = machine(); M = K.Mother(o); s = K.NoSusy(M, [np.zeros(12), np.zeros(12), np.zeros(9)]).spectrum(False); X = Z.L.Line(M.wb, M.z).fields()[1]
    count = lambda x: C(map(tuple, np.round(72 * x).astype(int).tolist())); a = count(s.out["f"][0]); a.subtract(count(s.roots)); a = +a; b = count(X); print("place", o, "fermions without s", len(s.out["f"][0]), "scalars", len(s.out["s"][0]), "vectors", len(s.out["v"][0]), "| fields of the supersymmetric program", len(X), "same charges (hands turned together):", a == C({tuple(-v for v in k): n for k, n in b.items()}), "| groups", [(n, w) for n, _, w in s.G], "| steps per block", [len(x) for x in M.steps()])
    n = 0
    for d in itertools.product(*M.steps()):
        q = K.NoSusy(M, d)
        if q.closes and np.random.default_rng(n).random() < .1:
            q.spectrum(); print("   anomaly", [round(v, 6) for v in K.anomaly(q)], {k: len(v[0]) for k, v in q.out.items()}, "extra vectors", q.extra)
        n += q.closes
        if n > 60: break


def scan(o, seconds="100", part="0", parts="1"):
    """every division of order two (up to equal counts of phases), filters in order"""
    import pickle
    K = machine(); M = K.Mother(o); n, t0, good, fam = C(), time.time(), [], C(); ds = [d for d in itertools.product(*M.steps()) if K.NoSusy(M, d).closes]
    for d in ds[int(part)::int(parts)]:
        for e in itertools.product((0, 1), repeat=2):
            if time.time() - t0 > float(seconds): n["CLOCK"] += 1; break
            s = K.NoSusy(M, d, *e); t = s.tachyon(); n["strings"] += 1
            if t is not None: n["tachyon first in", t] += 1; continue
            if s.gravitino(): n["superpartners come back"] += 1; continue
            n["no tachyon, no gravitino"] += 1; R = K.readings(s.spectrum())
            for f in {tuple(int(np.sign(v[3][0]) * q) for q in v[3]) for v in R}: fam[f] += 1
            three = [v for v in R if len(set(v[3])) == 1 and abs(v[3][0]) == 3]
            if not R: n["no place for our forces"] += 1
            if not three: continue
            lk = K.lock(s, R[three[0]][2]); n["three families"] += 1; n["three families, lock", tuple(lk)] += 1; good.append((M.row, d, e, three, lk))
    pickle.dump(good, open(f"{os.environ.get('OUT4', '.')}/good_{'_'.join(map(str, Z.M0))}_{o.replace(',', '_')}_{part}.pkl", "wb")); print("mother", Z.M0, "place", o, "closing d", len(ds), "part", part, "of", parts, "|", dict(n), "| nets", fam.most_common(5), "|", round(time.time() - t0), "s", flush=True)


def whole10(o, seconds="55", part="0", parts="1"):
    """the divisions that scan leaves out (colour and weak force inside one factor of the first E8): net number of 16 of SO(10), or of 10 of SU(5), among the fermions; the same in scalars; adjoint scalars"""
    K = machine(); M = K.Mother(o); t0 = time.time(); n, net = C(), C()
    for d in [d for d in itertools.product(*M.steps()) if K.NoSusy(M, d).closes][int(part)::int(parts)]:
        for e in itertools.product((0, 1), repeat=2):
            if time.time() - t0 > float(seconds): n["CLOCK"] += 1; break
            s = K.NoSusy(M, d, *e)
            if s.tachyon() is not None or s.gravitino(): continue
            sp = s.spectrum()
            if K.readings(sp): continue
            n["divisions"] += 1; big = [(a, r) for a, r, w in sp.G if a in ("A4", "D5") and w == 1 and np.abs(r[:, 12:]).max() < 1e-6]
            if not big: n["first E8 left with", "+".join(sorted(f"{a}@{w}" for a, r, w in sp.G if np.abs(r[:, 12:]).max() < 1e-6))] += 1
            for a, r in big:
                top = 5 / 4 if a == "D5" else 6 / 5; Pr = np.linalg.pinv(r) @ r; cnt = {}
                for k in "fs":
                    p = -sp.out[k][0]; q = p @ Pr; hi = q[(np.abs((q * q).sum(1) - top) < 1e-6) & ((q @ r.T) > -1e-6).all(1)]
                    cnt[k] = C(tuple(np.round(v, 4) + 0.) for v in hi); cnt[k, "adj"] = int((np.abs((q * q).sum(1) - 2) < 1e-6).sum())
                ways = sorted(set(cnt["f"]) | set(cnt["s"])); f = [cnt["f"][v] for v in ways]; b = [cnt["s"][v] for v in ways]
                n[a, "adjoint scalars" if cnt["s", "adj"] else "no adjoint scalar"] += 1; net[a, abs(f[0] - (f[1] if len(f) > 1 else 0)) if f else 0, "scalars", tuple(b)] += 1
    print("mother", Z.M0, "place", o, "part", part, "of", parts, dict(n), "| net number", {a: dict(sorted(sum((C({k[1]: v}) for k, v in net.items() if k[0] == a), C()).items())) for a in ("D5", "A4")}, "| with three, scalars (16, opposite)", {k: v for k, v in net.items() if k[1] == 3}, round(time.time() - t0), "s", flush=True)


def exam(o, part="0", show="12"):
    """survivors of scan with the lock, contents counted once, filters in order: eights blind to the weak force, 28 among the fermions, one heavy quark for each Higgs at first order, pairs of Q"""
    import pickle
    K = machine(); M = K.Mother(o); n, seen = C(), {}
    for num, (_, d, e, three, lk) in enumerate(pickle.load(open(f"{os.environ.get('OUT4', '.')}/good_{'_'.join(map(str, Z.M0))}_{o.replace(',', '_')}_{part}.pkl", "rb"))):
        if not lk: continue
        s = K.NoSusy(M, d, *e).spectrum(); R = K.readings(s)
        for w, v in enumerate(three):
            n["places"] += 1; p = K.Place(s, R[v]); m = K.eights(s, p.g * p.f); tie = next(r for q, r, x in s.G if f"{q}@{x}" == lk[0]); H = np.abs(p.f @ tie.T).max(1) > 1e-6; weak = int((H & (p.lf[:, [1, 2, 3]].any(1)) & (np.abs(p.f @ p.S[3]) > 1e-6)).sum()); col = int((H & (np.abs(p.f @ p.S[:2].T).max(1) > 1e-6)).sum())
            if weak: n["eights feel the weak force"] += 1; continue
            t = p.tops(); on, left, u1, _ = p.flat(); net = None if m is None else m["28"] - m["28b"]; ok = bool(t[1]) and max(t[1]) == 1
            n["28 net in the fermions" if net else "no net 28" if m is not None else "no whole SU(8)"] += 1; n["one heavy quark for each Higgs" if ok else "no top" if not t[1] else "two equal tops"] += 1; n["pairs of Q", min(p.n["Q"], p.n["~Q"])] += 1
            key = (-min(p.n["Q"], p.n["~Q"]), not ok, abs(net) if net is not None else 9, "+".join(sorted(f"{a}@{b}" for a, _, b in s.G)), "tied by", lk[0], "coloured eights", col, str(m), str(p.n), "scalars", str({q: len(z) for q, z in p.B.items()}), "tops", str(t[1]), f"neutral scalars with D = 0 {len(on)} visible roots left {left} U(1) left {u1}", "massless f, s, v", str([len(s.out[q][0]) for q in "fsv"])); seen.setdefault(key, []).append((num, w))
    print("mother", Z.M0, "place", o, dict(n), "| different", len(seen), flush=True)
    for k in sorted(seen, key=lambda k: k[:3])[:int(show)]: print("  ", len(seen[k]), "first", seen[k][0], "| Q pairs", -k[0], "| one top" if not k[1] else "| tops no", "| net 28", k[2], "|", *k[3:], flush=True)


A = np.array((59.01, 29.59, 8.45)); SM = np.array((41 / 10, -19 / 6, -7.)); MS, MZ, PI2 = 5e17, 91.19, 2 * np.pi
WEYL = {k: 2 / 3 * np.array(v) for k, v in dict(Q=(.1, 1.5, 1), u=(.8, 0, .5), d=(.2, 0, .5), L=(.3, .5, 0), e=(.6, 0, 0)).items()}      # one Weyl field: 2/3 x index of (hypercharge 5/3, weak, colour)


def forces(light, half=0., b8=26.):
    """1/alpha at the string for {kind: masses of the extra pairs}; half: hypercharge push of the eights, above the scale where SU(8) is strong"""
    z = A - SM * np.log(MS / MZ) / PI2
    for k, m in light.items(): z = z - 2 * WEYL[k] * sum(np.log(MS / x) for x in m) / PI2
    return z - np.array([half, 0, 0]) * min(2 * np.pi * z[1] / b8, np.log(MS / MZ)) / PI2


def content():
    """extra pairs, all at one mass m: which contents meet at the string, without superpartners, with only our forces up to it"""
    print("nothing extra", forces({}).round(1))
    for half in (0., 3.2):                                                      # 32 Weyl fields of hypercharge 1/2 in the eights
        out = []
        for n in itertools.product(range(5), range(3), range(7), range(5), range(3)):
            k = dict(zip("QudLe", n, strict=True)); b = min((float(np.ptp(r) / 2), m) for m in 10**np.arange(3, 17.1, .25) for r in [forces({a: [m] * v for a, v in k.items()}, half)]); out.append((round(b[0], 2), f"{b[1]:.0e}", {a: v for a, v in k.items() if v}))
        ok = [o for o in out if o[0] < .5]; print("hypercharge of the eights", half, "| contents", len(out), "| half spread below 0.5:", len(ok), "| by number of Q pairs", dict(sorted(C(o[2].get("Q", 0) for o in ok).items())), "| least by number of Q pairs", {q: min((o for o in out if o[2].get("Q", 0) == q), key=lambda o: o[0]) for q in range(5)})
        for o in sorted(ok, key=lambda o: (sum(o[2].values()), o[0]))[:8]: print("   ", o)


def join(left, n8=0, heavy=(), c=1., b0=26.):
    """forces at the string when the pairs LEFT {kind: number} weigh c L^3 / MS^2 (condensate of SU(8), L its scale) and the pairs HEAVY [(kind, mass)] their own; n8 pairs of eights wait for SU(8) with the four chiral ones: (half spread, m, L, 1/alpha of the three)"""
    b8 = b0 - 2 / 3 * n8; push = np.array([.8 * 4 + 1.6 * n8, 0, 0]); u = 35.; z0 = A - SM * np.log(MS / MZ) / PI2 - sum((2 * WEYL[k] * np.log(MS / m) for k, m in heavy), np.zeros(3)) / PI2; w = sum((2 * WEYL[k] * n for k, n in left.items()), np.zeros(3))
    for _ in range(80):
        T8 = PI2 * max(u, 1.) / b8; m = max(c * MS * np.exp(-3 * T8), 1e2); z = z0 - (w * np.log(MS / m) + push * T8) / PI2; u = (u + z.mean()) / 2
    return float(np.ptp(z) / 2), m, MS * np.exp(-T8), z


def places(o, num, w="0", part="0"):
    """the string NUM of scan, its place W, and the fields by kind: one state of each colour, weak and SU(8) multiplet"""
    import pickle
    K = machine(); M = K.Mother(o); _, d, e, three, _ = pickle.load(open(f"{os.environ.get('OUT4', '.')}/good_{'_'.join(map(str, Z.M0))}_{o.replace(',', '_')}_{part}.pkl", "rb"))[int(num)]; s = K.NoSusy(M, d, *e).spectrum(); p = K.Place(s, K.readings(s)[three[int(w)]])
    H = next(r for n, r, x in s.G if n == "A7" and x == 2); a = np.round(H @ H.T); c = [next(i for i in range(7) if (a[i] == -1).sum() == 1)]
    while len(c) < 7: c.append(next(i for i in range(7) if a[c[-1], i] == -1 and i not in c))
    H = H[c]; q = np.round(p.f @ H.T).astype(int); Y = p.lf @ K.YS / 2; F = {k: (np.flatnonzero((p.lf == 2 * v).all(1) & ~q.any(1)), np.flatnonzero((p.lf == -2 * v).all(1) & ~q.any(1))) for k, v in K.KIND.items()}
    one = lambda i: (q == np.eye(7, dtype=int)[i]).all(1); bar = lambda i: (q == -np.eye(7, dtype=int)[i]).all(1); E8 = {}
    lab = lambda i: tuple((p.lf[i]).tolist())
    for i in np.flatnonzero(one(0)): E8.setdefault(lab(i), ([], []))[0].append(i)
    for i in np.flatnonzero(bar(0)): E8.setdefault(tuple(-x for x in lab(i)), ([], []))[1].append(i)
    return K, s, p, H, F, {k: (np.array(a, int), np.array(b, int)) for k, (a, b) in E8.items()}, Y


def point(o, num, w="0", worst="1", clock="100", c0="1"):
    """every rule of order three that leaves our forces and SU(8) alone: pairs that no neutral scalar can weigh (left to the condensate), forces, D = 0, no other force left"""
    import pickle

    from scipy.optimize import linprog
    from sixth_susy_parity import coordinates
    t0 = time.time(); K, s, p, H, F, E8, Y = places(o, num, w); base = np.vstack([p.S, H]); X = np.vstack([p.f, p.b]); E_, f = coordinates(X, base); G = K.kernel(f(base), len(E_), 3); Q = f(X) @ G.T % 3; Qf, Qb = Q[:len(p.f)], Q[len(p.f):]; on0, _ = p.neutral(); tops = p.tops()[2]
    print("place", o, num, w, "| pairs (fields, opposites)", {k: (len(a), len(b)) for k, (a, b) in F.items()}, "| 8 and opposite by label", {k: (len(a), len(b)) for k, (a, b) in E8.items()}, "| hypercharge of the 8", sorted({(round(float(Y[i]), 3)) for a, b in E8.values() for i in a}), "| neutral scalars", len(on0), "| free numbers of the rule", len(G), "| first-order tops", tops)
    n, cache, good, seen = C(), {}, [], {}
    for lead in range(len(G)):
        for tail in np.array_split(np.array(list(itertools.product(range(3), repeat=len(G) - lead - 1)), np.int8).reshape(3**(len(G) - lead - 1), -1), max(1, 3**(len(G) - lead - 1) // 6000)):
            co = np.zeros((len(tail), len(G)), int); co[:, lead] = 1; co[:, lead + 1:] = tail; n["rules"] += len(co); cols = []
            for a, b in [*F.values(), *E8.values()]:
                qa, qb = co @ Qf[a].T % 3, -co @ Qf[b].T % 3; cols.append(min(len(a), len(b)) - sum(np.minimum((qa == v).sum(1), (qb == v).sum(1)) for v in range(3)))
            R = np.array(cols).T
            for c, r in zip(co, R, strict=True):
                k = tuple(int(v) for v in r)
                if k not in cache: cache[k] = join(dict(zip(F, k[:5], strict=True)), sum(k[5:]), (), float(c0))
                if cache[k][0] < float(worst): n["forces within the limit, heavy pairs at the string"] += 1; good.append((cache[k][0], k, c))
    good.sort(key=lambda g: g[0]); kinds = C(g[1] for g in good); print("  ", dict(n), "| contents left", len(cache), "| nearest", sorted((round(v[0], 2), k) for k, v in cache.items())[:6], "| of those within", worst, ":", [(round(cache[k][0], 2), dict(zip([*F, *["8"] * len(E8)], k, strict=True)) if 0 else k, f"m {cache[k][1]:.0e} L {cache[k][2]:.0e}", v) for k, v in sorted(kinds.items(), key=lambda z: cache[z[0]][0])[:8]], round(time.time() - t0), "s", flush=True)
    out = []
    for h, k, c in good:
        if time.time() - t0 > float(clock): n["CLOCK"] += 1; break
        qf = Qf @ c % 3; on = on0[Qb[on0] @ c % 3 == 0]; key = tuple(on)
        if key not in seen:
            P = p.b[on]; m = len(on); r = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([P.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs") if m else None; z = on[r.x[m:] > .5] if m else on
            seen[key] = z, 22 - np.linalg.matrix_rank(np.vstack([base, p.b[z]]), tol=1e-6), int((np.abs(s.roots @ np.vstack([p.b[z], np.zeros((1, 33))]).T).max(1) < 1e-6).sum())
        z, u1, left = seen[key]; n["D = 0: extra U(1) left", int(u1)] += 1
        if u1 or left != 64: continue
        n["only our forces and SU(8)"] += 1
        # a top survives when its Q and u are not the ones that the heavy pairs take: with a number that no opposite has
        Qn, un = C((-qf[F["Q"][1]] % 3).tolist()), C((qf[F["Q"][0]]).tolist()); keep = [t for t in tops if un[int(qf[t[0]])] > Qn[int(qf[t[0]])]]
        if not keep: n["the heavy quark goes with the pairs"] += 1; continue
        bil = {int((qf[i] + qf[j]) % 3) for a, b in E8.values() for i in a for j in b}; need = {int((qf[i] + qf[j]) % 3) for q in range(5) if k[q] for i in F[list(F)[q]][0] for j in F[list(F)[q]][1]} - {0}
        out.append((h, k, c.tolist(), z.tolist(), len(keep), sorted(bil), sorted(need)))
    print("  ", dict(n), "| points", len(out), "| by content", {k: v for k, v in C(q[1] for q in out).most_common(8)}, round(time.time() - t0), "s"); pickle.dump(out, open(f"{os.environ.get('OUT4', '.')}/point_{o.replace(',', '_')}_{num}_{w}.pkl", "wb"))
    for q in sorted(out, key=lambda q: (round(q[0], 2), -len(q[3])))[:6]: print("   miss", round(q[0], 2), "left (Q, u, d, L, e, eights)", q[1], "on", len(q[3]), "tops kept", q[4], "| numbers of 8 8bar", q[5], "of the pairs", q[6])


def join8(left, n, loose=0, c=1.):
    """forces when the pairs LEFT weigh c L^3 / MS^2 with L the scale of SO(8) with n light eights; loose: Weyl eights of SU(8) (hypercharge 1/2) that the scalar 28 does not weigh, kept light down to the scale of Sp(8), whose fermions are one 27 and them"""
    b8, u, z0 = 22 - 2 / 3 * n, 30., A - SM * np.log(MS / MZ) / PI2; w = sum((2 * WEYL[k] * v for k, v in left.items()), np.zeros(3))
    for _ in range(80):
        T8 = PI2 * u / b8; m = max(c * MS * np.exp(-3 * T8), 1e2); z = z0 - (w * np.log(MS / m) + np.array([.8 * loose, 0, 0]) * PI2 * u / (49 / 3 - loose / 3)) / PI2; u = (u + z.mean()) / 2
    return float(np.ptp(z) / 2), m, MS * np.exp(-T8), z


def window():
    """without rules or strings: pairs left and number of light eights of SO(8) that make the forces meet within 1/2 and within 1"""
    for n in range(1, 10):
        r = sorted((round(j[0], 2), f"{j[1]:.0e}", f"{j[2]:.0e}", (q, d, l)) for q in range(4) for d in range(6) for l in range(4) for j in [join8(dict(Q=q, d=d, L=l), n)]); print("light eights", n, "within 0.5:", sum(x[0] < .5 for x in r), "within 1:", sum(x[0] < 1 for x in r), "of", len(r), "| best", r[:3])


def lock28(o, num, w="0", worst="1", clock="50"):
    """rules of order three that leave ours, SU(8) and SO(8) alone, with the scalar 28 on (SU(8) -> Sp(8)): the half charges weigh by the 28, the protected pairs by the condensate of SO(8); then D = 0 and no other force"""
    import pickle

    from scipy.optimize import linprog
    from sixth_susy_parity import coordinates
    t0 = time.time(); K, s, p, H, F, E8, Y = places(o, num, w); D4 = next(r for a, r, x in s.G if a == "D4"); base = np.vstack([p.S, H, D4]); X = np.vstack([p.f, p.b]); E_, f = coordinates(X, base); G = K.kernel(f(base), len(E_), 3); Q = f(X) @ G.T % 3; Qf, Qb = Q[:len(p.f)], Q[len(p.f):]
    on0, _ = p.neutral(); on0 = on0[np.abs(p.b[on0] @ D4.T).max(1) < 1e-6]; tops = p.tops()[2]; q8 = lambda x: np.round(x @ H.T).astype(int); PH = np.linalg.pinv(H) @ H
    S8 = np.flatnonzero((q8(p.b) == np.eye(7, dtype=int)[1]).all(1) & (p.lb == 0).all(1)); T = np.flatnonzero((q8(p.f) == np.eye(7, dtype=int)[5]).all(1)); eig = [(i, 1, round(2 * float(Y[i]))) for a, b in E8.values() for i in a] + [(i, -1, round(2 * float(Y[i]))) for a, b in E8.values() for i in b]
    eig = [(i, g, y) for i, g, y in {(int(i), g, y) for i, g, y in eig}]; DW = np.round(p.f @ D4.T).astype(int); tri = {}
    for i in np.flatnonzero((DW.min(1) >= 0) & DW.any(1)): tri.setdefault(tuple(DW[i]), []).append(int(i))
    print("place", o, num, w, "| scalar 28 neutral for ours", len(S8), "| fermion 28 opposite, hypercharge", [round(float(Y[i]), 3) for i in T], "| eights by 2Y", sorted(C(y for _, _, y in eig).items()), "| eights of SO(8)", {k: len(v) for k, v in tri.items()}, "| neutral scalars whole for SO(8)", len(on0), "| free numbers", len(G), "| tops", tops)
    n, good, seen = C(), [], {}
    for lead in range(len(G)):
        for tail in np.array_split(np.array(list(itertools.product(range(3), repeat=len(G) - lead - 1)), np.int8).reshape(3**(len(G) - lead - 1), -1), max(1, 3**(len(G) - lead - 1) // 6000)):
            co = np.zeros((len(tail), len(G)), int); co[:, lead] = 1; co[:, lead + 1:] = tail; n["rules"] += len(co); co = co[(co @ Qb[S8].T % 3 == 0).any(1)]; n["the 28 respects the rule"] += len(co)
            if not len(co): continue
            cols = []
            for a, b in F.values():
                qa, qb = co @ Qf[a].T % 3, -co @ Qf[b].T % 3; cols.append(min(len(a), len(b)) - sum(np.minimum((qa == v).sum(1), (qb == v).sum(1)) for v in range(3)))
            up, dn = (co @ Qf[[i for i, _, y in eig if y == h]].T % 3 for h in (1, -1)); loose = up.shape[1] + dn.shape[1] - 2 * sum(np.minimum((up == v).sum(1), (dn == -v % 3).sum(1)) for v in range(3)); light = np.zeros(len(co), int)
            for v in tri.values(): z = co @ Qf[v].T % 3; light += np.abs((z == 1).sum(1) - (z == 2).sum(1))
            for c, r, lo, li in zip(co, np.array(cols).T.tolist(), loose.tolist(), light.tolist(), strict=True): good.append((tuple(r), lo, li, c))
    n["no half charge left without mass"] = sum(g[1] == 0 for g in good); n["and SO(8) with light eights"] = sum(g[1] == 0 and g[2] > 0 for g in good); val = {k: join8(dict(zip(F, k[0], strict=True)), k[2], k[1]) for k in {g[:3] for g in good if g[2] > 0}}
    print("  ", dict(n), "| nearest (Q, u, d, L, e; loose half charges; light eights of SO(8))", [(round(v[0], 2), k, f"m {v[1]:.0e} L {v[2]:.0e}") for k, v in sorted(val.items(), key=lambda z: z[1][0])[:8]]); out = []
    good = sorted((g for g in good if g[2] > 0 and val[g[:3]][0] < float(worst)), key=lambda g: val[g[:3]][0]); n["forces within the limit"] = len(good)
    for r, lo, li, c in good:
        if time.time() - t0 > float(clock): n["CLOCK"] += 1; break
        qf = Qf @ c % 3; on = on0[Qb[on0] @ c % 3 == 0]; s8 = S8[Qb[S8] @ c % 3 == 0]; key = (tuple(on), tuple(s8))
        if key not in seen:
            V = np.vstack([p.b[on], p.b[s8] @ (np.eye(33) - PH)]); m = len(V); z = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([V.T, np.zeros((33, m))]), b_eq=np.zeros(33), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs").x[m:] > .5
            seen[key] = on[z[:len(on)]], bool(z[len(on):].any()), 22 - np.linalg.matrix_rank(np.vstack([base, V[z]]), tol=1e-6), int((np.abs(s.roots @ np.vstack([V[z], np.zeros((1, 33))]).T).max(1) < 1e-6).sum())
        z, has, u1, left = seen[key]; n["28 on with D = 0" if has else "28 cannot be on with D = 0"] += 1
        if not has: continue
        n["extra U(1) left", int(u1)] += 1
        if u1 == 1:                                                              # the last U(1): its direction, traces over the fermions (anomaly) and charges
            B0 = np.vstack([base, *([p.b[z]] if len(z) else []), p.b[s8] @ (np.eye(33) - PH)]); N = np.linalg.svd(B0)[2]; r0 = np.linalg.matrix_rank(B0, tol=1e-6); N = N[r0:]; span = np.vstack([p.f, p.b]); sv = np.linalg.svd(span @ N.T, full_matrices=False); u = sv[2][sv[1] > 1e-6] @ N; x = (p.f @ u.T); r1 = lambda v, x0: sorted(C(np.round(v / x0, 3).tolist()).items())
            for col in range(x.shape[1]):
                y = x[:, col]; x0 = np.abs(y[np.abs(y) > 1e-6]).min()
                print("   last U(1): directions", x.shape[1], "| length^2 of the smallest charge", round(float(x0**2), 5), "| traces q, q^3, q Y^2, q x (weak, SU(8), SO(8) index)", [round(float(v), 3) for v in (y.sum() / x0, (y**3).sum() / x0**3, (y * Y**2).sum() / x0, (y * (p.lf[:, 3] != 0)).sum() / x0, (y @ (p.f @ H[0])**2) / x0, (y @ (p.f @ D4[0])**2) / x0)], "\n   fermions (opposites with their own sign)", {k: (r1(y[a], x0), r1(y[b], x0)) for k, (a, b) in F.items()}, "\n   eights SU(8)", [(g, h, float(np.round(y[i] / x0, 3)), int(qf[i])) for i, g, h in eig], "| 28", [float(np.round(y[i] / x0, 3)) for i in T], "| eights SO(8)", {k: [(float(np.round(y[i] / x0, 3)), int(qf[i])) for i in v] for k, v in tri.items()}, "| scalars whole for the rest", r1(p.b[on0] @ u[col], x0), "| tops", [[float(np.round(y[t[0]] / x0, 3)), float(np.round(y[t[1]] / x0, 3))] for t in tops])
        if u1: continue
        n["roots left", left] += 1
        Qn, un = C((-qf[F["Q"][1]] % 3).tolist()), C(qf[F["Q"][0]].tolist()); keep = [t for t in tops if un[int(qf[t[0]])] > Qn[int(qf[t[0]])]]
        n["heavy quark stays" if keep else "the heavy quark goes with the pairs"] += 1; out.append((val[r, lo, li], r, lo, li, c.tolist(), len(z), left, len(keep)))
    print("  ", dict(n), "|", round(time.time() - t0), "s"); pickle.dump(out, open(f"{os.environ.get('OUT4', '.')}/lock28_{o.replace(',', '_')}_{num}_{w}.pkl", "wb"))
    for q in sorted(C((round(v[0], 2), f"m {v[1]:.1e} L {v[2]:.1e}", str(v[3].round(1)), r, lo, li, on, left, k) for v, r, lo, li, _, on, left, k in out).items(), key=lambda q: (not q[0][-1], q[0][0]))[:10]: print("   rules", q[1], "| miss, m, L, 1/alpha, pairs (Q, u, d, L, e), loose, light eights, on, roots left, tops kept:", *q[0])


def own(o, num, clock="50"):
    """the exact charge u that is left when the neutral scalars on (28 included) span all but one direction and u overlaps with the anomalous one: its boson is massive with the axion and the charge stays exact.  Every such u of one string: D = 0, no other force, pairs, half charges and eights of SO(8) that u leaves, which of them the condensate of SO(8) weighs, forces"""
    from scipy.optimize import linprog
    t0 = time.time(); K, s, p, H, F, E8, Y = places(o, num); D4 = next((r for a, r, x in s.G if a == "D4"), None)
    if D4 is None: print("## place", o, num, "no SO(8)"); return
    t = p.f.sum(0); q8 = lambda x: np.round(x @ H.T).astype(int); PH = np.linalg.pinv(H) @ H; one = np.eye(7, dtype=int); n = C()
    S8 = np.flatnonzero((q8(p.b) == one[1]).all(1) & (p.lb == 0).all(1)); on, _ = p.neutral(); on = on[np.abs(p.b[on] @ D4.T).max(1) < 1e-6]; V = np.vstack([p.b[on], p.b[S8] @ (np.eye(33) - PH)]); tops = p.tops()[2]
    B7 = np.linalg.svd(V, full_matrices=False); B7 = B7[2][B7[1] > 1e-6]; x = V @ B7.T; r7 = len(B7); d = x / np.linalg.norm(x, axis=1)[:, None]; d *= np.sign(d[np.arange(len(d)), (np.abs(d) > 1e-6).argmax(1)])[:, None]; line = np.unique(np.round(d, 6), axis=0); s1 = d[-1]
    line = line[np.abs(line - s1).max(1) > 1e-4]; co = np.array(list(itertools.combinations(range(len(line)), r7 - 2))); normals = {}
    for c in np.array_split(co, max(1, len(co) // 4000)):
        U, w, Vt = np.linalg.svd(np.concatenate([line[c], np.repeat(s1[None, None], len(c), 0)], 1)); nn = Vt[w[:, -1] > 1e-6, -1]
        nn = nn * np.sign(nn[np.arange(len(nn)), (np.abs(nn) > 1e-5).argmax(1)])[:, None]
        for v in np.unique(np.round(nn, 5), axis=0): normals.setdefault(tuple((v + 0.).tolist()), None)
    n["charges u"] = len(normals); out = []; dw = np.round(p.f @ D4.T).astype(int); ways = [np.flatnonzero((dw == w).all(1)) for w in {tuple(v) for v in dw.tolist() if min(v) >= 0 and any(v)}]; e8 = {(int(i), round(2 * float(Y[i]))) for a, b in E8.values() for i in (*a, *b)}
    for v in normals:
        if time.time() - t0 > float(clock): n["CLOCK"] += 1; break
        z = np.flatnonzero(np.abs(x @ v) < 1e-3); u = np.linalg.svd(x[z])[2][-1] @ B7
        if abs(u @ t) < 1e-6: n["u without the axion: a new force"] += 1; continue
        m = len(z); lp = linprog(np.r_[np.zeros(m), -np.ones(m)], A_ub=np.hstack([-np.eye(m), np.eye(m)]), b_ub=np.zeros(m), A_eq=np.hstack([x[z].T, np.zeros((r7, m))]), b_eq=np.zeros(r7), bounds=[(0, None)] * m + [(0, 1)] * m, method="highs").x[m:] > .5; g = z[lp]
        if not len(g) or g[-1] != len(x) - 1: n["D = 0: the 28 is off"] += 1; continue
        if np.linalg.matrix_rank(x[g], tol=1e-6) < r7 - 1: n["D = 0: another U(1) left"] += 1; continue
        if (np.abs(s.roots @ np.vstack([V[g], np.zeros((1, 33))]).T).max(1) < 1e-6).sum() != 88: n["another force left"] += 1; continue
        n["D = 0, only ours, Sp(8), SO(8)"] += 1; qf = p.f @ u; k = np.abs(qf[np.abs(qf) > 1e-5]).min(); qf = np.round(qf / k, 3) + 0.; qb = np.round(p.b @ u / k, 3) + 0.
        net = {a: (C(qf[i].tolist()) - C((-qf[j]).tolist()), C((-qf[j]).tolist()) - C(qf[i].tolist())) for a, (i, j) in F.items()}; pairs = {a: min(b[0].total(), b[1].total()) for a, b in net.items()}
        up, dn = C(float(qf[i]) for i, h in e8 if h == 1), C(-float(qf[i]) for i, h in e8 if h == -1); loose = (up - dn).total() + (dn - up).total(); light = []
        for w in ways: c = C(qf[w].tolist()); light.append(sorted(b for b in c for _ in range(c[b] - c.get(-b, 0)) if b))
        bil = {round(a + b, 3) for y in light for a in y for b in y}; bil |= {-b for b in bil}; near = lambda y, bil=bil: any(abs(y - b) < .01 for b in bil); weigh = all(sum(any(near(b - a) for b in l1) for a in l2.elements()) == l2.total() and len({b for b in l1 for a in l2 if near(b - a)}) >= min(l1.total(), 1) for a, (l1, l2) in net.items() if pairs[a])
        nl = sum(map(len, light)); keep = [(float(qf[a]), float(qf[b]), float(qb[h])) for a, b, h in tops]
        if not nl: n["no light eight of SO(8)"] += 1; continue
        val = join8(pairs, nl, loose); n["miss below 1" if val[0] < 1 else "miss below 2" if val[0] < 2 else "miss above 2"] += 1; out.append((round(val[0], 2), not weigh, tuple(pairs.values()), loose, light, f"m {val[1]:.1e} L {val[2]:.1e}", val[3].round(1).tolist(), "c = 10, 40:", [round(join8(pairs, nl, loose, c)[0], 2) for c in (10, 40)], "on", len(g), "u.t", round(float(u @ t / k), 2), "tops", keep, "Q", sorted(net["Q"][0].elements()), sorted(net["Q"][1].elements()), "bilinears", sorted(bil)))
    print("## place", o, num, "| neutral scalars", len(on), "| lines", len(line), "| dimension", r7, dict(n), round(time.time() - t0), "s")
    for q in sorted(out, key=lambda q: q[:2])[:4]: print("   miss", q[0], "| the condensate weighs all the pairs" if not q[1] else "| some pair not weighed", "| (Q, u, d, L, e)", q[2], "| half charges left", q[3], "| light eights", *q[4:])


if __name__ == "__main__": {"own": own, "window": window, "lock28": lock28, "doors": doors, "content": content, "check": check, "scan": scan, "exam": exam, "whole10": whole10, "point": point}[sys.argv[1]](*sys.argv[2:])
