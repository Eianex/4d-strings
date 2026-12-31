# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-sixthree: hidden SU(6) broken to SU(3) with everything heavy in the vacuum (report build-sixthree.md)

window : masses of the octets and triplets that make the measured forces meet at the string, before any string is looked at
"""
import collections
import hashlib
import itertools
import json
import sys
import time

import build_17 as G
import build_quiet as Q
import build_sisters as B
import numpy as np
from scipy.optimize import brentq

CLS = {"53-1": (53, 1), "M68": (53, 2), "53-4": (53, 4), "53-5": (53, 5), "70-0": (70, 0)}


def window():
    """hypercharge (k = 5/3) fixes 1/alpha and the string scale alone; weak gives the triplet, colour the octet (two loops for the known part, as in build_17)"""
    print("superpartners (GeV), gauginos and higgsinos (GeV) | 1/alpha, string scale | n octets, m triplets: octet, triplet mass (geometric mean, GeV); over the string scale; number of values of 0.5, 0.4, 0.3")
    for ms, mf in ((1e6, 3e3), (1e7, 3e3), (1e8, 3e3), (1e6, None), (1e8, None)):
        f = lambda x: G.bare(x, ms, mf)[0] * 3 / 5 - x  # noqa: B023
        x = brentq(f, 5, 60); b, M = G.bare(x, ms, mf), G.scale(x)[1]; need = b[1:] - x; print(f"  {ms:.0e} {mf or ms:.0e} | {x:.1f} {M:.1e} | weak has {need[0]:.1f} too much, colour {need[1]:.1f}")
        for n, m in ((1, 1), (2, 1), (3, 1), (2, 2)):
            o, t = (M * np.exp(-2 * np.pi * z) for z in (need[1] / 3 / n, need[0] / 2 / m)); print(f"      {n} {m}: {o:.0e} {t:.0e} | {o / M:.0e} {t / M:.0e} | octet {[round(np.log(o / M) / np.log(u), 1) for u in (.5, .4, .3)]} triplet {[round(np.log(t / M) / np.log(u), 1) for u in (.5, .4, .3)]}")


# ---- the exact system: every coupling is a true invariant of the whole hidden group
class Group:
    """the hidden simple factors of a string: simple roots, signs of the lattice, multiplets"""

    def __init__(g, v, roots=None):
        g.v = v; g.roots = np.vstack([v.f.roots[np.asarray(c)] for c in B.comps(v.s)]) if roots is None else roots; h = np.random.default_rng(3).normal(size=22); pos = g.roots[g.roots @ h > 0]; key = {tuple(np.round(r, 4).tolist()) for r in pos}
        g.pos, g.S = pos, np.array([r for r in pos if not any(tuple((np.round(r - p, 4) + 0.0).tolist()) in {tuple((np.array(k) + 0.0).tolist()) for k in key} for p in pos)]); C_ = np.round(g.S @ g.S.T).astype(int); g.eps = np.triu(C_, 1) + np.eye(len(C_), dtype=int); g.dual = np.linalg.inv(C_) @ g.S
        q = np.linalg.svd(g.roots)[2][: len(g.S)]; g.P = v.X @ q.T @ q; rest = np.round(v.X - g.P, 3) + 0.0; q = np.linalg.svd(v.f.roots)[2][: np.linalg.matrix_rank(v.f.roots, tol=1e-7)]; Y = np.round(v.X - v.X @ q.T @ q, 3) + 0.0; same, d, g.name, g.base = collections.Counter(), {}, {}, []; g.of = np.zeros(v.n, int)
        for a in range(v.n):
            w = (v.m.copy[a][1], tuple(np.round(v.X[a], 3).tolist())); n = same[w]; same[w] += 1; k0 = (v.m.copy[a][1], tuple(rest[a].tolist()), n)
            for m, b in enumerate(d.setdefault(k0, [])):                              # same multiplet: the difference is in the root lattice
                z = g.dual @ (g.P[a] - g.P[b])
                if abs(z - np.round(z)).max() < 1e-4: g.of[a] = g.base.index((k0, m)); break
            else: d[k0].append(a); g.base.append((k0, len(d[k0]) - 1)); g.of[a] = len(g.base) - 1; g.name[g.of[a]] = (str(k0[0]), tuple(Y[a].tolist()), round(float(g.P[a] @ g.P[a]), 2), n)
            g.name.setdefault(g.of[a], None)
        g.mem = collections.defaultdict(dict); g.w0 = {}
        for a in range(v.n): g.w0.setdefault(int(g.of[a]), g.P[a]); g.mem[int(g.of[a])][tuple((np.round(g.P[a], 3) + 0.0).tolist())] = a

    def up(g, a, r):
        """E_r on the state a: (state, sign) or None; signs from the two-cocycle of the lattice"""
        m = int(g.of[a]); b = g.mem[m].get(tuple((np.round(g.P[a] + r, 3) + 0.0).tolist()))
        if b is None: return None
        x, y = np.round(g.dual @ r).astype(int), np.round(g.dual @ (g.P[a] - g.w0[m])).astype(int); return b, (-1) ** int(x @ g.eps @ y)

    def check(g):
        """[E_r, E_s] closes on every state: signs depend on r, s only"""
        bad, seen = 0, {}
        key = lambda r: tuple((np.round(r, 3) + 0.0).tolist()); R = {key(r) for r in g.roots}
        for r in g.roots:
            for s in g.roots:
                if key(r + s) not in R: continue
                for a in range(g.v.n):
                    t = 0; e = g.up(a, r + s)
                    for x, y, z in ((s, r, 1), (r, s, -1)):
                        u = g.up(a, x); w = u and g.up(u[0], y)
                        if w: t += z * u[1] * w[1]
                    if e: bad += seen.setdefault((key(r), key(s)), t * e[1]) != t * e[1]
                    else: bad += t != 0
        return bad

    def tensors(g, ms):
        """invariants of the product of multiplets ms (commuting fields): list of {monomial: coefficient}"""
        mono = [()]; P = [np.zeros(22)]; L = [list(g.mem[m].values()) for m in ms]; rest = [0.0]
        for q in reversed(L): rest.append(rest[-1] + max(np.abs(g.P[q]).sum(1)))
        for n, q in enumerate(L):
            nm, nP = [], []
            for x, p in zip(mono, P, strict=True):
                for a in q:
                    z = p + g.P[a]
                    if np.abs(z).sum() <= rest[len(L) - n - 1] + 1e-6: nm.append((*x, a)); nP.append(z)
            mono, P = nm, nP
        mono = sorted({tuple(sorted(x)) for x, p in zip(mono, P, strict=True) if abs(p).max() < 1e-4}); ix = {x: i for i, x in enumerate(mono)}; rows = collections.defaultdict(lambda: np.zeros(len(mono)))
        for x, i in ix.items():
            for n, r in enumerate(g.S):
                for k in range(len(x)):
                    u = g.up(x[k], r)
                    if u: rows[n, tuple(sorted((*x[:k], u[0], *x[k + 1 :])))][i] += u[1]
        if not mono: return []
        if not rows: return [{x: float(i == j) for x, j in ix.items()} for i in range(len(mono))]
        A = np.array(list(rows.values())); _, w, V = np.linalg.svd(A); N = V[int((w > 1e-9).sum()) :]; out = []
        for _ in range(len(N)):                                                       # reduced form: clean coefficients
            i, j = np.unravel_index(np.argmax(abs(N)), N.shape); z = N[i] / N[i, j]; out.append({x: float(z[n]) for x, n in ix.items() if abs(z[n]) > 1e-9}); N = np.delete(N - np.outer(N[:, j], z), i, 0)
            if len(N): N = np.linalg.svd(N, full_matrices=False)[2]
        return out


def load(name):
    """the first string of the class; h_ = the hidden group alone (names), g = every root of the string, ours included (couplings and D terms)"""
    i, a = CLS[name]; (_, L) = Q.survivors(i)[a]; v = Q.make(i, *L[0]); v.i = name; v.h_ = Group(v); v.g = Group(v, v.f.roots); return v


def ties(v, E):
    """the joins keep our colour and our weak force whole only if their two or three values are equal up to signs of the lattice: (first, other, sign).  Our simple roots are taken as E_a + E_b, a and b the roots of the two copies"""
    g, out, pair = v.g, [], {}
    for j in (j for j in v.joins if set(j) <= set(E)):
        z = bool(v.w1[j[0], :2].any()); w = pair.setdefault(z, []); sg = {j[0]: 1}
        if not w:
            for x, y in itertools.pairwise(j):
                u = next((p, q) for p in g.roots for q in g.roots if abs(v.X[y] - v.X[x] - p + q).max() < 1e-5 and g.up(x, p) and g.up(y, q)); w.append(u)
        L = []
        for p, q in w:
            d = collections.defaultdict(list)
            for o in j:
                for e in (p, q):
                    if u := g.up(o, e): d[u[0]].append((o, u[1]))
            assert all(len(x) == 2 for x in d.values()); L += [(x[0][0], x[1][0], -x[0][1] * x[1][1]) for x in d.values()]
        for _ in j:
            for x, y, e in L:
                for a, b in ((x, y), (y, x)):
                    if a in sg: assert sg.setdefault(b, sg[a] * e) == sg[a] * e
        assert len(sg) == len(j); out += [(j[0], y, sg[y]) for y in j[1:]]
    return out


class Sys(Q.Exact):
    """D = 0 in every direction, F = 0 up to five fields, our colour and weak force whole; one random strength per invariant of the whole group"""

    def __init__(s, v, E, ratio=1.4, seed=0):
        s.v, s.E, s.k, s.seed, s.ratio, s.C, s.low, v.on = v, E, len(E), seed, ratio, {}, [], E; k = s.k; pos = {a: i for i, a in enumerate(E)}; Ms = G.scale(20)[1] / Q.MP; s.u2 = Q.U.fi(20) * v.t0 / Ms**2; F = Q.binomials(v, 5); ix = {a: i for i, a in enumerate(sorted(F))}; s.nF = len(ix); s.T = []
        for a in sorted(F):
            for y, c in F[a]:
                z = c * s.c([*y, a])
                if abs(z) > 1e-12: s.T.append((ix[a], [pos[b] for b in y], z))
        s.R = {}
        for n, r in enumerate(v.g.pos):
            L = [(pos[u[0]], pos[a], u[1]) for a in E if (u := v.g.up(a, r)) and u[0] in pos]
            if L: s.R[n] = L
        g = [(pos[a[0]], pos[y]) for a in v.joins if a[0] in pos for y in a[1:]]; J = np.vstack([v.PD[E].T, v.an[E][None], *[np.eye(k)[a] - np.eye(k)[b] for a, b in g]]); d = np.r_[np.zeros(22), -s.u2, np.zeros(len(g))]; q, w, r = np.linalg.svd(J, full_matrices=False); m = w > 1e-9; s.J, s.d = r[m], (q.T @ d)[m] / w[m]

        s.tie = [(pos[a], pos[b], e) for a, b, e in ties(v, E)]; s.tj = np.zeros((2 * len(s.tie), 2 * k))
        for n, (a, b, e) in enumerate(s.tie):
            for c in (0, 1): s.tj[2 * n + c, b + c * k] = 1; s.tj[2 * n + c, a + c * k] = -e
        k = s.k; s.Ti, s.Tc = np.array([z[0] for z in s.T], int), np.array([z[2] for z in s.T]); s.Ty = np.array([z[1] + [k] * (4 - len(z[1])) for z in s.T], int).reshape(-1, 4); Z = [(n, *z) for n, L in enumerate(s.R.values()) for z in L]; s.Rn, s.Rx, s.Ry, s.Re = (np.array([z[i] for z in Z], float if i == 3 else int) for i in range(4))

    def f(s, z):
        p = np.r_[z[: s.k] + 1j * z[s.k :], 1]; F, R = np.zeros(s.nF, complex), np.zeros(max(1, len(s.R)), complex); np.add.at(F, s.Ti, s.Tc * p[s.Ty].prod(1)); np.add.at(R, s.Rn, s.Re * p[s.Rx].conj() * p[s.Ry]); return np.r_[s.J @ abs(p[:-1]) ** 2 - s.d, F.real, F.imag, R.real, R.imag, s.tj @ z, [max(0.0, b - abs(p[i]) ** 2) for i, b in s.low]]

    def jac(s, z):
        k = s.k; p = np.r_[z[:k] + 1j * z[k:], 1]; F, R = np.zeros((s.nF, k + 1), complex), np.zeros((max(1, len(s.R)), 2 * k), complex); V = p[s.Ty]
        for i in range(4): np.add.at(F, (s.Ti, s.Ty[:, i]), s.Tc * np.delete(V, i, 1).prod(1))
        F = F[:, :k]; a, b = s.Re * p[s.Ry], s.Re * p[s.Rx].conj(); np.add.at(R, (s.Rn, s.Rx), a); np.add.at(R, (s.Rn, k + s.Rx), -1j * a); np.add.at(R, (s.Rn, s.Ry), b); np.add.at(R, (s.Rn, k + s.Ry), 1j * b); q = p[:-1]
        return np.vstack([np.c_[2 * s.J * q.real, 2 * s.J * q.imag], np.c_[F.real, -F.imag], np.c_[F.imag, F.real], R.real, R.imag, s.tj, s.jlow(q)])

    def c(s, fields):
        """coefficient of the monomial: sum over the invariants of its multiplets, each with one strength and sign"""
        g = s.v.g; ms = tuple(sorted(int(g.of[a]) for a in fields))
        if ms not in s.C:
            T = g.tensors(ms); h = np.random.default_rng([s.seed, *hashlib.sha1(repr(sorted(repr(g.name[m]) for m in ms)).encode()).digest()[:8]]); st = [s.ratio ** h.uniform(-1, 1) * h.choice([-1, 1]) for _ in T]; d = collections.defaultdict(float)
            for x, t in zip(st, T, strict=True):
                for m, y in t.items(): d[m] += x * y
            s.C[ms] = d
        return s.C[ms].get(tuple(sorted(fields)), 0.0)


def triplets(v, s, on, val, kmax=3):
    """hidden triplets: masses of the ones not eaten (string units), number eaten on each side, heavy bosons squared, and the gauge check: the eaten directions T phi are null vectors of the mass matrix"""
    q = np.linalg.svd(v.f.roots[v.K])[2][: v.kr].T; f = lambda X: np.round(X @ q, 3) + 0.0; pr = f(v.X); hb = f(v.f.roots); pos = dict(zip(on, val, strict=True)); A, Z = max(B.hsect(v).values(), key=lambda z: len(z[0])); M = np.zeros((len(A), len(Z)), complex); kp = []; G.terms(v, on, [(a, b) for a in A for b in Z], kmax, kp)
    for j, _n, mon in kp: M[j // len(Z), j % len(Z)] += s.c([*mon, A[j // len(Z)], Z[j % len(Z)]]) * np.prod([pos[x] for x in mon])
    R = v.f.roots[(abs(hb - pr[A[0]]) < 2e-3).all(1)]; W = [np.array([[sum(pos[o] * u[1] for o in on if (u := v.g.up(o, e * r)) and u[0] == a) for a in L] for r in R], complex) for L, e in ((A, 1), (Z, -1))]
    n = [int(np.linalg.matrix_rank(w, tol=1e-6)) for w in W]; p = [np.linalg.svd(w)[2][k:] for w, k in zip(W, n, strict=True)]; g = max(abs(W[0] @ M).max(), abs(M @ W[1].T).max()); return np.linalg.svd(p[0] @ M @ p[1].T, compute_uv=False), n, np.linalg.eigvalsh(W[0] @ W[0].conj().T / 2 + (W[1] @ W[1].conj().T).conj() / 2), float(g)


def newton(s, z, cap, n=150):
    """damped least-squares steps of least length, with a soft wall at |value| = cap; returns the point and the miss without the wall"""
    k = s.k; mu, w = 1e-3, 0.5
    def full(z):
        q = z[:k] ** 2 + z[k:] ** 2; b = np.maximum(0, q - cap**2); return np.r_[s.f(z), w * b], b > 0
    r, on = full(z)
    for _ in range(n):
        J = np.vstack([s.jac(z), 2 * w * np.c_[np.diag(z[:k] * on), np.diag(z[k:] * on)]]); H = J @ J.T; g = J.T @ np.linalg.solve(H + (mu * abs(r).max() + 1e-15) * np.eye(len(H)), r); y = z - g; r2, o2 = full(y)
        if r2 @ r2 < r @ r: z, r, on, mu = y, r2, o2, max(mu / 5, 1e-8)
        else: mu = min(mu * 8, 1e6)
        if abs(r).max() < 1e-13 or mu >= 1e6: break
    return z, abs(r).max()


def solve(v, E, seed=0, secs=1.0, cap=0.45, least=0.05, most=8):
    """exact solutions with one weak and one colour join on"""
    s = Sys(v, E, 1.4, seed); rng = np.random.default_rng(seed); out, i = [], 0; J = [j for j in v.joins if set(j) <= set(E)]; W, K = ([j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True))
    for w in W:
        for q in K:
            s.low = [(E.index(w[0]), least**2), (E.index(q[0]), least**2)]; t0, k = time.time(), 0
            while time.time() - t0 < secs and k < most:
                i += 1
                z, e = newton(s, rng.uniform(-cap / 2, cap / 2, 2 * s.k), cap)
                if e < 1e-11: k += 1; out.append(z[: s.k] + 1j * z[s.k :])
    return s, out, i


def recheck():
    """M68, the set of the stored point: the hidden masses again"""
    v = load("M68"); Q.m68 = lambda: v; _, S = Q.sets(); E, (h, t) = S[0]; B.setp(v, h); v.t = t
    print("lattice signs that do not close", v.g.check()); g = v.h_; print("hidden multiplets charged (norm of the weights, states)", dict(collections.Counter((g.name[m][2], len(q)) for m, q in g.mem.items() if g.name[m][2] > 0)))
    for seed in (0, 1):
        s, out, i = solve(v, list(E), seed, 6, most=6); print("couplings", seed, "starts", i, "solutions", len(out))
        for p in out: a = np.nonzero(abs(p) > 1e-4)[0]; m, n, mv, g = triplets(v, s, [E[x] for x in a], p[a]); print("  largest", round(float(abs(p).max()), 2), "fields", len(a), "masses", [f"{x:.1e}" for x in m], "eaten", n, "bosons squared", np.round(mv, 2).tolist(), "gauge check", f"{g:.0e}")


def types(v):
    """parities and tops that stand, one per type (top, fields, terms and lone pairs of the exact system)"""
    Q.m68 = lambda: v; _, S = Q.sets(); d = collections.defaultdict(list)
    for n, (E, (h, t)) in enumerate(S): B.setp(v, h); v.on = list(E); F = Q.binomials(v, 5); d[tuple(map(int, t)), len(E), sum(map(len, F.values())), len(F)].append(n)
    return S, sorted(d.items(), key=lambda z: z[1])


def look(v, s, p):
    """what a solution leaves"""
    a = np.nonzero(abs(p) > 1e-4)[0]; on = [s.E[x] for x in a]; m, n, mv, g = triplets(v, s, on, p[a]); jo = {bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(on)}
    return dict(largest=round(float(abs(p).max()), 2), on=len(on), joins=len(jo), extra=22 - 4 - v.kr - int(np.linalg.matrix_rank(v.X[on], tol=1e-7)), eaten=n, masses=[float(f"{x:.0e}") for x in m], light=int((m < 1e-9).sum()), check=float(f"{g:.0e}"))


def survey(name, cap="0.45", secs="1.2", seed="0", budget="105"):
    """the filter: exact vacua of every type of the class, and the hidden triplets in them"""
    v = load(name); S, T_ = types(v); t0 = time.time(); print(name, "sets", len(S), "types", len(T_), "cap", cap, "couplings", seed)
    f = B.HERE / "build_sixthree_survey.json"; R = json.loads(f.read_text()) if f.exists() else {}
    for k, L in T_:
        key = f"{name} {L[0]} {cap} {seed}"
        if key not in R:
            if time.time() - t0 > float(budget): print("to be continued"); break
            E, (h, t) = S[L[0]]; B.setp(v, h); v.t = t; s, out, i = solve(v, list(E), int(seed), float(secs), float(cap)); R[key] = dict(top=list(k[0]), fields=k[1], sets=len(L), starts=i, sol=[look(v, s, p) for p in out]); f.write_text(json.dumps(R))
        z = R[key]; print("  set", L[0], "top", z["top"], "fields", z["fields"], "sets", z["sets"], "starts", z["starts"], "solutions", len(z["sol"]), *(sorted({(q["largest"], q["joins"], q["extra"], tuple(q["eaten"]), q["light"], str(q["masses"]), q["check"]) for q in z["sol"]})[:2]), flush=True)


def put(v, E, p):
    """switch the point on in the object that the old programs read"""
    a = np.nonzero(abs(p) > 1e-4)[0]; v.on, v.val = [E[x] for x in a], p[a]; v.S = abs(v.val); v.x = v.S / v.S.max()


def late(v, s, p, kmax=3):
    """the triplets without mass up to three values: which they are, and the mass that the longer terms can give them (largest term per pair, strength one: an upper estimate, cancellations not seen)"""
    put(v, s.E, p); q = np.linalg.svd(v.f.roots[v.K])[2][: v.kr].T; pr = lambda X: np.round(X @ q, 3); A, Z = max(B.hsect(v).values(), key=lambda z: len(z[0])); pos = dict(zip(v.on, v.val, strict=True)); M = np.zeros((len(A), len(Z)), complex); kp = []; G.terms(v, v.on, [(x, y) for x in A for y in Z], kmax, kp)
    for j, _, mon in kp: M[j // len(Z), j % len(Z)] += s.c([*mon, A[j // len(Z)], Z[j % len(Z)]]) * np.prod([pos[x] for x in mon])
    R = v.f.roots[(abs(pr(v.f.roots) - pr(v.X[A[0]])) < 2e-3).all(1)]; N = []
    for L, MM, e in ((A, M.T, 1), (Z, M, -1)): W = np.array([[sum(pos[o] * u[1] for o in v.on if (u := v.g.up(o, e * r)) and u[0] == x) for x in L] for r in R], complex); _, w, V = np.linalg.svd(np.vstack([MM, W.conj()])); N.append(V[int((w > 1e-7).sum()) :])
    use = [[x for x, z in zip(L, (abs(n) ** 2).sum(0), strict=True) if z > 0.02] for L, n in zip((A, Z), N, strict=True)]; T = {(x, y): Q.big(v, (x, y), 3) for x in use[0] for y in use[1]}; D = np.zeros((len(A), len(Z)), complex)
    for (x, y), z in T.items(): D[A.index(x), Z.index(y)] = z[1]
    return [v.lab(x) for x in use[1]], [round(float((abs(N[1][:, Z.index(x)]) ** 2).sum()), 2) for x in use[1]], sorted({z[0] or 0 for z in T.values()}), np.linalg.svd(N[0] @ D @ N[1].T, compute_uv=False)


def best(name, sets_, cap="0.7", secs="2", seed="0"):
    """for some types: the vacua with fewest massless triplets, and the size of the late ones"""
    v = load(name); Q.m68 = lambda: v; _, S = Q.sets()
    for n in map(int, sets_.split(",")):
        E, (h, t) = S[n]; B.setp(v, h); v.t = t; s, out, _ = solve(v, list(E), int(seed), float(secs), float(cap), 0.05, 6); L = [(look(v, s, p), p) for p in out]; res = []
        for q, p in L:
            if q["light"] == 2: w = late(v, s, p); res.append((float(w[3].min()), q["largest"], q["extra"], q["on"], q["masses"], w[0], w[2], [f"{x:.0e}" for x in w[3]]))
        print(" ", name, "set", n, "solutions", len(out), "with two late", len(res), *sorted(res, key=lambda z: -z[0])[:2], flush=True)


class Vis(B.Masses):
    """the masses of build_sisters with the phases of the point and the signs of the lattice in the eaten directions"""

    def __init__(s, v, seed=4):
        super().__init__(v, seed); m = v.m; g = v.g; s.g2 = {}; to = orth_of(v)
        for (k, p), (A, Z, _e, n, _g) in s.b.items():
            rows = [r for r in G.vectors(v) if tuple(r[2]) == B.ALL[k] and r[3] == p]; L = []
            for q, r in enumerate(rows):
                x = to(r[1])
                for o, a0 in enumerate(v.on):
                    for t, e, C_ in ((0, -1, Z), (1, 1, A)):
                        u = g.up(a0, e * x)
                        if u and u[0] in C_ and (m.raw[u[0]] == m.raw[a0] + e * r[1]).all(): L.append((t, q, C_.index(u[0]), o, u[1]))
            s.g2[k, p] = L; assert n == len(rows)

    def spec(s, S, x, c=3.5):
        S = S * np.exp(1j * np.angle(s.v.val)); g, out = G.scale(x)[0], {}
        for key, (A, Z, ent, n, _) in s.b.items():
            M, mv = np.zeros((len(A), len(Z)), complex), []
            for (i, j, mon), z in zip(ent, s.co[key], strict=True): M[i, j] = z * g * Q.MP * np.prod(S[mon]) * c ** (len(mon) - 1)
            if n:
                R = [np.zeros((n, len(Z)), complex), np.zeros((n, len(A)), complex)]
                for t, q, j, o, e in s.g2[key]: R[t][q, j] += e * g * Q.MP * S[o]
                rk = [np.linalg.matrix_rank(r, tol=1e-6 * g * Q.MP) for r in R]; n = max(rk); s.odd = getattr(s, "odd", set()) | ({key} if rk[0] != rk[1] else set())
                mv = np.sqrt(np.maximum(np.linalg.eigvalsh(R[0] @ R[0].conj().T / 2 + (R[1] @ R[1].conj().T).conj() / 2)[::-1][:n], 0)).tolist(); pr = [np.linalg.svd(r)[2][k:] for r, k in zip(R, rk, strict=True)]; M = pr[1] @ M @ pr[0].T
            out[key] = (np.sort(np.linalg.svd(M, compute_uv=False))[::-1][: len(Z) - n - (s.hu in Z)], mv)
        return out


def orth_of(v):
    """raw charges to orthonormal ones"""
    X = np.linalg.lstsq(v.m.raw.astype(float), v.X, rcond=None)[0]; return lambda r: np.asarray(r) @ X


def visible(v, seed=4):
    """masses of the extras with our charges at the point (string units; largest... shortest term per pair as in build_sisters), and what is missing at 1/alpha fixed by the best common strength"""
    s = Vis(v, seed); u = v.S * G.scale(24)[1] / Q.MP; sp = s.spec(u, 24.0); M = G.scale(24)[1]; m = {k: sorted((x / M for p in (0, 1) if (k, p) in sp for x in sp[k, p][0]), reverse=True) for k in B.ALL}; out = {}
    for ms in (1e6, 1e8):
        x = 24.0
        for _ in range(60): y = s.miss(u, x, ms); x = min(80, max(3.0, x + 0.4 * (y.max() + y.min()) / 2))
        out[ms] = (round(float(x), 1), np.round(y, 1).tolist())
    return m, out


def rebate(q, w):
    """P = (five masses over the squares of the three heavy bosons)^(1/3)"""
    return float((np.prod(q["heavy"]) * np.prod(w[3]) / np.prod(q["bosons"])) ** (1 / 3))


def whole(name, sets_, cap="0.7", secs="2", seed="0", most="1"):
    """the best vacua with the hidden SU(3) alone: late triplets, octets, weak triplets and the meeting of the forces; stored"""
    v = load(name); Q.m68 = lambda: v; _, S = Q.sets(); f = B.HERE / "build_sixthree_points.json"; R = json.loads(f.read_text()) if f.exists() else {}
    for n in map(int, sets_.split(",")):
        E, (h, t) = S[n]; B.setp(v, h); v.t = t; s, out, _ = solve(v, list(E), int(seed), float(secs), float(cap), 0.05, 8); L = []
        for p in out:
            q = look(v, s, p)
            if q["light"] == 2 and q["eaten"] == [3, 3]: L.append((late(v, s, p), q, p))
        for w, q, p in sorted(L, key=lambda z: -z[0][3].min())[: int(most)]:
            put(v, list(E), p); m, _, mv, g = triplets(v, s, v.on, v.val); q["heavy"], q["bosons"] = m[:3].tolist(), mv.tolist(); P = rebate(q, w); vis, y = visible(v)
            print(f"{name} set {n} | largest {q['largest']} fields {q['on']} extra U(1)s {q['extra']} check {g:.0e} | hidden {[f'{x:.0e}' for x in [*m[:3], *w[3]]]} P {P:.0e} | " + "; ".join(f"{k} " + " ".join(f"{x:.0e}" for x in z) for k, z in vis.items()), "|", y, flush=True)
            R[f"{name} {n} {seed}"] = dict(parity=int(h), top=list(map(int, t)), fields=list(map(int, v.on)), re=v.val.real.tolist(), im=v.val.imag.tolist(), extra=q["extra"], hidden=[*m[:3].tolist(), *w[3].tolist()], P=P, visible=vis, miss={f"{k:.0e}": z for k, z in y.items()}); f.write_text(json.dumps(R))


def orders(name, nset="0"):
    """least number of values, with every allowed field on, that gives a mass to the octets, the weak triplets and the lone hidden triplets of the 15s; and what each octet or triplet is made of"""
    v = load(name); g = v.h_; Q.m68 = lambda: v; _, S = Q.sets(); E, (h, t) = S[int(nset)]; E = list(E); B.setp(v, h); v.t = t; lab = lambda x: v.lab(x)
    print("SU(6) matter with more than one box:", [(g.name[m], len(g.mem[m]), lab(min(g.mem[m].values()))) for m in g.mem if m in g.name and g.name[m][2] > 0.9])
    for k in ("octet", "triplet"):
        rows = [r for r in G.vectors(v) if tuple(r[2]) == B.ALL[k]]
        for p in (1, 0):
            A, Z = G.sel(v, B.ALL[k], p), G.sel(v, B.neg(B.ALL[k]), p)
            if not A: continue
            print(" ", k, "matter odd" if p else "matter even", len(A), "bosons", sum(r[3] == p for r in rows), [lab(x) for x in A], "on" if set(A) & set(E) else "")
            L = {(lab(a), lab(b)): G.least(v, E, (a, b), tl=3)[0] for a in A for b in Z}; print("     ", L, flush=True)
    A, Z = max(B.hsect(v).values(), key=lambda z: len(z[0])); W = [[x for x in L if g.name[int(g.of[x])][2] > 0.9] for L in (A, Z)]
    for i in (0, 1):
        for x in W[i] if len(W[i]) == 2 else []: print("   lone hidden", lab(x), sorted((str(G.least(v, E, (x, y), tl=2)[0]), lab(y)) for y in (Z, A)[i])[:4], flush=True)


def momentum(name):
    """right-moving momentum of every term: +1 for a field of a plane, 1/3 or 2/3 for a class that turns it, 0 for a class that leaves it still; three fields must give (1, 1, 1), and k more fields (1, 1, 1) plus k whole units"""
    v = B.make(23, 6) if name == "M65" else load(name); m = v.m; H3 = 3 * m.N + m.D.sum(2); n = collections.Counter(); key = collections.defaultdict(list)
    assert (H3.sum(1) == 3).all()
    for i, r in enumerate(m.raw.tolist()): key[tuple(r)].append(i)
    for a in range(len(m.raw)):
        for b in range(a, len(m.raw)):
            for c in key.get(tuple((-m.raw[a] - m.raw[b]).tolist()), []):
                if c < b: continue
                y, h = m.right((a, b, c)), tuple(H3[[a, b, c]].sum(0).tolist()); same = len({tuple((H3[z] == 0).tolist()) for z in (a, b, c)}) == 1 and (H3[[a, b, c]] == 0).any()
                n["in our list" if y else "not in our list", "momentum (1,1,1)" if h == (3, 3, 3) else "other momentum", "one still plane" if same else "rest"] += 1
    print(name, "closed charges:", dict(n))
    if name == "M65": tops = [[52, 62, 12]]                                                 # the stored top of its points (build_sisters_points.json)
    else: Q.m68 = lambda: v; tops = sorted({tuple(map(int, t)) for _, (_, t) in Q.sets()[1]})
    print("   tops", len(tops), "with momentum (1,1,1)", sum((H3[list(t)].sum(0) == 3).all() for t in tops))
    if name == "M65": return
    E, (h, t) = Q.sets()[1][0]; B.setp(v, h); v.t = t
    for k, M in Q.U.monomials(v, list(E), 6).items():
        if len(M): x = H3[M].sum(1); print("   terms with", k, "fields", len(M), "; whole units of momentum", bool((x % 3 == 0).all()), "; units over (1,1,1)", sorted(set((x.sum(1) // 3 - 3).tolist())), "least per plane", int(x.min() // 3))


def table():
    """the stored survey in five lines"""
    R = json.loads((B.HERE / "build_sixthree_survey.json").read_text()); d = collections.defaultdict(list)
    for k, z in R.items(): d[k.split()[0]].append((k.split()[1], z))
    for c, L in d.items():
        q = [(n, s) for n, z in L for s in z["sol"]]; print(c, "types", len(L), "with a vacuum", sum(bool(z["sol"]) for _, z in L), "; starts", sum(z["starts"] for _, z in L), "vacua", len(q), "; hidden triplets without mass", dict(sorted(collections.Counter(s["light"] for _, s in q).items())), "; gauge check", max(s["check"] for _, s in q))
        for e in range(4):
            if w := sorted((s["largest"], n) for n, s in q if s["eaten"] == [3, 3] and s["light"] == 2 and s["extra"] == e): print("    two without mass, extra U(1)s", e, ": vacua", len(w), "least largest value and set", w[0])


def chosen(name="53-5", n="0", seeds="0,1"):
    """the string taken to the end: what each kind of pair adds to 1/alpha, the directions that D and F leave free, and whether the rebate moves along them; the first-order mass of the octets"""
    R = json.loads((B.HERE / "build_sixthree_points.json").read_text()); v = load(name); Q.m68 = lambda: v; _, S = Q.sets(); E, (h, t) = S[int(n)]; E = list(E); B.setp(v, h); v.t = t
    A, Z = G.sel(v, B.ALL["octet"], 0), G.sel(v, B.neg(B.ALL["octet"]), 0); c = sorted({x for a in A for b in Z for k, m in [G.least(v, E, (a, b), tl=3)] if k == 1 for x in m}); print("top", [v.lab(x) for x in t], "; fields that would give the octets a mass with one value", [v.lab(x) for x in c])
    for sd in map(int, seeds.split(",")):
        r = R[f"{name} {n} {sd}"]; s = Sys(v, E, 1.4, sd); p = np.zeros(len(E), complex); p[[E.index(a) for a in r["fields"]]] = np.array(r["re"]) + 1j * np.array(r["im"]); z = np.r_[p.real, p.imag]; i = np.nonzero(abs(p) > 1e-4)[0]; on = [E[a] for a in i]
        T = {q: np.array(B.SHIFT[q]) / np.array([5 / 3, 1, 1]) * sum(np.log(1 / max(x, 1e-15)) for x in m) / 2 / np.pi for q, m in r["visible"].items()}; print(" couplings", sd, "miss", f"{abs(s.f(z)).max():.0e}", "equations F", s.nF, "terms", len(s.T), "; added to 1/alpha (hypercharge, weak, colour) by the pairs", {q: np.round(x, 1).tolist() for q, x in T.items()}, "sum", np.round(sum(T.values()), 1).tolist())
        m = np.r_[i, i + s.k]; J = s.jac(z)[:, m]; w, V = np.linalg.svd(J)[1:]; rk = int((w > 1e-7).sum()); N = V[rk:]; g = np.linalg.matrix_rank(v.X[on], tol=1e-7)
        def heavy(y, p=p, i=i, s=s, on=on):
            q = p.copy(); q[i] += y[: len(i)] + 1j * y[len(i) :]; M, _, mv, _ = triplets(v, s, on, q[i]); return (np.log(M[:3]).sum() - np.log(mv).sum()) / 3
        d = np.array([(heavy(1e-5 * x) - heavy(-1e-5 * x)) / 2e-5 for x in N]); print("    free real directions", len(N), "of which turns of phase", g, "; change of ln P along the free directions (per unit value)", f"{np.linalg.norm(d):.1f}", "; those fields that are on:", [v.lab(x) for x in c if x in on], "; P", f"{r['P']:.1e}")
        print("    on", {v.lab(a): round(float(abs(x)), 3) for a, x in zip(on, p[i], strict=True)})


def fifteen():
    """the 15s of the hidden SU(6): of M65 without the third operation, with their weights under the rest and the products of three that charges, planes and SU(6) allow; and of its daughters"""
    for name in ("M65", "53-1", "M68", "53-4", "53-5"):
        v = B.make(23, 6) if name == "M65" else load(name); g = Group(v, v.f.roots[v.K]) if name == "M65" else v.h_; one = lambda m, g=g: min(g.mem[m].values()); f = [m for m in g.mem if g.name.get(m) and g.name[m][2] > 1.2]; print(name, "; 6 or 6bar", sum(bool(g.name.get(m)) and 0.5 < g.name[m][2] < 0.9 for m in g.mem), "; 15 or 15bar", len(f))
        for m in f: x = v.X[one(m)] - g.P[one(m)]; print("    ", v.lab(one(m)), "weight outside SU(6), nonzero entries", {i: round(float(z), 2) for i, z in enumerate(x) if abs(z) > 1e-3})
        print("     15 15 15 allowed:", [[v.lab(one(m)) for m in t] for t in itertools.combinations_with_replacement(f, 3) if (x := g.tensors(t)) and any(v.m.right(z) and not np.any(v.m.raw[list(z)].sum(0)) for y in x for z in y)], flush=True)


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); dict(window=window, recheck=recheck, survey=survey, best=best, whole=whole, orders=orders, momentum=momentum, table=table, chosen=chosen, fifteen=fifteen)[sys.argv[1]](*sys.argv[2:])
