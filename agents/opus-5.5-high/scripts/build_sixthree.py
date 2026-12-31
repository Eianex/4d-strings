# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-sixthree: hidden SU(6) broken to SU(3) with everything heavy in the vacuum (report build-sixthree.md)

window : masses of the octets and triplets that make the measured forces meet at the string, before any string is looked at
"""
import collections
import contextlib
import hashlib
import io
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

    def __init__(g, v):
        g.v = v; fac = [v.f.roots[np.asarray(c)] for c in B.comps(v.s)]; g.roots = np.vstack(fac); h = np.random.default_rng(3).normal(size=22); pos = g.roots[g.roots @ h > 0]; key = {tuple(np.round(r, 4).tolist()) for r in pos}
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
    """the first string of the class, with its hidden group"""
    i, a = CLS[name]; (_, L) = Q.survivors(i)[a]; v = Q.make(i, *L[0]); v.i = name; v.g = Group(v); return v


class Sys(Q.Exact):
    """D = 0 in every hidden direction and F = 0 up to five fields; one random strength per invariant"""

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

        k = s.k; s.Ti, s.Tc = np.array([z[0] for z in s.T], int), np.array([z[2] for z in s.T]); s.Ty = np.array([z[1] + [k] * (4 - len(z[1])) for z in s.T], int).reshape(-1, 4); Z = [(n, *z) for n, L in enumerate(s.R.values()) for z in L]; s.Rn, s.Rx, s.Ry, s.Re = (np.array([z[i] for z in Z], float if i == 3 else int) for i in range(4))

    def f(s, z):
        p = np.r_[z[: s.k] + 1j * z[s.k :], 1]; F, R = np.zeros(s.nF, complex), np.zeros(max(1, len(s.R)), complex); np.add.at(F, s.Ti, s.Tc * p[s.Ty].prod(1)); np.add.at(R, s.Rn, s.Re * p[s.Rx].conj() * p[s.Ry]); return np.r_[s.J @ abs(p[:-1]) ** 2 - s.d, F.real, F.imag, R.real, R.imag, [max(0.0, b - abs(p[i]) ** 2) for i, b in s.low]]

    def jac(s, z):
        k = s.k; p = np.r_[z[:k] + 1j * z[k:], 1]; F, R = np.zeros((s.nF, k + 1), complex), np.zeros((max(1, len(s.R)), 2 * k), complex); V = p[s.Ty]
        for i in range(4): np.add.at(F, (s.Ti, s.Ty[:, i]), s.Tc * np.delete(V, i, 1).prod(1))
        F = F[:, :k]; a, b = s.Re * p[s.Ry], s.Re * p[s.Rx].conj(); np.add.at(R, (s.Rn, s.Rx), a); np.add.at(R, (s.Rn, k + s.Rx), -1j * a); np.add.at(R, (s.Rn, s.Ry), b); np.add.at(R, (s.Rn, k + s.Ry), 1j * b); q = p[:-1]
        return np.vstack([np.c_[2 * s.J * q.real, 2 * s.J * q.imag], np.c_[F.real, -F.imag], np.c_[F.imag, F.real], R.real, R.imag, s.jlow(q)])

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
    print("lattice signs that do not close", v.g.check()); g = v.g; print("hidden multiplets charged (norm of the weights, states)", dict(collections.Counter((g.name[m][2], len(q)) for m, q in g.mem.items() if g.name[m][2] > 0)))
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


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); dict(window=window, recheck=recheck, survey=survey)[sys.argv[1]](*sys.argv[2:])
