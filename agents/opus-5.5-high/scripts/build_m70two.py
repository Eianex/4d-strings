# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-m70two: M70 with its hidden SU(6) broken to SU(2) instead of SU(3) (report build-m70two.md)

window : before any vacuum: 1/alpha asked by the brake of SU(2) and SU(3), and 1/alpha left by three light families of E6 (two loops)
many SEED SECS : vacua and the meeting of the forces, stored; hidden KEYS, same KEYS : the late doublets, the rebate, and gravitino = superpartners; flow KEY : free directions
proton, exotic : what S and the neutrinos allow; singlets KEY : sign of their masses squared
left, before, two, hyper : WHOLE FORCES THAT THE VALUES LEAVE (the check that closes M70); the meeting printed by many, same and flow leaves out the bosons of the right SU(3)
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m70two.py <command>
"""
import collections
import functools
import itertools
import json
import sys
import time

import build_sixthree as Z
import build_trio as R
import numpy as np
from scipy.optimize import brentq

G, Q, B, C = Z.G, Z.Q, Z.B, collections.Counter; STORE = B.HERE / "build_m70two_points.json"
B0 = np.array([33 / 5, 1, -3]); BB = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])                          # MSSM
D0, DD = np.array([2 / 5, 0, 1]), np.array([[8 / 75, 0, 32 / 15], [0, 0, 0], [4 / 15, 0, 34 / 3]])                                     # one pair D + Dc
L0, LL = np.array([3 / 5, 1, 0]), np.array([[9 / 25, 9 / 5, 0], [3 / 5, 7, 0], [0, 0, 0]])                                              # one more pair of doublets


def grav(x, N, P=1.0):
    """gravitino (GeV) of one hidden SU(N) at level one below two copies of our forces; P = the rebate; and the hidden scale"""
    M, a = G.scale(x)[1], np.pi * x / N; return P * M**3 / Q.MP**2 * np.exp(-a) * 2 * a / np.sqrt(x / 4 / np.pi), M * (P * np.exp(-a)) ** (1 / 3)


def asked(m, N, P=1.0): return brentq(lambda x: np.log(grav(x, N, P)[0] / m), 1.5, 90)


def loops(x, ms, mf, nd=3, nl=2):
    """1/alpha (hypercharge / (5/3), weak, colour) at the string for nd pairs D and nl pairs of doublets at ms: one loop, and with the second loop of the pairs and of the known part above ms"""
    M = G.scale(x)[1]; one = G.bare(x, ms, mf) / np.array([5 / 3, 1, 1]); t = np.log(M / ms); b, bb = B0 + nd * D0 + nl * L0, BB + nd * DD + nl * LL; one_ = one - (nd * D0 + nl * L0) * t / 2 / np.pi
    def second(b, bb):
        y0 = one + B0 * t / 2 / np.pi; y = y0.copy(); n = 400; d = np.zeros(3)
        for _ in range(n): k = -bb @ (1 / y) / 8 / np.pi**2; y = y + t / n * (-b / 2 / np.pi + k); d += t / n * k
        return d
    return one_, one_ + second(b, bb) - second(B0, BB)


def window():
    print("1/alpha asked by the brake, two copies of ours, rebate P = 1, prefactor 1; then with prefactor 3 and 1/3")
    for N in (2, 3): print(f"  SU({N})", {f"{m:.0e}": [round(asked(m, N, p), 1) for p in (1, 3, 1 / 3)] for m in (1e6, 1e7, 1e8)}, "; hidden scale (GeV; over the string)", {f"{m:.0e}": [f"{(h := grav(asked(m, N), N)[1]):.0e}", f"{h / G.scale(asked(m, N))[1]:.0e}"] for m in (1e6, 1e8)})
    print("  SU(2) with a rebate, gravitino 1e7:", {p: round(asked(1e7, 2, p), 1) for p in (1, .1, .01, 1e-3)})
    print("three light families of E6 (three D, two more pairs of doublets at the superpartner scale), nothing else: 1/alpha fixed by hypercharge alone, and the three at that point; one and two loops")
    for ms in (1e6, 1e7, 1e8):
        for nm, mf in (("gauginos 3 TeV", 3e3), ("1/20", ms / 20)):
            r = []
            for i in (0, 1): x = brentq(lambda x, i=i: loops(x, ms, mf)[i][0] - x, 4, 60); r.append((round(x, 1), np.round(loops(x, ms, mf)[i], 1).tolist()))  # noqa: B023
            print(f"   {ms:.0e} {nm}", *r, "; SU(2) asks", round(asked(ms, 2), 1))
        print("     without them, one loop", round(brentq(lambda x: loops(x, ms, 3e3, 0, 0)[0][0] - x, 4, 60), 1))  # noqa: B023


@functools.cache
def m70():
    """M70 with the parity and the top of its report; hidden force kept = the SU(2) of one root of SU(6) (all its roots are alike); fields: neutral even ones, less those that give a first-order mass to the top or its Higgs, largest set with D = 0"""
    _, h, t = R.sets("3")[48]; v = R.load("3"); r = v.s.roots[v.K][0]; v.K = [int(i) for i in np.nonzero(abs(abs(v.s.roots @ r) - 2) < 1e-6)[0]]; assert len(v.K) == 2; v.kr = 1; v.ch = abs(v.X @ r) > 1e-6; B.setp(v, h); v.t = t
    off = set().union(*B.eats(v, t)); E = [int(a) for a in Q.flat(v, [a for a in v.even if a not in off])]; return v, E


def doublets(v, E, val, s=None, kmax=3):
    """masses of the hidden doublets not eaten (each pair once; string units), number eaten, heavy bosons squared (each once), gauge check"""
    m, n, mv, g = Z.triplets(v, s, E, val, kmax); return m, n, mv, g


def many(seed="0", secs="30", least="0.05", cap="0.8"):
    """vacua from random starts (every pair of joins in turn); what they leave; the ones with both joins, two U(1)s and only the four late pairs are measured and all listed; the ones measured are stored"""
    v, E = m70(); t0 = time.time(); s = Z.Sys(v, E, 1.4, int(seed)); J = [j for j in v.joins if set(j) <= set(E)]; W, K = ([j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)); rng = np.random.default_rng(int(seed)); c, L, i = C(), [], 0
    while time.time() - t0 < float(secs):
        s.low = [(E.index(W[i % len(W)][0]), float(least) ** 2), (E.index(K[(i // len(W)) % len(K)][0]), float(least) ** 2)]; i += 1; z, e = Z.newton(s, rng.uniform(-float(cap), float(cap), 2 * s.k), float(cap), 80)
        if e > 1e-11: c["no solution"] += 1; continue
        p = z[: s.k] + 1j * z[s.k :]; a = np.nonzero(abs(p) > 1e-4)[0]; on = [E[x] for x in a]; ex = 22 - 4 - 1 - int(np.linalg.matrix_rank(v.X[on], tol=1e-7)); m, n, mv, _ = doublets(v, on, p[a], s); q = int((m < 1e-6).sum()) // 2; c[f"late pairs {q}, U(1)s {ex}"] += 1
        if q <= 4 and ex == 2 and n == [8, 8]: L.append((p, m[::2], mv[::2]))
    print("couplings", seed, "fields", len(E), "F", s.nF, "terms", len(s.T), "starts", i, dict(sorted(c.items())), flush=True); D = json.loads(STORE.read_text()) if STORE.exists() else {}; out = []
    for p, m, mv in L:
        if time.time() - t0 > 3 * float(secs): print("measured", len(out), "of", len(L)); break
        Z.put(v, E, p); x, y, w = R.meeting(v, 3e7); out.append((x, y, float(f"{m[m > 1e-6].min():.0e}"), {k: q[-3:] for k, q in w.items() if "boson" not in k and k in ("L", "triplet", "octet", "Q")})); D[f"{seed} {len(out) - 1}"] = dict(re=p.real.tolist(), im=p.imag.tolist(), fields=E, forces=[x, y], hidden=m.tolist(), bosons=mv.tolist(), masses=w)
    for z in sorted(out, key=lambda z: max(z[1]) - min(z[1])): print("   ", *z)
    STORE.write_text(json.dumps(D))


def point(key):
    v, E = m70(); D = json.loads(STORE.read_text())[key]; p = np.array(D["re"]) + 1j * np.array(D["im"]); return v, E, p, Z.Sys(v, E, 1.4, int(key.split()[0])), D


def late(v, s, E, p, top=34):
    """the four late pairs from the products of four values that join the two blocks: every allowed product among the `top` largest values, largest per pair of doublets, strength one (upper estimate); masses once per pair, P, and all the masses"""
    Z.put(v, E, p); on = v.on; val = v.val; m, _, mv, _ = Z.triplets(v, s, on, val); m, mv = m[::2], mv[::2]; q = np.linalg.svd(v.f.roots[v.K])[2][:1].T; pr = np.round(v.X @ q, 3); A, Y = max(B.hsect(v).values(), key=lambda z: len(z[0])); pos = dict(zip(on, val, strict=True))
    M = np.zeros((len(A), len(Y)), complex); kp = []; G.terms(v, on, [(x, y) for x in A for y in Y], 3, kp)
    for j, _, mon in kp: M[j // len(Y), j % len(Y)] += s.c([*mon, A[j // len(Y)], Y[j % len(Y)]]) * np.prod([pos[x] for x in mon])
    r = v.f.roots[(abs(np.round(v.f.roots @ q, 3) - pr[A[0]]) < 2e-3).all(1)]; N = []
    for L, MM, e in ((A, M.T, 1), (Y, M, -1)): W = np.array([[sum(pos[o] * u[1] for o in on if (u := v.g.up(o, e * z)) and u[0] == x) for x in L] for z in r], complex); _, w, V = np.linalg.svd(np.vstack([MM, W.conj()])); N.append(V[int((w > 1e-6).sum()) :])
    big = sorted(on, key=lambda x: -abs(pos[x]))[:top]; kq = []; G.terms(v, big, [(x, y) for x in A for y in Y], 4, kq); c = np.zeros((len(A), len(Y)))
    for j, k, mon in kq:
        if k == 4: i = j // len(Y), j % len(Y); c[i] = max(c[i], np.prod([abs(pos[x]) for x in mon]))
    w = np.linalg.svd(N[0] @ (c * np.random.default_rng(1).choice([-1, 1], c.shape)) @ N[1].T, compute_uv=False)[::2]; a = np.sort(m)[::-1][: len(m) - len(w)]; return a, w, float((np.prod(a) * np.prod(w) / np.prod(mv)) ** 0.5)


def hidden(keys):
    for key in keys.split(","):
        v, E, p, s, D = point(key); t0 = time.time(); a, w, P = late(v, s, E, p); x, y = D["forces"]; print(key, "1/alpha", x, "missing", y, "| hidden", [f"{z:.0e}" for z in a], "late", [f"{z:.0e}" for z in w], "P", f"{P:.0e}", "| gravitino at that 1/alpha", f"{grav(x, 2, P)[0]:.0e}", "hidden scale over the string", f"{grav(x, 2, P)[1] / G.scale(x)[1]:.0e}", "seconds", round(time.time() - t0), flush=True)


def profile(key):
    v, E, p, s, D = point(key); Z.put(v, E, p); t0 = time.time(); q = Z.Vis(v, 4); t1 = time.time(); r = q.spec(v.S * G.scale(14)[1] / Q.MP, 14.); t2 = time.time(); J = s.jac(np.r_[p.real, p.imag]); w = np.linalg.svd(J)[1]; print("Vis", round(t1 - t0, 2), "spec", round(t2 - t1, 3), "variables", J.shape[1], "rank", int((w > 1e-7).sum()), len(v.on)); _ = r, D


def selfsame(v, q, P, gau):
    """the mass m at which gravitino and superpartners agree: m, 1/alpha, what is missing in each force (one loop above m; the second loop takes 0.3 of 1/alpha more)"""
    f = lambda l: np.log(grav(R.meeting(v, np.exp(l), 4, gau(np.exp(l)), q)[0], 2, P)[0]) - l; a, b = np.log(1e4), np.log(1e14)
    if f(a) < 0: return 1e4, *R.meeting(v, 1e4, 4, 3e3, q)[:2]
    while b - a > .02: c = (a + b) / 2; a, b = (c, b) if f(c) > 0 else (a, c)
    return np.exp(a), *R.meeting(v, np.exp(a), 4, gau(np.exp(a)), q)[:2]


GAU = {"gauginos 1/20": lambda m: max(m / 20, 1e3), "gauginos 3 TeV": lambda m: 3e3}


def same(keys, seeds="4,5"):
    for key in keys.split(","):
        v, E, p, s, D = point(key); _, w, P = late(v, s, E, p); Z.put(v, E, p)
        for sd in map(int, seeds.split(",")):
            q = Z.Vis(v, sd)
            for nm, g in GAU.items(): m, x, y = selfsame(v, q, P, g); print(key, "mass coefficients", sd, nm, "P", f"{P:.0e}", "| gravitino = superpartners", f"{m:.1e}", "GeV, 1/alpha", x, "missing", y, "spread", round(max(y) - min(y), 1), "| lightest hidden over the hidden scale", round(float(min(w) / grav(x, 2, P)[1] * G.scale(x)[1]), 1), flush=True)


def flow(key, steps="25", store=""):
    """are the small masses the draw of the coefficients or a flat direction?  Free directions of D = F = 0 at the point (turns of phase apart), how fast the lightest pairs and the meeting change along them, and a walk inside D = F = 0 that closes the forces"""
    v, E, p, s, D = point(key); Z.put(v, E, p); q = Z.Vis(v, 4); on = [E.index(a) for a in v.on]; ms = 1e7; mf = ms / 20; t0 = time.time(); keep = list(v.on)
    def at(z): v.on = keep; v.val = (z[: s.k] + 1j * z[s.k :])[on]; v.S = abs(v.val); return R.meeting(v, ms, 4, mf, q)
    def fine(z):
        v.on = keep; v.val = (z[: s.k] + 1j * z[s.k :])[on]; v.S = abs(v.val); x = at.x; g, M = G.scale(x); sp = q.spec(v.S * M / Q.MP, x); t = sum(R.SHF[k] * (np.log(M / np.clip(sv, ms, M)).sum() - 2 * np.log(M / np.clip(mv, ms, M)).sum()) / 2 / np.pi for (k, _), (sv, mv) in sp.items()); return G.bare(x, ms, mf) / np.array([5 / 3, 1, 1]) - t - x, {k: np.log10(1e-30 + np.sort(np.concatenate([np.array(sv) / M for (kk, _), (sv, _) in sp.items() if kk == k and len(sv)]))) for k in ("L", "triplet", "octet", "Q", "e")}
    def free(z):
        J = s.jac(z)[:, np.r_[on, np.array(on) + s.k]]; w, V = np.linalg.svd(J)[1:]; N = V[int((w > 1e-7).sum()) :]; ph = np.hstack([-v.X[keep].T * z[np.array(on) + s.k], v.X[keep].T * z[on]]); ph = np.linalg.svd(ph)[2][: np.linalg.matrix_rank(v.X[keep], tol=1e-7)]; N = N - N @ ph.T @ ph; w, V = np.linalg.svd(N)[1:]; return V[: int((w > 1e-6).sum())], len(ph)
    s.low = [(E.index(j[0]), .0025) for j in v.joins if set(j) <= set(E) and abs(p[E.index(j[0])]) > .05][:0]; z = np.r_[p.real, p.imag]; ix = np.r_[on, np.array(on) + s.k]; at.x = at(z)[0]; N, g = free(z); print(key, "fields on", len(on), "; free real directions of D = F = 0", len(N), "besides", g, "turns of phase", flush=True); y0, l0 = fine(z); h = 1e-6; B_ = np.zeros((len(N), 3)); dl = collections.defaultdict(lambda: np.zeros(len(N)))
    for i, n in enumerate(N):
        w = z.copy(); w[ix] += h * n; y, l = fine(w); B_[i] = (y - y0) / h
        for k in l: dl[k][i] = (l[k][3 if k == "L" else 0] - l0[k][3 if k == "L" else 0]) / h                             # L: the first two stay light by their charges
    print("   change per unit of value along the steepest free direction: 1/alpha of the three forces", np.round(np.linalg.norm(B_, axis=0), 1).tolist(), "; powers of ten of the lightest mass", {k: (round(float(10 ** l0[k][3 if k == "L" else 0]), 6), round(float(np.linalg.norm(x)), 1)) for k, x in dl.items()}, flush=True); best = None
    for n in range(int(steps)):
        x, y, _ = at(z); at.x = x; sp = max(y) - min(y)
        if best is None or sp < best[0] - 1e-9: best = (sp, x, y, z.copy())
        if n % 4 == 0: print("   step", n, "1/alpha", x, "missing", y, "spread", round(sp, 2), flush=True)
        if time.time() - t0 > 90 or sp < .25: break
        N, _ = free(z); y0 = fine(z)[0]; d = np.zeros((len(N), 2))
        for i, u in enumerate(N): w = z.copy(); w[ix] += h * u; r = fine(w)[0] - y0; d[i] = [(r[1] - r[2]) / h, (r[0] - (r[1] + r[2]) / 2) / h]
        c = np.array([y0[1] - y0[2], y0[0] - (y0[1] + y0[2]) / 2]); a = -d @ np.linalg.lstsq(d.T @ d, c, rcond=None)[0]; a *= min(1, .1 / np.linalg.norm(a)); w = z.copy(); w[ix] += a @ N; w, e = Z.newton(s, w, .85, 40)
        if e > 1e-10: print("   lost", e); break
        z = w
    x, y, w = at(best[3]); print("   best: 1/alpha", x, "missing", y, "spread", round(best[0], 2), "distance walked", round(float(np.linalg.norm(best[3] - np.r_[p.real, p.imag])), 2), "largest value", round(float(np.abs(best[3][: s.k] + 1j * best[3][s.k :]).max()), 2), {k: u for k, u in w.items() if u}, "miss of D and F", f"{abs(s.f(best[3])).max():.0e}")
    if store: P_ = best[3][: s.k] + 1j * best[3][s.k :]; A = json.loads(STORE.read_text()); m, _, mv, _ = Z.triplets(v, s, keep, P_[on]); A[key + " " + store] = dict(re=P_.real.tolist(), im=P_.imag.tolist(), fields=E, forces=[x, y], hidden=m[::2].tolist(), bosons=mv[::2].tolist(), masses=w); STORE.write_text(json.dumps(A))


def light(v, E):
    """S (neutral, even, charged under the U(1)s that every value leaves), right-handed neutrinos, the light Dc, the D, the light pairs of doublets"""
    q = np.linalg.svd(v.X[E])[2][np.linalg.matrix_rank(v.X[E], tol=1e-7) :]; ours = np.vstack([v.s.D, v.s.roots[v.K][:1]]); u = np.linalg.svd(ours)[2][: np.linalg.matrix_rank(ours, tol=1e-7)]; w, r = np.linalg.svd(q - q @ u.T @ u)[1:]; q = r[: int((w > 1e-7).sum())]
    S = [x for x in v.even if x not in E and (abs(v.X[x] @ q.T) > 1e-5).any()]; e1 = v.X[S[0]] @ q.T; e1 /= np.linalg.norm(e1); q = np.array([e1, [-e1[1], e1[0]]]) @ q; od = np.nonzero(v.neu & ~v.ch & (v.p == 1))[0].tolist(); K = B.KIND
    return q, S, od, G.sel(v, K["d"], 0), G.sel(v, B.neg(K["d"]), 0), G.sel(v, K["L"], 0), G.sel(v, B.neg(K["L"]), 0)


def proton(cap="80"):
    """with the wider set of values of the SU(2) vacuum: least order of everything that could destroy the proton, alone, with S and with the right-handed neutrinos; and the products that the neutrinos bring"""
    v, E = m70(); q, S, od, d0, D, Hd, Hu = light(v, E); K = B.KIND; f3 = lambda x: tuple((np.round(q @ v.X[x], 3) + 0.0).tolist()); print("U(1)s left", len(q), "; S", {v.lab(x): f3(x) for x in S}, "; neutrinos", {v.lab(x): f3(x) for x in od}); Dc = [x for x in d0 if abs(q @ v.X[x])[0] > .5]; hd = [x for x in Hd if abs(f3(x)[1]) > .5]; hu = [x for x in Hu if abs(f3(x)[1]) > .5]; print("light Dc", [v.lab(x) for x in Dc], "Hd", [v.lab(x) for x in hd], "Hu", [v.lab(x) for x in hu])
    o = {k: G.sel(v, K[k], 1) for k in "QudLe"}; F = dict(o, D=D, C=Dc, H=hu, h=hd); t0 = time.time()
    for ks in ("QQQL", "uude", "udd", "QLd", "LLe", "Cud", "CQL", "DQQ", "Due", "Dd", "LH", "hH", "DC"):
        for w, O in (("set", E), ("+S", E + S), ("+S+neutrinos", E + S + od)):
            c, sums = C(), {}
            for x in itertools.product(*[F[k] for k in ks]): sums.setdefault(tuple(np.round(v.X[list(x)].sum(0), 3).tolist()), x)
            for x in sums.values():
                if time.time() - t0 > float(cap): c["not tried"] += 1; continue
                b = -v.X[list(x)].sum(0); a = np.linalg.lstsq(v.X[O].T, b, rcond=None)[0]; c["charge" if abs(v.X[O].T @ a - b).max() > 1e-6 else str(G.least(v, O, x, tl=.5)[0])] += 1
            print("   ", ks, w, dict(c), flush=True)


def exotic():
    """which S gives a mass to which D with one value, which Higgs pairs it reaches"""
    v, E = m70(); q, S, od, d0, D, Hd, Hu = light(v, E); m = v.m; Dc = [x for x in d0 if abs(q @ v.X[x])[0] > .5]
    for s in S: print("  ", v.lab(s), "first order with (Dc, D):", [(v.lab(a), v.lab(b)) for a in Dc for b in D if not np.any(m.raw[[s, a, b]].sum(0)) and m.right((s, a, b))], "(Hd, Hu):", [(v.lab(a), v.lab(b)) for a in Hd for b in Hu if not np.any(m.raw[[s, a, b]].sum(0)) and m.right((s, a, b))])
    for s in od: print("  ", v.lab(s), "first order with (D, d):", [(v.lab(a), v.lab(b)) for a in D for b in G.sel(v, B.KIND["d"], 1) if not np.any(m.raw[[s, a, b]].sum(0)) and m.right((s, a, b))], "(L, Hu):", [(v.lab(a), v.lab(b)) for a in G.sel(v, B.KIND["L"], 1) for b in Hu if not np.any(m.raw[[s, a, b]].sum(0)) and m.right((s, a, b))])
    tot = C()
    for z, o, n in ((K, w, 1) for K, w in [(B.KIND[k], 1) for k in "QudLe"] + [(B.neg(B.KIND[k]), -1) for k in "QudLe"]): tot[str(z)] += len(G.sel(v, z, 1)) + len(G.sel(v, z, 0)); _ = o, n
    R_ = v.s.roots[(abs(v.s.roots @ v.X[E].T) < 1e-6).all(1)]; print("roots that every value leaves", len(R_), "= 6 + 2 of ours + 2 of SU(2):", len(R_) == 10)


def singlets(key="1 7", x="11.8", ms="6e6"):
    """does the coupling of S and of the neutrinos to the light D turn their mass^2 negative between the string and the superpartners?  Universal scalar mass 1, gauginos and A terms left out (one loop); starting strength k0 x ours.  Then values, masses of the two new forces and of the D"""
    v, E, p, s, D_ = point(key); Z.put(v, E, p); x, ms = float(x), float(ms); q, S, od, d0, D, Hd, Hu = light(v, E); m = v.m; Dc = [a for a in d0 if abs(q @ v.X[a])[0] > .5]; d1 = G.sel(v, B.KIND["d"], 1); d1 = [a for a in d1 if abs(q @ v.X[a])[1] > .5]; q_ = Z.Vis(v, 4); A, Y, ent, n, _ = q_.b["d", 0]; M = np.zeros((len(A), len(Y)), complex); u = v.S * G.scale(x)[1] / Q.MP * np.exp(1j * np.angle(v.val))
    for (i, k, mon), z in zip(ent, q_.co["d", 0], strict=True): M[i, k] = z * np.prod(u[mon]) * 3.5 ** (len(mon) - 1)
    side = Y if set(Y) == set(D) else A; M = M if side is Y else M.T; w, V = np.linalg.svd(M)[1:]; N = V[int((w > 1e-9).sum()) :].conj(); print(key, "light D", len(N), "; weight on each D", {v.lab(a): round(float((abs(N[:, i]) ** 2).sum()), 2) for i, a in enumerate(side)}, flush=True); rng = np.random.default_rng(4)
    def tens(Ss, Cs, k0):
        T = np.zeros((len(Ss), len(Cs), len(side)), complex)
        for i, a in enumerate(Ss):
            for k, b in enumerate(Cs):
                for l, c in enumerate(side):
                    if not np.any(m.raw[[a, b, c]].sum(0)) and m.right((a, b, c)): T[i, k, l] = k0 * 1.4 ** rng.uniform(-1, 1) * rng.choice([-1, 1])
        return np.einsum("ikl,al->ika", T, N.conj())
    lab = lambda I: {tuple((np.round(q @ v.X[a], 3) + 0.0).tolist()) for a in I}; g0 = np.sqrt(4 * np.pi / x); M_ = G.scale(x)[1]; mult = [(G.sel(v, B.KIND["Q"], 1)[:1], 18), (G.sel(v, B.KIND["u"], 1)[:1], 9), (d1[:1], 9), (G.sel(v, B.KIND["e"], 1)[:1], 3), (Dc[:1], 9), (D[:1], 9), (S[:1], 3), (od[:1], 3), ([a for a in Hd if abs(q @ v.X[a])[1] > .5][:1], 6), ([a for a in Hu if abs(q @ v.X[a])[1] > .5][:1], 6), ([a for a in G.sel(v, B.KIND["L"], 1) if (q @ v.X[a])[0] < 0][:1], 6)]
    qq = sum(k * np.outer(q @ v.X[a[0]], q @ v.X[a[0]]) for a, k in mult); print("   charges S", lab(S), "neutrinos", lab(od), "; sum of charges squared over the light fields", np.round(qq, 2).tolist())
    b3 = np.array([33 / 5 + 12 / 5, 3, 0.0])
    for k0 in (.7, 1, 1.41):
        a, b = tens(S, Dc, k0 * g0), tens(od, d1, k0 * g0); g = np.array([g0, g0, g0]); gp = np.eye(2) * g0**2; mS, mn, mc, md, mD = (np.eye(3) for _ in range(5)); n = 2000; h = np.log(M_ / ms) / n / 16 / np.pi**2; c_ = lambda f: float((q @ v.X[f]) @ gp @ (q @ v.X[f]))  # noqa: B023
        for _ in range(n):
            gS, gc, gD1 = 3 * np.einsum("ikl,jkl->ij", a, a.conj()), np.einsum("ikl,iml->km", a, a.conj()), np.einsum("ikl,ikm->lm", a, a.conj()); gn, gd, gD2 = 3 * np.einsum("ikl,jkl->ij", b, b.conj()), np.einsum("ikl,iml->km", b, b.conj()), np.einsum("ikl,ikm->lm", b, b.conj()); gD = gD1 + gD2; ga = lambda x, y, z: 16 / 3 * g[2] ** 2 + 4 / 15 * g[0] ** 2 + 2 * (c_(x) + c_(y) + c_(z))  # noqa: B023
            f = lambda T, x, y, z: np.einsum("ij,jkl->ikl", x, T) + np.einsum("km,iml->ikl", y, T) + np.einsum("lm,ikm->ikl", z.T, T)
            da, db = f(a, gS, gc, gD) - a * ga(S[0], Dc[0], D[0]), f(b, gn, gd, gD) - b * ga(od[0], d1[0], D[0]); in3 = lambda T, y, z: 2 * 3 * (np.einsum("ikl,km,jml->ij", T, y, T.conj()) + np.einsum("ikl,lm,jkm->ij", T, z, T.conj())); in1 = lambda T, y, z: 2 * (np.einsum("ikl,ij,jml->km", T, y, T.conj()) + np.einsum("ikl,lm,inm->kn", T, z, T.conj())); inD = lambda T, y, z: 2 * (np.einsum("ikl,ij,jkm->lm", T, y, T.conj()) + np.einsum("ikl,kn,inm->lm", T, z, T.conj())); an = lambda x, y: x @ y + y @ x
            dS, dn, dc, dd, dD = an(gS, mS) + in3(a, mc, mD), an(gn, mn) + in3(b, md, mD), an(gc, mc) + in1(a, mS, mD), an(gd, md) + in1(b, mn, mD), an(gD, mD) + inD(a, mS, mc) + inD(b, mn, md)
            a, b, mS, mn, mc, md, mD = a - h * da, b - h * db, mS - h * dS, mn - h * dn, mc - h * dc, md - h * dd, mD - h * dD; g = g - h * b3 * g**3; gp = gp - h * 2 * gp @ qq @ gp
        ev = lambda z: np.round(np.linalg.eigvalsh((z + z.conj().T) / 2), 2).tolist(); print(f"   start {k0} x ours: mass^2 at the bottom (universal 1): S", ev(mS), "neutrinos", ev(mn), "D", ev(mD), "Dc", ev(mc), "d", ev(md), "; ours", np.round(g, 2).tolist(), "new", np.round(np.sqrt(np.linalg.eigvalsh(gp)), 2).tolist())
        wS, US = np.linalg.eigh((mS + mS.conj().T) / 2); wn, Un = np.linalg.eigh((mn + mn.conj().T) / 2)
        if wS[0] > 0: print("      S stays at zero"); continue
        u1, u2 = q @ v.X[S[0]], q @ v.X[od[0]]; K = np.array([[u1 @ gp @ u1, u1 @ gp @ u2], [u1 @ gp @ u2, u2 @ gp @ u2]]); r = np.linalg.solve(K, -np.array([wS[0], wn[0]])); two = (r > 0).all(); r = r if two else np.array([-wS[0] / K[0, 0], 0])
        W = 2 * (r[0] * np.outer(u1, u1) + r[1] * np.outer(u2, u2)); e = np.linalg.eigvals(gp @ W).real; T = np.hstack([]) if False else None; _ = T; Mm = np.vstack([np.einsum("i,ikl->kl", US[:, 0].conj(), a) * np.sqrt(r[0]), np.einsum("i,ikl->kl", Un[:, 0].conj(), b) * np.sqrt(max(r[1], 0))]); print("      both on" if two else "      S alone", "; values (S, neutrino) over m", np.round(np.sqrt(r), 2).tolist(), "; new forces", np.round(np.sqrt(np.sort(np.abs(e))), 2).tolist(), "; D", np.round(np.linalg.svd(Mm)[1], 3).tolist(), flush=True)


def rest(v, E):
    """roots of the string that every value of E leaves, by their hypercharge and weak or colour charge, without the hidden group kept: {(size of the piece, touches our charges): number}"""
    r = v.s.roots; r = r[(abs(r @ v.X[list(E)].T) < 1e-6).all(1) & (abs(r @ r[v.K].T) < 1e-6).all(1)]; out, todo = C(), set(range(len(r)))
    while todo:
        c, st = set(), [min(todo)]
        while st: a = st.pop(); st += [b for b in np.nonzero(abs(r[a] @ r.T) > 1e-6)[0].tolist() if b not in c and b != a] if a not in c else []; c.add(a)
        todo -= c; out[len(c), bool((abs(r[sorted(c)] @ v.s.D.T) > 1e-6).any())] += 1
    return dict(out)


def left():
    """whole forces that the values leave beside the hidden one: in M70, in the six contents of build-trio with every parity allowed, and in the """
    v, E = m70(); print("M70 with hidden SU(2): (roots, carries our charges): number", rest(v, E)); r = v.s.roots; q = r[(abs(r @ v.X[E].T) < 1e-6).all(1) & (abs(r @ r[v.K].T) < 1e-6).all(1)]; w = v.X @ np.linalg.svd(q)[2][:2].T; ch = (abs(w) > 1e-6).any(1)
    print("   fields charged under it", int(ch.sum()), "without our charges", [v.lab(a) for a in np.nonzero(ch & v.neu)[0]], "; weights of those", {tuple(np.round(w[a], 3).tolist()) for a in np.nonzero(ch & v.neu)[0]}, "; charge under our hypercharge of its bosons (6 = one unit)", np.round(q @ v.s.D[3]).astype(int).tolist())
    print("   can D = 0 switch any of them on, with every neutral field and every parity?", bool(set(Q.flat(v, np.nonzero(v.neu & ~v.ch)[0].tolist())) & set(np.nonzero(ch)[0].tolist())))
    R.load.cache_clear()
    for c in "012345":
        u = R.load(c); u.h2 = 0; N = np.nonzero(u.neu & ~u.ch)[0].tolist(); F = Q.flat(u, N); u.K0 = u.K; print("content", c, "hidden SU(3) kept, every neutral field:", len(F), rest(u, F), end=" | "); u.K = u.K[:0]; u.ch = np.zeros(u.n, bool); F = Q.flat(u, np.nonzero(u.neu)[0].tolist()); r0 = u.s.roots; k = np.zeros((1, 22)); _ = r0, k; u.K = [0]; u.s.roots = np.vstack([np.zeros((1, 22)), r0]); print("everything free:", len(F), {a: b for a, b in rest(u, F).items() if a[0] > 1}, flush=True); R.load.cache_clear()


def before():
    """the stored points of the family of M69 and M68: whole forces that the values leave"""
    D = json.loads((B.HERE / "build_sixthree_points.json").read_text()); v = Z.load("53-5")
    for k, z in D.items(): print("M69", k, rest(v, z["fields"]), flush=True)
    z = json.loads((B.HERE / "build_quiet_point.json").read_text())["M68"]; print("M68", rest(Z.load("M68"), z["fields"]))


def two():
    """the six contents with a hidden SU(2) kept (one root of SU(6), or one of the two whole SU(2)s): fields on with D = 0 (every parity), kinds of join, whole forces left"""
    for c in "012345":
        v = R.load(c); r = v.s.roots; W = [x for n, x, w in Q.forces_of(v.s) if w == "whole"]
        for nm, i in (("root of SU(6)", W[0][0]), ("first whole SU(2)", W[1][0]), ("second whole SU(2)", W[2][0])):
            v.K = [int(a) for a in np.nonzero(abs(abs(r @ r[i]) - 2) < 1e-6)[0]]; ch = abs(v.X @ r[i]) > 1e-6; F = Q.flat(v, np.nonzero(v.neu & ~ch)[0].tolist()); print("content", c, nm, "neutral", int((v.neu & ~ch).sum()), "on", len(F), "kinds of join", len({bool(v.w1[x[0], :2].any()) for x in v.joins if set(x) <= set(F)}), "left", {a: b for a, b in rest(v, F).items()} if F else "-", "extra U(1)s", 22 - 4 - 1 - int(np.linalg.matrix_rank(v.X[F], tol=1e-7)) if F else "-", flush=True)


def hyper():
    """what the whole SU(3) of the right costs: its bosons of hypercharge one stay without mass down to the values of S and of the neutrinos"""
    for x in (12.0, 15.0):
        for m in (1e6, 1e7, 1e8, 1e12): print(f"   1/alpha {x}, broken at {m:.0e} GeV: hypercharge misses by {36 / 5 * np.log(G.scale(x)[1] / m) / 2 / np.pi:.1f} more")
        print("   broken above", f"{np.exp(-2 * np.pi * 5 / 36):.2f} of the string for a miss of one unit")


class Six(Z.Sys):
    """Sys with the products of six fields: there are none of 4, 5, 7 or 8 (every value has the same charge modulo three).  Each is a product of two cubic invariants of the whole group, one strength each; left out: the invariants of two 6bar and four 15 that are not such products"""

    def __init__(s, v, E, seed=0):
        super().__init__(v, E, 1.4, seed); g = v.g; pos = {a: i for i, a in enumerate(E)}; k = s.k; W = Q.U.monomials(v, v.even, 6, 2e8)[6]; sets = sorted({tuple(sorted(int(g.of[a]) for a in x)) for x in W.tolist()}); rng = np.random.default_rng([seed, 6]); memo = {}; s.six = C(); s.kinds = len(sets)
        def cubic(m):
            if m not in memo: memo[m] = g.tensors(m)
            return memo[m]
        for ms in sets:
            for a in {tuple(sorted([tuple(ms[i] for i in I), tuple(ms[i] for i in range(6) if i not in I)])) for I in itertools.combinations(range(6), 3)}:
                for x in cubic(a[0]):
                    for y in cubic(a[1]):
                        c = 1.4 ** rng.uniform(-1, 1) * rng.choice([-1, 1])
                        for p, e in x.items():
                            for q, h in y.items():
                                if sum(z not in pos for z in p + q) <= 2: s.six[tuple(sorted(p + q))] += c * e * h
        ix = {a: s.nF + i for i, a in enumerate(v.even)}; T = []
        old = {a: i for i, a in enumerate(sorted(Q.binomials(v, 5)))}; ix |= old
        for m, c in s.six.items():
            for a in set(m):
                if a in ix:
                    y = list(m); y.remove(a)
                    if all(b in pos for b in y): T.append((ix[a], [pos[b] for b in y], c * m.count(a)))
        s.n3 = len(s.T); s.nF += len(v.even); s.Ti = np.r_[s.Ti, [z[0] for z in T]].astype(int); s.Tc = np.r_[s.Tc, [z[2] for z in T]]; s.Ty = np.vstack([np.c_[s.Ty, np.full(len(s.Ty), k)], np.array([z[1] for z in T], int).reshape(-1, 5)])

    def jac(s, z):
        k = s.k; p = np.r_[z[:k] + 1j * z[k:], 1]; n = s.n3; Ti, Tc, Ty = s.Ti, s.Tc, s.Ty; s.Ti, s.Tc, s.Ty = Ti[:n], Tc[:n], Ty[:n, :4]
        try: J = super().jac(z)
        finally: s.Ti, s.Tc, s.Ty = Ti, Tc, Ty
        F = np.zeros((s.nF, k + 1), complex); V = p[Ty[n:]]
        for i in range(5): np.add.at(F, (Ti[n:], Ty[n:, i]), Tc[n:] * np.delete(V, i, 1).prod(1))
        F = F[:, :k]; a = len(s.J); J[a : a + 2 * s.nF] += np.vstack([np.c_[F.real, -F.imag], np.c_[F.imag, F.real]]); return J

    def masses(s, p):
        """hidden doublets with the products of three and of six fields: (masses not eaten, once per pair; number eaten; bosons squared; gauge check)"""
        v = s.v; pos = {a: z for a, z in zip(s.E, p, strict=True)}; A, Y = max(B.hsect(v).values(), key=lambda z: len(z[0])); ia, iy = {a: i for i, a in enumerate(A)}, {a: i for i, a in enumerate(Y)}; M = np.zeros((len(A), len(Y)), complex); kp = []; G.terms(v, s.E, [(a, b) for a in A for b in Y], 1, kp)
        for j, _, mon in kp: M[j // len(Y), j % len(Y)] += s.c([*mon, A[j // len(Y)], Y[j % len(Y)]]) * np.prod([pos[x] for x in mon])
        for m, c in s.six.items():
            o = [x for x in m if x not in pos]
            if len(o) == 2 and any(x in ia for x in o) and any(x in iy for x in o): a, b = o if o[0] in ia else o[::-1]; M[ia[a], iy[b]] += c * np.prod([pos[x] for x in m if x in pos])
        q = np.linalg.svd(v.f.roots[v.K])[2][:1].T; w = v.X[A[0]] @ q; R = v.f.roots[(abs(v.f.roots @ q - w) < 2e-3).all(1)]; W = [np.array([[sum(pos[o] * u[1] for o in s.E if (u := v.g.up(o, e * r)) and u[0] == a) for a in L] for r in R], complex) for L, e in ((A, 1), (Y, -1))]
        n = [int(np.linalg.matrix_rank(x, tol=1e-6)) for x in W]; P = [np.linalg.svd(x)[2][k:] for x, k in zip(W, n, strict=True)]; return np.linalg.svd(P[0] @ M @ P[1].T, compute_uv=False)[::2], n, np.linalg.eigvalsh(W[0] @ W[0].conj().T / 2 + (W[1] @ W[1].conj().T).conj() / 2)[::2], float(max(abs(W[0] @ M).max(), abs(M @ W[1].T).max()))


def six(seed="1", secs="60", key="", cap="0.8", least="0.05"):
    """vacua with the products of six fields in F, from a stored point (shaken) or from random starts"""
    v, E = m70(); t0 = time.time(); s = Six(v, E, int(seed)); print("couplings", seed, "sets of six multiplets", s.kinds, "monomials", len(s.six), "terms of F", len(s.Ti), "seconds", round(time.time() - t0), flush=True); J = [j for j in v.joins if set(j) <= set(E)]; W, K = ([j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)); rng = np.random.default_rng(int(seed)); D = json.loads(STORE.read_text()); i, hist = 0, []; t0 = time.time()
    if key: z0 = np.r_[D[key]["re"], D[key]["im"]]; print("   miss at", key, f"{abs(s.f(z0)).max():.0e}", flush=True)
    while time.time() - t0 < float(secs):
        if key: z = z0 + rng.normal(size=2 * s.k) * .02 * i; on = [[j for j in L if abs((z0[: s.k] + 1j * z0[s.k :])[E.index(j[0])]) > .0499][0] for L in (W, K)]
        else: z = rng.uniform(-.5, .5, 2 * s.k); on = W[i % len(W)], K[(i // len(W)) % len(K)]
        s.low = [(E.index(j[0]), float(least) ** 2) for j in on]; i += 1; z, e = Z.newton(s, z, float(cap), 150); hist.append(float(f"{e:.0e}"))
        if e > 1e-10: continue
        p = z[: s.k] + 1j * z[s.k :]; m, n, mv, g = s.masses(p); a = [E[x] for x in np.nonzero(abs(p) > 1e-4)[0]]; q = np.linalg.svd(s.jac(z)[: -2 or None])[1]; ex = 17 - int(np.linalg.matrix_rank(v.X[a], tol=1e-7)); print("   vacuum: on", len(a), "largest", round(float(abs(p).max()), 2), "U(1)s", ex, "whole forces left", rest(v, a), "eaten", n, "doublets", [f"{x:.0e}" for x in m], "check", f"{g:.0e}", "free real directions with the turns", 2 * s.k - int((q > 1e-7).sum()), flush=True)
        D = json.loads(STORE.read_text()); D[f"six {seed} {key or 'random'} {i}"] = dict(re=p.real.tolist(), im=p.imag.tolist(), fields=E, hidden=m.tolist(), bosons=mv.tolist(), eaten=n, extra=ex); STORE.write_text(json.dumps(D))
    print("   starts", len(hist), "vacua", sum(x < 1e-10 for x in hist), "misses", sorted(hist)[:12])


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); globals()[sys.argv[1]](*sys.argv[2:])
