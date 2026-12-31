# ruff: noqa: E501, E701, E702, E731, E741, N803, N806
r"""build-m65two: M65 itself with its hidden SU(6) broken to SU(2), every root counted, F to eight fields (report build-m65two.md)

charges : parities and tops, fields on with D = 0, WHOLE FORCES LEFT (every root), extra U(1)s, pairs without mass up to three values; and the old points of M65
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/build_m65two.py <command>
"""
import collections
import functools
import json
import sys
import time

import build_m70two as M
import numpy as np

R, Z, G, Q, B, C = M.R, M.Z, M.G, M.Q, M.B, collections.Counter
SETS = B.HERE / "build_m65two_sets.json"


@functools.cache
def m65(n=2):
    """M65 in the form the later programs read; hidden group kept = SU(n), n = 2: the SU(2) of one root of SU(6), all alike"""
    v = B.make(23, 6 if n == 2 else n); v.t0, v.PD, v.an = 0.0, v.X, np.zeros(v.n)
    if n == 2: r = v.f.roots[v.K][0]; v.K = [int(i) for i in np.nonzero(abs(abs(v.f.roots @ r) - 2) < 1e-6)[0]]; assert len(v.K) == 2; v.kr = 1; v.ch = abs(v.X @ r) > 1e-6
    return v


def whole(v, E):
    """every root of the string that the values E leave, hidden group kept apart: {(roots in the piece, touches our charges): number}"""
    r = v.f.roots; r = r[(abs(r @ v.X[list(E)].T) < 1e-6).all(1) & (abs(r @ r[v.K].T) < 1e-6).all(1)]; out, todo = C(), set(range(len(r)))
    while todo:
        c, st = set(), [min(todo)]
        while st:
            a = st.pop()
            if a not in c: c.add(a); st += np.nonzero(abs(r[a] @ r.T) > 1e-6)[0].tolist()
        todo -= c; out[len(c), bool((abs(r[sorted(c)] @ v.s.D.T) > 1e-6).any())] += 1
    return dict(out)


def extra(v, E): return 22 - 4 - v.kr - int(np.linalg.matrix_rank(v.X[list(E)], tol=1e-7))


@functools.cache
def sets():
    """(fields, parity, top) with three odd of each family, both joins on and D = 0; one per set of fields"""
    v = m65()
    if SETS.exists(): return [(tuple(E), h, tuple(t)) for E, h, t in json.loads(SETS.read_text())]
    H = np.array([0], dtype=np.int64); s, f = v.s, v.f; seen, had, out = set(), set(), []; t0 = time.time()
    for q in v.ns: H = np.concatenate([H, H ^ q])
    sg = [np.array([int(m) * ((tuple(w) == tuple(v.o * x for x in z)) - (tuple(w) == tuple(-v.o * x for x in z))) for w, m in zip(s.w.tolist(), f.m, strict=True)]) for z in B.KIND.values()]
    for h in H.tolist():
        p = G.par(v.bits & h)
        if any((g * p).sum() != 3 or (g * (1 - p)).sum() for g in sg): continue
        B.setp(v, h); k = tuple(v.even)
        if k in had or len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(k)}) < 2: continue
        had.add(k)
        for t in B.tops(v):
            off = set().union(*B.eats(v, t)); L = tuple(x for x in k if x not in off)
            if L in seen: continue
            seen.add(L)
            if len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(L)}) < 2: continue
            E = Q.flat(v, L)
            if len({bool(v.w1[j[0], :2].any()) for j in v.joins if set(j) <= set(E)}) == 2: out.append((tuple(map(int, E)), int(h), tuple(map(int, t))))
        if time.time() - t0 > 100: print("STOPPED"); break
    print("parities", len(H), "different even sets", len(had), "with a top tried", len(seen), "kept", len(out), "seconds", round(time.time() - t0)); SETS.write_text(json.dumps(out)); return out


def late(v, E, kmax=3):
    """pairs with a mass up to 1, 2, 3 values by charges and planes, and all of them; - = odd"""
    rng = np.random.default_rng(1); r = {}; A, Y = max(B.hsect(v).values(), key=lambda z: len(z[0]))
    for k, p, a_, y_ in [("hidden", 0, list(A), list(Y))] + [(k, p, G.sel(v, z, p), [b for b in G.sel(v, B.neg(z), p) if b != v.t[2]]) for k, z in B.ALL.items() for p in (1, 0)]:
        if not a_ or not y_: continue
        T = G.terms(v, E, [(a, b) for a in a_ for b in y_], kmax); D = np.full((len(a_), len(y_)), 99); W = rng.uniform(.5, 1.5, D.shape)
        for j, (m, _) in T.items(): D[j // len(y_), j % len(y_)] = m
        r[k + ("-" if p else "")] = (*(int(np.linalg.matrix_rank(np.where(D <= m, W, 0))) for m in range(1, kmax + 1)), min(len(a_), len(y_)))
    return r


def charges(secs="70"):
    v = m65(); N = np.nonzero(v.neu & ~v.ch)[0].tolist(); F = Q.flat(v, N); print("M65: every neutral field, hidden SU(2) kept:", len(N), "on", len(F), "whole forces left", whole(v, F), "extra U(1)s", extra(v, F)); L = sets(); d = collections.defaultdict(list)
    for n, (E, _, t) in enumerate(L): d[len(E), extra(v, E), str(whole(v, E)), v.lab(t[0]).split(":")[1][0]].append(n)
    print("sets", len(L), "kinds (fields, extra U(1)s, whole forces left, class of the Q of the top): number, first")
    for k, z in sorted(d.items(), reverse=True): print("  ", k, len(z), z[0])
    P = json.loads((B.HERE / "build_sisters_points.json").read_text())
    for k in ("su4", "su3", "late"): u = B.make(23, P[k]["hidden"]); u.t0 = 0; print("old point", k, "whole forces left", whole(u, P[k]["fields"]), "extra U(1)s", extra(u, P[k]["fields"]), flush=True)
    t0 = time.time()
    for k, z in sorted(d.items(), reverse=True):
        if k[2] != "{}" or time.time() - t0 > float(secs): continue
        E, h, t = L[z[0]]; B.setp(v, h); v.t = t; print("   set", z[0], "top", [v.lab(x) for x in t], k[:2], late(v, list(E)), flush=True)


STORE = B.HERE / "build_m65two_points.json"


@functools.cache
def ready(n):
    v = m65(); E, h, t = sets()[int(n)]; B.setp(v, h); v.t = t
    if not hasattr(v, "g"): v.g = Z.Group(v, v.f.roots); v.h_ = Z.Group(v, np.array([r for r in v.f.roots if (abs(r @ v.s.D.T) < 1e-6).all()]))
    return v, list(E)


def look(v, s, p):
    """what a point leaves"""
    a = [s.E[x] for x in np.nonzero(abs(p) > 1e-4)[0]]; m, n, mv, g = s.masses(p); jo = Counter_(v, a); return dict(on=len(a), big=int((abs(p) > .03).sum()), largest=round(float(abs(p).max()), 2), joins=jo, extra=extra(v, a), whole=str(whole(v, a)), eaten=n, hidden=[float(f"{x:.0e}") for x in m], check=float(f"{g:.0e}"))


def Counter_(v, a): return dict(C("colour" if v.w1[j[0], :2].any() else "weak" for j in v.joins if set(j) <= set(a)))


def vac(n="18", seed="0", secs="60", cap="0.8", least="0.05", half="0.5"):
    """vacua from random starts, D = 0 and F = 0 with the products of three and six fields (there are none of 4, 5, 7 or 8); one weak and one colour join held on"""
    v, E = ready(n); t0 = time.time(); s = M.Six(v, E, int(seed)); print("set", n, "couplings", seed, "fields", len(E), "terms of F", len(s.Ti), "equations", s.nF, "sets of six", s.kinds, "seconds", round(time.time() - t0), flush=True); J = [j for j in v.joins if set(j) <= set(E)]; W, K = ([j for j in J if bool(v.w1[j[0], :2].any()) == z] for z in (False, True)); rng = np.random.default_rng(int(seed)); hist, i, D = [], 0, json.loads(STORE.read_text()) if STORE.exists() else {}; t0 = time.time(); seen = C()
    while time.time() - t0 < float(secs):
        on = W[i % len(W)], K[(i // len(W)) % len(K)]; s.low = [(E.index(j[0]), float(least) ** 2) for j in on]; i += 1; z, e = Z.newton(s, rng.uniform(-float(half), float(half), 2 * s.k), float(cap), 150); hist.append(float(f"{e:.0e}"))
        if e > 1e-11: continue
        p = z[: s.k] + 1j * z[s.k :]; q = look(v, s, p); q["free"] = 2 * s.k - int((np.linalg.svd(s.jac(z))[1] > 1e-7).sum()); key = str({k: q[k] for k in ("on", "joins", "extra", "whole")}); seen[key] += 1
        if seen[key] == 1: print("   vacuum", q, flush=True)
        D[f"{n} {seed} {i}"] = dict(re=p.real.tolist(), im=p.imag.tolist(), look=q)
    STORE.write_text(json.dumps(D)); print("   joins allowed weak", len(W), "colour", len(K), "starts", i, "vacua", sum(x < 1e-11 for x in hist), "least misses", sorted(hist)[:6], "kinds", len(seen))


def rebate(v, s, p):
    m, n, mv, _ = s.masses(p); return float((np.prod(m) / np.prod(mv)) ** 0.5), float(m.min())


def forces(keys="", seeds="4", floor="1e-5"):
    """gravitino = superpartners, 1/alpha and what each force misses at the stored vacua without extra forces and with every hidden doublet above the floor (or at the keys given)"""
    D = json.loads(STORE.read_text()); old = {}
    for key in keys.split(",") if keys else [k for k, z in D.items() if z["look"]["extra"] == 0 and z["look"]["whole"] == "{}" and min(z["look"]["hidden"]) > float(floor)]:
        n, sd = key.split()[:2]; v, E = ready(n); old[n, sd] = s = old.get((n, sd)) or M.Six(v, E, int(sd)); p = np.array(D[key]["re"]) + 1j * np.array(D[key]["im"]); P, lo = rebate(v, s, p); Z.put(v, E, p); print(key, D[key]["look"]["joins"], "largest", D[key]["look"]["largest"], "P", f"{P:.0e}", "lightest hidden", f"{lo:.0e}", flush=True)
        for c in map(int, seeds.split(",")):
            t0 = time.time(); q = Z.Vis(v, c)
            for nm, g in M.GAU.items():
                m, x, y = M.selfsame(v, q, P, g); w = R.meeting(v, m, 4, g(m), q)[2]; print("   masses", c, nm, "| gravitino = superpartners", f"{m:.1e}", "1/alpha", x, "missing (hypercharge, weak, colour)", y, "spread", round(max(y) - min(y), 1), "| lightest hidden / hidden scale", round(lo / M.grav(x, 2, P)[1] * G.scale(x)[1], 1), flush=True)
            print("      ", {k: u for k, u in w.items() if u}, "not eaten though broken", getattr(q, "odd", set()), "seconds", round(time.time() - t0), flush=True)


def quick(s):
    """the hidden masses of Six.masses with every table made once: p -> (ln P, lightest)"""
    v = s.v; pos = {a: i for i, a in enumerate(s.E)}; A, Y = max(B.hsect(v).values(), key=lambda z: len(z[0])); ia, iy = {a: i for i, a in enumerate(A)}, {a: i for i, a in enumerate(Y)}; T, kp = [], []; G.terms(v, s.E, [(a, b) for a in A for b in Y], 1, kp)
    for j, _, mon in kp: T.append((j // len(Y), j % len(Y), [pos[x] for x in mon], s.c([*mon, A[j // len(Y)], Y[j % len(Y)]])))
    for m, c in s.six.items():
        o = [x for x in m if x not in pos]
        if len(o) == 2 and any(x in ia for x in o) and any(x in iy for x in o): a, b = o if o[0] in ia else o[::-1]; T.append((ia[a], iy[b], [pos[x] for x in m if x in pos], c))
    I = np.array([z[0] * len(Y) + z[1] for z in T]); K = np.array([z[2] + [s.k] * (4 - len(z[2])) for z in T]); c_ = np.array([z[3] for z in T]); q = np.linalg.svd(v.f.roots[v.K])[2][:1].T; w = v.X[A[0]] @ q; r_ = v.f.roots[(abs(v.f.roots @ q - w) < 2e-3).all(1)]; U = []
    for L, e in ((A, 1), (Y, -1)): il = {a: i for i, a in enumerate(L)}; X = np.zeros((len(r_), len(L), s.k)); [X.__setitem__((n, il[u[0]], pos[o]), u[1]) for n, r in enumerate(r_) for o in s.E if (u := v.g.up(o, e * r)) and u[0] in il]; U.append(X)
    def f(p):
        p1 = np.r_[p, 1]; x = c_ * p1[K].prod(1); D = (np.bincount(I, x.real, len(A) * len(Y)) + 1j * np.bincount(I, x.imag, len(A) * len(Y))).reshape(len(A), len(Y)); W = [X @ p for X in U]; P = [np.linalg.svd(w)[2][len(w) :] for w in W]; m = np.linalg.svd(P[0] @ D @ P[1].T, compute_uv=False)[::2]; b = np.linalg.eigvalsh(W[0] @ W[0].conj().T / 2 + (W[1] @ W[1].conj().T).conj() / 2)[::2]; return float(np.log(m).sum() - np.log(b).sum()) / 2, float(m.min())
    return f


def free(v, s, z, keep):
    """real directions along which D and F stay zero, turns of phase taken out (only the values that are on)"""
    ix = np.r_[keep, np.array(keep) + s.k]; J = s.jac(z)[:, ix]; w, V = np.linalg.svd(J)[1:]; N = V[int((w > 1e-7).sum()) :]; X = v.X[[s.E[i] for i in keep]].T; ph = np.hstack([-X * z[np.array(keep) + s.k], X * z[keep]]); ph = np.linalg.svd(ph)[2][: np.linalg.matrix_rank(X, tol=1e-7)]; N = N - N @ ph.T @ ph; w, V = np.linalg.svd(N)[1:]; return V[: int((w > 1e-6).sum())], len(ph), ix


def walk(key, secs="95", goal="6.7", cseed="4", gau="gauginos 1/20", store="moved", step=".06", hold="1"):
    """from a stored vacuum along the free directions, D = F = 0 kept: gravitino = superpartners up to 10^goal GeV and the three forces together; how many free directions and how steep"""
    n, sd = key.split()[:2]; v, E = ready(n); D = json.loads(STORE.read_text()); s = M.Six(v, E, int(sd)); z = np.r_[D[key]["re"], D[key]["im"]]; p = z[: s.k] + 1j * z[s.k :]; keep = np.nonzero(abs(p) > 1e-4)[0].tolist(); Z.put(v, E, p); q = Z.Vis(v, int(cseed)); on = list(v.on); g = M.GAU[gau]; t0 = time.time(); s.low = [(E.index(j[0]), .0025) for j in v.joins if set(j) <= set(on)] if int(hold) else []
    def put(z): v.on = on; v.val = (z[: s.k] + 1j * z[s.k :])[keep]; v.S = abs(v.val)
    qk = quick(s); lnP = lambda z: qk(z[: s.k] + 1j * z[s.k :])
    def miss(z, x, ms):
        put(z); _, Ms = G.scale(x); sp = q.spec(v.S * Ms / Q.MP, x); return G.bare(x, ms, g(ms)) / np.array([5 / 3, 1, 1]) - sum(R.SHF[k] * (np.log(Ms / np.clip(a, ms, Ms)).sum() - 2 * np.log(Ms / np.clip(b, ms, Ms)).sum()) / 2 / np.pi for (k, _), (a, b) in sp.items()) - x
    def state(z): put(z); a, lo = lnP(z); m, x, y = M.selfsame(v, q, np.exp(a), g); return m, x, y, a, lo
    best = None; h = 1e-6
    for it in range(400):
        m, x, y, a, lo = state(z); sp = max(y) - min(y); N, ph, ix = free(v, s, z, keep)
        if it == 0: print(key, "values on", len(keep), "free real directions", len(N), "besides", ph, "turns of phase", flush=True)
        if it % (5 if float(step) > .03 else 20) == 0: print("   step", it, "m", f"{m:.1e}", "1/alpha", x, "missing", y, "spread", round(sp, 2), "P", f"{np.exp(a):.0e}", "lightest hidden", f"{lo:.0e}", round(time.time() - t0), flush=True)
        c = max(0, float(goal) - np.log10(m)) + max(0, sp - .3)
        if best is None or c < best[0]: best = (c, z.copy())
        if c < .05 or time.time() - t0 > float(secs): break
        f0 = miss(z, x, m); d = np.zeros((len(N), 4))
        for i, u in enumerate(N): w = z.copy(); w[ix] += h * u; r = (miss(w, x, m) - f0) / h; d[i] = [r[1] - r[2], r[0] - (r[1] + r[2]) / 2, (lnP(w)[0] - a) / h, r.mean()]
        A = np.array([d[:, 0], d[:, 1], d[:, 2] - np.pi / 2 * d[:, 3]]); want = np.array([-(f0[1] - f0[2]), -(f0[0] - (f0[1] + f0[2]) / 2), max(0, float(goal) - np.log10(m)) * 2.3 * 2.2])      # ln m = ln P - pi x / 2 along the walk, x follows the mean
        if it == 0: print("   per unit of value: weak less colour", round(float(np.linalg.norm(d[:, 0])), 1), "hypercharge less both", round(float(np.linalg.norm(d[:, 1])), 1), "ln of the gravitino", round(float(np.linalg.norm(A[2])), 1), flush=True)
        a_ = A.T @ np.linalg.solve(A @ A.T + 1e-6 * np.eye(3), want); a_ *= min(1, float(step) / np.linalg.norm(a_)); w = z.copy(); w[ix] += a_ @ N; w, e = Z.newton(s, w, .82, 40)
        if e > 1e-11: print("   lost", e); break
        z = w
    z = best[1]; m, x, y, a, lo = state(z); p = z[: s.k] + 1j * z[s.k :]; w = R.meeting(v, m, 4, g(m), q)[2]; L = look(v, s, p); print("   END m", f"{m:.1e}", "1/alpha", x, "missing", y, "P", f"{np.exp(a):.0e}", "lightest hidden / hidden scale", round(lo / M.grav(x, 2, np.exp(a))[1] * G.scale(x)[1], 1), "distance", round(float(np.linalg.norm(z - np.r_[D[key]["re"], D[key]["im"]])), 2), "miss of D and F", f"{abs(s.f(z)).max():.0e}", L, "\n     ", {k: u for k, u in w.items() if u}); D[f"{key} {store}"] = dict(re=p.real.tolist(), im=p.imag.tolist(), look=L, m=m, x=x, missing=y, masses=w); STORE.write_text(json.dumps(D))


if __name__ == "__main__":
    print("==", *sys.argv[1:], flush=True); globals()[sys.argv[1]](*sys.argv[2:])
