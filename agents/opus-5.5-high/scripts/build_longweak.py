# ruff: noqa: E501, E701, E702, E731, E741, B905
r"""build-longweak: are long collisions weak? (report agents/opus-5.5-high/reports/build-longweak.md)

growth        : the numbers r(N) of the right side to N = 31 and the strength of a collision t t t U^n
cone          : the 58 vacua of M65 whose count allows W: is F of three fields and F of six fields zero one by one (then the whole ray is a solution)?  Needs the environment of build_w0.py
orders        : class 53-4 and the others of build_const_scan.json: first order without a common weight and second order (stored results, DATA)
size          : fields a collision needs for a constant of 1e-10 to 1e-8, by value over edge
"""
import collections
import json
import os
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 60


def right(N=31):
    """r(N) from three sigma functions of the hexagonal torus, g2 = 0, g3 = -1/27 (build-allorders): (three corners N = 0, 3, ..; one corner N = 1, 4, ..)"""
    g3 = -mp.mpf(1) / 27; K = N // 2 + 3; c = [mp.mpf(0)] * K; c[3] = g3 / 28
    for k in range(4, K): c[k] = mp.mpf(3) / ((2 * k + 1) * (k - 3)) * mp.fsum(c[m] * c[k - m] for m in range(2, k - 1))
    base = [mp.mpc(0)] * (N + 1)
    for k in range(3, K):
        if 2 * k <= N: base[2 * k] = -c[k] / ((2 * k - 1) * 2 * k)
    def around(p, dp):
        a = [mp.mpc(p), mp.mpc(dp)]
        for k in range(N): a.append(6 * mp.fsum(a[i] * a[k - i] for i in range(k + 1)) / ((k + 1) * (k + 2)))
        L = [mp.mpc(0)] * (N + 1)
        for k in range(N - 1): L[k + 2] = -a[k] / ((k + 1) * (k + 2))
        return L
    def expo(L):
        e = [mp.mpc(1)]
        for n in range(1, len(L)): e.append(mp.fsum(k * L[k] * e[n - k] for k in range(1, n + 1)) / n)
        return e
    d = mp.sqrt(-g3); p0, w = mp.cbrt(mp.mpf(1) / 54), mp.exp(2j * mp.pi / 3)
    f1 = expo([sum(q) for q in zip(base, around(0, d), around(0, -d))]); f0 = expo([sum(q) for q in zip(*(around(p0 * w**k, mp.mpf(1) / 3) for k in range(3)))])
    a = {n: f0[n].real * mp.factorial(n) for n in range(0, N, 3)}; b = {n + 1: f1[n].real * mp.factorial(n + 1) for n in range(0, N - 1, 3)}
    bad = max(abs(x - mp.nint(x)) for x in [*a.values(), *b.values()]); return {n: int(mp.nint(x)) for n, x in a.items()}, {n: int(mp.nint(x)) for n, x in b.items()}, float(bad)


def growth():
    a, b, bad = right(); L = mp.mpf("2.23526"); R3 = mp.mpf("17.1946"); print("r(N) are integers to", f"{bad:.0e}"); print("three corners", a); print("one corner", b)
    print(" n | r^2 | n! | r^2/n! | strength L^n r^2/n! x (S = L^3 u'^3: in the unit of the edge) R^n r^2/n! | naive L^n/n!")
    for n, r in a.items():
        c = mp.mpf(r) ** 2 / mp.factorial(n); print(f"{n:3d} {r**2:.3e} {float(mp.factorial(n)):.2e} {float(c):.2e}  {float(c * L**n):.2e}  {float(c * R3 ** (n // 3)):.3f}  {float(L**n / mp.factorial(n)):.1e}")
    print("largest |r(N)| over the planes, r1 r2 r3, against sqrt(n!):")
    s = {**a, **b}
    for n in range(6, 31, 3):
        ps = [(abs(s.get(i, 0) * s.get(j, 0) * s.get(n - i - j, 0)), (i, j, n - i - j)) for i in range(n + 1) for j in range(i, n - i + 1) if n - i - j >= j and i % 3 == j % 3 == (n - i - j) % 3]; m = max(ps); nz = [x for x, _ in ps if x]; print("  ", n, m, f"r^2/n! {m[0] ** 2 / float(mp.factorial(n)):.1e}  with every order adding (l = n!) L^n r = {m[0] * float(L) ** n:.1e}; not zero {len(nz)} of {len(ps)}, median |r| {np.median(nz):.0f}")


def cone():
    import build_w0 as W
    D = json.loads(W.OUT.read_text()); C = collections.Counter(); T = W.T
    for k, s, z, _ in W.vacua():
        d = D[k]
        if d["rank"][2] == d["rank"][1]: continue
        w = abs(complex(*d["W3"]) + complex(*d["W6"])) > 1e-9; p = s.p(z); F = []
        for I, c in s.w.L: F.append(sum(T.put_(I[:, i], c * p[np.delete(I, i, 1)].prod(1), s.v.n) for i in range(I.shape[1])))
        a, b, t = (float(abs(x[s.ev]).max()) for x in (*F, F[0] + F[1])); C["W" if w else "zero", "each zero" if max(a, b) < 1e-9 else "they compensate"] += 1
        E = s.ev; on = abs(p) > 1e-5; onF = float((abs(p) * abs(F[0])).max()); H = s.w.hess(p)[np.ix_(E, E)]; sv = np.linalg.svd(H, compute_uv=False); G = [s.v.X[E].T * p[E]]; at = {x: i for i, x in enumerate(E.tolist())}
        for r in np.vstack([s.v.g.pos, -s.v.g.pos]):                            # what the gauge force turns
            t_ = np.zeros(len(E), complex)
            for x in np.nonzero(on)[0]:
                u = s.v.g.up(int(x), r)
                if u and u[0] in at: t_[at[u[0]]] += u[1] * p[x]
            if abs(t_).max() > 1e-9: G.append(t_[None])
        G = np.vstack(G); free = int((sv < 1e-7).sum()) - int(np.linalg.matrix_rank(G, tol=1e-6)); scale = float(abs(H @ p[E]).max())
        print("  ", "W   " if w else "zero", k, f"F3 {a:.1e} F6 {b:.1e} sum {t:.0e} | largest value x F3 {onF:.0e} | free directions {free} | common stretching costs {scale:.1e} | largest value {abs(p).max():.2f}"); C["zero" if not w else "W", "value x F3 = 0" if onF < 1e-9 else "value x F3 not 0", "stretching free" if scale < 1e-9 else "stretching costs"] += 1
        of = s.v.g.of; al = {}                                                  # products summed over the components of the same multiplets
        for (I, c) in s.w.L:
            for x, y in zip(np.sort(of[I], 1).tolist(), c * p[I].prod(1)): al.setdefault(tuple(x), []).append(y)
        live = [m for m, y in al.items() if abs(sum(y)) > 1e-10]; dead = sum(abs(sum(y)) <= 1e-10 and max(map(abs, y)) > 1e-10 for y in al.values()); f_ = sorted({a for m in live for a in m}); A = np.zeros((len(live), len(f_)))
        for r, m in enumerate(live): np.add.at(A[r], [f_.index(a) for a in m], 1)
        rk = [int(np.linalg.matrix_rank(M, tol=1e-9)) if len(live) else 0 for M in (A, np.c_[A, np.ones(len(live))])]; C["zero" if not w else "W", "count by whole invariants", "allows W" if rk[1] > rk[0] else "forbids W"] += 1; print("      invariants alive", len(live), "cancelled by alignment", dead, "ranks", rk)
    for q, n in C.items(): print(q, n)


def orders():
    D = json.loads((Path(os.environ["DATA"]) / "build_const_scan.json").read_text()); C = collections.defaultdict(list)
    for k, r in D.items():
        for q in r["points"]: C[k.split()[0]].append((q["breaks"], q.get("second"), q.get("size"), q.get("order"), q["proved"], q["W"], q["look"]["largest"], k))
    for n, L in C.items():
        print(n, "vacua", len(L), "never broken to 40:", sum(x[0] is None for x in L), "| breaks, second, size of the largest, its order, proved, W, largest value:")
        for x in sorted((x for x in L if x[0]), key=lambda x: x[0]): print("   ", *x)


def size(f="0.0885"):
    """n with f * u^n between 1e-10 and 1e-8, and the same with the factor 1 - n1/n2 of two neighbours"""
    for u in (.1, .2, .3, .4, .5, .56, .7, .9): n = [np.log(float(f) / w) / -np.log(u) for w in (1e-8, 1e-10)]; print(f"value/edge {u}: n from {n[0]:.0f} to {n[1]:.0f}", "| two orders 18, 19 give x^18 (1 - 18/19) f =", f"{u**18 / 19 * float(f):.1e}")


class Rule:
    """the allowed products of the neutral fields of a string of the class of M1, as whole-number equations: sectors, charges, twists and right momenta (S, G, R, P of e62f_set_rules.py).  Rule N (signs of the half turn) is checked on each product found"""

    def __init__(s, c, F):
        s.c, s.F = c, list(F); k = len(F); g, r, x, p = c.g[s.F], c.r[s.F], c.pr[s.F], c.p[s.F]; ur = int(c.d["UR"]); u, sv, _ = np.linalg.svd(p.astype(float), full_matrices=False); keep = []
        for j in range(22):                                                    # independent charges, exact columns
            if np.linalg.matrix_rank(p[:, [*keep, j]].astype(float), tol=1e-6) > len(keep): keep.append(j)
        n = 14; E = lambda **q: np.array([q.get(z, 0) for z in ("g0", "g1", "m0", "m1", "m2", "a", "b", "c", "s0", "s1", "d0", "d1", "_", "__")], float); A, b = [], []
        def add(col, e, rhs=0): A.append(np.r_[np.asarray(col, float), e]); b.append(rhs)
        for j in keep: h = np.gcd.reduce(p[:, j]); add(p[:, j] / h, E())
        add(g[:, 0], E(g0=-6)); add(g[:, 1], E(g1=-3))
        for i in range(3): add(r[:, i] / 6, E(**{f"m{i}": 1}), -1)
        add(x[:, 4] / ur, E(a=1)); add(x[:, 5] / ur, E(b=1)); add(np.zeros(k), E(m2=1, a=-1, b=-1, c=-3))
        for i in (0, 1): add((x[:, 2 * i] + x[:, 2 * i + 1]) / ur, E(**{f"s{i}": -1})); add(np.zeros(k), E(**{f"m{i}": 1, f"s{i}": -1, f"d{i}": -3}))
        B = [E(a=1, c=1), E(b=1, c=1), E(m0=1, d0=-1), E(m1=1, d1=-1)]; s.k, s.e = k, n; s.A, s.b = np.array(A), np.array(b); s.G = np.array([np.r_[np.zeros(k), z] for z in B]); free = E(g0=1, g1=1, a=1, b=1, s0=1, s1=1); s.lo, s.hi = np.r_[np.zeros(k), np.where(free, -300, 0)], np.r_[np.full(k, 40), np.where(E(_=1, __=1), 0, 300)]; s.bad = 0

    def find(s, extra=(), top=40, tl=5, low=1):
        """shortest allowed product with the extra conditions"""
        from scipy.optimize import Bounds, LinearConstraint, milp
        cut = []
        while True:
            z = milp(np.r_[np.ones(s.k), np.zeros(s.e)], integrality=np.ones(s.k + s.e), bounds=Bounds(s.lo, s.hi), constraints=[LinearConstraint(s.A, s.b, s.b), LinearConstraint(s.G, 0, np.inf), LinearConstraint(np.r_[np.ones(s.k), np.zeros(s.e)][None], low, top), *extra, *cut], options={"time_limit": tl})
            if z.x is None: return None, z.status == 2
            n = np.round(z.x[: s.k]).astype(int); f = [a for a, m in zip(s.F, n, strict=True) for _ in range(m)]
            if s.c.allowed(f): return n, z.status == 0
            assert s.c.right(-(s.c.r[f].sum(0) + 6) // 6, s.c.pr[f].sum(0)) and not s.c.p[f].sum(0).any()
            s.bad += 1; on = np.nonzero(n)[0]                                   # forbidden by rule N only: ask for another set of fields
            v = np.zeros(s.k + s.e); v[on] = -1; w = np.ones(s.k + s.e); w[s.k:] = 0; w[on] = 0
            if len(cut) > 5: return None, False
            cut.append(LinearConstraint(w[None], 1, np.inf))                    # at least one field outside this set

    def broken(s, top=40, tl=5, stop=60):
        """as Words.broken of build_const.py: the shortest products that raise the rank, until no common weight is left.  (orders, first order without a common weight, next order with a third weight, all proved)"""
        import time

        from scipy.optimize import LinearConstraint
        rows, orders, sure, share = np.zeros((0, s.k + 1)), [], True, None; rng = np.random.default_rng(0); t0 = time.time()
        while True:
            nl = np.linalg.svd(rows, full_matrices=True)[2][np.linalg.matrix_rank(rows, tol=1e-7):] if len(rows) else np.eye(s.k + 1)
            if abs(nl[:, -1]).max() < 1e-7: break
            if time.time() - t0 > stop: return orders, None, None, False, "time"
            u = rng.normal(size=len(nl)) @ nl; share = -u / u[-1]; best, low = None, orders[-1] if orders else 1
            for w in (u, -u):
                n, ok = s.find([LinearConstraint(np.r_[w[: s.k], np.zeros(s.e)][None], 1e-3 - w[s.k], np.inf)], top if best is None else best[0], tl, low); sure &= ok
                if n is not None and (best is None or n.sum() < best[0]): best = (int(n.sum()), n)
                if best and best[0] == low: break
            if best is None: return orders, None, None, sure, "never"
            rows = np.vstack([rows, np.r_[best[1], 1]]); orders.append(best[0])
        s.rows = rows; t = rows[-1]; p = float(share[: s.k] @ t[:-1])
        if abs(p) < 1e-6: return orders, orders[-1], orders[-1], sure, "weight 0"
        a, b = sorted((1.0, p)); out = []
        for lo, hi in ((-np.inf, a - 1e-3), (a + 1e-3, b - 1e-3), (b + 1e-3, np.inf)):
            if lo < hi: n, _ = s.find([LinearConstraint(np.r_[share[: s.k], np.zeros(s.e)][None], lo, hi)], top, tl); out += [int(n.sum())] if n is not None else []
        return orders, orders[-1], min(out) if out else None, sure, f"weight {p:.3g}"

    def chain(s, top):
        """broken() with the products found, stopping at `top` fields: (orders, break or None, -, proved, why, products)"""
        s.seen = []; f0 = s.find
        def find(*a, **k): r = f0(*a, **k); s.seen += [r[0]] if r[0] is not None else []; return r
        s.find = find; o = s.broken(top); s.find = f0; return (*o, s.seen)


def m1(first="0", secs="55", C0="3"):
    """M1 with its hidden force of size C0 whole: for each different set of even neutral fields that do not feel it, the order at which no common weight is left (r' = r + 1), by charges alone"""
    import contextlib
    import io
    import time

    import build_m1su3 as M
    from e62f_set_rules import Content
    path = Path(os.environ["CORE_TMP"]) / "M1.pkl"
    with contextlib.redirect_stdout(io.StringIO()): good = M.parities("M1", int(C0))
    _, P, A, s, *_ = M.load("M1", int(C0)); c = Content(path, 0); out = json.loads(Path(os.environ["OUT1"]).read_text()) if Path(os.environ["OUT1"]).exists() else {}; t0 = time.time(); seen = {}
    for i in good: seen.setdefault((s & (np.array(c.d["chars"][i]["field"]) == 0)).tobytes(), []).append(i)
    print("parities that pass", len(good), "different sets of fields", len(seen))
    for z, L in list(seen.items())[int(first):]:
        if time.time() - t0 > float(secs): print("to be continued"); break
        if str(L[0]) in out: continue
        F = np.nonzero(np.frombuffer(z, bool))[0]; R = Rule(c, F); o = R.broken(); out[str(L[0])] = dict(parities=L, fields=len(F), orders=o[0], breaks=o[1], second=o[2], proved=bool(o[3]), why=o[4], rule_N=R.bad); print("parity", L[0], "x", len(L), "fields", len(F), "rank", len(o[0]), "orders", dict(collections.Counter(o[0])), "breaks", o[1], "second", o[2], o[4], "proved", bool(o[3]), "refused by rule N", R.bad, round(time.time() - t0), "s", flush=True); Path(os.environ["OUT1"]).write_text(json.dumps(out))


if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])
