# ruff: noqa: E501, E741
"""build-mix, third pass.

higgs : can the light H_u of M30 contain 245 or 246 (top) and 103 or 129 (light quarks, pole 1/6) with 443 on?  Exact: charges, D = 0
        as a linear programme, F = 0 term by term (no cubic term with two or three values on) as an integer programme.
census: the same criterion in the stored strings of the turn (1, 1, 2)/6: do light Q and u meet the Higgs of the top through one neutral value?
Run with PYTHONPATH=src:agents/opus-5.5-high/scripts.
"""

import json
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

SMALL, LIGHTU, TOP = 443, (103, 129), (245, 246)


class Flat:
    """D = 0 (and F = 0 term by term) for the even neutral fields of M30."""

    def __init__(self, s, N):
        self.N, self.at, n = N, {x: i for i, x in enumerate(N)}, len(N)
        self.fi = np.abs(s.P.sum(0)).max()
        q = s.P[N] @ np.linalg.svd(s.P[N], full_matrices=False)[2].T
        big = 200.0
        self.q = q
        rows = [LinearConstraint(np.c_[q.T, 0 * q.T], 0, 0), LinearConstraint(np.c_[np.eye(n), -big * np.eye(n)], -np.inf, 0), LinearConstraint(np.c_[np.eye(n), -np.eye(n)], 0, np.inf)]
        self.D = rows
        bad = set()  # pairs of values that push some field: F = 0 fails unless another term cancels it
        for t in s.triples:
            for a in range(3):
                x, y = (t[b] for b in range(3) if b != a)
                if x in self.at and y in self.at:
                    bad.add(tuple(sorted((self.at[x], self.at[y]))))
        A = np.zeros((len(bad), 2 * n))
        for r, (a, b) in enumerate(sorted(bad)):
            A[r, n + a] += 1
            A[r, n + b] += 1
        self.F = [LinearConstraint(A, -np.inf, 1)]
        self.nbad = len(bad)

    def flat(self, need, off=()):
        """D = 0 alone: a linear programme (a sum of solutions is a solution)."""
        lo = np.zeros(len(self.N))
        hi = np.full(len(self.N), np.inf)
        lo[[self.at[x] for x in need]] = 1
        hi[[self.at[x] for x in off]] = 0
        r = linprog(np.ones(len(self.N)), A_eq=self.q.T, b_eq=np.zeros(self.q.shape[1]), bounds=np.c_[lo, hi], method="highs")
        return None if r.status == 2 else {self.N[i]: float(v) for i, v in enumerate(r.x) if v > 1e-7}

    def solve(self, need, off=(), F=False):
        need, off = set(need), set(off)
        if need & off or self.flat(need, off) is None:
            return None
        if not F:
            return self.flat(need, off)
        n = len(self.N)
        lo = np.zeros(2 * n)
        hi = np.r_[np.full(n, np.inf), np.ones(n)]
        for x in need:
            lo[n + self.at[x]] = 1
        for x in off:
            hi[n + self.at[x]] = 0
        r = milp(np.r_[np.zeros(n), np.ones(n)], constraints=self.D + (self.F if F else []), bounds=Bounds(lo, hi), integrality=np.r_[np.zeros(n), np.ones(n)], options={"time_limit": 5})
        if r.x is None:
            return None if r.status == 2 else "time"
        return {self.N[i]: float(r.x[i]) for i in range(n) if r.x[n + i] > 0.5}


def higgs():
    from m30_masses import Masses

    ms = Masses(0)
    s, odd = ms.s, ms.odd
    N = [i for i in range(len(s.P)) if not odd[i] and not s.col[i] and s.yy[i] == 0 and s.t3[i] == 0]
    hu, hd = ([i for i in s.comp(("1", 2, y), (0, 0), t) if not odd[i]] for y, t in ((3, -1), (-3, 1)))
    ent = []
    PN = s.P[N]
    for a in hu:
        for b in hd:
            p = s.P[a] + s.P[b]
            for x, i in enumerate(N):
                ok = np.abs(PN + p + PN[x]).max(1) < 1e-6
                hit = [N[y] for y in range(x, len(N)) if ok[y]]
                ent += [(a, b, tuple(sorted({i, j}))) for j in hit if abs(ms.Q.lam(a, b, i, j)[0]) > 1e-9]
            ent += [(a, b, (n,)) for x, y, _ in s.of[a] for z, n in ((x, y), (y, x)) if z == b and n in N]
    f = Flat(s, N)
    print("neutral even fields", len(N), "largest trace of a U(1)", round(f.fi, 9), "pairs of values that give an F term alone", f.nbad)
    rows = defaultdict(list)
    for a, b, on in ent:
        rows[a].append((b, on))
    for a in hu:
        print("  H_u", a, "one value:", sorted((b, *on) for b, on in rows[a] if len(on) == 1), "| two values:", len([1 for _, on in rows[a] if len(on) == 2]), "terms with H_d", sorted({b for b, on in rows[a] if len(on) == 2}))
    for F in (False, True):
        tag = "D = 0 and F = 0 of cubic terms" if F else "D = 0"
        r = f.solve([SMALL], F=F)
        print(f"== {tag}: 443 on:", "impossible" if r is None else f"{r}")
        got = Counter()
        best, memo = None, {}
        for a in LIGHTU:
            for b in TOP:
                for ca, fa in rows[a]:
                    for cb, fb in rows[b]:
                        if ca != cb:
                            continue
                        need = {SMALL, *fa, *fb}
                        if F and got[a, b, "yes"]:  # one answer per pair of doublets is enough
                            continue
                        k = tuple(sorted(need))
                        if k not in memo:
                            memo[k] = f.solve(k, F=F)
                        r = memo[k]
                        got[a, b, "no" if r is None else "time" if r == "time" else "yes"] += 1
                        if isinstance(r, dict) and (best is None or len(r) < len(best[1])):
                            best = ((a, b, ca, fa, fb), r)
        print("   both rows meet the same H_d (light, top, answer): pairs of terms", dict(got))
        if best:
            print("   shortest:", best)
            show(ms, best[1], hu, hd)
        for S in (379, 380):
            r = f.solve([S], F=F)
            print(f"   {S} on (Q light, u228/229, top's own Higgs, level 1/3):", "impossible" if r is None else r)
            if isinstance(r, dict) and S == 379:
                show(ms, r, hu, hd)
        # no mass at all for either row, as far as four fields
        for a in LIGHTU:
            for b in TOP:
                off = {x for c, on in rows[a] + rows[b] if len(on) == 1 for x in on}
                r = f.solve([SMALL], off=off - {SMALL}, F=F) if SMALL not in off else None
                print(f"   443 on and no one-value mass for {a} and {b}:", "impossible" if r is None else len(r) if isinstance(r, dict) else r)


def show(ms, X, hu, hd, g2=4 * np.pi / 25):
    """Light H_u and the up matrix for equal sizes of the least solution: exact zeros and ranks, sizes only as an example."""
    s, odd, g = ms.s, ms.odd, g2**0.5
    top = max(X.values())
    X = {k: v / top for k, v in X.items()}
    on = sorted(X)
    lh = light_rows(ms.matrix(ms.entries(hu, hd, on), (8, 8), X, g))
    w = {h: round(float((abs(lh[:, n]) ** 2).sum()), 3) for n, h in enumerate(hu)}
    q = [i for i in s.comp(("3", 2, 1), (1, 0), 1) if odd[i]]
    c = [i for i in s.comp(("3b", 1, -4), (-1, 0), 0) if odd[i]]
    cb = [i for i in s.comp(("3", 1, 4), (1, 0), 0) if odd[i]]
    lc = light_rows(ms.matrix(ms.entries(c, cb, on), (len(c), len(cb)), X, g))
    T = np.zeros((len(q), len(c), 8), complex)
    for a, i in enumerate(q):
        for b, j in enumerate(c):
            third = {t for m, n, _ in s.of[i] for t, z in ((m, n), (n, m)) if z == j}
            for n, h in enumerate(hu):
                T[a, b, n] = ms.cubic(i, j, h) if h in third else 0
                for S in on:
                    x, p = ms.Q.lam(i, j, h, S)
                    T[a, b, n] += 0 if p else x * g * X[S] ** 0.5 / (4 * np.pi**2)
    Y = g * np.einsum("abn,cb,hn->ach", T, lc.conj(), lh.conj())
    print("     light H_u directions", len(lh), "weights", w, "light u", len(lc))
    for h in range(len(lh)):
        sv = np.linalg.svd(Y[:, :, h], compute_uv=False)
        print("       direction", {k: round(abs(z), 3) for k, z in zip(hu, lh[h], strict=True) if abs(z) > 1e-6}, "up Yukawas (largest X = 1):", np.round(sv[:3], 5))


def down(solutions=(({81: 1, 96: 3, 136: 1, 183: 1, 263: 1, 273: 3, 380: 1, 383: 2, 429: 2, 443: 1}), ({92: 1, 263: 1, 277: 1, 379: 1, 383: 1, 429: 1}))):
    """Down matrices in the two shortest solutions with D = 0 and F = 0 of cubic terms; two orientations of the copies."""
    from m30_masses import Masses

    g = (4 * np.pi / 25) ** 0.5
    for seed in (0, 1):
        ms = Masses(seed)
        s, odd = ms.s, ms.odd
        for X in solutions:
            X = {k: v / max(X.values()) for k, v in X.items()}
            on = sorted(X)
            hu, hd = ([i for i in s.comp(("1", 2, y), (0, 0), t) if not odd[i]] for y, t in ((3, -1), (-3, 1)))
            mh = ms.matrix(ms.entries(hu, hd, on), (8, 8), X, g)
            for w, hh, lh, t3, y in (("u", hu, light_rows(mh), 1, -4), ("d", hd, light_rows(mh.T), -1, 2)):
                q = [i for i in s.comp(("3", 2, 1), (1, 0), t3) if odd[i]]
                c = [i for i in s.comp(("3b", 1, y), (-1, 0), 0) if odd[i]]
                cb = [i for i in s.comp(("3", 1, -y), (1, 0), 0) if odd[i]]
                lc = light_rows(ms.matrix(ms.entries(c, cb, on), (len(c), len(cb)), X, g))
                T = np.zeros((len(q), len(c), 8), complex)
                for a, i in enumerate(q):
                    for b, j in enumerate(c):
                        third = {t for m, n, _ in s.of[i] for t, z in ((m, n), (n, m)) if z == j}
                        for n, h in enumerate(hh):
                            T[a, b, n] = ms.cubic(i, j, h) if h in third else 0
                            for S in on:
                                x, p = ms.Q.lam(i, j, h, S)
                                T[a, b, n] += 0 if p else x * g * X[S] ** 0.5 / (4 * np.pi**2)
                Y = g * np.einsum("abn,cb,hn->ach", T, lc.conj(), lh.conj())
                res = []
                for h in range(len(lh)):
                    u, sv, _ = np.linalg.svd(Y[:, :, h])
                    if sv[0] > 1e-9:
                        res.append(({hh[n]: round(float(abs(z)), 2) for n, z in enumerate(lh[h]) if abs(z) > 1e-6}, np.round(sv[:3], 4).tolist(), "share of the third Q in the heaviest", round(float(abs(u[2, 0])), 3)))
                print("seed", seed, "on", on, w, "light fields", len(lc), "light Higgs", len(lh), "with masses:", *res, sep="\n      ")


def light_rows(m):
    if not np.abs(m).max() > 0:
        return np.eye(len(m), dtype=complex)
    from build_mix import light

    return light(m)


def census():
    import one_heavy_off  # noqa: F401
    import sixth_lattices_engine  # noqa: F401
    from b_plus_l_search import load
    from core_filter70 import m56
    from core_pairs import DATA, Copies
    from sixth_shifts_right import FINE

    def quart(M, i, j, h, S):
        """level of the lowest pole if the coupling is allowed, else None"""
        if np.abs(M.P[[i, j, h, S]].sum(0)).max() > 1e-5:
            return None
        z = lambda v: np.round(72 * v).astype(int)  # noqa: E731
        if not FINE.ok(z(M.k[[i, j, h, S]].sum(0)), z(M.h[[i, j, h, S]].sum(0))):
            return None
        hi, hj = M.h[i] - 0.5, M.h[j] - 0.5
        r = [M.k[i] @ M.k[j] + hi @ hj - 0.75, M.k[i] @ M.k[h] + hi @ M.h[h] - 0.5]
        l = [M.P[i] @ M.P[j], M.P[i] @ M.P[h]]
        r, l = [*r, -2 - sum(r)], [*l, -2 - sum(l)]
        assert max(abs(a - b - round(a - b)) for a, b in zip(l, r, strict=True)) < 1e-4
        return round(12 * min(1 + max(a, b) for a, b in zip(l, r, strict=True)))

    def test(M):
        assert np.abs((M.k**2).sum(1) + (M.h**2).sum(1) - 1).max() < 1e-4
        c = Copies(M.P, M.K)
        Q, u, H, N = (np.asarray(M.at[k]) for k in ("Q+", "u", "Hu-", "N"))
        cub = [(int(Q[i]), int(u[k]), int(H[x])) for i, k, x in M.cubic(Q, u, H)]
        heavyQ = {i for i, _, _ in cub} | {m for i, _, _ in cub for m in c.mate[i]}
        out = defaultdict(set)
        key = {}
        for S in N:
            key.setdefault(tuple(np.round(24 * M.P[S] * 3).astype(int)), []).append(int(S))
        for h in sorted({x for _, _, x in cub}):
            tu = {j for _, j, x in cub if x == h or x in c.mate[h]}
            tu |= {m for j in tu for m in c.mate[j]}
            for i in Q:
                if int(i) in heavyQ:
                    continue
                for j in u:
                    p = -(M.P[i] + M.P[j] + M.P[h])
                    if abs(p @ p) > 2.01:
                        continue
                    for S in key.get(tuple(np.round(72 * p).astype(int)), []):
                        v = quart(M, i, j, h, S)
                        if v:
                            out[v, "other u" if int(j) not in tu else "top's u"].add((int(i), int(j), h, S))
        return cub, heavyQ, out, c

    lab = lambda v: {2: "1/6", 4: "1/3", 6: "1/2"}.get(v, f"{v}/12")  # noqa: E731
    J = lambda f: json.loads((DATA / f).read_text())  # noqa: E731
    near = {tuple(o["V"]): o for o in J("one_heavy_lists.json")["one alone, near misses"]}
    six = {tuple(o["V"]): o for o in J("sixth_lattices.json")["finalists"]}
    low = {o["name"]: o for o in J("one_heavy_parents.json")}
    G = J("guarded_build_lists.json")["rows"]
    named = {"M33": ("d4", six[18, 15, 22, 45, 56, 3]), "M34": ("a5", six[34, 3, 419, 254, 12]), "M35": ("a5", six[41, 2, 262, 179, 1]), "M41": ("a4", low["M41"]), "M42": ("a4", low["M42"]),
             "M43": ("d4", next(o for o in G if o["V"] == [18, 0, 52, 34, 51, 2])), "M44": ("d4", next(o for o in G if o["V"] == [17, 0, 43, 23, 72, 3])),
             "M46": ("a4", near[7, 2, 88, 125, 105, 5]), "M47": ("a4", near[7, 4, 196, 38, 97, 6])}
    todo = [(n, lambda t=t, o=o: load(o | {"list": t})) for n, (t, o) in named.items()] + [("M56", m56)]
    for n, get in todo:
        M = get()
        cub, hq, out, c = test(M)
        Q = [int(x) for x in M.at["Q+"]]
        print(f"{n}: Q {[c(i) for i in Q]} mirrors {len(M.at['~Q-'])}; Q with first-order mass {sorted(hq & set(Q))}; light Q joined to the Higgs of the top:",
              {f"level {lab(v)}, {w}": f"{len(x)} terms, Q {sorted({a[0] for a in x})}, u {sorted({a[1] for a in x})}, H {sorted({a[2] for a in x})}, S sectors {sorted({int(M.K[a[3]]) for a in x})}" for (v, w), x in sorted(out.items())} or "NONE", flush=True)
    seen, tot, two = set(), Counter(), Counter()
    for o in G:
        k = (o["list"], *o["V"], *o["c"], *o["w"])
        if k in seen:
            continue
        seen.add(k)
        _, _, out, c = test(load(o))
        lv = sorted({lab(v) for v, w in out if w == "other u"})
        tot[" and ".join(lv) or "none"] += 1
        x = [a for (v, w), y in out.items() if w == "other u" for a in y]
        two[len({tuple(sorted([a[0], *c.mate[a[0]]])) for a in x})] += 1
    print("guarded-build strings", len(seen), "lowest levels of (light Q, other u, Higgs of the top, one value):", dict(tot.most_common()))
    print("   number of different light Q types joined:", dict(sorted(two.items())))


if __name__ == "__main__":
    {"higgs": higgs, "census": census, "down": down}[sys.argv[1]]()
