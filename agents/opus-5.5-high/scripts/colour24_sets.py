# ruff: noqa: E501, E741
r"""Forces with the masses that the orders give, for structural sets of values  (task colour-24, step 1, second half)

Sets: the programme of colour24_test.py with the least error of the forces as its aim (strict F rule), for every m_S and window of x.  Then for every set
  X of the large values: those of the programme, or recentred (largest least X with D = 0);  small values: one common size EPS (a scan), the only free scale;
  a mass = its largest monomial, up to TOP values: g |v_1| x product of 0.317 g sqrt(X_i), |v| = 1.94e17 g sqrt(X) GeV;  masses of a table: differences of the best k-assignments;
  a pair without a term up to TOP values: free between m_S and FAR;  then every mass may move by a factor FREE up or down.
miss: least error in 1/alpha over x and EPS; the forces meet below 0.5.
bound: the same with a free scale for every table by itself (any mass that needs a small value lies anywhere between its sizes at EPS = 1e-12 and 0.1): more than a string with one scale can do.
SEEDS programmes for every window: the aim gets a small different weight for every value, so that other sets are found; the least bound is kept, then the least miss.
ROWS: numbers, or a file of colour24_parities.py (its parities; add LOOSE when the confining groups were free there).
Run: python FILE OUT.json ROWS [seconds for one programme] [m_S, comma] [SEEDS]
"""
import json
import sys
import time

import numpy as np
from colour24_test import WINDOWS, Case, Programme, Terms, rows, solved
from forces_filter_rule import bare, top
from scipy.optimize import linear_sum_assignment, linprog

TOP = 6
EPS = 10. ** -np.arange(1, 13, 1.)
FAR = 1e14


def recentre(C, on):
    t, n = C.v.t, len(on)
    q, b = np.round(C.M.P[on] @ t.B), t.side(C.v.b)
    r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[q.T, np.zeros(q.shape[1])], b_eq=b, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, 6)] * n + [(0, None)])
    return dict(zip(on, map(float, r.x[:n]), strict=True)) if r.status == 0 and r.x[-1] > 1e-3 else None


class Masses:
    """For every table: least costs by (number of values, number of small values)."""

    def __init__(self, C, large, small, most=TOP):
        self.C, self.small, on = C, set(small), sorted([*large, *small])
        self.T = Terms(C.M, on, most)
        self.lx = {f: .5 * np.log(large[f]) if f in large else 0. for f in on}
        self.tab = []
        for _, A, B, m, f in C.blocks:
            self.tab.append((self.table(A, B), len(A), len(B), m, f))

    def table(self, A, B, H=()):
        out = {}
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                e = self.entry((a, b, *H))
                if e:
                    out[i, j] = e
        return out

    def entry(self, F):
        e = {}
        for n, l in self.T(F).items():
            for m in l:
                k = (n, sum(f in self.small for f in m))
                e[k] = max(e.get(k, -99.), sum(self.lx[f] for f in m))
        return e

    def costs(self, x, eps):
        """[-ln(mass / 1.94e17 g^2) of the pairs, heaviest first, None without a term] of every table."""
        g = (4 * np.pi / x)**.5
        a, le, out = np.log(.317 * g), np.log(eps), []
        for tab, r, c, m, _ in self.tab:
            K = np.full((r, c), 500.)
            for (i, j), e in tab.items():
                K[i, j] = min(-((n - 1) * a + v + s * le) for (n, s), v in e.items())
            out.append([None if z > 200 else max(z, 0.) for z in kassign(K, m)])
        return out


def kassign(K, m):
    r, c = K.shape
    t = [0.]
    for k in range(1, m + 1):
        T = np.zeros((r + c - k, r + c - k))
        T[:r, :c] = K
        T[r:, c:] = 1e6
        a, b = linear_sum_assignment(T)
        t.append(float(T[a, b].sum()))
    return np.diff(t)


def forces(Z, ms, free=10., grid=tuple(range(2, 32)), eps=EPS, loose=()):
    """(miss, x, EPS)"""
    C, best = Z.C, (9e9,)
    k = np.array([C.kY, 1, 1])
    for ep in eps:
        for x in grid:
            M0, M = 1.94e17 * 4 * np.pi / x, top(x)
            t = lambda m, M=M: max(0., np.log(M / min(max(m, ms), M)) / 2 / np.pi)   # noqa: E731
            b = []
            for j, (c, (*_, m, f)) in enumerate(zip(Z.costs(x, ep), Z.tab, strict=True)):
                lo = f * sum(t(FAR) if z is None else t(M0 * np.exp(-z) * free) for z in c)
                hi = f * sum(t(ms) if z is None else t(M0 * np.exp(-z) / free) for z in c)
                b.append((lo, hi) if C.blocks[j][0] not in loose else (0, m * f * t(ms)))
            r = bare(x, ms) - x * k
            z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([C.V.T, -C.V.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
            if z.status == 0 and z.fun < best[0] - 1e-6:
                best = (round(float(z.fun), 2), float(x), float(ep))
    return best


def bound(Z, ms, free=10., grid=tuple(range(2, 32))):
    """(miss, x) with free scales."""
    C, best = Z.C, (9e9,)
    for x in grid:
        M0, M = 1.94e17 * 4 * np.pi / x, top(x)
        t = lambda m, M=M: max(0., np.log(M / min(max(m, ms), M)) / 2 / np.pi)       # noqa: E731
        b = [(f * sum(t(FAR) if z is None else t(M0 * np.exp(-z) * free) for z in c), f * sum(t(ms) if z is None else t(M0 * np.exp(-z) / free) for z in d))
             for c, d, (*_, f) in zip(Z.costs(x, .1), Z.costs(x, 1e-12), Z.tab, strict=True)]
        r = bare(x, ms) - x * np.array([C.kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([C.V.T, -C.V.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
        if z.status == 0 and z.fun < best[0] - 1e-6:
            best = (round(float(z.fun), 2), float(x))
    return best


def study(C, ms, limit, seeds=1):
    """Best set found at this m_S."""
    best, seen, n = None, set(), 0
    for seed in range(seeds):
        for w in WINDOWS:
            c = {i: 1 + (.5 * z if seed else 0) for i, z in enumerate(np.random.default_rng(seed).normal(size=len(C.N)))}
            s, st = solved(Programme(C, ms, w, True, err=None), limit, cuts=25, total=3 * limit, cost=c)
            if s is None or s["miss"] > 8:
                continue
            k = (*sorted(s["large"]), 0, *sorted(s["small"]))
            if k in seen:
                continue
            seen.add(k)
            n += 1
            for X in (s["large"], recentre(C, sorted(s["large"]))):
                if X is None:
                    continue
                Z = Masses(C, X, s["small"])
                g = bound(Z, ms, grid=tuple(range(2, 32, 3)))
                f = forces(Z, ms, grid=tuple(range(2, 32, 3)), eps=EPS[::3]) if best is None or g[0] < max(best["bound"][0], 1.5) else (99.,)
                if best is None or (max(g[0], .5), f[0]) < (max(best["bound"][0], .5), best["miss, factor 10"][0]):
                    best = {"large": X, "small": s["small"], "programme": s["miss"], "bound": g, "miss, factor 10": f, "m_S": ms}
                    keep = Z
    if best:
        best["sets"] = n
        best["bound"] = bound(keep, ms)
        best["miss, factor 10"] = forces(keep, ms)
        best["miss, factor 3"] = forces(keep, ms, 3.)
        x, ep = best["miss, factor 10"][1:]
        best["masses (GeV)"] = {str(b[0]): [None if z is None else float(f"{1.94e17 * 4 * np.pi / x * np.exp(-z):.1e}") for z in c] for b, c in zip(C.blocks, keep.costs(x, ep), strict=True)}
        best["free one kind"] = {str(b[0]): forces(keep, ms, eps=[ep], loose=(b[0],))[0] for b in C.blocks}
    return best


if __name__ == "__main__":
    R, t0, res = rows(), time.time(), []
    limit = float(sys.argv[3]) if len(sys.argv) > 3 else 30
    seeds = int(sys.argv[5]) if len(sys.argv) > 5 else 3
    grid = [float(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else (1e9, 1e10, 1e11)
    if sys.argv[2].endswith(".json"):
        todo = [(o["row"], R[o["row"]][0] | ({"confining": []} if "LOOSE" in sys.argv else {}), b["m"]) for o in json.load(open(sys.argv[2])) for b in o["best"] if b["weak best"]]
    else:
        todo = [(int(x), *R[int(x)]) for x in sys.argv[2].split(",")]
    for k, r, m in todo:
        C = Case(r, m)
        for ms in grid:
            b = study(C, ms, limit, seeds)
            res.append({"row": k, "V": C.r.get("V", [C.r.get("n"), C.r.get("k")]), "kY": C.kY, "extra": C.r["extra [Q, u, d, H, e]"], "ranks": C.m["ranks"], "z": C.m["z"], "best": b})
            print(k, C.r.get("V"), round(C.kY, 2), f"{ms:.0e}", b and {a: b[a] for a in b if a not in ("masses (GeV)",)}, round(time.time() - t0), flush=True)
            if b:
                print("     ", b["masses (GeV)"], flush=True)
            json.dump(res, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
            if b is None:
                break
