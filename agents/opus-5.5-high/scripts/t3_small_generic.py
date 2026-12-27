# ruff: noqa: E501, E741
"""Small-vev vacua on a protected set S of T3 for an open set of the unknown coefficients (task t3-small).

W = 0 on S by the symmetry, F_x for the sources x is all that is left, D = 0 for every hidden generator.  Only the cubic coefficients are known (computed: modulus g).
1. Cubic point: D = 0 and the cubic part of every F_x at zero, exact coefficients, from fixed starts (cubic_points).
2. Graded conditions at that point: Y = left kernel of dF3 (gauge identities included).  For d = 5, 6, 7...: the part of degree d of Y.F is Y A_d(z) c_d, with one column of A_d for every
   independent coefficient of degree d.  c_d is taken in the kernel (that is the leading equation of those conditions), then Y is cut to the directions that A_d does not reach.
   The ranks add up to the number of conditions, or some conditions have no term up to the degree used (`unseen`).
3. Full equations with these c at vevs of size 0.12, 0.06, 0.03: solve again from the cubic point and take the rank of dF, graded singular values.  Full rank at the solution = transverse = a vacuum
   for every choice of coefficients in an open set (implicit function theorem), and any term of higher degree only moves it a little.  The coefficients are constructed, not drawn.
Run: python FILE LIST.json OUT.json FIRST LAST [HIGHEST_DEGREE] [STARTS]
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t2_vacuum_solve import terms
from t3_point_exact import GOLD, Base, Equations
from t3_small import pick
from t3_small_list import in_k


class Generic(Equations):
    """Equations with one column per independent coefficient."""

    def __init__(self, base, S, xs, deg):
        super().__init__(base, S, xs, deg, 4, 200000)
        for a, x in enumerate(self.T):  # couplings of higher degree stored whole (t3_small_invariants.py): no products with them
            if base.t.I[a][1] > deg and len(x[2]):
                self.list.append((a, [], np.exp(2j * np.pi * ((len(self.list) + 1) * GOLD % 1))))
        dg, num, self.deg, self.of, key = [i[1] for i in base.t.I], {}, [], [], {}
        for a, r, k in self.list:
            c = tuple(sorted((a, *r)))
            if c not in num:
                num[c] = len(num)
                self.deg.append(sum(dg[i] for i in c))
                key[num[c]] = k
            self.of.append(num[c])
        self.deg, self.c = np.array(self.deg), np.array([key[n] for n in range(len(num))])
        self.base_c = self.c.copy()
        self.set(self.c)

    def set(self, c):
        self.c = np.array(c)
        self.list = [(a, r, self.c[n]) for (a, r, _), n in zip(self.list, self.of, strict=True)]

    def parts(self, z):
        nx, ni = len(self.xs), len(self.T)
        v, g = np.zeros((nx, ni), complex), np.zeros(ni, complex)
        for a, (inn, ci, x, rest, co) in enumerate(self.T):
            if len(ci):
                g[a] = (ci * np.prod(z[inn], 1)).sum()
            if len(x):
                np.add.at(v[:, a], x, co * np.prod(z[rest], 1))
        return v, g

    def columns(self, z):
        """A(z): F = A c."""
        v, g = self.parts(z)
        A = np.zeros((len(self.xs), len(self.c)), complex)
        for (a, r, _), n in zip(self.list, self.of, strict=True):
            A[:, n] += v[:, a] * np.prod(g[r])
        return A


def left_null(a, tol=1e-7):
    u, s, _ = np.linalg.svd(a, full_matrices=True)
    r = int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
    return u[:, r:].conj().T, r


def kernel_vector(a, seed, tol=1e-7):
    """(fixed vector of the kernel with mean square 1, rank)."""
    n = a.shape[1]
    c = np.exp(2j * np.pi * ((np.arange(1, n + 1) * GOLD + seed * 0.4142) % 1))
    if not a.size:
        return c, 0
    _, s, vh = np.linalg.svd(a, full_matrices=False)
    r = int((s > tol * max(s[0], 1e-3)).sum())
    c = c - vh[:r].conj().T @ (vh[:r] @ c)
    m = np.sqrt((np.abs(c) ** 2).mean()) if n else 1
    return (c / m if m > 1e-9 else c * 0), r


def start(k, n):
    a = np.arange(n)
    return (0.5 + 0.3 * np.cos(1.7 * a * (k + 1) + k)) * np.exp(2j * np.pi * (a * a * GOLD * (k + 1) % 1))


def cubic_points(m, base, S, xs, starts):
    """[(fields on, broken, rank of dF3, z)] with |z|^2 = |S|; only points where every pair stays in K, best first (most broken, then most fields)."""
    e3, out, memo = Equations(base, S, xs, 3, 1), [], {}
    for k in range(starts):
        z = start(k, len(S))
        z, r = e3.solve(z * (len(S) / np.vdot(z, z).real) ** 0.5, len(S), 1.0, 80)
        if r > 1e-9:
            continue
        on = tuple(i for i, x in zip(sorted(S), np.abs(z), strict=True) if x > 1e-5 * np.abs(z).max())
        if on not in memo:
            memo[on] = (False, None) if m.generates_w(on)[0] else in_k(m, on)
        q, _, _ = e3.state(z)
        out.append({"on": on, "broken": q["broken"], "rank3": q["rank"], "need": q["need"], "z": z, "K": memo[on][0], "content": memo[on][1]})
    out.sort(key=lambda r: (not r["K"], -r["broken"], -len(r["on"])))
    return out


def graded(e, z, need):
    """Coefficients in the kernel degree by degree.  Returns (c, {degree: rank}, rows not reached, coefficients forced to zero)."""
    c, A = e.base_c.copy(), e.columns(z)
    e.set(np.where(e.deg == 3, e.base_c, 0))
    J = e.F(z)[1]
    Y, r3 = left_null(J)
    ranks, forced = {3: r3}, 0
    for d in sorted(set(e.deg.tolist()) - {3}):
        n = np.flatnonzero(e.deg == d)
        a = Y @ A[:, n]
        x, r = kernel_vector(a, d)
        c[n] = x
        reach = np.abs(a).max(0) > 1e-8
        forced += int((np.abs(x[reach]) < 1e-6).sum())
        ranks[d] = r
        if r:
            u, s, _ = np.linalg.svd(a, full_matrices=True)
            Y = u[:, r:].conj().T @ Y
    e.set(c)
    g, _ = e.gauge(z)
    left = need - sum(ranks.values())
    return c, ranks, left, forced, Y


def certify(e, z, need, sizes=(0.12, 0.06, 0.03)):
    """Solve the full equations near the cubic point and count the rank of dF."""
    n, out = len(z), []
    v0 = np.sqrt(np.vdot(z, z).real / n)
    for v in sizes:
        y, r = e.solve(z * v / v0, v * v * n, 1 / v**2, 80, 1e-15)
        q, j, g = e.state(y)
        s = np.linalg.svd(j / v, compute_uv=False)
        moved = 1 - abs(np.vdot(y, z)) / np.sqrt(np.vdot(y, y).real * np.vdot(z, z).real)
        out.append({"v": v, "residual / v^2": r, "need": q["need"], "singular values": [float(f"{x:.1e}") for x in s[max(0, need - 6) : need + 1]], "broken": q["broken"], "moved": float(f"{moved:.1e}"), "z": y})
    return out


def add_primitives(m, base, e, S, Y, ds, bag, cap, limit, seconds):
    """More invariants of degree d in ds for the sources that carry the conditions not reached (rows of Y)."""
    t0, got = time.process_time(), 0
    wt = (np.abs(Y) ** 2).sum(0)
    for b in np.argsort(-wt)[:limit]:
        x = e.b.ne[e.xs[b]]
        if wt[b] < 1e-8 or time.process_time() - t0 > seconds:
            break
        for d in ds:
            if (x, d) not in bag:
                l = [tuple(sorted((*u, x))) for u in terms(m, S, [x], d - 1).get(x, []) if len(u) == d - 1]
                np.random.default_rng(x).shuffle(l)
                bag[x, d] = [tuple(int(i) for i in u) for u in l]
            n = 0
            while bag[x, d] and n < 6 and time.process_time() - t0 < seconds:
                for mono, c in base.primitive(bag[x, d].pop(), cap) or []:
                    base.t.add(mono, c)
                    n += 1
            got += n
    return got


def study(m, base, S, deg, starts, seconds=120, say=print):
    S, t0 = sorted(S), time.process_time()
    del base.t.I[base.n0 :]
    base.orb = {}
    xs, bag, best = m.generates_w(S)[1], {}, None
    pts = [p for p in cubic_points(m, base, S, xs, starts) if p["K"]]
    if not pts:
        return {"cubic": 0}
    p = pts[0]
    z, need = p["z"], p["need"]
    while True:
        e = Generic(base, S, xs, deg)
        c, ranks, left, forced, Y = graded(e, z, need)
        say("   cubic point: on", len(p["on"]), "broken", p["broken"], "need", need, "ranks by degree", ranks, "unseen", left, "forced to zero", forced, "| invariants", len(base.t.I), "coefficients", dict(Counter(e.deg.tolist())), round(time.process_time() - t0), "s", flush=True)
        if left <= 0 or time.process_time() - t0 > seconds:
            break
        if not add_primitives(m, base, e, S, Y, (6, 7), bag, 2500, 8, 30):
            break
    best = {"cubic": len(pts), "on": p["on"], "content": p["content"], "broken": p["broken"], "need": need, "ranks": ranks, "unseen": left, "forced": forced, "z3": z, "c": c, "e": e}
    if left <= 0:
        best["runs"] = certify(e, z, need)
    return best


if __name__ == "__main__":
    m, t0 = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time()
    base, out = Base(m), []
    todo = pick(json.loads(Path(sys.argv[1]).read_text()), 99, False)
    for n in range(int(sys.argv[3]), int(sys.argv[4])):
        s = todo[n]
        print(n, s["content"], len(s["S"]), s["degrees"], flush=True)
        r = study(m, base, s["S"], int(sys.argv[5]) if len(sys.argv) > 5 else 7, int(sys.argv[6]) if len(sys.argv) > 6 else 6)
        for q in r.get("runs", []):
            print("     ", {k: v for k, v in q.items() if k != "z"}, flush=True)
        print("   ", round(time.time() - t0), "s", flush=True)
