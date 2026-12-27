# ruff: noqa: E501, E741
"""F = D = 0 on a protected set of T3 with every gauge-invariant term up to a given degree (task t3-small).

1. For every source x all products allowed by the exact rules (Join: products of n fields of S by a join of two halves) and kept only if the invariant tensors of the hidden group do not vanish on them.
2. Exact cubic points where every pair stays in K (t3_small_generic.cubic_points), then all terms at vevs of size v, damped Newton with every condition scaled by its own lowest degree.
3. Support, content, broken generators, number of conditions and rank at the solution; `dead`: conditions without any term.  If rank = need the point is transverse and holds for an open set of the
   unknown coefficients, terms of higher degree included.  If some conditions are dead the point is a solution up to the degree reached and nothing more is claimed.
Run: python FILE SCAN.json OUT.json MOST_MISSING SECONDS HIGHEST_DEGREE       (SCAN: list of {S, content, kernel, points}, points from t3_small_batch.py)
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t2_vacuum_solve import right
from t3_point_exact import GOLD, Base
from t3_small_generic import Generic, cubic_points
from t3_small_invariants import Split
from t3_small_list import in_k


def multisets(n, k):
    """All sorted k-multisets of range(n), one per row."""
    a = np.arange(n)[:, None].astype(np.int16)
    for _ in range(k - 1):
        last = a[:, -1].astype(int)
        cnt = n - last
        off = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        r = np.repeat(np.arange(len(a)), cnt)
        a = np.c_[a[r], (last[r] + off).astype(np.int16)]
    return a


class Join:
    """terms(x, n): every product of n fields of S allowed with the source x by gauge charges and orbifold rules."""

    def __init__(self, m, S):
        self.m, self.S = m, np.array(sorted(S))
        self.v = np.array([m.v[i] for i in self.S], np.int64)
        self.r = np.random.default_rng(9).integers(-(2**61), 2**61, 22, dtype=np.int64)
        with np.errstate(over="ignore"):
            self.h = (self.v[:, :22] * self.r).sum(1)
        self.t = {}

    def table(self, k):
        if k not in self.t:
            a = multisets(len(self.S), k)
            with np.errstate(over="ignore"):
                h = self.h[a].sum(1)
            o = np.argsort(h, kind="stable")
            self.t[k] = (a[o], h[o])
        return self.t[k]

    def terms(self, x, n):
        (A, ha), (B, hb) = self.table(n // 2), self.table(n - n // 2)
        with np.errstate(over="ignore"):
            want = -(np.array(self.m.v[x][:22], np.int64) * self.r).sum() - ha
        lo, hi = np.searchsorted(hb, want, "left"), np.searchsorted(hb, want, "right")
        c, out = hi - lo, []
        idx = np.flatnonzero(c)
        for p in range(0, len(idx), 200000):
            i = idx[p : p + 200000]
            cc = c[i]
            ii, jj = np.repeat(i, cc), np.repeat(lo[i], cc) + np.arange(cc.sum()) - np.repeat(np.cumsum(cc) - cc, cc)
            k = A[ii, -1] <= B[jj, 0]
            out.append(np.c_[A[ii[k]], B[jj[k]]])
        if not out or not sum(map(len, out)):
            return []
        u = np.concatenate(out).astype(int)
        tot = np.array(self.m.v[x], np.int64) + self.v[u].sum(1)
        ok = ~tot[:, :22].any(1)
        u, memo, keep = u[ok], {}, []
        for i, t in enumerate(map(tuple, tot[ok][:, 22:].tolist())):
            if t not in memo:
                memo[t] = right(list(t[:3]), t[3:])
            if memo[t]:
                keep.append(i)
        return [tuple(self.S[r].tolist()) for r in u[keep]]


class Solver:
    def __init__(self, m):
        self.m, self.base = m, Base(m)
        self.sp, self.low, self.memo = Split(self.base), defaultdict(set), {}
        for _, d, u, _ in self.base.t.I:
            self.low[d] |= {tuple(sorted(self.base.ne[i] for i in r)) for r in u}

    def alive(self, u):
        """The product u of fields has a non-zero component in some invariant tensor."""
        u = tuple(sorted(u))
        if u not in self.memo:
            if len(u) <= 5:
                self.memo[u] = u in self.low[len(u)]
            else:
                c = self.sp.coefficients([tuple(self.base.pos[i] for i in u)], 3)
                self.memo[u] = c is not None and abs(c[0]) > 1e-9
        return self.memo[u]

    def monomials(self, S, xs, deg, j=None):
        """{source: products of fields of S} for couplings of degree 3 ... deg (superpotential degree, source included)."""
        j = j or Join(self.m, S)
        t = {x: [u for n in range(2, deg) for u in j.terms(x, n) if self.alive((*u, x))] for x in xs}
        return {x: l for x, l in t.items() if l}

    def store(self, tm, least=6):
        """One invariant for every content of degree `least` and more."""
        del self.base.t.I[self.base.n0 :]
        g = defaultdict(set)
        for x, l in tm.items():
            for u in l:
                if len(u) >= least - 1:
                    v = tuple(sorted((*u, x)))
                    g[tuple(sorted(self.sp.mult[[self.base.pos[i] for i in v]].tolist()))].add(v)
        return sum(self.sp.add(sorted(l), 2) for _, l in sorted(g.items()))

    def content(self, z, S, tol=1e-6):
        on = [i for i, x in zip(S, np.abs(z), strict=True) if x > tol * np.abs(z).max()]
        return (on, False, "W") if self.m.generates_w(on)[0] else (on, *in_k(self.m, on))

    def solve(self, S, deg, starts=6, v=0.3, seconds=100, say=print):
        t0, S = time.time(), sorted(S)
        xs = self.m.generates_w(S)[1]
        del self.base.t.I[self.base.n0 :]
        pts = [p for p in cubic_points(self.m, self.base, S, xs, starts) if p["K"]]
        if not pts:
            return []
        tm = self.monomials(S, xs, deg)
        low = {x: min(len(u) + 1 for u in l) for x, l in tm.items()}
        self.store(tm)
        e = Generic(self.base, S, xs, 7)
        say("  S", len(S), "sources", len(xs), "lowest degrees", dict(sorted(Counter(low.values()).items())), f"no term to {deg}:", [x for x in xs if x not in tm], "cubic points", len(pts), "couplings", dict(sorted(Counter(e.deg.tolist()).items())), round(time.time() - t0), "s", flush=True)
        seen, out = set(), []
        for p in pts:
            k = (len(p["on"]), p["broken"], p["rank3"])
            if k in seen or time.time() - t0 > seconds:
                continue
            seen.add(k)
            T = set(p["on"])
            sf = np.array([v ** -(min([len(u) for u in tm.get(x, []) if set(u) <= T] or [deg - 1]) + 0.0) for x in xs])
            z = p["z"] * v / np.sqrt(np.vdot(p["z"], p["z"]).real / len(S))
            a = np.arange(len(S))
            z, r = newton(e, z + (np.abs(z) < 1e-6) * v * 0.1 * np.exp(2j * np.pi * GOLD * a * a), sf, v)
            q = self.report(e, S, xs, z, sf, v)
            q.update(S=S, xs=xs, residual=r, z=z, e=e, sf=sf, v=v, tm=tm)
            out.append(q)
            say("    start", k, f"residual {r:.0e}", "on", len(q["on"]), "in K" if q["K"] else q["content"], "broken", q["broken"], "need", q["need"], "rank", q["rank"], "dead", q["dead"], f"smallest {q['smallest']:.0e}", round(time.time() - t0), "s", flush=True)
        return out

    def report(self, e, S, xs, z, sf, v):
        on, ok, c = self.content(z, S)
        j = e.F(z)[1] * sf[:, None] * v
        g, br = e.gauge(z)
        need = len(xs) - (np.linalg.matrix_rank(g, tol=1e-7) if len(g) else 0)
        sv = np.linalg.svd(j, compute_uv=False)
        r = int((sv > 1e-5).sum())
        return {"on": on, "K": ok, "content": c, "broken": br, "need": int(need), "rank": r, "smallest": float(sv[min(r, len(sv)) - 1]), "dead": [x for x, s in zip(xs, np.linalg.norm(j, axis=1), strict=True) if s < 1e-9], "D": float(np.abs((z.conj() @ (e.gen @ z).T).real).max() / v**2)}


def newton(e, z, sf, v, it=200, tol=1e-13):
    """Levenberg-Marquardt on (D / v, F scaled, norm)."""
    n, norm, mu, s = len(z), np.vdot(z, z).real, 1e-3, sf[:, None]

    def res(z):
        F, J = e.F(z)
        gz, J, F, d = e.gen @ z, J * s, F * sf, 1 / v**2
        return np.r_[(z.conj() @ gz.T).real * d, F.real, F.imag, (np.vdot(z, z).real - norm) * 0.3 * d] * v, np.r_[np.c_[2 * gz.real, 2 * gz.imag] * d, np.c_[J.real, -J.imag], np.c_[J.imag, J.real], 0.6 * d * np.r_[z.real, z.imag][None]] * v

    r, j = res(z)
    for _ in range(it):
        if np.abs(r).max() < tol:
            break
        a, g = j.T @ j, j.T @ r
        t = np.trace(a) / len(a)
        for _ in range(25):
            d = -np.linalg.solve(a + mu * t * np.eye(2 * n), g)
            y = z + d[:n] + 1j * d[n:]
            r2, j2 = res(y)
            if np.linalg.norm(r2) < np.linalg.norm(r):
                break
            mu *= 5
        else:
            break
        z, r, j, mu = y, r2, j2, max(mu / 6, 1e-17)
    return z, float(np.abs(r).max())


if __name__ == "__main__":
    mo, t1 = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time()
    s, path = Solver(mo), Path(sys.argv[2])
    out = json.loads(path.read_text()) if path.exists() else []
    done = {tuple(r["S"]) for r in out}
    todo = sorted((r for r in json.loads(Path(sys.argv[1]).read_text()) if r["points"] and min(p[0] for p in r["points"]) <= int(sys.argv[3])), key=lambda r: (min(p[0] for p in r["points"]), r["miss"]))
    print(len(todo), "sets", flush=True)
    for r in todo:
        if tuple(r["S"]) in done:
            continue
        if time.time() - t1 > float(sys.argv[4]):
            print("stopped by time")
            break
        print(r["content"], "miss", round(r["miss"], 2), "N", r["N"], "kernel", r["kernel"], flush=True)
        for q in itertools.islice(s.solve(r["S"], int(sys.argv[5])), 3):
            out.append({k: r[k] for k in ("S", "N", "kernel", "miss")} | {k: q[k] for k in ("on", "K", "content", "broken", "need", "rank", "dead", "residual", "smallest", "D", "v")} | {"z": [[float(x.real), float(x.imag)] for x in q["z"]]})
            path.write_text(json.dumps(out))
