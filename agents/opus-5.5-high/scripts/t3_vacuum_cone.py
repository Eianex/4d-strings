# ruff: noqa: E501, E741, E731, B007
"""Largest part of a protected set S whose F terms vanish monomial by monomial, to every degree, for any coefficients (task t3-vacuum).

S lies in the kernel of an R character, so W itself has no term.  Its F sources are fields x with W - x in the lattice of S.  F_x = 0 for any coefficients
if no product S'^n x is allowed by the exact integer rules (charge, H-momentum, right momentum, picture changes k_i >= 0).  Every allowed product gives a cut: one of
its fields is off.  Mixed-integer program (HiGHS, deterministic), cuts added until no product of any degree is left (m.first, an integer program per x).
Torus D = 0: sum w q = 0, w > 0 on S'.  upto = N keeps only the cuts of degree <= N (degree counts x: cubic = 3).  clean: never two weights joined
by a hidden root, so D = 0 of the non-abelian generators is automatic.  size = largest |S'| wanted.  Rank: every hidden charge is broken (lazy cuts); with free > 0 up to that many Cartan generators may stay.
Run: python FILE TABLE SETS.json OUT.json [SECONDS per set] [UPTO] [FREE]
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from t2_vacuum import Model, hnf, member
from t2_vacuum_solve import sources, terms
from t3_vacuum_two import Torus


class Cone:
    def __init__(self, m):
        self.m, self.T = m, Torus(m)
        self.pos = {i: a for a, i in enumerate(self.T.ne)}

    def best(self, S, seconds=60, deg=4, must=(), gap=0.0, say=False, no_rank=False, upto=10**9, clean=True, size=None):
        """(status, S') with |S'| as large as possible; status 'exact' = no product of any degree."""
        m, S = self.m, sorted(S)
        n, q, k = len(S), self.T.q[[self.pos[i] for i in S]], self.T.k
        p = {i: a for a, i in enumerate(S)}
        xs, w = sources(m, S)
        assert not w
        cuts = {frozenset(p[i] for i in u) for l in terms(m, S, xs, deg).values() for u in l}
        cuts = {c for c in cuts if not any(d < c for d in cuts)}
        rows, lo, hi = [], [], []

        def add(r, a, b):
            rows.append(r), lo.append(a), hi.append(b)

        for c in range(k):
            add(np.r_[q[:, c], np.zeros(n)], 0, 0)
        for a in range(n):
            r = np.zeros(2 * n)
            r[a], r[n + a] = 1, -1
            add(r, -np.inf, 0)
            r = np.zeros(2 * n)
            r[a], r[n + a] = -1, 1 / 300
            add(r, -np.inf, 0)

        def off(c):
            r = np.zeros(2 * n)
            r[[n + a for a in c]] = 1
            add(r, 0, len(c) - 1)

        for c in cuts:
            off(c)
        if clean:  # no two weights that differ by a hidden root: every off-diagonal D term vanishes
            rt = {tuple(r) for r in self.T.hidden}
            for a in range(n):
                for b in range(a):
                    if tuple(x - y for x, y in zip(m.v[S[a]], m.v[S[b]], strict=True)) in rt:
                        off((a, b))
        if size:
            add(np.r_[np.zeros(n), np.ones(n)], k + 1, size)
        for i in must:
            r = np.zeros(2 * n)
            r[n + p[i]] = 1
            add(r, 1, 1)
        t0, it = time.time(), 0
        while time.time() - t0 < seconds:
            it += 1
            s = milp(np.r_[np.zeros(n), -np.ones(n)], constraints=LinearConstraint(np.array(rows), lo, hi), integrality=np.r_[np.zeros(n), np.ones(n)], bounds=Bounds(0, 1),
                     options={"time_limit": max(1, seconds - time.time() + t0), "mip_rel_gap": gap})
            if s.x is None:
                return ("infeasible" if s.status == 2 else "time"), None, it
            on = [a for a in range(n) if s.x[n + a] > 0.5]
            if not on:
                return "empty", None, it
            _, sv, vt = np.linalg.svd(q[on])
            nl = vt[int((sv > 1e-8).sum()) :]
            if len(nl) and not no_rank:
                for v in nl:
                    add(np.r_[np.zeros(n), (np.abs(q @ v) > 1e-7).astype(float)], 1, n)
                continue
            new, later = 0, []
            h = hnf([m.v[S[a]] for a in on] + m.R)
            for x in xs:
                if not member(h, [a - b for a, b in zip(m.W, m.v[x], strict=True)]):
                    continue
                f = m.first([S[a] for a in on], x, least=2, cap=60, limit=5)
                if f is not None and len(f) < 3:
                    f = m.first([S[a] for a in on], x, least=2, cap=40, limit=60)
                if f is not None and len(f) == 3 and f[0] > upto:
                    later.append(f[0])
                elif f is not None and len(f) == 3:
                    off([p[i] for i in f[1]])
                    new += 1
                elif f is not None:
                    return "undecided", [S[a] for a in on], it
            if say:
                print("   round", it, "on", len(on), "new products", new, round(time.time() - t0), "s", flush=True)
            if not new:
                return f"first product at degree {min(later)}" if later else "exact", [S[a] for a in on], it
        return "time", None, it


if __name__ == "__main__":
    mo = Model(sys.argv[1])
    co = Cone(mo)
    out, t0 = [], time.time()
    from t3_vacuum_split import content_of

    for n, s in enumerate(json.loads(Path(sys.argv[2]).read_text())):
        st, r, it = co.best(s if isinstance(s[0], int) else s[1], float(sys.argv[4]) if len(sys.argv) > 4 else 60, upto=int(sys.argv[5]) if len(sys.argv) > 5 else 10**9, no_rank=len(sys.argv) > 6, gap=0.4)
        if r:
            print(n, st, len(r), "rank", np.linalg.matrix_rank(mo.q[r], tol=1e-7), "rounds", it, {k: v for k, v in content_of(mo, r).items() if v}, round(time.time() - t0), "s", flush=True)
            out.append([st, r, n])
        else:
            print(n, st, "rounds", it, round(time.time() - t0), "s", flush=True)
        Path(sys.argv[3]).write_text(json.dumps(out))
