# ruff: noqa: E501, E741
"""Points with F = D = 0 for the stored sets of T3 whose leftover symmetry forbids u d d (task t3-gh1, R8526-R8535).

solve: exact cubic W (moduli and signs), every equation at its first non-zero degree up to 7; coefficients above cubic are ASSUMED (modulus one, fixed phases).  Starts: cubic points of the set, then four fixed ones.
late:  from a solved point, the equations still without a term get their first non-zero degree up to 12 (at most 60 products each), and the point is solved again from 12 starts.
planes: pairs (p, -p) of neutral fields of the third twisted sector; giving vevs to both members is the direction along which a fixed plane grows.  Counts the mutually orthogonal pairs that keep the leftover symmetry.
Run: python FILE solve OUT.json SETS.json | python FILE late OUT.json POINTS.json NAME | python FILE planes OUT.json POINTS.json NAME ...      SETS: [[field, ...], ...]   POINTS: {NAME: {S, points: [{z}]}}
Couplings of a point: t3_screen_point.py.  Forces: matrices and row of t3_proton_kforces.py with low(partners) as start.
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import k_masses as km
import numpy as np
import t3_point_exact as PE
from t2_vacuum import Model
from t3_gh1_rules import Charges
from t3_proton_cubic import Cubic, physical
from t3_small_generic import Generic, cubic_points, start
from t3_small_solve import GOLD, Join, Solver, newton

V, KEYS = 0.3, ("K", "content", "broken", "need", "rank", "residual", "smallest", "D", "v")


def exact_signs(m):
    """Every Equations built after this call carries the exact cubic signs."""
    c = Cubic(m)
    sign, old = c.signs(), PE.Equations.__init__

    def init(self, *a, **k):
        old(self, *a, **k)
        physical(self, sign)

    PE.Equations.__init__ = init


def pack(q, S, z, r):
    return {"S": [int(i) for i in S]} | {k: q[k] for k in KEYS if k in q} | {"residual": float(r), "v": V, "on": [int(i) for i in q["on"]], "dead": [int(x) for x in q["dead"]], "z": [[float(x.real), float(x.imag)] for x in z]}


def solve(s, S, deg=7, starts=8, seconds=60):
    t0, S = time.time(), sorted(S)
    xs = s.m.generates_w(S)[1]
    del s.base.t.I[s.base.n0 :]
    pts, tm = cubic_points(s.m, s.base, S, xs, starts), s.monomials(S, xs, deg)
    low = {x: min(len(u) + 1 for u in l) for x, l in tm.items()}
    s.store(tm)
    e, sf, a, out = Generic(s.base, S, xs, 7), np.array([V ** -(low.get(x, deg) - 1.0) for x in xs]), np.arange(len(S)), []
    for z0 in [p["z"] for p in pts] + [start(k + 50, len(S)) for k in range(4)]:
        if time.time() - t0 > seconds:
            break
        z = z0 * V / np.sqrt(np.vdot(z0, z0).real / len(S))
        z, r = newton(e, z + (np.abs(z) < 1e-6) * V * 0.1 * np.exp(2j * np.pi * GOLD * a * a), sf, V)
        out.append(pack(s.report(e, S, xs, z, sf, V), S, z, r))
    return out


def late(s, S, z, top=12, seconds=1500, cap=60):
    t0, xs, j = time.time(), s.m.generates_w(S)[1], Join(s.m, S)
    tm = s.monomials(S, xs, 7, j)
    deg = {x: min(len(u) + 1 for u in l) for x, l in tm.items()}
    for x in [x for x in xs if x not in tm]:
        for n in range(7, top):
            a = []
            for u in sorted(j.terms(x, n), key=lambda u: len(u) - len(set(u)))[:400]:
                if time.time() - t0 > seconds or len(a) >= cap:
                    break
                if max(Counter(s.sp.mult[[s.base.pos[i] for i in u]].tolist()).values()) <= 5 and s.alive((*u, x)):
                    a.append(u)
            if a:
                tm[x], deg[x] = a, n + 1
                break
        j.t = {k: t for k, t in j.t.items() if k <= 5}
    del s.base.t.I[s.base.n0 :]
    s.store(tm)
    e, sf, out = Generic(s.base, S, xs, 7), np.array([V ** -(deg.get(x, top) - 1.0) for x in xs]), []
    for k in range(12):
        r = np.random.default_rng(k)
        y, res = newton(e, z if k == 0 else z * np.exp(k / 16 * (r.normal(size=len(z)) + 1j * r.normal(size=len(z)))), sf, V, it=300)
        out.append(pack(s.report(e, S, xs, y, sf, V), S, y, res))
    return {"degrees": {str(x): d for x, d in deg.items()}, "no term": [int(x) for x in xs if x not in deg], "points": out}


def planes(ch, S):
    """{class: [mutually orthogonal (p, -p) pairs that keep the symmetry of S]}: the largest family of each class."""
    m, q, at = ch.m, {}, ch.index(S)
    for i in m.ne:
        q[tuple(m.v[i])] = i
    pairs = {}
    for i in m.ne:
        j = q.get((*(-x for x in m.v[i][:22]), *m.v[i][22:]))
        if j is not None and i < j and m.v[i][22] == 3 and ch.index([*S, i, j]) == at:
            pairs.setdefault(str(m.v[i][22:]), []).append((i, j))
    out = {}
    for k, p in pairs.items():
        best, stack = [], [([], 0)]
        while stack:
            c, n = stack.pop()
            best = c if len(c) > len(best) else best
            stack += [([*c, p[t]], t + 1) for t in range(n, len(p)) if all(abs(m.q[p[t][0]] @ m.gi @ m.q[x[0]]) < 1e-6 for x in c)]
        out[k] = best
    return out


if __name__ == "__main__":
    task, out, data = sys.argv[1], Path(sys.argv[2]), json.loads(Path(sys.argv[3]).read_text())
    if task == "planes":
        ch = Charges()
        r = {n: planes(ch, data[n]["S"]) for n in sys.argv[4:]}
        print(r)
    else:
        m = Model(km.DATA / "t3_vacuum_table.json.gz")
        exact_signs(m)
        s = Solver(m)
        if task == "solve":
            r = [q for S in data for q in solve(s, S)]
        else:
            p = data[sys.argv[4]]
            x = sorted(zip(p["S"], p["points"][0]["z"], strict=True))
            r = late(s, [i for i, _ in x], np.array([complex(*y) for _, y in x]))
        for q in r["points"] if task == "late" else r:
            print(len(q["S"]), "on", len(q["on"]), "in K" if q["K"] else q["content"], "broken", q["broken"], "need", q["need"], "rank", q["rank"], "without term", len(q["dead"]), f"residual {q['residual']:.0e}")
    out.write_text(json.dumps(r, indent=1, default=int))
