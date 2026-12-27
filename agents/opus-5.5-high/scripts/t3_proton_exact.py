# ruff: noqa: E501, E741
"""From a point of t3_proton_solve.py to one with whole rational invariants, small vevs and other coefficients (task t3-proton).

Invariants up to degree 5 and their products up to degree 9 (t3_point_exact.Equations); for the conditions they do not fix, whole invariants of degree 6 and 7 (function whole: complete basis of a
content in echelon form, so that t3_point_fine.py can use fractions).  Same start point; the set, content, group and rank are taken again.  Vevs of root mean square 0.15, 0.08, 0.04, 0.02.
Run: python FILE POINTS.json OUT.json [DEGREE]
"""

import json
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Equations, Stab
from t3_small_list import in_k
from t3_small_solve import Solver


def whole(sp, monos, top=14):
    """Whole basis of the invariants of one content of fields, on the monomials given: rows of small fractions (as floats), or [] if the basis is not complete."""
    l, c = [tuple(sp.base.pos[i] for i in u) for u in monos], []
    slots = tuple(sorted(sp.mult[list(l[0])].tolist()))
    for k in range(sp.nf):
        num = sp.factor(k, slots)[1]
        if len(num) > 700:
            return []  # only two vectors of that factor are computed: no whole basis
    for s in range(top):
        x = sp.coefficients(l, 100 + s)
        if x is None:
            return []
        c.append(x)
        a = np.array(c)
        big = np.abs(a).max()
        if big < 1e-9:
            return []
        if np.linalg.matrix_rank(a, tol=1e-8 * big) <= s:
            break
    else:
        return []
    a, p, out = np.linalg.svd(a)[2][: s], 0, []
    for i in range(a.shape[1]):
        if p == len(a):
            break
        k = p + int(np.argmax(np.abs(a[p:, i])))
        if abs(a[k, i]) < 1e-7:
            continue
        a[[p, k]] = a[[k, p]]
        a[p] /= a[p, i]
        for j in range(len(a)):
            if j != p:
                a[j] -= a[j, i] * a[p]
        p += 1
    for r in a:
        f = np.array([float(Fr(float(x)).limit_denominator(60)) if abs(x) > 1e-7 else 0.0 for x in r])
        if np.abs(f - r).max() > 1e-7:
            return []
        out.append(f)
    return out


def grow(m, base, S, z, deg=7, everything=False, seconds=600, say=print):
    """Adds whole invariants of degree 6 ... deg (two per content of fields at most): first those reaching the conditions without rank; with everything=True all of them."""
    t0, sol, xs = time.time(), Solver(m), m.generates_w(S)[1]
    sp, g = sol.sp, defaultdict(set)
    for x, l in sol.monomials(S, xs, deg).items():
        for u in l:
            if len(u) >= 5:
                v = tuple(sorted((*u, x)))
                g[len(v), tuple(sorted(sp.mult[[base.pos[i] for i in v]].tolist()))].add(v)
    left = [sorted(l) for _, l in sorted(g.items())]
    say("   contents of degree 6 to", deg, len(left), round(time.time() - t0), "s", flush=True)
    if everything:
        for l in left:
            for c in whole(sp, l)[:2]:
                k = [i for i, x in enumerate(c) if x]
                base.t.add([l[i] for i in k], c[k])
        left = []
    while True:
        e = Equations(base, S, xs)
        z, r = e.solve(z, np.vdot(z, z).real, 1 / 0.15**2, 300)
        q, j, gg = e.state(z)
        say("   invariants", len(base.t.I), "terms", len(e.list), f"residual {r:.0e}", {k: q[k] for k in ("need", "rank", "smallest", "unseen", "broken", "zero")}, round(time.time() - t0), "s", flush=True)
        if q["need"] == q["rank"] or time.time() - t0 > seconds or not left:
            return e, z, r, q
        size = np.linalg.norm(j, axis=1)
        jn = np.c_[j / np.maximum(size, 1e-200)[:, None] * (size > 1e-30)[:, None], gg.T if len(gg) else j[:, :0]]
        u, s, _ = np.linalg.svd(jn)
        wt = (np.abs(u[:, int((s > 1e-6).sum()) :]) ** 2).sum(1)
        bad, rest, new = {x for x, w in zip(xs, wt, strict=True) if w > 1e-4}, [], 0
        for l in left:
            if new >= 15 or not any(i in bad for w in l for i in w):
                rest.append(l)
                continue
            for c in whole(sp, l)[:2]:
                k = [i for i, x in enumerate(c) if x]
                base.t.add([l[i] for i in k], c[k])
                new += 1
        left = rest if new else []


def ladder(m, stab, e, S, z, sizes=(0.15, 0.08, 0.04, 0.02)):
    out = []
    for v in sizes:
        z = z * v * (len(S) / np.vdot(z, z).real) ** 0.5
        z, r = e.solve(z, v * v * len(S), 1 / v**2, 300)
        q, a = e.state(z)[0], np.abs(z)
        on = [i for i, x in zip(S, a, strict=True) if x > 1e-6 * a.max()]
        ok, c = in_k(m, on)
        g = stab(S, z)
        out.append({"v": v, "residual / v^2": r, "need": q["need"], "rank": q["rank"], "smallest": q["smallest"], "on": len(on), "in K": bool(ok), "content": c, "left": g["left"], "U(1)": g["U(1)"], "smallest vev": float(a.min()), "largest vev": float(a.max()), "W": m.generates_w(on)[0]})
    return out, z


if __name__ == "__main__":
    m, t0, path = Model(km.DATA / "t3_vacuum_table.json.gz"), time.time(), Path(sys.argv[2])
    stab, out, seen = Stab(m), json.loads(path.read_text()) if path.exists() else [], Counter()
    for r in json.loads(Path(sys.argv[1]).read_text()):
        k = (tuple(r["S"]), tuple(r["on"]))
        if r["need"] != r["rank"] or not r["K"] or seen[k]:
            continue
        seen[k] += 1
        base, S = Base(m), sorted(r["S"])
        z = np.array([complex(*x) for x in r["z"]])
        z *= 0.3 * (len(S) / np.vdot(z, z).real) ** 0.5
        print(r["content"], len(S), flush=True)
        z0, n0 = z, len(base.t.I)
        for every in (False, True):
            del base.t.I[n0:]
            e, z, res, q = grow(m, base, S, z0, int(sys.argv[3]) if len(sys.argv) > 3 else 7, every)
            if q["need"] == q["rank"] and q["zero"] == 0:
                break
        l, _ = ladder(m, stab, e, S, z)
        for x in l:
            print("     ", x, flush=True)
        out.append({"n": len(out), "S": S, "content": r["content"], "exact": q["need"] == q["rank"], "ladder": l, "extra": [([[base.ne[i] for i in u] for u in x[2].tolist()], x[3].tolist()) for x in base.t.I[base.n0 :]], "point": {str(i): [repr(float(x.real)), repr(float(x.imag))] for i, x in zip(S, z, strict=True)}})
        path.write_text(json.dumps(out))
        print(round(time.time() - t0), "s", flush=True)
