# ruff: noqa: E501, E741
"""The proton-safe point N1 of T3 in 60 digits (task t3-proton): D terms of all hidden generators and every F term to degree 9; lowest degree of the F conditions left; group; Yukawas; other coefficients.

Point: first entry of a file of t3_proton_points.py with all pairs in K, the content given and no condition of degree 9 or less unsolved.
Run: python FILE POINTS.json 'CONTENT as JSON' OUT.json NAME [n of the set in the file]
"""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import k_masses as km
import mpmath as mp
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Equations, Stab
from t3_point_fine import fine
from t3_proton_exact import whole
from t3_proton_rules import pairs, rules, study
from t3_proton_s1 import study as sizes
from t3_small_list import in_k
from t3_small_solve import Solver
from t3_vacuum_physics import Physics


def one(m, base, sol, S, z):
    """Lowest degrees, invariants of degree 6 to 9 where the first term of a condition needs them, and the point at four sizes; or the smaller support where some fields vanish."""
    del base.t.I[base.n0 :]
    xs = m.generates_w(S)[1]
    first = {}
    for x in xs:
        for limit in (5, 30, 120):
            f = m.first(S, x, limit=limit)
            if not f or f[0] != "undecided":
                break
        first[int(x)] = f[0] if f else None
    print(len(S), "fields, sources", len(xs), "lowest degree", first, flush=True)
    e = Equations(base, S, xs)
    size = np.linalg.norm(e.F(z)[1], axis=1)
    new = 0
    for x, q in zip(xs, size, strict=True):
        if q < 1e-30 and (first[int(x)] or 99) <= 9:  # not a product of invariants of degree 5 or less: its own invariants at the lowest degree
            g = defaultdict(set)
            for u in sol.monomials(S, [x], first[int(x)]).get(x, []):
                w = tuple(sorted((*u, x)))
                g[tuple(sorted(sol.sp.mult[[base.pos[i] for i in w]].tolist()))].add(w)
            for l in map(sorted, g.values()):
                b = whole(sol.sp, l)
                print("   source", x, "degree", first[int(x)], "products", len(l), "whole invariants", len(b), "of", len(l[0]), "fields", flush=True)
                for c in b:
                    k = [i for i, a in enumerate(c) if a]
                    base.t.add([l[i] for i in k], c[k])
                    new += 1
    e = Equations(base, S, xs) if new else e
    ladder = []
    for v in (0.3, 0.15, 0.08, 0.03):
        z = z * v * (len(S) / np.vdot(z, z).real) ** 0.5
        z, res = e.solve(z, v * v * len(S), 1 / v**2, 300)
        j = e.F(z)[1]
        size = np.linalg.norm(j, axis=1)
        sv = np.linalg.svd(j[size > 1e-30] / size[size > 1e-30][:, None], compute_uv=False)
        on = [i for i, x in zip(S, np.abs(z), strict=True) if x > 1e-6 * np.abs(z).max()]
        if len(on) < len(S):
            return {"S": on, "z": z[[S.index(i) for i in on]]}
        ladder.append({"v": v, "residual": res, "conditions with terms to degree 9": int((size > 1e-30).sum()), "singular values": sv.round(4).tolist(), "on": len(on), "in K": bool(in_k(m, on)[0]), "min": float(np.abs(z).min()), "max": float(np.abs(z).max())})
        print("  ", ladder[-1], flush=True)
        if v == 0.3:
            keep = z.copy()
    return {"S": S, "z": keep, "first": first, "ladder": ladder}


if __name__ == "__main__":
    m = Model(km.DATA / "t3_vacuum_table.json.gz")
    base, stab = Base(m), Stab(m)
    base.n0 = len(base.t.I)
    r = next(r for r in json.loads(Path(sys.argv[1]).read_text()) if r["K"] and r["content"] == json.loads(sys.argv[2]) and r["unseen"] >= r["need"] and (len(sys.argv) < 6 or r["n"] == int(sys.argv[5])))
    S, z = sorted(r["S"]), np.array([complex(*x) for x in r["z"]])
    sol = Solver(m)
    while True:
        out = one(m, base, sol, S, z)
        if len(out["S"]) == len(S):
            break
        S, z = out["S"], out["z"]  # some fields are zero there: the smaller support has its own sources
    first, ladder, keep = out["first"], out["ladder"], out["z"]
    p, rep = min((fine(base, S, keep, steps=80, scaled=x) for x in (False, True)), key=lambda a: mp.mpf(a[1]["V"]))
    a = [abs(complex(x)) for x in p.values()]
    print("   smallest / largest field in 60 digits", min(a) / max(a), "a field that goes to zero here means that this support has no vacuum")
    g = stab(S, np.array([complex(p[i]) for i in S]))
    print("  ", {k: rep[k] for k in ("V", "largest D", "largest F", "terms")}, g, flush=True)
    ph = Physics(m)
    study(m, S, ph)
    s = sizes(m, S)
    out = {"smallest / largest field": min(a) / max(a), "S": S, "content": in_k(m, S)[1], "point": {str(i): [mp.nstr(mp.re(p[i]), 60), mp.nstr(mp.im(p[i]), 60)] for i in S}, "lowest degree of the F conditions": first, "degrees": dict(Counter(map(str, first.values()))), "ladder": ladder}
    out |= {k: rep[k] for k in ("V", "largest D", "largest F", "terms")} | {"group": g, "rules": [y for y in rules(km.table_model(m, S), True) if y["up"][0]], "extra d": pairs(km.table_model(m, S)), "fewest vevs": {k: v for k, v in s.items() if k != "rules"}}
    path = Path(sys.argv[3])
    old = json.loads(path.read_text()) if path.exists() else {}
    path.write_text(json.dumps(old | {sys.argv[4]: out}, indent=1, default=str))
