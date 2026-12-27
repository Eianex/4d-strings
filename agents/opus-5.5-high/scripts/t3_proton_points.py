# ruff: noqa: E501, E741
"""Vacua of a list of sets of fields with all their whole invariants (degree 3 to 5, two per content of degree 6 and 7, and products to degree 9) from many bounded starts (task t3-proton).

t3_proton_solve.py starts only from cubic points; with every invariant present some of its points lose fields.  Here: starts z0 (cubic points) times a spread of sizes and phases, Newton with all the D
terms, then the support is taken again (fields below 1e-6 of the largest are zero) and the content, K condition, conditions, rank, and group are those of that support.
Run: python FILE LIST.json OUT.json STARTS SECONDS [FIRST LAST]      LIST: [{S, ...}], or points of t3_proton_solve.py (z is then a start)
"""

import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import k_masses as km
import numpy as np
from t2_vacuum import Model
from t3_point_exact import Base, Equations, Stab
from t3_proton_exact import whole
from t3_small_list import in_k
from t3_small_solve import Solver, cubic_points

TOL = 1e-6


def load(m, base, sol, S, deg=7):
    """Adds the whole invariants of degree 6 ... deg (two per content at most) and returns the equations."""
    xs, g = m.generates_w(S)[1], defaultdict(set)
    for x, l in sol.monomials(S, xs, deg).items():
        for u in l:
            if len(u) >= 5:
                v = tuple(sorted((*u, x)))
                g[len(v), tuple(sorted(sol.sp.mult[[base.pos[i] for i in v]].tolist()))].add(v)
    for _, l in sorted(g.items()):
        l = sorted(l)
        for c in whole(sol.sp, l)[:2]:
            k = [i for i, x in enumerate(c) if x]
            base.t.add([l[i] for i in k], c[k])
    return Equations(base, S, xs)


def support(m, base, sol, S, z):
    """The point on its own support: (fields, z, equations, state)."""
    n0 = base.n0 if hasattr(base, "n0") else len(base.t.I)
    while True:
        a = np.abs(z)
        T = [i for i, x in zip(S, a, strict=True) if x > TOL * a.max()]
        if m.generates_w(T)[0]:
            return None
        del base.t.I[n0:]
        e = load(m, base, sol, T)
        y = z[[S.index(i) for i in T]]
        y, r = e.solve(y, np.vdot(y, y).real, 1 / np.mean(np.abs(y) ** 2), 200)
        if r > 1e-11:
            return None
        if np.abs(y).min() > TOL * np.abs(y).max():
            return T, y, e, r
        S, z = T, y


if __name__ == "__main__":
    m, out, path = Model(km.DATA / "t3_vacuum_table.json.gz"), [], Path(sys.argv[2])
    base, sol, stab = Base(m), Solver(m), Stab(m)
    base.n0 = len(base.t.I)
    l = json.loads(Path(sys.argv[1]).read_text())
    a, b = (int(sys.argv[5]), int(sys.argv[6])) if len(sys.argv) > 6 else (0, len(l))
    done = set()
    for n in range(a, min(b, len(l))):
        S, t0, v = sorted(l[n]["S"]), time.time(), 0.15
        if tuple(S) in done:
            continue
        done.add(tuple(S))
        z0 = [np.array([complex(*x) for x in l[n]["z"]])] if "z" in l[n] else [p["z"] for p in cubic_points(m, base, S, m.generates_w(S)[1], 6)]
        if not z0:
            print(n, "no cubic point", flush=True)
            continue
        del base.t.I[base.n0 :]
        e0, extra = load(m, base, sol, S), None
        extra = base.t.I[base.n0 :]
        print(n, "S", len(S), "sources", len(e0.xs), "invariants", len(base.t.I), "terms", len(e0.list), round(time.time() - t0), "s", flush=True)
        rng, seen, k = np.random.default_rng(n), Counter(), 0
        while k < int(sys.argv[3]) and time.time() - t0 < float(sys.argv[4]):
            z = z0[k % len(z0)].astype(complex)
            z = z / np.abs(z).max()
            s = 0.1 * (k // len(z0) % 9)
            z = (z + (np.abs(z) < 1e-6) * 0.3) * np.exp(s * rng.normal(size=len(S)) + 3j * s * rng.normal(size=len(S)))
            z *= v * (len(S) / np.vdot(z, z).real) ** 0.5
            k += 1
            base.t.I[base.n0 :] = extra
            try:
                z, r = e0.solve(z, np.vdot(z, z).real, 1 / v**2, 120)
                if r > 1e-9:
                    seen["no solution"] += 1
                    continue
                p = support(m, base, sol, S, z)
            except np.linalg.LinAlgError:
                p = None
            if p is None:
                seen["W or no solution on the support"] += 1
                continue
            T, y, e, r = p
            q, ok = e.state(y)[0], in_k(m, T)
            key = (len(T), bool(ok[0]), q["need"], q["rank"], q["unseen"], str(ok[1]))
            seen[key] += 1
            if seen[key] == 1:
                g = stab(T, y) if q["need"] <= q["rank"] + q["unseen"] else {"left": None, "U(1)": None}
                print("   ", k, key, "smallest", q["smallest"], "zero", q["zero"], f"min/max {np.abs(y).min() / np.abs(y).max():.1e}", g, round(time.time() - t0), "s", flush=True)
                out.append({"n": n, "from": S, "S": T, "K": bool(ok[0]), "content": ok[1], "need": q["need"], "rank": q["rank"], "unseen": q["unseen"], "smallest": q["smallest"], "left": g["left"], "U(1)": g["U(1)"], "residual": r,
                            "extra": [([[int(base.ne[i]) for i in u] for u in x[2].tolist()], np.real(x[3]).tolist()) for x in base.t.I[base.n0 :]] if q["need"] <= q["rank"] + q["unseen"] else None, "z": [[float(x.real), float(x.imag)] for x in y]})
                path.write_text(json.dumps(out))
        print("  ", n, k, "starts", sum(seen.values()), "kinds", len(seen), {str(a): b for a, b in seen.most_common(4)}, flush=True)
