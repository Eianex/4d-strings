# ruff: noqa: E501
"""Can the H_u of a top coupling stay massless at every order inside a kept symmetry? (contents 16 and 18)

Integer programme over all invariant neutral components: |v|^2 = x with D = 0 (Cartan part) and x in [low, big] when on, and a
direction y with y.q >= 0 on every vev and y.(H_u + L) >= 0.02 for every L whose phase allows a mass: then no product of
vevs gives mu. Largest number of vevs. Then, for the set found: U(1) left, and rank of each pair matrix that charges and phases allow
(cone test, any order). 'infeasible' holds for these bounds only.
Run: python FILE DEFINITIONS.json CHECK.jsonl ROW N:H_u[,H_u..][:M.H+M.H vevs that must be on] ...   (N: number of the set in
data/a2cubed_{ROW}_fields.json; the sets found are added there with exact |v|^2)
"""

import json
import sys

import a2cubed_51_check_rules as ru
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def program(g, on, need, force=(), low=0.05, big=100.0, seconds=120):
    a = g.A[:, on]
    r, n = a.shape
    q = a / np.linalg.norm(a, axis=0).max()
    m = np.array(need).T / np.linalg.norm(a, axis=0).max()
    top = np.abs(q).sum(0).max()
    z0, eye = np.zeros, np.eye(n)
    s = milp(np.r_[z0(n), -np.ones(n), z0(r)], integrality=np.r_[z0(n), np.ones(n), z0(r)],
             bounds=Bounds(np.r_[z0(n), [float(k in force) for k in on], -np.ones(r)], np.r_[np.full(n, big), np.ones(n + r)]), options={"time_limit": seconds},
             constraints=[LinearConstraint(np.c_[a, z0((r, n + r))], g.b, g.b), LinearConstraint(np.c_[eye, -big * eye, z0((n, r))], -np.inf, 0),
                          LinearConstraint(np.c_[eye, -low * eye, z0((n, r))], 0, np.inf),
                          LinearConstraint(np.c_[z0((n, n)), -top * eye, q.T], -top, np.inf),
                          LinearConstraint(np.c_[z0((m.shape[1], 2 * n)), m.T], 0.02, np.inf)])
    return s


def cone(a, c):
    return linprog(np.zeros(a.shape[1]), A_eq=a, b_eq=-c, bounds=(0, None), method="highs").status == 0


def main(defs, check, row, *jobs):
    row = int(row)
    o, t, _ = ps.rows(check)[row]
    f = rf.load(defs, row, o, t)
    g = ps.Group(f)
    c = ru.Content(ru.DATA / f"a2cubed_{row}_fields.json")
    at = {tuple(z): i for i, z in enumerate(g.comp)}
    # the frame of g.A: columns of charges / U projected on the span of the neutral fields
    x = np.vstack([g.high[g.s], np.array(f.t, float)]).astype(float).T / rf.en.U
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    u = u[:, : int((s > 1e-8 * s[0]).sum())]
    for job in jobs:
        n, hs, *must = job.split(":")
        must = [g.s.index(at[tuple(map(int, z.split(".")))]) for z in must[0].split("+")] if must else []
        gens = pv.kept(g, [g.s.index(at[tuple(z)]) for z in c.d["sets"][int(n)]["set"]])
        ph, w, _, mod = g.phases(gens)
        ok = lambda i, j, ph=ph, w=w, mod=mod: all((a + b - z) % m == 0 for a, b, z, m in zip(ph[i], ph[j], w, mod, strict=True))  # noqa: E731
        on = g.even(gens)
        if not set(must) <= set(on):
            print(job, "the wanted vevs are not invariant", flush=True)
            continue

        def total(i, j):
            (a, b), (k, d) = g.comp[i], g.comp[j]
            v = (f.mult[a]["high"][b] + f.mult[k]["low"][d]).astype(float) / rf.en.U
            assert np.linalg.norm(v - u @ (u.T @ v)) < 1e-6
            return u.T @ v

        for h in hs.split(","):
            i = at[tuple(map(int, h.split(".")))]
            need = [total(i, j) for j in g.set[ps.L] if ok(i, j)]
            z = program(g, on, need, must)
            head = f"content {row}, set {n} ({c.d['sets'][int(n)]['name']}), H_u {h}{' with ' + job.split(':')[2] if must else ''}: L with the right phase {len(need)};"
            if z.x is None:
                print(head, "status", z.status, z.message, flush=True)
                continue
            p = [k for k, b in zip(on, z.x[len(on):2 * len(on)], strict=True) if b > 0.5]
            a = g.A[:, p]
            left = g.r - int(np.linalg.matrix_rank(a, tol=1e-7))
            out = {}
            for ta, tb in g.pairs():
                A, B = g.set.get(ta, []), g.set.get(tb, [])
                m = [[ok(x1, x2) and cone(a, total(x1, x2)) for x2 in B] for x1 in A]
                if A and B:
                    out[str(tb)] = f"{ps.rank(range(len(A)), range(len(B)), lambda r1, r2, m=m: m[r1][r2])} of {min(len(A), len(B))}"
            y = pv.exact(g, p)
            new = {"name": f"{c.d['sets'][int(n)]['name']}, H_u {h} protected{' with its top' if must else ''}", "chi": [[int(m), [int(v) for v in e]] for e, m in gens],
                   "set": [[int(v) for v in g.comp[g.s[k]]] for k in p], "v2": y and [str(v) for v in y]}
            c.d["sets"] = [q for q in c.d["sets"] if q["name"] != new["name"]] + ([new] if y else [])
            head += f" exact D = 0 {y is not None}, roots left {pv.roots_left(g, p)}, group kept {[k for _, k in pv.kept(g, p)] if not left else None}, saved as set {len(c.d['sets']) - 1};"
            print(head, "vevs", len(p), "| extra U(1) left", left, "| pairs that charges allow, any order", out, "| status", z.status, flush=True)
    (ru.DATA / f"a2cubed_{row}_fields.json").write_text(json.dumps(c.d).replace('{"m"', '\n{"m"') + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
