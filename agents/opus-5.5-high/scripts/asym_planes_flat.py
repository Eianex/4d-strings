# ruff: noqa: E501, E741
r"""Class pattern and D = 0 together: which neutral states can be switched on without breaking the half turn  (task asym-planes, part 4)

Neutral states with a component of class 0: a point state p needs p.delta = 0 or N/2; a plane state fixed by s needs r.delta = N/2; an exchanged pair of planes 0 or N/2.
D = 0: sum c_i p_i = - k A, A = sum of all charges (Fayet-Iliopoulos), c_i >= 0, k > 0.
Order of the search: coloured states and doublets, then the neutral states of the planes (all combinations allowed by the linear system), then the linear program, last the charged singlets.
Run: python FILE SCAN.json N CASE KIND [CASE KIND ...]
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_classes import Z4R, Affine, search_colour, table
from asym_planes_turn import half_turn
from scipy.optimize import linprog


def flat(q, A, few=False):
    """(solvable, indices that can be non-zero)."""
    if not len(q):
        return False, []
    _, sv, vt = np.linalg.svd(np.vstack([q, A[None]]), full_matrices=False)
    vt = vt[sv > 1e-6]                                                 # orthonormal basis of the span: no redundant equations
    q, A = q @ vt.T, A @ vt.T
    s = 1 / np.abs(A).max()
    r = linprog(np.zeros(len(q)), A_eq=q.T, b_eq=-A * s, bounds=(0, None))
    if r.status:
        return False, []
    if few:                                                            # a vertex: few states
        r = linprog(np.ones(len(q)), A_eq=q.T, b_eq=-A * s, bounds=(0, None), method="highs-ds")
        return True, [i for i in range(len(q)) if r.x[i] > 1e-9]
    # largest support: maximise sum of min(c_i, 1) after scaling
    n = len(q)
    r = linprog(-np.r_[np.zeros(n + 1), np.ones(n)], A_eq=np.c_[q.T, A * s, np.zeros((q.shape[1], n))], b_eq=np.zeros(q.shape[1]),
                A_ub=np.c_[-np.eye(n), np.zeros(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(1e-2, None)] + [(0, 1)] * n)
    assert r.status == 0, r.message
    return True, [i for i in range(n) if r.x[i] > 1e-7]


def run(case, s, z, N, report=print):
    rows, f, vec, A = table(case, s, z, full=True)
    t = N // 2
    best = {}
    seen = {}
    for q, hu, hd, l, sy in search_colour(rows, f, N, Z4R if N == 4 else None):
        # neutral states of the planes and of the points
        fr = [(sy, [])]
        for i, (n, spread, plane) in enumerate(rows["N"]):
            new = []
            for a, on in fr:
                v = a.value(n)
                if v is not None:
                    new.append((a, [*on, i] if ok(v, spread, plane, t, N) else on))
                    continue
                for b in range(N):
                    c = a.impose(n, b)
                    if c is not None:
                        new.append((c, [*on, i] if ok(b, spread, plane, t, N) else on))
            fr = new
            if len(fr) > 200000:
                raise MemoryError
        for a, on in fr:
            key = tuple(on)
            if key not in seen:
                vs = np.array([v for i in on for v in vec["N"][i]])
                yes, sup = flat(vs, A)
                seen[key] = (yes, int(np.linalg.matrix_rank(vs[sup], tol=1e-6)) if yes else 0, len(sup))
            yes, rk, m = seen[key]
            if yes:
                k = (q, hu, hd, l)
                if k not in best or best[k][0] < (rk, m):
                    # charged singlets last
                    e = next(assign_e(rows, a, N, l, hd), None)
                    if e is not None:
                        best[k] = ((rk, m), e, on)
    return best, len(seen), sum(v[0] for v in seen.values())


def ok(v, spread, plane, t, N):
    return any((t + v + e * t) % N == 0 for e in spread)


def assign_e(rows, sy, N, l, hd):
    from asym_planes_classes import assign, items
    t = N // 2
    yield from assign(sy, items(rows, "e"), Counter({(t - l - hd) % N: 3}), N)


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    N = int(sys.argv[2])
    for case, j in zip(sys.argv[3::2], sys.argv[4::2], strict=True):
        s = d[case][int(j)]
        for z in s["sol"]:
            if z["miss"] or half_turn(case, [np.array(v) for v in s["x"]], np.array(z["w"])) is None:
                continue
            best, m, y = run(case, s, z, N)
            print(case, j, z["kY"], "sets of neutral states", m, "with D = 0", y, flush=True)
            for k, v in sorted(best.items()):
                print("   (q, hu, hd, l) =", k, "rank of the vevs, states on", v[0], "delta", v[1].p.tolist(), flush=True)
    assert Affine
