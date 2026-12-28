# ruff: noqa: E501, E741
r"""One vacuum pattern with everything together: class pattern of order N, D = 0, and as many neutral states on as possible  (task asym-planes, part 5)

Complete search for D = 0 (branch: a neutral state of the support of the linear program is on, or it is excluded), then a greedy enlargement in a fixed order.
Then, charge by charge: which masses X X~ N^k exist (non-negative integer solution, least k), rank of every mass matrix with independent coefficients, degrees of the Yukawa terms.
Run: python FILE SCAN.json N CASE KIND OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_classes import Z4R, assign, items, search_colour, table
from asym_planes_flat import flat


def on_values(spread, plane, t, N):
    return sorted({(-t - e * t) % N for e in spread})


def find_flat(sy, rows, vec, A, N, fixed=(), out=(), depth=0):
    """Yield (system, states on) with D = 0."""
    t = N // 2
    can = []
    for i, (n, spread, plane) in enumerate(rows["N"]):
        if i in out:
            continue
        v = sy.value(n)
        if v is None or v in on_values(spread, plane, t, N):
            can.append(i)
    own = [i for i in can for _ in vec["N"][i]]
    q = np.array([v for i in can for v in vec["N"][i]])
    yes, sup = flat(q, A, few=True)
    if not yes:
        return
    S = [i for i in dict.fromkeys(own[k] for k in sup) if i not in fixed]
    if not S:
        yield sy, sorted(set(fixed))
        return
    i = S[0]
    n, spread, plane = rows["N"][i]
    v = sy.value(n)
    for b in on_values(spread, plane, t, N):
        if v is not None and v != b:
            continue
        s2 = sy.impose(n, b)
        if s2 is not None:
            yield from find_flat(s2, rows, vec, A, N, (*fixed, i), out, depth + 1)
    yield from find_flat(sy, rows, vec, A, N, fixed, (*out, i), depth + 1)


def enlarge(sy, rows, N, l, hd):
    """Charged singlets first, then every neutral state that can still be switched on, in order."""
    t = N // 2
    s = next(assign(sy, items(rows, "e"), Counter({(t - l - hd) % N: 3}), N), None)
    if s is None:
        return None, []
    on = []
    for i, (n, spread, plane) in enumerate(rows["N"]):
        for b in on_values(spread, plane, t, N):
            s2 = s.impose(n, b)
            if s2 is not None:
                s, _ = s2, on.append(i)
                break
    return s, on


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    N, case, j = int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    s = d[case][j]
    from asym_planes_turn import half_turn
    res = []
    for z in s["sol"]:
        if z["miss"] or half_turn(case, [np.array(v) for v in s["x"]], np.array(z["w"])) is None:
            continue
        rows, f, vec, A = table(case, s, z, full=True)
        n0, seen, best = 0, set(), None
        for q, hu, hd, l, sy in search_colour(rows, f, N, Z4R if N == 4 else None):
            n0 += 1
            for s2, fixed in find_flat(sy, rows, vec, A, N):
                s3, on = enlarge(s2, rows, N, l, hd)
                if s3 is None:
                    continue
                vs = np.array([v for i in on for v in vec["N"][i]])
                yes, sup = flat(vs, A)
                rk = int(np.linalg.matrix_rank(vs[sup], tol=1e-6))
                if best is None or (rk, len(sup)) > best[0]:
                    best = ((rk, len(sup)), (q, hu, hd, l), s3.p.tolist(), on)
                    print(n0, best[0], best[1], "states on", len(on), flush=True)
                break
            if n0 >= int(sys.argv[6]) if len(sys.argv) > 6 else False:
                break
        print(case, j, z["kY"], "patterns seen", n0, "best", best and best[0])
        if best:
            res.append({"case": case, "kind": j, "N": N, "x": s["x"], "w": z["w"], "algebra": s["algebra"], "q, hu, hd, l": best[1], "delta": best[2], "on": best[3], "rank": best[0][0]})
    with open(sys.argv[5], "w") as fh:
        json.dump(res, fh)
