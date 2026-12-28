# ruff: noqa: E501, E741
r"""Half turn g (order 2, W -> -W) and matter parity P (gauge, order 2) in ONE vacuum pattern with D = 0  (task asym-planes, part 5)

g: Q, H_u, H_d, L class 0, u, d, e class 1 (W 1): mu, L H_u, Q Q Q L, u u d e forbidden, all Yukawas allowed.  Every other order-2 solution with L H_u forbidden is tried too.
P: matter odd, Higgs even, neutral states that are on even.  It forbids Q L d, L L e, u d d, L H_u.
Complete search over the pairs (g, P) for the coloured states and doublets, then D = 0 by branching, then the charged singlets, then as many neutral states on as possible (greedy, fixed order).
Run: python FILE SCAN.json CASE KIND OUT.json [pattern]
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_classes import Affine, assign, items, search_colour, table
from asym_planes_flat import flat
from asym_planes_parity import assign as assign_p
from asym_planes_turn import half_turn


def cands(g, p, rows, out):
    res = []
    for i, (n, spread, plane) in enumerate(rows["N"]):
        if i in out or p.value(n) == 1:
            continue
        v = g.value(n)
        if v is None or any((1 + v + e) % 2 == 0 for e in spread):
            res.append(i)
    return res


def switch(g, p, row):
    """All ways to have the state on: [(g, p)]."""
    n, spread, _ = row
    q = p.impose(n, 0)
    if q is None:
        return []
    if len(set(spread)) == 2:                                          # one of the copies has class 0 for either value
        return [(g, q)]
    s = g.impose(n, 1)
    return [(s, q)] if s is not None else []


def two_flat(g, p, rows, vec, A, fixed=(), out=()):
    can = cands(g, p, rows, out)
    own = [i for i in can for _ in vec["N"][i]]
    yes, sup = flat(np.array([v for i in can for v in vec["N"][i]]), A, few=True)
    if not yes:
        return
    S = [i for i in dict.fromkeys(own[k] for k in sup) if i not in fixed]
    if not S:
        yield g, p, sorted(set(fixed))
        return
    for a, b in switch(g, p, rows["N"][S[0]]):
        yield from two_flat(a, b, rows, vec, A, (*fixed, S[0]), out)
    yield from two_flat(g, p, rows, vec, A, fixed, (*out, S[0]))


def parities(rows, f):
    dub = [(i, 1) for i in rows.get("L or H_d", [])] + [(i, -1) for i in rows.get("H_u", [])]
    for s1 in assign_p(Affine(2, f), items(rows, "Q"), Counter({1: 3})):
        for s2 in assign_p(s1, items(rows, "u"), Counter({1: 3})):
            for s3 in assign_p(s2, items(rows, "d"), Counter({1: 3})):
                yield from assign_p(s3, dub, Counter({1: 3}))


def net_ok(g, p, rows, want):
    """Joint count: for every (class of g, parity) the net number of each species."""
    for sp, target in want.items():
        n = Counter()
        for (row, spread, _), sg in (items(rows, sp) if sp != "L" else [(i, 1) for i in rows.get("L or H_d", [])] + [(i, -1) for i in rows.get("H_u", [])]):
            a, b = g.value(row), p.value(row)
            if a is None or b is None:
                return None
            for e in spread:
                cl = (1 + a + e) % 2
                n[cl if sg > 0 else (1 - cl) % 2, b] += sg
        if {k: v for k, v in n.items() if v} != target:
            return False
    return True


def solve(rows, f, vec, A, only):
    ps = list(parities(rows, f))
    seen = 0
    for q, hu, hd, l, g in search_colour(rows, f, 2, only):
        u, d, e = (1 - q - hu) % 2, (1 - q - hd) % 2, (1 - l - hd) % 2
        want = {"Q": {(q, 1): 3}, "u": {(u, 1): 3}, "d": {(d, 1): 3}}
        L = Counter({(l, 1): 3})
        L[hd, 0] += 1
        L[(1 - hu) % 2, 0] -= 1
        want["L"] = {k: v for k, v in L.items() if v}
        for p in ps:
            seen += 1
            if net_ok(g, p, rows, want) is False:
                continue
            for g1, p1, on in two_flat(g, p, rows, vec, A):
                for g2 in assign(g1, items(rows, "e"), Counter({e: 3}), 2):
                    hit = False
                    for p2 in assign_p(p1, items(rows, "e"), Counter({1: 3})):
                        if net_ok(g2, p2, rows, {"e": {(e, 1): 3}}):
                            hit = True
                            yield seen, (q, hu, hd, l), g2, p2, on
                            break
                    if hit:
                        break


def enlarge(g, p, rows):
    on = []
    for i, row in enumerate(rows["N"]):
        for a, b in switch(g, p, row):
            g, p = a, b
            on.append(i)
            break
    return g, p, on


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    case, j = sys.argv[2], int(sys.argv[3])
    s = d[case][j]
    only = [tuple([int(c)]) for c in sys.argv[5]] if len(sys.argv) > 5 else None
    res = []
    for z in s["sol"]:
        if z["miss"] or half_turn(case, [np.array(v) for v in s["x"]], np.array(z["w"])) is None:
            continue
        rows, f, vec, A = table(case, s, z, full=True)
        best = None
        k = 0
        for seen, pat, g, p, on in solve(rows, f, vec, A, only):
            k += 1
            g, p, on = enlarge(g, p, rows)
            vs = np.array([v for i in on for v in vec["N"][i]])
            _, sup = flat(vs, A)
            rk = int(np.linalg.matrix_rank(vs[sup], tol=1e-6))
            if best is None or (rk, len(sup)) > best[0]:
                best = ((rk, len(sup)), pat, g.p.tolist(), p.p.tolist(), on)
                print(seen, k, best[:2], flush=True)
            if k >= 300:
                break
        print(case, j, z["kY"], "solutions looked at", k, "best", best and best[:2])
        if best:
            res.append({"case": case, "kind": j, "x": s["x"], "w": z["w"], "algebra": s["algebra"], "kY": z["kY"], "q, hu, hd, l": best[1], "g": best[2], "P": best[3], "on": best[4], "rank": best[0][0]})
    with open(sys.argv[4], "w") as fh:
        json.dump(res, fh)
