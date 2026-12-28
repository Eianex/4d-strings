# ruff: noqa: E501, E741
r"""Matter parity as a gauge element of order 2, together with D = 0  (task asym-planes, part 4b)

The square of an order-4 protection (matter 1, Higgs 0, W 2) is a pure gauge element: matter odd, Higgs even, switched-on neutral states even.
Every state (all its copies) has parity p.delta in Z2.  Wanted, species minus mirrors: Q, u, d, L, e net three odd and zero even; doublets net zero even (one H_u, one H_d).
Complete search: D = 0 branch (state on = even, or excluded) inside each solution of the coloured states and doublets.
Run: python FILE SCAN.json CASE KIND
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_classes import Affine, items, table
from asym_planes_flat import flat
from asym_planes_turn import half_turn


def assign(sy, todo, need):
    if not todo:
        if not any(need.values()):
            yield sy
        return
    if sum(abs(v) for v in need.values()) > sum(len(i[0][1]) for i in todo):
        return
    j = next((j for j, i in enumerate(todo) if sy.value(i[0][0]) is not None), 0)
    (n, spread, _), sg = todo[j]
    v = sy.value(n)
    for a in ([v] if v is not None else (1, 0)):
        s2 = sy.impose(n, a)
        if s2 is not None:
            nd = Counter(need)
            nd[a] -= sg * len(spread)
            yield from assign(s2, todo[:j] + todo[j + 1:], nd)


def even_flat(sy, rows, vec, A, fixed=(), out=()):
    can = [i for i, (n, _, _) in enumerate(rows["N"]) if i not in out and sy.value(n) in (None, 0)]
    own = [i for i in can for _ in vec["N"][i]]
    q = np.array([v for i in can for v in vec["N"][i]])
    yes, sup = flat(q, A, few=True)
    if not yes:
        return
    S = [i for i in dict.fromkeys(own[k] for k in sup) if i not in fixed]
    if not S:
        yield sy, sorted(set(fixed))
        return
    s2 = sy.impose(rows["N"][S[0]][0], 0)
    if s2 is not None:
        yield from even_flat(s2, rows, vec, A, (*fixed, S[0]), out)
    yield from even_flat(sy, rows, vec, A, fixed, (*out, S[0]))


def run(case, s, z, stop=1):
    rows, f, vec, A = table(case, s, z, full=True)
    dub = [(i, 1) for i in rows.get("L or H_d", [])] + [(i, -1) for i in rows.get("H_u", [])]
    n = m = 0
    found = []
    base = Affine(2, f)
    # D = 0 first: it does not depend on the matter
    for s1 in assign(base, items(rows, "Q"), Counter({1: 3})):
        for s2 in assign(s1, items(rows, "u"), Counter({1: 3})):
            for s3 in assign(s2, items(rows, "d"), Counter({1: 3})):
                for s4 in assign(s3, dub, Counter({1: 3})):
                    n += 1
                    for s5, on in even_flat(s4, rows, vec, A):
                        m += 1
                        s6 = next(assign(s5, items(rows, "e"), Counter({1: 3})), None)
                        if s6 is not None:
                            found.append((s6.p.tolist(), on))
                            if len(found) >= stop:
                                return n, m, found
    return n, m, found


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    for case, j in ([(sys.argv[2], int(sys.argv[3]))] if len(sys.argv) > 2 else [(c, j) for c in d for j in range(len(d[c]))]):
        s = d[case][j]
        for z in s["sol"]:
            if z["miss"] or half_turn(case, [np.array(v) for v in s["x"]], np.array(z["w"])) is None:
                continue
            n, m, found = run(case, s, z)
            print(case, j, z["kY"], "parities of coloured states and doublets", n, "with D = 0", m, "with the charged singlets", found, flush=True)
