# ruff: noqa: E501, E731, E741
r"""All vacuum patterns of a string where the half turn alone passes the class test: how many extra pairs really get a mass  (task asym-planes, part 6)

For each solution (delta of g, neutral states on): largest D = 0 support, then the mass matrices with independent coefficients, gauge charges cancelled by neutral states that are on (rational cone) and W -> -W.
`light pairs` = pairs left without mass beyond three families and one Higgs pair.
Run: python FILE SCAN.json OUT.json CASE KIND
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes_all import Cone
from asym_planes_classes import state_table
from asym_planes_flat import flat
from asym_planes_multi import study
from asym_planes_turn import half_turn


def ranks(m, memo, seed=0):
    st, A, on = state_table(m)
    q = np.array(sorted({tuple(np.round(v, 9) + 0.) for v in on}))
    yes, sup = flat(q, A)
    assert yes
    q = q[sup]
    k = q.tobytes()
    if k not in memo:
        memo[k] = Cone(q)
    cone = memo[k]
    rng = np.random.default_rng(seed)
    out = {"on": len(q), "rank of the vevs": int(np.linalg.matrix_rank(q, tol=1e-6))}
    for a, b, extra in (("u", "~u", 0), ("d", "~d", 0), ("e", "~e", 0), ("L or H_d", "H_u", 1)):
        if b in st:
            (P, G, _), (R, H, _) = st[a], st[b]
            M = np.array([[cone(p + r) for r in R] for p in P]) * rng.normal(size=(len(P), len(R)))
            M = M - G @ M @ H.T
            out[a] = len(R) - extra - int(np.linalg.matrix_rank(M, tol=1e-8))
    P = st["N"][0]
    g = st["N"][1]
    n0, n1 = (int(round((len(P) + x * np.trace(g)) / 2)) for x in (1, -1))
    out["N0, N1"] = (n0, n1)
    return out


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    case, j = sys.argv[3], int(sys.argv[4])
    s = d[case][j]
    res, memo = [], {}
    for z in s["sol"]:
        if z["miss"] or half_turn(case, [np.array(v) for v in s["x"]], np.array(z["w"])) is None:
            continue
        *_, line, out = study(case, s, z, ["g alone"], 10**9)
        seen = Counter()
        for _, pt, x, *_ in out:
            m = {"case": case, "kind": j, "x": s["x"], "w": z["w"], "algebra": s["algebra"], "kY": z["kY"], "pattern (q, hu, hd, l)": pt, "g": x.tolist()}
            r = ranks(m, memo)
            key = json.dumps(r)
            seen[key] += 1
            if seen[key] == 1:
                res.append({**m, "light pairs": r})
        for k, v in seen.most_common():
            print(v, k)
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh)
