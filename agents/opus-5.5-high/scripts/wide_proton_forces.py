# ruff: noqa: E501
"""One-loop forces of the 91 contents of a2cubed-wide with every mass free (task wide-proton, point 2a and 2b).

k = (2, 2, 10/3), inputs of a2cubed_rank_tests.py (712eb02b), M_s = 5.27e17 g_st GeV, no string thresholds, 5 <= 1/alpha_st <= 25. Superpartners at m_S.
A pair with fermions at M > m_S counts db log(M_s / M); below m_S its scalars stay at m_S, so it counts db (log(M_s / m_S) + 2/3 log(m_S / M)). For free copies this
is an interval for the sum of each type, so the least miss is one linear programme for each cell of 1/alpha_st: exact over all choices of masses.
A broken vector pair with the charges of t, massive multiplet of mass M_V, counts -2 db(t) log(M_s / M_V) (vector -3, eaten chiral pair +1).
Eaten chiral pairs are taken away from the content. Exact counts, numerical programme.
Run: python FILE a2cubed_wide.json OUT.json
"""

import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

D, U, Q, E, X = (1, 0, 0, 2), (1, 0, 0, -4), (0, 1, 1, 1), (0, 0, 0, 6), (1, 0, 1, 5)
MS = (1e3, 1e10, 1e12)


def reach(t, ms, m_s, floor):
    """Largest coefficient of db(t) for one copy."""
    low, a = floor.get(t, 2.5e3 if t[0] or t[1] else 1e3), log(ms / m_s)
    return log(ms / low) if low >= m_s else a + 2 / 3 * log(m_s / low)


def miss(pairs, m_s, floor, vectors=None, cells=np.arange(5.25, 25, 0.5)):
    best = (99.0, None)
    ts, vs = list(pairs), list(vectors or {})
    for x0 in cells:
        ms = 5.27e17 * sqrt(4 * pi / x0)
        r = rt.INV - rt.SM * log(ms / rt.MZ) / 2 / pi - rt.SUSY * log(ms / m_s) / 2 / pi
        n = len(ts) + len(vs)
        a = np.zeros((3, n + 2))
        bnd = []
        for i, t in enumerate(ts):
            a[:, i] = rt.db(t) / 2 / pi
            bnd.append((0, pairs[t] * reach(t, ms, m_s, floor)))
        for i, t in enumerate(vs, len(ts)):
            a[:, i] = -2 * rt.db(t) / 2 / pi
            bnd.append((0, vectors[t] * log(ms / (1e4 if t == E else 1e16))))  # e type: no proton decay
        a[:, n] = rt.K
        m = np.zeros((3, n + 2))
        m[:, -1] = 1
        s = linprog(np.eye(n + 2)[-1], np.vstack([a - m, -a - m]), np.r_[r, -r], bounds=[*bnd, (x0 - 0.25, x0 + 0.25), (0, None)], method="highs")
        if s.status == 0 and s.x[-1] < best[0] - 1e-9:
            best = float(s.x[-1]), {"1/alpha_st": round(float(s.x[n]), 2), "sum of logs": {rt.name(t): round(float(v), 1) for t, v in zip([*ts, *(f"vector {rt.name(t)}" for t in vs)], s.x, strict=False)}}
    return round(best[0], 2), best[1]


def row(pairs, vectors):
    out = {}
    for m_s in MS:
        k = f"{m_s:.0e}"
        out[k] = {"d, u >= 1e16": miss(pairs, m_s, {D: 1e16, U: 1e16})[0], "d, u >= 1e4": miss(pairs, m_s, {D: 1e4, U: 1e4})[0]}
        if vectors:
            out[k]["light vector too, d, u >= 1e16"] = miss(pairs, m_s, {D: 1e16, U: 1e16}, vectors)[0]
            out[k]["light vector too, d, u >= 1e4"] = miss(pairs, m_s, {D: 1e4, U: 1e4}, vectors)[0]
    return out


def main(wide, out):
    import a2cubed_check_models as cm
    import a2cubed_rank_fields as rf
    import wide_proton_scan as ws

    res = {"content 28": row({D: 9, (0, 0, 1, -3): 8, E: 7, (2, 0, 0, -2): 1, (0, 0, 2, 0): 1}, {}), "content 51": row({D: 5, (0, 0, 1, -3): 10, E: 11, U: 1, (0, 0, 2, 0): 2}, {})}
    print(res)
    defs = "local/d/wide91.json"
    for n, m in enumerate(ws.definitions(wide, defs)):
        p = {tuple(int(v) for v in k.strip("()").split(",")): c for k, c in m["extra pairs (l1, l2, 2T, 6Y)"].items()}
        v = {}
        if m["roots with SM charge beyond the SM"]:
            st = rt.Study.__new__(rt.Study)
            st.f = Roots(cm, defs, n, m, rf)
            v = dict(rt.Study.vector_types(st))
        q = {t: c - v.get(t, 0) for t, c in p.items()}
        assert min(q.values()) >= 0
        res[m["key"]] = {"pairs after breaking": {rt.name(t): c for t, c in q.items() if c}, "vectors": {rt.name(t): c for t, c in v.items()}, "rule": m["force rule leaves it open"], "miss": row({t: c for t, c in q.items() if c}, v)}
        print(m["key"], json.dumps(res[m["key"]]), round(cm.memory()), "MB", flush=True)
        json.dump(res, open(out, "w", encoding="utf8", newline="\n"), indent=0)


class Roots:
    """The few attributes of Fields that vector_types needs."""

    def __init__(self, cm, defs, n, m, rf):
        o, tor = m["engine (order of planes, torsion)"]
        f = rf.load(defs, n, o, tor)
        self.lat, self.fr, self.sm, self.roots, self.y, self.flip = f.lat, f.fr, f.sm, f.roots, f.y, f.flip


if __name__ == "__main__":
    main(*sys.argv[1:])
