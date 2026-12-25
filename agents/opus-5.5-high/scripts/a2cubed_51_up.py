# ruff: noqa: E501
"""Rank-3 up matrix together with an H_u protected at every order (a2cubed-51): one integer programme over all sets, any number of vevs.

Unlike a2cubed_51_cone.py, an entry of the up matrix (and u ubar) needs a true non-negative combination of the vevs that are on:
sum_v a_v q_v = - q(entry), a_v <= TOP s_v (a_v real: necessary condition; `integer` makes them integers). Sum of a_v = number of vevs.
The other masses enter through the charges only (cone.Programme.matching). Run: python FILE VACUA.jsonl LINE SECONDS
"""

import itertools
import json
import sys
import time

import a2cubed_51_cone as cone
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import numpy as np
from a2cubed_51_cone import W3, D, E, L, Q, U


def flow(p, m, ids, top, integer=False):
    """Binary e and the numbers a_v of a true term of `ids`; cost = number of vevs."""
    e = p.var(1, 0, 1, 1)[0]
    a = p.var(len(m.vev), 0, top, int(integer), 1.0)
    for v, s in zip(a, p.s, strict=True):
        p.add([v, s], [1, -top], -np.inf, 0)
        p.add([v, e], [1, -top], -np.inf, 0)
    qi = sum(m.qf[i] for i in ids)
    for c in range(m.qf.shape[1]):
        p.add([*a, e], [*m.qf[m.vev, c], qi[c]], 0, 0)
    ri = sum(m.rf[i] for i in ids) + 1
    for c in range(3):  # -sum r - 1 >= 0
        p.add([*a, e], [*m.rf[m.vev, c], ri[c]], -np.inf, 0)
    return e, a


def up(p, m, h, top, integer):
    rows, us, bars, qb = cone.sets(m, Q), cone.sets(m, U), cone.sets(m, ps.bar(U)), cone.sets(m, ps.bar(Q))
    cols = [*us, *qb]  # with extra Q pairs the Qbar are columns too (needed from content 27 on)
    rr, cc, out = {}, {}, {}
    for a, b in itertools.product([*rows, *bars], cols):
        if a in bars and b in qb:
            continue
        ids = (a, b) if a in bars or b in qb else (a, b, h)
        if m.ok(*ids):
            e, v = flow(p, m, ids, top, integer)
            rr.setdefault(a, []).append(e)
            cc.setdefault(b, []).append(e)
            out[ids] = e, v
    for g in rr.values():
        p.add(g, 1, 1, 1)
    for g in cc.values():
        p.add(g, 1, 0, 1)
    return out if len(rr) == len(rows) + len(bars) else None


def main(path, line, seconds, top=20):
    r = cone.vacua(path)[int(line)]
    m = cone.Model(r["row"])
    m.symmetry(pv.kept(m.g, cone.positions(m, r)))
    for h in sorted({c[2] for c in m.cubic_up()}):
        ls = [j for j in cone.sets(m, L) if m.ok(h, j)]
        for name, protect, masses, delta in (("no protection", False, (), 0.01), ("protected", True, (), 0.01), ("protected", True, (), 1e-3), ("protected + d, u, e, W by charges", True, (D, U, E, W3), 0.01)):
            t0 = time.time()
            p = cone.programme(m, h, [h] if protect else [], ls, None, masses=masses, up=False, down=False, lepton=False, delta=delta)
            z = up(p, m, h, float(top), False)
            s, on = p.solve(float(seconds), 0.1) if z else ("no by the group", None)
            print(m.row, m.name(h), name, "delta", delta, s, on and len(on), on and {"+".join(m.name(i) for i in ids): round(sum(p.sol[v]), 2) for ids, (e, v) in z.items() if p.sol[e] > 0.5},
                  f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
            if on:
                print("   ", json.dumps([m.name(i) for i in on]))


if __name__ == "__main__":
    main(*sys.argv[1:])
