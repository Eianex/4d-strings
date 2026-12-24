"""Real D-flat points on a set of det192_28_684_search.py: masses by order, light H_u, top.

Vevs solve D = 0 for all 74 generators (Fayet-Iliopoulos included) on the pieces of the set. Masses:
random coefficients invariant under the whole level-1 group (det192_tests_orders.py), order <= NMAX.
Light Q, u: three smallest singular directions; light H_u: kernel of the full H_u-L matrix. y1 in
g_st. One JSON line per point.
Run: ... python FILE SETS INDEX NMAX SEEDS OUT
"""

import json
import sys
import time

import det192_28_684_lib as lib
import det192_tests_orders as od
import det192_tests_rank as rk
import det192_tests_vacuum as va
import numpy as np

HU, UC, LL = (0, 0, -1, 3), (-1, 0, 0, -4), (0, 0, 1, -3)


def point(f, p, pieces, seed):
    a = va.Vacuum(f, v=np.zeros(len(f.p), complex) + 1e-30)
    v = a.solve(seed, p.state[:, pieces])
    return (None, a.residue) if v is None else (va.Vacuum(f, v=v), a.residue)


def evaluate(f, p, inv, pieces, nmax, seed, extra=()):
    t0 = time.time()
    vac, res = point(f, p, pieces, seed)
    if vac is None:
        return {"seed": seed, "D": res}, None
    o, rng = od.Orders(f, vac), np.random.default_rng(seed)
    o.used = {}
    o.known = dict(va.terms3(inv, seed))
    v = vac.v * va.UNIT
    out = {"seed": seed, "D": res, "unbroken": vac.unbroken, "ranks": {}, "pairs": {},
           "masses": {}, "eaten": {n: vac.physical(t)[1] for n, t in va.TYPES.items()}}
    for n in range(3, nmax + 1):
        if n > 3:
            for t in va.TYPES.values():
                o.terms(od.heads(vac, t, va.bar(t)), n - 2, rng)
            o.terms(od.heads(vac, va.TYPES["Q"], UC, HU), n - 3, rng)
        w = va.second(f, o.known.items(), v)
        got = va.masses(vac, w)
        for a, (sh, r, s, _) in got.items():
            out["pairs"][a] = min(sh)
            out["ranks"].setdefault(a, []).append(r)
            out["masses"][a] = [float(f"{x:.3g}") for x in s[:min(sh)]]
    y = od.tensor(vac, o.known)
    lq = vac.physical(va.TYPES["Q"])[0] @ rk.light(got["Q"][3], 3)
    ub = vac.physical(UC, False)[0]
    lu = ub @ rk.light(ub.T @ (w @ vac.physical((1, 0, 0, 4))[0]), 3)
    hb, lb = vac.physical(HU, False)[0], vac.physical(LL)[0]
    m = hb.T @ (w @ lb)
    s = np.linalg.svd(m, compute_uv=False)
    lh = hb @ rk.light(m, 1)
    qs, us, hs = vac.states(va.TYPES["Q"]), vac.states(UC, False), vac.states(HU, False)
    z = np.einsum("abc,ai,bj,c->ij", y, qs.conj().T @ lq, us.conj().T @ lu,
                  (hs.conj().T @ lh)[:, 0], optimize=True)
    s3 = np.linalg.svd(z, compute_uv=False)
    out["H_u-L singular values"] = [float(f"{x:.2g}") for x in s]
    out["up eigenvalues"] = [float(f"{x:.3g}") for x in s3]
    out["light H_u"] = {int(f.mult[i]): round(float(abs(lh[i, 0])**2), 3)
                        for i in np.flatnonzero(np.abs(lh[:, 0])**2 > .01)}
    vec = vac.vectors()
    out["vectors"] = {n: [float(f"{x:.3g}") for x in vec.get(t, []) if x > 1e-6]
                      for n, t in va.TYPES.items()}
    out["singlet vevs"] = {i: float(f"{abs(np.vdot(p.state[:, i], vac.v)):.3g}") for i in pieces}
    out["too big"], out["s"] = o.big, round(time.time() - t0, 1)
    return out, (vac, o)


if __name__ == "__main__":
    f, _, inv = lib.load()
    p = lib.Pieces(f)
    rec = json.load(open(sys.argv[1]))[int(sys.argv[2])]
    pieces = [i for c in rec["pieces"] for i in c]
    for seed in range(int(sys.argv[4])):
        r, _ = evaluate(f, p, inv, pieces, int(sys.argv[3]), seed)
        r["set"] = sys.argv[1].split("/")[-1] + ":" + sys.argv[2]
        with open(sys.argv[5], "a") as fo:
            fo.write(json.dumps(r) + "\n")
        print(json.dumps({k: r[k] for k in r if k not in ("vectors", "singlet vevs")}), flush=True)
