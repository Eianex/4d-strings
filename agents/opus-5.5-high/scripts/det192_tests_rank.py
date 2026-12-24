"""Second pass: masses with order <= NMAX and the up matrix of the light quarks, one JSON line per
row.

Light Q and u: kernels of the mass matrices up to NMAX (random invariant coefficients). Light H_u:
the
kernel of the cubic H_u-L matrix (`open`), and the lightest direction of the full one (`lightest`).
up: number of open directions that couple at order 3, `automatic` if every one of them gives rank 1
(a single Q or a single u couples), best y1 with y2/y1 < 0.05, and y1, y2/y1 of the lightest
direction with all couplings up to NMAX. Units g_st.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;(index_audit_*.py) python FILE H_DIR LIST OUT NMAX
SEEDS ROW ...
"""

import json
import sys
import time

import det192_tests_orders as od
import det192_tests_rules as ru
import det192_tests_scan as sc
import det192_tests_vacuum as va
import numpy as np
from scipy.optimize import minimize


def light(m, n):
    """Left vectors (rows of m) of the n smallest singular values."""
    u, _, _ = np.linalg.svd(m, full_matrices=True)
    return u[:, m.shape[0] - n:].conj()


def two(y):
    s = np.linalg.svd(y, compute_uv=False)
    return s[0], s[1] / s[0] if s[0] > 1e-12 else 0.


def best(y, seed=0):
    """Largest y1 over unit H_u directions with y2 / y1 < 0.05."""
    k, rng, top = y.shape[2], np.random.default_rng(seed), (0., 1.)

    def cost(c):
        z = c[:k] + 1j * c[k:]
        a, r = two(y @ (z / np.linalg.norm(z)))
        return -a + 20 * max(0, r - .045)
    for i in range(k + 12):
        c = np.r_[np.eye(k)[i], np.zeros(k)] if i < k else rng.normal(size=2 * k)
        c = minimize(cost, c + 1e-3, method="Powell", options={"maxiter": 60}).x
        z = c[:k] + 1j * c[k:]
        a, r = two(y @ (z / np.linalg.norm(z)))
        if r < .05 and a > top[0]:
            top = a, r
    return top


def second_pass(f, nmax, seed):
    t0 = time.time()
    good, _ = ru.monomials3(f)
    inv = ru.invariants(f, good)
    vac = va.Vacuum(f, seed=seed)
    if vac.v is None or vac.unbroken != 12:
        return {"model": f.name, "seed": seed, "unbroken": vac.v is not None and vac.unbroken}
    o, rng = od.Orders(f, vac), np.random.default_rng(seed)
    o.known = dict(va.terms3(inv, seed))
    v, out = vac.v * va.UNIT, {"model": f.name, "seed": seed, "pairs": {}, "rank": {}, "masses": {}}
    y3 = od.tensor(vac, o.known)
    for n in range(3, nmax + 1):
        if n > 3:
            for t in va.TYPES.values():
                o.terms(od.heads(vac, t, va.bar(t)), n - 2, rng)
            o.terms(od.heads(vac, va.TYPES["Q"], (-1, 0, 0, -4), (0, 0, -1, 3)), n - 3, rng)
        res = va.masses(vac, va.second(f, o.known.items(), v))
        for a, (sh, r, s, _) in res.items():
            out["pairs"][a] = min(sh)
            out["rank"].setdefault(a, []).append(r)
            out["masses"][a] = [float(f"{x:.3g}") for x in s[:min(sh)]]
    y = od.tensor(vac, o.known)
    # physical bases: Q high (rows), u low (columns of the conjugate problem), H_u low
    qb = vac.physical(va.TYPES["Q"])[0]
    lq = qb @ light(res["Q"][3], 3)
    # u: states with label (-1, 0, 0, -4) are the lowest weights of u = (0, 1, 0, -4)
    ub, _ = vac.physical((-1, 0, 0, -4), False)
    w = va.second(f, o.known.items(), v)
    w3 = va.second(f, [(m, c) for m, c in o.known.items() if len(m) == 3], v)
    lu = ub @ light(ub.T @ (w @ vac.physical((1, 0, 0, 4))[0]), 3)
    hb, _ = vac.physical((0, 0, -1, 3), False)
    lb, _ = vac.physical((0, 0, 1, -3))
    m = hb.T @ (w3 @ lb)
    ho = hb @ light(m, m.shape[0] - va.rank(m)[0])
    h1 = hb @ light(hb.T @ (w @ lb), 1)
    qs, us, hs = (vac.states(t, h) for t, h in ((va.TYPES["Q"], True), ((-1, 0, 0, -4), False),
                                                ((0, 0, -1, 3), False)))

    def cut(t, h):
        return np.einsum("abc,ai,bj,ck->ijk", t, qs.conj().T @ lq, us.conj().T @ lu,
            hs.conj().T @ h,
                         optimize=True)
    a = cut(y3, ho)
    ranks = [va.rank(np.moveaxis(a, i, 0).reshape(a.shape[i], -1))[0] for i in range(3)]
    out["up"] = {"open H_u": ho.shape[1], "that couple": ranks[2], "Q, u that couple": ranks[:2],
                 "automatic": bool(ranks[2] and min(ranks[:2]) == 1)}
    if ranks[2]:
        out["up"]["best y1, ratio"] = best(a)
        g = np.random.default_rng(1)
        r = [two(a @ (z / np.linalg.norm(z))) for z in g.normal(size=(200, a.shape[2], 2)) @ [1,
            1j]]
        out["up"]["random open direction: median y1, ratio"] = np.median(r, 0).tolist()
    out["up"]["lightest H_u, all orders: y1, ratio"] = two(cut(y, h1)[:, :, 0])
    vec = vac.vectors()
    out["vectors"] = {n: [float(f"{x:.3g}") for x in vec.get(t, []) if x > 1e-6]
                      for n, t in va.TYPES.items()}
    out["too big"], out["s"] = o.big, round(time.time() - t0, 1)
    return out


if __name__ == "__main__":
    right, rows = ru.Right(), list(sc.rows22(sys.argv[2]))
    for i in map(int, sys.argv[6:]):
        f = sc.from_audit(right, sys.argv[1], rows[i])
        for seed in range(int(sys.argv[5])):
            rec = {"row": i, "order": int(sys.argv[4]), **second_pass(f, int(sys.argv[4]), seed)}
            with open(sys.argv[3], "a") as fo:
                fo.write(json.dumps(rec, default=float) + "\n")
