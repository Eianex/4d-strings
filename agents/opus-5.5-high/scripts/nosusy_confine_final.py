# ruff: noqa: E501, E741
r"""Survivors of nosusy_confine_filter with every remaining charge counted  (task nosusy-confine).

All scalars neutral under SM x H are turned on (best case for masses).  A fermion pair without a mass term under the charges left (each half apart) stays massless: neutral under H and not a Standard Model
singlet = excluded; charged under H = massive only when H confines, so its mass is held at Lambda_H.  Forces again with this matter held; range of 1/alpha and of Lambda_H; the sum over the triple
(Q u h), (Q d h*), (L e h*) of Yukawa charges needs a scalar doublet h with the charge left over.
Run: python FILE FILTERED.json OUT.json
"""
import json
import sys

import numpy as np
from nosusy_confine_filter import bound, dual_coxeter, forces, unpaired
from nosusy_confine_vacuum import span
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6, fields
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from nosusy_z3_vacuum import orbit


def yukawas(p, W, c, a, Y, B):
    """Which of Q u h, Q d h*, L e h* exist with the charges Y, B and a scalar doublet h."""
    def pick(x, col, wk, y):
        t = np.round(x @ c.T).astype(int)
        s = (np.abs(x @ Y - y) < 1e-3) & (np.round(x @ a[0]).astype(int) == wk) & (t == col).all(1)
        return np.unique(np.round(x[s] @ B.T, 3), axis=0)
    h1, h2 = pick(W, (0, 0), 1, .5), pick(W, (0, 0), 1, -.5)
    up, dn = np.vstack([h1, -h2]), np.vstack([-h1, h2])
    Q, u, d, L, e = pick(p, (1, 0), 1, 1 / 6), pick(p, (0, 1), 0, -2 / 3), pick(p, (0, 1), 0, 1 / 3), pick(p, (0, 0), 1, -.5), pick(p, (0, 0), 0, 1.)

    def ok(x, y, z):
        return any(np.abs(i + j + k).max(initial=0) < 2e-3 for i in x for j in y for k in z)
    return ok(Q, u, up), ok(Q, d, dn), ok(L, e, dn)


if __name__ == "__main__":
    L, out = Left("E6E6E6A2A2"), []
    for x in json.loads(open(sys.argv[1]).read()):
        if not (x["masses"] and x["extra"] == 0 and x["gap"][0] < .4):
            continue
        fl, st = fields(M6(L, tuple(x["V"])))
        al, k = algebra(st["roots"]), st["fe"][2][:, 0] > 0
        p, half = st["fe"][1][k], st["fe"][0][k][:, 1]
        a, Y = al[x["w"]][1], np.array(x["Y"])
        c, _ = orient(p, al[x["c"]][1], a)
        sH = [al[f][1] for f in x["H"]]
        H = np.vstack(sH)
        W = np.vstack([orbit(f[1], st["roots"]) for f in fl])
        on = W[(np.abs(W @ np.vstack([c, a, H]).T).max(1) < .5) & (np.abs(W @ Y) < 1e-3)]
        sp = span(on) if len(on) else np.zeros((0, 33))
        J = np.kron(np.eye(11), np.ones(3)) / np.sqrt(3)
        B = np.linalg.svd(np.vstack([sp, J]))[2][len(sp) + 11:]                # all charges left, SM and H included
        u = np.zeros(len(p), bool)
        for t in (0, 1):
            m = half == t
            u[m] = unpaired(p[m], [B], Y)
        neu = np.abs(p @ H.T).max(1) < .5
        singlet = (np.abs(p @ np.vstack([c, a]).T).max(1) < .5) & (np.abs(p @ Y) < 1e-3)
        n = {"SM charged beyond 45": int((u & neu & ~singlet).sum()) - 45, "SM singlets": int((u & neu & singlet).sum()), "charged under H": int((u & ~neu).sum())}
        BY = np.linalg.svd(np.vstack([sp, J, c, a, H]))[2][len(sp) + 11 + 3 + len(H):]
        yk = yukawas(p[half == (0 if "Q" in x["halves"][0] and "u" in x["halves"][0] else 1)], W, c, a, Y, BY)
        C, U, h = bound(p[~neu & ~u], c, a, Y, sH), bound(p[~neu & u], c, a, Y, sH), [dual_coxeter(al[f][0]) for f in x["H"]]
        N, good = {tuple(t[:3]): t[3] for t in x["neutral pairs"]}, []
        for v in np.arange(2., 48, 1.):
            g = forces(N, C, h, x["kY"], xs=[v], held=U)
            if g[0] < .4:
                good.append(g)
        r = {"V": x["V"], "algebra": "".join(x["algebra"]), "HN": x["HN"], "H": x["H"], "node": x["node"], "c": x["c"], "w": x["w"], "kY": x["kY"], "Y": x["Y"], "N_b-N_f": st["n"], "without partner": n, "yukawas": yk, "charges left": len(BY) - 1,
             "x": [good[0][1], good[-1][1]] if good else None, "example": good[len(good) // 2] if good else None, "gap": x["gap"], "neutral pairs": x["neutral pairs"]}
        out.append(r)
        print({k: v for k, v in r.items() if k != "Y"}, flush=True)
    with open(sys.argv[2], "w") as f:
        f.write("[\n" + ",\n".join(json.dumps(r) for r in out) + "\n]\n")
