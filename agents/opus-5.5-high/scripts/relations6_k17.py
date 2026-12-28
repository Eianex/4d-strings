# ruff: noqa: E501, E731, E741
r"""The relation for k_Y = 17/3 on the stored live choices of Z3 x Z3 (task relations-6; spectra rebuilt from data/order6hyper_live.json).

anomaly   sum over massless left-handed states of [ - (20/3) A3 + A2 + A_Y ] x charge, and of A2 - A3, for the 16 Cartan charges: zero along every direction orthogonal to the Standard Model roots.
orders    sign of ln J with one common size v < 1 for all vevs: ln J = ln(1/v) x N,  N = 5 Q + 2 u + 3 d - L - e  summed over (degree - 2) of data/order6hyper_pairs.json (least degrees, no coefficient).  The forces ask for ln J of about +14 ln(M_s/m_S).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE   (data/relations6_k17.json)
"""

import json
from fractions import Fraction as Fr

import numpy as np
import order6_close as K
import order6_residual as R
import relations6 as r6
from order6_z33_top import spec

K17 = {"Q": 5, "u": 2, "d": 3, "L": -1, "e": -1}


def anomaly(e):
    P, _ = spec(*e["id"])
    a, b = e["id"][2:4]
    if e["id"][4]:
        a, b = -a, -b
    w, J, *_ = R.model(P, a, b, ["0"] * 16)
    w, m = np.asarray(w, float) / 6, np.asarray(J)[:, 6].astype(float)
    Y = np.array([float(Fr(q)) for q in e["Y"]])
    T = K.T.astype(float)                                                    # simple roots: colour, colour, weak (order6_close)
    q = lambda c: (m[:, None] * (w @ c)[:, None] ** 2 * w).sum(0)
    A3, A2, AY = q(T[0]) / 4, q(T[2]) / 4, q(Y)                              # sum (w.root)^2 = 4 T(r) per multiplet
    free = np.linalg.svd(T)[2][3:]                                           # directions orthogonal to the roots of the Standard Model
    v = [free @ z for z in (-20 / 3 * A3 + A2 + AY, A2 - A3, A3)]
    return [float(f"{np.abs(z).max():.1e}") for z in v]


def main():
    live = json.loads((r6.DATA / "order6hyper_live.json").read_text())
    rows = []
    for e in live:
        rows.append({"id": e["id"], "relation, weak - colour, size of A3": anomaly(e)})
    worst = np.array([r["relation, weak - colour, size of A3"] for r in rows])
    print(len(rows), "live choices; largest", worst.max(0), "least size of A3", worst[:, 2].min())
    out = {"note": __doc__, "choices": len(rows), "largest violation: relation, weak - colour": worst.max(0)[:2].tolist(), "A3 between": [float(worst[:, 2].min()), float(worst[:, 2].max())], "orders": []}
    for r in json.loads((r6.DATA / "order6hyper_pairs.json").read_text()):
        n = {}
        for k in K17:
            if k in r:
                steps, last, tot = sorted((int(d), v) for d, v in r[k]["at most this many pairs up to degree"].items()), 0, 0
                for d, v in steps:
                    tot, last = tot + (d - 2) * (v - last), v
                n[k] = tot
        out["orders"].append({"id": r["id"], "sums of orders": n, "N": sum(K17[k] * v for k, v in n.items())})
    print([z["N"] for z in out["orders"]])
    (r6.DATA / "relations6_k17.json").write_text(json.dumps(out, indent=0))


if __name__ == "__main__":
    main()
