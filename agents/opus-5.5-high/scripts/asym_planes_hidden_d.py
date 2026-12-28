# ruff: noqa: E501
r"""D = 0 of the two stored solutions of asym-planes with ALL hidden generators, and the anomaly of their matter parity  (integration 42)

asym_planes_sm.py solves D = 0 for the 22 commuting directions only.  An off-diagonal D-term needs two states that are on, differ by a hidden root and sit in the same copy.
Every state comes in three copies, so it is enough to colour the graph of such pairs with three colours.  If that is impossible a smaller set of states is looked for.
Parity: sum over triplets (weak doublets) of the class modulo 2; the kinds come three times.
Run: python FILE ../data/asym_planes_hidden_d.json
"""

import json
import pathlib
import sys

import numpy as np
from asym_planes_all import Cone, second
from asym_planes_flat import flat
from asym_planes_free import content
from asym_planes_lattice import states
from asym_planes_proton import MIRROR, prepare
from asym_planes_scan import colour

DATA = pathlib.Path(__file__).parents[1] / "data"
MODELS = {"M21": "model k_Y 5/3, vacuum of the rule", "M20": "model k_Y 8/3, vacuum of the rule"}
HALF = ("(1,1) -3.0", "(1,1) 3.0")


def ranks(full, q):
    """{kind: [states, partners, rank of the mass matrix]} with the states q on, independent coefficients."""
    cone, rng, out = Cone(q), np.random.default_rng(0), {}
    for a, b in (*MIRROR, HALF, ("(1,2) 0.0", "(1,2) 0.0")):
        if a in full and b in full:
            m = np.array([[cone(p + t) for _, t in full[b]] for _, p in full[a]])
            r = rng.normal(size=m.shape)
            out[a] = [*m.shape, int(np.linalg.matrix_rank(m * (r + r.T if a == b else r), tol=1e-9))]
    return out


def study(m, tries=400):
    name, s = m["case"].split()[0], {"x": m["x"]}
    _, on, total, _, _ = prepare(m["case"], s, np.array(m["w"]))
    chi = np.array(m["delta"])
    q = np.unique(np.round([p for n, p in on if n @ chi % 2 == 0], 9), axis=0)
    q = q[flat(q, total)[1]]
    r, k, _ = states(name, second(m["case"]), [np.array(v) for v in m["x"]])
    c, w2 = colour(name)
    seen = np.vstack([c, w2])
    hidden = np.array([x for x in r[k == 0] if np.abs(seen @ x).max() < 1e-6])
    n = len(q)
    near = [{j for j in range(n) if j != i and np.abs(hidden - (q[i] - q[j])).max(1).min() < 1e-5} for i in range(n)]
    full, *_ = content({"case": m["case"], "kind": m["kind"], "w": m["w"]}, s)
    best, rng = (), np.random.default_rng(0)
    for _ in range(tries):
        col = {}
        for i in rng.permutation(n):
            free = [c for c in range(3) if all(col.get(j) != c for j in near[i])]
            if free:
                col[i] = free[rng.integers(len(free))]
        idx = sorted(col)
        yes, sup = flat(q[idx], total)
        if yes and len(sup) > len(best):
            best = [idx[i] for i in sup]
        if len(best) == n:
            break
    kinds = m["sectors:classes"]
    odd = {a: 3 * sum(x.endswith(":1") for x in v) for a, v in kinds.items()}
    return {
        "case": m["case"], "kind": m["kind"], "states on": n, "pairs that differ by a hidden root": sum(map(len, near)) // 2,
        "on with D = 0 for every hidden generator": len(best), "rank": int(np.linalg.matrix_rank(q[best], tol=1e-6)), "rank before": int(np.linalg.matrix_rank(q, tol=1e-6)),
        "masses [states, partners, rank]": ranks(full, q[best]), "masses before": ranks(full, q),
        "odd colour triplets": 2 * odd["Q"] + sum(odd.get(a, 0) for a in ("u", "d", "~d")),
        "odd weak doublets": 3 * odd["Q"] + sum(odd.get(a, 0) for a in ("H_u", "L or H_d", "(1,2) 0.0")),
    }  # fmt: skip


if __name__ == "__main__":
    stored = json.loads((DATA / "asym_planes.json").read_text())
    out = {a: study(stored[b]) for a, b in MODELS.items()}
    print(json.dumps(out, indent=1))
    pathlib.Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + "\n")
