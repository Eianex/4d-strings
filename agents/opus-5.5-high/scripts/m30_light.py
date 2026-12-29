# ruff: noqa: E501, E741
"""Do the light states of the stored flat directions of M30 overlap with the fields that have a cubic mass?

Exact: three-field masses g |v| (sign), kernels and overlaps; which entries of more fields are allowed
(necessary rule of sixth_susy_orders).  Not computed: coefficients of terms with more than three fields.
Run: python m30_light.py
"""

import json

import m30_engine as eng
import numpy as np
from m30_compare import match, stored
from m30_values import DATA, Values, hypercharge
from scipy.optimize import linprog

T3, B3 = (1, 0), (-1, 0)
KINDS = {                                                             # field, conjugate partner (same component with opposite charges), T3 components
    "Q": (("3", 2, 1), T3, 1, ("3b", 2, -1), B3, -1),
    "u": (("3b", 1, -4), B3, 0, ("3", 1, 4), T3, 0),
    "d": (("3b", 1, 2), B3, 0, ("3", 1, -2), T3, 0),
    "e": (("1", 1, 6), (0, 0), 0, ("1", 1, -6), (0, 0), 0),
    "H": (("1", 2, 3), (0, 0), -1, ("1", 2, -3), (0, 0), 1),
}


def points(P, n, seed=0):
    """Interior points of {X >= 0, sum X p = 0}, largest X equal to one: positive means of corners."""
    rng = np.random.default_rng(seed)
    q = P @ np.linalg.svd(P, full_matrices=False)[2].T
    rays = []
    for _ in range(300):
        r = linprog(rng.normal(size=len(P)), A_eq=np.vstack([q.T, np.ones(len(P))]), b_eq=np.r_[np.zeros(q.shape[1]), 1], bounds=(0, None), method="highs-ds")
        if not any(np.abs(r.x - y).max() < 1e-7 for y in rays):
            rays.append(r.x)
    rays = np.array(rays)
    out = [w @ rays for w in rng.exponential(size=(n, len(rays)))]
    return rays, [x / x.max() for x in out]


def matrix(s, rows, cols, v):
    m = np.zeros((len(rows), len(cols)))
    at = {x: n for n, x in enumerate(cols)}
    for n, i in enumerate(rows):
        for a, b, e in s.of[i]:
            for p, q in ((a, b), (b, a)):
                if p in at and q in v:
                    m[n, at[p]] += e * v[q]
    return m


def kernel(m):
    """Null vectors on the left side of m (light fields of the rows), as columns."""
    u, w, _ = np.linalg.svd(m)
    return u[:, int((w > 1e-9).sum()):]


def main():
    s = Values(eng.M30, hypercharge())
    D, d, M, oldodd = stored()
    perm, _ = match(s, M)
    inv = np.argsort(perm)
    odd = np.zeros(len(perm), bool)
    odd[perm] = oldodd
    from sixth_susy_orders import Orders

    res = {}
    heavy = {"top": ("u", [316, 317], "Hu", [245, 246]), "bottom": ("d", [406, 407], "Hd", [154, 155]), "tau": ("e", [352], "Hd", [324, 325])}
    for v in D["vacua"]:
        old = v["fields on (index of sixth_susy_yukawa.Model)"]
        on = [int(perm[i]) for i in old]
        assert not odd[on].any() and np.abs(s.yy[on]).max() == 0
        rays, X = points(s.P[on], 6)
        print("==", v["label"], len(on), "fields on, flat cone dimension", np.linalg.matrix_rank(rays), "rays", len(rays))
        O = Orders(M, old, 4)
        out = {"on": on}
        for nm, (ka, ca, ta, kb, cb, tb) in KINDS.items():
            for par in (1, 0):
                a = [i for i in s.comp(ka, ca, ta) if odd[i] == par]
                b = [i for i in s.comp(kb, cb, tb) if odd[i] == par]
                if not a and not b:
                    continue
                ranks, over = set(), {}
                for x in X:
                    val = dict(zip(on, np.sqrt(x), strict=True))
                    m = matrix(s, a, b, val) if a and b else np.zeros((len(a), len(b)))
                    ka_, kb_ = kernel(m), kernel(m.T)
                    ranks.add(len(a) - ka_.shape[1])
                    for lst, ker, side in ((a, ka_, 0), (b, kb_, 1)):
                        for n, i in enumerate(lst):
                            over.setdefault((side, i), []).append(float(np.linalg.norm(ker[n])))
                name = nm + ("(odd)" if par else "(even)")
                want = {316, 317, 245, 246, 406, 407, 154, 155, 352, 324, 325, 287, 346, 347, 334, 335}
                keep = {i: [round(min(z), 3), round(max(z), 3)] for (_, i), z in over.items() if i in want}
                T = O.table(inv[a], inv[b]) if a and b else np.zeros((0, 0))
                print("  ", name, len(a), "x", len(b), "cubic rank", ranks, "overlap of the coupled fields with the light space (min, max):", keep)
                if nm == "H" and not par:
                    print("     orders (number of vevs, -1: none up to 4) rows Hu", a, "columns Hd", b)
                    print("     " + str(T).replace("\n", "\n     "))
                    out["orders H"] = {"Hu": a, "Hd": b, "table": T.tolist()}
                out[name] = {"size": [len(a), len(b)], "cubic rank": sorted(ranks), "overlap": {str(k): z for k, z in keep.items()}}
        res[v["label"]] = out
    return res, heavy


if __name__ == "__main__":
    r, _ = main()
    (DATA / "m30_light.json").write_text(json.dumps(r) + "\n")
