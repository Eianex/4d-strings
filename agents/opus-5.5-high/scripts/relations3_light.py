# ruff: noqa: E501
r"""The three light families and the Higgs pair at a zero (task relations-3): their classes under the exact symmetry and the sizes of the Yukawa matrices.

Classes: cosets of the lattice of the vevs (generic_count_lib), exact.  Light fields: null vectors of the mass matrices from W, coset by coset.
Entries of every matrix: the largest allowed product of the vevs of the point (m13_point.largest, coefficient 1 times 2.5^(degree - 3)) with a drawn phase and a size from 0.5 to 2: orders of magnitude only.
Run: python FILE LABELS.pkl ZERO.json OUT.json DRAWS      ZERO: data/relations3_zero.json
"""

import json
import sys

import numpy as np
from generic_count_lib import Model, inside, reduce
from m13_point import largest

PAIR = {"Q": "Qb", "u": "ub", "d": "db", "e": "eb", "L": "H"}


def main(labels, zero, out, draws):
    z = json.load(open(zero))
    m = Model(labels)
    on = [m.c.name.index(v) for v in z["on"]]
    logs, b, st, memo = np.array(z["vevs"])[:, 0], m.lattice(on), {}, {}
    for j, t in enumerate(m.type):
        st.setdefault(t, []).append(j)

    def size(*f):
        x, r = m.x[list(f)].sum(0), m.c.r[list(f)].sum(0)
        key = tuple(x.tolist()), tuple(r.tolist())
        if key not in memo:
            memo[key] = largest(m, on, logs, list(f)) if inside(b, m.t - x) else None
        return memo[key]

    coset = {j: reduce(b, m.x[j].tolist()) for k in [*PAIR, *PAIR.values()] for j in st.get(k, [])}
    mass = {k: {(i, j): size(i, j) for i in st[k] for j in st.get(c, [])} for k, c in PAIR.items()}
    print("masses done", len(memo), flush=True)
    res, yuk = {"draws": []}, {}
    for s in range(int(draws)):
        rng = np.random.default_rng(s)

        def num(v, rng=rng):
            return 0 if v is None else np.exp(v[0]) * rng.uniform(0.5, 2) * np.exp(2j * np.pi * rng.random())

        heavy, light = {}, {}
        for k, c in PAIR.items():
            a = np.array([[num(mass[k][i, j]) for j in st.get(c, [])] for i in st[k]], complex).reshape(len(st[k]), -1)
            sv = np.linalg.svd(a, compute_uv=False) if a.size else []
            heavy[k] = [float(f"{v:.1e}") for v in sv if v > 1e-13]
            for t, y in ((k, a), (c, a.T)):
                for q in {coset[i] for i in st.get(t, [])}:
                    ix = [n for n, i in enumerate(st[t]) if coset[i] == q]
                    u, w, _ = np.linalg.svd(y[ix], full_matrices=True)
                    null = u[:, int((w > 1e-13).sum()) :].conj()
                    if null.shape[1]:
                        light.setdefault(t, []).append(([st[t][n] for n in ix], null))
        count = {t: [v.shape[1] for _, v in x] for t, x in light.items()}
        # a pair eaten by a broken vector with charge stays massless in W: with the class of a family it leaves 4 states there and the three largest singular values are kept
        fam = {t: next(x for x in light[t] if x[1].shape[1] in (3, 4)) for t in "QudeL"}
        hd, hu = (next(x for x in light[t] if x[1].shape[1] == 1) for t in ("L", "H"))
        o = {"light, by coset": count, "heavy": heavy, "yukawa": {}}
        for name, x, y, h in (("up", "Q", "u", hu), ("down", "Q", "d", hd), ("lepton", "L", "e", hd)):
            if name not in yuk:
                yuk[name] = {(i, j, k): size(i, j, k) for i in fam[x][0] for j in fam[y][0] for k in h[0]}
                print(name, "done", len(memo), flush=True)
            t = np.array([[[num(yuk[name][i, j, k]) for k in h[0]] for j in fam[y][0]] for i in fam[x][0]], complex)
            o["yukawa"][name] = [float(f"{v:.1e}") for v in np.linalg.svd(fam[x][1].T @ (t @ h[1][:, 0]) @ fam[y][1], compute_uv=False)]
            res[f"{name}: products by degree"] = {int(n): sum(v is not None and v[1] == n for v in yuk[name].values()) for n in sorted({v[1] for v in yuk[name].values() if v})}
        res["draws"].append(o)
        print(o, flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
