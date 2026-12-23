"""Models P2 (0,165; 4,6,0) and P3 (0,165; 4,3,35) of e6_fi_search.py, independent checks and labels.

    check     as e6_model_p.py: Hamiltonian enumeration at the generic point and at the valley, exact
              charges, Green-Schwarz, SU(2) anomaly, charge rule at all masses, lightest gravitino
    exact     the exact modular engine at the valley, state by state, and the 144 modular pairs
    labels    right-moving labels of every state (e6_model_p_labels.py), stored in DIR/TAG
DIR contains orb0.pkl and the folders of e6_fi_search.py; TAG = P2, P3 or a folder name.
    python e6_models_p23.py DIR TAG check|exact|labels
"""

import itertools
import json
import pickle
import sys
from pathlib import Path

import e6_model_p as mp
import e6_model_p_labels as ml
import e6_no_susy as ns
import e6_parent_first as pf
import numpy as np
import sympy as sp
import verify_610_hamiltonian as vh

TAGS = {"P2": "0_165_4_6_0", "P3": "0_165_4_3_35", "P": "0_165_4_31_0"}


def get(folder, tag):
    """(child, {"zero": generic plane, "valley": rational plane next to the valley})."""
    sub = Path(folder) / TAGS.get(tag, tag)
    c, w = pickle.loads((sub / "child.pkl").read_bytes())
    r = json.loads((sub / "result.json").read_text())
    return c, {"zero": w, "valley": sp.Matrix([[sp.Rational(x) for x in y] for y in r["plane"]])
               * c.nb}


def point(c, planes):
    """As e6_model_p_labels.point with a wider search; keeps the first plane whose right-moving
    root system contains A2 + D4."""
    b, g = c.basis, c.par.form
    G, act, one = b * g * b.T, c.action, sp.eye(28)
    p1, N = pf.kernel(act**2 - act + one), pf.kernel(act + one)
    gn, gp = N * G * N.T, p1 * G * p1.T
    S = pf.kernel((act + one) * (act**2 - act + one))
    part = S * G * p1.T * gp.inv()
    i = next(i for i in range(S.rows) if any(t.q == 3 for t in part.row(i)))
    y0 = pf.num(S.row(i) * G * N.T * gn.inv())[0]
    y0, gnf, rng = y0 - np.round(y0), pf.num(gn), np.random.default_rng(0)
    for t in range(4000):
        W = pf.num(planes[t % 2] * g * (N * b).T * gn.inv())
        pl = W + rng.choice([.05, .1, .3, .6]) * np.abs(W).mean() * rng.normal(size=W.shape)
        k = -(pl @ gnf @ pl.T)
        if np.linalg.eigvalsh(k).min() < 1e-9:
            continue
        mj = gnf + 2 * gnf @ pl.T @ np.linalg.inv(k) @ pl @ gnf
        u = pf.num(pf.fa._lll(mj))
        v = vh.short(u @ mj @ u.T, y0 @ np.linalg.inv(u), 6.) @ u
        v = v[np.abs(np.einsum("ni,ij,nj->n", v, gnf, v) + 4 / 3) < 1e-6]
        for i, j in np.argwhere(np.abs(v @ gnf @ v.T - 2 / 3) < 1e-6):
            if i < j:
                pl = sp.Matrix(2, 10, [sp.Rational(int(round(3 * x)), 3) for x in (*v[i], *v[j])]
                               ) * N * b
                c.model(pl)
                s = c.space
                try:
                    ml.toral(s, s.A, sp.Matrix([list(s.h)]))
                    return pl
                except (StopIteration, AssertionError, TypeError) as err:
                    print("rejected", repr(err), flush=True)
    raise ArithmeticError


def main():
    folder, tag, command = sys.argv[1:]
    sub = Path(folder) / TAGS.get(tag, tag)
    mp.get = lambda _: get(folder, tag)
    if command == "check":
        mp.check(sub)
    if command == "exact":
        c, w = get(folder, tag)
        print(tag, "valley: largest number of differences or tachyons", pf.exact(c, w["valley"]))
        c.model(w["valley"])
        split = ns.Split(*pf.engine(c))
        bad = [p for p in itertools.product(range(6), (0, 1), range(6), (0, 1))
               if split.closure([p]) > 1e-9]
        print(tag, "modular pairs not covariant:", bad, "of 144")
    if command == "labels":
        sys.argv = [sys.argv[0], str(sub)]
        planes = list(get(folder, tag)[1].values())
        ml.point = lambda c, _: point(c, planes)
        ml.main()


if __name__ == "__main__":
    main()
