# ruff: noqa: B023, E501, E741
r"""A surviving set of z4r_e16b_all.py with real terms: orders of the F equations, masses and Yukawas, and the strong F rank by degree (task z4r-e16b).

Run: python FILE PHASES.pkl GAMMAS.pkl CLASS INDEX RESULT.pkl KF KM
"""

import pickle
import sys

import a2cubed_lattices as al
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from z4r_e16b_count import Mass, Terms
from z4r_e16b_gamma import load
from z4r_e16b_sets import Orders, strong


def main(phases, gam, cls, index, res, KF, KM):
    d, fl, act = load(phases)
    st = pf.Study(act, pv.Labels(act))
    g = [x for x in pickle.load(open(gam, "rb"))["gammas"] if x["class"] == cls][int(index)]
    T, M = Terms(d, fl), Mass(st, g["y"])
    for r in pickle.load(open(res, "rb"))["good"]:
        S = r["on"]
        n = len(S)
        eq = T.equations(S, g["X"], int(KF))
        print("vevs", n, S, "active", r["active"], "MB", round(al.memory()))
        print("  F equations: number of terms by vevs", {x: {k: len(z) for k, z in v.items()} for x, v in eq.items() if v})
        print("  without a term so far", [x for x in r["active"] if not eq[x]])
        for k in range(4, int(KF) + 1):
            na, rk = strong(eq, range(n), k)
            print("   terms up to", k, "vevs: equations", na, "strong rank", rk, "directions", n - 11)
        q = np.array([d["q"][i] for i in S], float) / 432
        print("  charge rank", np.linalg.matrix_rank(q, 1e-8))
        for k in {8, int(KM)}:
            O = Orders(T, M, S, k)
            print("  masses up to", k, "vevs (rank, wanted, orders)", O.table(range(n)), "MB", round(al.memory()))


if __name__ == "__main__":
    main(*sys.argv[1:])
