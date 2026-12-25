# ruff: noqa: B023, E501, E741
r"""Does the hidden SU(2) x SU(2) tie the F equations or the coefficients of W kept by gamma? (task z4r-e16b)

For every gamma of a class: phase of each hidden root; the multiplets of the hidden group (fields joined by its roots) with more than one component
among the vevs S and the equations X.
  A root generator E of phase c gives the identity sum_i (E S)_i F_i = 0, where i runs over fields of phase c. It ties the equations of phase 2 only if c = 2, and
  it removes a direction only if c = 0. With c = +-1 it involves only fields of odd phase, whose F vanish identically: nothing is lost.
  Coefficients: two monomials share a coefficient only if they are built from the same multiplets with other weights, so at least one multiplet must have two
  components among S and X.
Run: python FILE PHASES.pkl GAMMAS.pkl CLASS
"""

import pickle
import sys
from collections import Counter

import numpy as np


def main(phases, gam, cls):
    d, g = pickle.load(open(phases, "rb")), pickle.load(open(gam, "rb"))
    n = len(d["q"])
    root = list(range(n))

    def find(i):
        while root[i] != i:
            i = root[i]
        return i

    swapped = {i for i, j in enumerate(d["img"]) if i != j}
    for j in g["joins"]:
        for a, b in j:
            root[find(a)] = find(b)
    wt = np.array([[round(2 * float(d["q"][i] @ d["gram"] @ r) / float(r @ d["gram"] @ r)) for r in g["hidden"]] for i in range(n)]).reshape(n, -1)
    neutral = set(g["one"])
    mult = {}
    for i in neutral:
        mult.setdefault(find(i), []).append(i)
    print("neutral multiplets by size", dict(Counter(len(v) for v in mult.values())), "hidden roots", len(g["hidden"]))
    print("fields charged under both SU(2)", [i for i in range(n) if len(wt[i]) and (wt[i][0] or wt[i][1]) and (wt[i][2] or wt[i][3])])
    for k, x in enumerate(z for z in g["gammas"] if z["class"] == cls):
        y, S, X = x["y"], set(x["S"]), set(x["X"])
        ph = [sorted({int(y[b] - y[a]) % 4 for a, b in j if a not in swapped and b not in swapped}) for j in g["joins"]]
        many = [([(i, "S" if i in S else "X" if i in X else "-", wt[i].tolist()) for i in v]) for v in mult.values() if len(set(v) & (S | X)) > 1]
        print("gamma", k, "phases of the hidden roots", ph, "| multiplets with two components in S or X:", many)


if __name__ == "__main__":
    main(*sys.argv[1:])
