# ruff: noqa: E501
r"""The rule at even order, on the Z4^R of M6 (E16B8B00F3E2), the only stored content with W -> -W and hidden simple groups (task hidden-index, question 1).

Classes in quarters: W = 2, theta = 1.  Every hidden root has an odd class rho there, so gamma does not commute with the hidden group; gamma = gamma_0 h with h = exp(2 pi i rho T_3 / 2 / 4) inside the
group and gamma_0 commuting.  gamma_0 has the same anomaly: a doublet has class y(up) - rho / 2, a half-odd number of quarters, a triplet y(top) - rho.
Prediction: A(level 2) = A(colour) and 2 A(level 1) = A(colour) = 3 t mod 1, so A(level 1) = +-1/4 is outside the classes 0, 1/2 that W and the gravitino mass generate: some doublets stay massless
to every order in both, and exp(-2 pi S) cannot be a power of m_3/2.
Run: python FILE E.pkl Eg.pkl [OUT.json]     (z4r_e16b_phases.py wide:41:0:1 E.pkl; z4r_e16b_gamma.py E.pkl Eg.pkl)
"""

import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as F

import numpy as np


def main(phases, gam, out=None):
    d, g = pickle.load(open(phases, "rb")), pickle.load(open(gam, "rb"))
    lab, q, gm = [tuple(int(z) for z in x) for x in d["lab"]], d["q"], np.rint(d["gram"]).astype(int)
    res = Counter()
    for x in g["gammas"]:
        y = [int(v) for v in x["y"]]
        a3 = 6 + sum(F(t[0] ** 2, 2) * (y[i] - 1) for i, t in enumerate(lab))       # every weight of colour and weak is listed
        a2 = 4 + sum(F(t[2] ** 2, 2) * (y[i] - 1) for i, t in enumerate(lab))
        row = {"class": x["class"], "colour": str(a3 % 4), "weak": str(a2 % 4)}
        for f in range(0, len(g["hidden"]), 2):
            r, j = g["hidden"][f], g["joins"][f]
            n2 = int(r @ gm @ r)
            level = round(2 * 432**2 / n2) if n2 else 0
            w = np.rint(2 * (q @ gm @ r) / n2).astype(int)
            ph = Counter((y[b] - y[a]) % 4 for a, b in j)
            rho = max(ph, key=ph.get)
            rho = rho - 4 if rho == 3 else rho
            a = 4 + sum(F(int(w[i]) ** 2, 2) * ((y[i] - F(rho * int(w[i]), 2)) % 4 - 1) for i in range(len(y)))
            row[f"SU(2) level {level}"] = str(a % 4)
            row[f"root class, level {level}"] = rho % 2
            row[f"doublet classes, level {level}"] = json.dumps(sorted(Counter(str((y[i] - F(rho, 2)) % 4) for i in range(len(y)) if w[i] == 1).items()))
        res[json.dumps({k: v for k, v in row.items() if not k.startswith("doublet")})] += 1
        if x["class"] == "clean":
            res["clean: " + json.dumps(row)] += 1
    for k, v in res.items():
        print(v, k)
    if out:
        json.dump([[json.loads(k.removeprefix("clean: ")), k.startswith("clean"), v] for k, v in res.items()], open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
