# ruff: noqa: E501, E731, E741
r"""Control of the classes of the half turn: its mixed anomalies with every non-abelian factor must agree (one axion, all levels 1)  (task asym-planes, part 4)

Half turn with delta = 0, classes modulo 2, W class 1.  A_G = sum over the states 2 T (c - 1/2) + 2 h(G) / 2, counted with weights: 2 T = sum over the weights of (w.a)^2 / 2 for one root a.
A pair of equal anomalies modulo 2 is what a common shift of the axion can cancel.  States: planes class 1 (three copies), points fixed by s (0, 0, 1) or, the other possible sign, (1, 1, 0), points exchanged (1, 1, 1, 0, 0, 0).
The hidden factors that s turns or exchanges are skipped.
Run: python FILE SCAN.json
"""
import json
import sys

import numpy as np
from asym_planes_all import second
from asym_planes_lattice import algebra, states
from asym_planes_turn import half_turn

COXETER = {"A": lambda n: n + 1, "D": lambda n: 2 * n - 2, "E": lambda n: {6: 12, 7: 18, 8: 30}[n]}


def anomalies(case, x, w, signs=(0, 0, 1), order4=True):
    M = half_turn(case, x, w)
    r, k, T = states(case.split()[0], second(case), x)
    out = {}
    for nm, S in algebra(r[k == 0]):
        a = S[0]
        if np.abs(S @ M.T - S).max() > 1e-6:
            continue
        t = COXETER[nm[0]](int(nm[1:])) * 1.
        for P, cl in ((r[k == 1], (1, 1, 1)), (T, signs)):
            fx = np.abs(P @ M.T - P).max(1) < 1e-6
            n = (P @ a)**2 / 2
            t += sum(n[fx].sum() * (c - .5) for c in cl)               # the exchanged ones: half of class 0, half of class 1, sum zero ...
            e = 9 * (P * (P @ M.T)).sum(1)                             # ... but the lift has square (-1)^(p.sp): classes 1/2 and 3/2 when p.sp is odd
            assert np.abs(e - np.round(e)).max() < 1e-3
            if order4:
                t += 1.5 * (n * (np.round(e) % 2))[~fx].sum()
        out.setdefault(nm, []).append(round(float(t), 4))
    return out


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    good = tot = other = naive = 0
    for case, kinds in d.items():
        for j, s in enumerate(kinds):
            x = [np.array(v) for v in s["x"]]
            w = next((np.array(z["w"]) for z in s["sol"] if half_turn(case, x, np.array(z["w"])) is not None), None)
            if w is None:
                w = np.zeros(sum(len(v) for v in x))
                if half_turn(case, x, w) is None:
                    continue
            a = anomalies(case, x, w)
            b = anomalies(case, x, w, (1, 1, 0))
            u, v = ({round(y % 2, 3) % 2 for q in o.values() for y in q} for o in (a, b))
            n = {round(y % 2, 3) % 2 for q in anomalies(case, x, w, (1, 1, 0), False).values() for y in q}
            naive += len(n) == 1
            tot += 1
            good += len(u) == 1
            other += len(v) == 1
            if len(v) > 1:
                print(case, j, b, "not equal modulo 2")
    print("strings", tot, "all anomalies equal", good, "; with the opposite sign on the points", other, "; opposite sign without the order 4 of the lift", naive)
