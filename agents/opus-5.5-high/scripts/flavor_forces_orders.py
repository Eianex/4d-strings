# ruff: noqa: E501, E741
r"""c 5: least number of neutral values that each dangerous or missing term needs (all charges and the class rule n0 = n1 = n2 = m mod 3), by integer programme  (task flavor-forces)

"top": the ten kinds of neutral fields that are on in the fitted points.  D = 0 (diagonal generators) with these ten: |N1b|^2 >= |N0c|^2 / 2, |N2e|^2 >= 3/2 |N0c|^2, |NPa|^2, |N1a|^2, |N2c|^2 >= |N0c|^2, |N0a|^2 and |NPb|^2 >= |N0c|^2 / 2: with the top all are on
(only N0d or N2d can be zero, not both: 2 |N2d|^2 = |N0c|^2 - |N0d|^2).  Charges and classes only: a listed term can still vanish by its flavour tensor.
Run: python flavor_forces_orders.py OUT.json
"""
import itertools
import json
import sys

import numpy as np
from asym_planes_scan import basis
from flavor_forces_fit import string
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

TEN = "NPa NPb N0a N1a N0c N2c N0d N2d N1b N2e".split()
OPS = ["QPa QPa dt0a", "QPa QPa dt1a", "QPa dPa L1a", "QPa dPa L0a", "u1a dPa dPa", "u2a dPa dPa", "u1a e1b dt0a", "u1a e1b dt1a", "u1a e0a dt1a", "L1a LPa e0a", "L1a LPa e1b", "L1a LPa e1a", "dPa dt0a", "dPa dt1a", "u1a ut2a", "e1b et2a",
       "LPa H2a", "L0a H2a", "L0a H2b", "L1a H2a", "S+0a S-Pb", "S+0b S-Pa", "S+0a S-Pa", "S+0b S-Pb", "QPa QPa QPa L1a", "u1a u1a dPa e1b"]


def charges(m):
    B = basis(np.vstack([np.array([z[1] for z in m.state[a]]) for a in m.state]))
    return np.linalg.pinv(B)


def table(m, on, ops, nmax=9):
    S = [(i, s, q) for i, (s, q, _) in enumerate(m.state["N"]) if m.of["N", i] in on]
    B = charges(m)
    q, sec, n = np.round(np.array([x[2] for x in S]) @ B).astype(int), np.array([x[1] for x in S]), len(S)
    out = {}
    for name in ops:
        f, best = name.split(), None
        for ch in itertools.product(*[m.mult[k][1][:1] if j == 0 else m.mult[k][1] for j, k in enumerate(f)]):
            st = [m.state[m.mult[k][0]][i] for k, i in zip(f, ch, strict=True)]
            r = np.round(sum(s[1] for s in st) @ B).astype(int)
            A, b = [np.r_[c, 0, 0, 0] for c in q.T], [-z for z in r]
            c0 = [sum(s[0] == g for s in st) for g in (-1, 0, 1, 2)]
            for g in range(3):
                row = np.zeros(n + 3)
                row[:n], row[n + g] = (sec == g) * 1. - (sec == -1) * 1., -3
                A.append(row)
                b.append(-(c0[g + 1] - c0[0]))
            z = milp(np.r_[np.ones(n), 0, 0, 0], constraints=LinearConstraint(np.array(A, float), b, b), integrality=np.ones(n + 3), bounds=Bounds(np.r_[np.zeros(n), -9 * np.ones(3)], np.r_[nmax * np.ones(n), 9 * np.ones(3)]), options={"time_limit": 20})
            if z.status == 0 and (best is None or z.fun < best[0] - .5):
                x = np.round(z.x[:n]).astype(int)
                best = (int(round(z.fun)), " ".join(m.of["N", S[i][0]] for i in range(n) for _ in range(x[i])))
        out[name] = best
    return out


def sizes(m, on=TEN):
    """[least, largest] sum |v|^2 of every multiplet when |N0c|^2 = 1, from the diagonal D conditions with the anomalous one."""
    B = charges(m)
    q = [(k, m.state["N"][i][1] @ B) for k in on for i in m.mult[k][1]]
    Q, A = np.array([x[1] for x in q]), m.N.A @ B / 12
    c = {k: np.array([x[0] == k for x in q], float) for k in on}
    out = {}
    for k in on:
        r = [linprog(s * c[k], A_eq=np.vstack([Q.T, c["N0c"]]), b_eq=np.r_[-A, 1.], bounds=(0, None)) for s in (1, -1)]
        out[k] = [round(abs(z.fun), 4) if z.status == 0 else None for z in r]
    return out


if __name__ == "__main__":
    m, _ = string()
    out = {"sizes with |N0c|^2 = 1": sizes(m), "ten kinds on": table(m, TEN, OPS), "ten without N2d": table(m, [k for k in TEN if k != "N2d"], OPS)}
    for k, v in out.items():
        print(k)
        for a, b in v.items():
            print("   ", a, b)
    json.dump(out, open(sys.argv[1], "w"))
