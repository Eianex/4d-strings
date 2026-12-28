# ruff: noqa: E501, E731, E741
r"""Every string with exact families, WITHOUT asking for a protected Higgs: do the charges allow D = 0, masses for the extra pairs and the quark masses when any neutral state may be on?  (task asym-planes, part 3b)

Upper bound: all neutral states on, no class rule, so a zero here is a gauge charge that no neutral state can cancel.
Cone test: a term is possible when minus its charge is a non-negative combination (rational) of the neutral charges.
Run: python FILE SCAN.json OUT.json
"""
import json
import sys

import numpy as np
from asym_planes_flat import flat
from asym_planes_lattice import states
from asym_planes_scan import colour
from asym_planes_turn import half_turn, species
from scipy.optimize import linprog


class Cone:
    def __init__(self, q):
        _, sv, vt = np.linalg.svd(q, full_matrices=False)
        self.B = vt[sv > 1e-6]
        self.q, self.memo = q @ self.B.T, {}

    def __call__(self, p):
        k = tuple(np.round(p, 5) + 0.)
        if k not in self.memo:
            c = self.B @ p
            self.memo[k] = bool(np.abs(p - c @ self.B).max() < 1e-6 and linprog(np.zeros(len(self.q)), A_eq=self.q.T, b_eq=-c, bounds=(0, None)).status == 0)
        return self.memo[k]


def second(case):
    return {"a": 1, "b": 4, "c": 4}[case[-1]] if case.startswith("A5") else {"A7^2D5^2 a": 2, "A7^2D5^2 b": 3, "A7^2D5^2 c": 1, "A9^2D6": 2, "A11D7E6": 1, "A15D9": 1}[case]


def study(case, s, z, seed=0):
    name = case.split()[0]
    x, w = [np.array(v) for v in s["x"]], np.array(z["w"])
    r, k, T = states(name, second(case), x)
    c, w2 = colour(name)
    S = np.vstack([c, w2])
    off = np.eye(S.shape[1]) - np.linalg.pinv(S) @ S                   # colour and weak directions are dropped: only highest weights are listed
    U = r[k == 1]
    A = -3 * (U.sum(0) + T.sum(0))
    st = {}
    for P in (U, T):
        for a, p in zip(species(P, c, w2, w), P, strict=True):
            if a:
                st.setdefault(a, []).append(-p @ off)
    st = {a: np.array(v) for a, v in st.items()}
    q = st["N"]
    yes, sup = flat(q, A) if np.abs(A).max() > 1e-6 else (True, range(len(q)))
    out = {"half turn": half_turn(case, x, w) is not None, "D = 0": bool(yes)}
    q = q[sup] if yes else q
    out["rank of neutral charges"] = int(np.linalg.matrix_rank(q, tol=1e-6))
    cone = Cone(q)
    rng = np.random.default_rng(seed)
    for a, b in (("Q", "~Q"), ("u", "~u"), ("d", "~d"), ("e", "~e"), ("L or H_d", "H_u")):
        if a in st and b in st:
            M = np.array([[cone(p + t) for t in st[b]] for p in st[a]]) * rng.normal(size=(len(st[a]), len(st[b])))
            out[a] = [len(st[a]), len(st[b]), int(np.linalg.matrix_rank(M, tol=1e-9))]
    for nm, a, h in (("up", "u", "H_u"), ("down", "d", "L or H_d")):
        out[nm] = max((sum(cone(st["Q"][0] + t + v) for t in st.get(a, ())) for v in st.get(h, ())), default=0)
    return out


if __name__ == "__main__":
    d = json.loads(open(sys.argv[1]).read())
    res = []
    for case, kinds in d.items():
        for j, s in enumerate(kinds):
            for z in s["sol"]:
                if z["miss"]:
                    continue
                o = study(case, s, z)
                res.append({"case": case, "kind": j, "kY": z["kY"], "algebra": s["algebra"], **o})
                print(case, j, z["kY"], "".join(s["algebra"]), o, flush=True)
    with open(sys.argv[2], "w") as fh:
        json.dump(res, fh)
