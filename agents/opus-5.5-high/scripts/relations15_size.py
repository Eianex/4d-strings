# ruff: noqa: E501, E741
r"""What the anomalous U(1) bounds: linear programmes on D = 0 (Cartan part), valid for every vacuum of the string whatever W is  (task relations-15, part 3)

sum_i |v_i|^2 p_i = - A / (48 pi^2 alpha'), A = sum of all charges (xi = g^2 Tr Q M_P^2 / 192 pi^2 with M_P^2 = 4 / g^2 alpha').  x_i = |v_i|^2 summed over the three copies.
  least and largest sum x_i;  largest x_i of every field (infinite when the field enters a product of neutral charge zero);  least value of the largest vev.
  For the triplet pairs: the vevs that give mass to d ~d with three fields, and the largest possible sum of their squares.
M_T <= g (sum over those fields |v|^2)^(1/2) (norm of a sum of eps blocks) with 1/sqrt(alpha') = g M_P / 2.
Run: python relations15_size.py SCAN2.json FORCES.json OUT.json
"""
import json
import sys

import numpy as np
from relations15_flat import Gauge, unique
from relations15_masses import Couplings, Fields
from relations15_strings import Neutral, chosen
from scipy.optimize import linprog

UNIT2 = 1 / (48 * np.pi**2)
MP = 2.435e18


def programme(p, A, c, upper=False):
    """min (max) c.x with x >= 0, p^T x = -A; None if unbounded."""
    _, sv, vt = np.linalg.svd(np.vstack([p, A]), full_matrices=False)
    B = vt[sv > 1e-6].T
    s = np.linalg.norm(A)
    r = linprog(-c if upper else c, A_eq=(p @ B).T, b_eq=-(A @ B) / s, bounds=(0, None))
    if r.status == 3:
        return None
    assert r.status == 0, r.message
    return float(c @ r.x) * s * UNIT2


if __name__ == "__main__":
    scan, out = json.loads(open(sys.argv[1]).read()), []
    for r in unique(chosen(sys.argv[2]), scan):
        for all_on in (False, True):
            N = Neutral(r["case"], scan[r["case"]][r["kind"]]["x"], r["w"], all_on)
            if all_on and len(N.p) == len(N.s.N):
                continue
            ok, _ = N.dflat()
            line = {"case": r["case"], "kind": r["kind"], "kY": r["kY"], "confining": r["confining"], "hidden factor may break": all_on, "D = 0": ok, "|A|": float(np.linalg.norm(N.A))}
            out.append(line)
            if not ok:
                if all_on or len(N.s.st["N"]) == len(N.p):
                    # how far: is there a charge y with p.y >= 0 for all neutral fields and A.y > 0?
                    m = linprog(-N.A, A_ub=-N.p, b_ub=np.zeros(len(N.p)), bounds=(-1, 1))
                    line["obstruction"] = float(-m.fun)
                print(line["case"], line["kind"], line["kY"], r["confining"], "all" if all_on else "", "no D = 0", line.get("obstruction"), flush=True)
                continue
            n = len(N.p)
            one = np.ones(n)
            top = [programme(N.p, N.A, e, True) for e in np.eye(n)]
            line["least sum"], line["largest sum"] = programme(N.p, N.A, one), programme(N.p, N.A, one, True)
            line["bounded fields"], line["fields"] = sum(t is not None for t in top), n
            line["largest bounded"] = max((t for t in top if t is not None), default=None)
            F = Fields(N, Gauge(N))
            for a in ("d", "u", "L or H_d"):
                b = {"L or H_d": "H_u"}.get(a, "~" + a)
                if a not in N.s.st or b not in N.s.st:
                    continue
                K = Couplings(F, a, b, top=1)
                use = sorted({t[0] for _, _, t in K.mon})
                c = np.zeros(n)
                c[use] = 1
                line[a] = {"pairs": 3 * len(K.Y), "fields in three-field masses": len(use), "largest sum": programme(N.p, N.A, c, True) if use else 0., "least sum": programme(N.p, N.A, c) if use else 0., "bounded": sum(top[k] is not None for k in use)}
            print(line["case"], line["kind"], line["kY"], r["confining"], "all" if all_on else "", {k: v for k, v in line.items() if k not in ("case", "kind", "kY", "confining", "hidden factor may break", "D = 0")}, flush=True)
    json.dump(out, open(sys.argv[3], "w"))
