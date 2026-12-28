# ruff: noqa: E501, E741
r"""Abelian forces left in the nine vacua: anomalous one, charges of the ordinary quark doublets under the others, and the energy of the vacuum  (task nosusy-nine).

A: sum of the weights of the left-handed fermions, the vector of the anomalous U(1); its boson is massive at one loop, and Y must be orthogonal to it.  T: vector of the linear part of the scalar masses (R9081).  With supersymmetry
T and A are parallel; here they need not be, because T weighs each fermion with its right-moving charge.  `felt by Q`: norm^2 of the part of the charge of the quark doublets along the extra U(1)s that stay massless.
Run: python FILE SCAN9.json POINTS.npz OUT.json
"""
import json
import sys

import numpy as np
from higgs_zero_list import COEF
from nosusy_e6_engine import Left
from nosusy_e6_masses import fi
from nosusy_half_order3 import gens, rank, solutions
from nosusy_htypes_flat import Mass
from nosusy_htypes_vacuum import null
from nosusy_nine_model import String
from nosusy_nine_vacuum import NINE
from nosusy_z3_class import algebra


def J_(n):
    return np.kron(np.eye(n // 3), np.ones(3))


if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(COEF)
    scan = {tuple(o["V"]): o for o in json.loads(open(sys.argv[1]).read())}
    pts, out = np.load(sys.argv[2]), []
    for V in NINE:
        s = String(L, V, mass)
        f = pts["_".join(map(str, V))]
        on = s.W[(np.abs(f)**2).sum(1) > 1e-6]
        n = s.W.shape[1]
        T = fi(s.st)
        k = s.st["fe"][2][:, 0] > 0
        p = s.st["fe"][1][k]
        A = p.sum(0)
        an = np.abs(A).max() > 1e-6
        x = np.linalg.svd(J_(n))[2][n // 3:]
        z = np.random.default_rng(0).normal(size=(60, len(x))) @ x       # Green-Schwarz: sum q^3 = c (A.z) z^2 for every direction
        c3, a1 = ((p @ z.T)**3).sum(0), (z @ A) * (z * z).sum(1)
        gs = float(np.abs(c3 - a1 * (c3 @ a1) / max(a1 @ a1, 1e-9)).max()), float(c3 @ a1 / max(a1 @ a1, 1e-9))
        J = np.kron(np.eye(n // 3), np.ones(3))
        root = np.array([r for r in s.roots if not len(on) or np.abs(on @ r).max() < 1e-6])
        simple = np.vstack([x for _, x in algebra(root)])
        rows = [J, simple, on] + ([A[None]] if an else [])
        r = {"V": list(V), "anomalous U(1)": bool(an), "rest of the cubic anomaly, ratio": [round(z, 6) for z in gs], "|A|^2, |T|^2, A.T": [round(float(z), 3) for z in (A @ A, T @ T, A @ T)], "N_b - N_f": s.st["n"], "one-loop drop of the energy in g^2 M_s^4 (2 V / (96 pi^2)^2)": float(f"{2 * s.potential(f)[0] / (96 * np.pi**2)**2:.3g}"), "sols": []}
        r["in span of the vevs"] = bool(an and rank(np.vstack([on, A])) == rank(on)) if len(on) else False
        seen = set()
        for c, w, e in solutions(scan[V]):
            cc, a, Y = gens(s.st, c, w, e)
            if len(on) and np.abs(on @ np.vstack([cc, a, Y]).T).max() > 1e-3:
                continue
            X = null(np.vstack([*rows, Y[None]]), n)
            q = p[(np.abs(p @ cc.T - np.array([1, 0])).max(1) < 1e-3) & (np.abs(p @ a - 1) < 1e-3)]
            z = {"kY": e["kY"], "Y.A": round(float(Y @ A), 3), "Y.T": round(float(Y @ T), 3), "extra massless U(1)": len(X), "charge^2 of each Q along them": np.round((q @ X.T)**2 @ np.ones(len(X)), 3).tolist()}
            t = json.dumps(z)
            if t not in seen:
                seen.add(t)
                r["sols"].append(z)
        print(json.dumps(r), flush=True)
        out.append(r)
    with open(sys.argv[3], "w") as h:
        json.dump(out, h)
