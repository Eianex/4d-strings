# ruff: noqa: E501
"""Zero modes at the one-loop minimum of string 1159, copies included  (found while integrating nosusy-z3, integration 38).

nosusy_z3_vacuum.py works with weights.  Here the condensed fields are written in full: three copies of the (7) of SU(7) and three copies of the field neutral under the non-abelian
groups, 24 complex numbers, with V = sum m^2 |phi|^2 + (sum over generators D^2) / 2 (same units).  Zero modes beyond the eaten ones are directions that this order does not fix.
Run: python FILE    (seconds)
"""
import json
from pathlib import Path

import numpy as np
from nosusy_z3_model import Model
from nosusy_z3_vacuum import orbit
from scipy.optimize import minimize

DATA = Path(__file__).parents[1] / "data"


def zero_modes(i=1159, on=(0, 2)):
    m = next(x for x in json.loads((DATA / "nosusy_z3_models.json").read_text()) if x["i"] == i)
    rows = json.loads((DATA / "nosusy_z3_masses.json").read_text())[f"E{i}"]
    roots = Model("E", m["v"], m["delta"]).massless()["roots"]
    W, mass, field = [], [], []
    for k in on:
        for w in orbit(np.array(rows[k]["q"]), roots):
            W.append(w)
            mass.append(rows[k]["smooth"] + rows[k]["pole"])
            field.append(k)
    W, mass, n, c = np.array(W), np.array(mass), len(W), rows[on[0]]["copies"]
    G = W @ W.T
    ladder = (np.abs(((W[:, None] - W[None]) ** 2).sum(2) - 2) < 1e-6) & (np.array(field)[:, None] == np.array(field)[None])

    def V(x):
        f = (x[: c * n] + 1j * x[c * n :]).reshape(c, n)
        M = f.conj().T @ f
        t = M.diagonal().real
        off = np.where(ladder, M, 0)
        grad = 2 * (f * (mass + G @ t) + f @ off)
        return mass @ t + t @ G @ t / 2 + (np.abs(off) ** 2).sum() / 2, np.r_[grad.real.ravel(), grad.imag.ravel()]

    x0 = np.random.default_rng(1).normal(size=2 * c * n)
    d = np.random.default_rng(2).normal(size=2 * c * n) * 1e-5
    assert abs((V(x0 + d)[0] - V(x0 - d)[0]) / 2 - V(x0)[1] @ d) < 1e-6          # gradient
    s = minimize(V, x0, jac=True, method="BFGS", options={"gtol": 1e-7, "maxiter": 5000})
    H = np.array([(V(s.x + 1e-4 * e)[1] - V(s.x - 1e-4 * e)[1]) / 2e-4 for e in np.eye(2 * c * n)])
    ev = np.linalg.eigvalsh((H + H.T) / 2)
    # gauge directions T phi: Cartan phases and root rotations
    f = (s.x[: c * n] + 1j * s.x[c * n :]).reshape(c, n)
    gen = [1j * f * w for w in W.T]
    for a in range(n):
        for b in range(a):
            if ladder[a, b]:
                g = np.zeros((n, n), complex)
                g[a, b] = g[b, a] = 1
                gen.append(1j * f @ g)
                g[a, b], g[b, a] = 1j, -1j
                gen.append(1j * f @ g)
    eaten = np.linalg.matrix_rank(np.array([np.r_[g.real.ravel(), g.imag.ravel()] for g in gen]), tol=1e-3)
    return {"V": round(float(s.fun), 1), "real fields": 2 * c * n, "zero modes": int((np.abs(ev) < 1e-2).sum()), "eaten": int(eaten), "smallest": round(float(ev[0]), 4), "massive": np.round(ev[np.abs(ev) >= 1e-2] / 2, 1).tolist(),
            "sectors": [rows[k].get("sector") for k in on]}


if __name__ == "__main__":
    print(zero_modes())
