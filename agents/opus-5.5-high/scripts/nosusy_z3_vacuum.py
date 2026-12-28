# ruff: noqa: E501, E741
r"""Lowest point near the origin of a string of data/nosusy_z3_models.json, with the calculated one-loop masses  (task nosusy-z3).

V = sum m_k^2 |phi_k|^2 + (g_a^2 / 2) |sum q |phi|^2|^2 + |dW|^2 (no cubic; |dW|^2 >= 0 is left out, so V is a lower bound), g_a^2 = g^2/2 normalised to charges with q^2 = 2.
slope: smallest mean of m^2 over charges that can cancel, with every weight of every multiplet; > 0: V grows in all directions far from the origin.
minimum: convex quadratic program in t = |phi|^2 over the weights, at most one per copy; then the masses of all fields around it, m_k^2 + q_k.D.
Units: m^2 in g_a^2 M_s^2/(48 pi^2); t in M_s^2/(48 pi^2).   Run: python FILE INDEX [SHIFT]    SHIFT is added to every mass (error test)
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
from nosusy_z3_class import algebra
from nosusy_z3_content import table
from nosusy_z3_model import Model
from nosusy_z3_su5 import abelian
from scipy.optimize import linprog, minimize


def orbit(q, roots):
    out, new = {tuple(np.round(roots @ q).astype(int)): q}, [q]
    while new:
        x = new.pop()
        p = roots @ x
        for j in np.flatnonzero(p > .5):
            z = x - np.round(p[j]) * roots[j]
            k = tuple(np.round(roots @ z).astype(int))
            if k not in out:
                out[k] = z
                new.append(z)
    return list(out.values())


if __name__ == "__main__":
    i = int(sys.argv[1])
    m = next(x for x in json.loads((Path(__file__).parents[1] / "data/nosusy_z3_models.json").read_text()) if x["i"] == i)
    rows = json.loads((Path(__file__).parents[1] / "data/nosusy_z3_masses.json").read_text())[f"E{i}"]
    st = Model("E", m["v"], m["delta"]).massless()
    al = algebra(st["roots"])
    B = abelian(al)
    q = np.array([r["q"] for r in rows])
    mass = np.array([r["smooth"] + r["pole"] for r in rows]) + (float(sys.argv[2]) if len(sys.argv) > 2 else 0)
    print([n for n, _ in al], "N_b - N_f", st["n"])
    W, M, F = [], [], []
    for k, x in enumerate(q):
        for w in orbit(x, st["roots"]):
            W.append(w)
            M.append(mass[k])
            F.append(k)
    W, M, F = np.array(W), np.array(M), np.array(F)
    r = linprog(M, A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(25), 1.], method="highs")
    print("scalar weights", len(W), "of", len(st["sc"][0]) // 2 // 3, "| slope along flat directions:", "no flat direction" if r.status else round(r.fun, 2), "fields", sorted({int(F[j]) for j in np.flatnonzero(r.x > 1e-8)}) if not r.status else "")
    if not r.status and r.fun < 0:
        print("V falls without limit at this order")
    # a multiplet with c copies fills at most c weights, one component each (then all off-diagonal D-terms vanish); the best set of weights is searched completely, first weight fixed by symmetry
    def lowest(k):
        G = W[k] @ W[k].T
        f = minimize(lambda t: (M[k] @ t + t @ G @ t / 2, M[k] + G @ t), np.ones(len(k)), jac=True, bounds=[(0, 1e4)] * len(k), method="L-BFGS-B", options={"maxiter": 20000, "ftol": 1e-15, "gtol": 1e-9})
        return f.fun, f.x
    allowed = np.arange(len(W))
    for j in range(len(q)):
        t = lowest(allowed)[1]
        c, mine, other = rows[j]["copies"], allowed[F[allowed] == j], allowed[F[allowed] != j]
        if (t[F[allowed] == j] > 1e-3).sum() > c:
            base = other[t[F[allowed] != j] > 1e-3]                    # fields already on
            best = min(itertools.combinations(mine[1:], c - 1), key=lambda x: lowest(np.r_[base, mine[0], np.array(x, int)])[0])
            allowed = np.sort(np.r_[other, mine[0], np.array(best, int)])
    v, x = lowest(allowed)
    t = np.zeros(len(W))
    t[allowed] = x
    D = W.T @ t
    on = t > 1e-3
    left = M + W @ D
    roots = st["roots"]
    # a component of a condensed multiplet reached from an occupied weight by a broken root is eaten or gets the mass of that vector: not listed
    eaten = np.array([not on[j] and any(on[l] and F[l] == F[j] for l in range(len(W))) for j in range(len(W))])
    unbroken = roots[np.abs(roots @ W[on].T).max(1) < 1e-6] if on.any() else roots
    print("V at the minimum", round(float(v), 1), "| fields on", {int(j): int((F[on] == j).sum()) for j in sorted(set(F[on]))}, "(weights filled) | sum t", round(float(t.sum()), 1), "| unbroken", [n for n, _ in algebra(unbroken)],
          "x U(1)^", 22 - np.linalg.matrix_rank(np.vstack([W[on], unbroken]), tol=1e-4))
    print("smallest mass^2 of the fields that are not condensed:", round(float(left[~on & ~eaten].min()), 2))
    o = W[on]
    print("couplings W of two condensed fields with a third one (dW = 0 there if none):", sum(int((np.abs(W + a + b).max(1) < 1e-4).sum()) for a, b in itertools.combinations(o, 2)))
    left = np.where(eaten, np.nan, left)
    for k, t in enumerate(table(q, al, B)):
        print("  ", *t[:len(al)], "x", rows[k]["copies"], "| smooth", round(rows[k]["smooth"], 1), "+-", round(rows[k]["error"], 1), "D", round(rows[k]["pole"], 1), "total", round(float(mass[k]), 1), "| at the minimum", round(float(np.nanmin(left[F == k])), 1), "to", round(float(np.nanmax(left[F == k])), 1))
