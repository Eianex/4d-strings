# ruff: noqa: E501, E741
r"""Checks of the candidate: modular invariance, vacuum energy, finer grid, fractional charges and hidden confinement  (task nosusy-sixth, step 4).
Run: python FILE LIST.json CENSUS.json MASSES.json I J M TORSION
"""
import sys

import numpy as np
from nosusy_sixth_content import candidate, fields
from nosusy_sixth_masses import multiplets
from nosusy_sixth_torus import TOPY, Current, Torus, eta, scalars

if __name__ == "__main__":
    r, M, fer, R, sca, fac, c, wk, Y = candidate(sys.argv)
    q = Y + wk / 2
    T = Torus(M)

    def Z(t):
        return T.zero(t) / (eta(t)**24 * np.conj(eta(t))**12)
    for t in (.13 + 1.07j, -.31 + 1.2j):
        a, b, d = Z(t) / t.imag, Z(t + 1) / t.imag, Z(-1 / t) / (-1 / t).imag                                     # Z / y is the invariant in D = 4
        print("Z / y at", t, "|", np.round(a, 6), "| change under T", f"{abs(b - a) / abs(a):.1e}", "under S", f"{abs(d - a) / abs(a):.1e}")
    z = np.array([Z(t) for t in T.t]).real
    top = np.mean([x for x, i in zip(z, T.i, strict=True) if i == T.i.max()])
    print("massless bosons - fermions (value of Z at large y)", round(float(top), 2), "| V = -(1/2) M_s^4 / (2 pi)^4 x", round(float((z * T.w).sum() + top / (2 * TOPY**2)), 3), "(alpha' = 1/M_s^2)")
    P = np.array([p for *_, p in fer] + [p for _, _, p, _ in sca])
    par = np.zeros(len(P))
    for (_, t), use in zip(fac, (1, 1, 1, 0, 0, 0), strict=True):
        if use:
            par += np.round(t @ P.T).T @ np.arange(1, len(t) + 1)
    x = P @ q - 2 * (P @ (c[0] + 2 * c[1])) / 3
    d = x - par / 2
    print("charge = colour rule + (n8 + n4 + n4') / 2 mod 1 for all massless states: worst", f"{np.abs(d - np.round(d)).max():.1e}", "states", len(P))
    for name, t in fac:
        rk = len(t)
        roots = [y for y in R if np.linalg.matrix_rank(np.vstack([t, y]), tol=1e-6) == rk]
        k = lambda S: sum(float((t[0] @ p)**2) for p in S) / 4                                                    # noqa: B023, E731   Dynkin index: sum of (coroot weight)^2 is 4 T for T(fundamental) = 1/2
        g, f, s = k(roots), k([p for *_, p in fer]), k([p for _, _, p, _ in sca]) / 2
        print("  b0 of", name, "| adjoint", round(g, 2), "Weyl fermions", round(f, 2), "complex scalars", round(s, 2), "| 11/3 A - 2/3 F - 1/3 S =", round(11 * g / 3 - 2 * f / 3 - s / 3, 2), "| fermions only", round(11 * g / 3 - 2 * f / 3, 2))
    w, K, a, m2, F = fields(sys.argv, r, M, R)
    s = scalars(M)
    S = [((x, y), v) for (x, y, *_), (v, _) in s.items()]
    Ks = [k for _, k in s.values()]
    mu = [m for (x, _), m in multiplets(S, np.unique(np.round(R, 6), axis=0)) if x == 3 and abs(S[m[0]][1] @ wk) > .5 and not np.abs(c @ S[m[0]][1]).max() > 1e-6]
    fine = Torus(M, (12, 12, 10))
    for m in mu:
        i = m[0]
        for lab, tor in (("grid", T), ("finer grid", fine)):
            for seed in (0, 1):
                try:
                    cur = Current(M.x, M.S0[1:], M.order, seed=seed)
                except TypeError:
                    cur = Current(M.x, M.S0[1:], M.order)
                X, mis, lg, _ = tor.mass(S[i][1], 3, Ks[i], cur)
                print("Higgs multiplet", len(m), lab, len(tor.t), "seed", seed, np.round(np.linalg.eigvalsh(X), 5), flush=True)
