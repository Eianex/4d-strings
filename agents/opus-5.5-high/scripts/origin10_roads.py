# ruff: noqa: E501, E731, E741
r"""Mixed rays of the strings "closed by class" of origin-9 that can be followed to the end (task origin-10).

FOUR-CYCLE: four scalars with sum p_i = 0, right triples = the four triples of four letters, p_i.p_j = -1/3 (four pairs) and -4/3 (two pairs).  With unit vectors t_i these are
  p = (-2 t_i + t_j + t_k)/sqrt3,  R = (e_i + e_j + e_k)/sqrt3,
the operator Lambda_i x_j x_k of the (0,2) Landau-Ginzburg model with Fermat part J_i = x_i^2 (four minimal models k = 1).  So the ray is the exact family
  J = (x1^2 + l x2 x3, x2^2 + l x3 x4, x3^2 + l x4 x1, x4^2 + l x1 x2),   invariant modulus z = l^4.
Two cycles with disjoint letters and orthogonal p are two independent factors of the world-sheet theory.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools

import numpy as np
import sympy as sp
from origin9_gamma import spectrum
from origin9_mixed import load, words
from scipy.optimize import linprog


def four_cycles(name):
    """(P, R, cycles): conjugates included, so every cycle appears twice."""
    b, sig, nl = load(name)
    x = spectrum(b, sig, nl)["sc"]
    P, R = x[:, :nl], x[:, nl:]
    gp, gr = np.round(3 * P @ P.T).astype(int), np.round(3 * R @ R.T).astype(int)
    adj, out = (gp == -1) & (gr == 2), set()
    for i, j in np.argwhere(np.triu((gp == -4) & (gr == 2))):
        for k, l in itertools.combinations(np.nonzero(adj[i] & adj[j])[0], 2):
            if gp[k, l] == -4 and gr[k, l] == 2:
                out.add(tuple(sorted(map(int, (i, j, k, l)))))
    assert all(np.abs(P[list(c)].sum(0)).max() < 1e-6 for c in out)
    return P, R, sorted(out)


def commuting(P, R, cs):
    zero = lambda m, a, c: np.abs(m[list(a)] @ m[list(c)].T).max() < 1e-5
    return [(a, c) for a, c in itertools.combinations(cs, 2) if zero(P, a, c) and zero(R, a, c)]


def frame(p):
    """Is there an orthonormal frame with p_i = (-2 t_i + t_j + t_k)/sqrt3 ?  Compares Gram matrices."""
    t = [(0, 1, 2), (1, 2, 3), (2, 3, 0), (3, 0, 1)]
    A = np.zeros((4, 4))
    for r, (i, j, k) in enumerate(t):
        A[r, i], A[r, j], A[r, k] = -2, 1, 1
    A /= np.sqrt(3)
    return any(np.abs(A[list(s)] @ A[list(s)].T - p @ p.T).max() < 1e-5 for s in itertools.permutations(range(4)))


def flavour_form(monomials):
    """Anomaly k(Q) = left - right of the U(1)^n symmetries of J_i = monomial_i (x_i charge Q_i)."""
    n = len(monomials)
    M = np.array(monomials)
    return M.T @ M - np.eye(n, dtype=int)


def singular_points(row):
    """J_i = x_i^2 - (monomial): number of common zeros in the torus of P^(n-1) at the singular value z = 1, from the circulant matrix 2 - monomial."""
    n = len(row)
    m = sp.Matrix(n, n, lambda i, j: (2 if i == j else 0) - row[(j - i) % n])
    minor = m[:-1, :-1]
    return abs(minor.det())


def tube():
    """Exact numbers of the region X = (x1, x3) large of J = X_i Y_j against R_phi (slope Q) x SU(2) (bosonic level kap) x 4 right fermions x 2 left complex fermions."""
    F = sp.Rational
    out = {}
    chat = 4 * (1 - F(1, 3)) ** 2 - 4 * F(1, 3) ** 2
    out["chat of the model"] = chat
    kap = 2 * 1 - 1  # SU(2)_X: two left doublets Lambda, one right doublet X
    out["bosonic level"] = kap
    k = kap + 2
    out["slope^2 needed"] = sp.simplify(chat - (2 - F(2, k)))  # chat = 1 + Q^2 + (1 - 2/k)
    out["c_right"] = 1 + F(1, 2) * 4 + F(3 * kap, kap + 2)
    out["c_left"] = 1 + 2 + F(3 * kap, kap + 2)
    axial = -4  # x1, x3 charge 1, x2, x4 charge -1, Lambda 0
    out["axial anomaly model, tube"] = (axial, -4 * F(k, 2) + 2)  # 4 (J3/2 ...) = -4 k/2, two left fermions of charge -1
    r_l = F(1, 3) - F(1, 3)
    out["R charge of the left fermions of the tube"] = r_l
    b2 = 2 * (F(3, 4) / k - F(1, 6))  # exponent of x in the tube: 3/4/k - b^2/2 = 1/6
    out["weights of x in the tube"] = (F(3, 4) / k - b2 / 2, F(3, 4) / (kap + 2) - b2 / 2)
    out["R charge of x = 2 j / k"] = F(1, k)
    g2 = 2 * F(3, 2) ** 2 / k  # wall psi_Z exp(g Z): right charge J3 = 3/2
    out["wall weights (left, right)"] = (F(1, 2) + F(5, 4) - g2 / 2, F(1, 2))
    return out


def fi_sets(name="D4_closed_a"):
    """Six-letter sets whose complement is no class (F = 0 by letters): is D + FI = 0 solvable in the Cartan part, and how many cycles fit inside."""
    b, sig, nl = load(name)
    w = words(spectrum(b, sig, nl), nl)
    lab = [t for t, p in w.items() for _ in p]
    P = np.vstack(list(w.values()))
    gp, out = np.round(3 * P @ P.T).astype(int), {}
    for A in itertools.combinations(range(9), 6):
        if frozenset(set(range(9)) - set(A)) in w:
            continue
        I = [i for i, t in enumerate(lab) if t <= set(A)]
        ok = linprog(np.zeros(len(I)), A_eq=P[I].T, b_eq=-P.sum(0), method="highs").status == 0
        opp = [(i, j) for i, j in itertools.combinations(I, 2) if gp[i, j] == -4 and len(lab[i] & lab[j]) == 2]
        n = sum(len(lab[i] | lab[j] | lab[k] | lab[l]) == 4 and np.abs(P[[i, j, k, l]].sum(0)).max() < 1e-5 for (i, j), (k, l) in itertools.combinations(opp, 2))
        out[A] = (ok, n)
    return out


if __name__ == "__main__":
    for name in ("D4_closed_a", "D4_nosusy_closed", "D4_closed_quarks"):
        P, R, cs = four_cycles(name)
        print(name, "four-cycles", len(cs) // 2, "all in the frame", all(frame(P[list(c)]) for c in cs), "commuting pairs", len(commuting(P, R, cs)) // 4)
    print("six letters: (FI solvable, cycles inside)", fi_sets())
    for n, row in (("triangle", (0, 1, 1)), ("four-cycle", (0, 1, 1, 0))):
        k = flavour_form([[row[(j - i) % len(row)] for j in range(len(row))] for i in range(len(row))])
        print(n, "anomaly eigenvalues at z = infinity", np.round(np.linalg.eigvalsh(k), 6), "singular points at z = 1:", singular_points(row))
    for a, c in tube().items():
        print("  ", a, c)
