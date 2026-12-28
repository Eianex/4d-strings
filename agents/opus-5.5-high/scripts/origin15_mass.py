# ruff: noqa: E501
r"""Masses when the three Q are plane copies (task origin-15): what a small charm mass costs.

1. right_charges(): with supersymmetry and three copies, the charges of any massless chiral field under the three right fermion numbers.
2. couplings(): which superpotential terms the right side allows, by number of singlets.
3. distance(): a matrix with singular values s1 >= s2 is at least (s1 - s2)/2 away from every antisymmetric matrix.
4. overlap(): light families that are mixtures: s2/s1 >= (c2 c3)_Q (c2 c3)_u.
5. one_family(): u_i with three partners and one vev s: the light top column is h x s, rank one.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""
import itertools
from fractions import Fraction as F

import numpy as np


def right_charges():
    """q_i = a + n_i (all equal mod 1 by locality with the three copies), sum q = 1, weight sum q^2/2 + 3 t(1-t)/2 <= 1/2, t = a mod 1 the turn of the bosons."""
    out = []
    for a3 in range(3):                       # 3a whole because sum q = 1
        t = F(a3, 3)
        for n in itertools.product(range(-3, 4), repeat=3):
            q = tuple(t + m for m in n)
            if sum(q) == 1 and sum(x * x for x in q) / 2 + 3 * t * (1 - t) / 2 <= F(1, 2):
                out.append(q)
    return sorted(out)


def couplings(fixed, extra):
    """Can `fixed` right classes ('plane' or 'point') plus `extra` singlets of any class couple in W at tree level?  Returns the choices (planes, points) of the singlets.

    Rules: N - 3 supercurrents, each removes one unit e_j and leaves a derivative of Z_j; the sum must be (1,1,1).  With no twisted field the lone derivatives vanish."""
    ok = []
    for pts in range(extra + 1):
        t = pts + fixed.count("point")
        u = extra - pts + fixed.count("plane")
        n = t + u
        if t % 3:
            continue
        found = False
        for e in itertools.combinations_with_replacement(range(3), u):
            tot = [t // 3 + e.count(i) for i in range(3)]
            rem = [x - 1 for x in tot]
            if min(rem) >= 0 and sum(rem) == n - 3 and (t or n == 3):
                found = True
        if found:
            ok.append((extra - pts, pts))
    return ok


def eps(h):
    return np.array([[0, h[2], -h[1]], [-h[2], 0, h[0]], [h[1], -h[0], 0]])


def distance(m):
    """Nearest antisymmetric matrix in spectral norm found by descent, and the bound (s1 - s2)/2."""
    from scipy.optimize import minimize
    s = np.linalg.svd(m, compute_uv=False)
    f = lambda h: np.linalg.norm(m - eps(h), 2)  # noqa: E731
    best = min(minimize(f, x0, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-10, "maxiter": 4000}).fun for x0 in np.vstack([np.eye(3), -np.eye(3)]) * s[0] / 2)
    return best, (s[0] - s[1]) / 2


def overlap(seed=15, n=2000):
    r = np.random.default_rng(seed)
    worst = np.inf
    for _ in range(n):
        cq, cu = (lambda x: x / max(1, np.linalg.norm(x, 2) * r.uniform(1, 2)))(r.normal(size=(3, 3))), (lambda x: x / (np.linalg.norm(x, 2) * r.uniform(1, 2)))(r.normal(size=(3, 3)))
        cq = cq / max(1, np.linalg.norm(cq, 2))
        s = np.linalg.svd(cq.T @ eps(r.normal(size=3)) @ cu, compute_uv=False)
        a, b = (np.linalg.svd(c, compute_uv=False) for c in (cq, cu))
        worst = min(worst, s[1] / s[0] / (a[1] * a[2] * b[1] * b[2]))
    return worst


def one_family(h, s):
    """W = eps Q u h + eps u ubar s.  Light u: kernel of eps(s).  Returns the singular values of the Q x (light u) column and |h x s|/|s|."""
    _, _, v = np.linalg.svd(eps(s))
    return np.linalg.norm(eps(h) @ v[2]), np.linalg.norm(np.cross(h, s)) / np.linalg.norm(s)


def standard_products(k=F(5, 3)):
    """p_Q . q from colour, weak force and hypercharge only (one weight each; other weights differ by whole numbers)."""
    y = F(1, 6)
    return {"u": F(-1, 3) + y * F(-2, 3) / k, "d": F(-1, 3) + y * F(1, 3) / k, "L": F(1, 2) - y * F(1, 2) / k, "e": y / k, "nu": F(0)}


if __name__ == "__main__":
    print("right charges of massless chiral fields:", [tuple(map(str, q)) for q in right_charges()])
    P, T = "plane", "point"
    for name, f in {"Q u H, all planes": [P] * 3, "Q u H, u and H points": [P, T, T], "Q u H, u point, H plane": [P, T, P], "QQQL or uude, planes": [P] * 4, "QQQL, L point": [P] * 3 + [T], "QQQL, all points": [T] * 4}.items():
        print(name, {len(f) + k: couplings(f, k) for k in range(5) if couplings(f, k)})
    print("distance, masses (1, 0, 0), heavy column across and along:", distance(np.eye(3)[[0]].T @ np.eye(3)[[1]]), distance(np.diag([1.0, 0, 0])))
    print("Q with a field that has only Standard Model charges, 3 p.q at k_Y = 5/3:", {k: str(3 * v) for k, v in standard_products().items()})
    print("overlap: least ratio to the bound (must be >= 1):", overlap())
    print("one family:", one_family(np.array([1.0, 0.3, -0.2]), np.array([0.2, 0.9, 0.4])))
