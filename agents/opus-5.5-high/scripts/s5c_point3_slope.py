"""S5c: can the metric of the vevs lift sum |F|^2 >= 4 |W|^2 (reports/local-soft-masses 13)?

Weight p = 1 for every vev, 0 for field 31: W has degree 1 where only the vevs are on.
With v = p s and any metric, sum v^i F_i = W (1 + M), and Cauchy with K_ij gives
    sum |F|^2 / (3 |W|^2) >= R = (1 + M)^2 / 3 N,
    M = kappa^2 v^i K_i,   N = kappa^2 K_ij v^i v^j*.
Metric 1: M = N, R >= 4 / 3. V = 0 needs R <= 1. Here K is cut at |v|^4 with the zeta of
s5c_point3_zeta; M and N are the first and second logarithmic derivatives of K.
Run: python FILE     (prints M, N, R at the published vevs and at the least
     R with D = 0 and the cap)
"""

import json

import numpy as np
from s5c_point3_vacuum import DATA, JOINT, Point
from scipy.optimize import linprog, minimize


def slope(p, u, one=False):
    """(M, N, R, moments) for u = |s|^2."""
    z = 0 * p.half if one else p.half
    w = np.array([i != 31 for i in p.on], float)
    x = u * (1 + z @ u)
    second = np.diag(x) + u[:, None] * z * u
    m, n = p.k2 * w @ x, p.k2 * w @ second @ w
    return m, n, (1 + m)**2 / 3 / n if n > 0 else np.inf, x


def least(p, one=False, seeds=20):
    """Least R with D = 0 (redundant rows removed) and vevs below the cap."""
    rng, k, best = np.random.default_rng(4), p.n, None
    box = [(1e-4, p.cap**2)] * k
    basis, sv, _ = np.linalg.svd(p.q.T, full_matrices=False)
    basis = basis[:, sv > 1e-9]

    def flat(u):
        return 30 * basis.T @ (p.q.T @ slope(p, u, one)[3] + p.xi)
    for _ in range(seeds):
        ends = [linprog(-rng.exponential(size=k), A_eq=p.q.T, b_eq=-p.xi, bounds=box).x
                for _ in range(2)]
        if ends[0] is None:
            return None
        m = minimize(lambda u: np.log(slope(p, u, one)[2]), rng.dirichlet([1, 1]) @ np.array(ends),
                     bounds=box, method="SLSQP", options={"maxiter": 400, "ftol": 1e-10},
                     constraints={"type": "eq", "fun": flat})
        if abs(flat(m.x)).max() < 1e-6 and (best is None or m.fun < best[0]):
            best = m.fun, m.x
    return best and slope(p, best[1], one)[:3]


def main():
    zeta = json.loads((DATA / "s5c_point3_zeta.json").read_text())
    for k in (1, 2, 3):
        p = Point(zeta[f"zeta / kappa^2 at point {k}"], JOINT[f"candidate {k}"], 1.35)
        u = np.array(JOINT[f"candidate {k}"]["verdict"]["vevs"])**2
        for one in (True, False):
            print(f"point {k}", "metric 1" if one else "K4", "published",
                  np.round(slope(p, u, one)[:3], 3), "least R", np.round(least(p, one) or np.nan, 3),
                  flush=True)


if __name__ == "__main__":
    main()
