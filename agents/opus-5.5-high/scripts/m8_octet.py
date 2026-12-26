# ruff: noqa: B023, E501, UP031
"""28:666: how heavy the octet can be from its own superpotential term (16 vevs), with D = 0 and every vev below a cap.

phi in units sqrt(2 / alpha'), |phi|^2 = |v|^2 2|T| / (192 pi^2) (no string coupling in it); mass = sqrt(2 / alpha') prod phi for a
coefficient 1, sqrt(2 / alpha') = g M_Planck / sqrt 2 = 1.2e18 GeV at g = 0.7. The coefficient is not known: orders of magnitude.
Run: PYTHONPATH=<repo>/src:. python FILE [NUMBER OF PRODUCTS]
"""

import sys

import numpy as np
from m8_common import M8
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize

MS = 1.2e18


def products(m, n, t, many, order):
    """Different supports of products of `order` vevs with label t."""
    a, k = m.x[n].astype(float), len(n)
    eq = np.zeros((18, 2 * k + 1))
    eq[:16, :k], eq[16, :k], eq[16, 2 * k], eq[17, :k] = a[:, 1:].T, a[:, 0], -3, 1
    r = np.r_[np.array(t[1:], float), int(t[0]) % 3, order]
    link = np.c_[np.eye(k), -order * np.eye(k), np.zeros(k)]
    cuts, out = [], []
    while len(out) < many:
        c = [LinearConstraint(eq, r, r), LinearConstraint(link, -np.inf, 0)]
        if cuts:
            c.append(LinearConstraint(np.array(cuts), -np.inf, np.array([q.sum() - 1 for q in cuts])))
        z = milp(np.r_[np.zeros(k), np.ones(k), 0], constraints=c, integrality=np.ones(2 * k + 1), bounds=Bounds(np.r_[np.zeros(2 * k), -99], np.r_[np.full(k, order), np.ones(k), 99]),
                 options={"time_limit": 20})
        if z.x is None:
            return out, z.status == 2
        v = np.round(z.x[:k]).astype(int)
        out.append(v)
        cuts.append(np.r_[np.zeros(k), (v > 0).astype(float), 0])
    return out, False


def main(many):
    m = M8()
    n = m.neutral(m.kept[0])
    p = np.array([m.f.p[m.g.states[i]].mean(0) for i in n])                     # singlet part of the ties
    t = m.f.trace
    size = np.linalg.norm(t)
    unit = 2 * size / (192 * np.pi**2)
    b = -t / size * unit                                                        # sum |phi|^2 p = b
    z = linprog(np.ones(len(n)), A_eq=p.T, b_eq=b, bounds=[(0, None)] * len(n), method="highs")
    print("least sum |phi|^2", round(z.fun, 4))
    for i in (84,):
        c = np.array([float(j == i) for j in n])
        print("least |phi| of", i, round(linprog(c, A_eq=p.T, b_eq=b, bounds=[(0, None)] * len(n), method="highs").fun ** .5, 3))
    null = np.linalg.svd(p.T)[2][np.linalg.matrix_rank(p):]
    for a, c in ((21, 21), (21, 23), (23, 23)):
        ps, full = products(m, n, m.w - m.x[a] - m.x[c], many, 16)
        print("octets", a, c, "products of 16 vevs:", len(ps), "(all)" if full else "(first ones)", {n[i]: int(k) for i, k in enumerate(ps[0]) if k})
        for cap in (.2, .25, .3, .4, .5):
            best = -np.inf
            u0 = linprog(np.r_[np.zeros(len(n)), -1.], A_eq=np.c_[p.T, np.zeros(22)], b_eq=b, A_ub=np.c_[-np.eye(len(n)), np.ones(len(n))], b_ub=np.zeros(len(n)),
                         bounds=[(0, cap**2)] * len(n) + [(0, cap**2)], method="highs")
            if u0.status or u0.x[-1] <= 0:
                print("  cap", cap, "no D = 0 point with all vevs on")
                continue
            x0 = u0.x[:-1]
            for v in ps:
                f = lambda y, v=v: -.5 * (v * np.log(np.maximum(x0 + null.T @ y, 1e-12))).sum()                     # noqa: E731
                g = lambda y, v=v: -.5 * null @ (v / np.maximum(x0 + null.T @ y, 1e-12))                            # noqa: E731
                r = minimize(f, np.zeros(len(null)), jac=g, method="SLSQP", constraints=[
                    {"type": "ineq", "fun": lambda y: x0 + null.T @ y - 1e-9, "jac": lambda y: null.T},
                    {"type": "ineq", "fun": lambda y: cap**2 - x0 - null.T @ y, "jac": lambda y: -null.T}], options={"maxiter": 200})
                u = x0 + null.T @ r.x
                if u.min() > -1e-9 and u.max() < cap**2 * 1.0001 and np.abs(p.T @ u - b).max() < 1e-9:
                    best = max(best, -r.fun)
            print("  cap", cap, "largest product %.1e  mass %.1e GeV x coefficient" % (np.exp(best), MS * np.exp(best)), flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
