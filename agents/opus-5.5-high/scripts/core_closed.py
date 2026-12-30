"""core-closed (R14840-R14859): checks behind reports/core-closed.md. Seconds, no scans."""

from fractions import Fraction as F
from itertools import product
from math import atan2, pi, sqrt

import numpy as np
from scipy.optimize import differential_evolution


def example():
    """core-attack 2.3: charges, crossings, hypercharge and tachyon of every crossing."""
    st = {"a": (3, (1, 0)), "b": (2, (0, 1)), "c": (1, (-1, -1)), "d": (1, (-2, -1))}
    y = {"a": F(0), "b": F(-1, 6), "c": F(-2, 3), "d": F(1, 3)}
    print("total charge", [sum(n * v[i] for n, v in st.values()) for i in (0, 1)])
    print(
        "hypercharge source",
        [str(sum(n * y[k] * v[i] for k, (n, v) in st.items())) for i in (0, 1)],
    )
    names = list(st)
    for i, p in enumerate(names):
        for q in names[i + 1 :]:
            v, w = st[p][1], st[q][1]
            cross = v[0] * w[1] - v[1] * w[0]
            charge = y[p] - y[q] if cross > 0 else y[q] - y[p]
            t = abs(atan2(cross, v[0] * w[0] + v[1] * w[1])) / pi
            print(
                f"  {p}{q}: copies {abs(cross)}, left Y {charge}, angle {t:.3f}, energy {-t / 2:.3f}"
            )


def flow():
    """Flat or N = 2 crossing: R ground charge q flows to NS weights (1/2 +- q)/2."""
    for q in (F(-1, 2), F(-1, 3), F(-1, 6), F(0), F(1, 6), F(1, 2)):
        print(f"  q {q}: energies {(F(1, 2) + q) / 2 - F(1, 2)} and {(F(1, 2) - q) / 2 - F(1, 2)}")


RANGE = range(-4, 5)
ALL = np.array([v for v in product(RANGE, repeat=4) if any(v)])
ISO = ALL[ALL[:, 0] * ALL[:, 2] + ALL[:, 1] * ALL[:, 3] == 0]


def weights(vec, t1, t2, b, k2):
    """h of the momentum-winding states (p1, p2, w1, w2) with n.w = 0; h = |...|^2 / (4 t2 k2)."""
    p1, p2, w1, w2 = vec.T
    z = p2 - (t1 + 1j * t2) * p1 + (b + 1j * k2) * (w1 + (t1 + 1j * t2) * w2)
    return abs(z) ** 2 / (4 * t2 * k2)


def largest(vec, box, make):
    r = differential_evolution(
        lambda u: -weights(vec, *make(u)).min(), box, seed=1, tol=1e-12, maxiter=400
    )
    return -r.fun, r.x


def closed_tachyons():
    h, x = largest(ISO, [(-0.5, 0.5), (0.3, 3), (-0.5, 0.5), (0.3, 3)], lambda u: u)
    print(f"any torus: largest possible lowest h {h:.6f} (1/3), at tau, rho = {np.round(x, 3)}")
    # mirror p2 -> -p2, w1 -> -w1 with sign -(-1)^p1: every moved vector leaves one combination
    p1, p2, w1, w2 = ISO.T
    keep = ISO[(p2 != 0) | (w1 != 0) | (p1 % 2 != 0)]

    def h_mirror(vec, l1, l2, b):
        p1, p2, w1, w2 = vec.T
        return (
            (p1 + b * w2) ** 2 / l1**2
            + (p2 - b * w1) ** 2 / l2**2
            + (l1 * w1) ** 2
            + (l2 * w2) ** 2
        ) / 4

    r = differential_evolution(
        lambda u: -h_mirror(keep, *u).min(),
        [(0.2, 3), (0.2, 3), (0, 1)],
        seed=1,
        tol=1e-12,
        maxiter=400,
    )
    print(
        f"neutral mirror, any L1, L2, b: largest lowest h {-r.fun:.6f}, at {np.round(r.x, 3)}"
    )
    # the inequality of the report: needs lam >= 2 r^2 and mu >= 2, but mu <= r^2/lam + lam/4
    print(f"by hand: mu <= 1/2 + (2/3)/4 = {F(1, 2) + F(1, 6)} < 2; r <= {1 / sqrt(3):.4f}")


def mirror_signs():
    """Twist field T, T^N = V; e ghost sign, physical sign e s. V physical +, so s(V) = e."""
    for n in (2, 3, 4, 6):
        for e in (1, -1):
            sol = [s for s in (1, -1) if s**n == e]
            print(
                f"  N {n}, e {e:+d}: sign of T {[e * s for s in sol] or 'no mirror of order two'}"
            )


if __name__ == "__main__":
    print("1. example of core-attack")
    example()
    print("2. flow")
    flow()
    print("3. closed tachyons")
    closed_tachyons()
    print("4. mirror on twist fields")
    mirror_signs()
