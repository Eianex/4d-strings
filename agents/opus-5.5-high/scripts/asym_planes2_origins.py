# ruff: noqa: E501, E741
r"""Which origins of u and H_u give a hierarchical up matrix when Q_i are the three planes: least number of vevs, tensor, generic singular values, rank one points  (task asym-planes-2, part 10)

Uses the unique tensors: eps, C and K6 = S(U) p(T) - p(U) S(T) (S = sum of cubes, p = product, polarised).  The order comes from n_0 = n_1 = n_2 = m (mod 3).
Run: python FILE OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_orders import six
from asym_planes2_strings import rule
from asym_planes2_tensors import EPS, C
from scipy.special import gamma

CLASSES = {"planes, planes": (-1, -1), "points g, points g' (other class)": (0, 1), "points g, points g (same class)": (0, 0), "planes, points": (-1, 0), "points, planes": (0, -1)}


def least(u, h):
    """All sets of vev classes with the least number of vevs."""
    for n in range(9):
        good = [v for v in itertools.combinations_with_replacement((-1, 0, 1, 2), n) if rule((-1, u, h, *v))]
        if good:
            return n, good
    return None


def matrices(rng, n=200):
    """Generic matrices of every line (complex directions, fixed seed: only to read the generic rank and the smallest second singular value)."""
    def z():
        return (lambda v: v / np.linalg.norm(v))(rng.normal(size=3) + 1j * rng.normal(size=3))
    K = six()                                                          # indices: three planes, three points of one class
    make = {
        "planes, planes: eps": lambda: np.einsum("ijk,k->ij", EPS, z()),
        "points g, points g': C": lambda: np.einsum("iabc,b,c->ia", C, z(), z()),
        "planes, points: K6 (1 plane vev, 2 point vevs)": lambda: np.einsum("ijkabc,k,a,b,c->ij", K, z(), z(), z(), z()),
        "points, planes: K6 (1 plane vev, 2 point vevs)": lambda: np.einsum("ijkabc,j,k,b,c->ia", K, z(), z(), z(), z()),
        "points g, points g: K6 (2 plane vevs, 1 point vev)": lambda: np.einsum("ijkabc,j,k,b,c->ia", K, z(), z(), z(), z()),
    }
    out = {}
    for k, f in make.items():
        s = np.array([np.linalg.svd(f(), compute_uv=False) for _ in range(n)])
        s = s / s[:, :1]
        out[k] = {"generic rank": int((s.max(0) > 1e-9).sum()), "charm/top smallest and largest found": [float(s[:, 1].min()), float(s[:, 1].max())]}
    return out


def quartic():
    """Size of the U T T T coupling: |int d2z| = pi G(1+a) G(1+b) G(1/3) / (G(2/3)^2 G(-c)) with a, b, c = products of the left charge of U with the three points, a + b + c = -2; right exponents -2/3 each.
    No coupling of 3 fields joins these states, so nothing is exchanged and this is the coefficient of W itself (up to the common constant).  Returned relative to (-2/3, -2/3, -2/3)."""

    def f(a, b, c):
        return gamma(1 + a) * gamma(1 + b) * gamma(1 / 3) / (gamma(2 / 3)**2 * gamma(-c))

    v = (-5 / 3, -2 / 3, 1 / 3, 4 / 3)
    ref = f(-2 / 3, -2 / 3, -2 / 3)
    return {f"{round(3 * a)}/3, {round(3 * b)}/3, {round(3 * c)}/3": round(float(f(a, b, c) / ref), 6) for a, b, c in itertools.combinations_with_replacement(v, 3) if abs(a + b + c + 2) < 1e-9}


def kinetic():
    """Kinetic terms Z for Q and u with the eps matrix: charm/top >= (cond Z_Q cond Z_u)^(-1/2).  Smallest product of condition numbers for the measured ratio, and the size of a second term that would do it."""
    r = .0033
    return {"product of condition numbers needed": 1 / r**2, "size of the correction in units of the top": (1 - r) / 2}


if __name__ == "__main__":
    out = {"least": {k: [least(*v)[0], [dict(Counter({-1: "U", 0: "T0", 1: "T1", 2: "T2"}[c] for c in s)) for s in least(*v)[1]]] for k, v in CLASSES.items()}, "matrices": matrices(np.random.default_rng(0)), "quartic": quartic(), "eps": kinetic()}
    print(json.dumps(out, indent=1))
    with open(sys.argv[1], "w") as fh:
        json.dump(out, fh, indent=1)
