"""Numerical check of the central-limit step of the Alpöge construction (no Lean needed).

The construction (``notes/math/one-definition-construction.md`` §2) replaces a filtration
``x`` by the weighted sum of independent copies ``W·x = ⊞_c w_c·x_c`` (``w816265.v644959``),
with ``∑ w_c² = 1``.  For a *pair* of filtrations the functional ``J`` only sees the law of
the difference ``D = X − Y`` of their "levels", through

    J(pair x x' ϑ) = ϑ + E[max(D − ϑ, 0)]                      (axiom ``pair`` of ``w887255``)

and in the limit model this must equal ``ϑ + pair_value(d, ϑ)`` with
``pair_value(d, ϑ) = E[max(d·Z − ϑ, 0)]``, ``Z ~ N(0, 1)``, ``d² = E[D²]`` (``w480239``).
This module computes both sides exactly for a discrete law of ``D`` (repeated convolution,
equal weights ``w_c = n^{-1/2}``) and shows the convergence, i.e. that the Gaussian pair
law is the central-limit fixed point of the weighted-sum operation.

Usage::

    python math-tools/clt_check.py
"""

from __future__ import annotations

import math

import numpy as np


def pair_value(d: float, theta: float) -> float:
    """``E[max(d·Z − ϑ, 0)]`` for ``Z ~ N(0,1)``, ``d ≥ 0``: ``d·φ(ϑ/d) − ϑ·(1 − Φ(ϑ/d))``."""
    if d == 0:
        return max(-theta, 0.0)
    u = theta / d
    phi = math.exp(-u * u / 2) / math.sqrt(2 * math.pi)
    tail = 0.5 * math.erfc(u / math.sqrt(2))
    return d * phi - theta * tail


def normalised_sum_value(values, probs, n: int, theta: float) -> float:
    """``E[max(S_n − ϑ, 0)]`` with ``S_n = n^{-1/2} ∑_{c<n} D_c``, ``D_c`` i.i.d.

    ``values`` must be integers (the support of ``D``) and the law must be centred;
    the law of ``∑ D_c`` is computed exactly by ``n``-fold convolution.
    """
    values = np.asarray(values, dtype=int)
    probs = np.asarray(probs, dtype=float)
    if abs(float(probs @ values)) > 1e-12:
        raise ValueError("the law of D must be centred")
    lo, hi = int(values.min()), int(values.max())
    base = np.zeros(hi - lo + 1)
    for v, p in zip(values, probs, strict=True):
        base[v - lo] += p
    dist = np.array([1.0])
    for _ in range(n):
        dist = np.convolve(dist, base)
    support = (np.arange(dist.size) + n * lo) / math.sqrt(n)
    return float(dist @ np.maximum(support - theta, 0.0))


def convergence_table(values, probs, theta: float, ns=(1, 4, 16, 64, 256)):
    """Rows ``(n, E[max(S_n − ϑ, 0)], pair_value(d, ϑ), error)``."""
    values = np.asarray(values, dtype=float)
    d = math.sqrt(float(np.asarray(probs) @ values**2))
    target = pair_value(d, theta)
    rows = []
    for n in ns:
        v = normalised_sum_value(values.astype(int), probs, n, theta)
        rows.append((n, v, target, abs(v - target)))
    return rows


def main() -> int:
    # D = X − Y for a correlated pair of ±1 levels: P(D=±2) = 1/8 each, P(D=0) = 3/4.
    values, probs = [-2, 0, 2], [0.125, 0.75, 0.125]
    for theta in (0.0, 0.5, 1.0):
        print(f"theta = {theta}")
        for n, v, t, e in convergence_table(values, probs, theta):
            print(f"  n = {n:4d}   E[max(S_n - theta, 0)] = {v:.6f}   Gaussian = {t:.6f}"
                  f"   |diff| = {e:.2e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
