"""Exact control for reports/core-lesso.md, second pass, section 2.

A limit taken level by level does not keep "the joining touches nothing far away".
D_K = P_K(-i d/ds) delta(s) lives at one point for every K.  P_K is the degree-2K polynomial with
P_K(n) = g(n) = 1/(1 + n^2) for |n| <= K.  Let K grow as the short string shrinks: a fixed level n
sees g(n) from K = |n| on, so value and slope exist, but the limit sum_n g(n) e^(ins) is not zero
away from the joint.  What fails is a growth with the level that is common to all K.
"""
from fractions import Fraction as F
from math import cosh, pi, sinh


def g(n):
    return F(1, 1 + n * n)


def interpolate(top, n):
    """Value at n of the polynomial through (j, g(j)), |j| <= top."""
    total = F(0)
    for j in range(-top, top + 1):
        term = g(j)
        for i in range(-top, top + 1):
            if i != j:
                term *= F(n - i, j - i)
        total += term
    return total


def main():
    for level in (0, 1, 3, 5):
        assert all(interpolate(k, level) == g(level) for k in range(level, 11))
    print("levels 0, 1, 3, 5: the same value g(n) for every K from n to 10")
    print("first level not matched, n = 2K, |P_K(n)|:")
    sizes = [abs(interpolate(k, 2 * k)) for k in range(2, 11, 2)]
    print("  ", [f"{float(s):.3g}" for s in sizes])
    assert all(b > a for a, b in zip(sizes, sizes[1:], strict=False))
    # sum over all n of cos(n s)/(1 + n^2) = pi cosh(pi - s)/sinh(pi), 0 <= s <= 2 pi
    far = pi / sinh(pi)
    partial = 1 + 2 * sum((-1) ** n / (1 + n * n) for n in range(1, 20001))
    near = pi * cosh(pi) / sinh(pi)
    print(f"limit opposite the joint: {far:.6f} (sum {partial:.6f}); at the joint {near:.6f}")
    assert abs(far - partial) < 1e-8


if __name__ == "__main__":
    main()
