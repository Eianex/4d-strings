"""Family-covariant effective tensors, not computed string amplitudes (R2324–26)."""

import sympy as sp

LABELS = range(3)


def mass_pencil(x, diagonal, forward, reverse):
    """Contract the third positive triplet of the invariant cubic against x."""
    a = sp.zeros(3)
    for i in LABELS:
        a[i, i] = diagonal*x[i]
        a[i, (i+1) % 3] = forward*x[(i+2) % 3]
        a[i, (i+2) % 3] = reverse*x[(i+1) % 3]
    return a


def source_example(b, x):
    """Three invariant sources of degree (3,3) on two projective planes."""
    common = sp.prod(x)*sum(z**3 for z in b)
    return sp.Matrix([
        sum(b[i]**3*x[(i+j) % 3]**3 for i in LABELS) - sp.Rational(k, 54)*common
        for j, k in enumerate((65, 224, 35))
    ])


def mass_c(b, x):
    """Row 119 by row 100. Both b and x occur once."""
    return sp.diag(*(b[i]*x[i] for i in LABELS))


def up_example(b, x, higgs):
    """Q U x and H b b, with fixed one-copy singlets suppressed."""
    return sp.diag(*x)*sum(higgs[j]*b[j]**2 for j in LABELS)


def down_example(b, x, higgs):
    """Q D x, H x x and b b b. The same choice works for E L."""
    return sp.diag(*x)*sum(higgs[j]*x[j]**2 for j in LABELS)*sum(z**3 for z in b)


def shift(v, n):
    """The cyclic permutation to power n in the common triplet basis."""
    return sp.Matrix([v[(k-n) % 3] for k in LABELS])


def matrix_bases(b, x, h, v):
    """Nine allowed matrices per channel, evaluated at the indicated directions.

    h is the negative triplet in 94, v the positive triplet in 119.
    The second basis applies independently to down quarks and charged leptons.
    """
    up, down = [], []
    for i in LABELS:
        for j in LABELS:
            pair = shift(b, i)*shift(b, j).T
            up.append(pair * x.dot(shift(h, -i-j)))
            m = -i-j-1
            cubic = sum(x[k]**2*x[(k+m) % 3] for k in LABELS)
            down.append(pair * v.dot(shift(b, 1)) * cubic)
    return up, down
