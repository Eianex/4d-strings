"""The residual baryon current and the charged mass blocks of A8³ (#72, #78)."""

from collections import Counter

import sympy as sp

from .a8_family import family_currents

# In the ordered support of a8_balance.SUPPORT, then the three neutral components
# of weak weights (1,0), (0,1), (-1,-1). These are squared-modulus increments.
EW_BALANCE = (15, 5, 1, 1, 2, 1, 1, 8, 3, 6, 8, 1, 7, 9, 6, 8, 1, 1, 6, 16, 1, 1, 1)


def baryon_current(p, choice):
    """Unique row in the physical Cartan with X(quark)=1 and X(neutral)=0.

    Here neutral means zero visible colour, weak and hypercharge labels.
    The second embedding uses the corresponding conjugate colour convention.
    """
    rows, values = [], []
    for i, (a, b, w, y) in enumerate((p*family_currents(choice).T).tolist()):
        triality = (a+2*b) % 3
        if triality or not any((a, b, w, y)):
            rows.append(i)
            values.append({0: 0, 1: 1, 2: -1}[triality])
    constraints = p[rows, :]
    basis = constraints[list(constraints.T.rref()[1]), :]
    if basis.rows != 22:
        raise ValueError("the constraints must span the physical Cartan")
    coefficients = (constraints*basis.T).gauss_jordan_solve(sp.Matrix(values))[0]
    return coefficients.T*basis


def mixed_traces(labels, charges, indices):
    """X × SU(2)² in doublet units, X × (6Y)² and the other abelian traces."""
    traces = Counter()
    for i in indices:
        a, _, w, y = labels[i]
        x = charges[i]
        traces["weak"] += x*w*w/2
        traces["hypercharge"] += x*y*y
        traces["colour"] += x*a*a/2
        traces["linear"] += x
        traces["cubic"] += x**3
        traces["squared"] += x*x*y
    return dict(traces)


def charged_blocks(labels, charges):
    """Rows have positive Q, columns negative Q. Keys measure (6|Q|, weak weight).

    A difference of three units of X requires one net baryon or antibaryon.
    Return X sums so a forced row or column can be checked without amplitudes.
    """
    blocks = {}
    for q in (2, 4):
        for weak in (0, 1):
            sides = []
            for sign in (1, -1):
                sides.append([charges[i] for i, (a, b, w, y) in enumerate(labels)
                              if a == b == 0 and w == sign*weak and y+3*w == sign*q])
            rows, cols = sides
            blocks[q, weak] = sp.Matrix([[x+y for y in cols] for x in rows])
    return blocks


# Add the (1,1) component with nonzero first scalar H charge.
EW_FOUR = (12, 4, 1, 1, 2, 1, 1, 6, 3, 5, 6, 1, 5, 8, 5, 6, 1, 1, 5, 13, 1, 1, 2, 1)


def weak_costs(p, labels, hidden, selected, extra, fourth=None):
    """Minimum weak insertions per edge, allowing unlimited neutral insertions.

    Both positive relations are necessary: the first makes the neutral lattice
    a semigroup, the second makes a triple of weak insertions neutral modulo it.
    """
    from math import lcm

    from sympy.matrices.normalforms import hermite_normal_form

    from .a8_balance import BALANCE

    neutral = p[selected, :]
    weak = p[extra, :]
    if any(sp.Matrix([BALANCE])*neutral) or any(sp.Matrix([EW_BALANCE])*neutral.col_join(weak)):
        raise ValueError("the two positive relations must hold")
    weights = sp.Matrix([[w, h] for (_, _, w, _), h in zip(labels, hidden, strict=True)])
    if any(weights[selected, :]) or weights[extra, :] != sp.Matrix([[1, 0], [0, 1], [-1, -1]]):
        raise ValueError("unexpected weak weights")

    if fourth is not None:
        enlarged = neutral.col_join(weak).col_join(p.row(fourth))
        if weights.row(fourth) != sp.Matrix([[1, 1]]) or any(sp.Matrix([EW_FOUR])*enlarged):
            raise ValueError("the fourth field must replace the first two modulo neutral rows")

    # Remove both weights with signed insertions. Adding one of each weak
    # component changes this representative only by an integral neutral sum.
    reduced = p-weights*weak[:2, :]
    scale = lcm(*(x.q for x in neutral))
    basis = hermite_normal_form((scale*neutral.T).applyfunc(int)).T
    coords = scale*reduced*basis.T*(basis*basis.T).inv()
    residual = scale*reduced-coords*basis

    def key(i, sign):
        return (tuple(sign*x for x in residual.row(i)),
                tuple((sign*x) % 1 for x in coords.row(i)))

    sides = {}
    for i, (a, b, w, y) in enumerate(labels):
        q = int(3*w+y)
        if a or b or not q:
            continue
        sign = 1 if q > 0 else -1
        sides.setdefault(abs(q), {1: {}, -1: {}})[sign][i] = key(i, sign)

    costs = {}
    for q, side in sides.items():
        edges = {}
        for i, left in side[1].items():
            for j, right in side[-1].items():
                if left == right:
                    u, v = weights.row(i)+weights.row(j)
                    t = max(0, u, v)
                    # Replace each available (1,0)+(0,1) by a single (1,1).
                    saved = min(t-u, t-v) if fourth is not None else 0
                    edges[i, j] = int(3*t-u-v-saved)
        costs[q] = edges
    return costs


# Positions removed from the original twenty, retaining all four FI fields.
OMIT = (2, 3, 4, 5, 17)
REDUCED_BALANCE = (3, 1, 1, 1, 1, 2, 1, 1, 1, 3, 2, 1, 1, 1, 3, 1, 1, 2, 1)
