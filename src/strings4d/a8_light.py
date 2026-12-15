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


def reduced_costs(p, labels, support):
    """Minimum weak degree for each colourless edge on the ordered 19 fields.

    Project along the fourteen neutral fields other than slot 4. Their positive
    relation removes sign constraints there. In the quotient, the last two
    generators are minus and plus the sum of generators 4, 15 and 16.
    """
    if support.shape != (19, p.cols):
        raise ValueError("expected the reduced support")
    pivots = (*range(13), 15, 16)
    basis = support[list(pivots), :]
    dual = basis.T*(basis*basis.T).inv()
    coeff = support*dual
    if coeff*basis != support or not all(v.is_integer for v in coeff):
        raise ValueError("basis must span the integral lattice")
    projected = coeff[:, [4, 13, 14]]
    if any(projected[13:15, :]) or projected[17:, :] != sp.Matrix([[-1]*3, [1]*3]):
        raise ValueError("unexpected quotient generators")
    # Unit coefficient at slot 13, three at 14, with compensating pivots.
    relation = -coeff.row(13)-3*coeff.row(14)
    if any(relation[0, i] <= 0 for i in range(13) if i != 4):
        raise ValueError("missing positive neutral relation")

    coords = -p*dual
    residual = p+coords*basis
    sides = {}
    for i, (a, b, w, y) in enumerate(labels):
        q = int(3*w+y)
        if a or b or not q:
            continue
        sign = 1 if q > 0 else -1
        key = (tuple(sign*x for x in residual.row(i)),
               tuple((sign*x) % 1 for x in coords.row(i)))
        sides.setdefault(abs(q), {1: {}, -1: {}})[sign][i] = key

    blocks = {}
    for q, side in sides.items():
        edges = {}
        for i, left in side[1].items():
            for j, right in side[-1].items():
                if left != right:
                    continue
                z, x, y = (int(coords[i, k]+coords[j, k]) for k in (4, 13, 14))
                # e = multiplicity(17) - multiplicity(18). The cost increases
                # strictly with e, even for e < 0.
                e = -min(z, x, y)
                edges[i, j] = x+y+2*e+abs(e)
        blocks[q] = edges
    return blocks


def double_swaps(p, fixed, unused, fi):
    """Filter pairs by opposite rays and three exact separating currents (FIRST).

    The target is a nonnegative multiple of fi. The returned pairs still
    require positive certificates. Indices refer to the sorted unused list.
    """
    from itertools import combinations

    rows = p[fixed, :]
    basis = rows[list(rows.T.rref()[1]), :]
    dual = basis.T*(basis*basis.T).inv()
    if fi*dual*basis != fi:
        raise ValueError("the FI target must lie in the retained span")
    candidates = p[unused, :]
    residual = candidates-candidates*dual*basis
    rays = []
    for row in residual.tolist():
        scale = next((abs(x) for x in row if x), 1)
        rays.append(tuple(x/scale for x in row))
    pairs = [(i, j) for i, j in combinations(range(len(unused)), 2)
             if rays[i] == tuple(-x for x in rays[j])]
    counts = [len(pairs)]
    e = sp.eye(p.cols)
    a = e.row(5)+e.row(7)-e.row(4)-e.row(8)
    b = e.row(6)-e.row(3)
    for current in (a, b, a+2*b):
        charges = rows*current.T
        if fi.dot(current) or min(charges) < 0 or max(charges) <= 0:
            raise ValueError("invalid separating current")
        q = candidates*current.T
        pairs = [(i, j) for i, j in pairs if q[i] < 0 or q[j] < 0]
        counts.append(len(pairs))
    return counts, pairs


def triple_third_costs(p, labels, support):
    """Exact |Q|=1/3 costs for R024, with sixteen neutral rows before four weak ones."""
    pivots = (*range(12), 13, 16, 17)
    if support.T.rref()[1] != pivots or support.rows != 20:
        raise ValueError("unexpected basis for the twenty fields")
    basis = support[list(pivots), :]
    coords = -p*basis.T*(basis*basis.T).inv()
    residual = p+coords*basis
    kernel = sp.Matrix.hstack(*support.T.nullspace())
    if not all(x.is_integer for x in kernel):
        raise ValueError("free integer coordinates must give integral solutions")
    if kernel[16:, :] != sp.Matrix([[0, 0, 0, 1, -1]]*2+[[0, 0, 0, 1, 0], [0, 0, 0, 0, 1]]):
        raise ValueError("unexpected weak kernel")
    # These three identities bound a, then b, then c by nonnegativity.
    neutral = kernel[:, :3]
    if (neutral.row(3)+neutral.row(4) != sp.Matrix([[-1, 0, 0]])
            or neutral.row(1)+2*neutral.row(3) != sp.Matrix([[1, -2, 0]])
            or neutral[1, 2] != -2):
        raise ValueError("unexpected neutral kernel")
    rows = [tuple(map(int, row)) for row in kernel.tolist()]

    def feasible(z, d, e):
        y = [v+r[3]*d+r[4]*e for v, r in zip(z, rows, strict=True)]
        if min(y[16:]) < 0:
            return False
        for a in range(y[3]+y[4]+1):
            for b in range((y[1]+2*y[3]+a)//2+1):
                # Intersect the integer half-lines for c from all sixteen rows.
                lo, hi = 0, (y[1]+rows[1][0]*a+rows[1][1]*b)//2
                for v, (x, w, k, _, _) in zip(y[:16], rows[:16], strict=True):
                    value = v+x*a+w*b
                    if k > 0:
                        lo = max(lo, -(value//k))
                    elif k < 0:
                        hi = min(hi, value//(-k))
                    elif value < 0:
                        hi = -1
                    if lo > hi:
                        break
                else:
                    return True
        return False

    def minimum(z):
        # d and e are themselves weak multiplicities. Every cheaper solution
        # than a witness of cost <= 6 is included in this finite triangle.
        candidates = ((z[16]+z[17]+3*d-e, d, e) for d in range(7) for e in range(7-d))
        for cost, d, e in sorted(candidates):
            if d+e <= cost <= 6 and feasible(z, d, e):
                return cost
        raise ValueError("an integral edge has no witness through cost six")

    sides = [[i for i, (a, b, w, y) in enumerate(labels) if not a and not b and 3*w+y == q]
             for q in (2, -2)]
    edges = {}
    for i in sides[0]:
        for j in sides[1]:
            if any(residual.row(i)+residual.row(j)):
                continue
            target = coords.row(i)+coords.row(j)
            if all(x.is_integer for x in target):
                z = [0]*20
                for k, x in zip(pivots, target, strict=True):
                    z[k] = int(x)
                edges[i, j] = minimum(z)
    return edges
