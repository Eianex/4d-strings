"""Finite charge tests on the seven-dimensional class V plane (R028)."""

from itertools import combinations, combinations_with_replacement, product


def plane_coordinates(charges, basis):
    return plane_data(charges, basis)[1]


def plane_data(charges, basis):
    """Keep weights in the span and use four times their basis coordinates."""
    coeff = charges*basis.T*(basis*basis.T).inv()
    residual = charges-coeff*basis
    inside = [i for i in range(charges.rows) if not any(residual.row(i))]
    scaled = 4*coeff[inside, :]
    if not all(x.is_integer for x in scaled):
        raise ValueError("the class V coordinates must be integral in quarters")
    return inside, [tuple(map(int, row)) for row in scaled.tolist()]


def _positive_cuts(rows, target):
    """Every positive spanning solution must meet each returned set of rows."""
    def dot(x, y):
        return sum(a*b for a, b in zip(x, y, strict=True))

    cuts = set()
    for v in product((-1, 0, 1), repeat=len(target)):
        if any(v) and dot(v, target) >= 0:
            cuts.add(sum(1 << i for i, row in enumerate(rows) if dot(v, row) > 0))
    return cuts


def _forbidden(rows, passes):
    """At each last index record the earlier bits that would complete a violation."""
    opposite = {tuple(-x for x in row): i for i, row in enumerate(rows)}
    if len(opposite) != len(rows):
        raise ValueError("the external weight must be unique")
    forbidden = [set() for _ in rows]
    paired = [i for i, row in enumerate(rows) if row in opposite]
    for i, j in combinations(paired, 2):
        forbidden[j].add(1 << i)
    for size in (2, 3, 4):
        for indices in combinations_with_replacement(range(len(rows)), size):
            # Powers matter in the sum, but only membership matters for the support.
            total = tuple(map(sum, zip(*(rows[i] for i in indices), strict=True)))
            if total in opposite and (passes is None or passes((*indices, opposite[total]))):
                last = indices[-1]
                forbidden[last].add(sum(1 << i for i in set(indices) if i != last))
    return forbidden


def remaining_sevens(rows, target, *, passes=None):
    """Enumerate all seven-subsets surviving necessary tests, before checking rank."""
    if len(target) != 7 or any(len(row) != 7 for row in rows):
        raise ValueError("expected a seven-dimensional plane")
    # Only degree three and above use the optional sphere test.
    forbidden = _forbidden(rows, passes)
    cuts = _positive_cuts(rows, target)
    # Once we pass the last member of a cut, no later choice can satisfy it.
    deadlines = [[] for _ in range(len(rows)+1)]
    for cut in cuts:
        deadlines[cut.bit_length()].append(cut)

    def visit(start, chosen, mask):
        missing = 7-len(chosen)
        if not missing:
            if all(mask & cut for cut in cuts):
                yield chosen
            return
        for i in range(start, len(rows)-missing+1):
            if any(not (mask & cut) for cut in deadlines[i]):
                break
            if not any(mask & bits == bits for bits in forbidden[i]):
                yield from visit(i+1, (*chosen, i), mask | (1 << i))

    yield from visit(0, (), 0)


def factor_allowed(term):
    """Necessary sphere test for the unmixed D4, A2, D4 planes (R033)."""
    from .a8_balance import right_sums
    from .a8_masses import h_total

    h = h_total(*term)
    if not all(x.is_integer and x >= 1 for x in h):
        return False
    first, second, third = (int(x)-1 for x in h)
    need = tuple(-sum(row) for row in zip(*(v.right for v in term), strict=True))
    # Solve for counts of (-1,1,0), (0,-1,1), (1,0,-1) in units of six.
    x, y, z = need[:3]
    if x+y+z or x % 6 or y % 6:
        return False
    total = second + y//6 - x//6
    if total % 3 or min(total//3, total//3-y//6, total//3+x//6) < 0:
        return False
    return (0, 0, 0)+need[3:] in right_sums((first, 0, third))
