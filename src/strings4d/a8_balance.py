"""Charge pairing and finite source tests for the enlarged A8³ support (#188)."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import lcm

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from .a8_masses import h_total
from .niemeier_a5d4_cubic import RIGHT_PHASE_SIXTHS, _right_shell
from .z6ii_chirality import TWIST_V

# Zero-based positions in the lexicographically sorted set of 74 left momenta
# neutral for FIRST, colour and both weak factors. Second row gives a null sum.
SUPPORT = (1, 4, 5, 6, 14, 15, 23, 24, 27, 28, 37, 39, 40, 42, 44, 49, 50, 51, 68, 73)
BALANCE = (12, 4, 1, 1, 2, 1, 1, 7, 2, 5, 7, 1, 6, 7, 5, 7, 1, 1, 5, 13)


def pairing_deficit(weights, insertions):
    """Count absent opposites and the total multiplicity deficit modulo integral rows.

    Intended for weights with nonzero visible charge and visible-neutral insertions.
    Every weight is then distinct from its negative in the quotient.
    """
    scale = lcm(*(x.q for x in insertions))
    basis = hermite_normal_form((scale*insertions.T).applyfunc(int)).T
    coords = scale*weights*basis.T*(basis*basis.T).inv()
    residual = scale*weights-coords*basis

    def classes(sign):
        return Counter(
            tuple(sign*x for x in r) + tuple((sign*x) % 1 for x in c)
            for r, c in zip(residual.tolist(), coords.tolist(), strict=True)
        )

    positive, negative = classes(1), classes(-1)
    if any(not any(r) for r in residual.tolist()):
        raise ValueError("use weights outside the rational span of the insertions")
    missing = sum(n for k, n in positive.items() if not negative[k])
    return missing, sum((positive-negative).values())


@cache
def right_sums(changes):
    """Overestimate the momenta available from picture changes in Cartesian sixths."""
    if not any(changes):
        return frozenset({(0,)*7})
    i = next(i for i, n in enumerate(changes) if n)
    rest = list(changes)
    rest[i] -= 1
    roots = _right_shell((0,)*7, 72)
    allowed = [
        r for r in roots
        if (sp.Rational(sum(x*y for x, y in zip(r, RIGHT_PHASE_SIXTHS, strict=True)), 36)
            - TWIST_V[i+1]).is_integer
    ]
    return frozenset(tuple(x+y for x, y in zip(a, b, strict=True))
                     for a in allowed for b in right_sums(tuple(rest)))


def _right_allowed(term, changes):
    need = tuple(-sum(row) for row in zip(*(f.right for f in term), strict=True))
    return need in right_sums(tuple(int(h)-1 for h in changes))


def source_counts(momenta, fields, selected, colour_pair, max_degree=9, *, witnesses=None):
    """Count (unordered insertions, differentiated field) after successive filters."""
    # Encode exact integer rows in a radix larger than any possible digit
    # difference. A zero sum of codes then forces each digit sum to vanish.
    scale = lcm(*(x.q for x in momenta))
    rows = (scale*momenta).applyfunc(int).tolist()
    radix = 1+max_degree*max(abs(int(x)) for row in rows for x in row)
    keys = [sum(int(v)*radix**i for i, v in enumerate(row)) for row in rows]
    targets = {-key: i for i, key in enumerate(keys)}
    if len(targets) != len(fields):
        raise ValueError("this certificate requires distinct left momenta")
    pair_key = -sum(keys[i] for i in colour_pair)
    counts = Counter()
    if pair_key in {keys[i] for i in selected}:
        counts[3, "pair"] += 1
    for degree in range(3, max_degree+1):
        for ins in combinations_with_replacement(selected, degree-1):
            key = sum(keys[i] for i in ins)
            if not key:
                counts[degree, "zero"] += 1
            if key == pair_key and degree < max_degree:
                counts[degree+1, "pair"] += 1
                term = [fields[i] for i in (*ins, *colour_pair)]
                changes = h_total(*term)
                if all(h >= 1 and h.is_integer for h in changes):
                    counts[degree+1, "pair_H"] += 1
                    if _right_allowed(term, changes):
                        counts[degree+1, "pair_right"] += 1
            target = targets.get(key)
            if target is None:
                continue
            counts[degree, "left"] += 1
            term = [fields[i] for i in (*ins, target)]
            changes = h_total(*term)
            if any(h < 1 or not h.is_integer for h in changes):
                continue
            counts[degree, "H"] += 1
            if _right_allowed(term, changes):
                counts[degree, "right"] += 1
                if witnesses is not None:
                    witnesses.append((ins, target))
    return counts


@cache
def current_roots(plane):
    """Factor-preserving root options in Cartesian sixths, with planes numbered from zero."""
    if plane not in range(3):
        raise ValueError("expected an internal plane")
    roots = right_sums(tuple(int(i == plane) for i in range(3)))
    return tuple(sorted(r for r in roots if plane != 1 or any(r[:3])))


def picture_masks(term):
    """Subsets admitting one simple-pole current per selected scalar (R034).

    Each bit labels a vertex position, even for identical momenta. This checks
    exponential powers and total momenta only, not coefficients or cocycles.
    """
    h = h_total(*term)
    if not all(x.is_integer and x >= 1 for x in h):
        return frozenset()
    changes = tuple(int(x)-1 for x in h)
    required = tuple(-sum(row) for row in zip(*(v.right for v in term), strict=True))
    options = [
        [(i, root) for i in range(3) for root in current_roots(i)
         if sum(x*y for x, y in zip(root, v.right, strict=True)) == 36*(v.scalar_h[i]-1)]
        for v in term
    ]

    @cache
    def visit(j, remaining, need):
        if not any(remaining):
            return frozenset() if any(need) else frozenset({0})
        if len(term)-j < sum(remaining):
            return frozenset()
        masks = set(visit(j+1, remaining, need))
        for plane, root in options[j]:
            if remaining[plane]:
                rest = tuple(n-int(i == plane) for i, n in enumerate(remaining))
                delta = tuple(x-y for x, y in zip(need, root, strict=True))
                masks.update(mask | (1 << j) for mask in visit(j+1, rest, delta))
        return frozenset(masks)

    result = visit(0, changes, required)
    visit.cache_clear()
    return result
