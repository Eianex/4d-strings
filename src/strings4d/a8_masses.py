"""Shift-picture involution and superpotential support for the A8³ vacuum (#188)."""

from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import isqrt

import sympy as sp

from .a8_family import singlet_momenta
from .niemeier_a5d4_cubic import Vertex
from .niemeier_a8_model import ORTHO, roots_orthogonal
from .z6ii_anomaly import r_states_untwisted
from .z6ii_chirality import TWIST_V


def exchange():
    """Opus's left involution (#193) with its partner in the bosonic phase frame."""
    perm = list(range(27))
    for i, j in ((1, 2), (3, 6), (4, 5), (7, 8), (10, 11), (12, 16),
                 (13, 15), (14, 17), (19, 20), (21, 23), (24, 26)):
        perm[i], perm[j] = j, i
    return -sp.diag(sp.eye(27)[:, perm], sp.eye(7)[:, [2, 1, 0, 4, 3, 6, 5]])


def untwisted_matter(model, shift):
    """Positive-helicity charged matter from unshifted roots, excluding gauginos."""
    dual = ORTHO.T * (ORTHO * ORTHO.T).inv()
    for r in r_states_untwisted():
        if r[0] < 0 or all(t > 0 for t in r):
            continue
        phase = sum(x*y for x, y in zip(r, TWIST_V, strict=True))
        for i, j in roots_orthogonal(model.ku, model.kw):
            for sign in (-1, 1):
                if (sign*(shift[i]-shift[j]) - phase).is_integer:
                    yield Vertex(tuple(sign*(dual.row(i)-dual.row(j))), (0,)*7,
                                 tuple(t+sp.Rational(1, 2) for t in r[1:]))


def pair_index(momenta, indices):
    """Index unordered bilinears by full left momentum, including repeated fields."""
    index = defaultdict(list)
    for i, j in combinations_with_replacement(indices, 2):
        index[tuple(x+y for x, y in zip(momenta[i], momenta[j], strict=True))].append((i, j))
    return index


def vacuum_pairs(momenta):
    """All positive insertion counts and bilinears allowed by the left charges."""
    p = singlet_momenta()
    gram = p*p.T
    # Cauchy in the Gram metric gives n_i² <= 8 (G^-1)_ii.
    bounds = [range(1+isqrt(int(8*x))) for x in gram.inv().diagonal()]
    pairs = pair_index(momenta, range(len(momenta)))
    for n in product(*bounds):
        if not any(n):
            continue
        source = sp.Matrix([n])*p
        if source.dot(source) <= 8:
            for i, j in pairs.get(tuple(-source), ()):
                yield i, j, n


def h_total(*fields):
    """Scalar H momenta before the two fermion shifts and picture changes."""
    return tuple(map(sum, zip(*(a.scalar_h for a in fields), strict=True)))
