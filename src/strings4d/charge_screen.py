"""A charge screen for Standard-Model candidates: opus-5.5-high, 2026-12-14.

Lessons from A8^3 (notes/a8-charge-quantisation.md, notes/a8-massless-fractional.md): a
hypercharge can give one net family with k_Y = 5/3 and still leave massless fractionally charged
colour singlets, some of which no Standard-Model-neutral vacuum can pair. `screen` checks a
candidate (Y, SU(2)_L root, colour simple roots) on any list of massless left-handed weights,
before any vacuum is built:

* k_Y = 2 Y.Y (SU(2)_L at level one with roots of length^2 2);
* the anomaly Y.T with the anomalous direction T (must vanish);
* the fractionally charged weights: Q = T3 + Y must be 2t/3 mod 1 for colour triality t,
  normalised so that the quark doublet has t = 1 (Q(u) = 2/3);
* the fractional weights with no mass partner even if every SM-neutral massless weight takes a
  vev (necessary criterion: the charge of a + b in the rational span of the vev charges).

Momenta are rows in a Euclidean frame (charges are dot products); `basis` (rows) spans the 4D gauge
Cartan in the same frame. Status of the criteria: see the notes above.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

import sympy as sp

_FORM: list = [None]


def _dot(a: sp.Matrix, b: sp.Matrix):
    g = _FORM[0]
    return (a * b.T)[0] if g is None else (a * g * b.T)[0]


def triality(p: sp.Matrix, colour: sp.Matrix) -> int:
    """SU(3) triality from the Dynkin labels (a, b) = (alpha_1.p, alpha_2.p): (a + 2b) mod 3."""
    a, b = (_dot(colour.row(i), p) for i in range(2))
    return int(a + 2 * b) % 3


@dataclass
class ScreenResult:
    k_y: sp.Rational
    anomaly: sp.Rational
    fractional: Counter
    unpaired: Counter

    @property
    def passes(self) -> bool:
        return self.k_y == sp.Rational(5, 3) and self.anomaly == 0 and not self.unpaired


def _charge(p, y, weak):
    return _dot(weak, p) / 2 + _dot(y, p)


def screen(states, basis, y, weak, colour, trace, quark=None, form=None) -> ScreenResult:
    """Screen a hypercharge `y` (row) with SU(2)_L root `weak` and colour simple roots `colour`.

    `quark` is the quark-doublet weight that fixes the triality normalisation (default: the
    first coloured doublet with |Y| = 1/6; Y = -1/6 means the conjugate;
    else the first coloured doublet). `form` is an optional
    symmetric matrix for the pairing (charges are y * form * p^T); the Cartan coordinates are then
    basis * form * p^T.
    """
    _FORM[0] = form
    try:
        return _screen(states, basis, y, weak, colour, trace, quark)
    finally:
        _FORM[0] = None


def _screen(states, basis, y, weak, colour, trace, quark) -> ScreenResult:
    g = sp.eye(len(states[0])) if _FORM[0] is None else _FORM[0]
    if quark is None:
        doublets = [p for p in states if triality(p, colour) and _dot(weak, p) != 0]
        quark = next(
            (p for p in doublets if abs(_dot(y, p)) == sp.Rational(1, 6)), doublets[0]
        )
    # a doublet with Y = -1/6 is the conjugate quark doublet: flip its triality
    tq = triality(quark, colour) * (1 if _dot(y, quark) > 0 else -1) % 3
    norm = 1 if tq == 1 else 2

    def defect(p):
        t = (norm * triality(p, colour)) % 3
        return (_charge(p, y, weak) - sp.Rational(2 * t, 3)) % 1

    frac = [i for i, p in enumerate(states) if defect(p)]
    neutral = [
        p
        for p in states
        if all(_dot(colour.row(i), p) == 0 for i in range(2))
        and _dot(weak, p) == 0
        and _dot(y, p) == 0
    ]
    unpaired = []
    if frac:
        span = sp.Matrix.hstack(*[basis * g * s.T for s in neutral]) if neutral else None
        null = (
            sp.Matrix.vstack(*[n.T for n in span.T.nullspace()])
            if span is not None
            else sp.eye(basis.rows)
        )
        keys = [tuple(null * basis * g * p.T) for p in states]
        index: dict[tuple, list[int]] = {}
        for i, k in enumerate(keys):
            index.setdefault(k, []).append(i)
        unpaired = [
            i for i in frac if not [j for j in index.get(tuple(-x for x in keys[i]), []) if j != i]
        ]
    return ScreenResult(
        k_y=2 * _dot(y, y),
        anomaly=_dot(y, trace),
        fractional=Counter(abs(_charge(states[i], y, weak)) for i in frac),
        unpaired=Counter(_charge(states[i], y, weak) for i in unpaired),
    )
