"""One-loop modular certificate for the Niemeier A1^24 heterotic Z6-II orbifold.

The two spacetime bosons are suppressed, as in z6ii_g3. The trace Z(0,k) is
a shifted Siegel–Narain theta series on the fixed lattice times oscillator
products. Its inverse S transform uses the dual lattice, with left shift -k h.
See notes/niemeier-z6ii-torus.md for the trace and the lift conventions.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import product

import sympy as sp

from strings4d.leech_orbifold import upper_decomp
from strings4d.leech_plane import GluedModel
from strings4d.z6ii_chirality import invariant_basis, shifted_vectors
from strings4d.z6ii_g3 import TWIST as RIGHT_TWIST

Matrix = tuple[int, int, int, int]
IDENTITY = (1, 0, 0, 1)
S = (0, -1, 1, 0)
T = (1, 1, 0, 1)
FRAME_SHAPES = {
    1: ({2: 2, 3: 2, 6: 2}, {1: -2, 2: 1, 6: 1}),
    2: ({1: 4, 3: 6}, {3: 2}),
    3: ({1: 6, 2: 8}, {1: -2, 2: 4}),
}
# The two GSO classes in the D4* right-fermion momentum lattice.
RIGHT_CLASSES = ((1, 0, 0, 0), (Fraction(1, 2),) * 4)


@dataclass(frozen=True)
class FixedLatticeTrace:
    """Trace with time insertion g^power and identity spatial holonomy."""

    model: GluedModel
    power: int
    basis: sp.Matrix
    gram: sp.Matrix

    @classmethod
    def from_model(cls, model: GluedModel, power: int) -> FixedLatticeTrace:
        if power not in FRAME_SHAPES:
            raise ValueError(f"No seed trace for power {power}")
        basis, gram = invariant_basis(model, power)
        return cls(model, power, basis, gram)

    @property
    def frame_shapes(self) -> tuple[dict[int, int], dict[int, int]]:
        return FRAME_SHAPES[self.power]

    @property
    def poisson_multiplicity(self) -> sp.Expr:
        """Eta rescalings divided by the fixed-lattice covolume."""
        eta_scale_squared = sp.prod(
            sp.Integer(length) ** multiplicity
            for shape in self.frame_shapes
            for length, multiplicity in shape.items()
        )
        return sp.sqrt(eta_scale_squared / abs(self.gram.det()))

    def left_massless_ramond_coefficients(self, shift: tuple[int, ...]) -> dict[tuple, int]:
        """Inverse S coefficients by left charge, per massless Ramond H-momentum.

        The Ramond ground energy uses the full right excitation budget, so
        right lattice momentum is zero. Enumerate with the positive definite
        majorant of the full dual lattice, then enforce that condition exactly.
        """
        left_shape, _ = self.frame_shapes
        eta_energy = _eta_offset(left_shape, S, 6 // self.power)
        massless_norm = 2 * (eta_energy + Fraction(1, 12))
        fixed_basis, _ = invariant_basis(self.model, 1)
        shift_vector = -self.power * sp.Matrix([shift]) * fixed_basis / 6
        dual_basis = self.gram.inv() * self.basis
        majorant = sp.diag(sp.eye(24) / 8, self.model.gn)
        majorant_gram = dual_basis * majorant * dual_basis.T
        center = shift_vector * self.model.form * self.basis.T
        charge_map = dual_basis * self.model.form * fixed_basis.T

        fractional_modes = sum(
            multiplicity
            for length, multiplicity in left_shape.items()
            if (massless_norm * length / 2).denominator == 1
        )
        multiplicity = int(self.poisson_multiplicity)
        coefficients: dict[tuple, int] = {}
        for coordinates, norm in shifted_vectors(majorant_gram, center, massless_norm):
            if norm not in (0, massless_norm):
                continue
            if any(coordinates * dual_basis[:, 24:]):
                continue
            charge = tuple(coordinates * charge_map)
            count = multiplicity if norm else multiplicity * fractional_modes
            if count:
                coefficients[charge] = coefficients.get(charge, 0) + count
        return coefficients


def multiply(x: Matrix, y: Matrix) -> Matrix:
    a, b, c, d = x
    e, f, g, h = y
    return a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h


def inverse(x: Matrix) -> Matrix:
    a, b, c, d = x
    return d, -b, -c, a


def trace_representatives() -> dict[tuple[int, int], tuple[int, Matrix]]:
    """Express each holonomy pair as (0, power) times a modular matrix."""
    representatives = {
        (0, power): (power, IDENTITY) for power in (0, *FRAME_SHAPES)
    }
    queue = list(representatives)
    for pair in queue:
        power, matrix = representatives[pair]
        for generator in (S, T):
            image = multiply(matrix, generator)
            label = (power * image[2] % 6, power * image[3] % 6)
            if label not in representatives:
                representatives[label] = power, image
                queue.append(label)
    return representatives


def cusp_representatives(order: int) -> tuple[tuple[Matrix, int], ...]:
    """Matrices carrying infinity to the cusps, with their widths."""
    cusps = ((IDENTITY, 1), (S, order))
    if order == 6:
        return (*cusps, ((1, 0, 2, 1), 3), ((1, 0, 3, 1), 2))
    if order in (2, 3):
        return cusps
    raise ValueError(f"Unsupported order {order}")


def _eta_offset(shape: dict[int, int], matrix: Matrix, width: int) -> Fraction:
    """Ground exponent of the eta product before inversion."""
    result = Fraction(0)
    for length, multiplicity in shape.items():
        a, _, d = upper_decomp(length, matrix)
        if width * a % d:
            raise ValueError("Oscillator frequencies are incompatible with the cusp width")
        result += Fraction(a * multiplicity, 24 * d)
    return result


def _discriminant(gram: sp.Matrix) -> tuple[set[tuple[int, ...]], int]:
    """Representatives in lattice basis coordinates, with a common denominator."""
    dual = gram.inv()
    denominator = int(sp.ilcm(*[x.q for x in dual]))
    classes = {(0,) * gram.rows}
    for generator in dual.tolist():
        step = tuple(int(a * denominator) % denominator for a in generator)
        subgroup = classes.copy()
        point = step
        while point not in subgroup:
            classes.update(
                tuple((a + b) % denominator for a, b in zip(x, point, strict=True))
                for x in subgroup
            )
            point = tuple((a + b) % denominator for a, b in zip(point, step, strict=True))
    return classes, denominator


def cusp_spin_phases(
    trace: FixedLatticeTrace, matrix: Matrix, width: int
) -> tuple[int, set[Fraction]]:
    """Number of supported discriminant classes and exact width times spin mod one.

    It suffices to set the gauge shift h to zero. A shift with 6h in Gamma^g
    and 6 h^2/2 integral changes these phases only by integers.
    """
    c = matrix[2]
    classes, denominator = _discriminant(trace.gram)
    gram = [[int(a) for a in row] for row in trace.gram.tolist()]

    def bilinear(x, y):
        numerator = sum(
            a * gram[i][j] * b
            for i, a in enumerate(x) if a
            for j, b in enumerate(y) if b
        )
        return Fraction(numerator, denominator**2)

    if c == 0:
        classes = {(0,) * trace.gram.rows}
    elif c != 1:
        kernel = [
            (r, c * bilinear(r, r) / 2)
            for r in classes if all(c * a % denominator == 0 for a in r)
        ]
        classes = {
            x for x in classes
            if all((q + bilinear(r, x)) % 1 == 0 for r, q in kernel)
        }

    left_shape, right_shape = trace.frame_shapes
    left_offset = _eta_offset(left_shape, matrix, width)
    right_offset = _eta_offset(right_shape, matrix, width) + Fraction(1, 6)
    right_norms = {
        sum(
            (q + c * trace.power * v) ** 2 for q, v in zip(charge, RIGHT_TWIST, strict=True)
        ) / 2
        for charge in RIGHT_CLASSES
    }
    left_norms = {bilinear(x, x) / 2 % 1 for x in classes}
    phases = {
        width * (q_left - q_right - left_offset + right_offset) % 1
        for q_left, q_right in product(left_norms, right_norms)
    }
    return len(classes), phases
