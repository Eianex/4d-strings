"""Frame 6A and the right Z6-II twist on the Niemeier lattice N(A5^4 D4).

Left vectors use 24 simple-root coordinates. Cartesian cycle spectra use doubled
sixths: a coordinate written n is a shift by n/12.
"""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import inf, isqrt

import numpy as np
import sympy as sp

from .leech import _int_row_reduce
from .leech_plane import D4_BASIS, GluedModel, find_anti_isometry, right_lattice

A5_BASIS = sp.eye(6)[:5, :] - sp.eye(6)[1:, :]
A5_FORM = A5_BASIS * A5_BASIS.T
LEFT_FORM = sp.diag(*([A5_FORM] * 4), D4_BASIS * D4_BASIS.T)

# Four Z/6 coordinates, followed by two Z/2 coordinates (D4 vector and spinor).
GLUE_GENERATORS = (
    (3, 3, 0, 0, 1, 0),
    (3, 0, 3, 0, 0, 1),
    (3, 3, 3, 3, 0, 0),
    (2, 2, 2, 0, 0, 0),
    (0, 2, 4, 2, 0, 0),
)
POSITIVE_CYCLES = {1: (1,), 2: (1, 2), 3: (1, 3), 6: (1, 2, 3, 6)}
NEGATIVE_CYCLES = {1: (2,), 3: (2, 6)}
SIX_A_PROFILE = {1: 8, 2: 4, 3: 4, 6: 2}

SIX_CYCLE_SHIFT = (1, 3, 5, -5, -3, -1)
COLOUR_SHIFT = (1, 5, -3, 1, -5, 1)
DIAGONAL_CYCLES = ((6,), (6,), (3, 1, 1, 1), (3, 1, 1, 1))
COLOUR_CYCLES = ((6,), (6,), (3, 2, 1), (3, 2, 1))


@cache
def glue_code() -> frozenset[tuple[int, ...]]:
    """Subgroup of the discriminant group used for the Niemeier lattice."""
    moduli = (6, 6, 6, 6, 2, 2)
    return frozenset(
        tuple(
            sum(a * b for a, b in zip(coef, column, strict=True)) % modulus
            for column, modulus in zip(zip(*GLUE_GENERATORS, strict=True), moduli, strict=True)
        )
        for coef in product(range(2), range(2), range(2), range(3), range(3))
    )


def glue_minimum(word: tuple[int, ...]) -> sp.Rational:
    """Minimum squared norm in the root-lattice coset indexed by a glue word."""
    return sum(sp.Rational(a * (6 - a), 6) for a in word[:4]) + int(any(word[4:]))


def _row_lattice(generators: sp.Matrix) -> sp.Matrix:
    denominator = sp.ilcm(*(v.q for v in generators))
    integral = np.array((denominator * generators).tolist(), dtype=object)
    h, _, rank = _int_row_reduce(integral)
    return sp.Matrix(h[:rank]) / denominator


@cache
def niemeier_basis() -> sp.Matrix:
    omega = A5_FORM.inv().row(0)
    d4_vector = sp.Matrix([[1, 0, 0, 0]]) * D4_BASIS.inv()
    d4_spinor = sp.ones(1, 4) * D4_BASIS.inv() / 2
    glue = [
        [v for a in word[:4] for v in a * omega]
        + list(word[4] * d4_vector + word[5] * d4_spinor)
        for word in GLUE_GENERATORS
    ]
    return _row_lattice(sp.eye(24).col_join(sp.Matrix(glue)))


def _cycle_partitions(options, length: int, size):
    for count in range(1, length + 1):
        for cycles in combinations_with_replacement(options, count):
            if sum(map(size, cycles)) == length:
                yield cycles


def _profile(a5_cycles, d4_cycles) -> Counter[int]:
    factors = Counter({1: -4})
    for cycles in a5_cycles:
        for length in cycles:
            factors.update(POSITIVE_CYCLES[length])
    for length, sign in d4_cycles:
        factors.update((POSITIVE_CYCLES if sign == 1 else NEGATIVE_CYCLES)[length])
    return factors


def frame_profiles() -> tuple:
    """Signed cycle profiles with the four A5 blocks listed without regard to order."""
    a5 = tuple(_cycle_partitions(tuple(POSITIVE_CYCLES), 6, lambda n: n))
    options = tuple((n, 1) for n in (1, 2, 3)) + tuple((n, -1) for n in NEGATIVE_CYCLES)
    d4 = tuple(
        cycles
        for cycles in _cycle_partitions(options, 4, lambda c: c[0])
        if sum(sign == -1 for _, sign in cycles) % 2 == 0
    )
    return tuple(
        (left, right)
        for left, right in product(combinations_with_replacement(a5, 4), d4)
        if _profile(left, right) == SIX_A_PROFILE
    )


def block_action(a5_cycles: tuple, d4_cycles: tuple = ((1, 1),) * 4) -> sp.Matrix:
    """Row action on the four A5 blocks and the signed D4 coordinate cycles."""
    def cycle_matrix(cycles):
        matrix = sp.zeros(sum(length for length, _ in cycles))
        start = 0
        for length, sign in cycles:
            for i in range(length - 1):
                matrix[start + i, start + i + 1] = 1
            matrix[start + length - 1, start] = sign
            start += length
        return matrix

    blocks = [
        A5_BASIS * cycle_matrix(tuple((n, 1) for n in cycles)) * A5_BASIS.T * A5_FORM.inv()
        for cycles in a5_cycles
    ]
    return sp.diag(*blocks, D4_BASIS * cycle_matrix(d4_cycles) * D4_BASIS.inv())


def diagonal_plane() -> sp.Matrix:
    """Diagonal A2 in the three stationary coordinates of the last two A5 copies."""
    return sp.Matrix([[int(j in (13, 18)) for j in range(24)],
                      [int(j in (14, 19)) for j in range(24)]])


def d4_plane() -> sp.Matrix:
    """A2(2) spanned by 2e1 and -e1+e2+e3+e4 in D4."""
    return sp.zeros(2, 20).row_join(sp.Matrix([[2, 0, 0, 0], [-1, 1, 1, 1]]) * D4_BASIS.inv())


class GluedA5D4(GluedModel):
    """The Narain lattice formed with a fixed plane of N(A5^4 D4)."""

    def __init__(self, plane: sp.Matrix, left_action: sp.Matrix):
        if plane * left_action != plane:
            raise ValueError("the left action does not fix the spacetime plane")
        self.element = left_action
        self.ku, self.kw = plane.row(0), plane.row(1)
        self.gk = plane * LEFT_FORM * plane.T
        self.gn, self.theta = right_lattice()
        self.chi = find_anti_isometry(self.gk, self.gn)
        if self.chi is None:
            raise ValueError("the plane discriminant does not match the right lattice")
        left = niemeier_basis()
        pairings = left * LEFT_FORM * plane.T
        projected = left - pairings * self.gk.inv() * plane
        right = pairings * sp.Matrix.vstack(*self.chi)
        self.coords = _row_lattice(
            projected.row_join(right).col_join(sp.zeros(6, 24).row_join(sp.eye(6)))
        )
        self.form = sp.diag(LEFT_FORM, -self.gn)
        self.gram = self.coords * self.form * self.coords.T

    def action(self, k: int = 1) -> sp.Matrix:
        return sp.diag(self.element**k, self.theta**k)


def shift_vector(a5: tuple[tuple[int, ...], ...], d4: tuple[int, ...]) -> sp.Matrix:
    """Convert doubled sixths in Cartesian coordinates to the shift in root coordinates."""
    parts = [sp.Matrix([block]) * A5_BASIS.T * A5_FORM.inv() for block in a5]
    return sp.Matrix([[v for block in parts for v in block]
                      + list(sp.Matrix([d4]) * D4_BASIS.inv())]) / 12


def diagonal_example_shift():
    active = (0, 4, -4, 0, 0, 0)
    return shift_vector((SIX_CYCLE_SHIFT, SIX_CYCLE_SHIFT, active, active), (6, 0, 0, 0))


def colour_example_shift():
    return shift_vector((SIX_CYCLE_SHIFT, SIX_CYCLE_SHIFT, COLOUR_SHIFT, COLOUR_SHIFT),
                        (0, 4, -2, -2))


def pure_left_roots(plane) -> tuple[tuple[tuple[int, ...], int], ...]:
    """Pure-left roots orthogonal to the spacetime plane, with trivial orbit length."""
    out = []
    for start in range(0, 20, 5):
        for (i, j), sign in product(combinations(range(6), 2), (-1, 1)):
            root = tuple(sign if start + i <= k < start + j else 0 for k in range(24))
            if (sp.Matrix([root]) * LEFT_FORM * plane.T).is_zero_matrix:
                out.append((root, 1))
    for (i, j), signs in product(combinations(range(4), 2), product((-1, 1), repeat=2)):
        vector = sp.zeros(1, 4)
        vector[i], vector[j] = signs
        root = (0,) * 20 + tuple(vector * D4_BASIS.inv())
        if (sp.Matrix([root]) * LEFT_FORM * plane.T).is_zero_matrix:
            out.append((root, 1))
    return tuple(out)


# ------------------------------------------------------------------ a plane supported in D4

def _phase_spectra(cycles, fractional_part: int) -> tuple[tuple[int, ...], ...]:
    """Choose one eigenphase per cycle and impose determinant one, up to permutations."""
    spectra = set()
    for starts in product(*(range(6 // n) for n in cycles)):
        entries = sorted(
            (2 * (a + (6 // n) * i) + fractional_part) % 12
            for a, n in zip(starts, cycles, strict=True)
            for i in range(n)
        )
        turns, remainder = divmod(sum(entries), 12)
        if remainder == 0:
            spectra.add(tuple(sorted(v - 12 if i >= len(entries) - turns else v
                                     for i, v in enumerate(entries))))
    return tuple(sorted(spectra))


@cache
def _shell(shift: tuple[int, ...], offset: int) -> tuple[tuple[tuple[int, ...], int], ...]:
    """Doubled-sixth Cartesian momenta of squared norm ≤ 7/3 (scaled by 144)."""
    bound = 336
    radius = isqrt(bound)
    options = [range(-radius + (v + offset + radius) % 12, radius + 1, 12) for v in shift]
    out = []
    for vector in product(*options):
        norm = sum(x * x for x in vector)
        if sum(vector) == 0 and norm <= bound:
            out.append((vector, norm))
    return tuple(out)


@cache
def _minima(shift: tuple[int, ...], offsets: tuple[int, ...]) -> tuple:
    points = tuple(state for offset in offsets for state in _shell(shift, offset))
    blocks = tuple(
        tuple(i for i, v in enumerate(shift) if v % 12 == phase)
        for phase in range(12)
        if sum(v % 12 == phase for v in shift) >= 3
    )
    unrestricted = min(norm for _, norm in points)
    colour = min(
        (norm for p, norm in points
         if any(any(p[i] != p[block[0]] for i in block) for block in blocks)),
        default=inf,
    )
    return unrestricted, colour


def d4_plane_census() -> dict[tuple, Counter]:
    """For each profile fixing the D4 plane, count vacuum and colour minima.

    The colour bound includes every surviving block of three or more equal
    eigenphases. An infinite entry means no charged weight up to norm 7/3.
    Values are squared norms in units of 1/144, and the census is over phase
    spectra (it need not quotient by all isomorphisms of the glued lattice).
    """
    profiles = set()
    for left, right in frame_profiles():
        if all(sign == 1 for _, sign in right) and (1, 1) in right:
            residual = tuple(sorted(length for length, _ in right))
            i = residual.index(1)
            profiles.add((tuple(block for block in left if block != (6,)),
                          residual[:i] + residual[i + 1:]))
    labels = {(c[2], c[3]) for c in glue_code()}
    six_cycles = 2 * _minima(SIX_CYCLE_SHIFT, (0,))[0]
    out = {}
    for (a5_a, a5_b), d4 in sorted(profiles):
        counts = Counter()
        for first, second, right in product(
            _phase_spectra(a5_a, 1), _phase_spectra(a5_b, 1), _phase_spectra(d4, 0)
        ):
            norm = six_cycles + sum(x * x for x in (*first, *second, *right))
            if norm % 48:
                continue
            d_norm, d_colour = _minima(right, (0, 4, 8))
            best = best_colour = inf
            for i, j in labels:
                m1, c1 = _minima(first, (-2 * i,))
                m2, c2 = _minima(second, (-2 * j,))
                best = min(best, six_cycles + m1 + m2 + d_norm)
                best_colour = min(best_colour, six_cycles + min(
                    c1 + m2 + d_norm, m1 + c2 + d_norm, m1 + m2 + d_colour
                ))
            counts[best, best_colour] += 1
        out[(a5_a, a5_b, d4)] = counts
    return out


def colour_primitive_shell() -> tuple[tuple[tuple[int, ...], int], ...]:
    """All primitive momenta through p²=2 in the repaired colour example.

    Report the Cartesian vectors, with the D4 coordinate e1 omitted.
    Both A5 six-cycles are kept so this also distinguishes the U(1) charges.
    """
    out = []
    for word in glue_code():
        shells = [_shell(shift, -2 * label) for shift, label in zip(
            (SIX_CYCLE_SHIFT, SIX_CYCLE_SHIFT, COLOUR_SHIFT, COLOUR_SHIFT),
            word[:4], strict=True,
        )]
        shells.append(tuple(state for offset in (0, 4, 8) for state in _shell((4, -2, -2), offset)))
        # Restrict the product while joining shells so high-norm terms are never materialized.
        partial = [((), 0)]
        for shell in shells:
            partial = [(v + p, n + m) for v, n in partial for p, m in shell if n + m <= 288]
        out.extend(partial)
    return tuple(sorted(out))
