"""Integer anomaly traces of the third-torus rotation in the Wilson mirror."""

from collections import Counter
from functools import cache
from itertools import product
from typing import NamedTuple

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from .cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY
from .heterotic_mirror_cubic_selection import _projected_scalars
from .heterotic_mirror_hypercharge import (
    MIXED_DFLAT_FRAME,
    MIXED_HYPERCHARGE,
    standard_model_weight,
)
from .heterotic_mirror_marked_masses import _third_scalar_momentum
from .heterotic_mirror_mass_blocks import rotation_gauge_weight, sixth_rotation_weights
from .heterotic_mirror_wilson import WilsonWeight, projected_wilson_weights


class RotationTrace(NamedTuple):
    geometric: int
    gauge_compensation: int


_DUAL_COXETER = {"colour": 3, "left": 3, "right": 3, "spectator": 3, "hidden": 12}
_GAUGE_DIMENSION = 4 * 8 + 78 + 1


def _twisted_chiral_weights():
    for spatial, translation, phase in product(CLASS_REPRESENTATIVES[1:], range(3), range(6)):
        fermion_phase = 6 * phase - _third_scalar_momentum(spatial) + 3
        for weight, multiplicity in sixth_rotation_weights(spatial, translation, phase).items():
            yield weight, multiplicity, fermion_phase


def rotation_instanton_charges() -> dict[str, int]:
    """Rotation of the fermion measure in one embedded unit instanton."""
    traces = rotation_matter_traces()
    return {name: (traces[name].geometric - traces[name].gauge_compensation) // 2 - 6 * coxeter
            for name, coxeter in _DUAL_COXETER.items()}


def rotation_gravitational_charge() -> int:
    """Coefficient of the ordinary spin-1/2 index, including supergravity."""
    trace = rotation_matter_traces()["gravity"]
    dilatino = 3
    gravitino = -3 * -21
    return trace.geometric - trace.gauge_compensation - 3 * _GAUGE_DIMENSION + dilatino + gravitino


def rotation_spin_anomaly_sums() -> tuple[int, int]:
    """Linear and cubic geometric charge traces with the spin-3/2 index."""
    spectrum: Counter[int] = Counter()
    for _, multiplicity, charge in _twisted_chiral_weights():
        spectrum[charge] += multiplicity
    spectrum[3] += 1 + sum(_projected_scalars(IDENTITY, 0).values())
    spectrum[-3] += _GAUGE_DIMENSION
    return _spin_anomaly_sums(spectrum, -3)


def _spin_anomaly_sums(spectrum: Counter[int], gravitino: int) -> tuple[int, int]:
    # A chiral vector-spinor minus its spinor ghost has index factors
    # -21 and 3 for the linear and cubic anomaly terms, respectively.
    linear = sum(count * charge for charge, count in spectrum.items()) - 21 * gravitino
    cubic = sum(count * charge**3 for charge, count in spectrum.items()) + 3 * gravitino**3
    return linear, cubic


@cache
def rotation_matter_traces() -> dict[str, RotationTrace]:
    """Fermion traces before reducing phases modulo 36.

    A simple factor uses the square of a long coroot weight, giving
    twice a unit instanton's index. Y is counted in sixths and T in
    the lattice units of WilsonWeight. The gravitational trace counts
    chiral fermions; gauginos, the dilaton and gravity are added separately.
    """
    geometric: Counter[str] = Counter()
    compensation: Counter[str] = Counter()
    for weight, multiplicity, fermion_phase in _twisted_chiral_weights():
        colour, left, right, spectator = MIXED_DFLAT_FRAME.orient(weight.visible)
        _, y = standard_model_weight(weight, MIXED_DFLAT_FRAME, MIXED_HYPERCHARGE)
        t = weight.abelian
        gauge_weight = rotation_gauge_weight(left, right, spectator)
        traces = {
            "colour": colour[0] ** 2,
            "left": left[0] ** 2,
            "right": right[0] ** 2,
            "spectator": spectator[0] ** 2,
            "hidden": weight.hidden[0] ** 2,
            "Y²": y ** 2,
            "YT": y * t,
            "T²": t ** 2,
            "gravity": 1,
        }
        for name, trace_weight in traces.items():
            geometric[name] += fermion_phase * multiplicity * trace_weight
            compensation[name] += gauge_weight * multiplicity * trace_weight
    # The untwisted chiral fields are neutral geometric moduli of scalar phase zero.
    geometric["gravity"] += 3 * sum(_projected_scalars(IDENTITY, 0).values())
    return {name: RotationTrace(trace, compensation[name]) for name, trace in geometric.items()}


def _charge_vector(weight: WilsonWeight) -> tuple[int, ...]:
    visible = MIXED_DFLAT_FRAME.orient(weight.visible)
    return (*weight.hidden, *(q for factor in visible for q in factor), weight.abelian)


def parity_rotation_compensation(weight: WilsonWeight) -> int:
    """Cartan charge for the representative whose sixth power is fermion parity."""
    colour, left, _, spectator = MIXED_DFLAT_FRAME.orient(weight.visible)
    return 2 * (colour[0] - colour[1] - left[0] - 2 * left[1]
                - spectator[0] - 2 * spectator[1]) + weight.abelian


def parity_rotation_spin_anomaly_sums() -> tuple[int, int]:
    """Geometric rotation with Cartan compensation and odd charges in twelfths."""
    spectrum: Counter[int] = Counter()
    for weight, multiplicity, charge in _twisted_chiral_weights():
        spectrum[(charge - parity_rotation_compensation(weight)) // 3] += multiplicity
    for weight, multiplicity in projected_wilson_weights(IDENTITY, 0).items():
        spectrum[(-3 - parity_rotation_compensation(weight)) // 3] += multiplicity
    spectrum[-1] += 15  # Neutral Cartan gauginos.
    spectrum[1] += 1 + sum(_projected_scalars(IDENTITY, 0).values())
    return _spin_anomaly_sums(spectrum, -1)


def rotation_squared_gauge_trace() -> tuple[int, ...]:
    """Mixed trace of two geometric rotation charges and one gauge weight."""
    rank = 6 + 4 * 2 + 1
    vector = [0] * rank
    for weight, multiplicity, charge in _twisted_chiral_weights():
        # Adjoint weights cancel in pairs and the neutral fermions give zero.
        for index, electric in enumerate(_charge_vector(weight)):
            vector[index] += multiplicity * charge**2 * electric
    return tuple(vector)


def cocharacter_anomaly_forms() -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    """Massless electric basis and both traces on its maximal dual lattice.

    The electric basis consists of columns, including the gauge roots.
    A cocharacter of the full group must pair integrally with these weights
    even if massive states further restrict the admissible cocharacters.
    """
    geometric: Counter[tuple[int, ...]] = Counter()
    for weight, multiplicity, fermion_phase in _twisted_chiral_weights():
        geometric[_charge_vector(weight)] += multiplicity * fermion_phase
    for weight, multiplicity in projected_wilson_weights(IDENTITY, 0).items():
        geometric[_charge_vector(weight)] -= 3 * multiplicity

    compensation: Counter[tuple[int, ...]] = Counter()
    for weight, multiplicity, _ in _twisted_chiral_weights():
        _, left, right, spectator = MIXED_DFLAT_FRAME.orient(weight.visible)
        compensation[_charge_vector(weight)] += multiplicity * rotation_gauge_weight(
            left, right, spectator,
        )
    # The gauge-compensator trace of the adjoint vanishes by root pairing.
    vectors = sp.Matrix(list(geometric)).T
    basis = hermite_normal_form(vectors)
    pairings = basis.inv() * vectors
    geom_form = pairings * sp.diag(*(geometric[v] for v in geometric)) * pairings.T
    gauge_form = pairings * sp.diag(*(compensation[v] for v in geometric)) * pairings.T
    return basis, geom_form, gauge_form
