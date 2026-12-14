"""The nonstandard S3 × C3 embedding using opposite E8 factors for S and Z."""

from collections import Counter
from functools import cache

from .cubic_mirror import Holonomy
from .heterotic_mirror import CartanShift, _dot, _projection_traces

REFLECTION_ROOT = (1, -1, 0, 0, 0, 0, 0, 0)
ABELIAN_GENERATOR = (1, 1, 2, 0, 0, 0, 0, 0)
ORDER_TWO_SHIFT = (3, 0, 3, 0, 0, 0, 0, 0)
ORDER_SIX_SECOND_SHIFT = (-2, -2, 4, 0, 0, 0, 0, 0)

E6_SIMPLE_SECOND_DOUBLED = (
    (0, 0, 0, 2, -2, 0, 0, 0),
    (0, 0, 0, 0, 2, -2, 0, 0),
    (0, 0, 0, 0, 0, 2, -2, 0),
    (0, 0, 0, 0, 0, 0, 2, -2),
    (0, 0, 0, 0, 0, 0, 2, 2),
    (-1, -1, -1, -1, -1, -1, -1, -1),
)
# An even sign flip taking the hidden E6 into the subalgebra orthogonal to R and Q.
E6_SIMPLE_FIRST_DOUBLED = tuple(
    tuple(-r if i in (2, 7) else r for i, r in enumerate(root))
    for root in E6_SIMPLE_SECOND_DOUBLED
)
E6_CARTAN = tuple(
    tuple(_dot(a, b) // 4 for b in E6_SIMPLE_SECOND_DOUBLED) for a in E6_SIMPLE_SECOND_DOUBLED
)

# Mutually orthogonal A2 root pairs, doubled. The sum of their first roots is C.
COXETER_ROOTS_DOUBLED = (
    ((-2, -2, 0, 0, 0, 0, 0, 0), (0, 2, 0, 0, -2, 0, 0, 0)),
    ((0, 0, 2, -2, 0, 0, 0, 0), (-1, 1, -1, 1, 1, -1, -1, 1)),
    ((0, 0, 2, 2, 0, 0, 0, 0), (-1, 1, -1, -1, 1, 1, 1, -1)),
)


def _shift(element: Holonomy, cyclic: bool) -> CartanShift:
    """Common gauge and tangent Cartans for the commuting pair being traced."""
    if cyclic:
        # g = Z²S. This applies to its conjugates, which agree on the measured charges.
        power = (3 * element.exchange + 2 * element.third) % 6
        return CartanShift(
            (-2 * power, power, power),
            tuple(power * a for a in ORDER_TWO_SHIFT),
            tuple(power * a for a in ORDER_SIX_SECOND_SHIFT),
        )
    # Z^b R^a with a,b in {-1,0,1}. Matching tangent and gauge Gram forms.
    a = (element.first - element.third + 1) % 3 - 1
    b = (element.third + 1) % 3 - 1
    return CartanShift(
        (2 * (a + b), 2 * (-a + b), -4 * b),
        tuple(2 * a * r for r in REFLECTION_ROOT),
        tuple(-b * r for r in ORDER_SIX_SECOND_SHIFT),
    )


def _charge(
    first: tuple[int, ...], second: tuple[int, ...],
) -> tuple[tuple[tuple[int, ...], ...], int] | None:
    e6_first = tuple(_dot(first, root) // 12 for root in E6_SIMPLE_FIRST_DOUBLED)
    e6_second = tuple(_dot(second, root) // 12 for root in E6_SIMPLE_SECOND_DOUBLED)
    a2 = ((second[0] - second[1]) // 6, (second[1] - second[2]) // 6)
    q = _dot(first, ABELIAN_GENERATOR)
    return ((e6_first, e6_second, a2), q) if q or any(e6_first + e6_second + a2) else None


@cache
def projected_weights(spatial: Holonomy) -> Counter[tuple[tuple[tuple[int, ...], ...], int]]:
    """Project nonzero gauge weights. The U(1) charge is in sixths."""
    return _projection_traces(spatial, _shift, _charge)
