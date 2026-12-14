"""Common-point orbits for the Wilson-trivial cover of the 6–3–2 channel."""

from sympy import eye

from .mixed_six_cusp_glue import TorsionLabels
from .mixed_six_wilson import fusion_label_pairs


def origin_deck_labels(rotation, positions):
    """The three twist labels at each cover preimage of the downstairs origin."""
    unit = eye(rotation.rows)
    parts = [TorsionLabels(rotation**k) for k in (1, 2, 3)]
    result = []
    for t in positions:
        if not all(x.is_integer for x in t * (unit - rotation)):
            raise ValueError("the preimage is not fixed by the primitive rotation")
        result.append(tuple(g.label(t * (unit - rotation**k)) for k, g in enumerate(parts, 1)))
    return tuple(result)


def deck_pair_support(rotation, labels):
    """Which order-six and order-two orbit vectors can couple to the shared g² label."""
    if len({c[1] for c in labels}) != 1:
        raise ValueError("the order-three component must be deck invariant")
    fusion = fusion_label_pairs(rotation)
    return tuple(tuple(fusion[left[1], right[2]] == left[0] for right in labels) for left in labels)
