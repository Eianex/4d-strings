"""Exact order-three momentum rays in the g-equivariant Narain family."""

from sympy import Matrix, eye

from .mixed_six_neutral import GRAM3, SHIFT3, pure_left_action, shifted_shell


def odd_momentum_lines(signs):
    """The g-odd part of each massless pair, up to its overall sign."""
    odd = (eye(10) - pure_left_action()) / 2
    reps = set()
    for p, _ in shifted_shell(signs):
        v = tuple(Matrix([p]) * odd)
        reps.add(min(v, tuple(-x for x in v)))
    return tuple(sorted(reps))


def gram_components(gram):
    """Orthogonal groups of row indices for a symmetric Gram matrix."""
    remaining = set(range(gram.rows))
    result = []
    while remaining:
        group = {min(remaining)}
        while (new := {i for i in remaining if any(gram[i, j] for j in group)}) != group:
            group = new
        remaining -= group
        result.append(tuple(sorted(group)))
    return tuple(result)


def shared_odd_configuration():
    """The common rays and their orthogonal components in the eight cosets."""
    configs = {odd_momentum_lines(signs) for signs in SHIFT3}
    (rows,) = configs
    v = Matrix(rows)
    return rows, gram_components(v * Matrix(GRAM3) * v.T)
