"""One cycle on the four marked planes. Exact checks for R8394."""

from collections import Counter

from sympy import Matrix, diag, eye

from .four_bridge import PLANE, D, E, T, W, Y, glue, label, roots

C = Matrix.hstack(E[1], E[2], E[0], D)
OTHER = T**2 * (eye(4) - 2 * D * D.T) * W
PERM = (0, 2, 3, 1, 4, 5)
BLOCKS = (C, C, C, C, C * T, C * T**2)
TURN = diag(*BLOCKS)[:, [4 * i + j for i in PERM for j in range(4)]]
Z = Matrix.zeros(4, 1)
SHIFT = Matrix.vstack(OTHER, W, W, W, Z, Z)
K = Matrix.vstack(PLANE, Matrix.zeros(20, 2))


def fixed_code():
    reps = [Z, D, T**2 * D, T * D]
    maps = [[label(op * x) for x in reps] for op in BLOCKS]
    return {word: tuple(maps[j][word[i]] for j, i in enumerate(PERM)) for word in glue()}


def currents(power):
    """Count surviving three-site root orbits by their initial axial projection."""
    result = Counter()
    for r in roots():
        if (3 * power * W.dot(r)).is_integer:
            result[abs(Y.dot(r))] += 1
    return result
