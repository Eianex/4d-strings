"""A holomorphic auxiliary model for the rootless primitive oscillator."""

from collections import Counter
from itertools import combinations, product

from sympy import Matrix, Rational, diag, eye

from .mixed_six_e8_cartan import conserving_triples, shifted_norm_shell
from .mixed_six_phase import _standard_correction, quadratic_sign, sign_cocycle


def auxiliary_e8():
    """Ambient E8 roots, simple basis, and the turn (-rho,rho) in that basis."""
    p = Matrix([[1, 1, 1, 1], [-1, -1, 1, -1]])
    spectator = Matrix([[1, -1, 0, 0], [0, 1, 0, -1]])
    joint = Matrix.vstack(p, spectator)
    rho = joint.inv() * diag(Matrix([[0, 1], [-1, -1]]), eye(2)) * joint
    roots = []
    for i, j in combinations(range(8), 2):
        for a, b in product((1, -1), repeat=2):
            x = [0] * 8
            x[i], x[j] = a, b
            roots.append(tuple(x))
    half = (Rational(1, 2), -Rational(1, 2))
    roots.extend(x for x in product(half, repeat=8) if int(sum(x)) % 2 == 0)
    # Strict chamber for both integer roots and spinors.
    v = tuple(3**k for k in range(8))
    pos = {r for r in roots if sum(x * y for x, y in zip(v, r, strict=True)) > 0}
    decomposable = {tuple(a + b for a, b in zip(x, y, strict=True)) for x in pos for y in pos}
    simple = Matrix(sorted(pos - decomposable))
    action = simple * diag(-rho, rho) * simple.inv()
    positive = tuple(Matrix([x]) * simple.inv() for x in pos)
    return p, spectator, simple, action, positive


def auxiliary_lift_traces(gram, action, positive):
    """Traces of a standard lift on weight-one currents for three powers."""
    cocycle = sign_cocycle(gram)
    raw = quadratic_sign(action * cocycle * action.T - cocycle)
    adjust = _standard_correction(action, raw)

    def lift(x, n):
        ph = 0
        for _ in range(n):
            ph += raw(x) / 2 + (x * adjust)[0]
            x = x * action
        return ph % 1

    assert not any(lift(eye(8).row(i), 6) for i in range(8))
    roots = positive + tuple(-x for x in positive)
    traces = []
    for n in (1, 2, 3):
        turn = action**n
        chars = Counter(lift(r, n) for r in roots if r * turn == r)
        assert not set(chars) - {0, Rational(1, 2)}
        traces.append(turn.trace() + chars[0] - chars[Rational(1, 2)])
    return tuple(traces)


def _alcove_labels(marks, budget):
    if not marks:
        yield ()
        return
    j, *tail = marks
    for a in range(int(budget // j) + 1):
        for rest in _alcove_labels(tail, budget - a * j):
            yield (a, *rest)


def matching_e8_shifts(gram, positive, traces):
    """Kac alcove representatives at denominator six matching all traces."""
    marks = tuple(max(positive, key=sum))
    assert all(x > 0 for x in marks)
    inverse = gram.inv()
    for labels in _alcove_labels(marks, 6):
        charges = [int((r * Matrix(labels))[0]) for r in positive]
        char = (2, 1, -1, -2, -1, 1)  # two times Re e(x/6)
        observed = tuple(8 + sum(char[k * a % 6] for a in charges) for k in (1, 2, 3))
        if observed == traces:
            yield labels, Matrix([labels]) * inverse / 6


def auxiliary_primitive_triples(gram, delta):
    """Neutral auxiliary vertices with the two other legs at their bottoms."""
    p = shifted_norm_shell(gram, delta, Rational(11, 18))
    q = shifted_norm_shell(gram, 2 * delta, Rational(4, 9))
    r = shifted_norm_shell(gram, 3 * delta, Rational(1, 2))
    excited = shifted_norm_shell(gram, delta, Rational(17, 18))
    return (p, q, r, excited), conserving_triples(p, q, r), conserving_triples(excited, q, r)


def discriminant_image(gram, action):
    """Image of 1-action on the finite discriminant group, in rational row coordinates."""
    gens = gram.inv() * (eye(gram.rows) - action)
    group = {(0,) * gram.rows}
    for row in gens.tolist():
        step = tuple(x % 1 for x in row)
        old = group.copy()
        while any(step) and step not in group:
            group.update(tuple((a + b) % 1 for a, b in zip(x, step, strict=True)) for x in old)
            step = tuple((a + b) % 1 for a, b in zip(step, row, strict=True))
    return group


def shortened_chiral_stabilizers(gram, action, blocks, binary_glue):
    """The actual positive lattice and three stabilizers in the shortened hexacode."""
    from .mixed_six_cusp_glue import restriction
    from .mixed_six_modules import kernel_rows

    positive = kernel_rows(gram * blocks[-1].T)
    block_rows = Matrix.vstack(*blocks[:-1])
    block_gram = block_rows * gram * block_rows.T
    block_action = restriction(block_rows, action)
    short = {v[:-2] for v in binary_glue if not any(v[-2:])}
    stabilizers = tuple(short & discriminant_image(block_gram, block_action**n) for n in (1, 2, 3))
    return positive, short, stabilizers
