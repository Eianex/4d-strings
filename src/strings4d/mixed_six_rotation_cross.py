"""Crossed torus orbits and the affine character on the even Heisenberg factor."""

from itertools import product

from sympy import Matrix, eye

from .leech import _int_row_reduce
from .mixed_six_modules import fixed_lattice, kernel_rows
from .mixed_six_phase import sign_cocycle
from .mixed_six_translations import rank_mod_three


def rotation_torus_orbits():
    """Orbits on ordered twist pairs in C6 x C3, with no phase assumptions."""
    pending = set(product(range(6), range(3), range(6), range(3)))
    while pending:
        seed = min(pending)
        todo = [seed]
        orbit = {seed}
        while todo:
            a, b, c, d = todo.pop()
            for pair in ((c, d, -a % 6, -b % 3), (a, b, (c + a) % 6, (d + b) % 3)):
                if pair not in orbit:
                    orbit.add(pair)
                    todo.append(pair)
        pending.difference_update(orbit)
        yield orbit


def even_label_representatives(gram, twist, g):
    """Integral g^3-fixed representatives for the even part of the mixed quotient."""
    fixed = fixed_lattice(twist)
    moving = kernel_rows(gram * fixed.T)
    coordinate = moving.T * (moving * moving.T).inv()
    relations = (eye(g.rows) - twist) * coordinate
    reps = kernel_rows(moving * (g**3 - eye(g.rows))) * moving
    even_rank = rank_mod_three(Matrix.vstack(relations, reps * coordinate))
    if even_rank - rank_mod_three(relations) != 2:
        raise ValueError("the even representatives do not span the expected two labels")
    return reps


def order_three_cross_character(gram, twist, insert, phase_twist, phase_insert, rows):
    """Crossed conjugation exponents at p=0, for insert-fixed quotient labels.

    Vertex phases are in turns, with Y(e_x) carried to
    exp(2 pi i phase(x)) Y(e_{x insert}). The fibre uses the usual twisted
    torus vertex algebra; this does not compute the vacuum scalar.
    """
    unit = eye(twist.rows)
    if twist**3 != unit or insert * twist != twist * insert:
        raise ValueError("wrong twist order or noncommuting insertion")
    second = twist**2
    proj = (unit + twist + second) / 3
    if any(rows * proj):
        raise ValueError("not a moving-lattice label")
    diff = unit - twist
    reduced, change, rank = _int_row_reduce(diff.tolist())
    image = Matrix(reduced)[:rank, :]
    section = image.T * (image * image.T).inv() * Matrix(change)[:rank, :]

    # B^{-1} uses arguments +pi/6 and -pi/6 for the two nontrivial
    # order-three roots; antiholomorphic contributions are conjugated.
    cocycle = sign_cocycle(gram) / 2 + (twist - second) * gram / 12

    def phase(x, xp, y):
        ym = y * (unit - proj)
        return (
            phase_insert(x)
            + (y * twist * cocycle * xp.T - y * cocycle * x.T)[0]
            + phase_twist(y)
            + (ym * gram * ym.T)[0] / 2
        ) % 1

    fixed = fixed_lattice(twist)
    if any(phase_twist(fixed.row(i)) % 1 for i in range(fixed.rows)):
        # p=0 would not give the assumed representation in this case.
        raise ValueError("the fixed-lattice phase must be trivial for p=0")
    result = []
    for i in range(rows.rows):
        x = rows.row(i)
        xp = x * insert
        y = (xp - x) * section
        if y * diff != xp - x or any(not v.is_integer for v in y):
            raise ValueError("the insertion moves this quotient label")
        result.append(phase(x, xp, y))
    return tuple(result)
