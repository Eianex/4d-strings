"""Order-two gluing of the wall group to the g-fixed lattice."""

from collections import deque

from sympy import GF, Matrix, eye, zeros
from sympy.polys.matrices import DomainMatrix

from .mixed_six_cusp_glue import restriction
from .mixed_six_modules import fixed_lattice
from .mixed_six_reflectors import embedded_wall_normals, reflection_matrix
from .z6ii_chirality import _reduced


def over_two(a):
    return DomainMatrix.from_Matrix(a).convert_to(GF(2))


def fixed_triangles(lattice, gram):
    """Reduce the fixed positive lattice, checking the three scaled A2 factors."""
    basis, reduced = _reduced(lattice * gram * lattice.T)
    for i in range(6):
        for j in range(6):
            if i == j:
                valid = reduced[i, j] == 4
            elif i // 2 == j // 2:
                valid = abs(reduced[i, j]) == 2
            else:
                valid = reduced[i, j] == 0
            if not valid:
                raise ValueError("the fixed lattice did not reduce to three A2(2) factors")
    return basis * lattice


def gluing_map_two(action, fixed, odd):
    """Map the order-two discriminant coordinates of L1 to those of L2."""
    square_fixed = fixed_lattice(action**2)
    unit = eye(action.rows)

    def coordinates(ambient, basis):
        x = ambient * basis.T * (basis * basis.T).inv()
        if x * basis != ambient or not all(a.is_integer for a in x):
            raise ValueError("2 times the projection must be integral")
        return over_two(x)

    a = coordinates(square_fixed * (unit + action), fixed)
    b = coordinates(square_fixed * (unit - action), odd)
    indices = a.transpose().rref()[1]
    aa = a.extract(list(indices), list(range(fixed.rows)))
    bb = b.extract(list(indices), list(range(odd.rows)))
    change = aa.inv() * bb
    if a * change != b or change.rank() != odd.rows:
        raise ValueError("this pair does not have a full graph of gluing")
    return change


def wall_actions_on_fixed_disc(model, fixed, odd):
    """Transport the reflection generators across the order-two gluing graph."""
    action, gram = model.action_in_basis(), model.gram
    change = gluing_map_two(action, fixed, odd)
    inverse = change.inv()
    v = embedded_wall_normals(model)
    return tuple(
        change * over_two(restriction(odd, reflection_matrix(v[i, :], gram))) * inverse
        for i in range(v.rows)
    )


def generated_group(generators):
    """Small finite matrix group, keyed by its entries."""
    unit = over_two(eye(generators[0].shape[0]))
    todo = deque([unit])
    group = {tuple(unit.to_Matrix()): unit}
    while todo:
        a = todo.popleft()
        for b in generators:
            ab = a * b
            key = tuple(ab.to_Matrix())
            if key not in group:
                group[key] = ab
                todo.append(ab)
    return group


def triangle_permutation(a):
    """Permutation of the three 2D charge factors, or None if they mix."""
    result = []
    m = Matrix(a.to_Matrix())
    for i in range(0, 6, 2):
        support = [j // 2 for j in range(6) if m[i : i + 2, j] != zeros(2, 1)]
        if len(set(support)) != 1:
            return None
        result.append(support[0])
    if len(set(result)) != 3:
        return None
    return tuple(result)
