"""Binary hexacode and ternary gluing in the rank-(18,2) mixed residual lattice."""

from itertools import product

from sympy import Matrix, diag, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form

from .mixed_six_cover import _integer_solution
from .mixed_six_cusp import root_rows, saturate
from .mixed_six_cusp_glue import restriction
from .mixed_six_modules import fixed_lattice, kernel_rows, projected_residues
from .mixed_six_phase import quadratic_sign, sign_cocycle
from .mixed_six_rotation import phase_character_six
from .z6ii_chirality import _reduced

SLICES = ((0, 4), (4, 8), (8, 12), (12, 16), (16, 18), (18, 20))


def _root_components(gram):
    roots = Matrix(root_rows(gram))
    pairs = roots * gram * roots.T
    todo, groups = set(range(roots.rows)), []
    while todo:
        group = [min(todo)]
        todo.remove(group[0])
        for i in group:
            found = sorted(j for j in todo if pairs[i, j])
            todo.difference_update(found)
            group.extend(found)
        groups.append(roots[group, :])
    return groups


def residual_root_blocks(gram, action):
    """Primitive rows for the trialitarian D4, permuted D4^3, and two scaled A2s."""
    unit = eye(20)
    primitive = kernel_rows(action**2 - action + unit)
    u, j = _reduced(primitive * gram * primitive.T)
    z = u * primitive
    d, a = z[:4, :], z[4:, :]
    if j[:4, 4:] != zeros(4, 2) or j[:4, :4].det() != 4 or j[4:, 4:].det() != 12:
        raise ValueError("the primitive left block must be D4 plus A2(2)")
    r = kernel_rows(action + unit)
    ur, _ = _reduced(-r * gram * r.T)
    r = ur * r
    n = kernel_rows(gram * Matrix.vstack(d, r).T)
    un, gn = _reduced(n * gram * n.T)
    n = un * n
    components = tuple(saturate(roots * n) for roots in _root_components(gn))
    if len(components) != 3 or any(k.rows != 4 for k in components):
        raise ValueError("expected three rank-four spectator root components")
    blocks = (d, *components, a, r)
    if Matrix.vstack(*blocks).rank() != 20:
        raise ValueError("root and scaled torus blocks are not transverse")
    return blocks


def residual_primary_glue(gram, blocks):
    """Return all glue classes of order dividing two and dividing three."""
    word_lift = Matrix.vstack(*blocks)
    glue = projected_residues(eye(20), gram, word_lift)
    two = {tuple(3 * x % 1 for x in v) for v in glue}
    three = {tuple(2 * x % 1 for x in v) for v in glue}
    if len(glue) != len(two) * len(three):
        raise ValueError("glue is not exhausted by the binary and ternary parts")
    return two, three


def binary_words(residues):
    """Use digits 0,1,2,3 for the four labels in each residual coordinate."""
    alphabets = tuple(sorted({r[a:b] for r in residues}) for a, b in SLICES)
    if any(len(x) != 4 for x in alphabets):
        raise ValueError("each alphabet must be an elementary group of order four")
    return {
        tuple(alphabet.index(row[a:b]) for alphabet, (a, b) in zip(alphabets, SLICES, strict=True))
        for row in residues
    }


def f4_product(a, b):
    """Multiply 0,1,w,w+1 represented in the basis (1,w), w²+w+1=0."""
    out = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return out ^ 7 if out & 4 else out


def _f4_inv(a):
    if not a:
        raise ValueError("zero has no inverse")
    return f4_product(a, a)


def _oriented(words, directions):
    return {
        tuple(f4_product(x, x) if d else x for x, d in zip(w, directions, strict=True))
        for w in words
    }


def hexacode_systematic_certificate(words):
    """Find an alphabet orientation and recover the Fourier 3x3 parity block.

    Only independent conjugations/scalings of the individual alphabets and
    rescaling the three systematic rows are used; no word-dependent relabeling.
    """
    for directions in product((False, True), repeat=6):
        w = _oriented(words, directions)
        if {tuple(f4_product(2, x) for x in row) for row in w} != w:
            continue
        by_information = {row[:3]: row[3:] for row in w}
        if len(by_information) != 64:
            continue
        rows = [by_information[tuple(int(i == j) for j in range(3))] for i in range(3)]
        col_normalized = [
            tuple(f4_product(x, _f4_inv(y)) for x, y in zip(row, rows[0], strict=True))
            for row in rows
        ]
        parity = tuple(tuple(f4_product(x, _f4_inv(row[0])) for x in row) for row in col_normalized)
        if parity == ((1, 1, 1), (1, 2, 3), (1, 3, 2)):
            return directions, parity
    raise ValueError("could not identify the hexacode in these coordinates")


def spectator_permutation(blocks, action):
    """Permutation of the three D4 spectators by the primitive twist."""
    spectators = blocks[1:4]
    pick = []
    for src in spectators:
        dests = [
            j for j, dest in enumerate(spectators) if Matrix.vstack(src * action, dest).rank() == 4
        ]
        if len(dests) != 1:
            raise ValueError("expected a permutation of the spectator root lattices")
        j = dests[0]
        dest = spectators[j]
        change = src * action * dest.T * (dest * dest.T).inv()
        assert all(x.is_integer for x in change) and abs(change.det()) == 1
        pick.append(j)
    return tuple(pick)


def ternary_torus(gram, blocks):
    """Saturate the two scaled opposite A2s, absorbing just the ternary gluing."""
    torus = saturate(Matrix.vstack(*blocks[-2:]))
    return torus, torus * gram * torus.T


def half_turn_lattices(action):
    """Integral fixed and moving lattices of the residual spatial half-turn."""
    return kernel_rows(action**3 - eye(20)), kernel_rows(action**3 + eye(20))


def moved_ground_discriminant(gram, action):
    """Gram of the fixed sublattice for each of the three mixed twists."""
    return tuple(
        fixed * gram * fixed.T for fixed in (kernel_rows(action**n - eye(20)) for n in (1, 2, 3))
    )


def action_in_block_coordinates(blocks, action):
    return restriction(Matrix.vstack(*blocks), action)


def local_period_lattice(periods, action):
    """Integral Z ∩ Q(1-A), as rows in the coordinates of the period lattice Z.

    This is the kernel of the map from periods to integral local translation
    classes of a twist A. It does not evaluate phases on the classes.
    """
    jump = eye(action.rows) - action
    constraints = Matrix.hstack(*periods.nullspace())
    preimage = kernel_rows(jump * constraints)
    image = preimage * jump
    coeff = image * periods.T * (periods * periods.T).inv()
    if coeff * periods != image or any(not x.is_integer for x in coeff):
        raise ValueError("the period lattice must be saturated")
    return hermite_normal_form(coeff.T.applyfunc(int)).T


def local_period_preimages(periods, action):
    """Integral preimages under 1-A; neutral local phases may then be evaluated."""
    diff = eye(action.rows) - action
    return Matrix.vstack(
        *(
            _integer_solution(diff.T, row.T).T
            for row in (periods.row(i) for i in range(periods.rows))
        )
    )


def _d4_outer_order_three(gram):
    """Cycle the three outer simple roots of a D4 in an exact integral basis."""
    roots = set(root_rows(gram))
    eta = next(
        v
        for n in range(2, 32)
        if all(sum(x * n**i for i, x in enumerate(r)) for r in roots)
        for v in [tuple(n**i for i in range(4))]
    )
    pos = {r for r in roots if sum(x * y for x, y in zip(eta, r, strict=True)) > 0}
    simple = Matrix(
        sorted(pos - {tuple(a + b for a, b in zip(x, y, strict=True)) for x in pos for y in pos})
    )
    if simple.shape != (4, 4) or abs(simple.det()) != 1:
        raise ValueError("not a D4 chamber")
    j = simple * gram * simple.T
    outer = [i for i in range(4) if list(j.row(i)).count(-1) == 1]
    if len(outer) != 3:
        raise ValueError("not a D4 simple root diagram")
    p = eye(4)
    for i, k in zip(outer, outer[1:] + outer[:1], strict=True):
        p[i, i], p[i, k] = 0, 1
    return simple.inv() * p * simple


def _a2_order_three(gram):
    unit = eye(2)
    for flat in product((-1, 0, 1), repeat=4):
        g = Matrix(2, 2, flat)
        if g != unit and g**3 == unit and g * gram * g.T == gram:
            return g
    raise ValueError("not a reduced A2 basis")


def scalar_triality(gram, action, blocks, residues):
    """Lift scalar multiplication by w in the residual hexacode to an isometry.

    This is a lattice action only; no untwisted or twisted vertex lift is chosen.
    """
    directions, _ = hexacode_systematic_certificate(binary_words(residues))
    alph = tuple(sorted({r[a:b] for r in residues}) for a, b in SLICES)
    coord_action = action_in_block_coordinates(blocks, action)
    gr = [b * gram * b.T for b in blocks]
    perm = spectator_permutation(blocks, action)

    def select(i, f):
        orientation = directions[i]
        # w if the alphabet is already in its F4 orientation, w² if conjugated.
        unit = 3 if orientation else 2
        for candidate in (f, f**2):
            if tuple(x % 1 for x in Matrix([alph[i][1]]) * candidate) == alph[i][unit]:
                return candidate
        raise ValueError("the isometry does not cycle this discriminant alphabet")

    rotations = [
        select(0, restriction(blocks[0], action**2)),
        select(1, _d4_outer_order_three(gr[1])),
        None,
        None,
        select(4, restriction(blocks[4], action**2)),
        select(5, _a2_order_three(gr[5])),
    ]
    i = 0
    for _ in range(2):
        j = perm[i]
        ii, jj = i + 1, j + 1
        a, b = SLICES[ii]
        c, d = SLICES[jj]
        link = coord_action[a:b, c:d]
        rotations[jj] = link.inv() * rotations[ii] * link
        assert select(jj, rotations[jj]) == rotations[jj]
        i = j
    s = Matrix.vstack(*blocks)
    tau = s.inv() * diag(*rotations) * s
    if any(not x.is_integer for x in tau) or tau * action != action * tau:
        raise ValueError("scalar triality did not lift integrally to the centralizer")
    return tau, tuple(rotations)


def mixed_triality_diagonal(gram, action, tau, blocks):
    """Mixed order-three turn fixing D4_0 and the tripled D4 diagonal."""
    spectators = Matrix.vstack(*blocks[1:4])
    for j in (1, 2):
        turn = action**2 * tau**j
        if blocks[0] * turn != blocks[0]:
            continue
        small = restriction(spectators, turn)
        diagonal = kernel_rows(small - eye(12)) * spectators
        complete = kernel_rows(turn - eye(20))
        jg = diagonal * gram * diagonal.T
        if complete.rows != 8 or diagonal.rows != 4:
            raise ValueError("the mixed turn should fix only the two D4 blocks")
        if any(x % 3 for x in jg) or any(x % 6 for x in jg.diagonal()):
            raise ValueError("expected the diagonal D4 with its form tripled")
        return j, turn, diagonal, complete
    raise ValueError("neither mixed turn fixes D4_0")


def commuting_triality_lift(gram, action, tau, phase_action):
    """Order-three lattice-vertex lift commuting with a given lifted primitive action."""
    n = action.rows
    unit = eye(n)
    eps = sign_cocycle(gram)
    raw = quadratic_sign(tau * eps * tau.T - eps)
    square = tau**2
    fixed = fixed_lattice(tau)
    column = phase_character_six(
        Matrix.vstack(action - unit, unit + tau + square, fixed).applyfunc(int),
        Matrix(
            [
                (raw(x) / 2 + phase_action(x * tau) - phase_action(x) - raw(x * action) / 2) % 1
                for x in (unit.row(i) for i in range(n))
            ]
            + [
                (-raw(x) - raw(x * tau) - raw(x * square)) / 2 % 1
                for x in (unit.row(i) for i in range(n))
            ]
            + [(-raw(fixed.row(i)) / 2) % 1 for i in range(fixed.rows)]
        ),
    )
    return lambda x: (raw(x) / 2 + (x * column)[0]) % 1
