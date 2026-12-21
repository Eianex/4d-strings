"""R2329. Conditional cover calculation and independent momentum checks."""
import json
from pathlib import Path

import sympy as sp

from strings4d.tri_cycle_period import OMEGA, cycle_blocks

DATA = Path(__file__).parent / "data"


def test_cover_charge_difference():
    raw = json.loads((DATA / "tri_cycle_lattice.json").read_text())
    rows = json.loads((DATA / "tri_cycle_boost.json").read_text())
    g, b = [sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "fixed")]
    metric = (b*g*b.T)[4:, 4:]
    p, q, r = [sp.Matrix(rows[j][1][4:])/6 for j in (101, 61, 105)]
    assert p+q+r == sp.zeros(6, 1)
    assert 3*(p-r).dot(metric.inv()*(p-r)) == 2
    assert (p-r).dot(sp.Matrix([4, 9, 1, 3, -3, -3])) == -3


def test_modular_eigenspaces():
    w = sp.Symbol("w")

    def zero(poly):
        return sp.rem(sp.expand(poly), w*w+w+1, w) == 0

    u, t = 1+w, (2+w)/3
    assert zero(w*u+1) and zero(t-u*(1-t))
    assert zero(t*t-u/3) and zero(2*t-2*(u+1)/3)
    # Fold the two equal inverse sectors. K = ST including the scalar multiplier.
    numerator = sp.Matrix([[1, 2*w**2], [1, -w**2]])
    for eigenvalue, ratio in [(1, -w**2/2), (w, w**2)]:
        vector = sp.Matrix([1, ratio])
        assert all(zero(x) for x in numerator*vector-(1-w)*eigenvalue*vector)
    assert zero(1+2*w*(-w**2/2)) and zero(1+2*w*w**2-3)


def test_period_convolution():
    for blocks in [cycle_blocks(5), cycle_blocks(8)]:
        scalar, current = blocks[0]
        assert abs(scalar-1.2685603581155322) < 1e-12
        assert abs(current-0.6177882542893789) < 1e-12
        for s, m in blocks[1:]:
            assert abs(s+OMEGA**2*scalar/2) < 1e-12
            assert abs(m-OMEGA**2*current) < 1e-12


def test_relative_phase_cancellation():
    w = sp.Symbol("w")
    phases = [1, w, w**2, -1, -w, -w**2]
    zeros = [(b, c) for b in phases for c in phases
             if sp.rem(1+w**2*(b+c), w*w+w+1, w) == 0]
    assert zeros == [(1, w**2), (w**2, 1)]


def test_deck_covariance():
    """R2331. Keep the odd coset direction when squaring the modular action."""
    w = sp.Symbol("w")

    def reduce(matrix):
        return matrix.applyfunc(lambda x: sp.rem(sp.expand(x), w*w+w+1, w))

    # Unfold the two dual cosets. 1/(1-w) = (2+w)/3.
    fourier = sp.Matrix(3, 3, lambda i, j: w**((-i*j) % 3))
    k = reduce((2+w)/3*fourier*sp.diag(1, w**2, w**2))
    rotation = reduce(k*k)
    identity = sp.eye(3)
    inversion = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    scalar = sp.Matrix([1, -w**2/2, -w**2/2])
    current = sp.Matrix([1, w**2, w**2])
    odd = sp.Matrix([0, 1, -1])
    dual = sp.Matrix([[1, w, w]])
    assert reduce(k*scalar-scalar).is_zero_matrix
    assert reduce(k*current-w*current).is_zero_matrix
    assert reduce(k*odd+odd).is_zero_matrix
    assert reduce(k**3-inversion).is_zero_matrix
    assert reduce(rotation-identity-(w**2-1)*current*dual/3).is_zero_matrix
    assert reduce(dual*scalar).is_zero_matrix
    assert reduce(dual*current) == sp.Matrix([[3]])
    phases = [1, w, w**2, -1, -w, -w**2]
    allowed = []
    for b in phases:
        for c in phases:
            row = sp.Matrix([[1, b, c]])
            image = reduce(row*rotation)
            if reduce(image-image[0]*row).is_zero_matrix:
                allowed.append((b, c, image[0], reduce(row*current)[0]))
    assert allowed == [(1, w**2, 1, 0), (w, w, -w-1, 3), (w**2, 1, 1, 0)]


def test_cycle_inversion_lifts():
    """R2333. Monomial inversion on the same three blocks as R2331."""
    w = sp.Symbol("w")

    def reduce(matrix):
        return matrix.applyfunc(lambda x: sp.rem(sp.expand(x), w*w+w+1, w))

    current = sp.Matrix([1, w**2, w**2])
    dual = sp.Matrix([[1, w, w]])
    rotation = reduce(sp.eye(3)+(w**2-1)*current*dual/3)
    profiles = [dual, sp.Matrix([[1, 1, w**2]]), sp.Matrix([[1, w**2, 1]])]
    for j in range(3):
        lift = sp.Matrix([[1, 0, 0], [0, 0, w**((-j) % 3)], [0, w**j, 0]])
        assert reduce(lift**2) == sp.eye(3)
        fixed = [row for row in profiles if reduce(row*lift-row).is_zero_matrix]
        assert fixed == [profiles[j]]
        assert reduce(fixed[0]*current)[0] == (3 if j == 0 else 0)
        assert bool(reduce(lift*rotation-rotation*lift).is_zero_matrix) == (j == 0)


def refined_rotation(z, reduce_entry):
    def entry(row, col):
        k, bit = divmod(int(row), 2)
        j, i = divmod(int(col), 2)
        power = 5*j*j+6*i*j-2*(5*j*k+3*(i*k+j*bit))
        return reduce_entry((2+z**4)*z**(power % 12)/6)

    return sp.Matrix(12, 12, entry)

def test_refined_orbits():
    # Coordinates are (j,i) in R2337. Fold j and -j by reflection in beta.
    z = sp.Symbol("z")
    def reduce_entry(x):
        return sp.rem(sp.expand(x), z**4-z**2+1, z)

    def column(j, sign):
        return sp.eye(12)[:, 2*j]+sign*sp.eye(12)[:, 2*j+1]

    def channel(j, sign):
        return sp.Matrix.hstack(column(j, sign), column(j+2, sign)+column(j+4, sign))

    old = channel(0, 1)
    signed = channel(0, -1)
    shifted = sp.Matrix.hstack(column(3, 1), column(1, 1)+column(5, 1))
    mixed = sp.Matrix.hstack(column(3, -1), column(1, -1)+column(5, -1))
    basis = old.row_join(signed).row_join(shifted).row_join(mixed)
    assert basis.rank() == 8

    rotation = refined_rotation(z, reduce_entry)
    image = (rotation*basis).applyfunc(reduce_entry)
    action = (basis.T*basis).inv()*basis.T*image
    assert basis*action == image
    for i, target in enumerate((0, 2, 3, 1)):
        for j in range(4):
            block = action[2*j:2*j+2, 2*i:2*i+2]
            if j == target:
                assert reduce_entry(block.det()) != 0
            else:
                assert block == sp.zeros(2)
    assert (action**3-sp.eye(8)).applyfunc(reduce_entry) == sp.zeros(8)
    assert reduce_entry(action[:2, :2].trace()-1-z**4) == 0


def test_refined_sums():
    from cmath import exp
    from math import pi

    from strings4d.tri_cycle_period import refined_blocks

    blocks = refined_blocks(18)
    coarse = cycle_blocks()
    for x, y in zip(blocks, refined_blocks(15), strict=True):
        assert max(abs(a-b) for a, b in zip(x, y, strict=True)) < 1e-12
    for n, eigen in enumerate((1, OMEGA)):
        for j in range(3):
            assert abs(blocks[4*j][n]+blocks[4*j+1][n]-coarse[j][n]) < 1e-12
        for row in range(12):
            k, bit = divmod(row, 2)
            total = 0j
            for col in range(12):
                j, i = divmod(col, 2)
                power = 5*j*j+6*i*j-2*(5*j*k+3*(i*k+j*bit))
                total += exp(1j*pi*(power % 12)/6)*blocks[col][n]
            assert abs(total/(2*(1-OMEGA))-eigen*blocks[row][n]) < 1e-12
    assert abs(blocks[0][1]-blocks[1][1]-0.92287476329032) < 1e-12


def spectator_data():
    """R2339. The A1 theta constant is common to both insertions."""
    from strings4d.niemeier_e6 import E6_CARTAN

    roots = sp.Matrix([[int(x) for x in row] for row in
                       ("101100", "000011", "010100", "001000", "000110", "111110")])
    chain = sp.Matrix(5, 5, lambda i, j: 2 if i == j else -int(abs(i-j) == 1))
    assert roots*E6_CARTAN*roots.T == sp.diag(chain, 2)
    assert abs(roots.det()) == 2
    charge = sp.Matrix([[1, -3, -1, -3, 1, 2]])/6
    assert all(t.is_Integer for t in roots*E6_CARTAN*charge.T)
    assert roots[1, :] == sp.Matrix([[0, 0, 0, 0, 1, 1]])
    assert (charge*roots.inv())[0, 5] == 0
    assert all(t.is_Integer for t in (sp.eye(6)[0, :]-3*charge-roots[5, :]/2)*roots.inv())

    z = sp.Symbol("z")

    def rem(x):
        return sp.rem(sp.expand(x), z**4-z**2+1, z)

    def reduce(matrix):
        return matrix.applyfunc(rem)

    # z = exp(pi i/6), d = sqrt(2) exp(pi i/12).
    sqrt_three = z+z**11
    ratio = rem((sqrt_three-1)*(1-z**3)/2)
    d = 1+z**3*ratio
    assert rem(d*d-2*z) == 0
    assert rem(d*ratio-1+z**3*ratio) == 0
    embed = sp.zeros(12, 4)
    for row in range(12):
        j, bit = divmod(row, 2)
        a = (j+3*bit) % 6
        embed[row, min(a, 6-a)] = ratio**bit
    image = reduce(refined_rotation(z, rem)*embed)
    action = image[::2, :][:4, :]
    assert reduce(embed*action-image) == sp.zeros(12, 4)
    assert reduce(action**3-sp.eye(4)) == sp.zeros(4)
    assert rem(action.trace()-z**4) == 0
    scalar = sp.Matrix([1, (z+z**11-2+z**3)/4, z**2/2, ratio*z**3])
    assert reduce(action*scalar-scalar) == sp.zeros(4, 1)
    # The coarse trivial class sees only one of the two current directions.
    projector = reduce((sp.eye(4)+z**8*action+z**4*action**2)/3)
    coarse = embed[0, :]+embed[1, :]
    assert reduce(coarse*projector) != sp.zeros(1, 4)
    signed = embed[0, :]-embed[1, :]
    probes = reduce(coarse.col_join(signed)*projector)
    assert any(rem(probes[:, [0, j]].det()) != 0 for j in range(1, 4))
    return z, rem, reduce, embed, projector, probes


def test_spectator_factor():
    spectator_data()


def transport_row(m, n, p):
    """Exponents in twelfths of a turn for a translated R2331 profile."""
    for j in range(3):
        for bit in range(2):
            row = 2*((2*j+m) % 6)+bit
            exponent = 4*(j*j+p*j)+2*n*(10*j+3*bit+5*m)
            yield row, exponent % 12


def test_transport_profiles():
    """R2340. Compare maps on the full current plane, up to a common phase."""
    z, _, reduce, embed, projector, probes = spectator_data()
    a, b = probes[0, :], probes[1, :]
    root = z+z**11
    cases = [sp.zeros(1, 4), 3*a, root*a, (3*b-root*a)/2]
    targets = [{tuple(reduce(z**k*row)) for k in range(12)} for row in cases]
    assert len(set.union(*targets)) == 37
    currents = reduce(embed*projector)
    for m in range(6):
        for n in range(6):
            for p in range(3):
                row = sum((z**power*currents[i, :] for i, power in transport_row(m, n, p)),
                          sp.zeros(1, 4))
                aligned = (p-m-n) % 3 == 0
                case = int(aligned) if m % 2 == n % 2 == 0 else 3-int(aligned)
                assert tuple(reduce(row)) in targets[case]


def test_transport_values():
    from cmath import exp
    from math import pi

    from strings4d.tri_cycle_period import refined_blocks

    for cut in (15, 18):
        blocks = refined_blocks(cut)
        for m in range(6):
            for n in range(6):
                for p in range(3):
                    value = sum(exp(1j*pi*k/6)*blocks[i][1]
                                for i, k in transport_row(m, n, p))
                    aligned = (p-m-n) % 3 == 0
                    if m % 2 == n % 2 == 0:
                        expected = 1.853364763 if aligned else 0
                    else:
                        expected = 1.070040645 if aligned else 0.849291823
                    assert abs(abs(value)-expected) < 1e-9


def test_external_period_compensation():
    """R2341. Full period orbit and the unique spectator correction in each cycle."""
    from strings4d.niemeier_e6 import E6_CARTAN

    c = sp.Matrix([[1, -3, -1, -3, 1, 2]])/6
    spectator = sp.Matrix([[1, 1, 1, 1, 1, 0]])/2
    beta = sp.Matrix([[0, 0, 0, 0, -1, -1]])
    assert (spectator*E6_CARTAN*spectator.T)[0] == sp.Rational(1, 2)
    assert (spectator*E6_CARTAN*c.T)[0] == 0
    assert (spectator*E6_CARTAN*beta.T)[0] == 0
    # R2330: every change of lift at fixed shift projects to a weight.
    assert (spectator*E6_CARTAN)[0, 0] == sp.Rational(1, 2)
    # Basis |j,b> = j*c + b*e. Store phases in sixths of a turn.
    def shift(row, extra):
        j, bit = divmod(row, 2)
        return 2*((j+1+3*extra) % 6)+(bit ^ extra)

    def clock(row, extra):
        j, bit = divmod(row, 2)
        return (5*j+3*bit+3*extra*bit) % 6

    for a in range(2):
        for b in range(2):
            comm = {(clock(shift(i, a), b)-clock(i, b)) % 6 for i in range(12)}
            assert comm == {(5+3*a*b) % 6}
            assert all(shift(i, a)//2 % 2 == 0 for i in (0, 4, 8)) == bool(a)
            assert all(clock(i, b) == clock(i+1, b) for i in (0, 4, 8)) == bool(b)

    for j in range(3):
        assert {shift(4*j+i, 1) for i in (0, 1)} == {4*((j+2) % 3)+i for i in (0, 1)}
        assert clock(4*j, 1) == 4*j % 6

    # Each original profile generates twelve orthogonal vectors before folding.
    z = sp.Symbol("z")
    for p in range(3):
        rows = []
        for m in (0, 3):
            for n in range(6):
                rows.append(dict(transport_row(m, n, p)))
        for i, x in enumerate(rows):
            assert len(x) == 6
            for y in rows[:i]:
                pairing = sum((z**((x[k]-y[k]) % 12) for k in x.keys() & y.keys()), sp.S.Zero)
                assert sp.rem(pairing, z**4-z**2+1, z) == 0

        # Correcting both cycles keeps the coarse profile family closed.
        for m in range(3):
            for n in range(3):
                phases = set()
                for j in range(3):
                    k = (j+2*m) % 3
                    phase = (j*j+p*j+2*n*k-k*k-(p-m-n)*k) % 3
                    phases.add(phase)
                assert len(phases) == 1
