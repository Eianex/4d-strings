"""Independent integer-presentation and point-group checks for order six."""

from fractions import Fraction as Q
from itertools import permutations
from math import isqrt, prod
from unittest import TestCase

E6 = (
    (2, 0, -1, 0, 0, 0), (0, 2, 0, -1, 0, 0), (-1, 0, 2, -1, 0, 0),
    (0, -1, -1, 2, -1, 0), (0, 0, 0, -1, 2, -1), (0, 0, 0, 0, -1, 2),
)
D4 = ((1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1))


def _unit(n):
    return [tuple(int(i == j) for j in range(n)) for i in range(n)]


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _apply(row, matrix):
    return tuple(_dot(row, col) for col in zip(*matrix, strict=True))


def _mul(a, b):
    return [_apply(x, b) for x in a]


def _difference(a, b):
    return [tuple(x - y for x, y in zip(u, v, strict=True)) for u, v in zip(a, b, strict=True)]


def _diag(*blocks):
    n = sum(map(len, blocks))
    out, i = [], 0
    for b in blocks:
        out.extend((0,) * i + tuple(row) + (0,) * (n - i - len(b)) for row in b)
        i += len(b)
    return out


def _rank(matrix, p=None):
    rows = [list(map(Q, row)) if p is None else [x % p for x in row] for row in matrix]
    pivot = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(pivot, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[pivot], rows[i] = rows[i], rows[pivot]
        lead = rows[pivot][j]
        inverse = 1 / lead if p is None else pow(lead, -1, p)
        for k in range(pivot + 1, len(rows)):
            if rows[k][j]:
                f = rows[k][j] * inverse
                rows[k] = [a - f * b for a, b in zip(rows[k], rows[pivot], strict=True)]
                if p is not None:
                    rows[k] = [x % p for x in rows[k]]
        pivot += 1
    return pivot


def _weyl(word, highest=False):
    m = _unit(6)
    for i in word:
        reflection = [list(x) for x in _unit(6)]
        for j in range(6):
            reflection[j][i] -= E6[j][i]
        m = _mul(m, reflection)
    if highest:
        high = (1, 2, 2, 3, 2, 1)
        m = [
            tuple(a - _dot(_apply(row, E6), high) * b for a, b in zip(row, high, strict=True))
            for row in m
        ]
    return m


def _right_action():
    signed_perm = ((0, 1, 0, 0), (0, 0, 1, 0), (-1, 0, 0, 0), (0, 0, 0, -1))
    rows = []
    for z in _mul(D4, signed_perm):
        c1, c2 = z[0], z[0] + z[1]
        c4 = Q(z[2] + z[3] + c2, 2)
        c3 = c4 - z[3]
        rows.append((c1, c2, int(c3), int(c4)))
        assert c3.denominator == c4.denominator == 1
    assert _mul(rows, D4) == _mul(D4, signed_perm)
    return _diag(((0, 1), (-1, -1)), rows)


def _integer(row):
    assert all(Q(x).denominator == 1 for x in row)
    return tuple(map(int, row))


def _e6_iv_presentation():
    """32 generators, four independent saturated relations, action on rows."""
    gram = _diag(*([E6] * 4))
    left = _diag(_weyl((2, 3, 4, 1)), _unit(6), _weyl((0, 2, 3, 4, 5), True),
                 _weyl((0, 2, 4, 5, 1), True))
    right = _right_action()
    plane = [x + (0,) * 18 for x in ((-2, -1, -2, -2, -1, 0), (0, -1, -1, -2, -2, -2))]
    assert _mul(plane, left) == plane
    weights = (4, 3, 5, 6, 4, 2)
    assert _apply(weights, E6) == (3, 0, 0, 0, 0, 0)
    glue = [tuple(Q(c * w, 3) for c in row for w in weights)
            for row in ((1, 0, 1, 1), (0, 1, 1, 2))]
    chi = [tuple(Q(x, 12) for x in row) for row in ((8, 4, 6, 0, 6, 0), (4, 8, 6, 0, 0, 6))]
    pairing = [_apply(z, gram) for z in plane]
    plane_gram = [[_dot(x, y) for y in plane] for x in pairing]
    assert plane_gram == [[4, -2], [-2, 4]]
    rgram = _diag(((2, -1), (-1, 2)), [[_dot(u, v) for v in D4] for u in D4])
    anti = [[_dot(_apply(x, rgram), y) for y in chi] for x in chi]
    dual = ((Q(1, 3), Q(1, 6)), (Q(1, 6), Q(1, 3)))
    for i in range(2):
        for j in range(2):
            assert (anti[i][j] + dual[i][j]) % (2 if i == j else 1) == 0
    classes = {tuple(x % 1 for x in _apply((i, j), chi)) for i in range(6) for j in range(6)}
    assert len(classes) == 12

    def matched(x):
        return _apply(tuple(_dot(x, y) for y in pairing), chi)

    def above(x):
        y = matched(x)
        return _integer(tuple(a - b for a, b in zip(_apply(y, right), y, strict=True)))

    units = _unit(32)
    rel = [_integer(tuple(-3 * x for x in z)) + tuple(3 * x for x in units[24+i][24:])
           for i, z in enumerate(glue)]
    rel.extend(x + (0, 0) + _integer(tuple(-v for v in matched(x))) for x in plane)
    act = [x + (0, 0) + above(z) for x, z in zip(left, _unit(24), strict=True)]
    act.extend(_integer([a - b for a, b in zip(_apply(z, left), z, strict=True)])
               + units[24+i][24:26] + above(z) for i, z in enumerate(glue))
    act.extend((0,) * 26 + x for x in right)
    return act, rel


def _group_mul(x, y):
    p, z = x
    q, w = y
    return tuple(p[j] for j in q), (z + w) % 3


class PeerControlsTest(TestCase):
    def test_e6_iv_integer_ground_fibres_before_the_cyclic_projection(self):
        action, relations = _e6_iv_presentation()
        ranks = {p: _rank(relations, p) for p in (None, 2, 3)}
        self.assertEqual(list(ranks.values()), [4, 4, 4])
        # A minor using the two glue columns and root columns 1,2 has |det|=9.
        # Rank 4 mod 3 therefore certifies integral saturation.
        self.assertEqual(relations[2][1] * relations[3][2]
                         - relations[2][2] * relations[3][1], -1)
        unit = _unit(32)
        power = unit
        observations = []
        for k in range(1, 7):
            power = _mul(power, action)
            if k in (1, 2, 3, 6):
                a = relations + _difference(unit, power)
                rank_q, rank_2, rank_3 = (_rank(a, p) - ranks[p] for p in (None, 2, 3))
                order = (2 ** (rank_q - rank_2)) * (3 ** (rank_q - rank_3))
                observations.append((rank_q, rank_2, rank_3, isqrt(order)))
                self.assertEqual(isqrt(order)**2, order)
        self.assertEqual(
            observations,
            [(22, 16, 18, 72), (16, 16, 12, 9), (12, 2, 12, 32), (0, 0, 0, 1)],
        )

    def test_residual_actions_on_the_two_prime_torsion_groups(self):
        action, relations = _e6_iv_presentation()
        u = _unit(32)
        a2 = _mul(action, action)
        a3 = _mul(a2, action)
        a4 = _mul(a2, a2)

        def scaled(m, factor):
            return [tuple(factor*x for x in row) for row in m]

        def defects(operator, spatial, prime):
            data = relations + _mul(operator, _difference(u, spatial))
            rq, rp = (_rank(data, p) - _rank(relations, p) for p in (None, prime))
            return rq, rp

        self.assertEqual(defects(_difference(u, scaled(a3, -1)), a2, 3), (10, 6))
        self.assertEqual(defects(_difference(u, a3), a2, 3), (6, 6))
        avg = [tuple(sum(col) for col in zip(*rows, strict=True))
               for rows in zip(u, a2, a4, strict=True)]
        self.assertEqual(defects(avg, a3, 2), (6, 0))
        self.assertEqual(defects(_difference(scaled(u, 3), avg), a3, 2), (6, 2))

        # Inverse-Fourier modulus for an order-three action up to a common phase.
        possible = set()
        for a in range(33):
            for b in range(33 - a):
                c = 32 - a - b
                if a*a + b*b + c*c - a*b - b*c - c*a == 64:
                    possible.add(tuple(sorted((a, b, c))))
        self.assertEqual(possible, {(8, 8, 16)})

    def test_noncommuting_prime_triples_form_one_orbit(self):
        one = ((0, 1, 2), 0)
        a, b, central = ((1, 0, 2), 0), ((1, 2, 0), 1), ((0, 1, 2), 1)
        group = [(p, z) for p in permutations(range(3)) for z in range(3)]
        inv = {g: next(h for h in group if _group_mul(g, h) == one) for g in group}

        def conj(g, x):
            return _group_mul(_group_mul(g, x), inv[g])

        r_class = {conj(g, inv[_group_mul(a, b)]) for g in group}
        for mid, expected in ((b, 6), (central, 3)):
            cl_a, cl_b = ({conj(g, x) for g in group} for x in (a, mid))
            triples = {(x, y, inv[_group_mul(x, y)]) for x in cl_a for y in cl_b
                       if inv[_group_mul(x, y)] in r_class}
            seed = (a, mid, inv[_group_mul(a, mid)])
            self.assertEqual(triples, {tuple(conj(g, x) for x in seed) for g in group})
            self.assertEqual(len(triples), expected)
            self.assertEqual(sum(all(conj(g, x) == x for x in seed) for g in group), 18 // expected)

    def test_three_epsilons_cancel_for_one_commuting_trifundamental(self):
        ps = list(permutations(range(3)))

        def sign(p):
            return (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))

        coeff = {}
        for a in ps:
            for b in ps:
                for c in ps:
                    monomial = tuple(sorted(zip(a, b, c, strict=True)))
                    coeff[monomial] = coeff.get(monomial, 0) + prod(map(sign, (a, b, c)))
        self.assertTrue(coeff and all(v == 0 for v in coeff.values()))
