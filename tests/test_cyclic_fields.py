"""R057. Root cocycles and cyclic zero modes on both glued minimal shells."""

from itertools import combinations, product

import sympy as sp

# Simple roots in R056 order. The missing affine node is k-m.
G = 2*sp.eye(6)
for i, j in [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]:
    G[i, j] = G[j, i] = -1
B = sp.Matrix(6, 6, lambda i, j: G[i, j] if i > j else int(i == j))
SIMPLE = [sp.eye(6).row(i) for i in range(6)]
AFFINE = -sp.Matrix([[1, 2, 3, 2, 1, 2]])
PAIRS = [(SIMPLE[0], SIMPLE[1]), (SIMPLE[3], SIMPLE[4]), (SIMPLE[5], AFFINE)]
CYCLES = [(a, b, -a-b) for a, b in PAIRS]
W = sp.Matrix([[1, 2, 0, 1, 2, 0]])/3


def sign(a, b):
    return (-1)**int((a*B*b.T)[0] % 2)


def test_cyclic_poles():
    assert B+B.T == G
    for cycle in CYCLES:
        rows = sp.Matrix.vstack(*cycle)
        assert rows*G*rows.T == 3*sp.eye(3)-sp.ones(3)
        assert sum(cycle, sp.zeros(1, 6)) == sp.zeros(1, 6)
        for a, b in combinations(cycle, 2):
            assert sign(a, b)+sign(b, a) == 0
            assert sign(-a, -b)+sign(-b, -a) == 0
        # The conjugate exponential has coefficient -1.
        assert all(sign(a, -a) == -1 for a in cycle)
    for left, right in combinations(CYCLES, 2):
        assert sp.Matrix.vstack(*left)*G*sp.Matrix.vstack(*right).T == sp.zeros(3)


def shell(base):
    """Generate the minuscule shell by simple reflections, checked against R056."""
    seen = {tuple(base): base}
    pending = [base]
    while pending:
        v = pending.pop()
        for i, t in enumerate(v*G):
            u = v-t*SIMPLE[i]
            if tuple(u) not in seen:
                seen[tuple(u)] = u
                pending.append(u)
    assert len(seen) == 27
    assert all((v*G*v.T)[0] == sp.Rational(4, 3) for v in seen.values())
    return list(seen.values())


def test_glued_zero_modes():
    for base in (W, -W):
        states = shell(base)
        index = {tuple(v): i for i, v in enumerate(states)}
        assert all(t.is_integer for v in states for t in v-base)

        def mode(root, states=states, index=index, base=base):
            matrix = sp.zeros(27)
            for i, v in enumerate(states):
                pairing = (root*G*v.T)[0]
                assert pairing in (-1, 0, 1)
                if pairing == -1:
                    matrix[index[tuple(v+root)], i] = sign(root, v-base)
            return matrix

        projectors = []
        cycles = []
        for cycle in CYCLES:
            u = sum((mode(a) for a in cycle), sp.zeros(27))
            assert -sum((mode(-a) for a in cycle), sp.zeros(27)) == u.T
            proj = u*u.T
            assert proj == u.T*u and proj.is_diagonal() and proj**2 == proj
            assert proj.trace() == 18 and u**6 == proj
            t = sp.Symbol('t')
            assert u.charpoly(t).as_expr() == (t**9*(t**6-1)**3).expand()
            projectors.append(proj)
            cycles.append(u)
        assert sum(projectors, sp.zeros(27)) == 2*sp.eye(27)
        for a, b in combinations(cycles, 2):
            assert a*b == b*a and a*b.T == b.T*a
            assert (a*a.T*b*b.T).trace() == 9
        # All three active pairs give 9 distinct joint eigenlines each.
        for i, j in combinations(range(3), 2):
            active = projectors[i]*projectors[j]
            powers = [(cycles[i]**a)*(cycles[j]**b)*active for a, b in product(range(3), repeat=2)]
            assert sp.Matrix.hstack(*(p.reshape(729, 1) for p in powers)).rank() == 9
