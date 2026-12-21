"""Exact cyclic level matching for the internal marked 3-cycle."""

from collections import Counter
from itertools import product
from math import gcd, isqrt

import sympy as sp
from opus_two_codes_ternary_cycle import lifts
from opus_two_codes_ternary_isometries import witnesses
from opus_two_codes_ternary_neighbor import glued_neighbor, neighbor_lattices, rowbasis
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp

from strings4d import front_a3 as fa
from strings4d import z6ii_chirality as zc
from strings4d.leech import _int_row_reduce


def kernel(X):
    _, u, r = _int_row_reduce(X.tolist())
    return sp.Matrix(u[r:])


def twist_data(X):
    p = X.charpoly().as_poly()
    angles = []
    for d in (1, 2, 3, 6):
        f = sp.Poly(sp.cyclotomic_poly(d, p.gen), p.gen)
        while p.rem(f).is_zero:
            p = p.exquo(f)
            angles.extend(sp.Rational(j, d) for j in range(d) if gcd(j, d) == 1)
    assert p.is_one and len(angles) == X.rows
    return angles


def cocycles(M, G, C):
    B = sp.Matrix(M.rows, M.cols, lambda i, j: M[i, j] if i > j else M[i, i] / 2 if i == j else 0)
    al, be, _, _ = lifts(M, G, C)
    out = []
    for X, line in ((G, al), (C, be)):
        D = (X * B * X.T - B).applyfunc(lambda t: int(t) % 2)
        out.append(
            (
                sp.Matrix(line),
                [(i, j) for i in range(M.rows) for j in range(i + 1, M.cols) if D[i, j]],
            )
        )
    return out


def phase(x, G, C, coc, a, b):
    value = 0
    for A, c, k in zip((G, C), coc, (a, b), strict=True):
        line, pairs = c
        for _ in range(k):
            value += (x * line)[0] + sum(x[i] * x[j] for i, j in pairs)
            x = (x * A).applyfunc(lambda t: int(t) % 2)
    return int(value) % 2


def right_energies(N, v):
    # The GSO classes are the vector and the chosen spinor coset of D4;
    # every change of representative contributes an integer to N E_R.
    assert all((N * x).q == 1 for x in v) and sum(v) == 0
    bos = sum((x % 1) * (1 - x % 1) for x in v) / 2
    w = (0, *v)
    half = sp.S.Half
    return {
        -half + bos + sum((a + b) ** 2 for a, b in zip(r, w, strict=True)) / 2
        for r in ((1, 0, 0, 0), (half,) * 4)
    }


def check_spin(N, Jinv, z, el, right):
    s = z * Jinv
    zero = {(N * (el - sp.Rational(e) + (s * z.T)[0] / 2)) % 1 for e in right}
    lin = [(N * (Jinv[i, i] / 2 + s[i])) % 1 for i in range(Jinv.rows)]
    cross = [(N * Jinv[i, j]) % 1 for i in range(Jinv.rows) for j in range(i)]
    return zero, not any(lin + cross)


def noncyclic_seeds():
    """Classify modular orbits of ordered holonomies, not their amplitudes."""
    elements = list(product(range(6), range(3)))
    noncyclic = {(x, y) for x, y in product(elements, repeat=2) if (x[0] * y[1] - x[1] * y[0]) % 3}
    assert len(noncyclic) == 192

    def orbit(x, y):
        seen = {(x, y)}
        todo = [(x, y)]
        while todo:
            u, v = todo.pop()
            S = (v, ((-u[0]) % 6, (-u[1]) % 3))
            T = (u, ((u[0] + v[0]) % 6, (u[1] + v[1]) % 3))
            for z in (S, T):
                if z not in seen:
                    todo.append(z)
                    seen.add(z)
        return seen

    sizes = {}
    for a, b in product((1, 2), repeat=2):
        seed = ((a, 0), (0, b))
        block = orbit(*seed)
        assert block <= noncyclic
        noncyclic -= block
        sizes[seed] = len(block)
    assert not noncyclic and Counter(sizes.values()) == {24: 2, 72: 2}
    print("Noncyclic modular orbit sizes by seeds", sizes)


def run():
    noncyclic_seeds()
    x = next(neighbor_lattices())
    m = glued_neighbor(x[1], x[3], x[4])
    M = m.gram
    W = witnesses()["0231"] ** 4
    CW = sp.diag(W, sp.eye(6))
    C = m.coords * CW * m.form * m.coords.T * M.inv()
    G = m.action_in_basis(1)
    ident = sp.eye(M.rows)
    assert G * C == C * G and G**6 == C**3 == ident
    assert len({tuple(G**a * C**b) for a, b in product(range(6), range(3))}) == 18

    c = cocycles(M, G, C)
    F = zc.invariant_basis(m, 1)[0] * m.form * m.coords.T * M.inv()
    shifts = [sp.Matrix([[1, 0, 1, 3, 1, 1]]) * F / 6]
    shifts += [2 * shifts[0]]
    assert all(h * X == h for h in shifts for X in (G, C))
    assert all(6 * h == (6 * h).applyfunc(int) for h in shifts)
    table = []
    for a, b in product(range(6), range(3)):
        if not (a or b):
            continue
        X = G**a * C**b
        N = next(n for n in range(1, 7) if X**n == ident)
        K = kernel(X - ident)
        J = K * M * K.T
        A = J.inv()
        amb = m.action(a) * CW**b
        left = twist_data(amb[:24, :24])
        left.remove(0)
        left.remove(0)
        right_angles = twist_data(amb[24:, 24:])
        v = tuple(sp.Rational(a * u) for u in fa.Z6II_V[1:])
        assert Counter(right_angles) == Counter((s * t) % 1 for s in (-1, 1) for t in v)
        el = -1 + sum(t * (1 - t) for t in left) / 4
        right = right_energies(N, v)
        z0 = sp.Matrix([[phase(K.row(i), G, C, c, a, b) for i in range(K.rows)]]) / 2
        det_moving = sp.prod(2 if t == sp.S.Half else 1 for t in left + right_angles)
        det_moving *= 3 ** ((left + right_angles).count(sp.Rational(1, 3)))
        D2 = det_moving / abs(J.det())
        assert D2.q == 1 and isqrt(int(D2)) ** 2 == D2
        outcomes = [check_spin(N, A, z0 + a * h * M * K.T, el, right) for h in shifts]
        print((a, b), N, sorted(Counter(left).items()), el, abs(J.det()), D2, tuple(z0), outcomes)
        table.append((a, b, N, A, z0, el, right, K, outcomes))
    bad = [(a, b) for a, b, _, _, _, _, _, _, vals in table if vals != [({0}, True)] * 2]
    assert bad == [(0, 1), (0, 2), (1, 1), (2, 2), (3, 1), (3, 2), (4, 1), (5, 2)]
    assert table[0][-1] == [({sp.Rational(2, 3)}, True)] * 2

    B = kernel((G - ident).row_join(C - ident))
    assert B.rows == 2
    print("Common fixed lattice Gram", (B * M * B.T).tolist())
    for h in shifts:
        repairs = []
        masks = Counter()
        for u in product(range(3), repeat=2):
            s = sp.Matrix([u]) * B / 3
            failed = []
            for a, b, N, A, z0, el, right, K, _ in table:
                vacuum, momenta = check_spin(N, A, z0 + (a * h + b * s) * M * K.T, el, right)
                if vacuum != {0} or not momenta:
                    failed.append((a, b))
            masks[tuple(failed)] += 1
            if not failed:
                repairs.append(u)
        assert not repairs
        print("Repair candidates", repairs, "Failures", masks)
    L = (G - ident).row_join(ident + C + C**2)

    D, U, V = [q.to_Matrix() for q in smith_normal_decomp(DomainMatrix.from_Matrix(L))]
    assert U * L * V == D and abs(U.det()) == abs(V.det()) == 1
    ds = tuple(abs(int(D[i, i])) for i in range(D.rows))
    assert Counter(ds) == {1: 19, 3: 5, 0: 4}
    print("Affine translations Smith", ds)
    # Each free row is fixed by G and in the moving space of C. It pairs
    # trivially with every twisted fixed lattice whenever b is nonzero.
    free = U[[i for i, d in enumerate(ds) if not d], :]
    assert (free * (G - ident)).is_zero_matrix
    assert (free * (ident + C + C**2)).is_zero_matrix
    assert all((free * M * K.T).is_zero_matrix for a, b, _, _, _, _, _, K, _ in table if b)

    right_basis = rowbasis(m.coords[:, 24:])
    right_test = m.coords[:, 24:] * right_basis.inv()
    act = [(i, d) for i, d in enumerate(ds) if d > 1]
    R = sp.Matrix.vstack(*(U.row(i) / d for i, d in act))

    # Polynomials in z encode all spin congruences, with z reduced modulo
    # one because it represents a dual-lattice coset.
    def evaluator(N, A, el, right):
        const = {(N * (el - sp.Rational(e))) % 1 for e in right}
        assert len(const) == 1
        const = next(iter(const))
        forms = []
        for i in range(A.rows):
            lin = tuple(N * A[i, j] for j in range(A.cols))
            forms.append((N * A[i, i] / 2, lin))
        assert not any((N * A[i, j]) % 1 for i in range(A.rows) for j in range(i))
        return const, forms

    tests = []
    for a, b, N, A, z0, el, right, K, _ in sorted(table, key=lambda x: (not x[1], x[0], x[1])):
        Q = sum((C ** (-j) for j in range(b)), sp.zeros(M.rows))
        P = M * K.T
        pol = evaluator(N, A, el, right)
        tests.append(((a, b), pol, A, N, R * Q * P, [z0 + a * h * P for h in shifts]))

    classes = list(product(*(range(d) for _, d in act)))
    Qc = (ident + C + C**2) / 3
    Qm = 9 * R * Qc * M * Qc.T * R.T
    assert all(x.q == 1 for x in Qm)
    residue = DomainMatrix.from_Matrix(Qm).convert_to(sp.GF(3))
    print("Pure C rank", residue.rank())
    print("Pure C projected norm form mod 3", residue.to_Matrix().tolist())
    histogram = Counter(int((sp.Matrix([t]) * Qm * sp.Matrix(t))[0]) % 3 for t in classes)
    assert histogram[2] == 108
    print("Norm histogram", histogram)
    for i in range(len(shifts)):
        remaining = classes
        result = []
        for label, (const, forms), A, N, f, zz in tests:
            base = zz[i]
            # In this small case use exact arithmetic and memoize by coset.
            cache = {}
            keep = []
            for t in remaining:
                z = tuple(x % 1 for x in base + sp.Matrix([t]) * f)
                if z not in cache:
                    w = sp.Matrix([z]) * A
                    cache[z] = (
                        const + N * sum(wj * zj for wj, zj in zip(w, z, strict=True)) / 2
                    ) % 1 == 0 and all(
                        (c0 + sum(u * v for u, v in zip(lin, z, strict=True))) % 1 == 0
                        for c0, lin in forms
                    )
                if cache[z]:
                    keep.append(t)
            remaining = keep
            result.append((label, len(remaining)))

        pure_left = [t for t in remaining if all(x.q == 1 for x in sp.Matrix([t]) * R * right_test)]
        print("Affine cumulative survivors", i, len(classes), result, "pure left", len(pure_left))
        assert len(pure_left) == len(remaining) == 108
        assert all(count == 108 for _, count in result)
        s = (sp.Matrix([min(remaining)]) * R).applyfunc(lambda x: x % 1)
        assert all(x.q == 1 for x in s * L)
        print("Example translation in Narain basis mod periods", tuple(s))
        h = shifts[i]
        for a, b, N, A, z0, el, right, K, _ in table:
            X = G**a * C**b
            proj = sum((X**j for j in range(N)), sp.zeros(M.rows)) / N
            t = a * h + s * sum((C ** (-j) for j in range(b)), sp.zeros(M.rows))
            assert check_spin(N, A, z0 + t * proj * M * K.T, el, right) == ({0}, True)
    return M, G, C, shifts, table


if __name__ == "__main__":
    run()
