"""Transform the actual picture-changing currents and screen local OPEs in R474 source 42."""

from itertools import permutations, product

import sympy as s
from astra20_flat_seven import CANDIDATES, A, T, full_singlets
from astra20_right_cartan import CLASSES, H, projected_reps, shell

SA = s.Matrix([[-s.Rational(1, 3), 0, s.Rational(1, 3)]])
BA = s.Matrix([[1, -1, 0], [0, 1, -1]])


def current_d4():
    # Cartan rotations as bivectors on the real vector representation.
    w = s.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    L = s.diag(w.applyfunc(abs).T, w.T)
    z = (1 + s.I * s.sqrt(3)) / 2
    e = s.eye(8)
    x = e[:, 0] + e[:, 1] + e[:, 2]
    y = e[:, 4] - e[:, 5] + e[:, 6]
    p = [
        x + s.I * s.sqrt(3) * e[:, 3],
        (L - z * s.eye(8)).nullspace()[0],
        (L - z**2 * s.eye(8)).nullspace()[0],
        y + s.I * s.sqrt(3) * e[:, 7],
    ]
    p = [q.applyfunc(s.simplify) for q in p]
    U = s.Matrix.hstack(*p, *(q.conjugate() for q in p))
    assert (L * U - U * s.diag(1, z, z**2, -1, 1, s.conjugate(z), s.conjugate(z**2), -1)).applyfunc(
        s.simplify
    ) == s.zeros(8)
    V = U.inv().applyfunc(s.simplify)

    def wedge(i, j):
        return e[:, i] * e[:, j].T - e[:, j] * e[:, i].T

    def support(sign):
        M = wedge(0, 4) - wedge(1, 5) + wedge(2, 6) + sign * s.I * s.sqrt(3) * wedge(3, 7)
        C = (V * M * V.T).applyfunc(s.simplify)
        result = []
        for i in range(8):
            for j in range(i + 1, 8):
                if C[i, j] != 0:
                    root = [0] * 4
                    root[i % 4] += 1 if i < 4 else -1
                    root[j % 4] += 1 if j < 4 else -1
                    result.append(s.Matrix([root]))
        assert len(result) == 6 and all(H.dot(q) % 1 == s.Rational(1, 2) for q in result)
        return sorted(tuple(q) for q in result)

    assert support(-1) == support(1)
    return [s.Matrix([q]) for q in support(1)]


def current_a2():
    w = (-1 + s.I * s.sqrt(3)) / 2
    U = s.Matrix([[w ** ((i * j) % 3) for j in range(3)] for i in range(3)])
    # Fourier basis, ordered to match the phases exp(2*pi*i*SA).
    order = (2, 0, 1)
    U = U[:, order]
    eigen = s.diag(w**2, 1, w)
    eigencurrent = []
    for a in (w, w**2):
        transformed = (U.inv() * s.diag(1, a, s.conjugate(a)) * U).applyfunc(s.simplify)
        sparse = [(i, j) for i in range(3) for j in range(3) if transformed[i, j] != 0]
        if (eigen * transformed * eigen.inv() - w * transformed).applyfunc(s.simplify) == s.zeros(
            3
        ):
            eigencurrent = sparse
    q = [s.eye(3)[i, :] - s.eye(3)[j, :] for i, j in eigencurrent]
    assert len(q) == 3 and all(SA.dot(p) % 1 == s.Rational(1, 3) for p in q)
    return q


def shell_a(k, c):
    norm = (0, s.Rational(2, 9), s.Rational(2, 9))[k]
    cen = s.Matrix([c]) + k * SA * BA.T * (BA * BA.T).inv()
    rad = s.sqrt(norm * s.Rational(2, 3))
    ranges = [range(int(s.ceiling(-x - rad)), int(s.floor(-x + rad)) + 1) for x in cen]
    (p,) = [
        (s.Matrix([n]) + cen) * BA
        for n in product(*ranges)
        if ((s.Matrix([n]) + cen) * BA).norm() ** 2 == norm
    ]
    return p


def check():
    m, *_ = A._model()
    y, spec = full_singlets()
    vevs = sorted(k for k, n in spec.items() for _ in range(n) if T.charge(k[0], y) == 0)
    glu = projected_reps(m, both=True)
    ops = [vevs[i] for i in CANDIDATES[1]]
    qa, qd = current_a2(), current_d4()
    pa, pd = [], []
    for w, t, _ in ops:
        a, d = glu(w, t)
        pa.append(shell_a(t, a))
        pd.append(shell(t, CLASSES[d], H))
    (al,) = [q for q in qa if q + sum(pa, s.zeros(1, 3)) == s.zeros(1, 3)]
    dterms = [
        qq
        for qq in product(qd, repeat=3)
        if sum(qq, s.zeros(1, 4)) + sum(pd, s.zeros(1, 4)) == s.zeros(1, 4)
    ]
    assert len(dterms) == 6
    loc = []
    for i, (_, _, rb) in enumerate(ops):
        if not rb[1] or pa[i].dot(al) != rb[1] - 1:
            continue
        found = 0
        for js in permutations([j for j in range(len(ops)) if j != i], 3):
            for qq in dterms:
                if all(
                    ops[j][2][2] and pd[j].dot(q) == ops[j][2][2] - 1
                    for j, q in zip(js, qq, strict=True)
                ):
                    found += 1
        # The three D4 roots are distinct: divide by the bookkeeping 3! of labelled slots.
        loc.append((CANDIDATES[1][i], found // 6))
        assert found % 6 == 0
    assert loc == [(42, 60), (44, 60), (46, 60), (66, 120)]
    print("nonzero local residues, with A2 leg fixed and D4 slots unlabelled:", loc)


if __name__ == "__main__":
    check()
