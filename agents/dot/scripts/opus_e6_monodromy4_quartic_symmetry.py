"""One exact CFT conjugacy relates the two missing quartics of the 19-VEV support."""

import argparse
import pickle

import sympy as sp
from opus_e6_monodromy4_toral import R, delta, m, s

from strings4d import front_b25 as f

p = argparse.ArgumentParser()
p.add_argument("input", help="trusted toral output")
args = p.parse_args()
with open(args.input, "rb") as fh:
    data = pickle.load(fh)
a, spec, gram, F = next(j for j in data if j[0] == (0, 0, 1, 0, 1, 1))
G = sp.Matrix(gram.tolist())
assert not spec[2] and not spec[4]
M = m.gram
# charges of two quartics (57,74,51,80), (61,70,51,80), scaled by 3
q0 = (
    sp.Matrix(
        [
            [0, 1, 1, 0, -1, 1, 0, 1, 1, 1, -2, 0, 1, -1],
            [0, -2, 1, 0, 2, 1, 3, 1, 1, -2, 1, 0, 1, 2],
            [0, -2, 1, 0, 2, 1, 0, 1, -2, 1, 1, 0, -2, -1],
            [0, 3, -3, 0, -3, -3, -3, -3, 0, 0, 0, 0, 0, 0],
        ]
    )
    / 3
)
q1 = (
    sp.Matrix(
        [
            [0, 1, 1, 0, -1, 1, 0, 1, 1, -2, 1, 0, 1, -1],
            [0, -2, 1, 0, 2, 1, 3, 1, 1, 1, -2, 0, 1, 2],
            [0, -2, 1, 0, 2, 1, 0, 1, -2, 1, 1, 0, -2, -1],
            [0, 3, -3, 0, -3, -3, -3, -3, 0, 0, 0, 0, 0, 0],
        ]
    )
    / 3
)
p0 = q0 * G.inv() * F * m.coords
p1 = q1 * G.inv() * F * m.coords
w = sp.Matrix(
    [
        [1, 0, 0, 0, 0, 0],
        [-1, -1, -2, -2, -1, 0],
        [0, 0, 1, 1, 1, 1],
        [0, 0, 0, 0, 0, -1],
        [0, 0, 0, 0, -1, 0],
        [0, 0, 0, -1, 0, 0],
    ]
)
A = sp.Matrix([[1, 1], [-1, 0]])  # 60 degree A2 rotation
T = sp.diag(w, sp.eye(18), A, sp.eye(4))
U = m.coords * T * m.form * m.coords.T * M.inv()
assert U * m.coords == m.coords * T and all(t.q == 1 for t in U) and abs(U.det()) == 1
assert U * M * U.T == M and U * R == R * U
assert p0 * T == p1
assert A * m.theta[:2, :2] == m.theta[:2, :2] * A and A.det() == 1
o = f.orbifold(m, a, "Z6-II")
hh = sp.Matrix([o.h]) * m.coords
hh[:, 6:12] = sp.zeros(1, 6)
hv = (hh + delta) * m.form * m.coords.T * M.inv() + s
assert all(t.q == 1 for t in (hv * U - hv) * M * F.T)
# All four external states in both terms are unique projected weight/spin states.
for qmat in [q0, q1]:
    assert not any(sp.ones(1, 4) * qmat)
    assert qmat * G.inv() * qmat.T == sp.eye(4) * sp.Rational(4, 3) - sp.ones(4) * sp.Rational(1, 3)
    for i, sec in enumerate((1, 1, 1, 3)):
        r0 = (
            (-sp.S.Half, sp.Rational(1, 3), sp.Rational(1, 6), 0)
            if sec == 1
            else (-sp.S.Half, 0, sp.S.Half, 0)
        )
        n = sum(
            n
            for (q, r, p), n in spec[sec].items()
            if tuple(map(sp.Rational, q)) == tuple(qmat.row(i)) and tuple(map(sp.Rational, r)) == r0
        )
        assert n == 1
print("Exact symmetry relates both quartic charge sets, fixes third/fourth", flush=True)
