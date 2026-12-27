"""Lattice/root and mass-shell certificate for one physical cubic."""

import argparse
import pickle

import sympy as sp
from opus_e6_monodromy4_toral import R, m

p = argparse.ArgumentParser()
p.add_argument("input", help="trusted toral output")
args = p.parse_args()
with open(args.input, "rb") as f:
    data = pickle.load(f)
a, spec, gram, F = next(j for j in data if j[0] == (0, 0, 1, 0, 1, 1))
G = sp.Matrix(gram.tolist())
M = m.gram
q0, q1, q2 = (
    sp.Matrix(q)
    for q in (
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -1, 1],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, -1],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0],
    )
)
alpha = q0.T * G.inv() * F
assert all(x.q == 1 for x in alpha) and alpha * R == alpha
assert not any((alpha * m.coords)[:, 24:]) and (alpha * M * alpha.T)[0] == 2
assert not any(q0 + q1 + q2)
Q = sp.Matrix.hstack(q0, q1, q2)
assert Q.T * G.inv() * Q == sp.Matrix([[2, -1, -1], [-1, 1, 0], [-1, 0, 1]])
r0 = (-sp.S.Half, sp.S.Half, -sp.S.Half, sp.S.Half)
r3 = (-sp.S.Half, 0, sp.S.Half, 0)
for k, q, r in [(0, q0, r0), (3, q1, r3), (3, q2, r3)]:
    got = sum(
        n
        for (qq, rr, _), n in spec[k].items()
        if tuple(map(sp.Rational, qq)) == tuple(q) and tuple(map(sp.Rational, rr)) == r
    )
    assert got == 1
# The left residual involution has 8 real anti-periodic bosons.
# Right theta^3 has four real anti-periodic bosons, A2 fixed.
assert len((R**3 + sp.eye(28)).nullspace()) == 12
assert len((m.theta**3 + sp.eye(6)).nullspace()) == 4
assert sp.Rational(8, 16) + sp.S.Half == 1
assert sp.Rational(4, 16) + sum(t * t for t in r3) / 2 == sp.S.Half
print(
    "fixed pure-left norm2 root",
    list(alpha),
    "two massless twisted ground states, Gram",
    Q.T * G.inv() * Q,
    flush=True,
)
