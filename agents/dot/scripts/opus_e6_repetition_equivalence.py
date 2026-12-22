"""Finite-lattice checks for the E6 outer replacement conjugacy.

Run using the Opus-b R5031 checkout on PYTHONPATH. The proof also uses
Kac's finite-order classification and the rank-one current normalizer
argument explained in OPUS-E6-REPETICION-HIPERCARGA.md.
"""

import os
from collections import Counter

import sympy as sp
from opus_e6_repetition_currents import model
from opus_two_codes_ternary_cycle import lifts
from strings4d.niemeier_completion import GluedModelNiemeier
from sympy import ZZ
from sympy.matrices.normalforms import smith_normal_form

from strings4d import front_b39 as f39
from strings4d import z6ii_chirality as z6
from strings4d.leech import _int_row_reduce, short_vectors_exact

m = model(os.environ.get("E6_MARK", "repetition"))
M = m.gram
G = m.action_in_basis(1)
I = sp.eye(28)
W = sp.Matrix(m.element)
omega = sp.Matrix(f39.perm_matrix(f39.diagram_automorphisms("E", 6)[1]).tolist())
W[6:12, 6:12] = omega
mm = GluedModelNiemeier(m.name, m.ku, m.kw, W)
H = mm.action_in_basis(1)
assert mm.coords == m.coords and mm.g_cubed_even()
B = sp.Matrix(28, 28, lambda i, j: M[i, j] if i > j else (M[i, i] / 2 if i == j else 0))
alpha, _, _, _ = lifts(M, G, I)
beta, _, _, _ = lifts(M, H, I)
dg = (G * B * G.T - B).applyfunc(lambda x: int(x) % 2)
dh = (H * B * H.T - B).applyfunc(lambda x: int(x) % 2)


def sign(d, a, r):
    return (
        sum(a[i] * r[i] for i in range(28))
        + sum(d[i, j] * r[i] * r[j] for i in range(28) for j in range(i + 1, 28))
    ) % 2


def diff(r):
    return (sign(dg, alpha, r) - sign(dh, beta, r)) % 2


pat = sp.zeros(6, 30)
pat[:, 6:12] = sp.eye(6)
E = pat * m.form * m.coords.T * M.inv()
assert E * m.coords == pat and all(x.q == 1 for x in E)
D = smith_normal_form(E, domain=ZZ)
assert [abs(D[i, i]) for i in range(6)] == [1] * 6
e = E * M * E.T
assert e.det() == 3 and abs(M.det()) == 1
_, U, r = _int_row_reduce((M * E.T).tolist())
assert r == 6
C = sp.Matrix(U[r:])
assert C * M * E.T == sp.zeros(22, 6)
assert abs((C * M * C.T).det()) == 3 and abs(sp.Matrix.vstack(E, C).det()) == 3
assert C * G == C * H
c = next(E0 for E0 in e.inv().tolist() if any(x.q != 1 for x in E0))
assert all(x.q == 1 for x in sp.Matrix([c]) * (m.element[6:12, 6:12] + sp.eye(6)))
assert all(x.q == 1 for x in sp.Matrix([c]) * (omega + sp.eye(6)))
# complement sign character; trivial on fixed lattice. Explicit rational torus coboundary.
ell = sp.Matrix([diff(C.row(i)) for i in range(22)])
assert all(
    diff(C.row(i) + C.row(j)) == (ell[i] + ell[j]) % 2 for i in range(22) for j in range(i + 1, 22)
)
T = C * (G - I)
_, UU, r = _int_row_reduce(T.tolist())
UU = sp.Matrix(UU)
assert UU[r:, :] * T == sp.zeros(22 - r, 28)
z = UU * ell / 2
assert all(x.q == 1 for x in z[r:])
A = sp.Matrix.vstack((UU * T)[:r, :] * M, E * M)
rhs = sp.Matrix(list(z[:r]) + [0] * 6)
u, p = A.gauss_jordan_solve(rhs)
u = u.subs({v: 0 for v in p})
assert E * M * u == sp.zeros(6, 1)
assert all(x.q == 1 for x in C * (G - I) * M * u - ell / 2)
print(
    "E6,C det",
    e.det(),
    (C * M * C.T).det(),
    "index",
    abs(sp.Matrix.vstack(E, C).det()),
    "torus denominator",
    sp.ilcm(*(x.q for x in u)),
    flush=True,
)
# Candidate theta' acts as omega exp(2pi i lambda) with lambda=2delta.
lam = sp.Matrix([[0, 1, 0, 2, 0, 0]]) * sp.Rational(2, 3)
assert lam * omega == lam and all(x.q == 1 for x in 3 * lam)
roots = {tuple(v) for v in short_vectors_exact(e.tolist(), 2) if any(v)}
orbits = []
todo = set(roots)
while todo:
    r = todo.pop()
    v = tuple(sp.Matrix([r]) * omega)
    todo.discard(v)
    orbits.append((r,) if v == r else (r, v))
# Standard sign lift is positive on fixed vectors and has product+1 on 2 cycles.
ph = Counter({0: 4, 3: 2})
projected = set()
for orb in orbits:
    q = sum(6 * (lam * e * sp.Matrix(v))[0] for v in orb)
    assert q.q == 1
    phases = [k for k in range(6) if (len(orb) * k - q) % 6 == 0]
    ph.update(phases)
    if 0 in phases:
        p = sum((sp.Matrix([v]) for v in orb), sp.zeros(1, 6)) / len(orb)
        assert any(p) and tuple(p) not in projected
        projected.add(tuple(p))
assert [ph[i] for i in range(6)] == [16, 9, 18, 8, 18, 9]
left = set(projected)
ty = []
while left:
    part = [left.pop()]
    for r in part:
        now = {s for s in left if (sp.Matrix([r]) * e * sp.Matrix(s))[0]}
        part.extend(now)
        left -= now
    ty.append(
        (
            len(part),
            sp.Matrix(part).rank(),
            tuple(sorted(set((sp.Matrix([r]) * e * sp.Matrix(r))[0] for r in part))),
        )
    )
assert sorted(ty) == [(6, 2, (1,)), (6, 2, (2,))]
print("candidate E6 theta phases", ph, "root factors", ty, flush=True)

# The old shift is entirely in the complementary fixed lattice,
# hence has no phase on the E6 modules before the inner conjugation.

f0, _ = z6.invariant_basis(m, 1)
assert not any(f0[:, 6:12])
# Recheck the two Weyl factors used by the toral converter and their
# action on every lattice generator, independently of spectra.
aa = []
for j in (0, 2):
    for root in ((-1, -1, -1, -2, -2, -1), (1, 0, 0, 0, 0, 0)):
        v = sp.zeros(1, 30)
        v[:, 6 * j : 6 * j + 6] = sp.Matrix([root])
        a = v * m.form * m.coords.T * M.inv()
        assert a * m.coords == v and all(x.q == 1 for x in a)
        assert (a * M * a.T)[0] == 2
        aa.append(a)

reflections = [I - M * a.T * a for a in aa]
for a, t in zip(aa, reflections, strict=True):
    # q_a(r) = (r.a) epsilon_exponent(a,r). Its polarization
    # is exactly t B t^T - B (mod 2).
    lin = M * a.T
    pol = B.T * a.T
    d = (lin * pol.T + pol * lin.T - (t * B * t.T - B)).applyfunc(lambda x: x % 2)
    assert d.is_zero_matrix
rot = sp.prod(reflections)
R = rot.inv() * H
J = sp.Matrix.vstack(*aa, *(a * R for a in aa[2:]))
assert J * M * J.T == sp.diag(*([sp.Matrix([[2, -1], [-1, 2]])] * 3))
assert all(a * R == a for a in aa[:2])
assert all(a * R**2 == a for a in aa[2:])
assert sp.Matrix.vstack(J, J * H).rank() == 6
assert (J * H - J).rank() == 6
assert not any(J * M * E.T)
print("Two A2 Weyl products; three orthogonal A2 systems; no fixed shift on their span", flush=True)
