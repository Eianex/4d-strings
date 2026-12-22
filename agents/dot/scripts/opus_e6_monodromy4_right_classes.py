"""Right-moving kappa and rho bilinear class labels, following R6016."""

import argparse
import pickle
from collections import Counter

import sympy as sp
from opus_e6_monodromy4_toral import R, delta, m, s

from strings4d import front_b25 as f
from strings4d.leech import _int_row_reduce

p = argparse.ArgumentParser()
p.add_argument("input", help="trusted toral output")
p.add_argument("--output")
args = p.parse_args()
with open(args.input, "rb") as fh:
    data = pickle.load(fh)
j = next(j for j in data if j[0] == (0, 0, 1, 0, 1, 1))
I = sp.eye(28)
M = m.gram
F = j[3]
G = F * M * F.T
assert F * R == F
print("detI", G.det(), "rank", F.rows, flush=True)
z = sp.symbols("z")
cp = sp.Poly(R.charpoly(z).as_expr(), z)
while cp.eval(1) == 0:
    cp = sp.Poly(sp.quo(cp.as_expr(), z - 1), z)
print("det prime", cp.eval(1), flush=True)
assert cp.eval(1) == G.det() == 3072


def row_reduce(a):
    h, u, r = _int_row_reduce(a.tolist())
    return sp.Matrix(h[:r]), sp.Matrix(u[:r]), sp.Matrix(u[r:])


def solve_mu(nu, hh, uu):
    c, v = sp.zeros(1, hh.rows), nu
    for i in range(hh.rows):
        j = next(j for j in range(hh.cols) if hh[i, j])
        c[i] = v[j] / hh[i, j]
        v -= c[i] * hh[i, :]
    assert not any(v) and all(t.q == 1 for t in c)
    return c * uu


h, u, _ = row_reduce(M * F.T)
lam = h.inv() * u
assert all(x.q == 1 for x in lam) and lam * M * F.T == sp.eye(F.rows)
red = row_reduce(I - R)[:2]
ainv = m.form * m.coords.T * M.inv()
ta = m.theta


def right(w):
    return m.coords * sp.diag(sp.eye(24), w) * ainv


def bilinear(aut):
    assert (
        all(t.q == 1 for t in aut) and aut * M * aut.T == M and aut * R == R * aut and F * aut == F
    )
    rows = []
    for a in range(F.rows):
        mu = solve_mu(lam[a, :] * aut - lam[a, :], *red)
        rows.append([(-x) % 1 for x in mu * M * F.T * G.inv()])
    B = sp.Matrix(rows)
    assert (B - B.T).applyfunc(lambda x: x % 1).is_zero_matrix
    return B


kappa = right(sp.diag(ta[:2, :2], sp.eye(4)))
rho = right(sp.diag(sp.eye(2), (ta[2:, 2:]) ** 3))
T = bilinear(R)
assert (T - G.inv()).applyfunc(lambda x: x % 1).is_zero_matrix
B3 = bilinear(kappa)
B2 = bilinear(rho)
print("denom", sp.ilcm(*(t.q for t in B3)), sp.ilcm(*(t.q for t in B2)), flush=True)
b3 = sp.Matrix(B3 * 3).applyfunc(lambda x: x % 3)
c = next(b3.row(j) for j in range(F.rows) if any(b3.row(j)))
assert any((b3 - k * c.T * c).applyfunc(lambda x: x % 3).is_zero_matrix for k in (1, 2))
print("c3", list(c), flush=True)
b2 = sp.Matrix(B2 * 2).applyfunc(lambda x: x % 2)
u, v = sorted({tuple(b2.row(j)) for j in range(F.rows) if any(b2.row(j))})[:2]
u, v = sp.Matrix([u]), sp.Matrix([v])
assert (b2 - u.T * v - v.T * u).applyfunc(lambda x: x % 2).is_zero_matrix
print("c2", list(u), list(v), flush=True)
a = j[0]
o = f.orbifold(m, a, "Z6-II")
hh = sp.Matrix([o.h]) * m.coords
hh[:, 6:12] = sp.zeros(1, 6)
hv = (hh + delta) * m.form * m.coords.T * M.inv() + s
h = F * M * hv.T
labels = []
for (q, r, p), n in j[1][1].items():
    if r[0] != -sp.S.Half:
        continue
    q = sp.Matrix(q)
    nn = q - h
    assert all(t.q == 1 for t in nn)
    labels.append((tuple(q), int((c * nn)[0]) % 3, int((u * nn)[0]) % 2, int((v * nn)[0]) % 2, n))
print("theta1 right classes", Counter((a, b, c) for q, a, b, c, n in labels), flush=True)
assert len(labels) == 81 and all(n == 1 for q, a, b, c, n in labels)
assert len({q for q, a, b, c, n in labels}) == 81
assert Counter((a, b, c) for q, a, b, c, n in labels) == {
    (a, b, c): 9 for a in range(3) for b, c in [(0, 0), (1, 0), (1, 1)]
}
roots = {
    tuple(map(sp.Rational, q))
    for (q, r, p), n in j[1][0].items()
    if r[0] == 1 and not any(r[1:]) and any(q)
}
for row, mod in [(c, 3), (u, 2), (v, 2)]:
    assert all((row * sp.Matrix(q))[0] % mod == 0 for q in roots)
assert (c * h)[0] == -1
for sec, S in j[1].items():
    for q, r, p in S:
        if r[0] != -sp.S.Half or sec == 1:
            continue
        assert (c * sp.Matrix(q))[0] % 3 == 0
if args.output:
    with open(args.output, "wb") as f:
        pickle.dump((c, u, v, h, labels), f)
