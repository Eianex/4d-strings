# ruff: noqa  (scratch: shift classes of the Leech background)
"""I = F^perp in Leech has no roots, so every shift in (1/6) I is central and the gauge group is
U(1)^22. Count the classes mod I* of order 6 that are level matched (a G a = 0 mod 12), by CRT:
a mod 2 decides a G a mod 4 and a mod 3 decides a G a mod 3."""
import pickle, itertools
from pathlib import Path
import numpy as np
import sympy as sp
from strings4d.leech import leech_basis

d = pickle.load(open(Path(__file__).with_name('census_Leech.pkl'), 'rb'))
B = sp.Matrix(np.array(leech_basis()).tolist())
g = B * B.T / 8
u = sp.Matrix([d['u']]); w = sp.Matrix([d['w']])
# coordinates of u, w in the Leech basis
cu = u * B.inv(); cw = w * B.inv()
ker = sp.Matrix.vstack(cu * g, cw * g).T.nullspace()
from strings4d.lattice_lift import integer_kernel
K = integer_kernel(sp.Matrix.hstack((g * cu.T), (g * cw.T)))  # rows x with x g u = x g w = 0
gi = K * g * K.T
assert gi.det() == 12 and gi.rows == 22
G = np.array(gi.tolist(), dtype=np.int64)
n = 22
# p = 2
r2 = sp.Matrix(G % 2).rank(iszerofunc=lambda x: x % 2 == 0)
M2 = sp.GF(2)
from sympy.polys.matrices import DomainMatrix
def rank_mod(Mx, p):
    dm = DomainMatrix.from_list_sympy(n, n, Mx.tolist()).convert_to(sp.GF(p))
    return dm.rank()
rk2 = rank_mod(sp.Matrix(G), 2); rk3 = rank_mod(sp.Matrix(G), 3)
rad2, rad3 = 2 ** (n - rk2), 3 ** (n - rk3)
# zeros of a G a mod 4 over F2^22 by brute force in chunks
cnt = 0
bits = ((np.arange(2 ** 22)[:, None] >> np.arange(22)) & 1).astype(np.int8)
for s in range(0, 2 ** 22, 2 ** 18):
    A = bits[s:s + 2 ** 18].astype(np.int64)
    q = np.einsum('ij,jk,ik->i', A, G, A) % 4
    cnt += int(np.sum(q == 0))
n2 = (cnt - rad2) // rad2
# p = 3: diagonalise over F3
Q = sp.Matrix(G)
diag = []
Mx = [[int(x) % 3 for x in row] for row in Q.tolist()]
# congruence diagonalisation mod 3
import copy
A = [row[:] for row in Mx]; m = n; idx = list(range(n))
while True:
    piv = None
    for i in range(len(A)):
        if A[i][i] % 3:
            piv = i; break
    if piv is None:
        found = False
        for i in range(len(A)):
            for j in range(len(A)):
                if A[i][j] % 3:
                    # replace row/col i by i + j
                    for k in range(len(A)): A[i][k] = (A[i][k] + A[j][k]) % 3
                    for k in range(len(A)): A[k][i] = (A[k][i] + A[k][j]) % 3
                    found = True; break
            if found: break
        if not found: break
        continue
    a = A[piv][piv]; diag.append(a)
    inv = 1 if a == 1 else 2
    rest = [i for i in range(len(A)) if i != piv]
    newA = [[(A[i][j] - A[i][piv] * A[piv][j] * inv) % 3 for j in rest] for i in rest]
    A = newA
    if not A: break
r = len(diag); assert r == rk3
disc = 1
for x in diag: disc = disc * x % 3
if r % 2 == 0:
    nu = 1 if ((-1) ** (r // 2) * disc) % 3 == 1 else -1
    Nr = 3 ** (r - 1) + nu * 3 ** (r // 2 - 1) * 2
else:
    Nr = 3 ** (r - 1)
tot3 = Nr * 3 ** (n - r)
n3 = (tot3 - rad3) // rad3
print('rank mod 2', rk2, 'rank mod 3', rk3, '| classes mod I*:', 6 ** 22 // 12)
print('order-6 level-matched classes:', n2 * n3, '=', n2, 'x', n3, '; O(I) =', d['O_I'],
      '; so at least', -(-n2 * n3 // d['O_I']), 'inequivalent models')
