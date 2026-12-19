# ruff: noqa  (scratch: the Leech background)
"""The A2(2) planes of the Leech lattice: one orbit. Certificate: |Co0| / |O(I)| = N2 / 12 with
N2 = 196560 x 4600 (every minimal vector has 4600 partners w with u.w = -2) and |O(I)| by qfauto."""
import time, pickle
from pathlib import Path
import numpy as np
import sympy as sp
import cypari2
from strings4d.leech import leech_basis

pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)
t0 = time.time()
B = sp.Matrix(np.array(leech_basis()).tolist())
g = B * B.T / 8
assert all(x.is_integer for x in g) and g.det() == 1
G = pari.matrix(24, 24, [int(x) for x in g])
T = pari.qflllgram(G); G = pari.mattranspose(T) * G * T
Tm = sp.Matrix([[int(T[i, j]) for j in range(24)] for i in range(24)])
gl = sp.Matrix([[int(G[i, j]) for j in range(24)] for i in range(24)])
mv = pari.qfminim(G, 4, None, 2)
V = np.array([[int(mv[2][i, j]) for i in range(24)] for j in range(int(pari.matsize(mv[2])[1]))], dtype=np.int64)
V = np.vstack([V, -V]); gn = np.array(gl.tolist(), dtype=np.int64)
assert len(V) == 196560 and np.all(np.einsum('ij,jk,ik->i', V, gn, V) == 4)
ips = V @ gn @ V[0]
nw = int(np.sum(ips == -2))
print('minimal vectors', len(V), 'partners of u with u.w = -2:', nw, Counter := None, f'{time.time()-t0:.0f}s', flush=True)
u = V[0]; w = V[np.nonzero(ips == -2)[0][0]]
autL = pari.qfauto(G)
co0 = int(autL[0])
print('|O(Leech)| =', co0, f'{time.time()-t0:.0f}s', flush=True)
ker = pari.matker(pari.matrix(2, 24, [int(x) for x in np.concatenate([gn @ u, gn @ w])]), 1)
K = sp.Matrix([[int(ker[i, j]) for j in range(22)] for i in range(24)])
gi = K.T * gl * K
Ti = pari.qflllgram(pari.matrix(22, 22, [int(x) for x in gi]))
gI = pari.mattranspose(Ti) * pari.matrix(22, 22, [int(x) for x in gi]) * Ti
print('det I', int(pari.matdet(gI)), 'roots of I', int(pari.qfminim(gI, 2, 0, 2)[0]), flush=True)
autI = pari.qfauto(gI)
oi = int(autI[0])
n2 = len(V) * nw
print('|O(I)| =', oi, ' |O(L)|/|O(I)| =', sp.Rational(co0, oi), ' N2/12 =', n2 // 12,
      'CERTIFIED' if sp.Rational(co0, oi) == n2 // 12 else 'MISMATCH', f'{time.time()-t0:.0f}s', flush=True)
ur = sp.Matrix([list(u)]) * Tm.T * B / 1
wr = sp.Matrix([list(w)]) * Tm.T * B / 1
pickle.dump(dict(name='Leech', u=[int(x) for x in ur], w=[int(x) for x in wr], O_I=oi, order=co0, N2=n2),
            open(Path(__file__).with_name('census_Leech.pkl'), 'wb'))
