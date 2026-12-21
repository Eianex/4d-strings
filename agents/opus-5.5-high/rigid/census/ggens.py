# ruff: noqa  (scratch: generators of G from PARI qfauto)
"""For a Niemeier lattice, compute O(L) with PARI qfauto, check its order against SPLAG Table 16.1,
and reduce every generator sigma to its chamber part g = w sigma (w a Weyl element with
w sigma rho = rho), a permutation of the simple roots. Prints the permutations (G_GENERATORS).
Usage: python ggens.py NAME [NAME...]"""
import sys, time
import numpy as np
import sympy as sp
import cypari2
from strings4d.niemeier_glue import GLUE, G_ORDER, niemeier, weyl_order
import strings4d.rigid_lattice_census as C

pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)


def from_pari(M):
    r, c = int(pari.matsize(M)[0]), int(pari.matsize(M)[1])
    return sp.Matrix([[int(M[i, j]) for j in range(c)] for i in range(r)])


for name in sys.argv[1:]:
    t0 = time.time()
    basis, form = niemeier(name)
    g0 = basis * form * basis.T
    G0 = pari.matrix(24, 24, [int(x) for x in g0])
    T = from_pari(pari.qflllgram(G0))
    blll = T.T * basis
    gl = blll * form * blll.T
    aut = pari.qfauto(pari.matrix(24, 24, [int(x) for x in gl]))
    order = int(aut[0])
    W = 1
    for k, n in GLUE[name][0]:
        W *= weyl_order(k, n)
    assert order == W * G_ORDER[name], (order, W * G_ORDER[name])
    print(name, 'qfauto ok', f'{time.time()-t0:.0f}s', flush=True)
    d, _, c, _, _ = C.scaled(name)
    bi = blll.inv()
    rho = form.inv() * sp.ones(24, 1)
    den = int(sp.ilcm(*[sp.Rational(x).q for x in rho]))
    perms = []
    for k in range(len(aut[1])):
        M = from_pari(aut[1][k])
        R = bi * M.T * blll                       # row action in root coordinates
        rows = [np.array([int(x * d) for x in (sp.eye(24).row(i) * R)], dtype=np.int64) for i in range(24)]
        x = np.array([int(v * den) for v in (rho.T * R)], dtype=np.int64)
        _, imgs = C.dominate(x, np.eye(24, dtype=np.int64), c, den, rows)
        perm = []
        for r in imgs:
            nz = np.nonzero(r)[0]
            assert len(nz) == 1 and r[nz[0]] == d, r
            perm.append(int(nz[0]))
        perms.append(tuple(perm))
    from sympy.combinatorics import Permutation, PermutationGroup
    n = PermutationGroup([Permutation(list(p)) for p in perms]).order()
    gens = C.small_generating_set(perms)
    assert all(C.preserves_lattice(name, p) for p in gens)
    print(name, '|G| =', n, 'expected', G_ORDER[name], f'{time.time()-t0:.0f}s', flush=True)
    print(f'    "{name}": {gens},', flush=True)
