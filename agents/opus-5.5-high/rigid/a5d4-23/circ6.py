# ruff: noqa  (scratch)
"""Lattice (coset) test of the D4 picture-changing sums: sums of m1 plane-1 and m3 plane-3 PCO
momenta lie in m1 p1 + m3 p3 + L, L = Z-span of the differences. Check the members of the alive
towers of the 68 undecided circuits (and of support 7 of R074 for comparison)."""
from a5 import *
from k1 import K1, congruence, full
from strings4d.niemeier_a5d4_cubic import RIGHT_PHASE_SIXTHS, _right_shell
from strings4d.z6ii_chirality import TWIST_V
roots = _right_shell((0,) * 7, 72)
P = {i: [r for r in roots if (sp.Rational(sum(x * y for x, y in zip(r, RIGHT_PHASE_SIXTHS)), 36) - TWIST_V[i + 1]).is_integer] for i in (0, 2)}
p1, p3 = P[0][0], P[2][0]
gens = [tuple(a - b for a, b in zip(p, p1)) for p in P[0]] + [tuple(a - b for a, b in zip(p, p3)) for p in P[2]] + [tuple(a - b for a, b in zip(p1, p3))]
G = sp.Matrix(gens)
# lattice basis via HNF of the row space
from sympy.matrices.normalforms import hermite_normal_form
H = hermite_normal_form(G.T).T   # rows span the same lattice
B = sp.Matrix([list(H.row(i)) for i in range(H.rows) if any(H.row(i))])
print('P1', P[0], 'P3', P[2]); print('rank of L', B.rows, 'P1', len(P[0]), 'P3', len(P[2]))
Binv_ok = B.rows == 7
def in_coset(m1, m3, need):
    tgt = sp.Matrix([[0, 0, 0] + list(need[3:])]) - m1 * sp.Matrix([p1]) - m3 * sp.Matrix([p3])
    try:
        x, par = B.T.gauss_jordan_solve(tgt.T)
    except ValueError:
        return False
    assert par.rows == 0
    return all(v.is_integer for v in x)
out = pickle.load(open(VPKL / 'circ2B_A54D4_23.pkl', 'rb'))
und = [o for o in out if not (list(o[4]) or o[2][0] == 'pass')]
cm = load(); vs, _ = all_vertices(cm); c = cm.singlets(E23, Y23)
tot = Counter()
for o in und:
    idx, n0 = o[0], o[1]
    S = [c[i] for i in idx]; k = K1(cm, vs, S, n0)
    items = [([], list(n0), 1)] + [([q], k.tower(q), 2) for q in sorted(cm.fset - set(S))]
    verdict = []
    for fields, n1, minv in items:
        if n1 is None: continue
        alive_res = [r for r in range(12) if congruence(*k.member(fields, [a + r * b for a, b in zip(n1, n0)])[1:]) is None]
        if not alive_res: continue
        # coset condition is periodic in t: test t over two full periods of 6 (lattice index divides... checked below)
        ok = []
        for t in range(0, 36):
            if t % 6 not in [r % 6 for r in alive_res]: continue
            n = [a + t * b for a, b in zip(n1, n0)]
            if sum(n) < minv: continue
            d, tw, h, need = k.member(fields, n)
            if all(x >= 1 for x in h) and in_coset(int(h[0]) - 1, int(h[2]) - 1, need): ok.append(t)
        verdict.append(bool(ok))
    tot[any(verdict)] += 1
    print(idx, 'towers with coset-allowed members (t < 36):', sum(verdict), 'of', len(verdict), flush=True)
print('circuits with some coset-allowed member:', tot)
