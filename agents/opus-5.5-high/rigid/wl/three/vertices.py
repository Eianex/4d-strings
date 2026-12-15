# ruff: noqa
"""Phase-frame vertices of model 12 (for the twist/H charge test and astra's block rule)."""
import pickle, time
import sympy as sp
from common import *
from strings4d.niemeier_a5d4_cubic import PhaseVertices
t0 = time.time()
dyn, a = THREE[12]
d = D['A8^3', dyn, a]
m = W.model('A8^3', d['u'], d['w'])
b1, g1 = W.invariant_data(m)
left = b1[:, :24]
ph = PhaseVertices(m, sp.Matrix([a]) * left / 6)
verts = {}
for k in range(1, 6):
    for v in ph.matter_vertices(k):
        q = tuple(fr(x) for x in sp.Matrix([v.left]) * m.form[:24, :24] * left.T)
        verts.setdefault(q, []).append((k, v))
print('vertices', sum(len(x) for x in verts.values()), 'charges', len(verts), f'{time.time()-t0:.0f}s')
M, _ = load(dyn, a)
fs = set(M.fields)
print('fields covered', len(fs & set(verts)), 'of', len(fs), '; vertex charges not fields', len(set(verts) - fs))
pickle.dump({q: [(k, tuple(v.left), tuple(v.right), tuple(v.scalar_h)) for k, v in vs] for q, vs in verts.items()}, open(HERE / 'verts12.pkl', 'wb'))
