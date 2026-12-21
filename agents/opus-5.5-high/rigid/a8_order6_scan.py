# ruff: noqa  (scratch scan script, see README.md)
from pathlib import Path
import sys, time, random, pickle
_ROOT = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(_ROOT / 'src')); sys.path.insert(0, str(_ROOT / 'tests'))
import sympy as sp
from collections import Counter
from strings4d.niemeier_a8 import ComponentCycle, FrameAction
from strings4d.niemeier_a8_model import GluedModelA8
from strings4d.niemeier_e6_shift import shift_counts
from strings4d.z6ii_flat import left_handed_with_r
import test_a8_colour_dynamics as cd
sf, v = cd._model()
model = sf.m
class InnerModel(GluedModelA8):
    @property
    def element(self):
        return self.action()[:24, :24]
sh = InnerModel(model.ku, model.kw, FrameAction(1, (ComponentCycle(1, (1,) * 9),) * 3))
A, R = pickle.load(open(str(Path(__file__).with_name('a8_central.pkl')), 'rb'))
gens = [tuple(int(x) % 6 for x in A.row(i)) for i in range(A.rows)]
group = {(0,) * 22}
frontier = [(0,) * 22]
while frontier:
    nxt = []
    for x in frontier:
        for g in gens:
            y = tuple((a + b) % 6 for a, b in zip(x, g))
            if y not in group:
                group.add(y); nxt.append(y)
    frontier = nxt
print('central group size', len(group), flush=True)
out = open(str(Path(__file__).with_name('a8_order6_scan.log')), 'a')
seen = set()
todo = []
for a in sorted(group):
    if any(x % 3 for x in a) and any(x % 2 for x in a):  # order 6
        neg = tuple((-x) % 6 for x in a)
        if neg in seen: continue  # -a gives the conjugate spectrum
        seen.add(a); todo.append(a)
print('order-6 shifts up to sign', len(todo), flush=True)
# resume: skip shifts already in the log; skip shifts that fail level matching (a.g1.a != 0 mod 12),
# which are not consistent models (notes/d4-rigidity.md section 5)
from strings4d.z6ii_chirality import invariant_basis
_, g1 = invariant_basis(sh, 1)
logp = Path(__file__).with_name('a8_order6_scan.log')
done = {line.split(')')[0] + ')' for line in open(logp)} if logp.exists() else set()
todo = [a for a in todo if str(a) not in done and (sp.Matrix([a]) * g1 * sp.Matrix(a))[0] % 12 == 0]
print('remaining level-matched', len(todo), flush=True)
for a in todo:
    t = time.time()
    try:
        counts = {k: shift_counts(sh, a, k) for k in (1, 2, 3)}
    except AssertionError as e:
        out.write(f'{a} inconsistent\n'); out.flush(); continue
    fields = left_handed_with_r(counts)
    qs = Counter(tuple(q) for q, tw, r in fields)
    net = sum(abs(n - qs.get(tuple(-x for x in q), 0)) for q, n in qs.items())
    out.write(f'{a} fields {len(fields)} net {net} tw {dict(Counter(tw for _, tw, _ in fields))} {time.time()-t:.0f}s\n'); out.flush()
out.write('DONE\n'); out.flush()
