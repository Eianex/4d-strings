# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
from fractions import Fraction as F
import test_rigid_vi_three as vt
_INV = {}
def orbit(e, core, lams, cap=3000):
    D = len(e.t)
    if id(e) not in _INV:
        gram = [[vt._ip(a, b) for b in e.t] for a in e.t]
        _INV[id(e)] = [r[D:] for r in vt._rref([gram[i] + [F(int(i == j)) for j in range(D)] for i in range(D)], 2 * D)[0]]
    inv = _INV[id(e)]
    def dot(x, y):
        return sum(x[i] * inv[i][j] * y[j] for i in range(D) for j in range(D) if x[i] and y[j])
    key = {(k, mu): i for i, (k, mu, _) in enumerate(e.eff)}
    start = frozenset((e.eff[i][0], e.eff[i][1]) for i in core)
    seen, todo = {start}, [start]
    while todo and len(seen) < cap:
        cur = todo.pop()
        for lam in lams:
            ll = dot(lam, lam)
            img = frozenset((k, tuple(a - 2 * dot(mu, lam) / ll * b for a, b in zip(mu, lam))) for k, mu in cur)
            if img not in seen and all(x in key for x in img):
                seen.add(img); todo.append(img)
    return {tuple(sorted(key[x] for x in o)) for o in seen}
