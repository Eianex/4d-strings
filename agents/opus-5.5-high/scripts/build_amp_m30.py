"""build-amp, M30: first new level of every pair of its odd quark fields, by the formula
level = 1 + max(P.P', R.R' - 3/4) (two left-handed) or 1 + max(-P.P', -R.R' - 1/4) (one conjugate).

Needs the stored M30 files: run with PYTHONPATH=src:agents/opus-5.5-high/scripts in a full checkout.
"""

from collections import defaultdict
from fractions import Fraction

import core_pairs
import numpy as np

s, odd = core_pairs.load30()
h = s.H - 0.5  # H charge of the fermion
assert np.allclose((s.P**2).sum(1), 2)
assert np.allclose((s.q**2).sum(1) + (h**2).sum(1), 0.75)
left = s.P @ s.P.T
right = s.q @ s.q.T + h @ h.T


def weights(i):
    """All fields joined to i by the roots of colour and of the weak force, same right charge."""
    seen, todo = {i}, [i]
    rt = np.vstack([s.colour, s.weak])
    while todo:
        x = s.P[todo.pop()] + rt
        d = np.abs(s.P[None] - x[:, None]).sum(2) < 1e-6
        same = np.abs(np.hstack([s.q, h]) - np.hstack([s.q, h])[i]).sum(1) < 1e-6
        for j in np.flatnonzero(d.any(0) & same):
            if j not in seen:
                seen.add(int(j))
                todo.append(int(j))
    return sorted(seen)


names = {}
for n in ("Q", "u", "d"):
    for i in s.comp(*core_pairs.KINDS30[n]):
        if odd[i]:
            names[int(i)] = n
w = {i: weights(i) for i in names}
print({f"{n}{i}": (int(s.k[i]), len(w[i])) for i, n in names.items()})
out = defaultdict(list)
for a, na in names.items():
    for b, nb in names.items():
        if b < a:
            continue
        x, r = left[np.ix_(w[a], w[b])], right[a, b]
        for kind, e, f in (("spin 0, A B", x, r - 0.75), ("spin 1, A anti-B", -x, -r - 0.25)):
            assert np.allclose((e - f) - np.round(e - f), 0, atol=1e-6)
            lv = Fraction(float(1 + max(e.min(), f))).limit_denominator(24)
            if 0 < lv < 1:
                pair = f"{na}{nb} sectors {int(s.k[a])}{int(s.k[b])}"
                out[lv, kind, pair].append((a, b, int((np.abs(1 + e - float(lv)) < 1e-6).sum())))
for k in sorted(out):
    print("level", k[0], k[1], k[2], "pairs (field, field, weights in the pole):", out[k])
