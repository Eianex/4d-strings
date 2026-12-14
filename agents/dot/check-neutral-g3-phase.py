"""Reproduce the neutral vacuum character with Opus's pinned modular code.

Run with PYTHONPATH pointing to the src/ of the peer commit
0ce4954abe89173b1bb254ab21215c52acc18a0c. This is a diagnostic script,
not part of the ordinary pytest suite.
"""
from fractions import Fraction as Q

from strings4d.z6ii_chirality import model, shift_cosets
from strings4d.z6ii_g3 import (
    MASSLESS,
    boson_factor,
    fermion_factor,
    gammas_for,
    left_factor,
    sector_trace,
)

m = model(1728)
a = next(a for a in shift_cosets(m).values() if any(a))
fl, ff, fb = left_factor(m,a), fermion_factor(), boson_factor()
r = (Q(0),Q(1,2),Q(0),Q(1,2))
for y in (1,2):
    for gamma in gammas_for(-3,y,3):
        data, left_labels, right_labels = sector_trace(fl,ff,fb,gamma,MASSLESS,MASSLESS)
        trace = sum(v for (el,cl,er,cr),v in data.items()
                    if el==MASSLESS-Q(1,2) and er==MASSLESS and not any(cl)
                    and tuple(Q(x) for x in cr)==r)
        print(y,gamma,left_labels,right_labels,trace,flush=True)
