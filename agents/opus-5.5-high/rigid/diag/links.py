# ruff: noqa  -- scratch: which pairs of factors share a massless field (link fields)
import sys
sys.path.insert(0, 'tests')
import test_rigid_family_number as tf
from collections import Counter
import dlib
for cls in ('V', 'VI', 'VII'):
    f = tf._fields(dlib.SHIFTS[cls])
    cont = tf._content_irreps(f)
    pairs = Counter()
    for lab, n in cont.items():
        fs = tuple(i for i, p in enumerate(lab) if tf._fund(p))
        if len(fs) >= 2:
            pairs[fs] += n
    print(cls, {k: v for k, v in sorted(pairs.items())})
    print('   ', sorted(tf._name(l) for l in cont if sum(1 for p in l[:3] if tf._fund(p)) >= 2))
