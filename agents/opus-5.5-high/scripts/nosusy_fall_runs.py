# ruff: noqa: E501
"""Six descents for each of the two parents of the seven strings, up to the first contact with the tachyon wall  (task nosusy-fall).   Run: python FILE OUT.json"""

import json
import sys

import nosusy_fall_descent as fd
import nosusy_fall_lattice as nf
import numpy as np
from nosusy_fall_table import Type

out = []
for name, kinds, a2 in (("A5 A5 D5 | 1 1", ("A5", "A5", "D5"), [1, 1]), ("A5 A5 A5 | 1 0", ("A5", "A5", "A5"), [1, 0])):
    f = Type(kinds, a2, 0)
    rng = np.random.default_rng(3)
    P0 = f.slope(nf.eight(9.0))[0]
    for _ in range(6):
        w = rng.normal(size=3) + 1j * rng.normal(size=3)
        w *= 0.08 / np.linalg.norm(w)
        o, _ = fd.fall(f, w, n=14, tell=lambda *a, **k: None)
        c = next(r for r in o if r[3] < 3e-3)
        r = dict(
            h=name,
            start=[[round(z.real, 4), round(z.imag, 4)] for z in w],
            distance=round(c[0], 3),
            dP=round(c[1] - P0, 1),
            dV=round(-(c[1] - P0) / 6 / (2 * np.pi) ** 4, 5),
            gradient=round(c[2], 0),
            monotone=bool(all(b[1] > a[1] for a, b in zip(o, o[1:], strict=False) if b[0] <= c[0])),
        )
        out.append(r)
        print(r, flush=True)
open(sys.argv[1], "w").write("[\n" + ",\n".join(json.dumps(r) for r in out) + "\n]\n")
