"""The N = 0 three-family model of sixa-exchange (Z6-I times (-1)^F) in the terms of parity-of-q:
content of 3 P (U and theta^2) and A (theta and theta^3); N = 0 index = 3 P - A,
N = 1 index = 3 P + A.
Run: python FILE
"""
import json
from pathlib import Path

import e6_sixa_second as sec
import e6_sixa_twists as tw
import e6_z6i_scan as sc
import numpy as np

x = json.loads((Path(__file__).parents[1] / "data/e6_sixa.json").read_text())[
    "two extra shifts of order 2"]["three families"]
h, d1, d2 = (np.array(x[k]) / 216 for k in ("216 h", "216 d1", "216 d2"))
sp = sc.space(x["case"])
lat = sec.Lattice2(sp, d1, d2)
r = sc.unbroken(lat, h)
famb, feu = lat.f_vectors()
t = famb @ sc.G24 @ h
fr = sc.frames(r, feu[np.abs(t - np.round(t)) < 1e-6])
fr = [w for w, k in zip(fr, sc.roots_in_span(r, fr), strict=True) if k == 8]
q, a, b = tw.split(lat.make(h))
q = sc.euclid(q)
print("D1", lat.d1)
wa, wb = (sc.weight_counts(q, 2 * n, fr) / 2 for n in (a, b))
for y, z in {(tuple(y), tuple(z)) for y, z in zip(wa.tolist(), wb.tolist(), strict=True)}:
    y, z = np.array(y), np.array(z)
    print("3P", z, "A", y, "N = 0:", z - y, "N = 1:", z + y, "k_P", (z[2] - z[0]) / 3)
