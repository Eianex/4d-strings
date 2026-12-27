"""The model with six net families (row 193 of data/e6_sixa.json, order 2; task sixa-exchange).

Gauge factors of colour, weak force and the hidden groups, roots with hypercharge outside the
Standard Model (none), what survives if every Standard Model singlet has a vev (group theory only,
no D- or F-terms), Y . Tr q, and the left-handed content by sector: ((colour labels, 2 T), 6 Y,
4 k p^2 under SU(4)_1 and SU(4)_2: 3 for a 4, 4 for a 6), counting weights of the hidden groups.
Needs the files named in e6_sixa_shifts.py. Run: python FILE
"""

import json
from collections import Counter
from pathlib import Path

import e6_z6i_index as zi
import e6_z6i_scan as s
import numpy as np

DATA = Path(__file__).parents[1] / "data/e6_sixa.json"


def main():
    rows = json.loads(DATA.read_text())["extra shift of order 2"]
    x = next(r for r in rows["equal numbers of Q, u, d, L, e and nothing else"] if r["row"] == 193)
    sp, d, h = s.space(x["case"]), np.array(x["216 delta"]) / 216, np.array(x["216 h"]) / 216
    lat = s.Lattice(sp, np.round(2 * d @ sp.co).astype(int), 2)
    r = s.unbroken(lat, h)
    r = r[np.abs(r).max(1) > 1e-9]
    comp = s.components(r)
    famb, feu = lat.f_vectors()
    fh = famb @ s.G24 @ h
    m = zi.Model(x["case"], h, lat.delta, 2)
    m.dd = lat.d1
    q, n = s.net_index(m)
    lh = s.left_handed(m)
    tr = sum(k * np.array(c) for v in lh.values() for c, k in v.items())
    for w in s.frames(r, feu[np.abs(fh - np.round(fh)) < 1e-6]):
        con = s.canon(s.reading(q, n, w))
        if len(con) != 5 or {k for _, k in con} != {6.}:
            continue
        a, b, t, f = w
        y = f - (4 * a + 2 * b) / 3 - t
        names = [(f"{s.label(*c[:2])}_{c[2]}", [k for k, z in (("colour", a), ("weak", t))
                                              if np.abs(c[3] - z).max(1).min() < 1e-5],
                  "roots with Y:", int((np.abs(c[3] @ y) > 1e-5).sum())) for c in comp]
        print("factors", names, "| Y^2", round(float(y @ y), 5), "| Y.Tr q",
              round(float(tr @ y), 3))
        print("(singlet charges, roots left, rank left)", s.breaking(lh, r, w))
        planes = [(np.linalg.svd(c[3])[2][:3], c[2]) for c in comp if len(c[3]) == 12]
        for sec, v in lh.items():
            out = Counter()
            for c, k in v.items():
                c = np.array(c)
                lab = tuple(round(float(2 * c @ z)) for z in (a, b, t))
                six = round(float(6 * c @ f)) - 4 * lab[0] - 2 * lab[1] - 3 * lab[2]
                if min(lab) >= 0:
                    out[lab, six, tuple(round(float(4 * k2 * ((u @ c)**2).sum()))
                                        for u, k2 in planes)] += k
            print(sec, {str(k): v for k, v in sorted(out.items())})
        return


if __name__ == "__main__":
    main()
