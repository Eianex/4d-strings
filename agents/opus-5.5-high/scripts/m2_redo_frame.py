# ruff: noqa: E501
"""Signs of the multiplets in MAP.pkl (real_w_map.py build) chosen so that the exact coefficients are those of data/real_w_second_export_A4.json.gz (task m2-redo).

The signs of the fields are a convention that changes from run to run; the stored points need the frame of the stored W.
Run in agents/opus-5.5-high: python scripts/FILE LABELS TERMS MAP.pkl OUT.pkl
"""

import gzip
import json
import pickle
import sys
from collections import Counter

import m2_redo_w as mw
import numpy as np


def main(labels, terms, mapp, out):
    p, ex = mw.setup(labels, terms, mapp)
    c = p.c
    d = json.load(gzip.open("data/real_w_second_export_A4.json.gz"))
    w = {tuple(sorted(d["fields"][i] for i in t)): complex(float(v[0]), float(v[1])).real for t, v, k, _ in d["W"] if k == "exact"}
    n = len(c.d["mult"])
    rows = []
    for f in mw.monomials(p):
        v = ex.value(f)
        if v is not None and abs(v) > 1e-9:
            y = w[tuple(sorted(c.name[j] for j in f))]
            assert abs(abs(v) - abs(y)) < 1e-6, f
            r = np.zeros(n + 1, np.int64)
            for i, k in Counter(c.comp[j][0] for j in f).items():
                r[i] = k % 2
            r[n] = int(v.real * y < 0)
            rows.append(r)
    m, piv = np.array(rows), []
    for col in range(n):
        k = next((k for k in range(len(piv), len(m)) if m[k, col]), None)
        if k is None:
            continue
        m[[len(piv), k]] = m[[k, len(piv)]]
        for z in range(len(m)):
            if z != len(piv) and m[z, col]:
                m[z] ^= m[len(piv)]
        piv.append(col)
    assert not m[len(piv) :, n].any(), "the two tables differ by more than signs of the fields"
    s = {col: int(m[k, n]) for k, col in enumerate(piv)}
    print("multiplets with the sign changed", [i for i, v in s.items() if v])
    with open(mapp, "rb") as h:
        z = pickle.load(h)
    for j, (i, _) in enumerate(c.comp):
        if s.get(i):
            z["vec"][j] = {k: -v for k, v in z["vec"][j].items()}
            if j in z["comps"]:
                z["comps"][j] = [(q, {k: -v for k, v in x.items()}) for q, x in z["comps"][j]]
    with open(out, "wb") as h:
        pickle.dump(z, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
