"""Contents by sector of the readings outside SU(5) (task parity-of-q): sample of stored lattices.

For each reading: weight counts (Q, u, d, L, e) of P = U + T2 (B part), T1 and T3, and the content.
Run: python FILE OUT.json TYPES STEP [START]   (types "0,3,7" of data/e6_z6i_class.json)
"""
import json
import sys
from collections import Counter
from pathlib import Path

import e6_z6i_index as zi
import e6_z6i_scan as sc
import e6_z6i_types as ty
import numpy as np

DATA = Path(__file__).parents[1] / "data/e6_z6i_class.json"


def parts(m):
    """{sector: (euclidean charges, net number)}; both signs of a charge apart."""
    out = {}

    def add(k, q, n):
        a = out.setdefault(k, ([], []))
        a[0].append(q)
        a[1].append(np.broadcast_to(n, len(q)).astype(float))
    for k in range(m.m):
        q, hh, fx = m.sector(0, k)
        g = np.abs(zi.frac(2 * hh) - 1 / 3) < 1e-4
        sg = np.where(np.abs(zi.frac(hh) - 1 / 6) < 1e-4, .5, -.5)
        add("U", q[g], (1.5 + np.where(fx, sg, 0))[g])
        q, hh, fx = m.sector(2, k)
        add("T2", q, 1.5 + np.where(fx, zi.C2 * np.cos(6 * np.pi * hh) / 2, 0))
        add("T1", m.sector(1, k)[0], 1)
    q, hh, k2 = m.theta3()
    add("T3", q, np.array([zi.C3.get(int(t), 0) for t in m.phase3(hh, k2)], float) / 2)
    return {k: (sc.euclid(np.vstack(a)), np.concatenate(b)) for k, (a, b) in out.items()}


def main(out, which, step, start=0):
    d = json.loads(DATA.read_text())["invariant lattices"]
    res = Counter()
    ex = {}
    for t in map(int, which.split(",")):
        rec = d[t]
        case, p, c = rec["case A"] or rec["case B"]
        for head, lat, hs in ty.source([t], {t: (case, p, c)}, {t: rec["roots"]}):
            famb, feu = lat.f_vectors()
            n0 = len(res)
            for h in hs[start::step]:
                fh = famb @ sc.G24 @ h
                good = np.abs(fh - np.round(fh)) < 1e-6
                r = sc.unbroken(lat, h)
                fr = sc.frames(r, feu[good]) if good.any() else []
                fr = [w for w, k in zip(fr, sc.roots_in_span(r, fr), strict=True) if k == 8
                      ] if fr else []
                if not fr:
                    continue
                m = zi.Model(case, h, lat.delta, lat.m)
                m.dd = lat.d1
                pt = parts(m)
                wc = {k: sc.weight_counts(q, 2 * n, fr) for k, (q, n) in pt.items()}
                q, n = sc.net_index(m)
                for i, w in enumerate(fr):
                    sm, only = sc.is_exact(sc.reading(q, n, w))
                    row = tuple(tuple(int(x) for x in wc[k][i]) for k in ("U", "T2", "T1", "T3"))
                    tot = np.sum(row, 0)
                    j = next((x for x in tot if x), 1)
                    row = tuple(tuple(int(np.sign(j)) * x for x in y) for y in row)
                    key = (t, only, row)
                    res[key] += 1
                    ex.setdefault(key, np.round(216 * h).astype(int).tolist())
            print(t, head["roots"], "h", len(hs[start::step]), "new", len(res) - n0, flush=True)
    json.dump([[*k, v, ex[k]] for k, v in res.items()], open(out, "w"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *map(int, sys.argv[3:]))
