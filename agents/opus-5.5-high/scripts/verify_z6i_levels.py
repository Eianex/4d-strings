"""Exact modular engine and Hamiltonian count against the lattice index, at levels (2,1), (1,2).

For the first hit of each listed lattice in the logs of e6_z6i_levels.py, or class I of lattice T
(T:I): charges that differ by sector, N, tachyons, Green-Schwarz (printed by
verify_z6i_hamiltonian.check), and all massless vectors by sector: charged, neutral, and how many
charges have more than one vector.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;DIR_OF_Z6I_CLASS python FILE CLASS_JSON LOG T..
"""

import json
import sys
import time
from collections import Counter

import e6_z6i_levels as lv
import e6_z6i_models as mo
import e6_z6i_scan as sc
import e6_z6i_types as ty
import numpy as np
from verify_z6i_hamiltonian import check

from strings4d import front_a3 as fa
from strings4d.front_b25 import green_schwarz

NAMES = (("U", (0,)), ("T1", (1, 5)), ("T2", (2, 4)), ("T3", (3,)))


def by_class(t, i):
    sp, lat, case = lv.lattice(t)
    h = ty.h_classes(sp, lat)[i][0]
    comp = sc.components(sc.unbroken(lat, h))
    return {"type": t["type"], "class": i, "case": case, "p": lat.m,
            "216 h": np.round(216 * h).astype(int).tolist(),
            "216 delta": np.round(216 * lat.delta).astype(int).tolist(),
            "group": " x ".join(f"{sc.label(*x[:2])}_{x[2]}" for x in comp)}


def main(types, log, todo):
    rows = {}
    for line in open(log):
        r = json.loads(line)
        rows.setdefault(r["type"], r)
    for z in todo:
        t, _, i = z.partition(":")
        row = by_class(types[int(t)], int(i)) if i else rows[int(t)]
        t0 = time.time()
        orb = mo.orbifold(row)
        print(row["type"], row["class"], row["group"], flush=True)
        if types[row["type"]]["det"] == 768:                # the Hamiltonian count needs det 768
            spec = check(orb, "")
        else:
            spec = fa.spectrum(orb)
            print("  N", fa.supersymmetries(orb, spec), "Green-Schwarz", green_schwarz(orb, spec))
        base = np.array(orb.base.tolist(), float)[:, :24]
        gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))

        bas = 36 * sc.euclid(sc.proj(lv.lattice(types[row["type"]])[1].b)).T

        def whole(x, bas=bas):                              # exact key: 36 q.b is an integer
            k = np.array(x) @ bas
            assert np.abs(k - np.round(k)).max() < 2e-2
            return tuple(np.round(k).astype(int).tolist())

        def key(ch, m=gi @ base):
            return whole(sc.euclid(sc.proj(np.array([float(t) for t in ch]) @ m))[0])
        ref = {}
        for name, ks in NAMES:
            ref[name] = c = Counter()
            for k in ks:
                for (ch, r, _), n in spec[k].items():
                    if r[0] == -mo.nc.HALF and any(ch):
                        c[key(ch)] += n
        vec = {}
        for k, d in fa.gauge_bosons(spec).items():
            n = list(d.items())
            vec[str(k)] = {"charged": sum(m for c, m in n if any(c[0])),
                           "neutral": sum(m for c, m in n if not any(c[0])),
                           "charges with several": sum(m > 1 for c, m in n if any(c[0]))}
            for c, m in n:                                     # one gaugino for each vector
                if any(c[0]):
                    ref["U"][key(c[0])] -= m if k == 0 else 0
        mine = {}
        for s, c in sc.left_handed(mo.lattice_model(row)).items():
            mine[s] = Counter()
            for x, n in c.items():
                mine[s][whole(x)] += n
        print("  engine minus index by sector", {s: sum(abs(ref[s][k] - mine[s][k]) for k in {
            *ref[s], *mine[s]}) for s in ref}, "tachyons", fa.tachyons(orb), "vectors", vec,
            "charged roots of the index", len(sc.unbroken_all(row)), round(time.time() - t0), "s",
            flush=True)


if __name__ == "__main__":
    main(json.load(open(sys.argv[1]))["invariant lattices"], sys.argv[2], sys.argv[3:])
