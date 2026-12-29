# ruff: noqa: E501, E741
r"""Charges, classes and cubic couplings of M45 (row 159 of z4r-shift) for every symmetry element, once for every different set of neutral fields of class 0 and 2  (task m42-few-values, step 4)

Same steps as z4r_shift_vacuum.study.   Run: python FILE CLASSES.json EXE OUT.pkl [ROW]
"""
import json
import pickle
import sys

import a2cubed_lattices as al
import numpy as np
import target_symmetry_flip as ts
import z4r_shift_classes as zs
import z4r_shift_hit as hit
from z4r_build_classes import Rows

zp = zs.zp

if __name__ == "__main__":
    import z4r_rest_action as ra
    zs.turn("turn")
    zs.co.vectors = zs.vectors
    zs.fast()
    row = int(sys.argv[4]) if len(sys.argv) > 4 else 159
    r = next(x for x in json.load(open(sys.argv[1]))["rows"] if x["row"] == row)
    lat, h, s = zp.lats()[r["case"]], np.array(r["h"]) / 144, np.array(r["s432"]) / 432
    fl = zs.load(lat, h, s, r["kappa"], r["c"], r["w"], r["Y"])
    keep, old = {}, ra.checks

    def spy(amp, *a, **k):
        keep["amp"] = amp
        return old(amp, *a, **k)
    ra.checks = spy
    acts = zs.unique(zp.actions(fl, r["case"], h, want=zs.HALF, s=s)[0])
    ra.checks = old
    c3 = {}
    for t in zs.ru.cubic(fl):
        try:
            z = complex(keep["amp"].cubic(t))
        except AssertionError:
            continue
        if abs(z) > 1e-6:
            c3[tuple(sorted(t))] = z
    q0 = np.array([f.charge for f in fl.f], dtype=np.int64)
    q, lab = lat.euclid(q0 / 432), [f.lab for f in fl.f]
    f0 = fl.f[0]
    print([a for a in dir(f0) if not a.startswith("_")], {a: getattr(f0, a) for a in dir(f0) if not a.startswith("_") and not callable(getattr(f0, a))})
    sec = [repr({a: getattr(f, a) for a in dir(f) if not a.startswith("_") and a not in ("charge", "lab") and not callable(getattr(f, a))}) for f in fl.f]
    print(len(set(sec)), "different sector labels;  cubic", len(c3))
    _, d, vt = np.linalg.svd(lat.euclid(lat.I), full_matrices=False)
    out = {"q": q, "q0": q0, "lab": lab, "sector": sec, "c3": c3, "B": vt[d > 1e-9], "alg": [(a[0], a[1], np.array(a[2])) for a in fl.alg], "c": r["c"], "w": r["w"], "basis": al.lattice_basis(q0), "kY": r["kY"], "sets": []}
    seen = {}
    neutral = {i for i, l in enumerate(lab) if l == (0, 0, 0, 0)}
    for a in acts:
        H = Rows(fl, a)
        if H.note:
            continue
        H.S.pop(("2", 0.), None)
        orb = [(i,) if j < 0 else (i, j) for (i, j, *_) in H.rows]
        for v in hit.elements(H, sys.argv[2], ts.TARGET, 4096):
            c = hit.by_field(H, v, len(lab))
            N = {k: tuple(o for o in orb if o[0] in neutral and any(abs((y - k + 2) % 4 - 2) < 1e-9 for y in c[o[0]])) for k in range(4)}
            hu = tuple(i for i, l in enumerate(lab) if l == (0, 0, -1, 3) and any(abs((y + 2) % 4 - 2) < 1e-9 for y in c[i]))
            key = (N[0], N[2], N[1], hu)
            if key in seen:
                seen[key]["elements"] += 1
                continue
            seen[key] = e = {"n0": N[0], "n2": N[2], "n1": N[1], "Hu": hu, "elements": 1, "image": list(a["image"]), "classes": c}
            out["sets"].append(e)
    print(len(out["sets"]), "different sets", [(len(e["n0"]), len(e["n2"]), e["elements"]) for e in out["sets"]][:20])
    pickle.dump(out, open(sys.argv[3], "wb"))
