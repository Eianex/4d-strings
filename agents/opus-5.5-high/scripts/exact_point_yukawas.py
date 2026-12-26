# ruff: noqa: E501
"""Exact facts at the exactly solvable point of models with T = 0 (task exact-point): allowed cubic couplings and
an integer proof that some singlets can never be switched on.

wide OUT    five wide Z6-I x Z3 contents with T = 0: cubic couplings by charge, order-6 and order-3 sectors and R charge;
            exact vector u with u.q = 0 on the singlets that can be on and u.q > 0 on the others.
rigid OUT   A5^4D4 #23, #24 and A3^8 #9: spectrum, flat directions and cubic couplings (all exact rules of CensusModel).
Counts are numbers of component triples allowed, not values of couplings.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts:tests python FILE wide|rigid OUT.json
"""

import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import gcd
from pathlib import Path

import exact_point as ep
import numpy as np

T0 = ("04A4BC50408C", "8B43F05E4615", "EE876EACA315", "AFC8B5BBFA11", "0BD94F2B2C3F")
TERMS = {"Q u H": "QuH", "Q d L": "QdL", "L L e": "LLe", "u d d": "udd", "Q Q D": "QQE", "1 d D": "1dE", "1 L H": "1LH", "1 e E": "1eF", "1 1 1": "111"}
NAMES = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 1, -3): "L", (0, 0, 0, 6): "e", (0, 0, 1, 3): "H", (0, 0, 0, 0): "1", (0, 1, 0, -2): "E", (0, 0, 0, -6): "F"}


def farkas(q, on):
    """Integer vector u with u.q = 0 for q[on] and u.q > 0 for the others, checked in integers (None if it fails)."""
    if on.all():
        return None
    v = np.linalg.svd(q[on].astype(float))[2]
    k = np.linalg.matrix_rank(q[on].astype(float))
    u = q[~on].astype(float).sum(0) @ v[k:].T @ v[k:]
    u /= np.abs(u).max()
    for d in range(1, 2000):
        if np.abs(u * d - np.round(u * d)).max() < 1e-8:
            w = [int(x) for x in np.round(u * d)]
            s = [sum(int(a) * b for a, b in zip(x, w, strict=True)) for x in q]
            assert all(t == 0 if o else t > 0 for t, o in zip(s, on, strict=True))
            c = gcd(*w)
            return [x // c for x in w]
    raise ValueError("no small integer vector")


def wide(out):
    import a2cubed_check_engine as ce
    import a2cubed_check_models as cm
    import a2cubed_lattices as al
    import a2cubed_wide_filters as wf
    from a2cubed_check_left import Left

    res = {}
    for m in json.loads((ep.DATA / "a2cubed_wide.json").read_text())["models"]:
        if m["key"] not in T0:
            continue
        base = list(al.cases().values())[int(m["case"])]
        lat = Left(base.kinds, base.code.tolist(), base.perm, base.sign)
        st = wf.Study(lat, {"h": m["432 h"], "s": m["432 s"], "frame": m["432 frame a, b, w, F"]}, *m["engine (order of planes, torsion)"], cm.glue_vectors(lat))
        st.prepare()
        a, b, w, f = st.fr
        q = np.array(list(st.sp.chiral))
        y = f - (4 * a + 2 * b) / 3 - w
        s = q[np.abs(lat.ip(q.astype(float), np.array((a, b, w, y)))).max(1) < 1e-6]
        u = farkas(s, ep.on_set(s.astype(float)))
        flip, fields = st.flip(), defaultdict(list)
        for g, (sp, _) in st.sp.spectrum.items():
            for (p, r), n in sp.items():
                if r[0] != -3:                                    # only left-handed fermions
                    continue
                v = np.array(p, float) / ce.U
                k = [int(round(float(2 * lat.ip(v, z)))) for z in (a, b, w)] + [int(round(float(6 * lat.ip(v, st.y))))]
                k = (k[1], k[0], k[2], -k[3]) if flip else tuple(k)
                if k in NAMES:
                    l1, l2, t = (2 * lat.ip(v, z) for z in (a, b, w))
                    c = v - (2 * l1 + l2) / 3 * a - (l1 + 2 * l2) / 3 * b - t * w / 2 / lat.ip(w, w)
                    fields[NAMES[k]] += [(np.r_[g, r[1:]] - np.r_[0, 0, 3, 3, 3], c)] * int(n)
        ids = {k: (np.array([x[0] for x in z]), np.array([x[1] for x in z])) for k, z in fields.items()}

        def count(names, ids=ids):
            if not all(x in ids for x in names):
                return 0
            (sx, cx), (sy, cy), (sz, cz) = (ids[x] for x in names)
            tot = 0
            for s0, c0 in zip(sx, cx, strict=True):
                t = s0 + sy[:, None] + sz[None]
                j, k = np.nonzero((t[..., 0] % 6 == 0) & (t[..., 1] % 3 == 0) & (t[..., 2:] == -6).all(-1))
                tot += int((np.abs(c0 + cy[j] + cz[k]).max(-1) < 1e-5).sum())
            return tot
        res[m["key"]] = {"singlet weights": len(s), "never on": int((s @ np.array(u) > 0).sum()) if u else 0, "integer u": u,
                         "cubic (ordered triples)": {k: count(v) for k, v in TERMS.items()}}
        print(m["key"], res[m["key"]], flush=True)
    Path(out).write_text(json.dumps(res))


def rigid(out):
    import strings4d.rigid_census_vacua as rv
    import test_rigid_a5d4_23 as t9
    import test_rigid_census_vacua as t

    res = {}
    for name, lat, u, w, a, e, y in (("A5^4D4 #23", "A5^4D4", t.U23, t.W23, t.A23, t.E23, t.Y23), ("A5^4D4 #24", "A5^4D4", t.U24, t.W24, t.A24, t.E24, t.Y24),
                                     ("A3^8 #9", "A3^8", t9.U9, t9.W9, t9.A9, t9.E9, t9.Y9)):
        cm = rv.CensusModel(lat, u, w, a)
        mo, one = cm.M, np.eye(22, dtype=int)
        g = np.array([[float(mo.ip(tuple(x), tuple(z))) for x in one] for z in one])
        fs = mo.fields
        q, fr = np.array(fs, dtype=object).astype(float), np.array([[float(z) for z in v] for v in (*e, y)])
        k = np.round(q @ g @ fr.T * [1, 1, 1, 6]).astype(int)
        colour = {(1, 0): 1, (-1, 1): 1, (0, -1): 1, (-1, 0): -1, (1, -1): -1, (0, 1): -1, (0, 0): 0}
        typ = [(colour.get((x[0], x[1]), 9), abs(x[2]), x[3]) for x in k]
        kind = {"Q": (1, 1, 1), "u": (-1, 0, -4), "d": (-1, 0, 2), "L": (0, 1, -3), "e": (0, 0, 6), "H": (0, 1, 3), "D": (1, 0, -2)}
        sel = {n: [i for i, x in enumerate(typ) if x == z] for n, z in kind.items()}
        key = {tuple(np.round(v, 4) + 0.0): i for i, v in enumerate(q)}
        cub = {}
        for term in ("Q u H", "Q d L", "L L e", "u d d", "Q Q D"):
            x, z, c = term.split()
            by, ok = 0, 0
            for i in sel[x]:
                for j in sel[z]:
                    p = key.get(tuple(np.round(-q[i] - q[j], 4) + 0.0))
                    if p in sel[c]:
                        by += 1
                        ok += cm.rules([fs[i], fs[j], fs[p]], block=False) == "pass"
            cub[term] = {"by charge": by, "by all rules": ok}
        roots = np.array(mo.roots, dtype=object).astype(float)
        total = [sum(Fraction(f[i]) for f in fs) for i in range(22)]
        res[name] = {"T = 0 (exact)": not any(total), "chirals": len(fs), "flat": ep.count_flat(q, np.ones(len(q)), roots, fr, lambda s, v, g=g: s @ g @ v.T),
                     "multiplets (SU(3)xSU(2), Y)": {f"{r} {h}": n for (r, h), n in rv.multiplets(mo, e, y).items()}, "cubic components": cub}
        print(name, res[name], flush=True)
    Path(out).write_text(json.dumps(res))


if __name__ == "__main__":
    {"wide": wide, "rigid": rigid}[sys.argv[1]](sys.argv[2])
