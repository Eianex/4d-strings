# ruff: noqa: E501
"""Export of what the first code does not store for the point of real-w (task real-w-second). This file IMPORTS THE FIRST CODE: it is an exporter, not part of the second code.

Run inside a checkout of origin/opus-5.5-high/local-real-w @ 2c7a1b60, directory agents/opus-5.5-high, with PYTHONPATH=../../src;scripts and ALLORDERS_NOTOP=1, after
  allorders_labels.py KEY W/C.pkl ; real_w.py fields KEY W/C.f.pkl ; real_w.py quartic W/C.f.pkl W/C.raw.pkl ; e62f_set_rules.py W/C.pkl 41 W/C.t41.pkl 8 7 8 ;
  real_w_map.py build W/C.pkl W/C.f.pkl W/C.raw.pkl W/C.map.pkl
  python real_w_second_oracle.py W/C.pkl W/C.t41.pkl 41 W/C.map.pkl ZEROS.json LAW SEED OUT.json.gz
Writes: the label dictionary (name, charges, type, parity of the character), the fields of the problem, every monomial of W with its coefficient as a 70-digit string and its
kind (exact, exact zero, zero by rule, drawn), the Cartan rows and right-hand sides, the root matrices of the labels, and their map of the three combination singlets.
"""

import gzip
import json
import pickle
import sys

import mpmath as mp
import numpy as np

mp.mp.dps = 90


def main(labels, terms, char, mapp, zf, law, seed, out):
    import e62f_set_full
    import e62f_set_point
    import real_w_point as rp
    import wide2_chosen as w
    from e62f_set_search import Problem

    p = Problem(labels, terms, int(char), 8)
    c = p.c
    w.normalise(c)
    rp.patch(mapp, zf, law)
    new = e62f_set_full.Full(p, w.XI, int(seed))
    m = e62f_set_point.Many(new)
    w.exact_d(m)
    ex = rp.EX[id(c)]
    d = pickle.load(open(labels, "rb"))
    ch = d["chars"][int(char)]
    names = [c.name[c.v[i]] for i in range(p.n)]
    mons = []
    for e, co in zip(new.ex, m.co, strict=True):
        f = [c.v[i] for i in np.repeat(np.arange(new.n), e)]
        z = ex.value(f)
        kind = ("exact zero" if abs(z) < 1e-13 else "exact") if z is not None else ("zero by rule" if tuple(sorted(f)) in ex.zero else "drawn")
        mons.append([[int(i) for i in np.repeat(np.arange(new.n), e)], [mp.nstr(mp.re(co), 70), mp.nstr(mp.im(co), 70)], kind, float(new.co[len(mons)].real)])
    res = {"key": c.d["key"], "char": int(char), "law": law, "seed": int(seed), "XI": float(w.XI), "fields": names,
           "labels": [{"name": c.name[j], "charges": [int(v) for v in c.q[j]], "type": str(c.type[j]), "parity": int(ch["field"][j])} for j in range(len(c.name))],
           "W": mons, "D rows": [[int(v) for v in r] for r in m.rows], "D goal": [mp.nstr(g, 70) for g in m.goal],
           "roots": [[[int(a), int(b), float(e[a, b])] for a, b in zip(*np.nonzero(e), strict=True)] for e in new.roots],
           "combination singlets (label: field of the fresh table: coefficient)": {c.name[j]: {str(k): [float(np.real(v)), float(np.imag(v))] for k, v in ex.vec[j].items()} for j in range(len(c.name)) if j in ex.vec and len(ex.vec[j]) > 1},
           "label of one field (label: field of the fresh table, phase)": {c.name[j]: [[int(k), float(np.real(v)), float(np.imag(v))] for k, v in ex.vec[j].items()][0] for j in range(len(c.name)) if j in ex.vec and len(ex.vec[j]) == 1}}
    with gzip.open(out, "wt", encoding="utf8") as h:
        json.dump(res, h)
    print("fields", p.n, "monomials", len(mons), {k: sum(1 for x in mons if x[2] == k) for k in ("exact", "exact zero", "zero by rule", "drawn")})


if __name__ == "__main__":
    main(*sys.argv[1:])
