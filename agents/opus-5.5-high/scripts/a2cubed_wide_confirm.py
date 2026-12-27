# ruff: noqa: E501
"""Exact confirmation of the first models of data/a2cubed_wide.json (task a2cubed-wide).

check:  a2cubed_check_engine.py (task a2cubed-check): N, tachyons, families, content, exact anomalies, integral charges, levels.
engine: a2cubed_engine.py (task a2cubed), another algebra for the torsion: full spectrum of left-handed fermions; compared with the
        charges of `check` (all of them, not only net numbers) for the torsion choice that agrees with the index.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE LIST.json RANK check|engine
"""

import json
import sys
from collections import Counter

import a2cubed_check_engine as ce
import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_wide_filters as wf
import numpy as np
from a2cubed_check_left import Left


def load(path, rank):
    d = json.load(open(path, encoding="utf8"))
    e = d["models"][rank - 1]
    assert e["rank"] == rank
    base = list(al.cases().values())[int(e["case"])]
    lat = Left(base.kinds, base.code.tolist(), base.perm, base.sign)
    row = {"h": e["432 h"], "s": e["432 s"], "frame": e["432 frame a, b, w, F"]}
    return e, base, wf.Study(lat, row, *e["engine (order of planes, torsion)"], cm.glue_vectors(lat))


def key(lat, q):
    """Charges by integer products with a basis of I."""
    return [tuple(x) for x in np.round(72 * lat.ip(q, lat.I)).astype(int).tolist()]


def main(path, rank, mode):
    e, base, st = load(path, int(rank))
    print(rank, e["key"], "case", e["case"], flush=True)
    if mode == "check":
        r = cm.report(st.sp, st.fr)
        p, _ = wf.pairs(st.cont)
        assert p == e["P"]
        print(json.dumps(r, default=str))
        return
    import a2cubed_engine as ae

    left = Counter()
    for k, n in zip(key(base, np.array(list(st.sp.left), float) / ce.U), st.sp.left.values(), strict=True):
        left[k] += n
    # the zero charge and an overall conjugation are left out of the comparison only as stated here
    zero = left.pop((0,) * base.r, 0)
    for res, _, weyl, m in ae.compare(base, st.h, st.s, tach=True, closure=True):
        c = Counter()
        for k, n in zip(key(base, ae.charges(m, list(weyl))), weyl.values(), strict=True):
            c[k] += n
        z = c.pop((0,) * base.r, 0)
        conj = Counter({tuple(-x for x in k): n for k, n in c.items()})
        d = [sum(((left - x) + (x - left)).values()) for x in (c, conj)]
        print("choice", res["torsion choice"], "charged left-handed fermions", sum(c.values()), "check engine", sum(left.values()),
              "difference charge by charge (direct, conjugate)", d, "neutral", z, zero, flush=True)  # fmt: skip


if __name__ == "__main__":
    main(*sys.argv[1:])
