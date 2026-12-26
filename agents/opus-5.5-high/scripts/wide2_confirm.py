# ruff: noqa: E501
"""Confirmation of models of the lists of wide-2, as a2cubed_wide_confirm.py but for the format of wide2*.json.

check:  a2cubed_check_engine.py unchanged (not the faster constants of wide2_engine.py): N, tachyons, families, content, exact anomalies, levels.
engine: a2cubed_engine.py, which shares no code with it: all left-handed charged fermions, charge by charge.
Run: python FILE check|engine KEY LIST.json...
"""

import json
import sys
from collections import Counter

import a2cubed_check_engine as ce
import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_wide_confirm as wc
import a2cubed_wide_filters as wf
import numpy as np
import wide2_force as fo
from a2cubed_check_left import Left


def main(mode, key, *lists):
    e = next(m for f in lists for m in json.load(open(f, encoding="utf8"))["models"] if m["key"] == key)
    base = list(al.cases().values())[int(e["case"])]
    lat = Left(base.kinds, base.code.tolist(), base.perm, base.sign)
    row = {"h": e["432 h"], "s": e["432 s"], "frame": e["432 frame a, b, w, F"]}
    assert wf.ce.Model is ce.Model
    st = wf.Study(lat, row, e["order"], e["torsion"], cm.glue_vectors(lat))
    if mode == "check":
        r = cm.report(st.sp, st.fr)
        _, kinds = wf.pairs(st.cont)
        import wide2_filter as fi  # after the spectrum: it swaps in the faster constants, not used here

        left = fo.after_breaking(kinds, fi.vectors(st))
        same = fo.text(left) == e["pairs left"]
        print(key, "case", e["case"], "pairs left as listed", same, json.dumps(r, default=str), flush=True)
        assert same
        return
    import a2cubed_engine as ae

    left = Counter()
    for k, n in zip(wc.key(base, np.array(list(st.sp.left), float) / ce.U), st.sp.left.values(), strict=True):
        left[k] += n
    zero = left.pop((0,) * base.r, 0)
    for res, _, weyl, m in ae.compare(base, st.h, st.s, tach=True, closure=True):
        c = Counter()
        for k, n in zip(wc.key(base, ae.charges(m, list(weyl))), weyl.values(), strict=True):
            c[k] += n
        z = c.pop((0,) * base.r, 0)
        conj = Counter({tuple(-x for x in k): n for k, n in c.items()})
        d = [sum(((left - x) + (x - left)).values()) for x in (c, conj)]
        print(key, "choice", res["torsion choice"], "charged left-handed fermions", sum(c.values()), "check engine", sum(left.values()), "difference charge by charge (direct, conjugate)", d, "neutral", z, zero, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
