# ruff: noqa: E501
"""P after breaking and m of the 91 contents of data/a2cubed_wide.json that pass its filters (task wide-2): the reference for "better".

The exact spectrum is rebuilt with the engine of a2cubed-check; m as in wide2_force.py, pairs eaten by extra vectors as in wide2_filter.py.
Run: python FILE a2cubed_wide.json OUT.json MEMO.json
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_wide_filters as wf
import wide2_filter as fi
import wide2_force as fo
from a2cubed_check_left import Left


def main(src, out, memo):
    d, force, res, lats = json.load(open(src, encoding="utf8")), fo.Memo(memo), [], {}
    cases = list(al.cases().values())
    for e in d["models"]:
        if not all(e["passes [P<=18, F3, F4, F5]"]):
            continue
        c = int(e["case"])
        if c not in lats:
            b = cases[c]
            lat = Left(b.kinds, b.code.tolist(), b.perm, b.sign)
            lats = {c: (lat, cm.glue_vectors(lat))}
        lat, R = lats[c]
        row = {"h": e["432 h"], "s": e["432 s"], "frame": e["432 frame a, b, w, F"]}
        st = wf.Study(lat, row, *e["engine (order of planes, torsion)"], R)
        st.prepare()
        p, kinds = wf.pairs(st.cont)
        assert p == e["P"]
        vec = fi.vectors(st)
        left = fi.after_breaking(kinds, vec)
        r = {"key": e["key"], "case": c, "P": p, "pairs": fi.text(kinds), "extra vectors": fi.text(vec), "separate": not vec, "clean": e["clean hidden groups"]}
        if left is not None:
            r |= {"P left": sum(left.values()), "pairs left": fi.text(left), "helper": fi.helper(left), "m": force(fi.text(left))}
        res.append(r)
        print(r["key"], c, p, r.get("P left"), r.get("m"), r["clean"], r["separate"], r["pairs"], "|", r["extra vectors"], flush=True)
    force.save()
    json.dump(res, open(out, "w", encoding="utf8"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
