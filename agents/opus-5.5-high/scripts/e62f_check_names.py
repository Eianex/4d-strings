# ruff: noqa: E501
"""Names multiplet.component of the published field list, and the comparison with e62f_check_spectrum.py (task e62f-check).

The published engine (a2cubed_rank_fields) is used only for the names and for the comparison.
Run: python FILE KEY OUT.pkl
"""

import json
import pickle
import sys
import tempfile
from collections import Counter
from pathlib import Path

import a2cubed_rank_fields as rf
import numpy as np
from e62f_check_spectrum import DATA, D, build

if __name__ == "__main__":
    import a2cubed_proton_sym  # noqa: F401  (irreps that are not minuscule)

    key, out = sys.argv[1:]
    m = next(x for x in json.loads((DATA / "wide2.json").read_text(encoding="utf8"))["models"] if x["key"] == key)
    cases = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))["cases"]
    cases = {k: v | {"432 chi": v.get("432 chi", [0] * 22)} for k, v in cases.items()}
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "defs.json"
        p.write_text(json.dumps({"cases": cases, "models": [m | {"case": str(m["case"])}] * 21}), encoding="utf8")
        f = rf.load(str(p), 0, m["order"], m["torsion"])
    names = []
    pub = Counter()
    a, b, w = f.sm
    for x in f.mult:
        for k, h in enumerate(x["high"]):
            names.append({"name": f"{x['id']}.{k}", "g": x["g"], "q": tuple(int(v) for v in h), "rF": x["rF"], "PR": x["PR"], "sm": x["types"][k], "hid": x["hid"], "dim": x["dim"] // x["hdim"], "odd": x["odd"][tuple(int(v) for v in h)]})
            for l1, l2, t in x["smw"]:
                pub[x["g"], tuple((h - l1 * a - l2 * b - t * w).tolist()), x["rF"]] += 1
    print("published", sum(pub.values()), "flip", f.flip, "hidden factors", [(len(z.s), z.level) for z in f.factors])
    best = None
    for k in ((pl, t) for pl in ((0, 1), (1, 0)) for t in range(3)):
        o, st = build(key, *k)
        mine = Counter()
        for g, p, lev, n in st:
            if p[28] == -D // 2 and lev >= 0 and not (p[28:] == -D // 2).all():
                e = p @ (np.eye(32, dtype=int) + o.N) // 2
                assert (e[:22] % 2 == 0).all()
                mine[g, tuple((e[:22] // 2).tolist()), tuple((6 * p[28:] // D).tolist())] += n
        diff = sum(((mine - pub) + (pub - mine)).values())
        alt = Counter({((g[0], -g[1] % 3), q, (r[0], r[2], r[1], r[3])): n for (g, q, r), n in mine.items()})
        d2 = sum(((alt - pub) + (pub - alt)).values())
        print(k, "chiral", sum(mine.values()), "difference", diff, "with the names of planes 1, 2 exchanged", d2)
        if diff == 0:
            best = k
    with open(out, "wb") as h:
        pickle.dump({"key": key, "names": names, "flip": f.flip, "frame": [np.array(v) for v in m["432 frame a, b, w, F"]], "best": best, "roots": f.roots}, h)
