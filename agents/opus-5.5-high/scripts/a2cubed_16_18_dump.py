# ruff: noqa: E501
"""Field lists of contents 16 and 18 for the second code of a2cubed-51-check (labels only), with the sets of a2cubed_proton_vacua
and those of a2cubed_16_18_sym.py. Two extractions of the massless states are compared, as in a2cubed_51_check_dump.py.
Run: python FILE ROW TORSION OUT.json [SYM.json ...]
"""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rules as rr
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"


def main(row, tor, out, *syms):
    row, tor = int(row), int(tor)
    _, m, mod, fr = next(cm.models(DATA / "a2cubed_definitions.json", row, (0,), (tor,), (0,)))
    a, b = rr.Fields(row, mod, fr), rf.Fields(mod, fr, str(row))
    comps = []
    for x in b.mult:
        for h, q in enumerate(x["high"]):
            for i, j, k in x["smw"]:
                c = tuple((q - i * b.sm[0] - j * b.sm[1] - k * b.sm[2]).tolist())
                comps.append((x["id"], h, x["g"], c, tuple(-v for v in x["rB"]), x["PR"]))
    ka = Counter((x.n, x.charge, tuple(x.r.tolist()), tuple((6 * x.pr).tolist())) for x in a.f)
    kb = Counter((g, c, r, pr) for _, _, g, c, r, pr in comps)
    print(row, "components", sum(ka.values()), sum(kb.values()), "difference", sum(((ka - kb) + (kb - ka)).values()))
    pool = defaultdict(list)
    for x in a.f:
        pool[x.n, x.charge, tuple(x.r.tolist()), tuple((6 * x.pr).tolist())].append(x)
    fields = []
    for i, h, g, c, r, pr in comps:
        x = pool[g, c, r, pr].pop(0)
        fields.append({"m": i, "h": h, "n": g, "charge": c, "odd": x.odd, "pr": x.pr.tolist(), "ro": x.ro.tolist(), "r": r})
    for (g, c, r, pr), left in pool.items():                           # the second state of zero weight of an octet
        for x in left:
            i, h = next((i, h) for i, h, *z in comps if tuple(z) == (g, c, r, pr))
            fields.append({"m": i, "h": h, "n": g, "charge": c, "odd": x.odd, "pr": x.pr.tolist(), "ro": x.ro.tolist(), "r": r})
    sets = [json.loads(s) for s in (DATA / "a2cubed_proton_vacua.jsonl").read_text().splitlines()]
    sets = [{"name": f"{s['n']} {s['grade']}", "chi": s["chi"], "set": s["set"], "v2": s["|v|^2"]} for s in sets if s["row"] == row and s.get("set")]
    for p in syms:
        for n, v in json.loads(Path(p).read_text()).items():
            if isinstance(v, dict):
                sets += [{"name": f"{n} {k['options'][0]['grade']}", "chi": k["gens"], "set": k["set"], "v2": k["|v|^2"]}
                         for k in v["kept"] if k and k.get("set")]
    f = b.lat
    res = {"note": f"content {row}, torsion {tor}: same format as a2cubed_51_check_fields.json",
           "gram": np.round(f.gram).astype(int).tolist(), "sm roots a, b, w": b.sm.tolist(), "roots": b.roots.tolist(),
           "6Y functional (6 q gram y / 432)": [round(float(v), 9) for v in b.y], "rank": int(b.spec.gauge[(0,) * 22]),
           "right roots of dbar X (even; odd), twelfths": [[e.tolist(), o.tolist()] for e, o in a.s], "flip": bool(b.flip),
           "sets": sets, "fields": fields}
    Path(out).write_text(json.dumps(res, default=int).replace('{"m"', '\n{"m"') + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
