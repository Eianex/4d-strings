# ruff: noqa: E501
"""Field list of content 51 (torsion 1) for the second code of a2cubed-51-check: labels only, no rules.

Two extractions of the massless states are compared: `ref_rules.Fields` (a2cubed_rules.py of a2cubed-28 @ 786e4070) and
`a2cubed_rank_fields.Fields` (local-a2cubed-rank); the second gives the multiplet numbers used in the 39-vev set.
Run: PYTHONPATH=<both files>:agents/opus-5.5-high/scripts python FILE VACUA.jsonl OUT.json
"""

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import numpy as np
import ref_rules as rr

DEFS = Path(__file__).resolve().parents[1] / "data" / "a2cubed_definitions.json"


def main(vacua, out):
    _, m, mod, fr = next(cm.models(DEFS, 51, (0,), (1,), (0,)))
    a, b = rr.Fields(51, mod, fr), rf.Fields(mod, fr, "51")
    comps = []
    for x in b.mult:
        for h, q in enumerate(x["high"]):
            for i, j, k in x["smw"]:
                c = tuple((q - i * b.sm[0] - j * b.sm[1] - k * b.sm[2]).tolist())
                comps.append((x["id"], h, x["g"], c, tuple(-v for v in x["rB"]), x["PR"]))
    ka = Counter((x.n, x.charge, tuple(x.r.tolist()), tuple((6 * x.pr).tolist())) for x in a.f)
    kb = Counter((g, c, r, pr) for _, _, g, c, r, pr in comps)
    print("components", sum(ka.values()), sum(kb.values()), "difference", sum(((ka - kb) + (kb - ka)).values()))
    pool = defaultdict(list)
    for x in a.f:
        pool[x.n, x.charge, tuple(x.r.tolist()), tuple((6 * x.pr).tolist())].append(x)
    fields = []
    for i, h, g, c, r, pr in comps:
        x = pool[g, c, r, pr].pop(0)
        fields.append({"m": i, "h": h, "n": g, "charge": c, "odd": x.odd, "pr": x.pr.tolist(), "ro": x.ro.tolist(), "r": r})
    sets = [json.loads(s) for s in Path(vacua).read_text().splitlines()]
    sets = [s for s in sets if s["row"] == 51 and s["source"].startswith("thin")]
    f, sp = b.lat, b.spec
    res = {"note": "content 51, torsion 1: left-handed chiral components. m, h: multiplet and hidden weight as in "
                   "a2cubed_rank_fields; charge, odd: N-even and N-odd parts of P_L times 432; pr, ro: the same of P_R times 12; "
                   "r = -6 r_B; n: sector. Metric: gram / 432^2",
           "gram": np.round(f.gram).astype(int).tolist(), "sm roots a, b, w": b.sm.tolist(),
           "roots": b.roots.tolist(), "6Y functional (6 q gram y / 432)": [round(float(v), 9) for v in b.y],
           "rank": int(sp.gauge[(0,) * 22]), "right roots of dbar X (even; odd), twelfths": [[e.tolist(), o.tolist()] for e, o in a.s],
           "flip": bool(b.flip), "definition": {k: v for k, v in m.items() if "432" in k or k in ("case", "kappa")},
           "basis of the charge lattice's dual I (over 432)": np.round(432 * f.I).astype(int).tolist(),
           "sets": [{"set": s["set"], "v2": s["|v|^2"]} for s in sets], "fields": fields}
    Path(out).write_text(json.dumps(res, default=int).replace('{"m"', '\n{"m"') + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
