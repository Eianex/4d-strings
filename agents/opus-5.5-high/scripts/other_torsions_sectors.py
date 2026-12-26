# ruff: noqa: E501
"""Net number of every Standard Model multiplet, sector by sector (a, b) of the Z3 x Z3 twist group, for the three discrete torsions of every definition (task other-torsions).

Whole numbers from the exact spectrum of a2cubed_check_models.py; nothing is drawn. Per model also: moduli-like fields (no charge under any gauge factor), components neutral
under the Standard Model, dimension and rank of the gauge group.
Run, in the repository:  python FILE DEFS.json OUT.jsonl
"""

import json
import sys
from pathlib import Path

import a2cubed_check_models as cm


def one(path, i, o, t):
    _, _, mod, fr = next(cm.models(path, i, (o,), (t,), (0,)))
    sp = cm.Spectrum(mod)
    by = {}
    for g, tab in sp.sector_of.items():
        n = cm.net(cm.content(sp, fr, tab))
        if n:
            by[str(g)] = {cm.FAM.get(k, str(k)): v for k, v in sorted(n.items())}
    zero = (0,) * 22
    c = cm.content(sp, fr)
    return {"N": str(sp.susy), "net": {cm.FAM.get(k, str(k)): v for k, v in sorted(cm.net(c).items())}, "net by sector": by, "left-handed fields by sector": {str(g): sum(x.values()) for g, x in sp.sector_of.items()},
            "fields without any charge": sp.chiral.get(zero, 0), "of them by sector": {str(g): x[zero] for g, x in sp.sector_of.items() if x.get(zero)}, "components neutral under the Standard Model": c.get((0, 0, 0, 0), 0),
            "dimension of the gauge group": sum(sp.gauge.values()), "rank": sp.gauge.get(zero, 0)}


def main(path, out):
    ms = json.loads(Path(path).read_text(encoding="utf8"))["models"]
    done = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for i, m in enumerate(ms):
        for t in range(3):
            k = f"{m['key']}:{m['order']}:{t}"
            if k not in done:
                r = {"key": k, "published": t == m["torsion"], "case": str(m["case"]), **one(path, i, m["order"], t)}
                with open(out, "a", encoding="utf8") as h:
                    h.write(json.dumps(r, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
