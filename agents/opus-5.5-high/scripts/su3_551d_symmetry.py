# ruff: noqa: E501
"""Exact lattice test of the rule W -> -W (plane_exchange_test.py) on one content, both determinants, with the other models of its lattice case as positive control (task 551d-su3, step 0).
Run from agents/opus-5.5-high: PYTHONPATH=scripts python FILE KEY OUT.json"""

import json
import sys

import plane_exchange_test as pt


def main(key, out):
    cs = pt.load_cases()
    rows = [z for f in ("data/a2cubed_wide.json", "data/a2cubed_definitions.json") for z in pt.models(f, cs)]
    if key not in [z[0] for z in rows]:
        rows += list(pt.models("data/wide2.json", cs))
    ic = next(z[1] for z in rows if z[0] == key)
    case, res = pt.Case(cs[ic]), {}
    print("case", ic, "automorphisms", len(case.g), "with determinant -1", sum(g[3] == -1 for g in case.g), flush=True)
    for k, c, h, s, x in rows:
        if c != ic:
            continue
        one, minus = case.symmetries(h, s, (1,)), case.symmetries(h, s, (-1,))
        fr = x.get("432 frame a, b, w, F")
        assert any(z[0] == "1+++" for z in one)
        res[k] = {"det -1": len(minus), "det +1": sorted({z[0] for z in one}), "det +1 with the frame": sorted({z[0] for z in case.keeps(h, s, fr, one)}) if fr else None}
        if k == key or minus:
            print(k, res[k], flush=True)
    with open(out, "w", encoding="utf8") as f:
        json.dump({"case": ic, "model": key, "result": res[key], "models of the case": len(res), "of them with W -> -W": sorted(k for k, z in res.items() if z["det -1"])}, f, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
