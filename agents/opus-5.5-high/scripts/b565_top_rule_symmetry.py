# ruff: noqa: E501
"""Exact lattice test of plane_exchange_test.py on B565D9970A05 and on every other model of its case, both determinants (task b565-top-rule).

det -1: W -> -W. det +1: other right rotations with W -> W; the identity must come out (control). Every kind is listed with the ones that keep the Standard Model frame.
Run from agents/opus-5.5-high: PYTHONPATH=scripts python FILE OUT.json
"""

import json
import sys

import plane_exchange_test as pt

KEY = "B565D9970A05"


def main(out):
    cs, res = pt.load_cases(), {}
    rows = [z for f in ("data/a2cubed_wide.json", "data/a2cubed_definitions.json") for z in pt.models(f, cs)]
    ic = next(c for k, c, *_ in rows if k == KEY)
    case = pt.Case(cs[ic])
    print("case", ic, "blocks", cs[ic]["blocks"], "automorphisms", len(case.g), "with det -1", sum(g[3] == -1 for g in case.g), "blocks of the test", [b.type for b in case.blocks])
    for key, c, h, s, x in rows:
        if c != ic:
            continue
        r = {}
        for det in (-1, 1):
            q = case.symmetries(h, s, (det,))
            fr = x.get("432 frame a, b, w, F")
            r[det] = {"number": len(q), "kinds": sorted({z[0] for z in q}), "with the frame": sorted({z[0] for z in case.keeps(h, s, fr, q)}) if fr and q else [], "elements": [z[:3] for z in q] if key == KEY else None}
        assert "1+++" in r[1]["kinds"]
        res[key] = r
        if key == KEY:
            print(key, r)
            if r[-1]["number"] == 0:                      # how close: which blocks of (h, s) fail for each det -1 automorphism
                import numpy as np
                h0, s0 = (np.array(z) * (pt.U // 432) for z in (h, s))
                me, best = case.label(h0, s0), {}
                for _, _, m, det, g in case.g:
                    if det != -1:
                        continue
                    e = -1 if m[0, 0] == 0 else 1
                    k = min(sum(b.label(case.part(b, h0 @ g + a), case.part(b, e * (s0 @ g) + c)) != w for b, w in zip(case.blocks, me, strict=True)) for a in case.hg for c in case.sg)
                    best[pt.kind_of(m)] = min(k, best.get(pt.kind_of(m), 99))
                res["least number of blocks of (h, s) that differ, by kind"] = best
                print("blocks that differ", best, "of", len(case.blocks))
    yes = [k for k, r in res.items() if isinstance(r, dict) and -1 in r and r[-1]["number"]]
    print("models of the case", len(res) - 1, "with W -> -W", len(yes), "e.g.", yes[:4], {k: res[k][-1]["kinds"] for k in yes[:4]})
    print("other det +1 kinds in the case:", sorted({k for r in res.values() if 1 in r for k in r[1]["kinds"]}))
    json.dump(res, open(out, "w", encoding="utf8"), default=lambda z: z.tolist() if hasattr(z, "tolist") else int(z))


if __name__ == "__main__":
    main(*sys.argv[1:])
