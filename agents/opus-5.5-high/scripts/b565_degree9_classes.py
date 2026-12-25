# ruff: noqa: E501
"""The count of b565_degree9_count.py for the other matter-parity classes of B565D9970A05, and the certificate of a walked vacuum (task b565-degree9, step 4).

`ceiling`: for every class with an exact table, the count on all its fields and on the stored D-flat set with F to degree 6 (stage F of b565_top_rule_sets.py):
           equations with one term (sure obstruction on that support), common weight, accidental rescalings, conditions minus directions, degree by degree.
`certify`: the vacuum that b565_top_rule_walk.py walk left in WALK.json, solved again equation by equation and in 113-bit numbers, written in the format of data/b565_top_rule_vacua.json, with its twelve points at consistent order in ZEROS.jsonl.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ceiling OUT.json TABLE_PATTERN(with {}) CLASS [CLASS ...]
     ... python FILE certify TABLE.pkl WALK.json OUT.json ZEROS.jsonl
"""

import ast
import json
import sys

import b565_degree9_count as cn
import b565_degree9_solve as so
import numpy as np

SETS = cn.tw.ru.DATA / "b565_top_rule_sets.jsonl"


def ceiling(out, pattern, *classes):
    sets = {r["class"]: r for r in map(json.loads, open(SETS, encoding="utf8"))}
    res = {}
    for c in map(int, classes):
        d, m, p = cn.setup(pattern.format(c), 9, 1)
        kmax = min(d["kw"], 9)
        on = np.ones(m.n, bool)
        rows = {"all fields": cn.count(m, on, kmax)}
        s = sets.get(c, {}).get("F")
        s = ast.literal_eval(s) if isinstance(s, str) else s
        if s and s.get("on"):
            on = np.zeros(m.n, bool)
            on[s["on"]] = True
            rows["stored set"] = cn.count(m, on, kmax)
        res[c] = {"fields": m.n, "hidden roots": len(m.op), "least vevs": sets.get(c, {}).get("least vevs"), **rows}
        a = rows["all fields"]
        lost = next((r["degree"] for r in a if not r["weight"]), None)
        line = {"class": c, "fields": m.n, "roots": len(m.op), "weight lost at degree (all fields)": lost, "accidental rescalings at 9 (all fields)": a[-1]["scalings"] - a[-1]["gauge"]}
        if "stored set" in rows:
            b = rows["stored set"]
            line |= {"set": int(on.sum()), "single at 9": b[-1]["single"], "single at 8": b[-2]["single"], "weight at 9": b[-1]["weight"], "excess at 8, 9": [b[-2]["excess"], b[-1]["excess"]], "off equations at 9": b[-1]["off eq"]}
        print(line, flush=True)
        with open(out, "w", encoding="utf8") as h:
            h.write(json.dumps(res, indent=1) + "\n")


def certify(path, walk, out, zeros):
    q, res = json.loads(open(walk, encoding="utf8").read()), {}
    with open(zeros, "a", encoding="utf8") as h:
        for name, r in q.items():
            k = r["degree of W"]
            d, m, p = cn.setup(path, k, r["seed"])
            v = np.array([complex(*z) for z in r["v"]])
            x, e, left, _ = so.solve(m, np.where(np.abs(v) > 1e-9, v, 0), k)
            print(name, f"misfit {e:.1e} left {left[:5]} on {(x != 0).sum()}", flush=True)
            rec = so.finish(d, m, p, x, k, name + " | walk", h, {"vacuum": name, "draw": -1, "start": 0, "kind": "walk", "route": f"walk at {k}", "class": d["line"]})
            if rec["solved"]:
                res[name] = {"seed": r["seed"], "degree of W": k, "certified": {"v": rec["v"], "V": rec["V"], "relative residual": rec["relative residual"]}}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    {"ceiling": ceiling, "certify": certify}[sys.argv[1]](*sys.argv[2:])
