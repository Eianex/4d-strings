# ruff: noqa: E501
"""Collects the results of task m12-higher into data/m12_higher.json: python m12_higher_store.py SCRATCH OUT (files named as in the report)."""

import json
import pathlib
import sys
from collections import Counter

import m12_higher as mh
import m12_vacuum as mv
import numpy as np


def main(t, out):
    t = pathlib.Path(t)
    lines = lambda n: [json.loads(x) for x in open(t / n)] if (t / n).exists() else []  # noqa: E731
    lab, mapp, zf, prs, cls, vals = open(t / "F").read().strip().split(",")
    g, v, pr = json.load(open(cls)), json.load(open(vals)), lines("prints.jsonl")
    runs = lines("mc.jsonl")
    tab = mh.table(mv.Plain(lab, 8), mapp, zf, prs, cls, vals)
    have = Counter(len(i) for i, _ in tab.put.values())
    miss = Counter(tab.deg)
    known = {tuple(r["product"]) for r in pr}
    rn = lambda x: float(f"{x:.6g}")  # noqa: E731
    o = {"note": "681DC3917E31 (M12), character 3. Coefficients: d^k W over Lambda^(k-3) for the named components; Lambda = 2.2352613, W carries 1.12^(k-3) and 1/n! for equal fields.",
         "count": {"with a value": sum(have.values()), "without": sum(miss.values()), "with a value by degree": dict(have), "without by degree": dict(miss), "without because of four twist fields": sum(tuple(i) not in known for i in tab.ids), "misfit of the extra monomials beyond 4 errors, relative": max(tab.check, 0)},
         "exact zeros": [[z["product"], z["names"], z["twist"]] for z in g["zero"]],
         "groups": [{"degree": q["degree"], "exact": mh.EXACT.get(k, [None])[0], "value": v.get(str(k)), "runs": [[rn(r["value"]), rn(r["error"]), r["seed"], r.get("samples")] for r in runs if r["group"] == k and r["error"]], "members": [[m["product"], m["names"], m["twist"], rn(m["ratio"])] for m in q["members"]]} for k, q in enumerate(g["groups"])],
         "products without a value": [[list(i), "four or more twist fields" if tuple(i) not in known else "no convergent ordering"] for i in dict.fromkeys(map(tuple, tab.ids))],
         "controls of the rule": lines("control.jsonl"), "zeros with every field on, degree 8": [{k: x for k, x in r.items()} for r in lines("all8.jsonl")], "their reports": json.load(open(t / "rep8.json")) if (t / "rep8.json").exists() else [],
         "with 90 digits": [{k: x for k, x in r.items() if k != "x"} for r in lines("cert8.jsonl")], "degree 9": [{k: x for k, x in r.items() if k != "x"} for r in lines("nine.jsonl")],
         "flat supports": [{**a, **{k: x for k, x in b.items() if k != "x"}, "vevs": b["x"]} for a, b in zip(lines("climb.jsonl"), lines("flatpts.jsonl"), strict=True)], "flat supports, 90 digits": lines("certflat.jsonl"),
         "flat supports, first orders allowed by the charges": lines("orders.jsonl"), "flat supports, matter": lines("matflat.jsonl"), "test pieces": json.load(open(t / "testp.json"))}
    for r in o["flat supports"]:
        r.pop("size", None)
        r["vevs"] = {k: [rn(float(a)) for a in x] for k, x in r["vevs"].items() if abs(complex(*map(float, x))) > 1e-9}
    for r in o["zeros with every field on, degree 8"]:
        if "x" in r:
            r["x"] = [[float(f"{a:.17g}") for a in x] for x in r["x"]]
    json.dump(o, open(out, "w"), separators=(",", ":"), default=lambda x: x.item() if isinstance(x, np.generic) else str(x))
    print(o["count"], "zeros", len(o["exact zeros"]))


if __name__ == "__main__":
    main(*sys.argv[1:])
