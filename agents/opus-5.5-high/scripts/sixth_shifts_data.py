# ruff: noqa: E501, E741
r"""Gathers the counts and the short list of the task sixth-shifts in one small file; adds the two hidden-group filters of hidden-scale and dilaton-target.

fits: a group without matter needs C_2 <= 5 (hidden-scale, with the matter of M30).
two groups: pairs C1 < C2 with C1 = 3, 4, 5 and T2 >= 3 (C2 - C1), index only, not whether that matter can become heavy (dilaton-target; heuristic, orders and does not discard).
Run: python OUT.json SCRATCH_DIR
"""
import json
import sys
from collections import Counter

from sixth_shifts_short import dual_coxeter


def pairs(h):
    g = [(n, dual_coxeter(n), round(b + 3 * dual_coxeter(n), 3)) for n, _, b in h]
    return sorted({f"{a[0]} < {b[0]} (T = {b[2]:g}, needs {3 * (b[1] - a[1])})" for a in g for b in g if 3 <= a[1] <= 5 and a[1] < b[1] and b[2] >= 3 * (b[1] - a[1])})


if __name__ == "__main__":
    out, d = {"scans": {}, "tests": {}, "hidden": {}, "short": []}, sys.argv[2]
    pat = Counter()
    for s in ("S1", "S3"):
        lab = {"S1": "M30", "S3": "M31"}[s]
        out["hidden"][lab] = json.load(open(f"{d}/hidden_{s}.json"))["count"]
        for n in (2, 3):
            out["scans"][f"{lab} order {n}"] = json.load(open(f"{d}/n{n}_{s}.json"))["count"]
            t = json.load(open(f"{d}/t{n}_{s}.json"))
            out["tests"][f"{lab} order {n}"] = t["funnel"]
            for r in t["rows"]:
                for k, _ in r.get("full", []):
                    o = set(k[2])
                    pat[f"mu {k[4]}; proton operators {'+'.join(x for x in ('udd', 'QLd', 'uude', 'QQQL') if x in o) or 'none'}; seesaw {k[1]}"] += 1
    out["patterns with (3, 3, 3) and every pair heavy in W"] = dict(pat.most_common())
    for f in ("short2", "short3_S1", "short3_S3"):
        for r in json.load(open(f"{d}/{f}.json")):
            r["parent"] = {"S1": "M30", "S3": "M31"}[r["parent"]]
            r["two groups"] = pairs(r["hidden"])
            r["fits"] = [n for n, m, _ in r["hidden"] if m == 0 and dual_coxeter(n) <= 5]
            r["Y"] = [round(x, 6) + 0. for x in r["Y"]]
            r["classes"] = r["classes"][:2]
            out["short"].append(r)
    hid = {json.dumps([{"M30": "S1", "M31": "S3"}[r["parent"]], r["algebra"], r["numbers"]], sort_keys=True): r for r in out["short"]}
    out["parity"] = []
    val = lambda a, x: 99 if a[x][0] is None else a[x][0]                   # noqa: E731
    for f in ("par_2", "par_2S3", "par_3", "par_3S3"):
        for r in json.load(open(f"{d}/{f}.json")):
            if not r["parities"]:
                continue
            h = hid[json.dumps([r["parent"], r["algebra"], r["numbers"]], sort_keys=True)]
            a = max((a for a in r["parities"] if a["ranks"][0] == 1), key=lambda a: (min(val(a, "uude"), val(a, "QQQL")), val(a, "uude")), default=None)
            if a:
                out["parity"].append({x: h[x] for x in ("parent", "l", "n", "k", "Y", "kY", "algebra", "mirror Q", "extra u", "extra d", "extra e", "Higgs", "confining", "hidden", "two groups", "fits")} | {"count": r["count"], "best": {x: a[x] for x in ("z", "ranks", "uude", "QQQL", "pairs", "forces", "odd neutral", "even neutral")}})
    out["parity"].sort(key=lambda r: (any(n == "E6" and not m for n, m, _ in r["hidden"]), not r["two groups"], -min(val(r["best"], "uude"), val(r["best"], "QQQL"))))
    out["exchange"] = [r for f in ("pm", "pm3", "pm3b", "pm3S3") for r in json.load(open(f"{d}/{f}.json"))]
    for r in out["parity"]:
        print(r["parent"], r["n"], r["k"], r["kY"], r["algebra"], [r[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], r["confining"], r["best"]["ranks"], "uude", r["best"]["uude"][0], "QQQL", r["best"]["QQQL"][0], [(n, b) for n, _, b in r["hidden"]], r["two groups"])
    k = json.load(open(f"{d}/keep.json"))
    out["two hidden groups kept whole"] = {"cases": len(k), "D = 0": sum(o["D = 0"] for o in k), "every pair massive": [o for o in k if o.get("never massive") == 0]}
    json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"))
    print({k: v for k, v in out.items() if k not in ("short", "parity", "exchange", "two hidden groups kept whole")}, len(out["short"]))
    for r in out["short"]:
        if r["two groups"] or r["fits"]:
            print(r["parent"], r["n"], r["kY"], r["algebra"], r["two groups"], r["fits"], "safe" if r["classes"] else "")
