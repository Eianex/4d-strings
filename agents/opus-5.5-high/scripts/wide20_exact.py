# ruff: noqa: E501
"""Exact spectrum, forces window, cubic top and D = 0 on the hits of wide20_index.cpp (task wide-20).

The tests are those of wide2_filter.py; the filter on hand-chosen masses is replaced by the window of wide2b_window.py. The hits need S >= 5 of the index.
Order: extra pairs of the index left after breaking, then the number of the line. At most PER models for one (content, gauge group, extra vectors).
key = "C20-" + the first 8 hex digits of the hash of (h, s, kappa): a name, not a class (two names can be one model).
Run: python FILE HITS.jsonl OUT.jsonl SECONDS PER PMAX [LIST.json]      LIST.json: the models with window, top and D = 0, in the format of wide2.json
     python FILE count HITS.jsonl.contents                              contents seen, Good-Turing, S and window of the contents of the index
"""

import hashlib
import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_wide_filters as wf
import wide2_filter as wt
import wide2_force as fo
import wide2b_window as ww
from a2cubed_check_left import Left

CASE, WINDOW = 20, {}


def window(pairs):
    k = fo.text(pairs)
    if k not in WINDOW:
        WINDOW[k] = (99.0,) if ww.units(pairs) < 4 else ww.miss(pairs)
    return WINDOW[k][0]


def left_of(row):
    return fo.after_breaking(fo.parse(row["content"]), fo.parse(row["extra"]))


def record(lat, R, row):
    st, order, tor = wt.study(lat, row, R)
    if st is None:
        return {"reproduced": False}
    vec, kinds = wt.vectors(st), wf.pairs(st.cont)[1]
    left = fo.after_breaking(kinds, vec)
    rec = {"reproduced": True, "order": order, "torsion": tor, "N": str(st.sp.susy), "extra vectors": fo.text(vec), "separate": not vec, "pairs": fo.text(kinds), "pairs left": None if left is None else fo.text(left)}
    if left is None:
        return rec
    rec |= {"P": sum(left.values()), "S": round(ww.units(left), 2), "miss": round(window(left), 3)}
    if rec["miss"] > 0.5:
        return rec
    st.prepare()
    rec["top"] = wt.top(st)
    if "1" in rec["top"]["H_u by rank"]:
        rec["tests"] = {k: v for k, v in wf.test(st).items() if k[:2] != "F4"}
        rec["D = 0"] = bool(rec["tests"]["F3 passes"])
    return rec


def main(hits, out, seconds, per, pmax, lst=None):
    base = list(al.cases().values())[CASE]
    lat = Left(base.kinds, base.code.tolist(), base.perm, base.sign)
    R = cm.glue_vectors(lat)
    rows, used, seen = [], Counter(), Counter()
    for at, x in enumerate(open(hits, encoding="utf8")):
        r = json.loads(x)
        left = left_of(r)
        if left is not None and sum(left.values()) <= int(pmax) and ww.units(left) >= 5:
            rows.append((sum(left.values()), at, r))
    rows.sort(key=lambda z: z[:2])
    print("models with S >= 5 and P <=", pmax, len(rows), flush=True)
    done = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    t0, stat, last = time.time(), Counter(), None
    for p, _, r in rows:
        lab = f"{r['content']}|{r['group']}|{r['extra']}"
        used[lab] += 1
        if used[lab] > int(per):
            continue
        key = "C20-" + hashlib.sha256(json.dumps([r["h"], r["s"], r["kappa"]]).encode()).hexdigest()[:8].upper()
        if key in done:
            continue
        if time.time() - t0 > float(seconds):
            stat["left out: time"] += 1
            continue
        last, n0 = p, ww.units(left_of(r))
        rec = {"key": key, "label": lab, "P index": p, "S index": n0} | record(lat, R, r)
        rec["definition"] = {k: r[k] for k in ("kappa", "group", "h", "s", "frame", "content", "extra")}
        done.add(key)
        seen["same S" if rec.get("S") == n0 else "S changes"] += 1
        stat["not reproduced" if not rec["reproduced"] else "a broken vector finds no pair" if rec["pairs left"] is None else "out of the window" if rec["miss"] > 0.5 else "no top" if "tests" not in rec else "all" if rec["D = 0"] else "no D = 0 found"] += 1
        with open(out, "a", encoding="utf8") as f:
            f.write(json.dumps(rec, default=lambda v: v.item()) + "\n")
        if sum(seen.values()) % 25 == 0:
            print(sum(seen.values()), "P", p, dict(stat), dict(seen), f"{time.time() - t0:.0f} s", flush=True)
    print("END last P", last, dict(stat), dict(seen), f"{time.time() - t0:.0f} s")
    if lst:
        good = sorted((x for x in map(json.loads, open(out, encoding="utf8")) if x.get("D = 0")), key=lambda x: (x["P"], x["key"]))
        models = [{"key": x["key"], "case": CASE, "kind": "S" if x["separate"] else "G", "P": x["P"], "m": None, "pairs left": x["pairs left"], "extra vectors": x["extra vectors"], "H_u by rank": x["top"]["H_u by rank"], "gauge group": x["definition"]["group"],
                   "432 h": x["definition"]["h"], "432 s": x["definition"]["s"], "432 frame a, b, w, F": x["definition"]["frame"], "order": x["order"], "torsion": x["torsion"], "S": x["S"], "miss": x["miss"]} for x in good]
        Path(lst).write_text('{"note": "case 20: forces window, cubic top and D = 0; names are not classes",\n"models": [\n' + ",\n".join(map(json.dumps, models)) + "\n]}\n", encoding="utf8")
        print(len(models), "models in", lst)


def count(path):
    rows = [x.rstrip("\n").split("|") for x in open(path, encoding="utf8")]
    n = sum(int(r[0]) for r in rows)
    print("models", n, "contents", len(rows), "seen once", sum(r[0] == "1" for r in rows), "| Good-Turing, part of the models with a content not seen:", round(sum(r[0] == "1" for r in rows) / n, 4))
    by, bad = {}, 0
    for c, a, b in rows:
        left = fo.after_breaking(fo.parse(a), fo.parse(b))
        if left is None:
            bad += int(c)
            continue
        by.setdefault(fo.text(left), [left, 0])[1] += int(c)
    print("contents after breaking", len(by), "models where a broken vector finds no pair", bad)
    t = {}
    for left, c in by.values():
        p, s = sum(left.values()), ww.units(left)
        t.setdefault("S < 5" if s < 5 else "S >= 5", Counter())[p] += c
    for k, v in t.items():
        print(k, "models", sum(v.values()), "by P", dict(sorted(v.items())[:14]))
    small = sorted((sum(v[0].values()), k) for k, v in by.items() if sum(v[0].values()) <= 16)
    ok = Counter()
    for p, k in small:
        ok[p, "in" if window(by[k][0]) <= 0.5 else "out", "S >= 5" if ww.units(by[k][0]) >= 5 else "S < 5"] += 1
    print("contents up to 16 pairs (P, window, S):", dict(sorted(ok.items())))


if __name__ == "__main__":
    count(sys.argv[2]) if sys.argv[1] == "count" else main(*sys.argv[1:])
