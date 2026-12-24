# ruff: noqa: E501
"""Proton hexality in the wide a2cubed contents: runs the programs of local-hexality (db842d1d) unchanged on them (task wide-hexality).

Rows 0-90: the 91 contents of a2cubed_wide.json that pass its filters, in the order of the file; rows 91 on: wide2.json (local-wide-2).
a2cubed_hexality_{scan,more}.py must be on the path. The process stops itself above 200 MB.
Run: python FILE defs a2cubed_wide.json wide2.json DEFS_OUT.json
     python FILE scan DEFS CHECK|- OUT.jsonl all|ROW,ROW|KEY,KEY         order 6, every parity x triality
     python FILE more DEFS CHECK|- OUT.jsonl STEPS all|...               steps of a2cubed_hexality_more.py
     python FILE lifts DEFS CHECK|- OUT.jsonl all|...                    orders 4 and 9 that act as parity and triality, and their products
CHECK = a2cubed_check.jsonl for the 78 old contents (controls), - for the wide ones.
"""

import json
import os
import sys
import threading
import time
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_hexality_more as hm
import a2cubed_hexality_scan as hs
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np


def watchdog(top=200):
    def look():
        while True:
            if cm.memory() > top:
                print("stopped above", top, "MB", flush=True)
                os._exit(3)
            time.sleep(0.5)
    threading.Thread(target=look, daemon=True).start()


def defs(wide, wide2, out):
    d = json.load(open(wide, encoding="utf8"))
    cases = {k: v | {"432 chi": [0] * 22} for k, v in d["cases"].items()}
    a = [m for m in d["models"] if all(m["passes [P<=18, F3, F4, F5]"])]
    ms = [{"key": m["key"], "case": m["case"], "432 h": m["432 h"], "432 s": m["432 s"], "432 frame a, b, w, F": m["432 frame a, b, w, F"],
           "order, torsion": m["engine (order of planes, torsion)"], "factor": m["SM a separate factor"], "list": "wide"} for m in a]
    ms += [{k: m[k] for k in ("key", "case", "432 h", "432 s", "432 frame a, b, w, F")} |
           {"order, torsion": [m["order"], m["torsion"]], "factor": m["kind"] == "S", "list": "wide2"} for m in json.load(open(wide2, encoding="utf8"))["models"]]
    json.dump({"cases": cases, "models": ms}, open(out, "w", encoding="utf8"))
    print(len(a), len(ms), "distinct keys", len({m["key"] for m in ms}))


def lifts(row, known, path):
    """Orders 4 and 9 (and products of order up to 36) that act on the families as parity and triality. Necessary conditions used to prune:
    the fields a character leaves invariant are among those of its square (cube), so the parent must be D-flat with every other U(1) broken."""
    t0, (o, t, _) = time.time(), known[row]
    f = rf.load(path, row, o, t)
    for mm in f.mult:
        mm.pop("odd", None)
    g = ps.Group(f)
    net, fl = hs.Net(g, ps), hs.Flat(g)

    def full(*gens):
        r = fl.look(g.even(list(gens)))[0]
        return r["D"] == "possible" and r["U1 left"] == 0
    sides, res = {}, {}
    for p, n in ((2, 4), (3, 9)):
        chars = net.scan(p)[0]
        base = [c for c, q in chars if q["w"] == q["m"] == 0 and ((p == 2 and q["x"] == 1) or (p == 3 and q["x"] == 0 and q["t"])) and full((c, p))]
        par = [c for c, q in chars if not any(q[k] for k in "wmxt") and c.any() and ps.canonical(c, p)]
        fine = [c for c in par if full((c, p))]
        res[f"order {n}"] = {"parents": len(par), "D-flat, no other U(1)": len(fine)}
        print("   ", row, n, res[f"order {n}"], len(base), f"{time.time() - t0:.0f} s", flush=True)
        got, tried = hm.lifts(net, n, fine)
        new = [c for c, q in got if q["w"] == q["m"] == 0 and ((n == 4 and q["x"] == 2) or (n == 9 and q["x"] == 0 and q["t"] in (3, 6)))]
        flat = [c for c in new if full((c, n))]
        res[f"order {n}"] |= {"tried": tried, "act as wanted": len(new), "D-flat, no other U(1) left": len(flat), "order " + str(p) + " D-flat, no other U(1) left": len(base)}
        print("   ", row, n, res[f"order {n}"], f"{time.time() - t0:.0f} s", flush=True)
        sides[n] = [(n // p * c, False) for c in base] + [(c, True) for c in flat]
    net.prepare(36)
    tab, best = {}, []
    for b, nb in sides[9]:
        for lo in range(0, len(sides[4]), 256):
            part = sides[4][lo:lo + 256]
            chis = np.array([(9 * a + 4 * b) % 36 for a, _ in part], np.int64).reshape(-1, len(g.div))
            for i, c in net.nets(chis, 36):
                if not hs.good(c, 36):
                    continue
                r = fl.look(g.even([(part[i][0], 4), (b, 9)]))[0]
                k = f"{'new' if nb or part[i][1] else 'order 6'}: D {r['D']}, U(1) left {r.get('U1 left', '-')}"
                tab[k] = tab.get(k, 0) + 1
                if r.get("U1 left") == 0:
                    best.append([int(v) for v in chis[i]])
    return {"row": row, **res, "products": len(sides[4]) * len(sides[9]), "good charges": tab, "survivors": best[:20], "seconds": round(time.time() - t0), "MB": round(cm.memory())}


def main(mode, path, check, out, *a):
    watchdog()
    if check == "-":
        ms = json.load(open(path, encoding="utf8"))["models"]
        known, names = {i: (*m["order, torsion"], m["factor"]) for i, m in enumerate(ms)}, [m["key"] for m in ms]
    else:
        known, names = ps.rows(check), {}
    which, steps = a[-1], a[0]
    rows = list(known) if which == "all" else [int(x) if len(x) < 4 else names.index(x) for x in which.split(",")]
    done = {json.loads(x)["row"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for row in rows:
        if row in done:
            continue
        try:
            r = hs.content(row, known, path) if mode == "scan" else lifts(row, known, path) if mode == "lifts" else hm.study(row, known, path, steps)
        except (AssertionError, StopIteration, KeyError, ValueError) as e:
            print(row, names[row] if names else "", "ERROR", repr(e), flush=True)
            continue
        r = {"key": names[row] if names else str(row), **r}
        if mode == "scan":
            print(row, r["key"], r["MB"], "MB", r["seconds"], "s", r["characters"], *(f"| {k}: {r[k]['order 3 alone']} products {r[k]['products']} good {r[k]['good charges']} D {r[k]['D']}" for k in ("hexality", "R")), flush=True)
        else:
            print(row, r["key"], {k: v for k, v in r.items() if k not in ("exact proofs", "row", "key", "steps")}, flush=True)
        with open(out, "a", encoding="utf8", newline="\n") as h:
            h.write(json.dumps(r, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    defs(*sys.argv[2:]) if sys.argv[1] == "defs" else main(*sys.argv[1:])
