# ruff: noqa: E501
"""Order-6 symmetries (proton hexality and relatives) and what each protecting symmetry says about neutrinos (task wide-proton).

An order-6 symmetry is an order-2 character times an order-3 one, both kept by the same vevs, and both must let every extra pair weigh, keep rank 3 and be
D-flat. Tried here: every such order-2 character times every order-3 character of grade A or B. That contains every order-6 symmetry whose order-3 part already forbids
udd, QQQL and uude (hexality = parity x baryon triality is one). Not contained: order-3 parts of lower grade with family-dependent charges.
A point passes with exact rational |v|^2, D = 0 with the Fayet-Iliopoulos term and no root left, as in wide_proton_scan.py.
Run: python FILE old DEFINITIONS.json CHECK.jsonl PROTON_SCAN.jsonl OUT.jsonl ROW ...      (chars from a2cubed_proton_scan.jsonl)
     python FILE wide DEFINITIONS.json a2cubed_wide.json SCAN.jsonl OUT.jsonl [KEY ...]       (chars from wide_proton_scan.py)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import wide_proton_scan as ws

FLAV = ("udd", "QLd", "LLe", "LHu", "QQQL", "uude")


def weinberg(o, mod):
    """Number of light L with L L H_u H_u allowed by themselves (0 to 3)."""
    p = o["phases"]
    return sum(all((2 * a[k] + 2 * p["Hu"][k] - p["W"][k]) % n == 0 for k, n in enumerate(mod)) for a in p["L"])


def kind(o, mod):
    """Name of the symmetry on the light fields."""
    p, wb = o["phases"], weinberg(o, mod)
    same = all(len(set(p[k])) == 1 for k in ("Q", "u", "d", "L", "e"))
    bad = [k for k in FLAV if o[k]]
    neutral = not any(p["W"])
    if not same or not neutral:
        return ("R, " if not neutral else "") + ("families equal" if same else "family dependent") + f", Majorana for {wb} L" + (", allows " + " ".join(bad) if bad else "")
    if not bad:
        return "hexality" if wb == 3 else "Z3 of B + L - 2Y (or its product with parity), no Majorana"
    return "baryon triality" if wb == 3 and bad == ["QLd", "LLe", "LHu"] else f"universal, Majorana for {wb} L, allows " + " ".join(bad)


def best(opts, mod):
    """Option of the highest grade, then most Majorana, then mu forbidden."""
    return min(opts, key=lambda o: (ps.ORDER.index(o["grade"]), -weinberg(o, mod), o["mu"])) if opts else None


def load(defs, row, oder):
    f = rf.load(defs, row, *oder)
    for m in f.mult:
        m.pop("odd", None)
    return f, ps.Group(f)


def record(g, gens, s, y):
    kept = pv.kept(g, s)
    opts = g.test(kept)
    mod = [n for _, n in kept]
    o = best(opts, mod)
    return {"n": max(mod), "group": mod, "grade": o["grade"], "kind": kind(o, mod), "Majorana L": weinberg(o, mod), "mu allowed": o["mu"], "vevs": len(s), "roots left": pv.roots_left(g, s),
            "phases": {k: str(v) for k, v in o["phases"].items()}, "exchange": pv.exchange(g, kept), "chi": [[[int(v) for v in c], n] for c, n in gens],
            "set": [[int(v) for v in g.comp[g.s[p]]] for p in s], "|v|^2": [str(v) for v in y]}  # fmt: skip


def content(name, g, two, three, out):
    t0, stat, rec, seen = time.time(), Counter(), {**name, "order 2, rank 3": len(two), "order 3, grade A or B": len(three)}, set()
    names, found = Counter(), []
    for c3 in three:
        o = best(g.test([(c3, 3)]), [3])
        names[kind(o, [3])] += 1
    rec["order 3 kinds"] = dict(names)
    for c3 in three:
        for c2 in two:
            gens = [(c2, 2), (c3, 3)]
            opts = g.test(gens)
            stat["products"] += 1
            if not opts:
                continue
            stat["masses"] += 1
            o = best(opts, [2, 3])
            if ps.ORDER.index(o["grade"]) > 1:
                continue
            stat["ranks 3"] += 1
            on = g.even(gens)
            fl = g.flat(on)
            stat[f"{kind(o, [2, 3])} | {'Cartan flat' if fl else 'not flat'}"] += 1
            if fl:
                found.append((ps.ORDER.index(o["grade"]), -weinberg(o, [2, 3]), len(found), gens, on))
    rec["statistics"], rec["points"], none = dict(stat), [], 0
    for *_, gens, on in sorted(found, key=lambda x: x[:3])[:40]:
        s, y, _ = ws.exact_point(g, on)
        if y is None:
            none += 1
            continue
        if tuple(s) not in seen:
            seen.add(tuple(s))
            rec["points"].append(record(g, gens, s, y))
    rec["without exact point"], rec["seconds"] = none, round(time.time() - t0)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(rec, separators=(",", ":"), default=int) + "\n")
    print(json.dumps({k: v for k, v in rec.items() if k != "points"}), *((p["kind"], p["grade"], p["group"], p["vevs"], "roots", p["roots left"], "mu", p["mu allowed"]) for p in rec["points"][:4]), sep="\n    ", flush=True)
    print("   ", round(cm.memory()), "MB", flush=True)


def main(mode, defs, *a):
    if mode == "old":
        check, scan, out, *rows = a
        known, kept = ps.rows(check), {}
        for x in open(scan, encoding="utf8"):
            r = json.loads(x)
            for k in r["kept"]:
                kept.setdefault(r["row"], {})[k[0], tuple(k[1])] = k[2]
        for row in map(int, rows):
            _, g = load(defs, row, known[row][:2])
            bad = sum(ps.best(g.test([(c, n)])) != gr for (n, c), gr in kept[row].items() if n in (2, 3))
            two = [c for (n, c), _ in kept[row].items() if n == 2]
            two = [c for c in two if max(min(o["ranks"]) for o in g.test([(c, 2)])) == 3]
            content({"row": row, "grades that differ from the published scan": bad}, g, two, [c for (n, c), gr in kept[row].items() if n == 3 and gr in "AB"], out)
        return
    wide, scan, out, *keys = a
    ms = ws.definitions(wide, defs)
    done = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for x in open(scan, encoding="utf8"):
        r = json.loads(x)
        three = [p["chi"] for p in r["points"] if p["n"] == 3 and p["grade"] in "AB"] + [p[1] for p in r.get("no exact point", []) if p[0] == 3]
        if not three or r["key"] in done or (keys and r["key"] not in keys):
            continue
        _, g = load(defs, r["row"], ms[r["row"]]["engine (order of planes, torsion)"])
        two = []
        for blk in g.scan(2):
            for c in blk:
                if any(c) and max((min(o["ranks"]) for o in g.test([(c, 2)])), default=0) == 3 and g.flat(g.even([(c, 2)])):
                    two.append(tuple(int(v) for v in c))
        content({"row": r["row"], "key": r["key"]}, g, two, three, out)


if __name__ == "__main__":
    main(*sys.argv[1:])
