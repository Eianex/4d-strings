# ruff: noqa: E501
r"""plane_exchange_{action,vacuum,flat} over every published model whose A2 block splits off (cases 5, 6, 12, 20, 21) (task plane-exchange).

For each model: the ten anomaly conditions, all cubic terms, then every gamma of order 4 on the fields; of those with all pairs massive, one H_u protected
and rank-3 down and lepton matrices by phase, the best by (dimension-4 operators absent, rank of the up matrix) go through D = 0 and the exact labels.
Run: python FILE OUT.jsonl 78|wide [KEY ...]      (one model after another; done ones are skipped)
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_rules as ru
import numpy as np
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from a2cubed_check_engine import Model, a2cubed_right
from a2cubed_check_left import Left
from plane_exchange_action import N48, Action, flux

AUTO = {"5", "6", "12", "20", "21"}


def models(which):
    if which == "78":
        p = "data/a2cubed_definitions.json"
        good = {}
        for x in map(json.loads, open("data/a2cubed_check.jsonl", encoding="utf8")):
            good[x["row"]] = [(m["order"], m["torsion"]) for m in x["models"]]
        for i, m in enumerate(json.load(open(p, encoding="utf8"))["models"]):
            if str(m["case"]) in AUTO:
                for o, t in good.get(i, [])[:1]:
                    yield f"78:{i}", p, i, o, t
    else:
        p = "data/a2cubed_wide.json"
        for i, m in enumerate(json.load(open(p, encoding="utf8"))["models"]):
            if str(m["case"]) in AUTO and (which == "wide-all" or all(m["passes [P<=18, F3, F4, F5]"])):
                yield m["key"], p, i, *m["engine (order of planes, torsion)"]


def build(p, i, order, torsion):
    d = json.load(open(p, encoding="utf8"))
    m = d["models"][i]
    c = d["cases"][str(m["case"])]
    lat = Left(c["blocks"], c["code"], c["perm"], c["sign"])
    h, s = (np.array(m[k], float) / 432 for k in ("432 h", "432 s"))
    fr = [np.array(x, float) / 432 for x in m["432 frame a, b, w, F"]]
    R = cm.glue_vectors(lat)
    mod = Model(lat, a2cubed_right(), R if order == 0 else R[[1, 0, 2]], h, s, torsion)
    return ru.Fields(i, mod, fr)


def study(fl, top=40):
    act = Action(fl)
    x = flux(act)
    rec = {"fields": len(fl.f), "exchanged pairs": len(act.pair) // 2, "ten anomaly conditions": not any(map(any, x["residues"])), "hidden": all(v == [w] for v, w in x["hidden roots by level: [found], c x level"].values()),
           "control: the same with W neutral": not any(map(any, flux(act, w=0)["residues"]))}
    cub = Counter((sum(act.eta[i] for i in t) - N48 // 2) % N48 for t in ru.cubic(fl) if not any(i in act.pair for i in t))
    rec["cubic terms invariant, not"] = [cub[0], sum(cub.values()) - cub[0]]
    lb = pv.Labels(act)
    rec["free characters, torsion"] = [lb.free, lb.torsion]
    r = pv.scan(lb)
    if r is None:
        return rec | {"gamma of order 4": "none"}
    found, stat = pv.sweep(lb, *r)
    rec["gamma"] = {k: v for k, v in stat.items() if not k.startswith("ranks")}
    rec["kept (ranks up >= 1, 3, 3)"] = len(found)
    ev = pf.Study(act, lb)
    rows = []
    for y in found:
        a = ev.phases(y)
        rows.append((bool(set(a["allowed by phase"]) & {"udd", "QLd", "LLe", "L H_u", "mu"}), -a["up rank by phase"], len(a["allowed by phase"]), len(rows), y, a))
    rec["kept by (dimension 4 allowed, up rank)"] = {str(k): v for k, v in sorted(Counter((r[0], -r[1]) for r in rows).items())}
    rows.sort(key=lambda t: t[:4])
    n, flat, tried = Counter(), [], Counter()
    for r in rows:
        k = str((r[0], -r[1]))
        if tried[k] >= top:
            continue
        tried[k] += 1
        f = ev.flat(r[4])
        n[k, f["Cartan D = 0"] and f["all broken but Y"]] += 1
        if f["Cartan D = 0"] and f["all broken but Y"]:
            flat.append(r[5] | f | ev.masses(r[4], [int(i) for i in f["|v|^2"]]) | {"gamma": r[4].tolist()})
        if al.memory() > 190:
            raise MemoryError
    rec["D = 0 (Cartan) and only Y left"] = {f"{a} {b}": v for (a, b), v in sorted(n.items(), key=str)}
    good = Counter((str((bool(set(f["allowed by phase"]) & {"udd", "QLd", "LLe", "L H_u", "mu"}), f["up rank by phase"])), tuple(f["massless pairs"]), f["up rank"], f["down rank (one H_d component)"], f["lepton rank over all L"], f["pairs of vevs joined by a hidden root"] == 0) for f in flat)
    rec["flat ones: (dimension 4, up rank by phase), massless pairs, up, down, lepton rank with the vevs, no root D-term"] = {str(k): v for k, v in sorted(good.items(), key=str)}
    flat.sort(key=lambda f: (bool(set(f["allowed by phase"]) & {"udd", "QLd", "LLe", "L H_u", "mu"}), len(f["massless pairs"]), -f["up rank by phase"], len(f["allowed by phase"]), f["F equations with an allowed term"] - f["vevs used"], f["pairs of vevs joined by a hidden root"]))
    rec["flat, all pairs massive, ranks 3, 3: allowed operators, unknowns - charges - F equations"] = {
        str(k): v for k, v in sorted(Counter((*f["allowed by phase"], f["vevs used"] - f["charges broken"] - f["F equations with an allowed term"]) for f in flat if not f["massless pairs"] and f["up rank"] >= 3 and f["down rank (one H_d component)"] >= 3 and f["lepton rank over all L"] >= 3).items(), key=str)
    }
    rec["singlets left out by rounding"] = ev.dropped
    rec["best"] = flat[:4]
    return rec


def main(out, which, *keys):
    have = {json.loads(x)["key"] for x in open(out, encoding="utf8")} if Path(out).exists() else set()
    for key, *m in models(which):
        if key in have or (keys and key not in keys):
            continue
        t = time.time()
        rec = {"key": key, "order, torsion": m[2:]}
        try:
            rec |= study(build(*m))
        except (AssertionError, StopIteration) as err:
            rec["failed"] = repr(err)
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(rec, default=int) + "\n")
        print(key, {k: v for k, v in rec.items() if k not in ("key", "best")}, f"{time.time() - t:.0f} s {al.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
