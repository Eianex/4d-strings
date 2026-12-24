# ruff: noqa: E501
"""The programs of a2cubed-filters-91 on the models of data/wide2.json, unchanged (task wide2-filters).

`list TREE WIDE2.json`   adds the models of wide2.json (key, case, 432 h, 432 s, frame, order, torsion: nothing else is used) to TREE/data/a2cubed_wide.json,
                         where TREE is an extracted copy of agents/opus-5.5-high of a2cubed-filters-91 @ 34390695.
`run TREE MODULE ARGS`   runs TREE/scripts/MODULE.py main(*ARGS), or MODULE:FUNCTION; the process stops itself above 200 MB.
`same A.json B.json KEYS` control: entry by entry equality with the published table, computing time apart.
                         Before it, replace TREE/scripts/a2cubed_51_neutrinos_scan.py by that of local-other-torsions @ cb8b516c (which of Q and its conjugate is Q, by net number);
                         a2cubed_alist_ceiling.py @ a6fda64d must also be in TREE/scripts for the ceiling. PYTHONPATH: TREE/scripts, src and this directory.
`twins NEW.json OLD.json` entries with the same signature (fine label, cubic couplings, characters), as count() of a2cubed_filters_all.py.
"""

import importlib
import json
import os
import sys
import threading
import time
from pathlib import Path

LIMIT = 200.0


def guard():
    import a2cubed_check_models as cm

    def loop():
        while True:
            if cm.memory() > LIMIT:
                print("STOP: over", LIMIT, "MB", flush=True)
                os._exit(3)
            time.sleep(0.2)

    threading.Thread(target=loop, daemon=True).start()


def make(tree, wide2):
    p = Path(tree) / "data" / "a2cubed_wide.json"
    d = json.loads(p.read_text(encoding="utf8"))
    have = {e["key"] for e in d["models"]}
    n = 0
    for m in json.loads(Path(wide2).read_text(encoding="utf8"))["models"]:
        if m["key"].isdigit():  # the program reads an all-digit key as a row of the old table
            m["key"] = "w" + m["key"]
        if m["key"] in have:
            print("already in the list:", m["key"])
            continue
        d["models"].append({"key": m["key"], "case": str(m["case"]), "432 h": m["432 h"], "432 s": m["432 s"], "432 frame a, b, w, F": m["432 frame a, b, w, F"],
                            "engine (order of planes, torsion)": [m["order"], m["torsion"]], "passes [P<=18, F3, F4, F5]": [False] * 4, "source": "wide2"})
        n += 1
    p.write_text(json.dumps(d), encoding="utf8")
    print("added", n, "of", len(d["models"]))


def run(tree, module, *args):
    sys.path.insert(0, str(Path(tree) / "scripts"))
    guard()
    name, _, fun = module.partition(":")
    getattr(importlib.import_module(name), fun or "main")(*args)
    import a2cubed_check_models as cm

    print(f"{cm.memory():.0f} MB at the end")


def same(a, b, keys):
    x, y = (json.loads(Path(p).read_text(encoding="utf8")) for p in (a, b))
    for k in keys.split(","):
        u, v = ({s: t for s, t in z[k].items() if s != "seconds"} for z in (x, y))
        print(k, "equal" if u == v else {s: (u.get(s), v.get(s)) for s in {*u, *v} if u.get(s) != v.get(s)})


def twins(new, old):
    def sign(r):
        ch = sorted((n, z, x["characters"]) for n, s in r["symmetries"].items() for z, x in s.items())
        return json.dumps([r["signature"]["fine"], r["yukawas"]["Q, u, H_u"], r["yukawas"]["couplings"], r["yukawas"]["y_t / g"], ch])

    x, y = (json.loads(Path(p).read_text(encoding="utf8")) for p in (new, old))
    groups = {}
    for k, r in [*y.items(), *x.items()]:
        groups.setdefault(sign(r), []).append(k)
    print("entries", len(x), "distinct", len({sign(r) for r in x.values()}), "groups with a new one repeated:", [g for g in groups.values() if len(g) > 1 and any(k in x for k in g)])
    fine = {}
    for k, r in [*y.items(), *x.items()]:
        fine.setdefault(r["signature"]["fine"], []).append(k)
    print("same fine label only:", [g for g in fine.values() if len(g) > 1 and any(k in x for k in g)])


if __name__ == "__main__":
    {"list": make, "run": run, "same": same, "twins": twins}[sys.argv[1]](*sys.argv[2:])
