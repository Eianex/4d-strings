# ruff: noqa: E501
"""Exact Z3 of the A2^3 strings against the charged matter it leaves without mass (task top-recheck, relation of relations-17 at levels 2, 2, 10/3).

Per string:
  identity   for each of the 22 gauge charges b: sum b T(colour)/2 = sum b T(weak)/2 = sum b Y^2/(10/3) over the massless fields (one axion)
  copies     sizes of the groups of components with the same Standard Model labels and the same 22 charges; relations-17 had groups of 3 only
  fractional number of components whose electric charge plus colour triality is not whole
  Z3         characters of order 3 (a2cubed_filters_all.characters: same phase for three families, EVERY other charged pair, exotic ones
             included, can weigh by its phase, W neutral, Yukawas and mu allowed) that forbid udd, QQQL and uude; by net number of odd neutral
             singlets, and whether the invariant neutral fields alone solve D = 0 (one component per multiplet; Cartan part when none is found)
Run: python FILE OUT.json KEY,KEY,...
"""

import json
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

import a2cubed_51_neutrinos_models as mo
import a2cubed_51_neutrinos_scan as sc
import a2cubed_filters_all as al
import allorders_labels as lab
import numpy as np
from scipy.optimize import linprog

BASE = mo.DEFS


def case(key):
    if key.isdigit():
        mo.DEFS = BASE
        r = next(r for r in map(json.loads, open(lab.DATA / "a2cubed_check.jsonl", encoding="utf8")) if r["row"] == int(key))
        k = next(x for x in r["models"] if x["difference with the author's index, all charges"] == 0)
        return sc.Case(int(key), k["order"], k["torsion"])
    m = lab.model(key)
    with tempfile.TemporaryDirectory() as d:
        mo.DEFS = lab.defs(m, d)
        return sc.Case(0, m["order"], m["torsion"])


def study(key):
    c, r = case(key), {}
    q = np.array(c.q.tolist(), float)                                 # one row per component, Standard Model part removed
    s = np.array(c.m.sm.tolist(), int)
    y = np.array(c.m.sm[:, 3].tolist(), float)
    # over full multiplets: sum of (Dynkin label)^2 is 2 x index, for the simple root of colour and of the weak group
    a3, a2, ay = (s[:, 0] ** 2) @ q / 4 / 2, (s[:, 2] ** 2) @ q / 4 / 2, (y**2) @ q / 36 / (10 / 3)
    big = max(1e-9, np.abs(q).max())
    r["identity: largest |colour - weak|, |weak - Y|, largest side (units of the largest charge)"] = [float(np.abs(v).max() / big) for v in (a3 - a2, a2 - ay, a2)]
    top = list(c.top.values())
    g = Counter((*s[i].tolist(), *c.q[i].tolist()) for i in top if s[i].any())
    r["copies of charged fields with equal charges: {size: groups}"] = dict(sorted(Counter(g.values()).items()))
    r["fractional"] = int(sum((v[3] + 3 * v[2] - 2 * (v[0] - v[1])) % 6 != 0 for v in s.tolist()))
    r["exotic charged fields"] = dict(Counter(str(tuple(s[i].tolist())) for i in top if c.name[next(k for k, t in c.top.items() if t == i)] == "?"))
    out = {}
    for chi, h, el in al.characters(c, 3):
        name = al.TYPE.get((3, h, el))
        if name not in ("baryon triality", "B+L-2Y"):
            continue
        v, ev = al.even(c, chi, 3)
        z = Counter(int(v[i]) for _, i in c.neutral)
        net = z[el] - z[-el % 3]
        flat = al.flat_one(c, ev)
        how = "D = 0, proof" if flat else "none"
        if not flat and len(ev):
            a = c.a[[i for _, i in ev]].T
            how = "Cartan D = 0" if linprog(np.zeros(len(ev)), A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs").status == 0 else "none"
        k = f"{name}, net odd N {net}, {how}"
        out[k] = out.get(k, 0) + 1
    r["Z3 with every charged pair allowed to weigh"] = dict(sorted(out.items()))
    return r


def main(out, keys):
    p = Path(out)
    res = json.loads(p.read_text()) if p.exists() else {}
    for k in keys.split(","):
        if k in res:
            continue
        t = time.time()
        try:
            res[k] = study(k)
        except Exception as e:                                        # reported, never silent
            print(k, "FAILED", repr(e), flush=True)
            continue
        res[k]["seconds"] = round(time.time() - t)
        print(k, json.dumps(res[k]), flush=True)
        p.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
