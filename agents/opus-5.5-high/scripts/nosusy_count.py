# ruff: noqa: E501
r"""Cubic couplings of the massless scalars of 610, 607 and 2532 allowed by the exact selection rules  (task nosusy-cubic).

At the rational point the right-moving momentum is conserved exactly (`strict`); at another point only modulo P3.  H = scalar of h, theta^2 h or theta^4 h, the sectors
where no gravitino survives.  Lemma: a coupling without H lives in <theta> or <theta h>, both supersymmetric, and is zero.
`fixed H`: H fields that no torus modulus couples to at first order; if there are none, every H is massive at a generic point and no cubic is left there.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CACHE [STATES607]
CACHE: orb0.pkl (e6_no_susy_orbits.setup).  STATES607: output of e6_region_masses.py CACHE --states 5 "[0,0,1,1,0,0,0,1,1,0,1,0,0,0]" 1 STATES607 (7 minutes).
"""
import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_region_masses as em
import numpy as np
from e6_cubics_2532 import group, triples

OUT = Path(__file__).resolve().parents[1] / "data" / "nosusy_count.json"


def count(m):
    s, t = m.S, triples(m)
    high = {i for i, x in enumerate(s) if x["al"] and x["a"] % 2 == 0}
    mod = {i for i, x in enumerate(s) if x["k"] == (0, 0) and np.abs(x["q"]).max() < 1e-9}
    red = {i for i, x in enumerate(s) if x["col"] != (0, 0)}
    neutral = {i for i, x in enumerate(s) if (x["col"], x["t3"], x["Y"]) == ((0, 0), 0, 0)}
    moved = {i for x in t if mod & set(x) for i in x if i in high}
    out = {"complex components": len(s), "H": len(high), "cubics": len(t),
           "without H": sum(not high & set(x) for x in t),
           "that see a supersymmetry": sum(group([s[i]["k"] for i in x]) is not None for x in t),
           "with a torus modulus": sum(bool(mod & set(x)) for x in t),
           "all neutral under the Standard Model": sum(set(x) <= neutral for x in t),
           "with colour": sum(bool(red & set(x)) for x in t),
           "components in some cubic": len({i for x in t for i in x}), "fixed H": len(high - moved),
           "sectors": [[*map(list, k), n] for k, n in sorted(Counter(tuple(sorted(s[i]["k"] for i in x)) for x in t).items())]}
    return out


def six07(path):
    r = pickle.loads(Path(path).read_bytes())
    root = next(np.array([float(Fr(x)) for x in t[2].split()]) for t in r["rows"]
                if t[0] == t[1] == 0 and Fr(t[3].split()[0]) == 1 and any(x != "0" for x in t[2].split()))
    # colour and weak are not read for 607: the columns that use them are dropped
    out = count(em.Model("607", r["rows"], np.array(r["ginv"]), [root], root, np.zeros(14), strict=True))
    for k in ("all neutral under the Standard Model", "with colour"):
        del out[k]
    return out


if __name__ == "__main__":
    out = json.loads(OUT.read_text()) if OUT.exists() else {}
    out["610 rational"] = count(em.example(610, None, None, strict=True))
    for p in ("gauge", "sm"):
        out[f"610 region, {p}"] = count(em.example(610, None, p))
    out["2532 rational"] = count(em.example(2532, sys.argv[1], None, strict=True))
    for p in ("plane", "generic"):
        out[f"2532 region, {p}"] = count(em.example(2532, sys.argv[1], p))
    if len(sys.argv) > 2:
        out["607 rational"] = six07(sys.argv[2])
    for k, v in out.items():
        print(k, {a: b for a, b in v.items() if a != "sectors"})
    OUT.write_text(json.dumps(out, indent=1) + "\n")
