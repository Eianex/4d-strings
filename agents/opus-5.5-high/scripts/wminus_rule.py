# ruff: noqa: E501, E741
r"""The rule of two plus one (task w-minus).  Under the half turn of one plane an untwisted triple has classes (c + 4, c, c) = 3 [c] - D, D = [c] - [c + 4]; every twisted triple of the quiet plane has one class.
A light Higgs pair with neutral mu and a swallowed pair of fields also count as one D each.  So modulo 3 each kind of field needs a sum of n terms +-D to vanish, n = untwisted r-fixed triples + swallowed r-fixed pairs + (1 for the doublets): impossible if n = 1.
Run: python FILE HALL.json OUT.json : applies the rule to every solution, then the whole problem (z3) to those that pass."""

import json
import sys
from collections import Counter
from fractions import Fraction as F

import wminus_charges as C
import wminus_class as K
import wminus_flags as W


def units(data):
    it, _, _, _, _, eaten = data
    n = {k: 0 for k in "QudLe"}
    n["L"] = 1
    for a in it:
        if a["kind"] != "0" and a["at"] == "U" and a["fixed"]:
            n[a["kind"].strip("-")] += 1
    for k, _ in eaten:
        n[k] += 1
    return n


if __name__ == "__main__":
    o = W.orbits()
    sec = {t: m for v in C.second(o, "B").values() for t, m in v}
    L = [e for e in json.load(open(sys.argv[1])) if e["D"] == "fine"]
    L.sort(key=lambda e: (not e["whole"], F(e["k_Y"]), e["model"]))
    tab, out = Counter(), []
    for e in L:
        tag = ("top" if e["top"] else "no top", "whole" if e["whole"] else "fractional")
        if K.items(e, sec)[0] is None:
            tab[(*tag, "r of order 4")] += 1
            continue
        d = K.setup(e, sec)
        n = units(d)
        bad = [k for k in n if n[k] == 1]
        if bad:
            tab[(*tag, "n = 1 for " + " ".join(bad))] += 1
            continue
        res = {}
        for name, ask in (("families", {"families"}), ("neutrino", {"families", "neutrino"}), ("all", {"families", "neutrino", "D"})):
            S, x, fam = K.build(d, ask)
            S.set("timeout", 60000)
            res[name] = str(S.check())
            if res[name] != "sat":
                break
        tab[(*tag, "passes the rule", str(res))] += 1
        out.append({"model": e["model"], "k_Y": e["k_Y"], "Y": e["Y"], "whole": e["whole"], "top": bool(e["top"]), "n": n, **res})
        print(out[-1], flush=True)
        json.dump(out, open(sys.argv[2], "w"))
    for k in sorted(tab):
        print(k, tab[k])
