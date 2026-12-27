# ruff: noqa: E501
r"""Masses and Yukawas, at a general point, of the parts of m4_exact_subsets.py that keep a top, one protected Higgs pair and no massless extra pair by classes, and where F = 0 is solvable or has no
equation to that degree (task m4-exact).  Exact coefficients of degree 3 and 4, one drawn number per hidden invariant above: only ranks are used.
Run: python FILE LABELS.pkl SUBSETS.json OUT.json MASS_VEVS YUKAWA_VEVS [SECONDS]
"""

import json
import os
import sys
import time

import m1_m4_detail as md


def main(labels, subs, out, nm, ny, seconds=1e9):
    t0, todo = time.time(), {}
    for k, r in json.load(open(subs)).items():
        for p in r["parts"]:
            o = list(p.get("too many conditions by degree", {}).values())
            if p["small vevs"] and p["top by classes"] and p["massless"]["L"] == 1 and sum(p["massless"].values()) == 1 and (not p["equations"] or not o or o[-1] == 0):
                todo.setdefault(" ".join(sorted(p["names"], key=float)), {"from": k, "equations": p["equations"], "too many": o})
    res = json.load(open(out)) if os.path.exists(out) else {}
    for k in sorted(todo, key=lambda k: -len(k.split())):
        if k in res:
            continue
        if time.time() - t0 > float(seconds):
            print("stopped by the clock", len(res), "of", len(todo))
            break
        try:
            res[k] = todo[k] | {"options": md.detail(labels, {"vevs": k.split()}, int(nm), int(ny))}
        except (ValueError, IndexError, AssertionError) as e:
            res[k] = todo[k] | {"options": [], "error": repr(e)}
        x = res[k]["options"][0] if res[k]["options"] else {}
        print(len(res), "of", len(todo), "|", len(k.split()), "vevs, eq", res[k]["equations"], res[k]["too many"], "| no mass", x.get("extra without mass"), x.get("doublet pairs without mass"), "up", x.get("up"), "down", x.get("down"), "lep", x.get("leptons"),
              {a: b for a, b in x.get("proton", {}).items() if b is not None}, f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
