"""Test 1 of z3xz6-siblings, first half: massless spectra of the 33 three-family rows of z3xz6.json
and of all their (torsion, lift) neighbours, with the code of z3xz6_check_spectrum.py (branch
local-z3xz6-check), unchanged. One line for each model in OUT:
N, tachyons (asserted absent by the code), charged and neutral vectors, left-handed matter fermions.
Z3XZ6_SAMPLE=LOG;LOG adds the candidates of that sample that are not in the 33 rows.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE OUT
(z3xz6.json is read from CHECK_SCRIPTS/../data)
"""

import functools
import json
import os
import sys
import time

import numpy as np
import z3xz6_check_content as ct
import z3xz6_check_spectrum as z

z.right_shifts = functools.lru_cache(None)(z.right_shifts)
z.lattice = functools.lru_cache(None)(z.lattice)
CUT = [*range(6), *range(12, 24)]


def rows():
    """[(name, row)] of the author's table; names A6, B10... = case and row."""
    d = json.loads((z.HERE / "data/z3xz6.json").read_text(encoding="utf8"))["levels sample"]
    out = [(f"{r['case']}{r['row']}", r) for r in d["rows"]]
    # the other candidates of the author's sample, regenerated with z3xz6_levels.py CASE 1000 1
    for p in filter(None, os.environ.get("Z3XZ6_SAMPLE", "").split(";")):
        have = {n for n, _ in out}
        for i, line in enumerate(open(p, encoding="utf8")):
            r = json.loads(line)
            if f"{r['case']}{i}" not in have:
                out.append((f"{r['case']}{i}", r))
    return out


def model(r, t, lift):
    return z.Model(r["case"], [(6, r["216 h"], 1), (3, r["216 s"], 0)], t, lift=lift)


def record(m):
    ch, ne = m.spectrum()
    s = z.summary(ch, ne)
    vec = sorted((n, c) for n in ch for (c, r) in ch[n] if r[0] == 1)
    f = ct.remove_gauginos(ct.fermions(ch, -0.5), ch)
    fer = [
        [*map(int, n), int(k), *map(int, q[CUT])]
        for n, (qs, x) in f.items()
        for q, k in zip(qs, x, strict=True)
    ]
    return {
        "N": s["gravitini (helicity +3/2)"],
        "neutral vectors": sum(sum(v.values()) for v in s["neutral vectors"].values()),
        "neutral matter": s["neutral helicity -1/2, not spacetime"],
        "vectors": [[*map(int, n), *map(int, np.array(c)[CUT])] for n, c in vec],
        "fermions": sorted(fer),
    }


def main(out):
    done = set()
    try:
        with open(out, encoding="utf8") as f:
            for line in f:
                d = json.loads(line)
                done.add((d["name"], d["torsion"], d["lift"]))
    except FileNotFoundError:
        pass
    seen = {}
    for name, r in rows():
        key = (r["case"], tuple(r["216 h"]), tuple(r["216 s"]))
        if key in seen:
            print(name, "same h, s as", seen[key], flush=True)
            continue
        seen[key] = name
        for t in range(3):
            for lift in range(3):
                if (name, t, lift) in done:
                    continue
                t0 = time.time()
                try:
                    x = record(model(r, t, lift))
                except AssertionError as e:
                    x = {"error": str(e.args)}
                with open(out, "a", encoding="utf8") as f:
                    f.write(json.dumps({"name": name, "torsion": t, "lift": lift, **x}) + "\n")
                print(
                    name,
                    t,
                    lift,
                    x.get("error", x.get("N")),
                    len(x.get("vectors", [])),
                    len(x.get("fermions", [])),
                    round(time.time() - t0, 1),
                    flush=True,
                )


if __name__ == "__main__":
    main(*sys.argv[1:])
