# ruff: noqa: E501
r"""Task a2cubed-37, part 2: starts at the published 39-vev set itself (its own |v|^2, random phases), then the walk of a2cubed_37_walk.py.
Run: python FILE FIELDS TERMS OUT.jsonl KW DRAW SECONDS [PHASES = 8] [SET = "37 seed -2"]
Per draw of phases: (a) all other fields kept at zero; (b) every invariant field free. `kept` = vevs of the set still above 1e-5 of the largest.
"""

import json
import sys
from math import pi

import a2cubed_37_check as ck
import numpy as np
from a2cubed_37_model import DATA, memory
from a2cubed_37_walk import Vac, short, walk


def main(fields, terms, out, kw, draw, seconds, phases=8, name="37 seed -2"):
    v = Vac(fields, terms, int(kw), int(draw))
    s = json.loads((DATA / "a2cubed_37_sets.json").read_text(encoding="utf8"))["sets"][name]
    on = np.array([v.inv.index(k) for k in ck.find_vevs(v.m, s)])
    size = np.sqrt(np.array([float(eval(x["|v|^2"], {"__builtins__": {}})) for x in s]) / 48) / pi
    rng, good = np.random.default_rng(int(draw)), []
    print("KW", kw, "draw", draw, "vevs", len(on), "largest |v|", round(size.max(), 3), flush=True)
    for p in range(int(phases)):
        x = np.zeros(v.n, complex)
        x[on] = size * np.exp(2j * pi * rng.random(len(on)))
        r0 = v.eq(np.r_[x.real, x.imag], False)
        for what in ("only the set", "all free"):
            y, res = v.solve_on(x, on) if what == "only the set" else v.solve(x + 1e-3 * (rng.normal(size=v.n) + 1j * rng.normal(size=v.n)))
            z = np.hypot(y[: v.n], y[v.n:])
            kept = int((z[on] > 1e-5 * z.max()).sum())
            line = f"  phases {p} {what}: F, D before {np.abs(r0[: 2 * v.n]).max():.0e}, {np.abs(r0[2 * v.n:]).max():.0e}; after {res:.0e}, kept {kept} of {len(on)}, moved {np.linalg.norm(z - abs(x)) / np.linalg.norm(size):.2f}"
            if res < 1e-10 and z.max() < 0.9:
                st = v.study(y, 1)
                line += " " + str(short(st))
                good.append((v.cost(y, [1, 2]), len(v.flat(y)), y, st))
            print(line, flush=True)
    if good:
        good.sort(key=lambda g: g[0])
        walk(v, good, out, float(seconds), int(draw) + 100)
    print("  MB", memory(), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
