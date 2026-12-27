# ruff: noqa: E501
"""Maximal sets of vevs that keep the H_u of the cubic top without mu term, and what stays massless there. Search (mu-nogo).

Starts from the D = 0 cores of mu_nogo_program.py and adds neutral components in random order while H_u L has no product for any L
(charges and m_i >= 0; one covector for each L, found by linear programmes). One component for each multiplet. The core has |v|^2 >= 1 and
breaks every charge, so D = 0 (Cartan part) stays solvable; `flat` checks it again. Hidden generators outside the Cartan: not checked.
Run: python FILE DEFINITIONS CHECK|KEYS CONTENT PROGRAM.jsonl OUT.jsonl DRAWS SECONDS
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import mu_nogo_cuts as mc
import mu_nogo_program as mp
import numpy as np
from scipy.optimize import linprog


def flat(m, v):
    """D = 0 with the Fayet-Iliopoulos term and |v|^2 >= 1 on every vev of v."""
    n = len(v)
    a = m.qf[v].T
    return linprog(np.zeros(n + 1), A_eq=np.c_[a, m.tf], b_eq=np.zeros(len(a)), bounds=[(1, None)] * n + [(1e-6, None)], method="highs").status == 0


def main(defs, check, name, prog, out, draws, seconds):
    m, _, g = mp.model(defs, check, name)
    at, t0, rng = {m.name(i): i for i in range(len(g.comp))}, time.time(), np.random.default_rng(3)
    ls = co.sets(m, co.L)
    core = []
    for line in open(prog, encoding="utf8"):
        r = json.loads(line)
        if r["content"] == name and "names" in r:
            core.append((at[r["H_u"]], [at[x] for x in r["names"]]))
    best = None
    for k in range(int(draws)):
        h, v = core[k % len(core)]
        v = list(v)
        cov = {j: mc.farkas(m, v, (h, j), True) for j in ls}
        if any(c is None for c in cov.values()):
            print("core not protected")
            continue
        used = {g.comp[i][0] for i in v}
        for i in rng.permutation(m.vev):
            i = int(i)
            if g.comp[i][0] in used:
                continue
            new = {}
            for j, c in cov.items():  # the old covector often still works
                if m.qf[i] @ c[:-3] + m.rf[i] @ c[-3:] < -1e-9:
                    new[j] = mc.farkas(m, [*v, i], (h, j), True)
                    if new[j] is None:
                        break
            else:
                cov |= new
                v.append(i)
                used.add(g.comp[i][0])
        res = None
        for hd in ls:  # best choice of the light H_d
            d, mu = mc.deficits(m, g, v, h, hd)
            assert mu is None
            pairs = sum(n - r for t, (r, n, _) in d.items() if t not in ("up", "down", "lepton"))
            e = (mc.missing(d), pairs, m.name(hd), d)
            if res is None or e[:2] < res[:2]:
                res = e
            if time.time() - t0 > float(seconds):
                break
        r = {"content": name, "H_u": m.name(h), "H_d": res[2], "vevs": len(v), "flat": flat(m, v), "missing": res[0], "massless pairs": res[1], "ranks": res[3]}
        with open(out, "a", encoding="utf8") as fo:
            fo.write(json.dumps(r | {"names": [m.name(i) for i in v]}) + "\n")
        show = best is None or res[:2] < best
        best = min(best or res[:2], res[:2])
        print(k, json.dumps(r) if show else [r[x] for x in ("H_d", "vevs", "flat", "missing", "massless pairs")], round(time.time() - t0), "s", f"{cm.memory():.0f} MB", flush=True)
        if time.time() - t0 > float(seconds) or cm.memory() > 195:
            break


if __name__ == "__main__":
    main(*sys.argv[1:])
