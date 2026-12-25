# ruff: noqa: E501
"""Orders inside one discrete symmetry of content 28: only its even neutral fields get vevs (a2cubed-28).

Prints the symmetry group kept by those vevs, masses of all pairs, the three Yukawa matrices for every light
H_u, H_d candidate of the right phase, the proton operators and the terms of W by degree.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ORDER WHICH [K]   (WHICH: position in `kept`; a
second pair ORDER WHICH joined with + intersects two symmetries: "2 0+3 0")
"""

import itertools
import json
import sys
import time
from collections import Counter

import a2cubed_orders as ao
import a2cubed_rules as ru
import a2cubed_symmetries as sy
import numpy as np


def load():
    return json.loads((ru.DATA / "a2cubed_28_symmetries.json").read_text())


def even_ids(m, which):
    """(field ids on, [(record)])."""
    d, on, rec = load(), None, []
    for w in which.split("+"):
        n, k = w.split()
        r = d[n]["kept"][int(k)]
        rec.append(r)
        on = set(r["even"]) if on is None else on & set(r["even"])
    return sorted(m.s[i] for i in on), rec


def residual(s, on):
    """Order and structure of the symmetry left by vevs of the neutral fields `on` (positions), with W
    neutral or not: Hom(G0 / <on>, U(1)) as elementary divisors (0: a U(1))."""
    import sympy as sp

    rows = [s.co[s.m.s[i]].tolist() for i in on] + [
        [k * (j == i) for j in range(len(s.div))] for i, k in enumerate(s.div) if k]
    d, _ = sy.smith(rows)
    assert sp
    return [x for x in d if x != 1]


def show(mo, m, kmax, t0):
    g, res = m.sets(), {}
    for op, (a, b) in sy.PAIRS.items():
        shape, t = ao.table(mo, (a, b), kmax)
        x = np.full(shape, 99)
        for i, o in t.items():
            x[i] = o
        e = [((("r", i), ("c", j)), o) for (i, j), o in t.items() if o >= 0]
        rk = {k: ao.matching([y for y, o in e if o <= k]) for k in range(1, kmax + 1)}
        ever = ao.matching([(("r", i), ("c", j)) for i in range(shape[0]) for j in range(shape[1])
                            if x[i, j] != -1])
        res[op] = {"orders": x.tolist(), "rank by order": rk, "rank bound at all orders": ever}
        print(op, shape, "rank by order", rk, "| at most", ever, round(time.time() - t0), "s", flush=True)
        print(x)
    assert g
    return res


def operators(mo, m, kmax, phase, light_d, hu, hd, t0):
    """Lowest order of each operator class over the fields with the phases of the light quarks and leptons."""
    g, out = m.sets(), {}
    for op, names in (("u d d", ("u1", "d2", "d")), ("Q d L", ("Q", "d", "L-")), ("L L e", ("L+", "L-", "e")),
                      ("L Hu", ("Hu+", "L-"))):
        best = None
        dd = set(light_d)
        for i in itertools.product(*(g[k] for k in names)):
            if any(phase[j] not in dd for j in i if j in g["d"] + g["d2"]):
                continue
            if op == "L Hu" and phase[i[0]] != phase[hu[0]]:
                continue
            if op != "u d d" and any(phase[j] == phase[hd[0]] for j in i if j in g["L-"] + g["L+"]):
                continue
            r = mo.lowest(i, min(kmax, best[0] - 1) if best else kmax)
            if r:
                best = r[0], i
        out[op] = best
        print(op, "(L: not of the phase of H_d) lowest order and fields", best, round(time.time() - t0), "s", flush=True)
    return out


def dimension5(mo, m, kmax, phase, rec, h2):
    """QQQL and u u d e: lowest order over all fields (component choice: one gauge-invariant monomial)."""
    g, out = m.sets(), {}
    t = m.t
    ops = {"QQQL": (t[0, 1, 1, 1], t[1, -1, 1, 1], t[-1, 0, -1, 1], t[0, 0, -1, -3]),
           "uude": (t[1, 0, 0, -4], t[-1, 1, 0, -4], t[0, -1, 0, 2], t[0, 0, 0, 6])}
    for op, sets in ops.items():
        best = None
        for i in itertools.product(*sets):
            if op == "QQQL" and phase[i[3]] == h2 or op == "uude" and (
                    phase[i[2]] not in rec["light d"] or phase[i[3]] not in rec["light e"]):
                continue
            r = mo.lowest(i, min(kmax, best[0] - 1) if best else kmax)
            if r:
                best = r[0], i
            if best and best[0] == 0:
                break
        out[op] = best
        print(op, "lowest order", best, flush=True)
    assert g
    return out


def main(which, kmax=6):
    t0, kmax, m = time.time(), int(kmax), ao.Model()
    s = sy.Symmetries(m)
    ids, rec = even_ids(m, which)
    pos = [m.s.index(i) for i in ids]
    f = s.flat.largest(pos)
    print(which, "even", len(ids), "D-flat together", f and len(f[0]), "rank", f and f[1],
          "| hidden doublet components on", sum(i in ids for d in m.doublets for i in d),
          "| symmetry left (0 = U(1)):", residual(s, pos), "| fields", ids, flush=True)
    mo = ao.Monomials(m, (kmax + 1) // 2, ids)
    print({k: len(v[0]) for k, v in mo.lev.items()})
    res = {"even": ids, "W by degree": {}}
    for d in range(3, 2 * max(mo.lev) + 1):
        rows = mo.find((), d)
        res["W by degree"][d] = len(rows)
    print("terms of W made of vevs, by degree", res["W by degree"], flush=True)
    res |= show(mo, m, kmax, t0)
    r = rec[-1]
    x, w = s.values(np.array(r["chi"]), r["n"])
    g = m.sets()
    o = max(r["options"], key=lambda o: sum(o["ranks up, down, lepton"]))
    h, h2 = o["Hu, Hd"]
    hu = [i for i in g["Hu-"] if x[i] == h]
    hd = [i for i in g["L-"] if x[i] == h2]
    lep = [i for i in g["L-"] if x[i] != h2]
    print("candidates H_u", hu, "H_d", hd, "leptons", lep, "| phases", o)
    for op, names, hs in (("Q u Hu", ("Q", "u"), hu), ("Q d Hd", ("Q", "d"), hd), ("L e Hd", ("L+", "e"), hd)):
        for i in hs:
            a = [[(r2[0] if (r2 := mo.lowest((p, q, i), min(kmax, 5))) else 99) for q in g[names[1]]]
                 for p in g[names[0]] if names[0] != "L+" or x[p] != h2]
            res[f"{op} {i}"] = a
            print(op, i, a, flush=True)
    res["operators"] = operators(mo, m, min(kmax, 6), x, r["light d"], hu, hd, t0) | dimension5(mo, m, min(kmax, 6), x, r, h2)
    print(round(time.time() - t0), "s", Counter(x[m.s].tolist()))
    p = ru.DATA / "a2cubed_28_inside.json"
    old = json.loads(p.read_text()) if p.exists() else {}
    old[which] = res
    p.write_text(json.dumps(old, separators=(",", ":"), default=int) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
