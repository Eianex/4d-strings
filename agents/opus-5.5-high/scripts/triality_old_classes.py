# ruff: noqa: E501
"""Baryon-triality characters of an a2cubed content (rows 27 and 47) and their classes under hidden Weyl reflections (triality-old).

Every character of order 3 (wide_proton_scan.scan, exact integers) with W neutral, masses allowed for every extra pair, grade B (udd, QQQL, uude
forbidden) and L L H_u H_u allowed. For each: net number of charged singlets, D = 0 (the whole invariant set, and one component of each multiplet), cubic tops
with the phases of the light fields. Two characters are in one class if a product of reflections in the hidden roots maps the phases of all components.
Run: python FILE ROW OUT.json
"""

import json
import os
import sys
import threading
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_vacuum as pv
import numpy as np
import wide_proton_scan as ws
import wide_proton_set as st


def watch(limit=None):
    """Stop above the memory cap (MB): 115 with the editor open."""
    limit = float(limit or os.environ.get("CAP", "115"))

    def run():
        while True:
            if cm.memory() > limit:
                print("over", limit, "MB: stopped", flush=True)
                os._exit(9)
            time.sleep(0.5)

    threading.Thread(target=run, daemon=True).start()


def model(key, defs="local/t/wide_definitions.json"):
    """Row of the 78, or key of a2cubed_wide.json (used for the control)."""
    if str(key).isdigit():
        return co.Model(int(key))
    n, x = next((n, x) for n, x in enumerate(ws.definitions(co.DATA + "a2cubed_wide.json", defs)) if x["key"] == key)
    f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
    return st.model(f, st.ps.Group(f), key)


def reflections(g):
    """Permutations of the components by the reflections in the hidden roots."""
    f = g.f
    sm = {tuple(s * (i * f.sm[0] + j * f.sm[1])) for s in (1, -1) for i, j in ((1, 0), (0, 1), (1, 1))} | {tuple(f.sm[2]), tuple(-f.sm[2])}
    at = {(i, tuple(f.mult[i]["high"][h].tolist())): n for n, (i, h) in enumerate(g.comp)}
    out = []
    for r in f.roots:
        if tuple(r) in sm:
            continue
        p = []
        for i, h in g.comp:
            q = f.mult[i]["high"][h]
            k = round(float(2 * f.lat.ip(q, r) / f.lat.ip(r, r)))
            p.append(at[i, tuple((q - k * r).tolist())])
        if p not in out:
            out.append(p)
    return out


def classes(g, chars):
    """[[indices of chars]] orbits under the reflections and chi -> -chi."""
    refl = [np.array(p) for p in reflections(g)]
    y = np.array([t[3] for t in g.type])
    a = np.array(g.co[:, :], dtype=np.int64)

    def key(x):
        # phases are defined up to a hypercharge shift, already removed in the labels of ps.Group
        return min(tuple(int(v) for v in x), tuple(int(v) for v in -x % 3))

    phases = [a @ np.array(c, np.int64) % 3 for c in chars]
    # a reflection may change the reference Q of the labels: compare modulo multiples of 6 Y
    def canon(x):
        return min(key((x + k * y) % 3) for k in range(3))

    idx = {canon(x): n for n, x in enumerate(phases)}
    seen, out = set(), []
    for n, x in enumerate(phases):
        if n in seen:
            continue
        todo, orb = [x], {canon(x)}
        while todo:
            z = todo.pop()
            for p in refl:
                w = z[p]
                k = canon(w)
                if k not in orb:
                    orb.add(k)
                    todo.append(w)
        mem = sorted(idx[k] for k in orb if k in idx)
        seen |= set(mem)
        out.append((mem, len(orb)))
    return out


def main(row, out):
    watch()
    t0 = time.time()
    m = model(row)
    g = m.g
    cub = m.cubic_up()
    rows, chars, count = [], [], Counter()
    for chi in ws.scan(g, 3):
        if tuple(int(v) for v in chi) > tuple(int(-v) % 3 for v in chi):  # chi and -chi are one symmetry
            continue
        if sum(int(a) * int(b) for a, b in zip(chi, g.w, strict=True)) % 3:
            continue
        count["W neutral, masses"] += 1
        gens = [(np.array([int(v) for v in chi], dtype=object), 3)]
        op = [o for o in g.test(gens) or [] if o["grade"] in "AB" and min(o["ranks"]) == 3]
        if not op:
            continue
        x = [v[0] for v in g.phases(gens)[0]]
        o = op[0]
        p = {k: (v[0] if isinstance(v[0], int) else sorted({z[0] for z in v})) for k, v in o["phases"].items()}
        hu, lep = p["Hu"], p["L"]
        if len(p["Q"]) != 1 or len(p["L"]) != 1 or any((2 * hu + 2 * z) % 3 for z in lep):
            count["not three equal families with L L H_u H_u"] += 1
            continue
        c = Counter(x[i] for i in g.s)
        top = [t for t in cub if x[t[0]] == p["Q"][0] and x[t[1]] == p["u"][0] and x[t[2]] == hu]
        ev = g.even(gens)
        flat = g.flat(ev)
        pt = pv.point(g, ev) if flat else None
        r = {"chi": [int(v) for v in chi], "net": c[1] - c[2], "charged": [c[1], c[2]], "invariant": len(ev), "L H_u allowed": o["LHu"], "phases": p, "cubic tops": [[m.name(i) for i in t] for t in top],
             "D = 0, Cartan": bool(flat), "D = 0, one component each": pt is not None, "mu allowed": o["mu"]}
        rows.append(r)
        chars.append(chi)
    cl = classes(g, chars) if chars else []
    for n, (mem, size) in enumerate(cl):
        for k in mem:
            rows[k]["class"] = n
        r = rows[mem[0]]
        print("class", n, "characters", len(mem), "orbit", size, {k: v for k, v in r.items() if k not in ("class",)}, "D-flat in the class", sum(rows[k]["D = 0, one component each"] for k in mem), flush=True)
    json.dump({"row": int(row), "characters": rows}, open(out, "w", encoding="utf8", newline="\n"), separators=(",", ":"), default=int)
    print(dict(count), len(rows), "characters", round(time.time() - t0), "s", round(cm.memory()), "MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
