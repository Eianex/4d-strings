# ruff: noqa: E501
r"""Task tuned-higgs: every term of one symmetry class with all invariant neutral components switched on, as bit masks (used by tuned_higgs_search.py). Own code.
Run: python FILE FIELDS.json CLASSES.json NUMBER OUT.npz K_MASS K_YUKAWA K_NEUTRINO K_W      (classes: tuned_higgs_classes.py)
"""

import json
import sys
import time

import numpy as np
from a2cubed_37_model import OPS, D, Model, Terms, memory
from scipy.optimize import linprog

SIX = {"sixb six": (("sixb", (2, 2, 0)), ("six", (0, 0, 0)))}
EXTRA = {"N N": (("1", (0, 0, 0)), ("1", (0, 0, 0))), "L H N": (("L", (0, 0, 0)), ("H", (0, 0, 1)), ("1", (0, 0, 0)))}


def table(fields, classes, number, out, km, ky, kn, kw):
    t0, km, ky, kn, kw = time.time(), int(km), int(ky), int(kn), int(kw)
    m = Model(fields)
    c = json.load(open(classes, encoding="utf8"))["classes"][int(number)]
    chi, parity = c["chi"], c["kind"] == "matter parity"
    mod = 2 if parity else 3
    hu, lep, n2 = (0, 1, 1) if parity else (2, 2, 2) if c["kind"] == "B+L-2Y" else (1, 2, 0)
    inv = [k for k in m.by["1"] if chi[k] == 0 and m.q[k].any()]
    if len(inv) > 63:  # the masks have 63 bits: leave out the components with the least largest |v|^2 on the D-flat polytope
        a, b = m.q[inv].T / D, -np.array(m.d["Tr q"], float) / D
        top = [-r.fun if not (r := linprog(-np.eye(len(inv))[i], A_eq=a, b_eq=b, bounds=(0, 1e4), method="highs")).status else 0.0 for i in range(len(inv))]
        out_ = sorted(range(len(inv)), key=lambda i: top[i])[: len(inv) - 63]
        print("  left out:", [(inv[i], round(float(top[i]), 3)) for i in out_], "never on in D = 0:", sum(t < 1e-6 for t in top))
        inv = [k for i, k in enumerate(inv) if i not in out_]
    print("==", fields, c["kind"], "class", number, "net N", c["net N (charge 2 minus charge 1)"], len(inv), "invariant components")
    f = Terms(m, inv, (max(km, ky, kn, kw) + 1) // 2)
    pos = {k: n for n, k in enumerate(inv)}
    data = {"inv": inv, "chi": chi, "kind": c["kind"], "q": m.q[inv].astype(float) / D, "tr": np.array(m.d["Tr q"], float) / D, "rank": m.d["rank"], "mult": [m.comp[k][0] for k in inv]}
    x, y = [], []
    for n in range(3, kw + 1):
        ts = f.find([], n)
        for t in ts:
            p = [pos[i] for i in t]
            for i in sorted(set(p)):
                r = p.copy()
                r.remove(i)
                x.append(i)
                y.append(sum(1 << j for j in set(r)))
        print(f"  W degree {n}: {len(ts)} terms [{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    data["F x"], data["F mask"] = np.array(x, np.int8), np.array(y, np.int64)
    for o, legs in {**OPS, **SIX, **EXTRA}.items():
        if not all(m.by.get(n) for n, _ in legs):
            continue
        k1 = kn if "N" in o.split() else ky if len(legs) == 3 else km
        rows, w = [m.by[n] for n, _ in legs], [z for _, z in legs]
        t, e = [], []
        for z in np.ndindex(*[len(r) for r in rows]):
            ids = [rows[a][i] for a, i in enumerate(z)]
            if sum(chi[k] for k in ids) % mod or (o in ("L L e", "W3 W3", "N N") and z[0] >= z[1] + (o == "W3 W3")):
                continue
            if o == "N N" and not chi[ids[0]] or o == "L H N" and not (chi[ids[2]] == n2 and chi[ids[0]] == lep and chi[ids[1]] == hu):
                continue
            for k in range(max(0, 3 - len(ids)), k1 + 1):
                for s in f.find(ids, k, w):
                    t.append([pos[i] for i in s] + [len(inv)] * (max(km, ky, kn) - k))
                    e.append(z)
        t = np.array(t, np.int8).reshape(-1, max(km, ky, kn))
        data[o + " t"], data[o + " e"], data[o + " rows"] = t, np.array(e, np.int16).reshape(-1, len(legs)), np.array([len(r) for r in rows])
        data[o + " mask"] = np.array([sum(1 << int(j) for j in set(z.tolist()) if j < len(inv)) for z in t], np.int64)
        for a, r in enumerate(rows):
            data[f"{o} {a}"] = r
        print(f"  {o}: {len(t)} terms up to {k1} vevs [{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    sm = [m.a, m.b, m.a + m.b, m.w]
    hid = [np.array(r) for r in m.d["roots"] if not any((np.array(r) == s * z).all() for z in sm for s in (1, -1))]
    at = {(m.comp[k][0], tuple(m.q[k])): k for k in range(len(m.q))}
    ga, br = [], np.zeros(len(hid), np.int64)
    for i, r in enumerate(hid):
        for n, k in enumerate(inv):
            j = at.get((m.comp[k][0], tuple((m.q[k] - r).tolist())))
            up = at.get((m.comp[k][0], tuple((m.q[k] + r).tolist())))
            if j is not None and m.name[j] == "1":
                ga.append((i, m.by["1"].index(j), n))
            if j is not None or up is not None or int(m.ip(m.q[k], r)):
                br[i] |= 1 << n
    data["gaugino"], data["breaks"] = np.array(ga, np.int16).reshape(-1, 3), br
    y6 = [round(6 * float(m.ip(r, m.y3)) / 3 / D / D, 3) for r in hid]
    data["eaten e pairs"] = sum(v > 0.5 for v in y6)
    np.savez_compressed(out, **data)
    print("  hidden roots with hypercharge 6Y:", y6, f"done {time.time() - t0:.0f} s, peak {memory()} MB")


if __name__ == "__main__":
    table(*sys.argv[1:])
