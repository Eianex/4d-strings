# ruff: noqa: E501
r"""Task tuned-higgs: all terms of the mass and Yukawa matrices of one stored set of vevs, for blocks separated by the kept Z3. Own code.

Fields and rules: a2cubed_37_model.py (branch local-a2cubed-37 @ 56118fe2, second engine). chi: charge under the kept Z3 from its class Symmetry (a2cubed_37_check.py).
Each hidden doublet has one component on, so a product of vevs with total hidden weight zero contains an invariant.
Run: python FILE FIELDS.json SETS.json NAME OUT.npz K_MASS K_YUKAWA K_NEUTRINO
     SETS: list with "name" and "fields" [{sector, 6r_B, charges, |v|^2}] (protected_two_sets.json) or {"sets": {name: [{sector, charge, rF, |v|^2}]}} (a2cubed_37_sets.json)
"""

import itertools
import json
import sys
import time
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_37_check as ck
import numpy as np
from a2cubed_37_model import OPS, D, Model, Terms, memory

LIGHT = {"Q": 0, "u": 1, "d": 2, "L": 2, "H": 2, "e": 0}  # B + L - 2Y mod 3
TRIALITY = {"Q": 0, "u": 2, "d": 1, "L": 2, "H": 1, "e": 2}  # baryon triality in the basis Q = 0 (Ibanez, Ross: B3 up to hypercharge)


def load(m, path, name):
    d = json.load(open(path, encoding="utf8"))
    if name.isdigit():  # number of a set of tuned_higgs_search.py: component numbers of the same field file
        return d[int(name)]["components"], d[int(name)]["48 pi^2 |v|^2"]
    if isinstance(d, dict):
        s = d["sets"][name]
    else:
        s = [{"sector": f["sector"], "charge": f["charges"], "rF": [x + 3 for x in f["6r_B"]], "|v|^2": f["|v|^2"]} for f in next(x for x in d if x["name"] == name)["fields"]]
    for phi in (1, -1):  # the other code may count the sectors of phi in the opposite sense
        out = []
        for v in s:
            q, g = 2 * np.array(v["charge"]), (v["sector"][0] % 2, v["sector"][0] % 3, phi * v["sector"][1] % 3)
            c = [k for k in m.by["1"] if (m.q[k] == q).all() and tuple(m.g[k]) == g and k not in out and [int(z) * 6 // D for z in m.r[k, 1:]] == list(v["rF"])[-3:]]
            out += c[:1]
        if len(out) == len(s):
            break
    assert len(out) == len(s), (len(out), len(s))
    return out, [float(Fr(str(v["|v|^2"]))) for v in s]


def character(m, vevs):
    """All characters of order 3 kept by the vevs with W neutral, three light families of one charge, H_u alone: [(kind, chi)]."""
    s = ck.Symmetry(m, vevs)
    free, tor = [j for j, x in enumerate(s.d) if not x], [j for j, x in enumerate(s.d) if x]
    out = {}
    for a in itertools.product(*(range(s.d[j]) for j in tor)):
        for c in itertools.product(range(3), repeat=len(free)) if len(free) < 3 else ():
            for den in (1, 3):  # the U(1) (hypercharge) may enter with a third of its unit
                f = lambda x, a=a, c=c, den=den: sum((Fr(x[j] * n, s.d[j]) for j, n in zip(tor, a, strict=True)), Fr(0)) + sum((Fr(x[j] * n, 3 * den) for j, n in zip(free, c, strict=True)), Fr(0))  # noqa: E731
                z = [3 * f(x) for x in s.cls]
                if any(x.denominator > 1 for x in z) or (3 * f(s.w)) % 3:
                    continue
                chi = tuple(int(x) % 3 for x in z)
                if any(chi):
                    out[chi] = 1
    good = []
    for chi in out:
        n = {f: Counter(chi[k] for k in m.by[f]) for f in m.by}
        net = {f: [n[f][j] - n.get(g, Counter())[-j % 3] for j in range(3)] for f, g in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("L", "H"), ("e", "eb"))}
        for kind, x in (("B+L-2Y", LIGHT), ("baryon triality", TRIALITY)):
            if all(net[f][x[f]] >= 3 for f in net):
                good.append((kind, chi, net))
    return s.d, good


def main(fields, sets, name, out, km, ky, kn):
    t0, km, ky, kn = time.time(), int(km), int(ky), int(kn)
    m = Model(fields)
    vevs, v2 = load(m, sets, name)
    q = m.q[vevs].astype(float) / D
    tr = np.array(m.d["Tr q"], float) / D
    print("==", name, len(vevs), "vevs; D residual", np.abs(q.T @ np.array(v2) + tr).max(), "; vevs in one multiplet", len(vevs) - len({m.comp[k][0] for k in vevs}))
    g, good = character(m, vevs)
    print("  group left (0 = U(1)):", g, [(k, n) for k, _, n in good])
    kind, chi, _ = good[0]
    assert not any(chi[k] for k in vevs)
    print("  singlets by charge", Counter(chi[k] for k in m.by["1"]), "H", Counter(chi[k] for k in m.by["H"]), "L", Counter(chi[k] for k in m.by["L"]))
    f = Terms(m, vevs, (max(km, ky, kn) + 1) // 2)
    print("  tables", memory(), "MB", flush=True)
    pos = {k: n for n, k in enumerate(vevs)}
    data = {"vevs": vevs, "v2": v2, "chi": chi, "kind": kind, "q": q, "tr": tr}
    ops = {**OPS, "N N": (("1", (0, 0, 0)), ("1", (0, 0, 0))), "L H N": (("L", (0, 0, 0)), ("H", (0, 0, 1)), ("1", (0, 0, 0)))}
    for o, legs in ops.items():
        if o == "W3 W3" and not m.by.get("W3") or not all(m.by.get(n) for n, _ in legs):
            continue
        k1 = kn if "N" in o.split() else ky if len(legs) == 3 else km
        rows, w = [m.by[n] for n, _ in legs], [x for _, x in legs]
        t, e, least = [], [], {}
        for x in np.ndindex(*[len(r) for r in rows]):
            ids = [rows[a][i] for a, i in enumerate(x)]
            if sum(chi[k] for k in ids) % 3 or (o in ("L L e", "W3 W3", "N N") and x[0] >= x[1] + (o == "W3 W3")):
                continue
            if o == "N N" and not (chi[ids[0]] and chi[ids[1]]):
                continue
            if o == "L H N" and not chi[ids[2]]:
                continue
            for k in range(max(0, 3 - len(ids)), k1 + 1):
                for z in f.find(ids, k, w):
                    t.append([pos[i] for i in z] + [len(vevs)] * (max(km, ky, kn) - k))
                    e.append(x)
                    least.setdefault(x, k)
        data[o + " t"], data[o + " e"], data[o + " rows"] = np.array(t, np.int16).reshape(-1, max(km, ky, kn)), np.array(e, np.int16).reshape(-1, len(legs)), np.array([len(r) for r in rows])
        for a, r in enumerate(rows):
            data[f"{o} {a}"] = r
        print(f"  {o}: {len(t)} terms up to {k1} vevs in {len(least)} entries, entries by least order {sorted(Counter(least.values()).items())} [{memory()} MB, {time.time() - t0:.0f} s]", flush=True)
    # hidden gauginos: their mass terms with the singlets, g v^* T phi (one row for each hidden root); entries (root, singlet, vev)
    ga = []
    sm = [m.a, m.b, m.a + m.b, m.w]
    data["eaten"] = sum(int(m.ip(np.array(r), m.y3)) > 0 for r in m.d["roots"])
    hid = [np.array(r) for r in m.d["roots"] if not any((np.array(r) == s * x).all() for x in sm for s in (1, -1))]
    at = {(m.comp[k][0], tuple(m.q[k])): k for k in range(len(m.q))}
    for i, r in enumerate(hid):
        for n, k in enumerate(vevs):
            j = at.get((m.comp[k][0], tuple((m.q[k] - r).tolist())))
            if j is not None and m.name[j] == "1":
                ga.append((i, m.by["1"].index(j), n))
    data["gaugino"] = np.array(ga, np.int16).reshape(-1, 3)
    np.savez_compressed(out, **data)
    print(f"  done {time.time() - t0:.0f} s, peak {memory()} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
