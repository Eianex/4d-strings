# ruff: noqa: E501, E741
r"""Strings with three families from z4r_shift_scan.py: checked one by one with the separate index in Python, one for each spectrum  (task z4r-shift, step 2)

Signature of a spectrum: gauge algebra with levels, k_Y, and all net fields by (colour, weak spin, hypercharge, length of the charge in every simple factor), factors of the same type in any order; one member of each is kept.
Run: python FILE PARENTS.json SCAN-prefix OUT.json turn|pure [parent numbers]
"""
import json
import sys
import time
from collections import Counter

import a2cubed_index as ai
import a2cubed_lattices as al
import numpy as np
from z4r_build_index import algebra, u1s
from z4r_shift_scan import turn

FAM = {("3b", -4.0): 3, ("3b", 2.0): 3, ("Q", 1.0): 3, ("L", -3.0): 3, ("1", 6.0): 3}


def roots(m):
    """Charged gauge bosons (coordinates of the projected lattice).  Without a right turn in phi the sectors of phi also have some: p^2 = 2, right part trivial, invariant under the group.
    The phases of theta there are read from the constants of the index: each is a character times the product of 2i sin(pi angle)."""
    out = [m.roots()]
    if not ai.ANG[1].any():
        lat = m.lat
        for k in (1, 2):
            a = np.array([0, k, 0]) @ m.A
            p, x = lat.dual_points(a, 2.0)
            p = p[(np.abs(x - 2) < 1e-5)]
            p = p[(lat.cls(p - a) == 0).all(1)] if len(p) else p
            if not len(p):
                continue
            e1, en = (m.tab[(0, k, 0), u][0] / np.prod([2j * np.sin(np.pi * x) for x in np.array(u) @ ai.ANG]) for u in ((1, 0, 0), (1, 0, 1)))
            assert abs(abs(e1) - 1) < 1e-5 and abs(abs(en) - 1) < 1e-5
            f, w, n = (m.phase(p, a, u) for u in ((0, 1, 0), (1, 0, 0), (0, 0, 1)))
            fx = np.abs(p @ lat.nu - p).max(1) < 1e-6
            ok = (np.abs(f - 1) < 1e-5) & (np.abs(w * e1 - 1) < 1e-5) & (~fx | (np.abs(n * en / e1 - 1) < 1e-5))
            out.append(np.round(p[ok] @ lat.PI, 7) + 0.0)
    return np.unique(np.vstack(out), axis=0)


def reading(lat, h, s, kappa, Y):
    """(algebra, frames) : for every pair (A2, A1) of equal level for which Y gives exactly three net families, with the signature."""
    m = ai.Index(lat, h, s, kappa)
    p, n = m.net()
    assert ai.gs(lat, p, n) < 1e-6
    q, alg = lat.euclid(p), algebra(lat.euclid(roots(m)))
    name = "+".join(f"{a}_{k}" for a, k, _ in alg)
    out = []
    y0 = np.round(6 * q @ Y, 3) + 0.0
    if any(np.abs(t @ Y).max() > 1e-5 for *_, t in alg):
        return name, [], m
    cas = [((q @ np.linalg.pinv(t) @ t) ** 2).sum(1).round(3) for *_, t in alg]
    for i, (a, k3, c) in enumerate(alg):
        for j, (b, k2, w) in enumerate(alg):
            if a != "A2" or b != "A1" or k3 != k2:
                continue
            l, t = np.round(q @ c.T * k3).astype(int), np.round(q @ w[0] * k2).astype(int)
            d = Counter()
            for (x, z), v, g, r in zip(l.tolist(), t.tolist(), n.tolist(), y0.tolist(), strict=True):
                if (x, z) in ((1, 0), (0, 1)) and v == 1:
                    d["Q", r if x else -r] += g if x else -g
                elif (x, z) in ((1, 0), (0, 1)) and v == 0:
                    d["3b", r if z else -r] += g if z else -g
                elif (x, z) == (0, 0) and v in (0, 1):
                    k = "L" if v else "1"
                    d[k, -abs(r) if v else abs(r)] += g * (1 if (r < 0) == bool(v) else -1) if r else 0
            d = {k: round(v, 4) for k, v in d.items() if abs(v) > 1e-5 and k[1]}
            for sg in (1, -1):
                e = {}
                for (k, r), v in d.items():
                    e[(k, sg * r) if k in ("Q", "3b") else (k, r)] = v * sg if k in ("Q", "3b") else v           # sg = -1: colour turned round
                if e == FAM or {k: -v for k, v in e.items()} == FAM:
                    key = Counter()
                    for x in range(len(q)):
                        key[int(l[x] @ l[x] + l[x][0] * l[x][1]), int(t[x]), abs(float(y0[x])), tuple(sorted((f"{alg[z][0]}_{alg[z][1]}", float(o[x])) for z, o in enumerate(cas)))] += abs(float(n[x]))
                    out.append((i, j, [k3, k2], hash(tuple(sorted((str(k), round(v, 3)) for k, v in key.items())))))
                    break
    return name, out, m


def main(parents, pre, path, kind, *which):
    turn(kind)
    lats, rows, tot = list(al.cases().values()), [], Counter()
    for i, r in enumerate(json.load(open(parents))):
        if which and str(i) not in which:
            continue
        t0, lat, h, cnt, seen = time.time(), lats[r["case"]], np.array(r["h"]) / 144, Counter(), {}
        d = np.load(f"{pre}{i}.npz")
        pick = {}
        for k in range(len(d["k"])):                                           # one row for each (s, kappa, Y)
            pick.setdefault((tuple(d["s"][k]), int(d["res"][k, 1]), tuple(np.round(np.abs(d["Y"][k]), 4))), k)
        for k in pick.values():
            if kind == "pure" and not d["s"][k].any():
                cnt["s = 0, left out"] += 1
                continue
            Y, s, kp = d["Y"][k], d["s"][k] / 432, int(d["res"][k, 1])
            cnt["solutions"] += 1
            if d["res"][k, 4]:
                cnt["free Y"] += 1
            name, fr, m = reading(lat, h, s, kp, Y)
            if not fr:
                cnt["NOT CONFIRMED" if not d["res"][k, 4] else "free Y, not read"] += 1
                continue
            cnt["confirmed by the index"] += 1
            cnt["possible extra supersymmetry"] += bool(m.trivial())
            for a, b, lv, key in fr:
                key = (name, round(float(d["k"][k]), 4), key)
                if key in seen:
                    seen[key]["members"] += 1
                    continue
                seen[key] = {"parent": i, "case": r["case"], "h": r["h"], "s432": d["s"][k].tolist(), "kappa": kp, "members": 1, "algebra": name, "u1": len(u1s(algebra(lat.euclid(roots(m))), lat.euclid(lat.I))), "trivial": [list(map(int, x)) for x in m.trivial()],
                             "sm": [{"c": a, "w": b, "levels": lv, "sol": [{"Y": np.round(Y, 8).tolist(), "free": int(d["res"][k, 4]), "kY": round(float(d["k"][k]), 4)}]}]}
        cnt["spectra"] = len(seen)
        rows += list(seen.values())
        print(i, r["algebra"], "scan", d["count"].tolist(), dict(cnt), "k_Y / k_2", sorted(Counter(round(x["sm"][0]["sol"][0]["kY"] / x["sm"][0]["levels"][1], 3) for x in seen.values()).items()), round(time.time() - t0), "s", flush=True)
        tot.update(cnt)
        json.dump({"count": dict(tot), "rows": rows}, open(path, "w"))
    print(dict(tot))


if __name__ == "__main__":
    main(*sys.argv[1:])
