# ruff: noqa: E501
"""Lepton number, neutrinos, mu at any order and the shape of W for a set of triality_old_tree.py (triality-old).

- mu at any order: exact integer covector Y >= 0 on the vevs, Y > 0 on H_u L (wide_proton_set.certificate); otherwise the cone test entry by entry.
- number of independent massless L in Q L d and L L e by order: the first is H_d at best, the order of the second is that of the first lepton-number violation.
- L H_u N with N an invariant neutral field that is off, and its mass.
- weights y with y.t = 1 for every term t of W that is on (integers, exact rank): if they exist, dW = 0 gives W = 0 (Euler).
Run: python FILE TERMS.npz SETS.jsonl LINE K OUT.json
"""

import json
import sys
from fractions import Fraction as Fr

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import triality_old_classes as tc
import triality_old_evaluate as te
import wide_proton_set as st
import wide_proton_yukawa as wy


def rank(rows):
    return len(st.reduce([[Fr(v) for v in x] for x in dict.fromkeys(map(tuple, rows))], len(rows[0]))[0])


def main(terms, sets, line, k, out):
    tc.watch()
    k, z = int(k), dict(np.load(terms))
    r = [json.loads(x) for x in open(sets, encoding="utf8")][int(line)]
    m = tc.model(str(z["row"]))
    g, at, vev = m.g, {tuple(c): j for j, c in enumerate(m.g.comp)}, z["vev"].tolist()
    ids = [at[tuple(c)] for c in r["set"]]
    s, on = sorted(g.s.index(i) for i in ids), sum(1 << vev.index(i) for i in ids)
    m.symmetry(tc.pv.kept(g, s))
    hu = next(i for i in range(len(g.comp)) if m.name(i) == r["H_u"])
    ls = [j for j in tc.co.sets(m, ps.L) if m.ok(hu, j)]
    c = st.certificate(m, s, [(hu, j) for j in ls])
    e = {"asked": r["tag"], "mu forbidden at any order, exact covector": c and [str(v) for v in c]}
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    x = wy.Light(m.f, g, s, 6)
    qh = lambda i: m.f.mult[g.comp[i][0]]  # noqa: E731
    e["mu, charges allow it at some order"] = {m.name(j): bool(x.cone(qh(hu)["high"][g.comp[hu][1]] + qh(j)["low"][g.comp[j][1]])) for j in ls}
    # L H_u N
    n = {}
    for q, t in enumerate(z["ids"].tolist()):
        if hu in t and t[2] < 0:
            for a in np.flatnonzero(z["at"] == q):
                off = int(z["mask"][a]) & ~on
                if off.bit_count() == 1:
                    key = m.name(t[0] if t[1] == hu else t[1]), m.name(vev[off.bit_length() - 1])
                    n[key] = min(n.get(key, 99), int(z["order"][a]) - 1)
    e["L H_u N, N off: vevs"] = {" ".join(a): b for a, b in sorted(n.items(), key=lambda v: v[1])}
    nm = {}
    for deg, mon in zip(z["wd"].tolist(), z["wm"].tolist(), strict=True):
        o = [b for b in mon[:deg] if not on >> b & 1]
        rest = {b for b in mon[:deg] if on >> b & 1}
        if len(o) == 1 and rest:
            nm.setdefault(m.name(vev[o[0]]), []).append(deg - 2)
        elif len(o) == 2:
            for b in set(o):
                nm.setdefault(m.name(vev[b]) + " with off", []).append(deg - 2)
    e["mass terms of the N that are off, lowest number of vevs"] = {a: min(b) for a, b in nm.items()}
    # W
    for deg in range(3, int(z["deg"]) + 1):
        rows = [[mon[:d].count(b) for b in range(len(vev)) if on >> b & 1] for d, w, mon in zip(z["wd"].tolist(), z["w"].tolist(), z["wm"].tolist(), strict=True) if d <= deg and not int(w) & ~on]
        e.setdefault("terms of W on, rank, weights exist, by degree", {})[deg] = [len(rows), rank(rows), rank(rows) == rank([[*v, 1] for v in rows])] if rows else [0]
    # independent L
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    if k > 6:
        x.k = k
        te.deep(x.st, k)
    x.fields()
    e["massless L"] = x.lt[ps.L][0].shape[1]
    for name, ty, anti in (("Q d L", (ps.Q, ps.D, ps.L), False), ("L L e", (ps.L, ps.L, ps.E), True)):
        t, _ = x.tensor(ty, k, anti)
        size, a = sum(np.linalg.norm(v) for v in t), [x.lt[v][0] for v in ty]
        rk, tot = [], 0
        for v in t:
            tot = tot + np.einsum("abc,ai,bj,ck->ijk", v, *a)
            y = tot if anti else np.moveaxis(tot, 2, 0)
            sv = np.linalg.svd(y.reshape(len(y), -1), compute_uv=False)
            rk.append(int((sv > 1e-9 * size).sum()))
        e[f"independent massless L in {name} by order"] = rk
    with open(out, "a", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(e) + "\n")
    print(json.dumps(e, indent=0), round(cm.memory()), "MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
