# ruff: noqa: E501
"""Chosen + light masses of a2cubed-rank with vevs in 1/sqrt(alpha') (units-rerun).

`forces` is a2cubed_rank_tests.forces cut down to its last step (least number of chosen copies with miss <= 0.5), with
ln(M_s / M) = max(0, k ln(1/eps) - shift) for a copy left to the rules and >= 5 ln(1/eps) - shift for a copy without
mass up to four vevs. For eps <= 1/2 the max matters only at k = 1; two ranges of eps, split at e^-shift, keep it
linear. shift = 0 is the published programme. The sets of vevs are those of a2cubed_rank_sets.py, same seeds.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts;FOLDER_OF_a2cubed_rank python FILE DEFINITIONS.json PUBLISHED.json OUT.json ROW:TORSION[:ORDER] ...
"""

import json
import sys
from math import log, pi, sqrt

import a2cubed_check_models as cm
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import a2cubed_units as un
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

CAP = 118  # MB


def programme(copies, x0, span, shift, strict, goal):
    n = len(copies)
    ms = 5.27e17 * sqrt(4 * pi / x0)
    r = rt.INV - rt.SM * log(ms / rt.MZ) / 2 / pi
    nv = 4 + 2 * n  # susy, ln(1/eps), x, miss, L_j, b_j
    a = np.zeros((3, nv))
    a[:, 0], a[:, 2] = rt.SUSY / 2 / pi, rt.K
    for j, (t, _) in enumerate(copies):
        a[:, 4 + j] = rt.db(t) / 2 / pi
    up, dn = a.copy(), a.copy()
    up[:, 3], dn[:, 3] = -1, 1
    cons = [LinearConstraint(up, -np.inf, r), LinearConstraint(dn, r, np.inf)]
    rows, hi = [], []
    lo, top = np.zeros(nv), np.ones(nv)
    for j, (t, k) in enumerate(copies):
        v = np.zeros(nv)
        top[4 + j] = log(ms / rt.floor(t, strict))
        top[4 + n + j] = k is not None
        if k is None:
            v[4 + j], v[1] = -1, 5
            rows.append(v)
            hi.append(shift)
            continue
        flat = k * span[1] <= shift + 1e-12  # at M_s in the whole range of eps
        assert flat or k * span[0] >= shift - 1e-12
        for g in (1, -1):
            v = np.zeros(nv)
            v[4 + j], v[4 + n + j] = g, -45
            v[1] = 0 if flat else -g * k
            rows.append(v)
            hi.append(0 if flat else -g * shift)
    for j in range(n - 1):  # equal copies in order
        if copies[j] == copies[j + 1]:
            v = np.zeros(nv)
            v[4 + n + j], v[5 + n + j] = -1, 1
            rows.append(v)
            hi.append(0)
    cons.append(LinearConstraint(np.array(rows), -np.inf, hi))
    lo[:3] = log(ms / 1e4), span[0], x0 - 0.5
    top[:4] = log(ms / 1e3), span[1], x0 + 0.5, goal
    c = np.zeros(nv)
    c[4 + n :], c[3] = 1, 1e-3
    s = milp(c, constraints=cons, integrality=np.r_[np.zeros(4 + n), np.ones(n)], bounds=Bounds(lo, top), options={"time_limit": 20})
    if s.x is None:
        return None
    m = ms * np.exp(-s.x[4 : 4 + n])
    b = np.round(s.x[4 + n :])
    names = [f"{rt.name(t)} (k = {k})" for t, k in copies]
    return round(b.sum()), {
        "chosen": [f"{names[j]}: {m[j]:.1e}" for j in range(n) if b[j]],
        "light": [f"{names[j]}: {m[j]:.1e}" for j in range(n) if copies[j][1] is None],
        "1/alpha_st": round(float(s.x[2]), 2),
        "eps": round(float(np.exp(-s.x[1])), 3),
        "miss": round(float(s.x[3]), 3),
        "proven least": s.status == 0,
    }


def forces(od, strict, shift, goal=0.5):
    """(least number of chosen copies or None, the fit)."""
    copies = [(t, k) for t, ks in od.items() for k in ks]
    a, b = log(2), log(20)
    spans = [(a, shift), (shift, b)] if a < shift < b else [(a, b)]
    got = [g for x in np.arange(5.5, 20, 1.0) for sp in spans if (g := programme(copies, x, sp, shift, strict, goal))]
    return min(got, key=lambda g: g[0]) if got else (None, None)


def sets(defs, model, number):
    """The sets that a2cubed_rank_sets.py tries."""
    row, tor, *o = map(int, model.split(":"))
    st = rt.Study(rf.load(defs, row, o[0] if o else 0, tor))
    st.up()
    seen = {}
    for seed in range(3):
        st.pick(np.random.default_rng(seed))
        st.mass_terms()
        assert cm.memory() < CAP, "memory cap"
        st.light_higgs(150, seed)
        for _, _, _, _, rk in st.found:
            od = st.orders(rk)
            seen.setdefault(str(sorted((rt.name(t), k) for t, k in od.items())), od)
    keys = sorted(seen)
    pick = [keys[i] for i in np.random.default_rng(0).permutation(len(keys))[:number]]
    return len(keys), {k: seen[k] for k in pick}


def main(defs, published, out, *models):
    with open(published, encoding="utf8") as fo:
        pub = json.load(fo)["counts over many flat sets (chosen + light)"]
    try:
        with open(out, encoding="utf8") as fo:
            res = json.load(fo)
    except FileNotFoundError:
        res = {}
    for m in models:
        old = pub[m]
        total, ods = sets(defs, m, old["tried"])
        rec = res[m] = {"different mass orders": total, "same as published": total == old["different mass orders"]}
        for tag, strict in (("d, u >= 1e16", False), ("all colour >= 1e16", True)):
            rec[tag] = {}
            for unit, shift in (("old", 0.0), ("new", un.SHIFT)):
                got, count = [], {}
                for key, od in ods.items():
                    light = sum(v is None for ks in od.values() for v in ks)
                    n, fit = forces(od, strict, shift)
                    got.append((99 if n is None else n, light, key, fit))
                for a, b, *_ in sorted(got, key=lambda g: g[:2]):
                    w = "no fit" if a == 99 else f"{a} + {b}"
                    count[w] = count.get(w, 0) + 1
                rec[tag][unit] = {"chosen + light: number of sets": count, "best": min(got, key=lambda g: (g[0] + g[1], g[0]))}
            p = old[tag]["chosen + light: number of sets"]
            rec[tag]["old unit agrees with the published counts"] = p == rec[tag]["old"]["chosen + light: number of sets"]
            rec[tag]["published"] = p
        print(m, json.dumps(rec), round(cm.memory()), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
