# ruff: noqa: E501
r"""Exact light spectra (fermions and scalars) of the stored models without supersymmetry and without tachyons, as multiplets of SU(3) x SU(2) x U(1)_Y (task no-partners, question 2).

Every list comes from a file of the repository: 610 (rational point and two points of its region), 2532 (rational and inner point), P (generic point and valley), P2, P3 (valley), and the 45 Z6-I spectra that pass the Yukawa
table (fermions, scalars and charged vectors already counted by e6_z6i_forces).  Multiplets are peeled from the weights; nothing is rounded except the stored charges.
Output: data/no_partners_contents.json, {model: {"fermions": {type: n}, "scalars": {type: n}, "vectors": {type: n}, "net": {...}, "Higgs q^2": ...}}, a type being a pair R + Rbar (fermions), one complex or one real field (scalars).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [CACHE]   (seconds; CACHE: folder with orb0.pkl of e6_region_masses, only for the equal doublets of 2532)
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from pathlib import Path

import e6_model_p as mp
import e6_models_p23_rules as pr
import e6_no_susy as ns
import e6_region_masses as em
import numpy as np
from e6_z6i_forces import NAMES, bar, name, peel

DATA = Path(__file__).resolve().parents[1] / "data"
FAMILY = {t for t, k in NAMES.items() if k in "QudLe"}


def weights(fields):
    """Weights (l1, l2, 2T3, 6Y) of a list of fields of e6_region_masses.Model."""
    w = Counter()
    for f in fields:
        w[f["col"][1], f["col"][0], f["t3"], f["Y"]] += f["n"]                 # the colour labels of e6_z6i_forces are the opposite ones
    return w


def pairs(irr, real_two):
    """{name: copies}: pairs R + Rbar or real multiplets of a Counter of irreps; the unpaired part must be a set of families.  real_two: list with both signs of the helicity or not."""
    out, net = {}, {}
    for t, n in irr.items():
        if t == (0, 0, 1, 0):
            continue
        if t == bar(t):
            out[name(t)] = n // real_two
            assert n % real_two == 0
        else:
            m = irr.get(bar(t), 0)
            if min(n, m):
                out[name(t)] = min(n, m)
            if n > m:
                net[name(t)] = n - m
                assert t in FAMILY or bar(t) in FAMILY, (t, n, m)
    return out, net


def record(F, S, vectors=None, q2=None):
    f, net = pairs(peel(F), 1)
    irr = peel(S)
    s, left = pairs(irr, 1)
    assert not left
    # a complex field gives R and Rbar once each: one complex scalar per pair.  A real multiplet of weight list n is n real fields
    r = {"fermions": f, "net": net, "scalars": s, "vectors": vectors or {}, "Weyl fermions": sum(F.values()), "real scalars": sum(S.values())}
    if q2:
        r["Higgs doublets: q^2 of the 14 charges, number"] = q2
    return r


def higgs(S, gi):
    """{q^2: number} of the complex doublets (1, 2) with 6Y = 3."""
    out = Counter()
    for f in S:
        if (f["col"], f["t3"], f["Y"]) == ((0, 0), 1, 3):
            out[str(Fr(float(f["q"] @ gi @ f["q"])).limit_denominator(720))] += f["n"]
    return dict(out)


def twins(m):
    """[labels after the 14 charges of both members] of the pairs of doublets with 6Y = 3 and the same 14 charges."""
    d = defaultdict(list)
    for f in m.S:
        if (f["col"], f["t3"], f["Y"]) == ((0, 0), 1, 3):
            d[tuple(int(round(720 * float(z))) for z in f["q"])] += [[int(z) for z in f["L"][14:]]] * f["n"]
    return [v for v in d.values() if len(v) > 1]


def fields_2532(which):
    x = next(z for z in json.loads((DATA / "e6_charge_rule.json").read_text()) if z["index"] == 2532)
    gi, roots, _ = ns.load()
    gi, weak, f = np.array(gi, float), np.array(x["weak_root"], float), np.array(x["F"], float)
    r = [np.array(a) for a in roots[x["colour_factor"]]]
    r = [s * a for a in (*r, r[0] + r[1]) for s in (1, -1)]
    colour = next((a, b) for a in r for b in r if abs(2 * a @ gi @ b + a @ gi @ a) < 1e-6 and abs(a @ f) < 1e-6 and b @ f > 0)
    y = np.array(x["6Y"], float)
    out = []
    for kind in ("fermions", "scalars"):
        out.append([{"n": n, "q": np.array(q) / 6, "col": tuple(em.dynkin(np.array(q) / 6, gi, c) for c in colour), "t3": em.dynkin(np.array(q) / 6, gi, weak), "Y": round(float(np.array(q) / 6 @ y))} for n, *q in x[which + kind]])
    return *out, gi


def main():
    out = {}
    for point in (None, "gauge", "sm"):
        m = em.example(610, None, point)
        out[f"610 {point or 'rational'}"] = record(weights(m.F), weights(m.S), q2=higgs(m.S, m.gi))
        out[f"610 {point or 'rational'}"]["doublets with equal charges"] = twins(m)
    for which in ("", "inner_"):
        F, S, gi = fields_2532(which)
        out[f"2532 {'inner' if which else 'rational'}"] = record(weights(F), weights(S), q2=higgs(S, gi))
    if len(sys.argv) > 1:
        out["2532 inner"]["doublets with equal charges"] = twins(em.example(2532, sys.argv[1], "inner"))
    for label, m in (("P generic", mp.model()), ("P valley", mp.model("valley")), ("P2 valley", pr.model("P2")), ("P3 valley", pr.model("P3"))):
        F, S = weights(m.F), weights(m.S)
        out[label] = record(F, S, q2=higgs(m.S, m.gi))
        out[label]["doublets with equal charges"] = twins(m)
    z = json.loads((DATA / "e6_z6i_forces.json").read_text())["spectra"]
    for n, r in z.items():
        s = {k: v[0] + (k == "L") for k, v in r["scalar types"].items()}         # the Higgs doublet, removed there, is put back
        out[f"Z6-I {n}"] = {"fermions": {k: v[0] for k, v in r["fermion types (copies, b1, b2, b3)"].items()}, "net": dict.fromkeys("QudLe", 3), "scalars": s, "vectors": r["heavy vectors"], "group": r["group"]}
    (DATA / "no_partners_contents.json").write_text(json.dumps(out, indent=0))
    for k, r in out.items():
        print(k, {a: b for a, b in r.items() if a != "net" or set(b.values()) != {3}})


if __name__ == "__main__":
    main()
