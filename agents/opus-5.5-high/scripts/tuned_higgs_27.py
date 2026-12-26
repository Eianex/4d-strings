# ruff: noqa: E501
r"""Task tuned-higgs: one tuned entry in content 27 (baryon triality), published sets of a2cubed_27_sets.json. The light H_u meets H_d and three L of the same charge, so the
block has three more columns than rows: how light can H_u become when ONE entry is changed at will (any factor), or when two, three or four are?

sets  numbers of the published vevs in my field file, by their charges; D = 0 is checked. Run in the scripts folder of a2cubed-filters-91: python FILE sets FIELDS SETS.json OUT.json
mass  python FILE mass TERMS.npz DRAWS OUT.json     (terms: tuned_higgs_terms.py FIELDS OUT.json NUMBER TERMS.npz K_MASS ...)"""

import itertools
import json
import sys
from fractions import Fraction
from math import pi

import numpy as np

GEV = 1.22e18 * 1.12


def sets(fields, src, out):
    import a2cubed_filters_second as se
    from a2cubed_37_model import D, Model

    m, (c, _), res = Model(fields), se.case("27"), []
    tr = np.array(m.d["Tr q"], float) / D
    for s in json.load(open(src, encoding="utf8"))["sets"]:
        comp = []
        for a in s["set"]:
            (k,) = [k for k in m.by["1"] if (m.q[k] == 2 * c.q[c.top[tuple(a)]]).all()]
            comp.append(int(k))
        v = np.array([float(Fraction(str(x))) for x in s["|v|^2"]])
        print(s["name"], len(comp), "vevs, D residual", np.abs(v @ (m.q[comp] / D) + tr).max())
        res.append({"class": "27 " + s["name"], "seed": 0, "components": comp, "48 pi^2 |v|^2": v.tolist()})
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"))


def mass(path, draws, out):
    import tuned_higgs_draws as td

    s = td.Set(path)
    t, e, k, shape = s.t["H L"]
    v = np.sqrt(s.v2 / 48) / pi
    ent = {tuple(x) for x in e.tolist()}
    rng = np.random.default_rng(7322)
    res = {n: [] for n in range(5)}
    for _ in range(int(draws)):
        x = s.tensor("H L", v, rng)
        res[0].append(np.linalg.svd(x, compute_uv=False)[-1] * GEV)
        scale = np.linalg.norm(x, axis=1)
        row = int(scale.argmin())  # the row with the weakest masses: the light H_u is mostly this doublet
        r = np.delete(x, row, 0)
        q = np.linalg.svd(r / np.linalg.norm(r, axis=1)[:, None])[2][len(r) :].conj().T  # the four light doublets once the other rows have their mass
        m = x[row] @ q  # all four must vanish
        cols = [j for j in range(shape[1]) if (row, j) in ent]
        for n in range(1, 5):
            best = np.inf
            for b in itertools.combinations(cols, n):
                a = q[list(b)].T
                best = min(best, np.linalg.norm(m + a @ np.linalg.lstsq(a, -m, rcond=1e-12)[0]))
            res[n].append(best * GEV)
    z = {"block": [int(a) for a in shape], "largest order": int(k.max()), "median |v|": float(np.median(v)), "entries in the last row": len(cols),
         "supersymmetric mass of the lightest H_u (GeV) with 0 to 4 entries changed at will, quantiles 5, 25, 50, 75, 95 %": {n: td.quart(q) for n, q in res.items() if np.isfinite(q).all()}}
    print(json.dumps(z))
    json.dump(z, open(out, "w", encoding="utf8", newline="\n"), indent=1)


if __name__ == "__main__":
    {"sets": sets, "mass": mass}[sys.argv[1]](*sys.argv[2:])
