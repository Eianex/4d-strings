# ruff: noqa: E501
"""Matter parity and vev sets of content 28 with the identifiers of a2cubed_check_fields.json (a2cubed-28).

Identifier "id.component" as in a2cubed_flat_sets.json. Writes data/a2cubed_28_sets.json: parity of every field,
the even neutral fields, and for each stored set: the vevs, lowest order of every mass entry inside the set,
and the light Higgs at one D-flat point (largest least |v|^2 with the sum at most twice the minimum) with random higher coefficients: heuristic numbers.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE NAME "[positions]" [KMAX]
"""

import json
import sys
from collections import defaultdict

import a2cubed_couplings as co
import a2cubed_orders as ao
import a2cubed_rules as ru
import a2cubed_solve as so
import a2cubed_vacua as av
import numpy as np
from scipy.optimize import linprog


def names(m):
    """{field index: "id.component"}; fields equal in sector, charge and r are matched in order."""
    ex = json.loads((ru.DATA / "a2cubed_check_fields.json").read_text())["content 28"]["fields"]
    by = defaultdict(list)
    for x in ex:
        for c, q in enumerate(x["components"]):
            by[tuple(x["sector"]), tuple(q), tuple(-t for t in x["6 r_B"][1:])].append(f"{x['id']}.{c}")
    double = {n for v in by.values() if len(v) > 1 for n in v}
    out = {i: by[f.n, f.charge, tuple(f.r.tolist())].pop(0) for i, f in enumerate(m.f)}
    assert len(set(out.values())) == len(m.f) and not any(by.values())
    return out, sorted(double)


def flat_point(e, on):
    a, b = av.Flat(e.m, []).system([e.ids[i] for i in on])
    n = len(on)
    low = linprog(np.ones(n), A_eq=a, b_eq=b, bounds=(0, None)).fun
    r = linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[a, np.zeros(len(a))], b_eq=b,
                A_ub=np.vstack([np.c_[-np.eye(n), np.ones(n)], np.r_[np.ones(n), 0]]),
                b_ub=np.r_[np.zeros(n), 2 * low], bounds=[(0, None)] * n + [(None, None)])
    assert r.status == 0 and r.x[-1] > 0
    return r.x[:n]


def main(name, on, kmax=8):
    on, kmax, e = json.loads(on), int(kmax), av.Parity(3, 1)
    m, e.odd = e.m, co.Odd(e.m.fl)
    nm, double = names(m)
    p = ru.DATA / "a2cubed_28_sets.json"
    d = json.loads(p.read_text()) if p.exists() else {"sets": {}}
    d["note"] = __doc__.split("\n\n")[1].replace("\n", " ")
    d["identifiers with an identical twin (same sector, charge, r)"] = double
    d["parity of every field (0 even, 1 odd)"] = {nm[i]: int(e.x[i]) for i in range(len(m.f))}
    d["even neutral fields"] = [nm[i] for i in e.ids]
    ids = [e.ids[i] for i in on]
    mo = ao.Monomials(m, (kmax + 1) // 2, ids)
    x = flat_point(e, on)
    v = np.sqrt(x / 48) / np.pi
    rec = {"vevs": [nm[i] for i in ids], "|v|^2 (sum |v|^2 q = -Tr q, one D-flat point)": x.round(6).tolist(),
           "orders up to": kmax, "masses": {}}
    for t, (r, c) in so.blocks(e).items():
        low = {}
        for i in r:
            for j in c:
                k = mo.lowest((i, j), kmax)
                if k:
                    low[f"{nm[i]} {nm[j]}"] = k[0]
        u, s, w = np.linalg.svd(so.matrix(e, mo, r, c, v, np.random.default_rng(1), min(kmax, 5)))
        rec["masses"][t] = {"rows": [nm[i] for i in r], "columns": [nm[j] for j in c], "lowest order": low,
                            "singular values / M_s, orders <= 5": [float(f"{z:.2g}") for z in s]}
        if t == "H H":
            rec["light H_u"] = {nm[i]: round(float(abs(z)), 3) for i, z in zip(r, u[:, -1], strict=True)}
            rec["light H_d"] = {nm[j]: round(float(abs(z)), 3) for j, z in zip(c, w[-1], strict=True)}
            rec["H_u of the cubic top"] = nm[m.sets()["Hu+"][m.sets()["Hu-"].index(121)]]
        print(t, rec["masses"][t]["singular values / M_s, orders <= 5"])
    print({k: rec[k] for k in ("light H_u", "light H_d", "H_u of the cubic top", "vevs")}, x.round(3))
    d["sets"][name] = rec
    p.write_text(json.dumps(d, indent=0) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
