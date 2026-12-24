# ruff: noqa: E501
"""Controls of parity_ceiling_sets.py on published sets (parity-ceiling): only the vevs of the set are on.

B8CDD4279DA2, three sets of local-protected-two (data/protected_two_sets.json): ranks by order of the pairs d, e, Q, u and first order at which up, down and lepton reach rank 3.
551D40AD725A, set of local-wide-tests (data/wide_tests.json, `anneal`): a covector protects H_u against every L, all pairs massive with K = 4, up matrix of rank 1.
Run: python FILE DEFS.json a2cubed_wide.json protected_two_sets.json wide_tests.json
"""

import json
import sys

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import parity_ceiling_joint as pj
import parity_ceiling_sets as pc
import protected_two_fzero as fz
import wide_proton_scan as ws
import wide_proton_set as st


def matrices(known, defs, key, chi, order, names, hu, k):
    n, x = known[key]
    f = rf.load(defs, n, *x["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = st.model(f, g, key)
    m.symmetry([(np.array(chi or [0] * len(g.div)), order)])
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    at = {m.name(i): i for i in range(len(g.comp))}
    lost = [z for z in names if at[z] not in m.vev]
    assert not lost, ("not invariant", lost)
    m.vev = sorted(at[z] for z in names)
    ent = pc.Entries(m, k)
    return m, at[hu], {a: pc.Matrix(m, a, d, ent) for a, d in pj.wanted(m, at[hu]).items()}


def main(defs, wide, two, tests):
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    for s in json.load(open(two, encoding="utf8"))[:3]:
        n, chi = s["characters left (order, values on the fields of G0)"][0]
        k = 7
        m, h, mats = matrices(known, defs, s["key"], chi, n, [a["id"] for a in s["fields"]], s["H_u"], k)
        on = (1 << len(m.vev)) - 1
        mine = {a: [x.rank(on, q) for q in range(k + 1)] for a, x in mats.items()}
        for a in "deQu":
            print(s["key"], "mu", s["no mu term with fewer vevs than"], a, "published", s["mass ranks by order"][a][: k + 1], "mine", mine[a], "wanted", mats[a].want, flush=True)
        for a in ("up", "down", "lepton"):
            pub = next(z for z in s["Higgs"] if z["charge of H_u"] == [1])[a]["rank up to k vevs"]
            print("   ", a, "published rank", pub, "mine", mine[a], "wanted", mats[a].want, f"{cm.memory():.0f} MB", flush=True)
    s = json.load(open(tests, encoding="utf8"))["anneal"][0]["sets"][0]
    dot = lambda c: f"{c[0]}.{c[1]}"  # noqa: E731
    m, h, mats = matrices(known, defs, "551D40AD725A", None, 1, [dot(c) for c in s["vevs"]], dot(s["H_u"]), 4)
    on = (1 << len(m.vev)) - 1
    for a, x in mats.items():
        print("551D40AD725A", a, "wanted", x.want, "mine", [x.rank(on, q) for q in range(5)], flush=True)
    p = co.Programme(m)
    fz.free_pairs(p, m)
    for b in co.sets(m, ps.L):
        p.covector([(h, b)])
    for v in p.s[: len(m.vev)]:
        p.add([v], 1, 1, 1)
    print("551D40AD725A covector for every L with exactly these vevs on:", p.solve(60)[0], "published light up", s["light up"], "orders", s["orders"])


if __name__ == "__main__":
    main(*sys.argv[1:])
