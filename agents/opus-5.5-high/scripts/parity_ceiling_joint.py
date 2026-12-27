# ruff: noqa: E501
"""One integer programme over all sets of vevs with a matter parity (parity-ceiling): D = 0, only the Standard Model left, the H_u of the cubic top without mu at any order,
masses of all extra pairs and rank-3 Yukawas, at any order.

mu: one covector for each L (Farkas), >= 0 on the vevs that are on and > 0 on H_u + L. An entry may be used if no covector forbids it: a necessary condition for a term with any
number of vevs, so `impossible` holds at every order. Several components of one hidden multiplet may be on; then only the Cartan part of D = 0 is asked (necessary). H_d may be
any mixture of the L of its phase. The pairs eaten by the broken vectors are taken off. Not covered: mu forbidden by a discrete symmetry that a covector does not see.
`impossible` is the answer of HiGHS in floating point (|v|^2 within a factor 300, y.(H_u + L) >= 0.01 in scaled units). `found` is only "not excluded".
Run: python FILE DEFS.json a2cubed_wide.json CLASSES.jsonl OUT.jsonl SECONDS WHAT[+WHAT...] KEY:POINT ...   WHAT: comma list of names or first letters of the matrices of
parity_ceiling_bounds.matrices: d,e,Q,u,W,8,L (pairs), up, down, lepton; `none`; `one` = one component of each multiplet; `nomu` = without the covectors
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import parity_ceiling_bounds as pb
import protected_two_fzero as fz
import wide_proton_scan as ws
import wide_proton_set as st

SHORT = {"mass (1, 1, 0, 0)": "8", "up, H_u of the top": "up", "down, any mixture": "down", "lepton, any mixture": "lepton"}


def wanted(m, h):
    """{short name: (rows, columns, alternatives, wanted rank)} without H_u h in the doublet mass matrix."""
    out = {}
    for k, (r, c, t, n) in pb.matrices(m, h, {"up", "down", "lepton", "mass"}).items():
        if k == "up, any mixture":
            continue
        k = SHORT.get(k, k.replace("mass ", ""))
        if k in ("L", "(0, 0, 1, 3)"):
            k, r, c = "L", [x for x in r if x != h], [x for x in c if x != h]
        if k == "lepton":
            c = [x for x in c if x != h]
        out[k] = r, c, t, n
    return out


def build(m, h, what, mats):
    p = co.Programme(m)
    if "one" not in what:
        fz.free_pairs(p, m)
    if "nomu" not in what:
        for b in co.sets(m, ps.L):
            if m.ok(h, b):
                p.covector([(h, b)])
    for name, (r, c, terms, want) in mats.items():
        if name not in what and "all" not in what:
            continue
        rr, cc, every = {}, {}, []
        for a in r:
            for b in c:
                for ids in terms(a, b):
                    if m.ok(*ids) and pb.cone(m, ids):
                        e = p.entry(ids)
                        rr.setdefault(a, []).append(e)
                        cc.setdefault(b, []).append(e)
                        every.append(e)
        if len(rr) < want or len(cc) < want:
            return name
        sym = r == c
        for g in (*rr.values(), *cc.values()):
            p.add(g, 1, 0, 1)
        if want and not sym:
            p.add(every, 1, want, np.inf)
        elif want:  # symmetric matrix of rank `want`: a complete matching of rows to columns
            p.add(every, 1, want, np.inf)
    return p


def main(defs, wide, classes, out, seconds, groups, *which):
    fz.watch(2300)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(classes, encoding="utf8"))}
    for w in which:
        key, point, *hu = w.split(":")
        n, x = known[key]
        f = rf.load(defs, n, *x["engine (order of planes, torsion)"])
        g = ps.Group(f)
        m, q = st.model(f, g, key), rows[key]["points"][int(point)]
        m.symmetry([(np.array(q["chi"]), q.get("n", 2))])
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        for h in sorted({c[2] for c in m.cubic_up()}):
            if hu and m.name(h) not in hu:
                continue
            mats = wanted(m, h)
            for group in groups.split("+"):
                what, t0 = set(group.split(",")), time.time()
                p = build(m, h, what, mats)
                s, on = (f"impossible: not enough entries of {p}", None) if isinstance(p, str) else st.broken(m, p, float(seconds))
                r = {"key": key, "class": q["class"], "H_u": m.name(h), "asked": group, "answer": str(s), "vevs": on and [m.name(i) for i in on], "seconds": round(time.time() - t0)}
                with open(out, "a", encoding="utf8", newline="\n") as fo:
                    fo.write(json.dumps(r) + "\n")
                print({k: (len(v) if k == "vevs" and v else v) for k, v in r.items()}, "wanted", {k: v[3] for k, v in mats.items()}, f"{cm.memory():.0f} MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
