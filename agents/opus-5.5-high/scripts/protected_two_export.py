# ruff: noqa: E501
"""Best sets of protected-two as data: every field with labels that do not depend on this code's numbering (sector, 6 r_B, P_R, 22 charges), its complex vev and |v|^2 at a point with D = 0 for
ALL hidden generators, the characters that are left, the F equations that have a single term on, and the masses and Yukawa ranks with the massless states (real terms up to K vevs).
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl SETS.jsonl OUT.json K FDEG
     SETS.jsonl: lines of protected_two_mu.py (key, point, H_u, H_d, components).
"""

import json
import sys

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import protected_two_fzero as fz
import protected_two_mu as pm
import protected_two_real as re2
import wide_proton_scan as ws
import wide_proton_set as st


def plain(v):
    return [int(x) for x in v]


def main(defs, wide, scan, sets, out, k, fdeg):
    fz.watch()
    k, fdeg = int(k), int(fdeg)
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(scan, encoding="utf8"))}
    last, res = None, []
    for e in map(json.loads, open(sets, encoding="utf8")):
        key = e["key"]
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        if last != key:
            n, x = known[key]
            f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
            g, last = ps.Group(f), key
            m = st.model(f, g, key)
            at = {tuple(c): j for j, c in enumerate(g.comp)}
        m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in rows[key]["points"][e["point"]]["set"]]))
        on = e.pop("components")
        idx, pos = {m.name(i): i for i in range(len(g.comp))}, {i: j for j, i in enumerate(g.s)}
        s = sorted(pos[i] for i in on)
        v, resid, left, _ = pv.solve_d(g, s)
        gens = pv.kept(g, s)
        m.vev = sorted(on)
        h = idx[e["H_u"]]
        r = st.evaluate(m, s, k, h)
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        t = re2.Terms(m, fdeg)
        w = fz.superpotential(t, fdeg)
        one = {m.name(m.vev[i]): len(ts) for i, ts in fz.equations(w).items()}
        mu = pm.mu_terms(m, on, h, e["no mu term with fewer vevs than"]) if "no mu term with fewer vevs than" in e else None
        mult = {i: f.mult[g.comp[i][0]] for i in on}
        e |= {
            "characters left (order, values on the fields of G0)": [[int(n), plain(c)] for c, n in gens],
            "kind": r["kind"], "grade": r["grade"],
            "D residual with all generators": float(resid), "generators left": int(left), "exact rational Cartan point exists": bool(r["exact D-flat"]),
            "extra pairs without mass": r["pairs without mass"], "mass ranks by order": r["mass ranks by order"], "Higgs": r["Higgs"],
            "weight of H_u in the massless H_u": r.get("weight of the top's H_u in the massless H_u"), "dimension-6 exchange": r["exchange"],
            f"F equations with terms on, W up to degree {fdeg} (number of terms)": one, "of them with a single term": sorted(a for a, z in one.items() if z == 1),
            "mu terms below the order": None if mu is None else len(mu),
            "fields": [{"id": m.name(i), "sector": plain(mult[i]["g"]), "6r_B": plain(mult[i]["rB"]), "P_R": plain(mult[i]["PR"]), "charges": plain(mult[i]["high"][g.comp[i][1]]), "vev": [round(float(v[pos[i]].real), 6), round(float(v[pos[i]].imag), 6)], "|v|^2": round(float(abs(v[pos[i]]) ** 2), 6)} for i in sorted(on)],
        }
        res.append(e)
        print(key, e["H_u"], e["H_d"], len(on), "vevs, mu >=", e.get("no mu term with fewer vevs than"), mu and len(mu), "D", resid, left, "missing", r["pairs without mass"], [(z["kind"], z["up"], z["down"], z["lepton"]) for z in r["Higgs"]],
              "ranks", r["mass ranks by order"], "single F", len(e["of them with a single term"]), "of", len(one), "group", [n for _, n in gens], round(cm.memory()), "MB", flush=True)
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), separators=(",", ":"))


if __name__ == "__main__":
    main(*sys.argv[1:])
