# ruff: noqa: E501
"""The terms behind the main result of protected-two, found again with the second code (a2cubed_51_check_rules.py and data/a2cubed_B8CDD4279DA2_fields.json of a2cubed-filters @ e195485e).

Compared, for the 54 invariant neutral components of a B + L - 2Y character of B8CDD4279DA2: the terms of W with 3 to DEG fields, and the least supports of every mass entry and Q d L, Q u H_u entry with
at most K vevs. The second list is matched by sector, r, P_R and the 22 charges.
Run: python FILE DEFS.json a2cubed_wide.json SCAN.jsonl SECOND_FIELDS.json POINT DEG K
"""

import itertools
import json
import sys
from collections import defaultdict

import a2cubed_51_check_rules as ru
import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import protected_two_fzero as fz
import protected_two_real as re2
import wide_proton_scan as ws
import wide_proton_set as st

KEY = "B8CDD4279DA2"


def least(got):
    out = []
    for s, k in sorted(got.items(), key=lambda z: (z[1], len(z[0]))):
        if not any(o <= k and r <= s for o, r in out):
            out.append((k, s))
    return set(out)


def main(defs, wide, scan, fields, point, deg, kmax):
    deg, kmax = int(deg), int(kmax)
    n, x = next((n, x) for n, x in enumerate(ws.definitions(wide, defs)) if x["key"] == KEY)
    f = st.rf.load(defs, n, *x["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = st.model(f, g, KEY)
    at = {tuple(c): j for j, c in enumerate(g.comp)}
    r = next(json.loads(v) for v in open(scan, encoding="utf8") if KEY in v)
    m.symmetry(pv.kept(g, [g.s.index(at[tuple(c)]) for c in r["points"][int(point)]["set"]]))
    t = re2.Terms(m, kmax)
    t.mult = list(range(len(m.vev)))
    c = ru.Content(fields)
    pool = defaultdict(list)  # the two lists number the multiplets differently: match by sector, r, P_R and the 22 charges
    for i in range(len(c.q)):
        pool[tuple(c.n[i].tolist()), tuple(c.r[i].tolist()), tuple((6 * c.pr[i]).tolist()), tuple(c.q[i].tolist())].append(i)
    twin, many = {}, 0

    def find(i, a=0, b=0, w=0):
        """The field of the second list with the labels of component i, lowered by a, b, w roots of colour and weak SU(2)."""
        nonlocal many
        if (i, a, b, w) not in twin:
            u = f.mult[g.comp[i][0]]
            q = u["high"][g.comp[i][1]] - a * f.sm[0] - b * f.sm[1] - w * f.sm[2]
            z = pool[tuple(int(v) for v in u["g"]), tuple(-int(v) for v in u["rB"]), tuple(int(v) for v in u["PR"]), tuple(int(v) for v in q)]
            assert z, ("no field with these labels", m.name(i))
            many += len(z) > 1
            twin[i, a, b, w] = z.pop(0)
        return twin[i, a, b, w]

    comps = [find(i) for i in m.vev]
    print("components", len(c.q), "matched vevs", len(set(comps)), "with equal labels:", many, flush=True)

    def legs(ids):
        """Components of zero total colour and weak weight: the first choice that exists."""
        have = [f.mult[g.comp[i][0]]["smw"] for i in ids]
        for z in itertools.product(*have):
            q = sum(f.mult[g.comp[i][0]]["high"][g.comp[i][1]] - x[0] * f.sm[0] - x[1] * f.sm[1] - x[2] * f.sm[2] for i, x in zip(ids, z, strict=True))
            if not any(abs(float(f.lat.ip(q, r))) > 1e-6 for r in f.sm):
                return [find(i, *x) for i, x in zip(ids, z, strict=True)]
        raise AssertionError(ids)

    fi = ru.Finder(c, comps, (max(deg, kmax) + 1) // 2)
    pos = {j: k for k, j in enumerate(comps)}
    a = {tuple(sorted(w.elements())) for w in fz.superpotential(t, deg)}
    b = {tuple(sorted(pos[j] for j in w)) for k in range(3, deg + 1) for w in fi.terms([], k)}
    print("terms of W up to degree", deg, ":", len(a), len(b), "only here", sorted(a - b)[:5], "only there", sorted(b - a)[:5], flush=True)
    hidden = {}
    for name, rows, cols, third in [(k, co.sets(m, ps.bar(v)), co.sets(m, v), [None]) for k, v in {**re2.MASS, "L": ps.L}.items()] + [("Q d L", co.sets(m, ps.Q), co.sets(m, ps.D), co.sets(m, ps.L)), ("Q u H", co.sets(m, ps.Q), co.sets(m, ps.U), co.sets(m, ps.HU))]:
        tot = [0, 0, 0, 0]
        for i in rows:
            for j in cols:
                for h in third:
                    ids = (i, j) if h is None else (i, j, h)
                    if not m.ok(*ids):
                        continue
                    p = set(t(ids, kmax))
                    q, base = {}, legs(ids)
                    for k in range(kmax + 1):
                        for w in fi.terms(base, k):
                            s = frozenset(pos[z] for z in w)
                            q[s] = min(k, q.get(s, 99))
                    q = least(q)
                    tot[0] += len(p)
                    tot[1] += len(q)
                    tot[2] += len(p - q)
                    tot[3] += len(q - p)
                    if p != q and name not in hidden:
                        hidden[name] = [m.name(v) for v in ids], sorted(map(str, p - q))[:3], sorted(map(str, q - p))[:3]
        if tot[0] or tot[1]:
            print(name, "least supports: here, there, only here, only there", tot, hidden.get(name, ""), round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
