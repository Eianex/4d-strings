# ruff: noqa: E501
"""The matter parities of 5FFD60EB0115 (M11) that let every broken vector be massive at D = 0 (task lean-fine, 26 December 2026).

`classes`  the parities of lean_m11.py whose generic ranks (plus, minus) are full, grouped by the counts of fields of each type and parity; the cubic tops they keep.
`orders`   one parity per class, all its even neutral fields on, every rule and the exact hidden tensors (protected_two_all_on.First, rule I exact):
           least number of vevs k of each pair mass (effective orders: increments of the cheapest minors; eaten pairs are not asked for), rank of the three Yukawa
           matrices of the odd (family) fields with the top H_u, first order of its mu term with any L; and lean_fterm's test: is there a rational weight with y.t = 1
           for every term t of W up to DEG? If yes F = 0 is impossible for generic coefficients.
All orders are bounds valid for every set of vevs with that parity: a real vacuum can have higher ones. Coefficients are not used.
Run: python FILE classes DEFS.json OUT.json | python FILE orders DEFS.json OUT.json K DEG [CLASS,...]
"""

import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import alist_orders as al
import lean_fterm as lt
import lean_m11 as lm
import numpy as np
import protected_two_all_on as po
import protected_two_real as re2
import triality_old_terms as tt
from b8_thresholds import guard


def start(defs):
    d = json.loads(Path(defs).read_text(encoding="utf8"))["models"][0]
    f = rf.load(defs, 0, *d["engine (order of planes, torsion)"])
    g = ps.Group(f)
    return d["key"], g, al.st.model(f, g, d["key"])


def parity(m, i):
    """Matter parity of a component: the labels of ps.Group are shifted by the hypercharge so that Q has charge 0; undone here (families 1, Higgs 0)."""
    return (m.ph[i][0] + m.g.type[i][3]) % 2


def classes(defs, out):
    guard(119)
    key, g, m = start(defs)
    h, cub, rng, z = lm.Hidden(g.f, g), m.cubic_up(), np.random.default_rng(7860), {}
    for chi in lm.parities(g):
        r = h.ranks(chi, 2, rng)
        if min(r["plus"], r["minus"]) < r["vectors"]:
            continue
        m.symmetry([(np.array(chi, dtype=object), 2)])
        flat = g.flat([k for k, j in enumerate(g.s) if m.ph[j] == (0,)]) is not None
        n = Counter((str(t), parity(m, i)) for i, t in enumerate(g.type))
        top = [x for x in cub if [parity(m, i) for i in x] == [1, 1, 0]]
        k = json.dumps([len(m.vev), flat, sorted((*a, v) for a, v in n.items()), len(top)])
        z.setdefault(k, []).append(chi)
    res = {"key": key, "classes": []}
    for k, v in sorted(z.items()):
        a = json.loads(k)
        res["classes"].append({"invariant charged": a[0], "Cartan D = 0": a[1], "cubic tops kept": a[3], "characters": len(v), "chi": v[0], "all": v, "(type, parity, number)": a[2]})
        print(len(res["classes"]) - 1, a[0], a[1], "tops", a[3], "characters", len(v), "e, anti-e, neutral", [x for x in a[2] if x[0].startswith("(0, 0, 0")], flush=True)
    Path(out).write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")


def orders(defs, out, kmax, deg, which=None):
    guard(119)
    kmax, deg = int(kmax), int(deg)
    key, g, m = start(defs)
    cub, eat = m.cubic_up(), Counter(g.eat_type)
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8"))
    for n in map(int, which.split(",")) if which else range(len(res["classes"])):
        c, t0 = res["classes"][n], time.time()
        m.symmetry([(np.array(c["chi"], dtype=object), 2)])
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        t = po.First(m, min(kmax, 4))
        po.deeper(t.v.st, kmax)
        tops = [x for x in cub if [parity(m, i) for i in x] == [1, 1, 0]]
        r = c["result"] = {"vevs up to": kmax, "masses": {}, "tops": []}

        def inc(rows, cols, z):
            a, b = {x: i for i, x in enumerate(rows)}, {y: j for j, y in enumerate(cols)}
            v = al.minors({(a[x], b[y]): k for (x, y), k in z.items() if x in a and y in b}, len(rows), len(cols))
            return [int(q) for q in np.diff([0, *v])]

        tab = {}
        for name, ty in [*re2.MASS.items(), ("L", ps.L)]:
            a, b = co.sets(m, ty), co.sets(m, ps.bar(ty))
            if not a:
                continue
            if ty == ps.bar(ty):
                z = {}
                for i, x in enumerate(a):
                    for y in a[i:]:
                        k = t((x, y), kmax) if m.ok(x, y) else []
                        if k:
                            z[x, y] = z[y, x] = k[0][0]
                want, b = len(a), a
            else:
                z, want = al.table(t, m, b, a, kmax), min(len(a), len(b)) - eat[ty] - (name == "L")
            tab[name] = (b, a, z, want)
            o = inc(b, a, z)
            r["masses"][name] = {"extra": want, "orders": o[:want], "without mass": max(0, want - len(o))}
            if ty != ps.bar(ty) and name != "L":
                r["masses"][name] |= {"odd" if q else "even": inc([i for i in b if parity(m, i) == q], [i for i in a if parity(m, i) == q], z) for q in (0, 1)}
        for x in tops:
            q, u, hu = x
            o = {"Q, u, H_u": [m.name(i) for i in x]}
            for name, drop in (("Q", q), ("u", u), ("L", hu)):
                b, a, z, want = tab[name]
                b1, a1 = [i for i in b if i != drop], [i for i in a if i != drop]
                v = inc(b1, a1, z)
                o[name + " pairs with the top light"] = {"orders": v[:want], "without mass": max(0, want - len(v))}
            odd = {s: [i for i in co.sets(m, ty) if parity(m, i)] for s, ty in (("Q", ps.Q), ("u", ps.U), ("d", ps.D), ("L", ps.L), ("e", ps.E))}
            hd = [i for i in co.sets(m, ps.L) if not parity(m, i)]
            mass = {k: v[2] for k, v in tab.items()}
            bar = {k: [i for i in tab[k][0] if parity(m, i)] for k in ("Q", "u", "d", "e", "L")}
            turn = lambda k, mass=mass: {(y, x): v for (x, y), v in mass[k].items()}  # noqa: E731

            def full(y, left, right, rows, cols, eaten):
                """Orders of the enlarged matrix [[Y, M_left], [M_right, 0]] on the odd fields; the light 3 x 3 block has rank `light rank` at most."""
                z = {**y, **turn(left), **mass[right]}
                rw, cl = odd[rows] + bar[right], odd[cols] + bar[left]
                v = inc(rw, cl, z)
                want = len(rw) - eaten
                return {"light rank": 3 - max(0, want - len(v)), "orders": v[:want]}

            odd_e = sum(x == (0, 0, 0, 6) and int(np.dot(e, np.array(c["chi"], object))) % 2 for x, e in zip(g.eat_type, g.eat, strict=True))
            o["odd broken vectors with 6Y = 6"] = odd_e
            o["up"] = full(al.table(t, m, odd["Q"], odd["u"], kmax, hu), "Q", "u", "Q", "u", 0)
            for s, a, b in (("down", "Q", "d"), ("lepton", "L", "e")):
                z = {}
                for y in hd:
                    for e, k in al.table(t, m, odd[a], odd[b], kmax, y).items():
                        z[e] = min(k, z.get(e, 99))
                o[s + " (any H_d)"] = full(z, a, b, a, b, odd_e * (s == "lepton"))
            o["mu of this H_u, least order"] = min((k[0][0] for y in hd if m.ok(hu, y) and (k := t((hu, y), kmax))), default=None)
            nu = [i for i in g.s if parity(m, i)]
            z = {}
            for a in odd["L"]:
                for i in nu:
                    if m.ok(a, hu, i) and (k := t((a, hu, i), 3)):
                        z[a, i] = k[0][0]
            o["odd neutral fields"], o["L H_u N orders"] = len(nu), inc(odd["L"], nu, z)
            r["tops"].append(o)
        nu = [i for i in g.s if parity(m, i)]
        z = {}
        for i, x in enumerate(nu):
            for y in nu[i:]:
                if k := t((x, y), min(kmax, 4)):
                    z[x, y] = z[y, x] = k[0][0]
        r["N N orders"] = dict(sorted(Counter(inc(nu, nu, z)).items()))
        print(n, c["invariant charged"], json.dumps(r), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        w = [q for *_, q in tt.Terms(m, deg).w(deg)]
        r["F: weight"] = lt.check(w, len(m.vev), deg)
        print(n, "F", json.dumps(r["F: weight"]), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        p.write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    {"classes": classes, "orders": orders}[sys.argv[1]](*sys.argv[2:])
