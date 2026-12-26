# ruff: noqa: E501
"""The matter parities of 5FFD60EB0115 (M11) that let every broken vector be massive at D = 0 (task lean-fine, 26 December 2026).

`classes`  the parities of lean_m11.py whose generic ranks (plus, minus) are full, grouped by the counts of fields of each type and parity; the cubic tops they keep.
`orders`   one parity per class, all its even neutral fields on, every rule and the exact hidden tensors (protected_two_all_on.First, rule I exact):
           least number of vevs k of each pair mass (effective orders: increments of the cheapest minors; eaten pairs are not asked for), rank of the three Yukawa
           matrices of the odd (family) fields with the top H_u, first order of its mu term with any L; and lean_fterm's test: is there a rational weight with y.t = 1
           for every term t of W up to DEG? If yes F = 0 is impossible for generic coefficients.
All orders are bounds valid for every set of vevs with that parity: a real vacuum can have higher ones. Coefficients are not used.
`sets`     sets of fields with Cartan D = 0 where no F equation has a single term; `off ... DEG` lists the F equations left on those with no term on; `orders ... CLASS N` repeats the orders with only the fields of set N (DEG 0: masses only).
Run: python FILE sets DEFS.json OUT.json DEG CLASS [SECONDS MOST zero] | python FILE classes DEFS.json OUT.json | python FILE orders DEFS.json OUT.json K DEG [CLASS,...]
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
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix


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


def sets(defs, out, deg, n, seconds="600", most="6", zero=""):
    """Largest sets of even neutral fields with Cartan D = 0 and no F equation (terms of W up to DEG) with exactly one term on, by integer programming (HiGHS,
    floating point); each is tested with the weight of lean_fterm on its own terms, the ranks of the broken vectors, and that every U(1) breaks. A set that fails
    is cut off together with its subsets (sizes only go down). ZERO = `zero`: only sets with no term of W on, the one way out of the weight
    argument; the F equations are then not asked for (a weaker condition), so "infeasible" closes that way out."""
    guard(119)
    deg, n = int(deg), int(n)
    key, g, m = start(defs)
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8"))
    c = res["classes"][n]
    chi = np.array(c["chi"], dtype=object)
    m.symmetry([(chi, 2)])
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    w = [tuple(q) for *_, q in tt.Terms(m, deg).w(deg)]
    nv, h = len(m.vev), lm.Hidden(g.f, g)
    eq = {}  # field -> supports of the monomials of dW/dphi
    for t in w if not zero else ():
        for i in set(t):
            r = list(t)
            r.remove(i)
            eq.setdefault(i, set()).add(frozenset(r))
    ys = {s: nv * 2 + k for k, s in enumerate(sorted({s for v in eq.values() for s in v}, key=sorted))}
    nx, rows, lo, hi = 2 * nv + len(ys), [], [], []

    def add(d, a, b):
        rows.append(d)
        lo.append(a)
        hi.append(b)

    for s, y in ys.items():  # y = 1 if and only if the whole support is on
        for i in s:
            add({y: 1, i: -1}, -np.inf, 0)
        add({y: 1} | {i: -1 for i in s}, 1 - len(s), np.inf)
    for v in eq.values():
        for s in v:
            add({ys[s]: -1} | {ys[o]: 1 for o in v if o != s}, 0, np.inf)
    if zero:
        for t in {frozenset(t) for t in w}:
            add({i: 1 for i in t}, -np.inf, len(t) - 1)
    big = 100.0
    for i in range(nv):  # |v|^2 between 0.01 and BIG if on (Fayet-Iliopoulos vector of size 1)
        add({nv + i: 1, i: -big}, -np.inf, 0)
        add({nv + i: 1, i: -0.01}, 0, np.inf)
    at = {j: k for k, j in enumerate(g.s)}
    a, b = g.A[:, [at[j] for j in m.vev]], g.b / np.abs(g.b).max()
    for r, v in zip(a, b, strict=True):
        add({nv + i: float(x) for i, x in enumerate(r) if abs(x) > 1e-9}, v - 1e-9, v + 1e-9)
    c["sets" + zero] = {"deg": deg, "terms": len(w), "found": []}
    for _ in range(int(most)):
        ij = [(k, j, x) for k, d in enumerate(rows) for j, x in d.items()]
        mat = csr_matrix(([x for *_, x in ij], ([k for k, *_ in ij], [j for _, j, _ in ij])), shape=(len(rows), nx))
        z = milp(np.r_[-np.ones(nv), np.zeros(nx - nv)], constraints=LinearConstraint(mat, lo, hi), integrality=np.r_[np.ones(nv), np.zeros(nv), np.ones(len(ys))],
                 bounds=Bounds(np.zeros(nx), np.r_[np.ones(nv), np.full(nv, big), np.ones(len(ys))]), options={"time_limit": float(seconds)})  # fmt: skip
        if z.x is None:
            c["sets" + zero]["end"] = z.message
            print("no (more) sets:", z.message, flush=True)
            break
        on = [i for i in range(nv) if z.x[i] > 0.5]
        t = [q for q in w if set(q) <= set(on)]
        v = np.zeros(h.n, complex)
        rng = np.random.default_rng(1)
        v[[m.vev[i] for i in on]] = rng.normal(size=len(on)) + 1j * rng.normal(size=len(on))
        ch = [x if y > 0 else x.T for _, y, x in h.ops if y]
        rk = [int(np.linalg.matrix_rank(np.array([(x if s else x.T) @ v for x in ch]), tol=1e-8)) for s in (1, 0)]
        r = {"fields": [m.name(m.vev[i]) for i in on], "size": len(on), "optimal": z.status == 0, "terms on": len(t), "weight": lt.check(t, nv, deg), "vectors with 6Y = 6, ranks": rk,
             "U(1) broken": f"{int(np.linalg.matrix_rank(a[:, on], tol=1e-7))} of {g.r}"}  # fmt: skip
        c["sets" + zero]["found"].append(r)
        print(json.dumps(r), round(cm.memory()), "MB", flush=True)
        p.write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")
        add({i: 1.0 for i in range(nv) if i not in on}, 1, np.inf)
    p.write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")


def off(defs, out, deg, which="1,2,3,4"):
    """For the sets with no term of W on: the F equations that are left, those of the fields that are off (terms with exactly one of them, to the first power)."""
    guard(119)
    key, g, m = start(defs)
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8"))
    for n in map(int, which.split(",")):
        c = res["classes"][n]
        m.symmetry([(np.array(c["chi"], dtype=object), 2)])
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        w = [tuple(q) for *_, q in tt.Terms(m, int(deg)).w(int(deg))]
        at = {m.name(i): k for k, i in enumerate(m.vev)}
        for r in c["setszero"]["found"]:
            on = {at[x] for x in r["fields"]}
            e = {}
            for t in w:
                z = [i for i in t if i not in on]
                if len(z) == 1:
                    e.setdefault(z[0], []).append([m.name(m.vev[i]) for i in t if i in on])
                assert z
            r["F equations left"] = {m.name(m.vev[i]): sorted(Counter(len(t) + 1 for t in q).items()) for i, q in sorted(e.items())}
            r["single term"] = {m.name(m.vev[i]): q[0] for i, q in sorted(e.items()) if len(q) == 1}
            print(n, len(on), "equations", len(e), "single-term", r["single term"], "terms", sum(map(len, e.values())), r["F equations left"], flush=True)
        p.write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")


def orders(defs, out, kmax, deg, which=None, chosen=None):
    guard(119)
    kmax, deg = int(kmax), int(deg)
    key, g, m = start(defs)
    cub, eat = m.cubic_up(), Counter(g.eat_type)
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8"))
    for n in map(int, which.split(",")) if which else range(len(res["classes"])):
        c, t0 = res["classes"][n], time.time()
        m.symmetry([(np.array(c["chi"], dtype=object), 2)])
        if chosen is not None:  # only the fields of one set of `sets ... zero`
            m.vev = [i for i in m.vev if m.name(i) in c["setszero"]["found"][int(chosen)]["fields"]]
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        t = po.First(m, min(kmax, 4))
        po.deeper(t.v.st, kmax)
        tops = [x for x in cub if [parity(m, i) for i in x] == [1, 1, 0]]
        r = c["result" if chosen is None else f"result of set {chosen}"] = {"vevs up to": kmax, "masses": {}, "tops": []}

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

            def full(y, left, right, rows, cols, eaten, turn=turn, mass=mass, odd=odd, bar=bar):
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
        w = [q for *_, q in tt.Terms(m, deg).w(deg)] if deg else []
        r["F: weight"] = lt.check(w, len(m.vev), deg)
        print(n, "F", json.dumps(r["F: weight"]), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        p.write_text(json.dumps(res) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    {"classes": classes, "orders": orders, "sets": sets, "off": off}[sys.argv[1]](*sys.argv[2:])
