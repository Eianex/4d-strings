# ruff: noqa: E501
"""Lowest orders of masses and of lepton-number violating couplings of a wide content with a given Z3 (task alist-hidden, points 3 and 6).

Same definitions as b8_orders.py: all invariant neutral components on, every rule (protected_two_all_on.First), effective orders = increments of the cheapest minors.
Pairs with the charges of broken vectors are eaten and not asked for. Two readings: `any` (the lightest doublet pair is the Higgs) and `top` (one cubic coupling
Q u H_u is kept on massless fields: its H_u row and its Q and u columns are left out of the mass matrices).
Orders of Q d L, L L e, H_u L, H_u L N and N N' (N = invariant singlets with baryon triality): the least any set of vevs with that symmetry can have.
`deep` repeats only the types that lack a mass, with K vevs (7 or 8), and asks for any number of vevs: an entry is possible at some order only if a combination of
the invariant charges with non-negative coefficients completes it (necessary condition), so a matching that falls short there is massless at every order.
Run: python FILE DEFS.json SYM.json OUT.json K CLASS ... | python FILE deep DEFS.json SYM.json ORDERS.json OUT.json K CLASS ... (CLASS = position in the `classes` of alist_symmetry.py)
"""

import json
import sys
import time
from collections import Counter

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import numpy as np
import protected_two_all_on as po
import protected_two_real as re2
import wide_proton_set as st
from b8_thresholds import guard
from scipy.optimize import linear_sum_assignment


def minors(o, n, m):
    """[cost of the cheapest j x j minor]: same as b8_orders.minors, by an assignment with dummy rows and columns (no networkx, 50 MB less)."""
    w, out = np.full((n, m), 1e6), []
    for (i, j), k in o.items():
        w[i, j] = k
    for j in range(1, min(n, m) + 1):
        a = np.zeros((n + m - j, n + m - j))
        a[:n, :m], a[n:, m:] = w, 1e6
        r, c = linear_sum_assignment(a)
        v = a[r, c].sum()
        if v >= 1e6:
            break
        out.append(int(round(v)))
    return out


def light(g, chi, kind):
    for o in g.test([(chi, 3)]):
        if o["grade"] in "AB" and st.wx.kind(o, [3]).startswith(kind):
            return {k: (v if isinstance(v, tuple) else v[0]) for k, v in o["phases"].items()}
    raise ValueError(kind)


def table(t, m, a, b, k, *more):
    """{(i, j): least order} of the entries (a_i, b_j, *more)."""
    out = {}
    for x in a:
        for y in b:
            if x != y and m.ok(x, y, *more):
                z = t((x, y, *more), k)
                if z:
                    out[x, y] = z[0][0]
    return out


def main(defs, sym, out, kmax, *which):
    guard(119)
    kmax = int(kmax)
    with open(defs, encoding="utf8") as fo:
        d = json.load(fo)["models"][0]
    with open(sym, encoding="utf8") as fo:
        classes = json.load(fo)["classes"]
    f = st.rf.load(defs, 0, *d["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = st.model(f, g, d["key"])
    cub = m.cubic_up()
    eat = Counter(g.eat_type)
    res = {}
    for c in map(int, which):
        t0, cl = time.time(), classes[c]
        chi = np.array(cl["chi"], dtype=object)
        ph = light(g, chi, cl["kind"])
        m.symmetry([(chi, 3)])
        st.rf.FULL, st.rf.EVEN, st.rf.ODD = st.rf.sums()
        t = po.First(m, min(kmax, 4))
        po.deeper(t.v.st, kmax)
        r = {**cl, "phases": {k: str(v) for k, v in ph.items()}, "cubic Q u H_u": [[m.name(i) for i in x] for x in cub], "masses": {}}
        tops = [x for x in cub if [m.ph[i] for i in x] == [ph["Q"], ph["u"], ph["Hu"]]]
        e = {}
        for name, ty in [*re2.MASS.items(), ("L", ps.L)]:
            a, b = co.sets(m, ty), co.sets(m, ps.bar(ty))
            if not a or not b or a == b:
                continue
            e[name] = (b, a, table(t, m, b, a, kmax))

        def orders(name, rows, cols, want, e=e):
            rows, cols = {x: i for i, x in enumerate(rows)}, {y: j for j, y in enumerate(cols)}
            z = {(rows[x], cols[y]): k for (x, y), k in e[name][2].items() if x in rows and y in cols}
            inc = np.diff([0, *minors(z, len(rows), len(cols))]).tolist()
            return {"pairs": want, "effective orders": [int(v) for v in inc[:want]], "without mass": max(0, want - len(inc))}

        for name, (b, a, _) in e.items():
            ty = a and g.type[a[0]]
            r["masses"][name] = {"any": orders(name, b, a, min(len(a), len(b)) - (name == "L") - eat[ty])}
            for x in tops:
                bb, aa = [z for z in b if not (name == "L" and z == x[2])], [z for z in a if not (name == "Q" and z == x[0]) and not (name == "u" and z == x[1])]
                r["masses"][name]["top " + " ".join(m.name(i) for i in x)] = orders(name, bb, aa, min(len(a), len(b)) - (name == "L") - eat[ty])
        print(c, json.dumps(r), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        # couplings
        ls = [x for x in co.sets(m, ps.L) if m.ph[x] == ph["L"]]
        hu = [x for x in co.sets(m, ps.HU) if m.ph[x] == ph["Hu"]]
        r["mu: least order of H_u L for each H_u with a cubic coupling, L sorted"] = {m.name(h): sorted(k for (_, _), k in table(t, m, [h], co.sets(m, ps.L), kmax).items()) for h in sorted({x[2] for x in tops})}
        kn = min(kmax, 4)
        save = {}
        if cl["kind"] == "baryon triality":
            q, dd, le = co.sets(m, ps.Q), co.sets(m, ps.D), co.sets(m, ps.E)
            qdl = {ell: table(t, m, q, dd, kn, ell) for ell in ls}
            lle = {ell: table(t, m, ls, le, kn, ell) for ell in ls}
            r["least order for each L of the light class"] = {m.name(ell): {"Q d L": min(qdl[ell].values(), default=None), "L L e": min(lle[ell].values(), default=None)} for ell in ls}
            save["QdL"] = [[x, y, ell, k] for ell, v in qdl.items() for (x, y), k in v.items()]
            save["LLe"] = [[x, y, ell, k] for ell, v in lle.items() for (x, y), k in v.items()]
        ns = [n for n in g.s if m.ph[n] == tuple(-(u + v) % 3 for u, v in zip(ph["L"], ph["Hu"], strict=True))]
        nu = {h: {n: table(t, m, ls, [h], 3, n) for n in ns} for h in sorted({x[2] for x in tops})}
        r["L H_u N: number of (L, N) entries by least order"] = {m.name(h): dict(sorted(Counter(k for z in v.values() for k in z.values()).items())) for h, v in nu.items()}
        save["LHN"] = [[ell, h, n, k] for h, v in nu.items() for n, z in v.items() for (ell, _), k in z.items()]
        nn = {}
        if ph["L"] == ph["Hd"]:
            for i, x in enumerate(ns):
                for y in ns[i:]:
                    if m.q[x].any() and m.q[y].any() or x != y:
                        z = t((x, y), kn)
                        if z:
                            nn[x, y] = z[0][0]
            r["N N': entries by least order"] = dict(sorted(Counter(nn.values()).items()))
        save["NN"] = [[x, y, k] for (x, y), k in nn.items()]
        save["mass"] = {n: [b, a, [[x, y, k] for (x, y), k in z.items()]] for n, (b, a, z) in e.items()}
        save |= {"L light class": ls, "H_u light class": hu, "N": ns, "tops": tops}
        r["entries"] = save
        r["seconds, MB"] = [round(time.time() - t0), round(cm.memory())]
        res[str(c)] = r
        print(c, json.dumps({k: v for k, v in r.items() if k not in ("entries", "masses", "chi")}), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, separators=(",", ":"), default=int)
            fo.write("\n")


def lean(st):
    """Seven and eight vevs without a table of sums of four: the first one or two vevs are fixed one by one, the other six come from the table of three (same list
    of monomials as a2cubed_rank_tests.Study.monomials)."""
    plain, (s3, i3), o3 = st.monomials, st.S[3], st.O[3]
    sorted3 = s3[o3]

    def monomials(base, goal, kmax=4, kmin=0):
        out = plain(base, goal, min(kmax, 6), kmin) if kmin <= 6 else []
        with np.errstate(over="ignore"):
            t = int(np.asarray(goal, np.int64) @ st.h)
        for k in range(max(kmin, 7), kmax + 1):
            got = []
            for s0, i0 in zip(*st.S[k - 6], strict=True):
                with np.errstate(over="ignore"):
                    want = np.int64(t) - s0 - s3
                lo = np.searchsorted(sorted3, want)
                hit = np.flatnonzero(sorted3[np.minimum(lo, len(s3) - 1)] == want)
                for a in hit:
                    b = o3[lo[a] : np.searchsorted(sorted3, want[a], "right")]
                    got.append(np.sort(np.hstack([np.broadcast_to(np.r_[i0, i3[a]], (len(b), k - 3)), i3[b]]), 1))
                if len(got) > 500:
                    got = [np.unique(np.vstack(got), axis=0)]
            if got:
                x = np.unique(np.vstack(got), axis=0)
                out += [tuple(y) for y in x[st.srp(base, x)].tolist()]
        return out

    st.monomials = monomials


def deep(defs, sym, orders, out, kmax, *which):
    guard(119)
    kmax = int(kmax)
    d, classes, old = (json.load(open(p, encoding="utf8")) for p in (defs, sym, orders))
    d, classes = d["models"][0], classes["classes"]
    f = st.rf.load(defs, 0, *d["engine (order of planes, torsion)"])
    g = ps.Group(f)
    m = st.model(f, g, d["key"])
    res = {}
    for c in which:
        t0, chi, r = time.time(), np.array(classes[int(c)]["chi"], dtype=object), {}
        m.symmetry([(chi, 3)])
        st.rf.FULL, st.rf.EVEN, st.rf.ODD = st.rf.sums()
        t = po.First(m, 4)
        po.deeper(t.v.st, 6)
        lean(t.v.st)
        for name, z in old[c]["masses"].items():
            if not any(v["without mass"] for v in z.values()):
                continue
            b, a, e = old[c]["entries"]["mass"][name]
            at = {(x, y): k for x, y, k in e}
            free = {}
            for x in b:
                for w in a:
                    if (x, w) not in at and x != w and m.ok(x, w):
                        k = t((x, w), kmax)
                        if k:
                            at[x, w] = k[0][0]
                        else:
                            q = [f.mult[g.comp[x][0]]["high"][g.comp[x][1]], f.mult[g.comp[w][0]]["low"][g.comp[w][1]]]
                            free[x, w] = bool(t.v.cone(q[0] + q[1]))
            r[name] = {}
            for rd, v in z.items():
                bb, aa = list(b), list(a)
                if rd != "any":
                    top = next(q for q in old[c]["entries"]["tops"] if rd == "top " + " ".join(m.name(i) for i in q))
                    bb, aa = [q for q in b if not (name == "L" and q == top[2])], [q for q in a if q not in top[:2]]
                w = {(bb.index(x), aa.index(q)): k for (x, q), k in at.items() if x in bb and q in aa}
                inc = np.diff([0, *minors(w, len(bb), len(aa))]).tolist()[: v["pairs"]]
                w |= {(bb.index(x), aa.index(q)): 99 for (x, q), k in free.items() if k and x in bb and q in aa}
                r[name][rd] = {"pairs": v["pairs"], "effective orders": inc, "without mass": max(0, v["pairs"] - len(inc)), "without mass at any order (charges)": max(0, v["pairs"] - len(minors(w, len(bb), len(aa))))}
        r["seconds, MB"] = [round(time.time() - t0), round(cm.memory())]
        res[c] = r
        print(c, json.dumps({k: v for k, v in r.items()}), flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, separators=(",", ":"), default=int)
            fo.write("\n")


if __name__ == "__main__":
    deep(*sys.argv[2:]) if sys.argv[1] == "deep" else main(*sys.argv[1:])
