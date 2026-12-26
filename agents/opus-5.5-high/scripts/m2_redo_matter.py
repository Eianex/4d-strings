# ruff: noqa: E501
"""Every product that enters a fermion mass or a Yukawa coupling at the stored vacuum of 0D0A9B9832EE (task m2-redo, section 5): exact zeros and values.

terms  LABELS TERMS MAP LINE OUT.json                       products of multiplets (two or three fields with Standard Model charge or neutral, rest vevs of the point), to degree 8
zeros  LABELS TERMS FIELDS MAP TERMS.json WZEROS.json OUT.json    zero rule on each; OUT holds all zero monomials (those of W included), in the format of real_w_map.Exact
five   LABELS TERMS FIELDS MAP TERMS.json ZEROS.json OUT.json     values of degree 5 left, closed form
six    ... the same for degree 6: one point integrated exactly (m2_redo_six.star) if possible, otherwise listed as missing
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np


def terms(labels, trm, mapp, line, out):
    import m2_redo_w as mw
    from allorders_point import small
    from e62f_set_rules import pairs

    p, ex = mw.setup(labels, trm, mapp)
    c = p.c
    r = json.loads(open("data/real_w_0D0A9B9832EE_carry.jsonl").read().splitlines()[int(line)])["zeros"][0]["x"]
    on = sorted(c.name.index(k) for k in r)
    z, st, prod = small(c, on), defaultdict(list), {}
    for j, t in enumerate(c.type):
        st[t].append(j)

    def add(kind, f, top):
        if sum(c.phase[j] for j in f) % 2:
            return
        for n in range(top + 1):
            for y in z.terms(f, n):
                g = sorted([*f, *(on[q] for q in y)])
                k = ",".join(map(str, sorted(c.comp[j][0] for j in g)))
                e = prod.setdefault(k, {"kinds": [], "monomials": []})
                nm = " ".join(c.name[j] for j in g)
                if nm not in e["monomials"]:
                    e["monomials"].append(nm)
                if kind not in e["kinds"]:
                    e["kinds"].append(kind)

    for a, b in pairs(p.t["st"]):
        for x, y in itertools.product(st[a], st[b]):
            add("mass " + b, (x, y), 6)
    one = st["1"]
    for i, x in enumerate(one):
        for y in one[i:]:
            add(f"neutral {c.phase[x]}", (x, y), 6)
    for k, (a, b, h) in {"L H N": ("L", "H", "1"), "up": ("Q", "u", "H"), "down": ("Q", "d", "L"), "lepton": ("L", "L", "e")}.items():
        for f in itertools.product(st[a], st[b], st[h]):
            if a != b or f[0] <= f[1]:
                add(k, f, 5)
    json.dump({"on": [c.name[j] for j in on], "products": prod}, open(out, "w"), indent=0)
    print("products by degree", sorted(Counter(k.count(",") + 1 for k in prod).items()))


def states(ex, f):
    """The state monomials (field numbers of the amplitude) of a monomial of the labels; one neutral choice of components for the charged legs."""
    lg = ex.legs(f)
    return None if lg is None else sorted({tuple(sorted(k)) for k in itertools.product(*lg)})


def tools(labels, trm, fields, mapp):
    import m2_redo_w as mw
    import real_w as rw

    p, ex = mw.setup(labels, trm, mapp)
    amp, *_ = rw.load(fields)
    return p, ex, amp


def zeros(labels, trm, fields, mapp, tf, wz, out):
    import coefficient_rule_pictures as cp
    import twist_phase as tp
    import twist_phase_zeros as tz

    p, ex, amp = tools(labels, trm, fields, mapp)
    c, every, lev = p.c, cp.All(amp), tz.Levels(tp.Form(amp), cut=10.0, most=60)
    base = json.load(open(wz))["zero monomials"]
    have, memo, t0, stat, new = {tuple(sorted(m)) for m in base}, {}, time.time(), Counter(), []
    d = json.load(open(tf))["products"]

    def one(k):
        if k not in memo:
            nt = sum(ex.tw[i] for i in k)
            memo[k] = bool(lev.zero(k)[0]) if nt == 4 else False if nt > 4 else bool(every.zero(k)) or cp.symmetric(amp, k) is not None
        return memo[k]

    for n, (k, e) in enumerate(sorted(d.items(), key=lambda q: q[0].count(","))):
        deg = k.count(",") + 1
        if deg < 5:
            continue
        import m2_redo_w as mw

        fs = [[c.name.index(x) for x in m.split()] for m in e["monomials"]]
        dim, done = mw.rank([c.vector(f) for f in fs]), []
        nz = 0
        for f, m in zip(fs, e["monomials"], strict=True):
            nm = tuple(sorted(m.split()))
            s = states(ex, f)
            if nm in have or nm not in have and s is not None and all(one(q) for q in s):
                nz += 1
                done.append(c.vector(f))
                if nm not in have:
                    new.append(list(nm))
            elif dim == 1:                                                     # one invariant: one monomial decides
                break
        r = mw.rank(done)
        e["invariants"], e["unknown"], e["twist"] = dim, dim - r, sum(ex.tw[i] for i in states(ex, fs[0])[0]) if states(ex, fs[0]) else None
        stat[deg, e["twist"], "invariants"] += dim
        stat[deg, e["twist"], "left"] += dim - r
        if n % 25 == 0:
            print(n, k, f"{time.time() - t0:.0f} s", flush=True)
    json.dump({"note": "vanishing monomials of W and of the matter terms at the support of the stored vacuum", "zero monomials": base + new}, open(out, "w"), separators=(",", ":"))
    json.dump({"products": d}, open(out + ".products", "w"), indent=0)
    for k, v in sorted(stat.items(), key=str):
        print(*k, v)
    print("new zero monomials outside W", len(new), f"{time.time() - t0:.0f} s", flush=True)


def left(p, prod, zf, deg):
    """Monomials whose values fix what is unknown at this degree."""
    zero = {tuple(sorted(m)) for m in json.load(open(zf))["zero monomials"]}
    for k, e in prod.items():
        if k.count(",") + 1 == deg and e["unknown"]:
            yield k, e, [m for m in e["monomials"] if tuple(sorted(m.split())) not in zero]


def five(labels, trm, fields, mapp, tf, zf, out):
    import coefficient_rule as cr

    p, ex, amp = tools(labels, trm, fields, mapp)
    res = []
    for k, e, ms in left(p, json.load(open(tf))["products"], zf, 5):
        for m in ms:
            f = [p.c.name.index(x) for x in m.split()]
            for s in states(ex, f):
                tw = [i for i in s if amp.al.tw[i]]
                if len(tw) > 2:
                    res.append({"product": k, "monomial": m, "states": s, "mu": None})
                    continue
                got = []
                for o in cr.orders(amp, [*tw, *(i for i in s if not amp.al.tw[i])]):
                    if len(got) == 2:
                        break
                    try:
                        a, n, _ = cr.plane(amp, o)
                    except AssertionError:
                        continue
                    z, err = cr.five(a) if a else (0j, 0)
                    got.append((z.real, err))
                if not got:
                    res.append({"product": k, "kinds": e["kinds"], "monomial": m, "states": s, "mu": None})
                    print("no ordering", m, flush=True)
                    continue
                res.append({"product": k, "kinds": e["kinds"], "monomial": m, "states": s, "mu": got[0][0], "other ordering": got[-1][0], "spread": max(g[1] for g in got), "r": abs(got[0][0]) / float(cr.lam()) ** 2})
                print({q: v for q, v in res[-1].items() if q != "states"}, flush=True)
    json.dump(res, open(out, "w"), indent=0)


def values(labels, trm, fields, mapp, five_, six_, out):
    """Effective coefficients (GST^(k-3) mu, vectors of the labels, factorials) of the values found; checked against the hidden invariants of each product."""
    import math
    from collections import Counter as C

    p, ex, amp = tools(labels, trm, fields, mapp)
    c, val, rows, by = p.c, {}, [], defaultdict(list)
    for n in (five_, six_):
        for r in json.load(open(n)):
            if r["mu"] is not None:
                val[r["monomial"], tuple(r["states"])] = r["mu"], r["r"], r["kinds"]
    for m in dict.fromkeys(k for k, _ in val):
        f = [c.name.index(x) for x in m.split()]
        tot, ok = 0, True
        for q in itertools.product(*(v.items() for v in ex.legs(f))):
            s = tuple(sorted(k for k, _ in q))
            ok &= (m, s) in val
            tot += np.prod([z for _, z in q]) * val.get((m, s), (0,))[0]
        if not ok:
            print("not every state known", m)
            continue
        z = complex(1.12 ** (len(f) - 3) * tot / math.prod(math.factorial(n) for n in C(f).values()))
        assert abs(z.imag) < 1e-9
        rows.append({"monomial": m, "coefficient": z.real, "r": next(v[1] for k, v in val.items() if k[0] == m)})
        by[tuple(sorted(c.comp[j][0] for j in f))].append(rows[-1])
    keep = []
    for k, rs in by.items():
        t = np.array([c.vector([c.name.index(x) for x in r["monomial"].split()]) for r in rs])
        b = np.array([r["coefficient"] for r in rs])
        e = np.abs(t @ np.linalg.lstsq(t, b, rcond=1e-9)[0] - b).max() / np.abs(b).max()
        if e > 1e-6:                                                           # signs of the orderings: take one, the others follow from the invariants if one invariant is enough
            i = np.linalg.matrix_rank(t, tol=1e-9)
            fit = t @ np.linalg.lstsq(t[:1], b[:1], rcond=1e-9)[0]
            print("signs inside the product not those of an invariant", k, "invariants", i, "moduli", bool(i == 1 and np.abs(np.abs(fit) - np.abs(b)).max() < 1e-6))
            rs = rs[:1] if i == 1 else []
        keep += rs
    print(len(rows), "monomials,", len(by), "products; kept", len(keep), sorted(Counter((r["monomial"].count(" ") + 1, round(r["r"], 6)) for r in keep).items()))
    json.dump(keep, open(out, "w"), indent=0)


def six(labels, trm, fields, mapp, tf, zf, out):
    import coefficient_rule as cr
    import coefficient_rule_pictures as cp
    import coefficient_rule_zero as cz
    import m2_redo_six as ms_

    p, ex, amp = tools(labels, trm, fields, mapp)
    res = []
    for k, e, ms in left(p, json.load(open(tf))["products"], zf, 6):
        for m in ms:
            f = [p.c.name.index(x) for x in m.split()]
            for s in states(ex, f):
                tw = [i for i in s if amp.al.tw[i]]
                row = {"product": k, "kinds": e["kinds"], "monomial": m, "states": s, "twist": len(tw), "mu": None}
                res.append(row)
                if len(tw) > 2:
                    continue
                for o in cp.assignments(amp, s):
                    try:
                        z, n = cz.forms(amp, o)
                    except AssertionError:
                        continue
                    tot = 0
                    if any(len(q) == 3 or q[1] == cz.ORIGIN for _, x, y in z for q in (*x, *y)):
                        continue
                    try:
                        for w, x, y in z:
                            a, b, sg = cp.full(x, y, n)
                            r = next((r for v in range(6) if (r := ms_.star(a, b, v)) is not None), None)
                            if r is None:
                                tot = None
                                break
                            q, _ = ms_.last(r[1], r[2])
                            tot += w * sg * r[0] * q
                    except (ZeroDivisionError, AssertionError):
                        tot = None
                    if tot is not None:
                        row["mu"] = float(np.real(tot) / (2 * np.pi) ** 3)
                        row["r"] = abs(row["mu"]) / float(cr.lam()) ** 3
                        break
                print({q: v for q, v in row.items() if q != "states"}, flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
