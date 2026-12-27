# ruff: noqa: E501
r"""M13 = C20-D627C772 with its proton Z3 exact: anomalies, and what every R character of order 3 of the 32 invariant neutral fields allows (task m13, steps 1 and 2).

All vevs have class 0, W has class t, so W = 0 on them at every degree.  By classes a pair of sum t weighs in W, one of sum 0 only in K (size of the gravitino mass), one of sum 2t in neither.
For each character: pairs left out of W and the class of their masses, class of mu, full matrices for u, d, e (a permutation of allowed entries), the test
    E1    mu = 4 t + delta_d - delta_e + sum c_p (t - s_p)
and the proton operators.  "R" is only a symmetry of the terms: it is not a vacuum.
Run: python FILE LABELS.pkl OUT.json WORST      WORST: pairs left out of W besides one doublet pair
"""

import itertools
import json
import sys
import time
from collections import Counter

import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count, level1
from scipy.optimize import linprog

IDX = {(0, 0): (0, 1), (1, 0): (1, 3), (0, 1): (1, 3), (1, 1): (6, 8), (2, 0): (5, 6), (0, 2): (5, 6)}


def anomalies(m):
    """Mixed anomaly of the Z3 with colour, weak isospin and the hidden SU(2) (twice the index), and with gravity, mod 3."""
    c, out = m.c, Counter()
    for i, x in enumerate(c.d["mult"]):
        for h, t in enumerate(x["types"]):
            j = c.at[i, h]
            (a, d), w, z = IDX[tuple(t[:2])], int(t[2]), int(c.phase[j])
            out["colour"] += a * (w + 1) * z
            out["weak"] += d * w * (w + 1) * (w + 2) // 6 * z
            out["gravity"] += d * (w + 1) * z
            hid = int(c.hidden[j][0]) if c.hidden.shape[1] else 0
            out["hidden, sum of n^2 over the components"] += hid * hid * d * (w + 1) * z
    return {k: (int(v), int(v % 3)) for k, v in out.items()}


def perfect(a):
    return any(all(a[i][p[i]] for i in range(3)) for p in itertools.permutations(range(3)))


def study(ct, on):
    m = ct.m
    b = m.lattice(ct.neu[on])
    red = lambda v: reduce(b, v)  # noqa: E731
    lost, light = ct.massless(b)
    zero, t = red(0 * m.t), red(m.t)
    t2 = red(2 * m.t)
    name = lambda v: {zero: "K", t: "W", t2: "2t"}.get(red(v), "-")  # noqa: E731
    fl = {k: [np.array(z) for z, n in v.items() for _ in range(n)] for k, v in light.items()}
    pair = {"Q": ("Qb", "Q"), "d": ("db", "d"), "e": ("eb", "e"), "W": ("T0,0,2,0", "T0,0,2,0")}
    left = {}
    for k, (x, y) in pair.items():
        if lost[k]:
            left[k] = [[name(p + q) for q in fl[y]] for p in fl[x]]
    left["L"] = [[name(p + q) for q in fl["L"]] for p in fl["H"]]
    return b, red, lost, fl, left, t, zero, name


def families(ct, on):
    """All ways to take the light fields when the pairs outside W weigh in K: the pairs are matched by K entries, one doublet pair is the Higgs."""
    b, red, lost, fl, left, t, zero, name = study(ct, on)
    out = []

    def rest(x, y):
        """The members of y left when each of x is paired in K with one of the opposite class: [remaining y], or [] if some x has none (the classes left do not depend on the choice)."""
        rem = list(y)
        for v in x:
            k = next((i for i, w in enumerate(rem) if red(v + w) == zero), None)
            if k is None:
                return []
            rem.pop(k)
        return [rem]

    if any(red(2 * x) != zero for x in fl.get("T0,0,2,0", [])):
        return out, lost, left
    if not lost["L"]:
        return out, lost, left
    qs, ds, es = rest(fl.get("Qb", []), fl["Q"]), rest(fl.get("db", []), fl["d"]), rest(fl.get("eb", []), fl["e"])
    if not (qs and ds and es):
        return out, lost, left
    us = [fl["u"]]
    hs = {tuple(red(h)): h for h in fl["H"]}
    for hu in hs.values():
        others = list(fl["H"])
        others.pop(next(i for i, z in enumerate(others) if tuple(red(z)) == tuple(red(hu))))
        for hd in {tuple(red(x)): x for x in fl["L"]}.values():
            ls = list(fl["L"])
            ls.pop(next(i for i, z in enumerate(ls) if tuple(red(z)) == tuple(red(hd))))
            for lp, q, d, e, u in itertools.product(rest(others, ls), qs, ds, es, us):
                w = lambda *z: red(sum(z)) == t  # noqa: E731
                if z3(ct, hu + hd, on) or any(z3(ct, a + x + hu, on) for a in q for x in u) or any(z3(ct, a + x + hd, on) for a in q for x in d) or any(z3(ct, a + x + hd, on) for a in lp for x in e):
                    continue
                yu = [[w(a, x, hu) for x in u] for a in q]
                yd = [[w(a, x, hd) for x in d] for a in q]
                ye = [[w(a, x, hd) for x in e] for a in lp]
                k = {k: v for k, v in lost.items() if v and k != "L"} | ({"L": lost["L"] - 1} if lost["L"] > 1 else {})
                full = [perfect(yu), perfect(yd), perfect(ye)]
                rank = [term_rank(y) for y in (yu, yd, ye)]
                op = {"QQQL": sum(w(a, bb, cc, z) for i, a in enumerate(q) for j, bb in enumerate(q[i:], i) for n, cc in enumerate(q[j:], j) if not i == j == n for z in lp),
                      "uude": sum(w(a, bb, cc, z) for i, a in enumerate(u) for bb in u[i + 1 :] for cc in d for z in e),
                      "udd": sum(w(a, bb, cc) for a in u for i, bb in enumerate(d) for cc in d[i + 1 :]),
                      "QdL": sum(w(a, bb, cc) for a in q for bb in d for cc in lp)}
                out.append({"mu": name(hu + hd), "K pairs": k, "full": full, "rank": rank, "operators": op})
    return out, lost, left


def z3(ct, v, on):
    """Phase of the proton Z3 of a row that is a sum of fields (its value on a generator of the characters), mod 3; 9 if no product of neutral fields can have that charge.  For a matter parity the phases are 0 and 1."""
    if not hasattr(ct, "coset"):
        m = ct.m
        inv = [j for j in ct.neu if m.c.phase[j] == 0]
        ct.coset = m.lattice([*inv]), {}
        for j in range(len(m.type)):
            ct.coset[1][reduce(ct.coset[0], m.x[j])] = int(m.c.phase[j])
        one = next(j for j in ct.neu if m.c.phase[j] == 1)
        ct.coset += (m.x[one],)
    b, _, g = ct.coset
    zero = reduce(b, 0 * g)
    return next((k for k in range(3) if reduce(b, v - k * g) == zero), 9)


def term_rank(a):
    best = 0
    for n in (3, 2, 1):
        for r in itertools.combinations(range(3), n):
            for c in itertools.permutations(range(3), n):
                if all(a[i][j] for i, j in zip(r, c, strict=True)):
                    return n
    return best


def certificate(q, d):
    """y with q y >= 0 on every row and d y < 0: no x >= 0 with x q = d (Farkas), or None."""
    o = linprog(d, A_ub=-q, b_ub=np.zeros(len(q)), bounds=(-1, 1), method="highs")
    return o.x if o.status == 0 and o.fun < -1e-7 else None


def main(labels, out, worst):
    t0 = time.time()
    ct = Count(Model(labels, 0))
    m = ct.m
    inv = np.array([i for i, j in enumerate(ct.neu) if m.c.phase[j] == 0])
    print("anomaly of the Z3 (value, mod 3)", anomalies(m), flush=True)
    st, seen, rows, pool = Counter(), set(), [], np.zeros((0, len(inv)), bool)
    q, d = ct.dq[inv], ct.dt
    for pos, on in level1(ct, int(worst), False, inv, bulk=True):
        assert (pos == inv).all()
        st["characters"] += len(on)
        on = np.unique(on, axis=0)
        if len(pool):                                                       # a certificate kills the set if every field on is on its good side
            dead = np.zeros(len(on), bool)
            for bad in pool:
                dead |= ~(on & bad).any(1)
            on = on[~dead]
        for r in on:
            y = certificate(q[r], d)
            if y is not None:
                bad = q @ y < -1e-9
                if not (r & bad).any() and not (~(r & pool).any(1)).any():
                    pool = np.vstack([pool, bad])
                continue
            key = tuple(int(i) for i in inv[r])
            if key in seen:
                continue
            seen.add(key)
            f = ct.cone(key)
            if f is None or ct.leftover(f)[0]:
                st["D = 0 leaves a U(1) on the matter"] += 1
                continue
            lost, _ = ct.massless(m.lattice(ct.neu[f]))
            lost_all, _ = ct.massless(m.lattice(ct.neu[list(key)]))
            z = tuple(sorted(lost.items()))
            st["flat sets"] += 1
            rows.append({"on": key, "flat": f, "lost": lost, "lost with all on": lost_all, "n": sum(v for k, v in z if k != "L") + max(lost["L"] - 1, 0)})
    print({str(k): v for k, v in sorted(st.items(), key=str)}, "certificates", len(pool), f"{time.time() - t0:.0f} s", flush=True)
    done, tab = set(), Counter()
    for r in sorted(rows, key=lambda r: r["n"]):
        if tuple(r["flat"]) in done:
            continue
        done.add(tuple(r["flat"]))
        r["choices"] = [json.loads(x) for x in {json.dumps(z, sort_keys=True) for z in families(ct, r["flat"])[0]}]
        for z in r["choices"]:
            tab[r["n"], z["mu"], tuple(z["rank"]), json.dumps(z["K pairs"], sort_keys=True), tuple(k for k, v in z["operators"].items() if v)] += 1
        r["names"] = [m.c.name[ct.neu[i]] for i in r["flat"]]
    rows = [r for r in rows if "choices" in r]
    print("different flat sets", len(rows), "by pairs outside W", dict(sorted(Counter(r["n"] for r in rows).items())), f"{time.time() - t0:.0f} s")
    print("(pairs outside W, mu, term ranks u d e, pairs in K, operators of W): choices")
    for k, v in sorted(tab.items(), key=lambda z: (z[0][0], -sum(z[0][2])))[:60]:
        print("  ", k, v)
    json.dump(rows, open(out, "w"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
