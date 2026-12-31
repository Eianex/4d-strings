# ruff: noqa: E501, E701, E702, E731, E741
r"""build-m56brake: M56 with one hidden force SO(8), a constant, and its three octets (report build-m56brake.md)

budget, ends, octets, why8, point, stored, door, control : see their first lines; door and control need `core_forces56.py masks` once
hand    : gravitino against 1/alpha for SO(8), rebate asked, mass asked to the octets, and what the superpartners of the brake ask to the three forces
gravitino = A |W_cond| / M_P^2,  A = 4 pi x / 6,  W_cond = 6 Lambda^3,  Lambda^3 = M^3 (x / 4 pi) P exp(-2 pi (x + d) / 6),  P = (m1 m2 m3 / M^3)^(1/6),
d = threshold of SO(8) at the symmetric point / 4 pi (core-thresh);  superpartners of build-brake: wino 0.05 m, gluino 0.1 m, higgsino 2 m, scalars m
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_TMP=<scratch> CORE_DATA=agents/opus-5.5-high/data python build_m56brake.py <command>
"""
import sys

import numpy as np

MP, D8 = 2.435e18, -6.51308 / 4 / np.pi
U = np.log(10) / 2 / np.pi
top = lambda x: 5.27e17 * (4 * np.pi / x)**.5


def grav(x, P=1.):
    return 4 * np.pi * x / 6 * 6 * (x / 4 / np.pi) * P * np.exp(-2 * np.pi * (x + D8) / 6) * top(x)**3 / MP**2


def need(ms, x, brake=True):
    """1/alpha (hypercharge not rescaled, weak, colour) that the extra pairs have to supply, in powers of ten of mass"""
    import core_check70 as K
    r = K.A0 - x * np.array([5 / 3, 1, 1]) - (K.SM * np.log(ms / K.MZ) + K.SUSY * np.log(top(x) / ms)) / 2 / np.pi
    low = np.array([0, 4 / 3, 0]) * np.log(20) + np.array([0, 0, 2]) * np.log(10) - np.array([2 / 3, 2 / 3, 0]) * np.log(2) if brake else K.LOW * np.log(ms / 3e3)
    return (r - low / 2 / np.pi) / U


def hand():
    print("1/alpha | gravitino with P = 1 | P for 4e7, 1e8, 1e9 GeV | one common octet mass that gives it, GeV (- : more than the string scale)")
    for x in (17.5, 19.5, 21, 22, 22.75, 23.5, 24.5, 25):
        p = [m / grav(x) for m in (4e7, 1e8, 1e9)]
        print(x, f"{grav(x):.1e} |", *(f"{q:.2g}" for q in p), "|", *(f"{q * q * top(x):.1e}" if q <= 1 else "-" for q in p))
    print("highest 1/alpha for 4e7, 1e8, 1e9 GeV with P = 1:", [round(float(next(x for x in np.arange(15, 30, .05) if grav(x) < m)), 1) for m in (4e7, 1e8, 1e9)])
    print("powers of ten asked: 5/3 colour - hypercharge, colour alone; gauginos at 3 TeV, then those of the brake")
    for ms, x in ((4e7, 24), (1e8, 22.75), (1e9, 21.5)):
        a, b = need(ms, x, False), need(ms, x)
        print(f"{ms:.0e} {x}:", *(round(float(v), 1) for v in (5 / 3 * a[2] - a[0], a[2], 5 / 3 * b[2] - b[0], b[2])))


def ceiling(ms):
    return float(next(x for x in np.arange(15, 30, .01) if grav(x) < ms))


def budget():
    """what is left for the 25 single pairs of charge 1/2 and the 4 heavy Higgs pairs once the colour pairs do their work: most favourable split, tolerance e in each 1/alpha"""
    print("m_S | 1/alpha: ceiling of the brake, floor from four colour pairs at m_S | powers of ten for colour, mean colour pair GeV | sum of singles / 2 + Higgs allowed, tolerance 0.5 and 1 | the 28-value point has", 15.7 + 5.0)
    for ms in (4e7, 1e8, 2e8, 4e8, 1e9):
        c = ceiling(ms)
        x = np.arange(10, c, .05)
        cap = [4 * np.log10(top(z) / ms) for z in x]
        ok = [z for z, q in zip(x, cap, strict=True) if need(ms, z)[2] - .5 / U <= q]
        out = []
        for z in (c, (c + ok[0]) / 2) if ok else (c,):
            r = need(ms, z)
            t = np.log10(top(z) / ms)                                                 # the triplet of half charge costs least hypercharge: as light as possible
            left = [r[0] + e / U - 2 / 3 * (r[2] - e / U - t) - t / 6 for e in (.5, 1)]
            out.append((round(float(z), 1), round(float(r[2]), 1), f"{top(z) / 10**(r[2] / 4):.0e}", [round(float(q), 1) for q in left]))
        print(f"{ms:.0e} |", round(c, 1), round(float(ok[0]), 1) if ok else "none", "|", *out)


def point():
    """the 28-value point: gravitino of its own octets (core-hidden: P 0.077, 0.055, 0.034 at 1/alpha 17.5, 20, 25), then the three forces with those superpartners and nothing moved, or every pair within 3 up and 10 down"""
    import core_check70 as K
    from scipy.optimize import linprog
    l = K.pair_list(0)
    S, m = np.array([K.PAIR[k] for k, _ in l]), np.array([q for _, q in l])
    P = lambda x: np.exp(np.interp(x, (17.5, 20, 25), np.log((.077, .055, .034))))
    print("1/alpha | P | gravitino, GeV | miss of (hypercharge, weak, colour), nothing moved | least miss, each pair 3 up and 10 down")
    for x in np.arange(17.5, 27, .5):
        g = grav(x, P(x)); r = need(g, x) * U; c = np.log10(top(x) / np.clip(m, g, top(x))) * U
        lo, hi = (np.log10(top(x) / np.clip(m * f, g, top(x))) * U for f in (3, .1))
        z = linprog(np.r_[np.zeros(len(m)), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*zip(lo, hi, strict=True), (0, None)])
        print(x, "|", round(float(P(x)), 3), "|", f"{g:.1e}", "|", (r - c @ S).round(1), "|", round(z.fun, 1))


def octets(top_="8"):
    """least number of values that gives each entry of the octet mass matrix with all 50 even neutral fields on, zero rules of core_check70, and the largest P they allow (every X = 6, coefficient 1 or 3)"""
    import core_check70 as K
    import core_forces56 as F
    A, B, L = [29, 142, 143], [30, 144, 145], {}
    for i in range(3):
        for j in range(i, 3):
            for n in range(1, int(top_) + 1):
                mm = F.MONO((A[i], B[j]), n)
                ok, why = K.allowed((A[i], B[j]), mm)
                if len(mm): print("octets", i, j, "values", n, "neutral by charges", len(mm), "not killed", len(ok), dict(why), "example", ok[0] if ok else None, flush=True)
                if ok:
                    L[i, j] = n
                    break
    print("least orders", L)
    n = lambda i, j: L.get((min(i, j), max(i, j)), int(top_) + 1)
    tot = min(sum(n(i, q[i]) for i in range(3)) for q in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (2, 1, 0), (1, 2, 0)))
    print("values in the product of the three masses, at least", tot)
    for x in (19.5, 21, 22, 22.75, 23.5, 24.2, 25):
        f, u = K.sizes(x)
        p = [((c * u / top(x))**3 * (f * 6**.5)**tot)**(1 / 6) for c in (1, 3)]
        print(x, "largest P", [round(float(q), 3) for q in p], "largest gravitino, GeV", [f"{grav(x, min(q, 1)):.1e}" for q in p])


def why8():
    """by charges alone: least number of values in the product of the three octet masses, and the combination of charges that proves it"""
    import core_check70 as K
    import core_forces56 as F
    from core_hidden import so8
    from scipy.optimize import linprog
    R = so8(K.ROOTS, lambda a, b: a @ K.G @ b.T)
    A, B = [29, 142, 143], [30, 144, 145]
    q = -K.P[A + B].sum(0) / 36.
    al = [i for i in F.N if np.abs(K.P[i] @ K.G @ R.T).max() < 1e-9]
    print("the product of the three masses carries -A/12:", bool(np.allclose(q, -K.P.sum(0) / 432.)), "| neutral fields without SO(8) charge", len(al))
    for nm, c in (("50 even fields", F.C), ("every neutral field", al), ("the 28 values", K.ON)):
        z = linprog(np.ones(len(c)), A_eq=K.P[c].T / 36., b_eq=q, bounds=(0, None))
        y = z.eqlin.marginals
        print(nm, "| least number of values", round(z.fun, 6), "| proof: a charge with q = 1 or less on every field, total", round(float(y @ q), 6), "largest", round(float((K.P[c] / 36. @ y).max()), 6), "| used", {c[i]: round(float(v), 2) for i, v in enumerate(z.x) if v > 1e-7})


def sets():
    """[(name, sizes X)] of the stored points of M56 with D = 0 and F = 0 to four fields"""
    import json
    from pathlib import Path
    d = Path(__file__).resolve().parents[1] / "data"
    a, b, c = (json.loads((d / f"{q}.json").read_text()) for q in ("core_point56", "build_stairs56", "core_charm56"))
    o = [("point " + k.split(", ")[-1], v["X"]) for k, v in a.items() if isinstance(v, dict) and "X" in v]
    o += [(f"stairs {i}: " + s["what"].replace("the same, ", ""), s["X"]) for i, s in enumerate(b["sets"])]
    o += [(f"charm {i}", s["points"][0]["X"]) for i, s in enumerate(c["sets"]) if s["points"]]
    return [(n, {int(k): float(v) for k, v in x.items() if v > 1e-12}) for n, x in o]


def stored(lo="0", hi="99", top_="8"):
    """each stored point as it is: D = 0; octets by charges alone (upper bound: real powers, coefficient 1); gravitino; least miss of the forces with those superpartners, every pair 3 up and 10 down, at the 1/alpha where the gravitino is between 4e7 and 1e9 GeV"""
    import core_check70 as K
    import core_forces56 as F
    from scipy.optimize import linprog
    q0 = -K.P.sum(0) / 432.
    for nm, X in sets()[int(lo):int(hi)]:
        on = sorted(X); Q = K.P[on] / 36.; l = np.log([X[i] for i in on])
        dv = np.abs(np.array([X[i] for i in on]) @ Q - q0).max()
        n0 = linprog(np.ones(len(on)), A_eq=Q.T, b_eq=q0, bounds=(0, None))
        if n0.status == 2 or dv > 1e-3: print(nm, "| D misses by", f"{dv:.1e}", "| octets: charges", n0.status); continue
        S, res = F.Set(on, int(top_)), []
        for x in np.arange(16, 25.1, .5):
            f, u = K.sizes(x)
            z = linprog(-(np.log(f) + l / 2), A_eq=Q.T, b_eq=q0, bounds=(0, None))
            P = min(1., float((u / top(x))**3 * np.exp(-z.fun))**(1 / 6)); g = grav(x, P)
            if not 4e7 <= g <= 1e9: continue
            R = {k: S.best(k, l, x, g) for k in S.k}
            bd = [(max(0, a + b @ l - w * np.log(3) / 2 / np.pi), a + b @ l + w * np.log(10) / 2 / np.pi) for a, b, _, w, _ in R.values()]
            A = np.array([K.PAIR[k] for k in R]); r = need(g, x) * U
            res.append((linprog(np.r_[np.zeros(len(A)), 1], A_ub=np.c_[np.vstack([A.T, -A.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*bd, (0, None)]).fun, x, P, g))
        b = min(res) if res else None
        print(nm, "| fields", len(on), "sum of X", round(sum(X.values()), 1), "least number of values", round(n0.fun, 1), "| gravitino in the window for 1/alpha", (res[0][1], res[-1][1]) if res else "never", "| least miss", b and f"{b[0]:.1f} at {b[1]}, P {b[2]:.2g}, gravitino {b[3]:.0e}", flush=True)


def most(x, c=3., n=24):
    """largest P: three masses with n values in all, every X = 6, coefficient c"""
    import core_check70 as K
    f, u = K.sizes(x)
    return ((c * u / top(x))**3 * (f * 6**.5)**n)**(1 / 6)


def ends():
    """1/alpha allowed for each gravitino: from above by the octets, from below by four colour pairs that cannot weigh less than the superpartners"""
    print("gravitino | highest 1/alpha: octets with 24 values, coefficient 1, 3 | lowest 1/alpha: colour with tolerance 0.5, 1 | the same highest values with the order-one factor of build-brake (12 times less)")
    X = np.arange(12, 27, .02)
    for ms in (2e7, 4e7, 1e8, 2e8, 3e8, 4e8, 5e8, 1e9):
        hi = [max((x for x in X if h * grav(x, most(x, c)) >= ms), default=0) for h in (1, 1 / 12) for c in (1, 3)]
        lo = [min((x for x in X if need(ms, x)[2] - e / U <= 4 * np.log10(top(x) / ms)), default=99) for e in (.5, 1)]
        print(f"{ms:.0e} |", *(round(float(q), 1) for q in hi[:2]), "|", *(round(float(q), 1) for q in lo), "|", *(round(float(q), 1) for q in hi[2:]))


def control(limit="25"):
    """the stored points 0 and 3 must be admitted by the programme, octets included, with a miss below their true one"""
    for i in (0, 3): door("4e7", "22", "0.3", limit=limit, point=i)


def door(ms, x0, w, err="0.5", limit="40", tmax="100", up="3", down="10", eight="1", point=None):
    """integer programme of core_forces56 (all sets of the 50 even neutral fields) with the superpartners of the brake instead of 3 TeV and, if eight, with the octets heavy enough for that gravitino (a product with nine or more values enters as if every X were 6)"""
    import core_check70 as K
    import core_forces56 as F
    K.LOW = (np.array([0, 4 / 3, 0]) * np.log(20) + np.array([0, 0, 2]) * np.log(10) - np.array([2 / 3, 2 / 3, 0]) * np.log(2)) / np.log(float(ms) / 3e3)
    x, h = float(x0), float(w)
    old = F.Prog.__init__

    def init(s, **k):
        old(s, **k)
        if eight != "1": return
        f, u = K.sizes(x - h); A, B = [29, 142, 143], [30, 144, 145]
        cap = np.log(3 * u / top(x - h)) + 8 * np.log(f) + 4 * np.log(6)                          # best mass with eight values
        t, col = [s.var(-60, cap) for _ in A], {b: {} for b in B}
        for i in range(3):
            o = s.var(0, 1, 1); row, agg = {o: 1}, {t[i]: 1, o: -np.log(f * 6**.5)}
            for j, b in enumerate(B):
                for m in K.allowed((A[min(i, j)], B[max(i, j)]), F.MONO((A[min(i, j)], B[max(i, j)]), 8))[0]:
                    v = s.var(0, 1, 1); row[v] = 1; col[b][v] = 1
                    for q in set(m): s.add({v: 1, s.at[q]: -1}, -np.inf, 0)
                    d = {t[i]: 1, v: 60 + cap}
                    for q in m: d[s.L[s.at[q]]] = d.get(s.L[s.at[q]], 0) - .5
                    s.add(d, -np.inf, 60 + cap + cap - 4 * np.log(6))
            s.add(row, 1, 1); s.add(agg, -np.inf, cap)
        for d in col.values(): s.add(d, -np.inf, 1)
        s.add(dict.fromkeys(t, 1), 6 * np.log(min(1, float(ms) / grav(x - h))), np.inf)
    F.Prog.__init__ = init
    if point is not None:                                                                         # control: the stored sizes put in by hand
        p = F.Prog(x0=x, window=h, tops={"d": 8, "triplet of half charge": 8, "Higgs or L": 4, "single of charge 1/2": 5, "doublet of half charges": 5}, ms=float(ms), up=float(up), down=float(down))
        X = sets()[int(point)][1]
        for f, i in p.at.items():
            p.lb[i] = p.ub[i] = float(f in X)
            p.lb[p.n + i], p.ub[p.n + i] = (.8 * X[f], min(6, 1.2 * X[f])) if f in X else (0, 0)
            if f in X and X[f] > 6: p.lb[p.n + i] = 5
        z, _ = p.solve({p.e: 1.}, float(limit))
        print("stored point", point, "in the programme: status", z.status, "| least miss there", None if z.x is None else round(float(z.x[p.e]), 2)); return
    F.search(x0, w, ms, err, limit, tmax, up=up, down=down)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
