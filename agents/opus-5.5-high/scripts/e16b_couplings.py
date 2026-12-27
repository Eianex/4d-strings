# ruff: noqa: E501
r"""Exact cubic and quartic coefficients of W for E16B8B00F3E2 (wide:41:0:1), with the controls of higher_couplings (task e16b-couplings).

fields   field list of plane_exchange_all.build (the order used by z4r_e16b), allowed cubic and quartic monomials
quartic  every allowed quartic, each in several pictures and positions; raw values are saved before any control, then: spread, gauge (Ward)
         identity with every root generator, one-sign control, split of the Ward equations by number of twist fields, 2^(n/6) fit
Run: python FILE fields OUT.pkl | python FILE quartic FIELDS.pkl RAW.pkl OUT.json
"""

import json
import pickle
import sys
import time
from collections import Counter, defaultdict

import mpmath as mp
import numpy as np

KEY = "wide:41:0:1"


def fields(out):
    import a2cubed_rules as ru
    import higher_couplings_run as hr
    import plane_exchange_all as pa

    fl = pa.build("data/a2cubed_wide.json", 41, 0, 1)
    m = fl.m
    rows = [(f.n, np.array(f.charge), np.array(f.odd), f.pr, f.ro, f.r, f.lab) for f in fl.f]
    vec = [(pl, pr) for g, pl, pr, r, lv, w in ru.states(m, 1.0) if lv == 0]
    terms = {3: ru.cubic(fl), 4: hr.allowed(fl, 4)}
    pickle.dump({"f": rows, "gram": fl.lat.gram, "nu": fl.lat.nu, "gr": m.gr, "sig": m.sig, "s": fl.s, "vec": vec, "d": m.d, "terms": terms,
                 "levels": sorted({f.lev for f in fl.f})}, open(out, "wb"))
    print("fields", len(rows), "d", m.d, "levels", sorted({f.lev for f in fl.f}), {k: len(v) for k, v in terms.items()})


def raw(path, out):
    """All quartics, every picture: {monomial: [values of I]} and the cubics."""
    import higher_couplings_amplitude as h

    mp.mp.dps = 30
    d = pickle.load(open(path, "rb"))
    amp = h.Amplitude(d)
    al = amp.al
    print("lattice rank", al.rank, "det", al.det, "reversed directions (left, right)", al.nodd, "eta free", al.eta_free, "chi free", amp.free, flush=True)
    t0 = time.time()
    c3 = {t: complex(amp.cubic(t)) for t in d["terms"][3]}
    s = mp.mpf("1e-10")
    val, pieces, cross = {}, {}, 0.0
    for n, q in enumerate(d["terms"][4]):
        tw = [i for i in q if al.tw[i]]
        ev = [i for i in q if not al.tw[i]]
        if len(tw) == 4:
            v = []
            for c in q if sum(al.nodd) < 10 else q[:2]:
                r = list(q)
                r.remove(c)
                for cut in (14.0, 18.0, 22.0):
                    f = h.FourTwist(amp, (r[0], r[1], c, r[2]), cut)
                    z, err = f.integral()
                    if err < 1e-5:
                        break
                cross = max(cross, err)
                v.append(complex(z * f.weight))
            k = -1
        else:
            orders = [(*tw, *ev), (tw[1], tw[0], ev[1], ev[0])] if tw else [q, (q[1], q[2], q[3], q[0]), (q[3], q[1], q[0], q[2]), (q[2], q[0], q[1], q[3])]
            v = []
            for o in orders:
                for y in (s * 7 / 10, -3 * s):
                    z, k = amp.quartic(o, s, y)
                    v.append(complex(z))
        val[q], pieces[q] = v, k
        if not n % 100:
            print(n, len(d["terms"][4]), f"{time.time() - t0:.0f} s crossing {cross:.1e}", flush=True)
            pickle.dump({"c3": c3, "val": val, "pieces": pieces, "cross": cross}, open(out, "wb"))
    pickle.dump({"c3": c3, "val": val, "pieces": pieces, "cross": cross}, open(out, "wb"))
    print("seconds", round(time.time() - t0, 1), "worst crossing mismatch with four twist fields", cross)


def controls(path, rawp, out):
    import higher_couplings_amplitude as h
    import higher_couplings_run as hr

    d, r = pickle.load(open(path, "rb")), pickle.load(open(rawp, "rb"))
    amp = h.Amplitude(d)
    al = amp.al
    ntw = lambda t: sum(al.tw[i] for i in t)  # noqa: E731
    spread = defaultdict(float)
    for q, v in r["val"].items():
        spread[ntw(q)] = max(spread[ntw(q)], max(abs(x - v[0]) for x in v))
    lam = {q: v[0] / 2 / np.pi for q, v in r["val"].items()}
    c3 = r["c3"]
    w = hr.Ward(amp, d["vec"])
    res = {"fields": len(al.fields), "twisted fields": sum(al.tw), "lattice (rank, det)": [al.rank, al.det], "reversed directions (left, right)": list(map(int, al.nodd)),
           "cubics": len(c3), "non-zero cubics": sum(abs(z) > 1e-9 for z in c3.values()), "quartics": len(lam),
           "spread over pictures, positions and directions, by twist fields": {str(k): float(v) for k, v in sorted(spread.items())},
           "crossing mismatch, four twist fields": float(r["cross"]), "gauge generators": len(w.gen)}
    res["Ward violation cubic (value, equations)"] = list(map(float, w.violation(c3)))
    res["Ward violation quartic (value, equations)"] = list(map(float, w.violation(lam)))
    # the same split by the number of twist fields of the terms in each equation
    for k in (0, 2, 4):
        sub = {q: z for q, z in lam.items() if ntw(q) == k}
        res[f"Ward violation quartic, only terms with {k} twist fields"] = list(map(float, w.violation(sub)))
    bad = dict(lam)
    first = next(t for t, z in lam.items() if abs(z) > 0.1 and any(j in t for g in w.gen for j, _ in g))
    bad[first] = -bad[first]
    res["control, one sign changed"] = list(map(float, w.violation(bad)))
    four = [q for q, z in lam.items() if ntw(q) == 4 and abs(z) > 1e-5]
    res["non-zero quartics with four twist fields"] = len(four)
    if four:
        worst = []
        for q in four:
            b = dict(lam)
            b[q] = -b[q]
            worst.append(w.violation(b)[0])
        res["Ward violation after flipping each non-zero four-twist quartic: least, largest"] = [float(min(worst)), float(max(worst))]
    level = lambda z: None if abs(z) < 1e-5 else 6 * np.log2(abs(z) / hr.LAM)  # noqa: E731
    lv = {t: level(z) for t, z in lam.items()}
    res["largest distance of 6 log2(|lambda| / Lambda) from an integer"] = float(max(abs(x - round(x)) for x in lv.values() if x is not None))
    res["largest imaginary part"] = float(max(abs(z.imag) for z in lam.values()))
    res["zeros by twist fields"] = {str(k): [sum(ntw(t) == k and x is None for t, x in lv.items()), sum(ntw(t) == k for t in lv)] for k in (0, 2, 4)}
    res["zeros with no allowed picture change"] = sum(lv[t] is None and r["pieces"][t] == 0 for t in lam)
    res["(twist fields, n): monomials"] = {str(k): v for k, v in sorted(Counter((ntw(t), None if x is None else round(x)) for t, x in lv.items()).items(), key=str)}
    size = np.array([abs(z) for z in lam.values() if abs(z) > 1e-5])
    res["|lambda|: min, quartiles, max"] = np.round(np.percentile(size, [0, 25, 50, 75, 100]), 5).tolist()
    print(json.dumps(res, indent=1))
    json.dump({"note": "E16B8B00F3E2 = wide:41:0:1. W = g_st sum C3 phi^3/sym + g_st^2 sqrt(alpha') sum lambda phi^4/sym, canonical fields at the rational point; field numbers in the order of plane_exchange_all.build (that of z4r_e16b.json). lambda: [fields, value]; C3: [fields, value]. Lambda = " + str(hr.LAM),
               "controls": res, "lambda": [[list(map(int, t)), round(z.real, 7) + 0.0] for t, z in sorted(lam.items())],
               "C3": [[list(map(int, t)), round(z.real, 8) + 0.0, round(z.imag, 8) + 0.0] for t, z in sorted(c3.items())]}, open(out, "w"), separators=(",", ":"))


if __name__ == "__main__":
    {"fields": fields, "quartic": raw, "controls": controls}[sys.argv[1]](*sys.argv[2:])
