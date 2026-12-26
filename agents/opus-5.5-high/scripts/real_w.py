# ruff: noqa: E501
r"""Exact cubic and quartic coefficients of W for any content of data/a2cubed_wide.json or data/wide2*.json (task real-w), with the controls of higher-couplings.

fields KEY OUT.pkl        field list of plane_exchange_all.build for the definition of KEY (as e16b_couplings.fields), allowed cubic and quartic monomials
quartic FIELDS.pkl RAW.pkl   every cubic and quartic: zero and two twist fields with higher_couplings_amplitude.Amplitude in several pictures and positions, four with twist_phase.Four
controls FIELDS.pkl RAW.pkl OUT.json [PUBLISHED.json]   spread, crossing, gauge (Ward) identity with every root generator, one-sign control, picture rule against the exact
                          zeros, and the comparison with a published table (data/e16b_couplings.json) when given
Run in agents/opus-5.5-high: PYTHONPATH=../../src;scripts python scripts/FILE ...
"""

import itertools
import json
import pickle
import sys
import tempfile
import time
from collections import Counter, defaultdict

import numpy as np
from e62f_set_rules import guard, memory


def fields(key, out):
    import a2cubed_rules as ru
    import allorders_labels as lb
    import higher_couplings_run as hr
    import plane_exchange_all as pa

    guard()
    m = lb.model(key)
    with tempfile.TemporaryDirectory() as d:
        fl = pa.build(lb.defs(m, d), 0, m["order"], m["torsion"])
    mo = fl.m
    rows = [(f.n, np.array(f.charge), np.array(f.odd), f.pr, f.ro, f.r, f.lab) for f in fl.f]
    vec = [(pl, pr) for g, pl, pr, r, lv, w in ru.states(mo, 1.0) if lv == 0]
    terms = {3: ru.cubic(fl), 4: hr.allowed(fl, 4)}
    with open(out, "wb") as h:
        pickle.dump({"key": key, "f": rows, "gram": fl.lat.gram, "nu": fl.lat.nu, "gr": mo.gr, "sig": mo.sig, "s": fl.s, "vec": vec, "d": mo.d, "terms": terms, "lev": [f.lev for f in fl.f]}, h)
    print(key, "fields", len(rows), "twisted", sum(f.n[0] % 2 for f in fl.f), "d", mo.d, "left levels", dict(Counter(f.lev for f in fl.f)), {k: len(v) for k, v in terms.items()},
          "by twist fields", {k: dict(Counter(sum(fl.f[i].n[0] % 2 for i in t) for t in v)) for k, v in terms.items()}, f"{memory():.0f} MB", flush=True)


def load(path):
    """(amplitude without the states with a left oscillator, data with the terms renumbered, {old index: new}, old indices of the oscillator states)."""
    import higher_couplings_amplitude as h

    with open(path, "rb") as f:
        d = pickle.load(f)
    g = np.array(d["gram"]) / 432**2
    lev = [1 - 0.25 - float(np.array(f[1]) @ g @ np.array(f[1])) / 2 if f[0][0] % 2 else 0.0 for f in d["f"]]
    osc = {i for i, x in enumerate(lev) if x > 0.4} | {i for i, x in enumerate(d["lev"]) if x and not d["f"][i][0][0] % 2}
    keep = [i for i in range(len(d["f"])) if i not in osc]
    new = {i: k for k, i in enumerate(keep)}
    sub = {**d, "f": [d["f"][i] for i in keep], "terms": {n: [tuple(new[i] for i in t) for t in v if not osc & set(t)] for n, v in d["terms"].items()}}
    return h.Amplitude(sub), sub, new, osc


def quartic(path, out):
    import mpmath as mp
    import twist_phase as tp

    guard()
    mp.mp.dps = 30
    amp, d, new, osc = load(path)
    al, form = amp.al, tp.Form(amp)
    print("fields", len(al.fields), "oscillator states left out", len(osc), "lattice rank", al.rank, "det", al.det, "reversed directions (left, right)", al.nodd, "form check", form.check(), flush=True)
    t0 = time.time()
    c3 = {t: complex(amp.cubic(t)) for t in d["terms"][3]}
    s = mp.mpf("1e-10")
    val, pieces, cross, ratio = {}, {}, 0.0, 0.0
    for n, q in enumerate(d["terms"][4]):
        tw, ev = [i for i in q if al.tw[i]], [i for i in q if not al.tw[i]]
        if len(tw) == 4:
            perms = sorted(set(itertools.permutations(q)))
            short = [p for p in perms if p[:2] == tuple(sorted(p[:2])) and p[3] == min(set(q) - {p[2]} if len(set(q)) > 1 else q)]
            v = []
            for a, b, c, e in short[:2]:
                for cut in (14.0, 18.0, 22.0):
                    f = tp.Four(form, (a, b, c, e), cut)
                    if not f.ok:
                        break
                    z, err = f.integral()
                    if err < 1e-5:
                        break
                if not f.ok:
                    v.append(0j)
                    continue
                cross = max(cross, err)
                cr = tp.crossing(f)
                if cr is not None and abs(z) > 1e-6:
                    ratio = max(ratio, max(np.abs(x - 1).max() for x in cr))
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
        if not n % 200:
            print(n, len(d["terms"][4]), f"{time.time() - t0:.0f} s crossing {cross:.1e} {memory():.0f} MB", flush=True)
            with open(out, "wb") as h:
                pickle.dump({"c3": c3, "val": val, "pieces": pieces, "cross": cross, "ratio": ratio}, h)
    with open(out, "wb") as h:
        pickle.dump({"c3": c3, "val": val, "pieces": pieces, "cross": cross, "ratio": ratio, "seconds": time.time() - t0}, h)
    print("seconds", round(time.time() - t0, 1), "worst crossing mismatch with four twist fields", cross, "channel ratio - 1", ratio, flush=True)


def controls(path, rawp, out, published=None):
    import e16b_couplings_zeros as ez
    import higher_couplings_run as hr

    guard()
    amp, d, new, osc = load(path)
    with open(rawp, "rb") as h:
        r = pickle.load(h)
    al = amp.al
    ntw = lambda t: sum(al.tw[i] for i in t)  # noqa: E731
    spread = defaultdict(float)
    for q, v in r["val"].items():
        spread[ntw(q)] = max(spread[ntw(q)], max(abs(x - v[0]) for x in v))
    lam = {q: v[0] / 2 / np.pi for q, v in r["val"].items()}
    c3 = r["c3"]
    w = hr.Ward(amp, d["vec"])
    old = {k: i for i, k in new.items()}
    res = {"key": d["key"], "fields": len(d["lev"]), "fields without left oscillator": len(al.fields), "oscillator states (numbers)": sorted(osc), "twisted fields": int(sum(al.tw)), "lattice (rank, det)": [al.rank, al.det],
           "reversed directions (left, right)": list(map(int, al.nodd)), "cubics": len(c3), "non-zero cubics": sum(abs(z) > 1e-9 for z in c3.values()), "quartics": len(lam),
           "cubic and quartic monomials with an oscillator state (not computed)": [sum(bool(osc & set(t)) for t in pickle.load(open(path, "rb"))["terms"][k]) for k in (3, 4)],
           "spread over pictures, positions and directions, by twist fields": {str(k): float(v) for k, v in sorted(spread.items())},
           "crossing mismatch, four twist fields": float(r["cross"]), "largest |ratio of channels - 1|": float(r["ratio"]), "gauge generators": len(w.gen)}
    # gauge equations that would need a coefficient of an oscillator state are left out: the generator can map a field to one
    res["Ward violation cubic (value, equations)"] = list(map(float, w.violation(c3)))
    res["Ward violation quartic (value, equations)"] = list(map(float, w.violation(lam)))
    for k in (0, 2, 4):
        res[f"Ward violation quartic, only terms with {k} twist fields"] = list(map(float, w.violation({q: z for q, z in lam.items() if ntw(q) == k})))
    non = [q for q, z in lam.items() if abs(z) > 1e-5 and any(j in q for g in w.gen for j, _ in g)]
    flips = [w.violation({**lam, q: -lam[q]})[0] for q in non[:: max(1, len(non) // 30)]]
    res["Ward violation after flipping one non-zero quartic (least, largest; sample)"] = [float(min(flips)), float(max(flips))] if flips else None
    four = [q for q, z in lam.items() if ntw(q) == 4 and abs(z) > 1e-5]
    res["non-zero quartics with four twist fields"] = len(four)
    if four:
        fl4 = [w.violation({**lam, q: -lam[q]})[0] for q in four]
        res["Ward violation after flipping each non-zero four-twist quartic: least, largest"] = [float(min(fl4)), float(max(fl4))]
    level = lambda z: None if abs(z) < 1e-5 else 6 * np.log2(abs(z) / hr.LAM)  # noqa: E731
    lv = {t: level(z) for t, z in lam.items()}
    res["largest distance of 6 log2(|lambda| / Lambda) from an integer (j = 0 or -1)"] = float(max(min(abs(x - round(x)), abs(x + 6 * np.log2(3) - round(x + 6 * np.log2(3)))) for x in lv.values() if x is not None))
    res["largest imaginary part"] = float(max(abs(z.imag) for z in lam.values()))
    res["zeros by twist fields (zero, all)"] = {str(k): [sum(ntw(t) == k and x is None for t, x in lv.items()), sum(ntw(t) == k for t in lv)] for k in (0, 2, 4)}
    cl, stat = ez.Closure(amp), Counter()
    for t, x in lv.items():
        if ntw(t) <= 2:
            stat["rule: zero" if cl.zero(tuple(sorted(t))) else "rule: not zero", "exact zero" if x is None else "exact non-zero"] += 1
    res["picture rule against the exact quartics with zero or two twist fields"] = {" / ".join(k): v for k, v in sorted(stat.items())}
    size = np.array([abs(z) for z in lam.values() if abs(z) > 1e-5])
    res["|lambda|: min, quartiles, max"] = np.round(np.percentile(size, [0, 25, 50, 75, 100]), 5).tolist()
    if published:
        pub = json.load(open(published, encoding="utf8"))
        pl = {tuple(t): z for t, z in pub["lambda"]}
        pc = {tuple(t): complex(a, b) for t, a, b in pub["C3"]}
        f0 = pickle.load(open(path, "rb"))["f"]
        four_ = lambda t: sum(f0[i][0][0] % 2 for i in t) == 4  # noqa: E731
        mine = {tuple(sorted(old[i] for i in t)): z for t, z in lam.items()}
        minec = {tuple(sorted(old[i] for i in t)): z for t, z in c3.items()}
        res["published table"] = {"file": published, "quartics there, here, common": [len(pl), len(mine), len(set(pl) & set(mine))], "cubics there, here, common": [len(pc), len(minec), len(set(pc) & set(minec))],
                                  "largest |difference|, cubics": float(max(abs(minec[t] - pc[t]) for t in pc if t in minec)),
                                  "largest |difference|, quartics with 0 or 2 twist fields": float(max(abs(mine[t] - pl[t]) for t in pl if t in mine and not four_(t))),
                                  "largest difference of moduli, quartics with four twist fields": float(max((abs(abs(mine[t]) - abs(pl[t])) for t in pl if t in mine and four_(t)), default=0)),
                                  "four-twist non-zero: equal sign, opposite sign": [sum(1 for t in pl if t in mine and abs(pl[t]) > 1e-5 and four_(t) and abs(mine[t] - pl[t]) < 1e-4), sum(1 for t in pl if t in mine and abs(pl[t]) > 1e-5 and four_(t) and abs(mine[t] + pl[t]) < 1e-4)]}
    print(json.dumps(res, indent=1), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as h:
        json.dump({"note": f"{d['key']}: W = g sum C3 phi^3/sym + g^2 sqrt(alpha') sum lambda phi^4/sym, canonical fields at the rational point; field numbers in the order of plane_exchange_all.build for this definition (states with a left oscillator included in the numbering, their terms not computed). Lambda = {hr.LAM}",
                   "controls": res, "lambda": [[[old[i] for i in t], round(z.real, 8) + 0.0] for t, z in sorted(lam.items())], "C3": [[[old[i] for i in t], round(z.real, 9) + 0.0, round(z.imag, 9) + 0.0] for t, z in sorted(c3.items())]}, h, separators=(",", ":"))


if __name__ == "__main__":
    {"fields": fields, "quartic": quartic, "controls": controls}[sys.argv[1]](*sys.argv[2:])
