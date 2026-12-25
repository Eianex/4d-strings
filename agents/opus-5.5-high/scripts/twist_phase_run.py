# ruff: noqa: E501
r"""Controls of the fixed twist-field phase (task twist-phase).

susy  FIELDS.pkl                 every quartic with two twist fields, twist fields as bosons against twist fields as fermions
four  FIELDS.pkl OUT.json [all | OLD.json]  every quartic with four twist fields: assignments of pictures, crossing with ratio 1,
                                 gauge identity, one-sign control ("all": the 24 assignments of every non-zero monomial; OLD.json of
                                 higher_couplings_run.py: its zeros get one assignment, five non-zero monomials four, the rest two)
five  FIELDS.pkl OUT.json ASSIGNMENT...   terms with four twist fields and one untwisted field; ASSIGNMENT = "a,b,c,d|E|pc,pd|pe":
                                 twist fields a, b in picture -1/2, c, d in pictures pc, pd, E in picture pe; mu = I / (2 pi)^2,
                                 direct integral (if every corner converges) and analytically continued integral, two grids
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE susy|four|five ...
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter

import mpmath as mp
import numpy as np


def load(path):
    import higher_couplings_amplitude as h
    import twist_phase as tp

    d = pickle.load(open(path, "rb"))
    amp = h.Amplitude(d)
    form = tp.Form(amp)
    print("lattice (rank, det)", amp.al.rank, amp.al.det, "reversed (left, right)", amp.al.nodd, "form check (differences, path dependences)", form.check(), flush=True)
    return d, amp, form


def susy(path):
    mp.mp.dps = 30
    d, amp, form = load(path)
    al = amp.al
    s = mp.mpf("1e-10") * 7 / 10
    res, worst = Counter(), 0.0
    for q in d["terms"][4]:
        tw = [i for i in q if al.tw[i]]
        ev = [i for i in q if not al.tw[i]]
        if len(tw) != 2:
            continue
        zf = complex(amp.quartic((*tw, *ev), s, s)[0])
        done = False
        for (a, b), (x, y), z in itertools.product(((tw[0], tw[1]), (tw[1], tw[0])), ((ev[0], ev[1]), (ev[1], ev[0])), ("out", "ket")):
            zb = form.boson_quartic(a, b, x, y, s, s, z)[0]
            if zb is None:
                res["assignments with an excited twist field (not computed)"] += 1
                continue
            done = True
            worst = max(worst, abs(complex(zb) - zf))
            res["assignments compared"] += 1
        res["monomials compared" if done else "monomials with no assignment without excited twist field"] += 1
        res["of them non-zero"] += done and abs(zf) > 1e-6
    print(json.dumps({"two twist fields, bosons against fermions": dict(res), "largest difference of I": worst}, indent=1))


def four(path, out, mode=""):
    import higher_couplings_run as hr
    import twist_phase as tp

    d, amp, form = load(path)
    al = amp.al
    t0 = time.time()
    lam, spread, cross, ratio, nass = {}, 0.0, 0.0, 0.0, 0
    todo = [q for q in d["terms"][4] if all(al.tw[i] for i in q)]
    old, nfull = {}, 0
    if mode.endswith(".json"):
        old = {tuple(t): n is None for t, _, n in json.load(open(mode))["lambda"]}
    for n, q in enumerate(todo):
        v = []
        perms = sorted(set(itertools.permutations(q)))
        short = [p for p in perms if p[:2] == tuple(sorted(p[:2])) and p[3] == min(set(q) - {p[2]} if len(set(q)) > 1 else q)]
        if q in old:                                           # mode = an earlier JSON: its zeros get one assignment, the first `full` non-zero ones four, the rest two
            short = short[:1] if old[q] else short[: 4 if nfull < 5 else 2]
            nfull += not old[q]
        for stage in (short, perms):
            for a, b, c, e in stage:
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
                v.append(complex(z * f.weight) / 2 / np.pi)
                nass += 1
            if mode != "all" or abs(v[0]) < 1e-6:
                break
        spread = max(spread, max(abs(x - v[0]) for x in v))
        lam[q] = v[0]
        if not n % 10 or abs(v[0]) > 1e-6:
            print(n, len(todo), q, np.round(v[0], 5), f"{time.time() - t0:.0f} s spread {spread:.1e} crossing {cross:.1e} ratio-1 {ratio:.1e}", flush=True)
    w = hr.Ward(amp, d["vec"])
    non = [q for q, z in lam.items() if abs(z) > 1e-5]
    res = {"quartics with four twist fields": len(lam), "non-zero": len(non), "assignments computed": nass,
           "spread over assignments of pictures and fermions": float(spread), "crossing mismatch (shape)": float(cross),
           "largest |ratio of channels - 1| on non-zero terms": float(ratio), "largest imaginary part": float(max(abs(z.imag) for z in lam.values())),
           "gauge generators": len(w.gen), "Ward violation (value, equations)": list(map(float, w.violation(lam)))}
    flips = []
    for q in non:
        b = dict(lam)
        b[q] = -b[q]
        flips.append(w.violation(b)[0])
    if flips:
        res["Ward violation after flipping each non-zero term: least, largest"] = [float(min(flips)), float(max(flips))]
    res["values"] = sorted(Counter(round(z.real, 4) + 0.0 for z in lam.values()).items())
    res["seconds"] = round(time.time() - t0)
    print(json.dumps(res, indent=1))
    json.dump({"note": "Quartic coefficients of W with four twist fields, phases fixed by twist_phase.Form (no phase measured on the amplitude). lambda: [fields, value].",
               "controls": res, "lambda": [[list(map(int, q)), round(z.real, 7) + 0.0] for q, z in sorted(lam.items())]}, open(out, "w"), separators=(",", ":"))


def five(path, out, *cases):
    import twist_phase_five as tf

    d, amp, form = load(path)
    rec = []
    grids = ((12, 8, 6), (16, 12, 8))
    if cases and cases[0] == "coarse":                        # first argument "coarse": only the first grid
        grids, cases = grids[:1], cases[1:]
    for case in cases:
        ids, e, pics, pe = (tuple(int(x) for x in y.split(",")) for y in case.split("|"))
        e, pe = e[0], pe[0]
        t0 = time.time()
        row = {"twist fields (-1/2, -1/2, c, d)": ids, "E": e, "pictures of c, d": pics, "picture of E": pe, "pieces": 0}
        for grid in grids:
            direct, cont, conv, diag = 0, 0, 9.0, []
            for n, v, w in amp.terms(e, pe, 0, True):
                k = 0
                while True:
                    f = tf.Five(form, ids, (n, v), pics, 12.0, k)
                    k += 1
                    if not f.ok:
                        break
                    assert not f.excited, "excited twist field: not implemented"
                    z, c = f.integral(*grid)
                    zc, dg = tf.continued(f, *grid)
                    conv = min(conv, c)
                    direct += complex(w) * f.weight * z
                    cont += complex(w) * f.weight * zc
                    diag.append(dg)
                    row["pieces"] += grid == (12, 8, 6)
            key = "grid " + " ".join(map(str, grid))
            mis = max((x.get("misfit", 0.0) for x in diag), default=0.0)
            pole = max((x.get("pole / scale", 0.0) for x in diag), default=0.0)
            row[key] = {"mu direct": [float((direct / (2 * np.pi) ** 2).real), float((direct / (2 * np.pi) ** 2).imag)],
                        "mu continued": [float((cont / (2 * np.pi) ** 2).real), float((cont / (2 * np.pi) ** 2).imag)],
                        "least exponent margin at the twist points": conv, "worst misfit of the series": mis, "dropped pole / scale": pole,
                        "leading powers p0": [x.get("p0") for x in diag]}
            print(case, key, json.dumps(row[key]), f"{time.time() - t0:.0f} s", flush=True)
        rec.append(row)
        json.dump({"note": "d^5 W / (g_st^3 alpha') for terms with four twist fields and one untwisted field, E16B8B00F3E2; direct integral is only valid if every corner converges (see the report).", "cases": rec},
                  open(out, "w"), indent=1, default=int)


if __name__ == "__main__":
    {"susy": susy, "four": four, "five": five}[sys.argv[1]](*sys.argv[2:])
