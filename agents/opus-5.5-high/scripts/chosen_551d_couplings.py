# ruff: noqa: E501
"""Exact cubic and quartic coefficients of W for 551D40AD725A (task 551d-chosen).

The programs of higher-couplings (zero and two twist fields, as b565_top_rule_couplings.quartic) and of twist-phase (four twist fields, phases fixed by
twist_phase.Form, as twist_phase_run.four). This content has no state with a left oscillator, so no term is left out. Controls: spread over pictures
and positions, gauge (Ward) identity with every root generator, one sign changed. Output in the format of data/b565_top_rule_quartic.json.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE fields OUT.pkl | python FILE quartic FIELDS.pkl OUT.json
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter
from pathlib import Path

import b565_top_rule_couplings as bc
import numpy as np

KEY = bc.KEY = "551D40AD725A"


def quartic(path, out):
    import higher_couplings_amplitude as h
    import higher_couplings_run as hr
    import mpmath as mp
    import twist_phase as tp

    mp.mp.dps = 30
    with open(path, "rb") as f:
        d = pickle.load(f)
    g = np.array(d["gram"]) / 432**2
    lev = [1 - 0.25 - float(np.array(f[1]) @ g @ np.array(f[1])) / 2 if f[0][0] % 2 else 0.0 for f in d["f"]]
    assert max(lev) < 0.4, "a state with a left oscillator: use b565_top_rule_couplings.quartic"
    amp = h.Amplitude(d)
    al, form = amp.al, tp.Form(amp)
    print("N-odd directions, left and right", al.nodd, "determinant", al.det, "form check", form.check(), flush=True)
    t0 = time.time()
    c3 = {t: complex(amp.cubic(t)) for t in d["terms"][3]}
    s = mp.mpf("1e-10")
    lam, spread, spread4, cross, ratio = {}, 0.0, 0.0, 0.0, 0.0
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
                v.append(complex(z * f.weight) / 2 / np.pi)
            spread4 = max(spread4, max(abs(x - v[0]) for x in v))
            lam[q] = v[0]
            print(n, q, "four twist fields", np.round(v, 5), f"{time.time() - t0:.0f} s", flush=True)
            continue
        assert len(tw) in (0, 2)
        orders = [(*tw, *ev), (tw[1], tw[0], ev[1], ev[0])] if tw else [q, (q[1], q[2], q[3], q[0]), (q[3], q[1], q[0], q[2]), (q[2], q[0], q[1], q[3])]
        v = [complex(amp.quartic(o, s, y)[0]) for o in orders for y in (s * 7 / 10, -3 * s)]
        spread = max(spread, max(abs(x - v[0]) for x in v))
        lam[q] = v[0] / 2 / np.pi
        if n % 50 == 0:
            print(n, len(d["terms"][4]), round(time.time() - t0), "s, spread", spread, flush=True)
    w = hr.Ward(amp, d["vec"])
    res = {"cubic terms": len(c3), "quartic terms": len(lam), "non-zero quartics": sum(abs(z) > 1e-5 for z in lam.values()), "by twist fields (number, non-zero)": sorted(Counter((sum(al.tw[i] for i in t), bool(abs(z) > 1e-5)) for t, z in lam.items()).items()),
           "spread over pictures and positions, zero and two twist fields": float(spread), "spread over assignments, four twist fields": float(spread4), "crossing mismatch": float(cross), "largest |ratio of channels - 1|": float(ratio),
           "largest imaginary part": float(max(abs(z.imag) for z in lam.values())), "gauge generators": len(w.gen), "Ward violation cubic (value, equations)": list(map(float, w.violation(c3))), "Ward violation quartic (value, equations)": list(map(float, w.violation(lam)))}
    non = [q for q, z in lam.items() if abs(z) > 1e-5 and any(j in q for r in w.gen for j, _ in r)]
    flips = [w.violation({**lam, q: -lam[q]})[0] for q in non[:: max(1, len(non) // 40)]]
    res["Ward violation after flipping one non-zero quartic (least, largest; sample)"] = [float(min(flips)), float(max(flips))] if flips else None
    res["sizes of non-zero quartics: min, quartiles, max"] = np.percentile([abs(z) for z in lam.values() if abs(z) > 1e-5], [0, 25, 50, 75, 100]).round(4).tolist()
    res["seconds"] = round(time.time() - t0)
    print(json.dumps(res, indent=1), flush=True)
    num, nu = d["number"], np.array(d["nu"])
    back = lambda t: [int(num[i]) for i in t]  # noqa: E731
    real = lambda z: 0.0 if abs(z) < 1e-5 else round(hr.phase(z) * abs(z), 8)  # noqa: E731
    Path(out).write_text(json.dumps({"note": "Cubic and quartic coefficients of W and gauge generators [charge of the root, [[to, from, re, im]]] of 551D40AD725A (higher_couplings, twist_phase), field numbers of a2cubed_551D40AD725A_fields.json: [fields, lambda], W4 = g_st^2 sqrt(alpha') sum lambda phi^4 / symmetry. No oscillator states, so nothing unknown.",
        "controls": res, "Lambda": hr.LAM, "lambda": [[back(t), real(lam[t])] for t in sorted(lam)],
        "generators": [[(432 * (v[:22] + v[:22] @ nu) / 2).round().astype(int).tolist(), [[int(num[j]), int(num[i]), round(complex(z).real, 12), round(complex(z).imag, 12)] for (j, i), z in r.items()]] for v, r in zip(bc.roots_of(d, al), w.gen, strict=True)],
        "unknown": [], "C3": [[back(t), real(z)] for t, z in c3.items()], "C3 oscillator": []}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    {"fields": bc.fields, "quartic": quartic}[sys.argv[1]](*sys.argv[2:])
