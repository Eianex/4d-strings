# ruff: noqa: E501
r"""Algebraic route for the quartics with four twist fields (task twist-phase): the values of higher_couplings (computed with q[0] in picture 0 and the
other three as r[0], r[1] in pictures -1/2 and r[2] in picture -1) times the phase that was missing, e(kappa(a) + kappa(c)), the out-state phases of
the invariant form of twist_phase.Form. No integration. Then the gauge identity and the one-sign control.
Run: python FILE FIELDS.pkl OLD.json OUT.json   (OLD.json: data/higher_couplings_*.json or e16b_couplings.json, key "lambda": [fields, sign, n] or [fields, value])
"""

import json
import pickle
import sys

import higher_couplings_amplitude as h
import higher_couplings_run as hr
import numpy as np
import twist_phase as tp


def main(fields, old, out):
    d = pickle.load(open(fields, "rb"))
    amp = h.Amplitude(d)
    al, form = amp.al, tp.Form(amp)
    was, now = {}, {}
    for t, *v in json.load(open(old))["lambda"]:
        q = tuple(t)
        if not all(al.tw[i] for i in q):
            continue
        was[q] = v[0] if len(v) == 1 else 0.0 if v[1] is None else v[0] * hr.LAM * 2 ** (v[1] / 6)
        now[q] = 0.0
        if abs(was[q]) > 1e-6:
            r = list(q[1:])
            f = h.FourTwist(amp, (r[0], r[1], q[0], r[2]), 6.0)
            now[q] = was[q] * np.exp(2j * np.pi * float(form.kappa(f.kets["a"][0]) + form.kappa(f.kets["c"][0])))
    w = hr.Ward(amp, d["vec"])
    non = [q for q, z in now.items() if abs(z) > 1e-6]
    flips = []
    for q in non:
        x = dict(now)
        x[q] = -x[q]
        flips.append(float(w.violation(x)[0]))
    rec = {"note": "old values times e(kappa(a) + kappa(c)); no integration", "quartics with four twist fields": len(now), "non-zero": len(non),
           "Ward violation with the old signs (value, equations)": [float(v) for v in w.violation(was)],
           "Ward violation with the invariant form (value, equations)": [float(v) for v in w.violation(now)],
           "Ward violation after flipping each non-zero term: least, largest": [min(flips), max(flips)] if flips else None,
           "non-zero terms whose sign the gauge identity does not see": sum(f < 1e-6 for f in flips),
           "largest imaginary part": float(max((abs(complex(z).imag) for z in now.values()), default=0.0)),
           "lambda": [[list(q), float(np.round(complex(z).real, 5))] for q, z in sorted(now.items())]}
    json.dump(rec, open(out, "w"), indent=1, default=int)
    print(json.dumps({k: v for k, v in rec.items() if k != "lambda"}, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
