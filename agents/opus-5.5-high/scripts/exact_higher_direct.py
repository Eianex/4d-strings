# ruff: noqa: E501
r"""Direct integration of the non-zero four-twist quartics of a content against the algebraic route (task exact-higher).

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE FIELDS.pkl ALGEBRAIC.json OUT.json SECONDS [assignments per monomial]
ALGEBRAIC.json is data/twist_phase_2.json (values of twist_phase_old.py). One line per monomial is appended to OUT.json.
"""

import itertools
import json
import sys
import time

import numpy as np
import twist_phase as tp
import twist_phase_run as tr


def main(path, alg, out, seconds, per=1):
    d, amp, form = tr.load(path)
    want = {tuple(q): v for q, v in json.load(open(alg))["lambda"] if abs(v) > 1e-6}
    t0, rec = time.time(), []
    for q, v in sorted(want.items()):
        if time.time() - t0 > float(seconds):
            break
        perms = sorted(set(itertools.permutations(q)))
        row = {"fields": q, "algebraic": v, "direct": [], "assignments": []}
        for a, b, c, e in perms[:: max(1, len(perms) // int(per))][: int(per)]:
            for cut in (14.0, 18.0, 22.0):
                f = tp.Four(form, (a, b, c, e), cut)
                if not f.ok:
                    break
                z, err = f.integral()
                if err < 1e-5:
                    break
            if not f.ok:
                continue
            cr = tp.crossing(f)
            row["direct"].append(float((complex(z * f.weight) / 2 / np.pi).real))
            row["assignments"].append([a, b, c, e, float(err), float(max(np.abs(x - 1).max() for x in cr))])
        rec.append(row)
        print(q, v, row["direct"], [x[4:] for x in row["assignments"]], f"{time.time() - t0:.0f} s", flush=True)
        json.dump({"note": "Content 2, non-zero quartics with four twist fields: direct integration (twist_phase.Four) against the algebraic route. assignments: fields in pictures (-1/2, -1/2, 0, -1), crossing mismatch, |channel ratio - 1|.",
                   "rows": rec}, open(out, "w"), indent=1)
    done = [r for r in rec if r["direct"]]
    worst = max((abs(x - r["algebraic"]) / abs(r["algebraic"]) for r in done for x in r["direct"]), default=None)
    print("monomials with a direct value", len(done), "of", len(want), "largest relative difference", worst)


if __name__ == "__main__":
    main(*sys.argv[1:])
