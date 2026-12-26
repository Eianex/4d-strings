# ruff: noqa: E501
r"""Zeros of the terms X S^k of E16B8B00F3E2 with exactly four twist fields, by the level-sum rule of twist_phase_zeros.py (task twist-phase).

Input: FIELDS.pkl (e16b_couplings.py fields), TERMS.pkl = {gamma: {"S", "X", "terms": [(x, vevs, twist fields)]}} (every term up to ten vevs, from the
tables of z4r_e16b_count.Terms), the zeros of e16b_couplings_zeros.json (zero and two twist fields) to merge, and extra zeros found by integration.
Output: a JSON in the format of e16b_couplings_zeros.json for e16b_couplings_count.py.
Run: python FILE FIELDS.pkl TERMS.pkl OLD_ZEROS.json OUT.json MAXVEVS SECONDS [EXTRA.json]
"""

import json
import pickle
import sys
import time
from collections import Counter


def main(fields, terms, old, out, most="6", seconds="1500", extra=""):
    import higher_couplings_amplitude as h
    import twist_phase as tp
    import twist_phase_zeros as tz

    amp = h.Amplitude(pickle.load(open(fields, "rb")))
    lev = tz.Levels(tp.Form(amp), cut=10.0, most=60)
    tab = pickle.load(open(terms, "rb"))
    prev = {g["gamma"]: g for g in json.load(open(old))["gammas"]}
    more = {tuple(sorted(t)) for t in json.load(open(extra))["zeros"]} if extra else set()
    t0, rec, known = time.time(), [], {}
    for gi, g in sorted(tab.items()):
        stat, zeros = Counter(), [list(z) for z in prev[gi]["zeros"]]
        todo = sorted((t for t in g["terms"] if t[2] == 4), key=lambda t: len(t[1]))
        for x, vevs, _ in todo:
            key = tuple(sorted([x, *vevs]))
            k = len(vevs)
            if key in more:
                stat[k, "zero by integration"] += 1
                zeros.append([x, list(vevs)])
                continue
            if k > int(most) or (key not in known and time.time() - t0 > float(seconds)):
                stat[k, "not tried"] += 1
                continue
            if key not in known:
                known[key] = lev.zero(key)
            z = known[key]
            stat[k, "zero, no piece closes" if tz.closes(z) else "zero, level sums" if z[0] else "not zero by this rule"] += 1
            if z[0]:
                zeros.append([x, list(vevs)])
            print(gi, key, z, f"{time.time() - t0:.0f} s", flush=True)
        print("gamma", gi, "| four twist fields, (vevs, result): terms", sorted(stat.items()), flush=True)
        rec.append({"gamma": gi, "S": g["S"], "X": g["X"], "zeros": zeros, "four twist fields": [[*k, v] for k, v in sorted(stat.items())]})
        json.dump({"note": "zeros: [X, vevs] monomials that vanish: picture rule for zero and two twist fields (e16b_couplings_zeros.py), level sums and integration for four (twist_phase). Lower bound.",
                   "K": 10, "gammas": rec}, open(out, "w"), separators=(",", ":"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
