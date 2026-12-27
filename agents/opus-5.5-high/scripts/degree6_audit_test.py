# ruff: noqa: E501
"""Permanent test of task degree6-audit (under a minute, only files of the repository). Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/degree6_audit_test.py

1. the residues that gave the false 695/179 are refused, true small rationals are accepted;   2. the closed-value routine gives no value for that amplitude and gives -2^(-5/6) for a good one;
3. hidden symmetry at degree 6: three different integrals add up to zero, and with the old value they do not;   4. the identities of every stored cubic and quartic of five contents."""

import json
from fractions import Fraction as Fr
from pathlib import Path

import coefficient_rule as cr
import coefficient_rule_mc as cm
import coefficient_rule_value as cv
import degree6_audit as da
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
FIX = json.loads((DATA / "degree6_audit_identity.json").read_text())


def pieces(a):
    return {tuple((tuple(q), Fr(x), Fr(y)) for q, x, y in k): complex(*w) for k, w in a["pieces"]}


def forms(a):
    return [(w, {q: x for q, x, _ in k if x}, {q: y for q, _, y in k if y}) for k, w in pieces(a).items()]


def integral(a, samples=1500000):
    old = cr.plane
    cr.plane = lambda *_: (pieces(a), 3, 1)
    try:
        v, e, _ = cm.run(None, None, 3, 20, samples // 20)
    finally:
        cr.plane = old
    return v / float(cr.lam()) ** 3, e / float(cr.lam()) ** 3


def main():
    bad = [(4, 7), (11, 13), (18, 19), (7, 31), (26, 37), (1, 43)]
    f, sure = cv.ratio(bad)
    assert f == Fr(695, 179) and not sure
    assert cv.ratio([*bad, (52, 61), (45, 67)])[0] != f
    for q in (Fr(-1, 2), Fr(1, 6), Fr(0), Fr(1)):
        assert cv.ratio([(q.numerator * pow(q.denominator, -1, p) % p, p) for p in cv.PRIMES]) == (q, True)
    a = FIX["amplitudes"]
    assert all(isinstance(cv.solve(forms(x), 3, {})[0], str) for x in a), "a value that is not certain was given"
    good = cv.solve(forms(FIX["closed value"]), 3, {})
    assert abs(abs(good[0]) - 2 ** (-5 / 6)) < 1e-9
    v = [integral(x) for x in a]
    s, e = sum(w * x[0] for w, x in zip(FIX["weights"], v, strict=True)), float(np.hypot.reduce([x[1] for x in v]))
    assert e < 0.01 and abs(s) < 5 * e, (s, e)
    k = int(np.argmin([abs(x[0]) for x in v]))
    wrong = abs(s - FIX["weights"][k] * v[k][0] + FIX["weights"][k] * 2.745470463266203)
    assert wrong > 100 * e
    r = da.stored(write=False)
    assert len(r) == 5 and all(x[f"degree {d}: largest violation"] < 2e-8 and x[f"degree {d}: identities"] > 300 for x in r for d in (3, 4))
    assert all(x[f"degree {d}: least violation after one sign change"] > 0.5 for x in r for d in (3, 4))
    print("ok: values", np.round(v, 4).tolist(), "sum", round(s, 4), "+-", round(e, 4), "| with the old value", round(wrong, 2))


if __name__ == "__main__":
    main()
