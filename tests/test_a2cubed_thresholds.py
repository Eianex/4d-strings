"""Stored thresholds of the a2cubed models against the closed formula with exact constants."""

import json
from math import log
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "agents/opus-5.5-high/data/a2cubed_thresholds.json"
C, Y0 = 0.0680012223, -8.6144822614
TERMS = ((2 / 3, 2 * log(2)), (5 / 6, 2 * log(5)), (1 / 2, log(3)), (1 / 3, 2 / 3 * log(2)))


def test_formula_and_counting_rule():
    d = json.loads(DATA.read_text(encoding="utf8"))
    for name in ("content 28:0:0:0", "content 2:0:1:0", "content 7:0:1:0"):
        r = d["partition function"][name]
        s = next(x for x in d["polar data"] if x["model"] == name)
        n = s["n (2/3, 5/6, 1/2, 1/3)"]
        v, chi = r["vectors, chirals"]
        assert chi == 3 * v + 194 - round(9 * n[0] + 24 * n[1] + 4 * n[2] + n[3])
        for b, k, want, beta, p in zip(
            r["b"], r["level"], r["Delta/k"], s["beta"], s["P (2/3, 5/6, 1/2, 1/3)"], strict=True
        ):
            x = C * b + log(2) / 3 * beta + Y0 * k
            x -= sum(c * (pp - h * k / 2 * nn) for (h, c), pp, nn in zip(TERMS, p, n, strict=True))
            assert abs(x / k - want) < 1e-7
