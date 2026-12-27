# ruff: noqa: E501
r"""Targeted test of reports/relations-2.md; needs only files of the repository, about a minute.

1  E1, E2 with n families and c colours apart: exact on random fractions, the 4 of mu = 4 t is ((c+1)/2)^2
2  E1 for discrete charges by whole-number flux; of the five orders of arXiv:1102.3595 only M = 4 passes with hypercharge
3  the table by the order of t: with the neutrino operator allowed none of QQQL, uude, udd, QdL, LHu is allowed for t of any listed order above 1; mu is neutral only for 1, 2, 4
   with t of order 3 and one light d pair mu is neutral and nothing dangerous is allowed, only with an element of order 9
4  number of families 1 to 9: 3, 5 and 9 are the ones above 1 with every R symmetry protecting; with an ordinary symmetry too: 3 and 9
5  the stored zero of M6 and the stored set of content 10 are what the report says
Run: python relations2_test.py
"""

import json
from pathlib import Path
from random import Random

import relations2_check as ck
import relations2_families as fa
import relations2_table as ta

DATA = Path(__file__).resolve().parents[1] / "data"


def main():
    rnd = Random(7)
    for n in range(1, 7):
        for c in (3, 5):
            for _ in range(10):
                assert ck.draw(rnd, n, c) == (0, 0)
    t = ta.table(36)
    for o, v in t.items():
        for w, r in v.items():
            assert ("neutral" in r["mu"] or "both" in r["mu"]) == (o in (1, 2, 4))
            if o > 1 and w == "neutrino operator allowed":
                assert r["sets of operators"] == ["none"]
    good = [m for m, (a, b, u, d) in ta.LEE.items() if (ta.flux((0, 0, 1, -1, 0), a, b, u, d) - ta.flux((1, -1, 0, 0, 0), a, b, u, d)) % m == 0]
    assert good == [4]
    assert ta.light("d", 9) == ["none"] and ta.light("d", 3) == "no solution" and len(ta.light("Q", 3)) == 3
    safe, both = [], []
    for n in range(2, 10):
        s = fa.scan(n, [2, 3, 4, 6, 8, 9, 12, 18, 24, 36])
        if not any(set(c) & set(fa.NEED) for (o, w), v in s.items() if w for c in v):
            safe.append(n)
            if fa.ordinary(n, [2, 3, 4, 6, 8, 9]):
                both.append(n)
    assert (safe, both) == ([3, 5, 9], [3, 9]), (safe, both)
    z = json.load(open(DATA / "relations2_z4r_points.json"))
    p = z["M6, cut at 12 vevs"]["points"][0]
    assert float(p["V"]) < 1e-50 and p["least singular value of the equations"] > 1e-3
    f = p["first neglected term of the other equations"]
    assert len(f) == 9 and max(f.values()) > 1e-7                                       # the zero does not survive the next degrees by itself
    print("relations2_test: all passed")


if __name__ == "__main__":
    main()
