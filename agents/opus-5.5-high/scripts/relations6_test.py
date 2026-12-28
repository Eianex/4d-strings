# ruff: noqa: E501, E741
"""Directed test of task relations-6: fast functions again, slow ones from the stored files.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE"""

import json
from fractions import Fraction as Fr

import numpy as np
import relations6 as r6
from relations6_model import anomalies, discrete, rule
from triangle import string_mass


def data(name):
    return json.loads((r6.DATA / name).read_text())


def main():
    assert r6.check(300, seed=7) == 300                                          # charge identity, other draws than the script
    assert [r6.classes(Fr(k, 3)) for k in (5, 8, 11, 17, 29)] == [(m, y) for m, y in ((1, 4), (Fr(5, 2), Fr(11, 2)), (4, 7), (7, 10), (13, 16))], [r6.classes(Fr(k, 3)) for k in (5, 8, 11, 17, 29)]
    d = data("relations6.json")
    for r in d["alpha_3"]:                                                       # reserved number, and that need() vanishes there
        a = r["alpha_3 for ln J = 0, +e, -e"][0]
        assert abs(r6.need(r["m_S"], string_mass(r["x"]), a3=a)) < 0.05
        assert 0.118 < a < 0.137
    e = float(np.hypot(*r6.error()))
    assert abs(e - 4.8) < 0.1
    for ms, x, k, _ in d["nu of the forces (m_S, x, nu, error)"]["5/3"]:
        if ms < 2e4:
            assert abs(k - r6.need(ms, string_mass(x), kahler=True) / np.log(string_mass(x) / ms)) < 0.006 and 1 < k < 1.3
    safe = {n: discrete(n) for n in range(1, 7)}
    assert {n: (r["safe"], r["solutions"]) for n, r in safe.items()} == {1: (0, 174), 2: (48, 270), 3: (432, 432), 4: (96, 270), 5: (0, 174), 6: (648, 648)}
    for n in (3, 6):                                                             # hand proof: n QQQL = (2 n + 1) t is never n t when 3 divides n and t has order 3
        assert all((2 * n + 1) * t % (3 * t) for t in (1, 2, 3))
    for l, v in rule().items():                                                  # free of both for every solution: 3 | n if l = 0, -1 mod 3; 3 does not divide n if l = 1
        assert all((not bad) == ((n % 3 == 0) == (l != "1")) for n, bad in v.items()), (l, v)
    m = data("relations6_model.json")["model"]
    A = anomalies([(k, Fr(x), s) for k, x, s in m["fields"]])
    assert A[:4] == [33, 33, 55, 0]
    k = Fr(3, 2)
    assert anomalies([("d", k, 1), ("d", k, -1), ("d", -k, 1), ("d", -k, -1)]) == [0] * 6
    s = data("relations6_k17.json")
    assert s["choices"] == 38 and max(s["largest violation: relation, weak - colour"]) < 1e-12 and s["A3 between"][0] > 0.5
    assert data("relations6_patterns.json")["patterns that break nu = 1 mod 3"] == 0
    v = data("relations6_vacua.json")
    for r in v["rows"]:                                                          # J from the stored logarithms of the pair masses, by hand
        if "sums of ln(M_s/m)" in r:
            w = {"Q": 1, "u": 0, "d": 1, "e": -1, "L": -1, "W": -1}
            assert abs(sum(w[p] * z for p, z in r["sums of ln(M_s/m)"].items()) + r["ln det Ye/det Yd"] - r["ln J"]) < 0.5, r
    z = next(r for r in data("relations5_joint.json")["runs"] if r["N"] == 8 and r["factor"] == 5)["solutions"]["QQQLO"]   # one sign of every charge, Z_8: equal only modulo 8
    big = sum({"Q": 1, "d": 1, "L": -1, "O": 4}[p] * v for p, v in z["signed charges of the extra masses"])
    gap = big - sum(z["signed charges of the lepton masses"]) + sum(z["down"])
    assert (big, gap) == (24, 24) and gap % 8 == 0
    o = data("relations6_order9.json")
    assert o["patterns that break k = 1 mod 3"] == 0
    print("relations6: all pass;", o["contents scanned"], "contents scanned, order 9 patterns:", len(o["patterns of order 9"]))


if __name__ == "__main__":
    main()
