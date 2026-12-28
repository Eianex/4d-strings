# ruff: noqa: E501, E741
"""Directed test of task relations-7: fast functions again, slow ones from the stored files.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE"""

import json

import numpy as np
import relations7 as r7


def data(name):
    return json.loads((r7.DATA / name).read_text())


def main():
    assert r7.anomaly(100) == 100                                                # both identities from the weights of every field
    for T, n, l, N in ((3, 3, -1, 27), (3, 4, -1, 27), (3, 3, 1, 27), (9, 4, -1, 81), (2, 3, 0, 36), (4, 3, 0, 48)):
        got, count, safe = r7.scan(n, l, T, N)
        assert got <= set(r7.allowed(n, l, T)) and count >= safe
    dim5 = {"QQQL", "uude", "udd"}
    for n in range(1, 40):
        assert (not dim5 & set(r7.allowed(n, -1, 3))) == (n % 3 == 0)              # one light d
        assert (not dim5 & set(r7.allowed(n, 1, 3))) == (n % 3 != 0)               # light Q: the reverse
        for T in range(2, 30):
            for l in range(-4, 5):
                if n % T == 0 and (l + 2) % T and 2 * (l + 2) % T:
                    assert not r7.allowed(n, l, T)                               # families multiple of the order: always safe
    x = {"Q": 0, "Hu": 2, "Hd": 7}                                               # three families, class of L not uniform: Z_9, t = 3, one light d
    L, t = (4, 3, 5), 3
    assert (sum(L) - 3 * t - (3 + 2 - 1) * t) % 9 == 0 and (x["Hu"] + x["Hd"]) % 9 == 0
    assert [(3 * x["Q"] + a - t) % 9 == 0 for a in L] == [False, True, False]
    o = data("relations7_order9.json")
    assert o["contents"] == 205 and all(r["D"] != "every charge broken" for r in o["with D = 0 by charges"])
    assert {r["key"] for r in o["with D = 0 by charges"] if r["mu"] == "mu K"} == {"55", "847A0ABC2637", "36ABA3070535", "C14C91A0588D"}
    left = {r["key"]: r["short of masses"] for r in data("relations7_left.json")["rows"]}
    assert [k for k, v in left.items() if not v] == ["36ABA3070535"]
    i = data("relations7_index.json")
    assert not [r for r in i["rows"] if r["rule holds"] is False]
    f = data("relations7_fixed.json")
    assert {(r["key"], r["x"] != []) for r in f["rows"]} == {("FC476E787E1E", True)} and len(f["rows"]) == 3
    w = {"Q": 6, "u": 3, "d": 3, "L": 2, "e": 1, "W": 1.5, "8": 4}               # nu mod 3 with the hidden group broken
    nu = lambda s: -(14 + 2 * sum(w[a] for a in s)) % 3  # noqa: E731
    assert all(nu(s) == 1 for s in ("Q", "Le", "ud", "WW", "d")) and all(nu(s) == 0 for s in ("QdL", "LLde", "Wdee", "WWLd", "8Qe", "Lddu"))
    assert np.allclose([nu(s) - (1 + s.count("e") - s.count("L") + s.count("8")) % 3 for s in ("Q", "Le", "ud", "d", "QdL", "Wdee"[1:] , "8Qe")], 0)
    r, = data("relations7_56.json")["rows"]                                      # content 56: as many independent equations as unknowns, right isospin, three net right neutrinos
    assert r["rank"] == r["unknowns"] == 25 and r["characters"] == 23 and not r["short of masses"]
    g = {k: dict(map(tuple, v)) for k, v in r["charge h (u = 1)"].items()}
    net = lambda a, b: {x: n - g[b].get(-x, 0) for x, n in g[a].items() if n != g[b].get(-x, 0)}  # noqa: E731
    assert [net(k, k + " partner") for k in "Qude"] == [{0: 3}, {1: 3}, {-1: 3}, {-1: 3}]
    assert g["singlet"][1] - g["singlet"][-1] == 3 and net("L, Hd", "Hu, L partner") == {0: 3}   # H_d (+1) and H_u (-1) pair up
    assert all(z["rank"] == z["F"] == 32 for z in data("relations7_isolated.json")["rows"])
    print("relations7: all pass")


if __name__ == "__main__":
    main()
