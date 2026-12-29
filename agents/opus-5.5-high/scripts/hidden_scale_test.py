# ruff: noqa: E501, E741
r"""Directed checks of the task hidden-scale (seconds), and the subgroups that one added shift of order 2 or 3 can leave of the hidden E6.   Run: python FILE [KAC.json]"""
import itertools
import json
import sys
from math import log10

import networkx as nx
from hidden_condense_min import single
from hidden_scale_window import gravitino, miss, ms, strings

MARK = {0: 1, 1: 2, 2: 3, 3: 2, 4: 1, 5: 2, 6: 1}                         # extended E6: node 6 is the affine one
LINK = [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5), (5, 6)]
COX = {"A1": 2, "A2": 3, "A3": 4, "A4": 5, "A5": 6, "D4": 6, "D5": 8, "E6": 12}


def left(n):
    """Subalgebras of E6 fixed by an inner element of order n (Kac): sum of marks x labels = n, nodes with label 0 stay."""
    out = set()
    for s in itertools.product(range(n + 1), repeat=7):
        if sum(MARK[i] * s[i] for i in range(7)) != n:
            continue
        G = nx.Graph(LINK).subgraph([i for i in range(7) if not s[i]])
        t = []
        for c in nx.connected_components(G):
            H, k = G.subgraph(c), len(c)
            arms = max(dict(H.degree()).values(), default=0)
            t.append(f"A{k}" if arms < 3 else "E6" if k == 6 else f"D{k}")
        out.add(tuple(sorted(t)))
    return sorted(out)


if __name__ == "__main__":
    d = json.load(open("../data/hidden_scale.json"))
    # 1. same condensate as hidden_condense_min (its control: SU(2) level one at x = 10 with W0 gives 3.9e5 GeV); without W0 it is smaller by 4 pi k x / C
    assert abs(single(10, 1, 2)[1] / 3.9e5 - 1) < .02 and abs(gravitino(10, 1, 2) * 2 * 3.14159265 * 10 / single(10, 1, 2)[1] - 1) < 1e-6
    # 2. E6 without matter in both strings, level one
    for n in ("M30", "M31"):
        f = [x for x in d["groups"][n]["factors"] if x["factor"].startswith("E6")][0]
        assert f["2T"] == 0 and f["level"] == 1
        assert all(r["2T of H, 2T without mass"][i][1] >= 4 for r in d["groups"][n]["kept"] if r["D = 0"] for i in range(len(r["kept besides E6"])))
    # 3. hypercharge alone
    assert log10(gravitino(d["floor"]["bound"]["k_Y 3"]["largest x"], 1, 12)) > 13.5
    # 4. forces of M30 on the E6 curve: closed up to x = 7.5, open at 8; the M30 programme with every pair at M_s has the miss of three numbers
    s = strings(d["groups"])["M30"]
    assert miss(7.5, gravitino(7.5, 1, 12), s["levels"], s["pairs"])[0] < .3 < miss(8., gravitino(8., 1, 12), s["levels"], s["pairs"])[0]
    assert miss(5, 1e6, s["levels"], s["pairs"], floor=.999)[0] > 10 and ms(12.566370614) / 5.27e17 - 1 < 1e-6
    # 5. subgroups of E6
    k = {str(n): [{"group": " x ".join(t), "Coxeter numbers": [COX[x] for x in t]} for t in left(n)] for n in (2, 3)}
    assert ("A2", "A2", "A2") in left(3) and ("A1", "A5") in left(2) and ("A1", "A4") in left(3)
    print(k)
    if len(sys.argv) > 1:
        json.dump(k, open(sys.argv[1], "w"), indent=0)
    print("all checks pass")
