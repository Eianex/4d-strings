# ruff: noqa: E501
"""Orders by flavour inside the parity-even fields: Yukawa matrices, pair masses, Q Q Q L and u u d e.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [KMAX]   -> data/a2cubed_28_challenge_orders.json
"""

import itertools
import json
import sys

import a2cubed_28_challenge_rules as ru
import a2cubed_28_challenge_symmetries as sy
import numpy as np


def table(f, sp, op, kmax):
    """Lowest order for every flavour choice (hidden doublets: best of the two components); 99 = none to kmax."""
    legs = ru.rows(sp, op)
    names = [sorted({m for m, _ in x}) for x in legs]
    out = np.full([len(x) for x in names], 99)
    for t in itertools.product(*legs):
        ms = [m for m, _ in t]
        if op == "Q Q Q L" and ms[0] == ms[1] == ms[2]:
            continue
        if op in ("u u d e", "L L e") and ms[0] == ms[1] and not sp.fields[ms[0]]["hid"]:
            continue
        if op == "u d d" and ms[1] == ms[2]:
            continue
        i = tuple(n.index(m) for n, m in zip(names, ms, strict=True))
        k = f.order([x for _, x in t], min(kmax, out[i] - 1))
        if k:
            out[i] = k[0]
    return names, out


def main(kmax=4):
    sp, gr, _, t, par = sy.main()
    even = [t.s[i] for i in par[1]]
    f = ru.Finder(sp, even, 3 if kmax > 4 else 2)
    res = {"even neutral components": [int(x) for x in even], "kmax": kmax}
    for op in ("Q u H", "Q d L", "L L e", "D d", "L H", "E e", "six", "W3", "Q Q Q L", "u u d e", "u d d"):
        n, o = table(f, sp, op, kmax if o_small(op) else 4)
        res[op] = {"multiplets": n, "order": o.tolist()}
        print(op, o.shape, {int(k): int(v) for k, v in zip(*np.unique(o, return_counts=True), strict=True)}, flush=True)
    ru.DATA.joinpath("a2cubed_28_challenge_orders.json").write_text(json.dumps(res, separators=(",", ":")) + "\n")


def o_small(op):
    return op in ("six", "W3", "D d", "L H", "E e")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
