# ruff: noqa: E501
"""The hidden test of the second code (a2cubed_51_check_rules.py + hidden_exact.py) when two charged legs sit in one hidden multiplet (task old-checks).

hidden_exact.Group(c, "hidden") uses the roots orthogonal to colour and weak isospin only, so for H L, L L e, u d d ... it asks for a hidden invariant of either symmetry; the two doublets
make a weak singlet with an antisymmetric tensor, and the fields commute, so only the hidden invariants antisymmetric in the two legs are real. Group(c, "all") has every root and decides.
Counted here: terms with K vevs that the tables of the second code keep, and those of them that the whole gauge group forbids.
Run: python FILE KEY CLASSES.json|- CLASS ORDER K OUT.jsonl      (`-`: every neutral component on; ORDER of the symmetry)
"""

import itertools
import json
import sys
import time

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import hidden_exact as he
import numpy as np
import wide2_filters_ceiling as ce

# weights (Dynkin labels of colour, weak isospin) of one component choice of each invariant, as in ru.OPS
MORE = {"u d d": (("u", (1, 0, 0)), ("d", (-1, 1, 0)), ("d", (0, -1, 0)))}


def main(key, classes, cls, order, kmax, out):
    t0, order = time.time(), int(order)
    if classes == "-":
        c = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
        ids, phase = list(c.neutral.values()), None
    else:
        r = json.load(open(classes, encoding="utf8"))[int(cls)]
        assert r["key"] == key
        v = pr.Vac(key)
        c = v.ru
        val, even = al.even(v.c, np.array(r["chi"]), order)
        ids = [c.neutral[a] for a, _ in even]
        phase = {k: int(val[i]) for k, i in v.c.top.items()}
    whole, kmax = he.Group(c, "all"), int(kmax)
    top = {i: k for k in c.mult for i in c.mult[k]}
    if phase:
        light = sorted(ce.general().phases(v.c, val, order)[z] for z in ("L", "Hd"))
    f, res = ru.Finder(c, ids, (kmax + 1) // 2), {}
    for op, ends in {**{o: ru.OPS[o] for o in ("H L", "L L e", "Q d L", "Q u H")}, **MORE}.items():
        if not all(c.by.get(t) for t, _ in ends):
            continue
        legs = [[(k, i) for k in c.by[t] for i in c.mult[k] if tuple(c.sm[i, :3]) == w] for t, w in ends]
        same = [z for z in itertools.product(*legs) if len({c.id[i][0] for _, i in z}) < len(z) and (phase is None or sum(phase[k] for k, _ in z) % order == 0)]
        n = {}
        for k in range(kmax + 1):
            kept = [([i for _, i in z], q) for z in same for q in f.terms([i for _, i in z], k)]
            false = [(z, q) for z, q in kept if whole.inside([*z, *q]) is False]
            if kept:
                n[k] = [len(kept), len(false)]
                if phase and op == "L L e":  # one light lepton doublet, one H_d: an entry of the charged lepton matrix
                    n[f"{k}: with a light L and an H_d, [kept, false]"] = [sum(sorted((phase[top[z[0]]], phase[top[z[1]]])) == light for z, _ in y) for y in (kept, false)]
                gone = {tuple(c.id[i][0] for i in z) for z, _ in kept} - {tuple(c.id[i][0] for i in z) for z, q in kept if (z, q) not in false}
                if gone:
                    n[f"{k}: entries with no real term left at this order"] = sorted(map(str, gone))
        res[op] = {"pairs of legs in one multiplet": len(same), "vevs: [kept, false]": n}
    r = {"key": key, "class": cls, "neutral": len(ids), "to vevs": kmax, "terms": res, "seconds": round(time.time() - t0)}
    print(json.dumps(r), flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
