# ruff: noqa: E501
"""The terms L L e and u d d with two legs in one multiplet, counted by e62f_set_rules.py (exchange of colour and weak labels, both signs) and by a2cubed_51_check_rules.py (projection on
every non-abelian root). Two codes; they must agree with the new sign (task old-checks).

Run: python allorders_labels.py KEY LABELS.pkl; python FILE KEY LABELS.pkl K      Example: C4FEBEC13A70, K = 2: 18 with the old sign, 12 with the new one, 12 by projection.
"""

import itertools
import pickle
import sys
from collections import defaultdict

import a2cubed_51_check_rules as ru
import e62f_set_rules as er
import sm_exchange as sx

SECOND = {"LLe": ru.OPS["L L e"], "udd": (("u", (1, 0, 0)), ("d", (-1, 1, 0)), ("d", (0, -1, 0)))}


def first(pkl, op, k):
    """Terms with the two signs; a pair of different components stands for two choices of the weak or colour labels, equal ones for one."""
    d = pickle.load(open(pkl, "rb"))
    d["chars"] = [{"symmetry": "none", "order": 1, "field": [0] * sum(len(m["high"]) for m in d["mult"])}]
    pickle.dump(d, open(pkl, "wb"))
    c, by, at = er.Content(pkl, 0), defaultdict(list), defaultdict(list)
    for j, t in enumerate(c.type):
        by[t].append(j)
    for q in itertools.combinations_with_replacement(by["1"], k):
        at[tuple(c.p[list(q)].sum(0).tolist()) if q else (0,) * 22].append(q)
    out = []
    for sx.OLD in (True, False):
        c.large, c.yes = {}, {}
        n = 0
        for x in sorted({tuple(sorted(x)) for x in itertools.product(*(by[t] for t in op))}):
            if len({c.comp[j][0] for j in x}) < 3:
                n += sum((1 if len(set(x)) < 3 else 2) * (c.allowed([*x, *q]) and c.exists([*x, *q])) for q in at.get(tuple((-c.p[list(x)].sum(0)).tolist()), ()))
        out.append(int(n))
    return out


def second(key, op, k):
    c = ru.Content(ru.DATA / f"a2cubed_{key}_fields.json")
    f = ru.Finder(c, list(c.neutral.values()), (k + 1) // 2)
    legs = [[i for m in c.by[t] for i in c.mult[m] if tuple(c.sm[i, :3]) == w] for t, w in SECOND[op]]
    return sum(len(f.terms(z, k)) for z in itertools.product(*legs) if len({c.id[i][0] for i in z}) < 3)


if __name__ == "__main__":
    for op in SECOND:
        a, b = first(sys.argv[2], op, int(sys.argv[3])), second(sys.argv[1], op, int(sys.argv[3]))
        print(sys.argv[1], op, "vevs", sys.argv[3], "first code, old and new sign", a, "second code", b, "AGREE" if a[1] == b else "DIFFER", flush=True)
