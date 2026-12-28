# ruff: noqa: E501
"""Which loops decide the sign of S?  For every different spectrum of a list of nosusy_z3_class: fields that couple to no fermion of the sectors with h, and the others  (task nosusy-z3).
Run: python FILE ALL.json STABLE.json [STEP]"""
import json
import sys
from collections import Counter

from nosusy_z3_count import parts
from nosusy_z3_model import Model
from nosusy_z3_stable import multiplets

if __name__ == "__main__":
    al, st = (json.loads(open(x).read()) for x in sys.argv[1:3])
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    free, tied = Counter(), Counter()
    for x in [x for x in st if x["S max"] or x["S min"]][::step]:
        m = al[x["i"]]
        s = Model("E", m["v"], m["delta"]).massless()
        for _, q, r in zip(*multiplets(s), strict=True):
            p = {k: round(float(v), 1) for k, v in parts(None, s, q, r).items()}
            p = {(k[0], int(k[1])): v for k, v in p.items()}
            t = round(sum(p.values()))
            (tied if abs(p.get(("fe", 1), 0)) > .5 else free)[t] += 1
        if sum(free.values()) and x["i"] % 50 == 0:
            print(x["i"], "no fermion with h: S from", min(free), "to", max(free), "|", sum(free.values()), flush=True)
    print("fields without h fermions:", sum(free.values()), "negative or zero:", sum(v for k, v in free.items() if k <= 0), sorted(free.items()))
    n = sum(tied.values())
    print("fields with h fermions:", n, "negative:", sum(v for k, v in tied.items() if k < 0), "positive:", sum(v for k, v in tied.items() if k > 0))
