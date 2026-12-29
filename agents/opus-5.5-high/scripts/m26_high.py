"""String 122: every term with more vevs allowed by the exact rules, for the vacuum of m26_s122.py.

Prints (1) W of the vevs alone and the slopes of the fields that are off, (2) the terms that could
give mass to what is left of the adjoints, (3) baryon and lepton number breaking terms of three and
four matter fields.  Only charges, right-moving rules and the centre of Spin(10) are used, so a term
listed here is allowed, not computed.  Run: python m26_high.py
"""

import itertools
from collections import Counter

import m26_vacuum as v

# names of the string; in m26_s122.py they are F1 F2 G1 n1+ n2+ n3+ nu1 nu2 nu3 N11 N4- S1- S2
ON = "F1 F2 G1 N8+ N9+ N10+ N7 N6 N5 N11 N4- S1- S2".split()
CENTRE = {"F": 1, "G": -1, "H": 2, "N": 0, "S": 0}
NU = ("N5", "N6", "N7")


class High:
    def __init__(self, top):
        _, fields, _ = v.string(122, (0, 36))
        self.s = v.Support(fields, ON, {}, top)
        self.names = sorted(self.s.model.v)

    def terms(self, *outer):
        out = []
        for t in self.s.terms(*outer):
            m = t[3].split("*") if t[3] else []
            if sum(CENTRE[x[0]] for x in [*m, *outer]) % 4 == 0:
                out.append(tuple(m))
        return out


def orders(terms):
    return dict(sorted(Counter(len(m) for m in terms).items()))


def main():
    h = High(9)
    w = h.terms()
    print("W of the vevs alone, terms by order:", orders(w))
    print(
        "  by (order, number of nu):", dict(Counter((len(m), sum(x in NU for x in m)) for m in w))
    )
    print("slopes of the fields that are off (H has no neutral component):")
    for x in h.names:
        t = h.terms(x)
        if x not in ON and t:
            print("  ", x, orders(t), "*".join(t[0]))
    print("masses of what is left of the adjoints, by (vevs, number of nu):")
    for p in itertools.combinations_with_replacement(("S1+", "S1-", "S2"), 2):
        t = h.terms(*p)
        print("  ", *p, dict(Counter((len(m), sum(x in NU for x in m)) for m in t)))
    h = High(5)
    f = [x for x in h.names if x[0] == "F"]
    for n in (3, 4):
        low = {}
        for p in itertools.combinations_with_replacement(f, n):
            t = h.terms(*p)
            if t:
                low.setdefault(len(t[0]), []).append((*p, "|", *t[0]))
        print(n, "matter fields; combinations by number of vevs:")
        for k in sorted(low):
            print("  ", k, len(low[k]), [" ".join(x) for x in low[k][:4]])


if __name__ == "__main__":
    main()
