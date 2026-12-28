# ruff: noqa: E501, E741
r"""The parity of the halves and the gauge forces: sum of 2 T over the fermions of one half, modulo 2, is the same for every simple factor  (task nosusy-class).

Consequence for a string where the counts allow every quark and lepton mass: q + l + N even, with q (l) the net number of quark (lepton) families in one half and N the number of other weak doublets there.
Run: python FILE LATTICE COUNT.json OUT.json
"""
import json
import sys
from collections import Counter

from nosusy_e6_engine import Left, states
from nosusy_z3_class import algebra


def traces(L, V):
    s = states(L, V, ("gauge", "fermion"))
    p, a = s["fermion"][1], s["fermion"][0][:, 1]
    return [tuple(int(round(float(((p[a == b] @ r[0])**2).sum() / 2))) for b in (0, 1)) for _, r in algebra(s["gauge"])]


def families(x):
    """(q, l) in half 0 in units of one family, or None if the counts do not allow every mass."""
    n = x["nets 0"]
    v = [n.get("Q", 0), -n.get("u", 0), -n.get("d", 0), -n.get("L", 0), n.get("e", 0)]
    return (v[0], v[3]) if sum(x["all"][:2]) == 0 and v[0] == v[1] == v[2] and v[3] == v[4] else None


if __name__ == "__main__":
    L, c, k = Left(sys.argv[1]), Counter(), Counter()
    for r in json.loads(open(sys.argv[2]).read()):
        t = traces(L, tuple(r["V"]))
        c["same for every factor in half 0 and half 1", len({x[0] % 2 for x in t}) == 1 and len({x[1] % 2 for x in t}) == 1 and all(sum(x) % 2 == 0 for x in t), "value", t[0][0] % 2] += 1
        for z in {families(x) for x in r["sols"]} - {None}:
            k[z] += 1
    out = {"anomaly": [[*map(str, a), n] for a, n in sorted(c.items(), key=str)], "families in half 0 (quarks, leptons), strings": [[*a, n] for a, n in k.most_common()],
           "strings with q + l odd": sum(n for a, n in k.items() if sum(a) % 2), "strings with quarks in a half without leptons": sum(n for (q, l), n in k.items() if (q and not l) or (3 - q and not 3 - l))}
    print(json.dumps(out))
    with open(sys.argv[3], "w") as f:
        f.write(json.dumps(out) + "\n")
