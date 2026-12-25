# ruff: noqa: E501
r"""All gamma of order 4 with W -> -W in E16B8B00F3E2 or content 10, with my own phases, and the hidden roots (task z4r-e16b).

The sweep of plane_exchange_vacuum.py is run on the phases of z4r_e16b_phases.py. Every gamma with all pairs massive by phase, one protected H_u, mu forbidden and
up rank 3 by phase is kept, sorted by the operators it allows; no cap on their number. Distinct gammas are grouped by the phases of the neutral singlets and by the
light spectrum. For every hidden root the phase under gamma is read off from the pairs of fields it joins.
Run: python FILE PHASES.pkl OUT.pkl
"""

import pickle
import sys
from collections import Counter, defaultdict

import a2cubed_lattices as al
import numpy as np
import plane_exchange_all as pa
import plane_exchange_flat as pf
import plane_exchange_vacuum as pv
from plane_exchange_action import N48, Action
from z4r_e16b_phases import PATH

BAD4 = {"udd", "QLd", "LLe", "L H_u", "mu"}


def load(path):
    d = pickle.load(open(path, "rb"))
    which, row, order, tor = d["key"].split(":")
    fl = pa.build(PATH[which], int(row), int(order), int(tor))
    act = Action(fl)
    act.eta = [int(e * N48) for e in d["eta"]]
    return d, fl, act


def hidden(d):
    """Hidden root generators as charge vectors."""
    fr = [x @ d["gram"] for x in d["frame"]]
    return [r for r in d["roots"].astype(int) if all(abs(float(r @ v)) < 1e-3 for v in fr)]


def joins(d, root):
    """[(i, j)] fields whose labels differ by the root: E_root maps i to j (n, H-momentum and right momentum equal)."""
    at = defaultdict(list)
    for i, q in enumerate(d["q"].tolist()):
        at[tuple(q), tuple(d["n"][i]), tuple(d["r"][i]), tuple(d["pr"][i])].append(i)
    return [(i, j) for (q, *k), v in at.items() for i in v for j in at.get((tuple(a + b for a, b in zip(q, root.tolist(), strict=True)), *k), [])]


def main(path, out):
    d, fl, act = load(path)
    lb = pv.Labels(act)
    base, group = pv.scan(lb)
    found, stat = pv.sweep(lb, base, group)
    print({k: v for k, v in stat.items() if not k.startswith("ranks")}, "kept", len(found), flush=True)
    ev = pf.Study(act, lb)
    hid = hidden(d)
    js = [joins(d, r) for r in hid]
    print("hidden roots", len(hid), "norms", [round(float(r @ d["gram"] @ r) / 432**2, 2) for r in hid], "fields joined", [len(j) for j in js])
    one = lb.at[pv.ONE]
    kinds, keep = Counter(), {}
    for y in found:
        a = ev.phases(y)
        op = tuple(a["allowed by phase"])
        cls = "clean" if not set(op) & {*BAD4, "QQQL", "uude"} else ("dim 4" if set(op) & BAD4 else "dim 5")
        kinds[cls, a["up rank by phase"]] += 1
        if cls == "dim 4" or a["up rank by phase"] < 3:
            continue
        rp = []
        for j in js:
            c = Counter(int(y[b] - y[i]) % 4 for i, b in j)
            rp.append(dict(c))
        keep[y.tobytes()] = {"y": y, "class": cls, "allowed": op, "light": a["phases Q, u, d, L, e, H_u, H_d"], "roots": rp,
                             "S": [i for i in one if y[i] == 0], "X": [i for i in one if y[i] == 2]}
    print("class, up rank by phase", dict(kinds))
    sets = defaultdict(list)
    for g in keep.values():
        sets[g["class"], tuple(g["S"]), tuple(g["X"])].append(g)
    print("kept", len(keep), "distinct (vevs, equations)", Counter(k[0] for k in sets))
    print("(class, vevs, equations, root phases): number", Counter((k[0], len(k[1]), len(k[2]), str(v[0]["roots"])) for k, v in sets.items()).most_common(30))
    pickle.dump({"gammas": [v[0] | {"number": len(v)} for v in sets.values()], "one": one, "hidden": hid, "joins": js, "at": lb.at}, open(out, "wb"))
    print(f"{al.memory():.0f} MB")


if __name__ == "__main__":
    main(*sys.argv[1:])
