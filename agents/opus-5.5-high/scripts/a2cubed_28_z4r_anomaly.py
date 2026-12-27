# ruff: noqa: E501
r"""Z4^R of content 28: anomalies, comparison with plane_exchange_action.py, and the mirror test (task a2cubed-28-z4r).

1. Phase of the one-instanton vertex under gamma: sum over chiral fermions of 2T (z - 1/4) + 2 C(G) / 4, mod 1, for SU(3), SU(2) and the
   hidden SU(2); one axion asks for A_3 = A_2 = 2 A_hidden mod 1 at levels 2, 2, 1. Same with 5/3 Y^2 for the Cartan of SU(5).
2. eta of plane_exchange_action.Action (local-plane-exchange @ 8a4b0bb4, file in HC) against mine: the ratio must be a character of the labels.
3. The momentum map of the half turn (odd part of plane 2 and of the block) against p_R -> -p_R on the 263 fields.
Run: PYTHONPATH also with HC: python FILE LAB.pkl TERMS.pkl HC
"""

import itertools
import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr

import a2cubed_28_challenge_rules as cr
import numpy as np
from a2cubed_28_z4r_labels import smith


def anomalies(sp, z, E):
    z = [Fr(int(x), E) for x in z]
    q = Fr(1, 4)
    out = {}
    n = len(sp.q)
    for name, k, dual in (("SU(3)", 0, 3), ("SU(2)", 2, 2), ("hidden SU(2)", 3, 2)):
        out[name] = (sum(Fr(int(sp.w[i][k]) ** 2, 2) * (z[i] - q) for i in range(n)) + 2 * dual * q) % 1
    return out


KER = {}


def solvable(lab, d):
    """Is d (phases of the fields and of W) a character of the labels? Integer relations of the labels must annihilate d."""
    x = np.hstack([lab["free"], lab["tor"]]).astype(object)
    nf = lab["free"].shape[1]
    mods = np.zeros((len(lab["mod"]), x.shape[1]), dtype=object)
    for k, m in enumerate(lab["mod"]):
        mods[k, nf + k] = m
    a = np.vstack([x, mods]).T                                 # columns: fields, W, torsion
    if str(a.tolist()) not in KER:
        dd, v, _ = smith(a)
        KER[str(a.tolist())] = v[:, len(dd):]
    ker = KER[str(a.tolist())]
    val = [*d, *[Fr(0)] * len(mods)]
    return sum((sum(int(c) * y for c, y in zip(col, val, strict=True)) % 1) != 0 for col in ker.T), ker.shape[1]


def main(lab, terms, hc):
    sp = cr.Spectrum()
    L = pickle.load(open(lab, "rb"))
    t = pickle.load(open(terms, "rb"))
    a = anomalies(sp, t["phase"], t["E"])
    print("instanton phases under gamma", {k: str(v) for k, v in a.items()}, "| MSSM with the Z4^R: 1/2 for both; with one more 5 + 5bar of phase 0: 0")
    # 2. the other code
    sys.path.insert(0, hc)
    import a2cubed_check_models as cm
    import a2cubed_rules as ru
    import plane_exchange_action as pe

    _, _, mod, fr = next(cm.models("data/a2cubed_definitions.json", 28, (0,), (0,), (0,)))
    act = pe.Action(ru.Fields(28, mod, fr))
    order = {tuple([*f["charge"], *f["odd"], *f["pr"], *f["ro"], *f["r"], *f["n"]]): i for i, f in
             enumerate(json.loads((cr.DATA / "a2cubed_28_momenta.json").read_text())["fields"])}
    idx = []
    for f in act.fl.f:
        key = [*f.charge, *f.odd, *f.pr, *f.ro, *f.r, *f.n]
        idx.append(order.get(tuple(int(x) for x in key)))
    print("fields of the other code found in the list:", sum(i is not None for i in idx), "block", act.block, "plane", act.plane + 1)
    eta = [None] * len(idx)
    for k, i in enumerate(idx):
        eta[i] = Fr(int(act.eta[k]), 48)
    pair = {idx[k]: idx[j] for k, j in act.pair.items()}
    mine = L["eta"]
    print("same exchanged pairs:", {frozenset(p) for p in pair.items()} == {frozenset((i, j)) for i, j in enumerate(L["partner"]) if i != j})
    best = None
    free = [i for i in range(len(mine)) if L["partner"][i] == i]
    d = [mine[i] - eta[i] for i in range(len(mine))]
    for i, j in pair.items():                                  # the order inside a pair is a convention: try the shift by 1/2
        if i < j and d[i] % 1 != d[j] % 1:
            d[j] = d[i]
    best = solvable(L, [*d, Fr(0)])
    print("relations among labels violated by (mine - other):", best[0], "of", best[1], "| fields outside pairs", len(free))
    print("the same on the fields outside pairs only (violated, relations):", solvable({**L, "free": L["free"][[*free, -1]], "tor": L["tor"][[*free, -1]]}, [*[d[i] for i in free], Fr(0)]))
    # the sign inside each pair is a convention of both codes: solve all the choices together
    pairs = [(i, j) for i, j in pair.items() if i < j]
    res = []
    for t in itertools.product((0, 1), repeat=len(pairs)):
        e = list(d)
        for x, (i, j) in zip(t, pairs, strict=True):
            e[i], e[j] = e[i] + Fr(x, 2), e[j] + Fr(x, 2)
        res.append((solvable(L, [*e, Fr(0)])[0], t))
    print("best choice of the signs inside the pairs: violated", min(res), "| choices with none", sum(r[0] == 0 for r in res))
    # 3. mirror
    f = json.loads((cr.DATA / "a2cubed_28_momenta.json").read_text())["fields"]

    def key(x, odd, pr, ro):
        if x["n"][0] % 2:
            return tuple(x["charge"]), tuple(x["n"]), tuple(x["r"]), tuple(pr)
        z = min((*(s * o for o in odd), *(s * o for o in ro)) for s in (1, -1))
        return tuple(x["charge"]), tuple(x["n"]), tuple(x["r"]), tuple(pr), z

    have = Counter(key(x, x["odd"], x["pr"], x["ro"]) for x in f)
    for pl in (0, 1):
        half, mir = Counter(), Counter()
        for x in f:
            o, ro, pr = list(x["odd"]), list(x["ro"]), list(x["pr"])
            o[0], o[1] = -o[0], -o[1]                          # flip of block 1
            ro[2 * pl], ro[2 * pl + 1] = -ro[2 * pl], -ro[2 * pl + 1]
            half[key(x, o, pr, ro)] += 1
            pr2, ro2 = list(x["pr"]), list(x["ro"])
            for c in (2 * pl, 2 * pl + 1):
                pr2[c], ro2[c] = -pr2[c], -ro2[c]
            mir[key(x, o, pr2, ro2)] += 1
        print("plane", pl + 1, "fields without image: half turn as an automorphism of the lattice", sum((have - half).values()), "| p_R -> -p_R", sum((have - mir).values()))


if __name__ == "__main__":
    main(*sys.argv[1:])
