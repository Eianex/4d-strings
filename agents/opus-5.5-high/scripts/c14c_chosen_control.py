# ruff: noqa: E501
"""Control of the selection rules without rule I on B565D9970A05, class 18 (task c14c-chosen, asked by the coordinator after b565-second @ a23ffadd).

W of the class with the rules G, S, H, P, N only (c14c_chosen.no_rule_i) and the hidden invariants built by a2cubed_alist_walk.invariant (kernel of the simple raising
operators). To compare with data/b565_second_w_counts.json of the second code: monomials 21, 62, 10, 248, 732, 2752 and invariants 11, 8, 3, 14, 24, 150 for degrees 3 to 8,
against 236, 706, 2584 monomials and 13, 23, 149 invariants with rule I. Smallest example: (2,0)(61,0) x [(6,0)(82,2), (6,1)(82,1), (6,2)(82,0)] x [(40,0)(40,3), (40,1)(40,2)].
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.pkl [KW]
"""

import pickle
import sys

import a2cubed_51_check_rules as ru
import b565_walk as bk
import c14c_chosen as cc
import numpy as np


def main(out, kw=8):
    res = {}
    for name, rule in (("with rule I", cc.OLD_RULE), ("without rule I", cc.no_rule_i)):
        ru.Content.allowed = rule
        bk.table(str(ru.DATA / "b565_classes.json"), 18, out, kw, 1, 0, 0, 1)
        ru.Content.allowed = cc.OLD_RULE
        with open(out, "rb") as h:
            d = pickle.load(h)
        m = cc.PLAIN[0](d, int(kw))
        res[name] = [(int(x[0].sum()), len(x), sum(len(vh) for _, vh in blocks), sum(len(k) for k, _ in blocks)) for x, blocks, _ in m.part]
        print(name, "(degree, monomials, hidden invariants, monomials in the support of an invariant):", res[name], flush=True)
    keys = [tuple(k) for k in d["keys"]]
    six = [tuple(sorted(keys.index(k) for k in ((2, 0), (61, 0), (6, j), (82, 2 - j), *pair))) for j in range(3) for pair in (((40, 0), (40, 3)), ((40, 1), (40, 2)))]
    c = bk.ce.pr.Vac(d["key"]).ru
    print("the six monomials under the old rules:", [cc.OLD_RULE(c, [int(d["ids"][i]) for i in t], True) for t in six])
    x, blocks, _ = next(z for z in m.part if z[0][0].sum() == 6)
    at = {tuple(np.repeat(np.arange(d["n"]), r).tolist()): i for i, r in enumerate(x)}
    idx = [at[t] for t in six]
    for k, vh in blocks:
        if set(idx) & set(k):
            print("block of", len(k), "monomials with", len(vh), "invariant(s); the six are all in it:", set(idx) <= set(k), "| coefficients on the six:", np.round(vh[:, [k.index(i) for i in idx]], 4).tolist(), "| 1/sqrt 6 =", round(6**-0.5, 4))


if __name__ == "__main__":
    main(*sys.argv[1:])
