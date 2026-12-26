# ruff: noqa: E501
"""Do the selection rules of e62f_set_rules.py treat hidden roots that carry hypercharge correctly? (task wide2-chosen, second part; the question of local-b565-second.)

For one content: the roots orthogonal to colour and weak isospin, how many carry hypercharge, whether the hidden factors of the labels contain them, the multiplets whose
components have different Standard Model types, and a direct test: for random products of multiplets with at least one such multiplet, `exists` (does some hidden invariant
contain this component monomial) against the kernel of all raising operators computed here from the matrices of the labels, with dense linear algebra.
Run, in agents/opus-5.5-high:  python scripts/FILE LABELS.pkl CHAR PRODUCTS OUT.jsonl
"""

import itertools
import json
import sys

import numpy as np
from e62f_set_rules import Content, guard


def kernel(c, ids):
    """{component monomial (sorted tuple of (multiplet, component)): is it in the support of an invariant} by dense algebra on the tensor product with ordered legs."""
    dims = [len(c.d["mult"][i]["high"]) for i in ids]
    n = int(np.prod(dims))
    ops = []
    for r in range(len(c.raising(ids[0]))):
        t = np.zeros((n, n))
        for leg, i in enumerate(ids):
            mats = [np.eye(d) for d in dims]
            mats[leg] = c.raising(i)[r]
            z = np.eye(1)
            for mt in mats:
                z = np.kron(z, mt)
            t += z
        ops += [t, t.T]
    a = np.vstack(ops)
    _, s, vt = np.linalg.svd(a)
    null = vt[int((s > 1e-9).sum()) :]
    out = {}
    for flat, comp in enumerate(itertools.product(*(range(d) for d in dims))):
        key = tuple(sorted(zip(ids, comp, strict=True)))
        # symmetrised: a monomial of commuting fields is the sum over the orders of equal multiplets
        out.setdefault(key, np.zeros(len(null)))
        out[key] = out[key] + null[:, flat]
    return {k: bool(np.abs(v).max(initial=0) > 1e-8) for k, v in out.items()}


def main(labels, char, products, out):
    guard()
    c = Content(labels, int(char))
    d = c.d
    g, sm, y = np.array(d["gram"], float), np.array(d["sm"], float), np.array(d["y"], float)
    roots = np.array(d["roots"], float)
    hid = roots[~(np.abs(roots @ g @ sm.T) > 1e-6).any(1)]
    yy = hid @ g @ y
    nfac = sum(len(f["simple"]) for f in d["factors"])
    simple = np.concatenate([np.array(f["simple"], float) for f in d["factors"]])
    mixed = [i for i, m in enumerate(d["mult"]) if len({tuple(t) for t in m["types"]}) > 1]
    res = {"key": d["key"], "roots orthogonal to colour and weak isospin": len(hid), "of them with hypercharge": int((np.abs(yy) > 1e-6).sum()), "simple roots of the hidden factors of the labels": nfac,
           "simple roots of the factors with hypercharge": int((np.abs(simple @ g @ y) > 1e-6).sum()), "multiplets": len(d["mult"]), "multiplets whose components have different Standard Model types": len(mixed)}  # fmt: skip
    rng = np.random.default_rng(3)
    big = [i for i, m in enumerate(d["mult"]) if len(m["high"]) > 1]
    agree, differ, tested, yes = 0, [], 0, 0
    pool = mixed or big
    while tested < int(products) and pool:
        k = int(rng.integers(2, 5))
        ids = tuple(sorted([int(rng.choice(pool)), *(int(v) for v in rng.choice(big, k - 1))]))
        if np.prod([len(d["mult"][i]["high"]) for i in ids]) > int(__import__("os").environ.get("W2_HYPER", "400")):
            continue
        ker = kernel(c, ids)
        tested += 1
        for key, want in ker.items():
            f = [c.at[q] for q in key]
            c.yes.clear()
            c.large.clear()
            got = bool(c.exists(f))
            yes += want
            if got == want:
                agree += 1
            else:
                differ.append([list(map(list, key)), got, want])
    res |= {"products tested": tested, "component monomials": agree + len(differ), "inside an invariant": int(yes), "agree": agree, "differ (monomial, rules, kernel)": differ[:10], "number that differ": len(differ)}
    with open(out, "a", encoding="utf8", newline="\n") as h:
        h.write(json.dumps(res) + "\n")
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
