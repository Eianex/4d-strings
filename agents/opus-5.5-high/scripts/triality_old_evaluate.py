# ruff: noqa: E501
"""A set found by triality_old_tree.py with numbers (triality-old, criterion 5 of the report): D = 0 with all hidden generators, exact |v|^2, group kept, ranks of
the masses and Yukawas of the light fields by order with random vevs and coefficients, first orders of mu, Q L d, L L e, L H_u N and N N, triplet exchange.
Run: python FILE TERMS.npz SETS.jsonl LINE K OUT.jsonl   (CAP = memory limit in MB)
"""

import itertools
import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import a2cubed_rank_fields as rf
import numpy as np
import protected_two_all_on as ao
import triality_old_classes as tc
import wide_proton_yukawa as wy


def deep(st, k):
    """Tables for more than six vevs without long Python lists."""
    n = len(st.v)
    for r in range(len(st.S), (k + 1) // 2 + 1):
        i = np.fromiter(itertools.chain.from_iterable(itertools.combinations_with_replacement(range(n), r)), np.int32).reshape(-1, r)
        with np.errstate(over="ignore"):
            st.S.append((sum(st.S[1][0][x] for x in i.T), i))
        st.O.append(np.argsort(st.S[r][0], kind="stable").astype(np.int32))
    ao.deeper(st, k)


def first(z, on, ids):
    """Lowest order of the entries `ids` (indices into z["ids"]) with the fields of the mask `on` only."""
    return {n: int(z["order"][k].min()) for n in ids for k in [np.flatnonzero((z["at"] == n) & ((z["mask"] & ~on) == 0))] if len(k)}


def main(terms, sets, line, k, out):
    tc.watch()
    t0, k = time.time(), int(k)
    z = dict(np.load(terms))
    r = [json.loads(x) for x in open(sets, encoding="utf8")][int(line)]
    m = tc.model(str(z["row"]))
    g, at = m.g, {tuple(c): j for j, c in enumerate(m.g.comp)}
    ids = [at[tuple(c)] for c in r["set"]]
    s = sorted(g.s.index(i) for i in ids)
    vev = z["vev"].tolist()
    on = np.uint64(sum(1 << vev.index(i) for i in ids))
    e = {"content": str(z["row"]), "class": int(z["cls"]), "asked": r["tag"], "H_u": r["H_u"], "fields": [m.name(i) for i in ids], "one component of each multiplet": len({g.comp[i][0] for i in ids}) == len(ids)}
    y = pv.exact(g, s)
    e["|v|^2 exact"] = y and [str(v) for v in y]
    d = pv.solve_d(g, s)
    e["D, all generators: residual, generators left, least singular value of the Jacobian"] = d and [float(f"{d[1]:.1e}"), int(d[2]), float(f"{d[3]:.1e}")]
    gens = pv.kept(g, s)
    e["group"], e["roots left"], e["exchange"] = [n for _, n in gens], pv.roots_left(g, s), pv.exchange(g, gens)
    # first orders, exact, from the table of terms
    kind = lambda i: {ps.Q: "Q", ps.U: "u", ps.D: "d", ps.L: "L", ps.E: "e", ps.HU: "H_u"}.get(g.type[i], "x")  # noqa: E731
    hu = next(i for i in range(len(g.comp)) if m.name(i) == r["H_u"])
    names = {}
    for n, t in enumerate(z["ids"].tolist()):
        w = [i for i in t if i >= 0]
        names.setdefault("mu of the top's H_u" if len(w) == 2 and hu in w else " ".join(map(kind, w)), []).append(n)
    e["first orders on components"] = {}
    for a in ("mu of the top's H_u", "Q d L", "L L e"):
        f = first(z, on, names.get(a, []))
        e["first orders on components"][a] = {"entries": len(names.get(a, [])), "by order": {o: list(f.values()).count(o) for o in sorted(set(f.values()))}}
    # W with all but one or two fields on
    lo = {}
    for deg, mon in zip(z["wd"].tolist(), z["wm"].tolist(), strict=True):
        mon = mon[:deg]
        off = [x for x in mon if not int(on) >> x & 1]
        if len(off) == 2:
            lo.setdefault("N N, both off", {}).setdefault(tuple(sorted(off)), deg - 2)
        elif not off:
            lo.setdefault("N N, both on", {}).setdefault(tuple(mon[:2]), deg - 2)
    e["masses N N of invariant neutral fields, order: pairs"] = {a: {o: list(b.values()).count(o) for o in sorted(set(b.values()))} for a, b in lo.items()}
    nn = len(vev)
    best = [None] * 9
    for o in range(1, 7):  # generic rank of the Hessian of W with terms up to order o: random vevs and coefficients
        rng = np.random.default_rng(1)
        v = np.array([rng.uniform(0.6, 1.4) * np.exp(2j * np.pi * rng.random()) if int(on) >> i & 1 else 0 for i in range(nn)])
        h = np.zeros((nn, nn), complex)
        for deg, mon in zip(z["wd"].tolist(), z["wm"].tolist(), strict=True):
            c = rng.normal() + 1j * rng.normal()
            if deg - 2 > o:
                continue
            mon = mon[:deg]
            if sum(not int(on) >> x & 1 for x in mon) > 2:
                continue
            for a, b in itertools.permutations(range(deg), 2):
                h[mon[a], mon[b]] += c * np.prod([v[x] for q, x in enumerate(mon) if q not in (a, b)])
        best[o] = int(np.linalg.matrix_rank(h, 1e-9))
    e["generic rank of the invariant N N matrix by order"] = {o: best[o] for o in range(1, 7)}
    e["invariant neutral components"] = nn
    # numbers
    rf.FULL, rf.EVEN, rf.ODD = rf.sums()
    x = wy.Light(m.f, g, s, min(k, 6))
    if k > 6:
        rf.FULL, rf.EVEN, rf.ODD = rf.sums()
        x.k = k
        deep(x.st, k)
    e |= x.study()
    if e["Higgs"] and e["Higgs"][0]["kind"] == "massless":
        c = x.doublets[0 if x.hside else 1].index(g.comp[hu])
        e["weight of the top's H_u in the massless H_u"] = round(float((np.abs(x.lt[ps.HU][0][c]) ** 2).sum()), 4)
    e["K"] = k
    with open(out, "a", encoding="utf8", newline="\n") as fo:
        fo.write(json.dumps(e, separators=(",", ":"), default=int) + "\n")
    print(json.dumps({a: b for a, b in e.items() if a != "|v|^2 exact"}, default=int), "exact", y is not None, round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
