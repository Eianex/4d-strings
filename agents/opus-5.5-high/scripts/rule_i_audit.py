# ruff: noqa: E501
"""Audit of rule I of a2cubed_51_check_rules.py (the hidden-spin shortcut) against the exact projection of hidden_exact.py (task rule-i-audit).

examples                              the smallest examples of the second code (local-b565-second, local-551d-second): shortcut "I", exact rule passes
raw     CLASSES.json CLASS OUT.pkl [KW KM KC KD KN]
                                      b565_walk.table with rule I off (every term that passes G, S, H, P, N)
classify RAW.pkl OUT.json [ZEROS.json]
                                      every row of a raw table under both rules: by tensor and total degree, rows kept by the shortcut, by the exact rule,
                                      flagged by the shortcut but inside a true invariant (MISSING in old tables), kept by the shortcut but outside every
                                      invariant (present in old tables, harmless for W after projection, wrong for tensors), split by legs with hidden charge
second  RAW.pkl OUT.json [KM KC]      the nine tensors of the second code for the class of RAW.pkl (pair masses and the three Yukawas with EVERY leg of the right
                                      type, total parity even), her count "flagged but kept" redone with (a) the exact rule on the whole term and (b) her rule: legs
                                      neutral under the stored root operators and the vevs inside an invariant of those operators on the even fields
content FIELDS.json OUT.json [DEGREE] [SECONDS]
                                      structure of one content: hidden multiplets that form a singlet alone (symmetric powers 2 to 6), multiplets charged
                                      under two factors, and the W monomials of ALL neutral states up to DEGREE under both rules
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ...
"""

import itertools
import json
import pickle
import sys
import time
from collections import Counter, defaultdict

import a2cubed_51_check_rules as ru
import numpy as np


def both(c, idx):
    """(removed by the shortcut, inside a true hidden invariant) for a monomial that passes G, S, H, P, N."""
    return bool(c.shortcut(list(idx))), bool(c.hidden().inside(idx))


def examples():
    out = {}
    c = ru.Content(ru.DATA / "a2cubed_B565D9970A05_fields.json")
    g, top = c.hidden(), c.top
    ms = [tuple(sorted(top[k] for k in [(2, 0), (61, 0), a, b, x, y])) for a, b in [((6, 0), (82, 2)), ((6, 1), (82, 1)), ((6, 2), (82, 0))]
          for x, y in [((40, 0), (40, 3)), ((40, 1), (40, 2))]]
    res = []
    for m in ms:
        r = {}
        for mode in ("shortcut", "exact", "off"):
            ru.RULE_I = mode
            r[mode] = c.allowed(m, True)
        res.append(r)
    mons, inv = g.invariants([g.orb[i] for i in ms[0] if len(g.members[g.orb[i]]) > 1], exact=True)
    name = lambda i: list(c.id[i])  # noqa: E731
    out["B565D9970A05, six monomials of degree 6"] = {"rule that stops them (shortcut, exact, off)": res, "weight-zero monomials of the block": len(mons), "invariants": len(inv),
                                                    "the invariant, rational": [[[name(i) for i in mons[k]], str(x)] for k, x in enumerate(inv[0]) if x],
                                                    "weights of (40, h) under the simple hidden roots": [g.lam[top[(40, h)]].tolist() for h in range(4)]}
    assert all(r == {"shortcut": "I", "exact": "", "off": ""} for r in res) and len(inv) == 1 and len({abs(x) for x in inv[0]}) == 1 and len(mons) == 6
    c = ru.Content(ru.DATA / "a2cubed_551D40AD725A_fields.json")
    ex = {"Yukawa Q (34,0) d (102,0) L (5,0) with (23,1) (23,2) (31,2)": [c.comp((34, 0), 0, 1, 1), c.comp((102, 0), 0, -1, 0), c.comp((5, 0), 0, 0, -1), *(c.top[k] for k in [(23, 1), (23, 2), (31, 2)])],
          "mass db (77,0) d (30,1) with (0,0) (0,5) (101,1) (123,0)": [c.comp((77, 0), 0, 1, 0), c.comp((30, 1), 0, -1, 0), *(c.top[k] for k in [(0, 0), (0, 5), (101, 1), (123, 0)])],
          "W of degree 8": [c.top[k] for k in [(0, 0), (0, 5), (1, 0), (2, 0), (28, 1), (101, 1), (120, 0), (123, 0)]]}
    for n, m in ex.items():
        r = {}
        for mode in ("shortcut", "exact", "off"):
            ru.RULE_I = mode
            r[mode] = c.allowed(m, True)
        out["551D40AD725A, " + n] = r
        assert r == {"shortcut": "I", "exact": "", "off": ""}, (n, r)
    ru.RULE_I = "exact"
    print(json.dumps(out, indent=1, default=int))
    print("ALL EXAMPLES AGREE WITH THE SECOND CODE")
    return out


def raw(source, cls, out, *k):
    import b565_walk as bk

    ru.RULE_I = "off"
    bk.table(source, cls, out, *(k or (10, 8, 7, 6, 6)))


def rows_of(d):
    """Yields (tensor name, total degree, full monomial of states, charged legs) for every row of a b565_walk table."""
    import b565_top_rule_walk as tw
    import b565_walk as bk

    v = bk.ce.pr.Vac(d["key"])
    val, _ = bk.al.even(v.c, np.array(d["chi"]), 2)
    c = v.ru
    d["parity"] = {k: int(val[i]) for k, i in v.c.top.items()}
    n, ids = d["n"], d["ids"]
    for t, name in enumerate(d["names"]):
        try:
            lg = tw.legs_of(d, c, name)
        except KeyError:
            yield name, None, None, None
            continue
        for k in np.flatnonzero(d["ten"] == t):
            q = [int(ids[a]) for a in d["pos"][k] if a < n]
            e = np.unravel_index(d["ent"][k], d["shape"][name]) if lg else ()
            legs = [int(z[i]) for z, i in zip(lg, e, strict=True)]
            yield name, len(q) + len(legs), tuple(sorted([*q, *legs])), legs
    d["content"] = c


def classify(path, out, zeros=None):
    t0 = time.time()
    with open(path, "rb") as h:
        d = pickle.load(h)
    old = {tuple(q) for q in json.loads(open(zeros, encoding="utf8").read())["zero monomials"]} if zeros else set()
    stat, small, c, skipped = defaultdict(Counter), {}, None, []
    gen = rows_of(d)
    for name, deg, q, legs in gen:
        if deg is None:
            skipped.append(name)
            continue
        if c is None:
            v = __import__("b565_walk").ce.pr.Vac(d["key"])
            c = v.ru
            g = c.hidden()
        s, e = both(c, q)
        charged = any(len(g.members[g.orb[i]]) > 1 for i in legs)
        kind = "W" if name == "W" else name
        z = stat[kind, deg]
        z["rows that pass G S H P N"] += 1
        z["kept by the shortcut"] += not s
        z["kept by the exact rule"] += e
        if s and e:
            key = "MISSING in old tables: flagged by the shortcut, inside a true invariant" + (" (a leg has hidden charge)" if charged else "")
            z[key] += 1
            z["of the missing, zeros of the stored list"] += q in old
            small.setdefault((kind, "missing"), (deg, [list(c.id[i]) for i in q]))
        if not s and not e:
            z["kept by the shortcut, outside every invariant" + (" (a leg has hidden charge)" if charged else "")] += 1
            small.setdefault((kind, "extra"), (deg, [list(c.id[i]) for i in q]))
    tot = Counter()
    for (kind, _), z in stat.items():
        for a, b in z.items():
            tot["W: " + a if kind == "W" else "tensors: " + a] += b
    res = {"table": path, "key": d["key"], "even neutral fields": int(d["n"]), "tensors not classified (no leg list)": skipped,
           "totals": dict(sorted(tot.items())), "by tensor and total degree": [[k, dg, dict(z)] for (k, dg), z in sorted(stat.items())],
           "smallest examples (first found): tensor, kind, degree, states (multiplet, component)": [[*k, *v] for k, v in sorted(small.items())],
           "hidden group": {"simple roots": len(g.simple), "blocks computed": g.stats["blocks"], "largest block": g.stats["largest block"]}, "seconds": round(time.time() - t0)}
    json.dump(res, open(out, "w"), indent=1, default=int)
    print(json.dumps({k: res[k] for k in ("key", "even neutral fields", "totals", "hidden group", "seconds")}, indent=1, default=int), flush=True)
    for k, dg, z in res["by tensor and total degree"]:
        if k == "W":
            print("W", dg, z, flush=True)


def second(path, out, km=8, kc=7):
    import a2cubed_alist_ceiling as ce
    import a2cubed_alist_walk as aw
    import b565_walk as bk

    t0, km, kc = time.time(), int(km), int(kc)
    with open(path, "rb") as h:
        d = pickle.load(h)
    v = bk.ce.pr.Vac(d["key"])
    val, _ = bk.al.even(v.c, np.array(d["chi"]), 2)
    c, x = v.ru, {k: int(val[i]) for k, i in v.c.top.items()}
    g = c.hidden()
    ids = np.array(d["ids"])
    pos = {int(i): a for a, i in enumerate(ids)}
    ops = [m for m, _ in d["ops"]]
    ru.RULE_I = "off"
    f = ru.Finder(c, ids, (max(km, kc) + 1) // 2)
    kinds = [t for t, (a, b, _) in ce.PAIR.items() if c.by.get(a) and c.by.get(b)]
    tens = [("M" + t, ru.legs(c, ce.PAIR[t][2]), 1, km, ce.PAIR[t][0] == ce.PAIR[t][1]) for t in kinds]
    tens += [("yu", ru.legs(c, "Q u H"), 0, kc, False), ("yd", ru.legs(c, "Q d L"), 0, kc, False)]
    l1, l2, ee = ru.legs(c, "L L e")
    tens.append(("ye", (l1, ee, l2), 0, kc, False))
    res, tot = {}, Counter()
    neutral_leg = lambda i: not g.lam[i].any()  # noqa: E731
    y0 = [np.array(r) for r, y, _ in aw.roots(c)[0] if not y]          # hidden roots without hypercharge: the second code calls a leg neutral if these vanish
    lam0 = np.array([c.dynkin(r) for r in y0]).reshape(len(y0), len(c.id)).T
    neutral0 = lambda i: not lam0[i].any()  # noqa: E731
    for name, legs, k0, k1, same in tens:
        z = defaultdict(Counter)
        for lg in itertools.product(*legs):
            if sum(x[k] for k, _ in lg) % 2 or (same and lg[0][0] > lg[1][0]):
                continue
            li = [i for _, i in lg]
            for k in range(k0, k1 + 1):
                qs = f.terms(li, k)
                if not qs:
                    continue
                dg = len(li) + k
                fl = [c.shortcut([*li, *q]) for q in qs]
                ins = [g.inside([*li, *q]) for q in qs]
                z[dg]["terms"] += len(qs)
                z[dg]["flagged by the shortcut"] += sum(fl)
                single = all(neutral_leg(i) for i in li)
                z[dg]["(a) flagged, inside an invariant of the whole hidden group, legs hidden singlets"] += sum(a and b for a, b in zip(fl, ins, strict=True)) * single
                z[dg]["(a) flagged, inside an invariant of the whole hidden group, a leg with hidden charge"] += sum(a and b for a, b in zip(fl, ins, strict=True)) * (not single)
                z[dg]["(a) not flagged, outside every invariant"] += sum((not a) and (not b) for a, b in zip(fl, ins, strict=True))
                single0 = all(neutral0(i) for i in li)
                z[dg]["(c) terms whose legs are neutral under the hidden roots without hypercharge"] += len(qs) * single0
                if single0 and not single and any(fl):
                    rows = [tuple(pos[i] for i in q) for q in qs]
                    sup = set()
                    for kk, sv in aw.invariant(rows, ops):
                        sup |= {kk[j] for j in np.flatnonzero(np.abs(sv).max(0) > 1e-9)}
                    z[dg]["(c) flagged, vevs inside an invariant of the stored operators, legs charged only under a root with hypercharge"] += sum(1 for j in range(len(qs)) if fl[j] and j in sup)
                    z[dg]["(c) of these, inside an invariant of the whole group with the legs"] += sum(1 for j in range(len(qs)) if fl[j] and j in sup and ins[j])
                    z[dg]["(c) flagged, vevs outside, but the whole term inside an invariant with the legs"] += sum(1 for j in range(len(qs)) if fl[j] and j not in sup and ins[j])
                if single and any(fl):
                    rows = [tuple(pos[i] for i in q) for q in qs]
                    sup = set()
                    for kk, sv in aw.invariant(rows, ops):
                        sup |= {kk[j] for j in np.flatnonzero(np.abs(sv).max(0) > 1e-9)}
                    z[dg]["(b) flagged, vevs inside an invariant of the stored operators, legs hidden singlets"] += sum(1 for j in range(len(qs)) if fl[j] and j in sup)
                    z[dg]["(b) and not (a)"] += sum(1 for j in range(len(qs)) if fl[j] and j in sup and not ins[j])
                    z[dg]["(a) and not (b)"] += sum(1 for j in range(len(qs)) if fl[j] and j not in sup and ins[j])
        res[name] = {"shape": [len(a) for a in legs], "by total degree": {dg: dict(w) for dg, w in sorted(z.items())}}
        for w in z.values():
            tot.update(w)
        print(name, res[name]["shape"], {dg: w["terms"] for dg, w in sorted(z.items())}, round(time.time() - t0), "s", flush=True)
    res["totals"] = dict(tot)
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(out, "w"), indent=1, default=int)
    print(json.dumps(res["totals"], indent=1, default=int), flush=True)


def structure(c):
    """Hidden multiplets (orbits of the hidden group) that form a singlet alone, and those charged under two simple factors."""
    g = c.hidden()
    # simple factors: connected components of the simple roots
    ns = len(g.simple)
    comp = list(range(ns))
    for a, b in itertools.combinations(range(ns), 2):
        if g.simple[a] @ c.g @ g.simple[b]:
            x, y = comp[a], comp[b]
            comp = [x if z == y else z for z in comp]
    factors = sorted(set(comp))
    alone, two, sizes = [], [], Counter()
    for o, mem in g.members.items():
        if len(mem) == 1:
            continue
        sizes[len(mem)] += 1
        ch = [f for f in factors if g.lam[mem][:, [a for a in range(ns) if comp[a] == f]].any()]
        if len(ch) > 1:
            two.append((list(c.id[mem[0]]), c.name[c.id[mem[0]]] if c.id[mem[0]] in c.name else "?", len(mem), len(ch)))
        for p in range(2, 7):
            if len(mem) ** p > 200000:
                break
            if g.support([o] * p):
                alone.append((list(c.id[mem[0]]), len(mem), p))
                break
    rank = Counter(sum(comp[a] == f for a in range(ns)) for f in factors)
    return {"simple hidden factors (rank: number)": dict(sorted(rank.items())), "hidden multiplets (size: number)": dict(sorted(sizes.items())),
            "multiplets that form a singlet alone (first state, size, lowest power)": alone, "multiplets charged under two factors (first state, name, size, factors)": two}


def content(path, out, degree=6, seconds=600):
    t0, degree = time.time(), int(degree)
    c = ru.Content(path)
    res = {"fields": str(path).split("/")[-1], "states": len(c.id), **structure(c)}
    ids = sorted(c.neutral.values())
    res["neutral states"] = len(ids)
    ru.RULE_I = "off"
    f = ru.Finder(c, ids, (degree + 1) // 2)
    tab = {}
    for dg in range(3, degree + 1):
        if time.time() - t0 > float(seconds):
            res["stopped before degree"] = dg
            break
        z = Counter()
        for q in f.terms([], dg):
            s, e = both(c, q)
            z["pass G S H P N"] += 1
            z["kept by the shortcut"] += not s
            z["kept by the exact rule"] += e
            z["missing with the shortcut"] += s and e
            z["kept by the shortcut, outside every invariant"] += (not s) and (not e)
            if s and e and "smallest missing" not in res:
                res["smallest missing"] = [dg, [list(c.id[i]) for i in q]]
        tab[dg] = dict(z)
        print(res["fields"], dg, tab[dg], round(time.time() - t0), "s", flush=True)
    res["W monomials of all neutral states by degree"] = tab
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(out, "w"), indent=1, default=int)
    print(json.dumps({k: v for k, v in res.items() if k != "W monomials of all neutral states by degree"}, default=int), flush=True)


if __name__ == "__main__":
    {"examples": examples, "raw": raw, "classify": classify, "content": content, "second": second}[sys.argv[1]](*sys.argv[2:])
