# ruff: noqa: E501
"""Second reading of the 72 sets of zero_scan (R7370), whole numbers and fractions only, with no function of zero_scan (mu-nogo, third part).

Shared with the first code: the field lists (zero_scan_cache.py). Checked here from the stored lists alone:
  covector   (y, n) with n >= 0, >= 0 on every vev and > 0 on H_u L + W for EVERY L of the content;
  D          sum |v|^2 q + Tr q = 0 and |v|^2 > 0;  one component for each multiplet; the charges on the vevs have the rank of all the neutral ones;
  products   each one closes charges, torsion and m_i >= 0; the entries of a matrix share no row and no column, and are entries of that matrix;
  number     enough entries for: every H_u but one, every other type of extra pair, three up, three down and three leptons beyond the heavy pairs.
Pairs eaten by broken vectors are read from the list `eaten` of the cache: every broken root is an entry, a vector and its conjugate eat ONE pair (two were taken off until 27 Dec 2026).
Run: python FILE CACHE.jsonl SETS.jsonl OUT.json
"""

import json
import sys
from collections import Counter
from fractions import Fraction as Fr

Q, U, D, L, E, HU, ONE = (0, 1, 1, 1), (1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6), (0, 0, 1, 3), (0, 0, 0, 0)


def bar(t):
    return (t[1], t[0], t[2], -t[3])


def rank(rows):
    rows, r = [[Fr(x) for x in v] for v in rows], 0
    for k in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][k]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            if rows[i][k]:
                f = rows[i][k] / rows[r][k]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r], strict=True)]
        r += 1
    return r


def pairs_eaten(roots):
    """Each broken root eats one chiral field, R and its conjugate are both in the list: half a pair for each entry."""
    out = Counter()
    for t in map(tuple, roots):
        out[min(t, bar(t))] += 0.5
    return out


def check(c, s):
    name = ["{}.{}".format(*x) for x in c["comp"]]
    at = {n: i for i, n in enumerate(name)}
    ty, q, r, co = [tuple(t) for t in c["type"]], c["q"], c["r"], c["co"]
    on, bad = [at[n] for n in s["names"]], []

    def need(x, what):
        if not x:
            bad.append(what)

    def total(ids):
        return [sum(x) for x in zip(*([*q[i], *r[i]] for i in ids), strict=True)]

    h = at[s["H_u"]]
    need(ty[h] == HU and all(ty[i] == ONE for i in on), "types")
    n = len(q[0])
    for i, t in enumerate(ty):
        if t == L:
            y = s["covectors"][name[i]]
            need(min(y[n:]) >= 0, "n >= 0")
            need(all(sum(a * b for a, b in zip(y, [*q[v], *r[v]], strict=True)) >= 0 for v in on), "Y >= 0 on the vevs")
            e = total([h, i])
            need(sum(a * b for a, b in zip(y, e, strict=True)) + 6 * sum(y[n:]) > 0, "mu forbidden with " + name[i])
    v2 = [Fr(x) for x in s["|v|^2"]]
    need(min(v2) > 0 and all(sum(a * q[i][k] for a, i in zip(v2, on, strict=True)) + c["t"][k] == 0 for k in range(n)), "D = 0")
    need(len({c["comp"][i][0] for i in on}) == len(on), "one component for each multiplet")
    neutral = [q[i] for i, t in enumerate(ty) if t == ONE and any(q[i])]
    need(rank([q[i] for i in on]) == rank(neutral), "every U(1) broken")
    hd = at[s["H_d"]]
    count, longest = Counter(ty), 0
    eaten = pairs_eaten(c["eaten"])
    pairs = {t: min(count[t], count[bar(t)]) for t in count if t != ONE and t >= bar(t)}
    lost = {t: int(eaten[min(t, bar(t))]) for t in (Q, U, D, L, E)}
    size = {}
    for tag, got in s["products"].items():
        used = Counter()
        for ids, p, _ in got:
            f = [at[x] for x in ids]
            vs = [at[x] for x, k in p.items() for _ in range(k)]
            need(set(vs) <= set(on), "vevs of the set")
            z = total([*f, *vs])
            need(not any(z[:n]) and all(-x - 6 >= 0 and x % 6 == 0 for x in z[n:]), "charges and m_i")
            need(all((sum(co[i][k] for i in [*f, *vs]) - c["w"][k]) % d == 0 for k, d in enumerate(c["div"]) if d), "torsion")
            longest = max(longest, len(vs))
            tt = sorted(ty[i] for i in f)
            if tag == "up":
                need((len(f) == 3 and h in f and tt == sorted((Q, U, HU))) or tt in (sorted((Q, bar(Q))), sorted((U, bar(U)))), "up entry")
                cell = [i for i in f if i != h]
            elif tag in ("down", "lepton"):
                if len(f) == 3:
                    need(hd in f and tt in (sorted((Q, D, L)), sorted((L, L, E))), tag + " entry")
                    f.remove(hd)
                else:
                    need(tt in [sorted((x, bar(x))) for x in ((Q, D) if tag == "down" else (L, E))] and (tag == "down" or h not in f), tag + " entry")
                cell = f
            else:
                need(len(f) == 2 and tt[0] == bar(tt[1]) and h not in f and (tag != "L" or hd not in f), "pair entry")
                cell = f
            sym = tag not in ("up", "down", "lepton") and tt[0] == tt[1]
            for i in cell:
                used[i] += 0.5 if sym else 1  # a symmetric matrix: rows and columns are the same fields, (i, j) and (j, i) are both written (i, j)
        need(max(used.values(), default=0) <= 1, tag + ": a row or column twice")
        size[tag] = len(got)
    # what the matrices must hold
    tags = {"Q": Q, "U": U, "D": D, "E": E}
    for t, k in pairs.items():
        if t == HU or t == L or bar(t) == L:
            continue
        tag = next((a for a, b in tags.items() if t in (b, bar(b))), None) or next((a for a in s["products"] if a in (str(t), str(bar(t)))), None)
        w = count[t] - int(2 * eaten[t]) if t == bar(t) else k - int(eaten[min(t, bar(t))])
        need(w <= 0 or tag in size and size[tag] >= w, f"pairs {t}")
    hu = count[HU] - 1 - lost[L]
    need(size.get("L", 0) >= hu, "H_u pairs")
    heavy = lambda t: min(count[t], count[bar(t)]) - lost[t]  # noqa: E731
    need(size["up"] >= 3 + heavy(U) + heavy(Q), "up rank")
    need(size["down"] >= 3 + heavy(D) + heavy(Q), "down rank")
    need(size["lepton"] >= 3 + hu + heavy(E), "lepton rank")
    return bad, longest


def main(cache, sets, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache, encoding="utf8"))}
    res = {}
    for s in map(json.loads, open(sets, encoding="utf8")):
        if s["key"] not in cs:
            res[s["key"]] = "not in the cache"
            continue
        try:
            bad, longest = check(cs[s["key"]], s)
        except KeyError:
            res[s["key"]] = "names of components differ on this machine"
            continue
        res[s["key"]] = {"fails": sorted(set(bad)), "vevs": s["vevs"], "longest product": longest}
    good = [k for k, v in res.items() if isinstance(v, dict) and not v["fails"]]
    json.dump(res, open(out, "w", encoding="utf8"), indent=0)
    print(len(res), "sets,", len(good), "hold;", {k: v for k, v in res.items() if k not in good})


if __name__ == "__main__":
    main(*sys.argv[1:])
