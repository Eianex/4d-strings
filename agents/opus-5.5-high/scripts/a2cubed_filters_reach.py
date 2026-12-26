# ruff: noqa: E501
"""How many extra pairs can weigh with at most K vevs if EVERY field that the symmetry leaves invariant is on (a2cubed-filters-91).

A bound that does not depend on any search of vacua: term rank of the mass matrices with all invariant hidden components on, so F = 0 and D = 0
can only make it worse. H L counts one pair less (the light Higgs pair). Second value: the same with the H_u, Q and u of the cubic top left out
where there is a spare one, so that the light top is the cubic one. Needs data/a2cubed_KEY_fields.json.
Run: python FILE OUT.json KEY P K [most characters] [names of symmetries, comma]
"""

import json
import sys
from pathlib import Path

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np


def reach(v, val, p, even, k, tops):
    comps = [v.ru.neutral[a] for a, _ in even]
    f = ru.Finder(v.ru, comps, (k + 1) // 2)
    out = {}
    for o in ("Qb Q", "db d", "ub u", "eb e", "H L", "W3 W3", "octet octet", "Xb X", "sixb six"):
        a, b = (r for r, _ in ru.OPS[o])
        if not v.ru.by.get(a) or not v.ru.by.get(b):
            continue
        x, y = ru.legs(v.ru, o)
        low = np.full((len(x), len(y)), 99)
        for i, (r, ci) in enumerate(x):
            for j, (s, cj) in enumerate(y):
                if (val[v.c.top[r]] + val[v.c.top[s]]) % p == 0:
                    low[i, j] = next((m for m in range(1, k + 1) if f.terms([ci, cj], m, first=True)), 99)
        out[o] = low, [r for r, _ in x], [s for s, _ in y]
    need = {o: min(len(r), len(s)) - (o == "H L") for o, (_, r, s) in out.items()}
    res = {}
    for m in range(1, k + 1):
        z = {o: need[o] - pr.term_rank(low <= m) for o, (low, _, _) in out.items()}
        res[m] = {o: q for o, q in z.items() if q > 0}
    best = {}
    for q, u, h in tops:
        z = {}
        for o, (low, r, s) in out.items():
            a = low[[i for i, t in enumerate(r) if not (o == "H L" and t == h)]][:, [j for j, t in enumerate(s) if not (o == "Qb Q" and t == q) and not (o == "ub u" and t == u)]]
            z[o] = need[o] - pr.term_rank(a <= k)
        best[str(h[0])] = {o: n for o, n in z.items() if n > 0}
    return res, best


def main(out, key, p, k, most=99, names=""):
    p, k = int(p), int(k)
    v = pr.Vac(key)
    path, rows = Path(out), []
    for chi, h, el in al.characters(v.c, p):
        name = al.TYPE.get((p, h, el))
        if not name or len(rows) >= int(most) or name not in (names or name).split(","):
            continue
        val, even = al.even(v.c, chi, p)
        c = v.c
        kq = next(q for q in range(p) if sum(val[c.top[t]] == q for t in c.top if c.name[t] == "Q") - sum(val[c.top[t]] == -q % p for t in c.top if c.name[t] == "Qb") == 3)
        tops = [t for t in v.cubic if (val[c.top[t[0]]], val[c.top[t[1]]], val[c.top[t[2]]]) == (kq, (-h - 4 * kq) % p, (h + 3 * kq) % p)]
        if not tops:
            continue
        net = sum(1 if val[i] == el else -1 if val[i] == -el % p else 0 for _, i in c.neutral) if p == 3 else 0
        r, b = reach(v, val, p, even, k, tops)
        rows.append({"symmetry": name, "net": int(net), "chi": chi.tolist(), "invariant": len(even), "flat with one component": al.flat_one(c, even), "without mass up to K vevs": r, "the same with the cubic top light, by H_u": b})
        print(key, name, net, len(even), {m: sum(z.values()) for m, z in r.items()}, r[k], "| top light", b, flush=True)
        old = json.loads(path.read_text()) if path.exists() else {}
        old[key + f" Z{p}"] = rows
        path.write_text(json.dumps(old, separators=(",", ":")).replace('}],"', '}],\n"') + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
