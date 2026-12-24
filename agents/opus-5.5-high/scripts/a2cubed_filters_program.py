# ruff: noqa: E501
"""One integer programme that asks at the same time for F = 0, D = 0, the masses of the extra pairs and a light H_u with a cubic top (a2cubed-filters-91).

Per symmetry and per cubic coupling Q u H_u of the light phases. Unknowns: which invariant fields are on (one component per hidden multiplet)
and their |v|^2. D = 0 with the Fayet-Iliopoulos term. No term of W with up to KF + 1 fields may have all its legs but one on. A pair (i, j) can
weigh if some term with at most KM vevs has all its vevs on; a matching covers every pair except the missing ones, which are minimised.
The H_u of the top is left out of the matching; with 'mu' its own mass terms with up to KM vevs are counted as one more miss.
Sets that leave a U(1) are cut and the programme runs again. Term by term: cancellations between terms are not used, and determinants are generic.
Run: python FILE KEY OUT.json P SECONDS [KF = 5] [KM = 4] [names of symmetries, comma] [most characters] [loose: several components of one
hidden multiplet allowed, D terms of the hidden roots ignored: only a 'no' means something] [KY = 2]
With KY the H_d left light must have Q_top d H_d and some L L e with at most KY vevs (each missing one counts 6, a pair 1 to 2).
"""

import json
import sys
import time
from collections import defaultdict

import a2cubed_51_check_rules as ru
import a2cubed_filters_all as al
import a2cubed_filters_protect as pr
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

PAIRS = {"Qb Q": 1.0, "db d": 1.0, "ub u": 1.5, "eb e": 1.5, "H L": 1.5, "W3 W3": 1.0, "octet octet": 1.0, "Xb X": 2.0, "sixb six": 1.0}


class Rows:
    def __init__(self):
        self.i, self.j, self.v, self.lo, self.hi = [], [], [], [], []

    def add(self, terms, lo, hi):
        n = len(self.lo)
        for j, v in terms:
            self.i.append(n)
            self.j.append(j)
            self.v.append(v)
        self.lo.append(lo)
        self.hi.append(hi)


def minimal(sets):
    out = []
    for s in sorted(set(sets), key=len):
        if not any(o <= s for o in out):
            out.append(s)
    return out


def yukawas(v, val, p, even, top, ky):
    """For every H_d that may stay light with this H_u: supports of Q_top d H_d and of some L L e with it, at most ky vevs."""
    comps = [v.ru.neutral[a] for a, _ in even]
    ix = {j: n for n, j in enumerate(comps)}
    f = ru.Finder(v.ru, comps, (ky + 1) // 2)
    lq, lt, out = ru.legs(v.ru, "Q d L"), ru.legs(v.ru, "L L e"), {}

    def find(ids):
        return [frozenset(ix[q] for q in t) for m in range(ky + 1) for t in f.terms(ids, m)]
    for h, i in lq[2]:
        if (val[v.c.top[h]] + val[v.c.top[top[2]]]) % p:
            continue
        b = [s for d, j in lq[1] for q, k in lq[0] if q == top[0] and (val[v.c.top[d]] + val[v.c.top[q]] + val[v.c.top[h]]) % p == 0 for s in find([k, j, i])]
        j = next(j for g, j in lt[1] if g == h)
        t = [s for g, k in lt[0] if g != h for e, n in lt[2] if (val[v.c.top[g]] + val[v.c.top[e]] + val[v.c.top[h]]) % p == 0 for s in find([k, j, n])]
        out[h] = minimal(b)[:200], minimal(t)[:200]
    return out


def supports(v, val, p, even, km):
    """{operator: {(row, column): minimal sets of invariant fields that give the entry with at most km vevs}} and the phase-allowed entries."""
    comps = [v.ru.neutral[a] for a, _ in even]
    ix = {j: n for n, j in enumerate(comps)}
    f = ru.Finder(v.ru, comps, (km + 1) // 2)
    out = {}
    for o in PAIRS:
        a, b = (r for r, _ in ru.OPS[o])
        if not v.ru.by.get(a) or not v.ru.by.get(b):
            continue
        x, y = ru.legs(v.ru, o)
        z = out[o] = {"rows": [k for k, _ in x], "columns": [k for k, _ in y], "sets": {}}
        for i, (k, ci) in enumerate(x):
            for j, (g, cj) in enumerate(y):
                if (val[v.c.top[k]] + val[v.c.top[g]]) % p:
                    continue
                s = [frozenset(ix[q] for q in t) for m in range(1, km + 1) for t in f.terms([ci, cj], m)]
                if s:
                    z["sets"][i, j] = minimal(s)[:400]
    return out


def solve(v, even, bad, sup, top, yuk, seconds, rng, mu, cuts, loose=False, low=0.02, big=30.0):
    n = len(even)
    a = v.a[[i for _, i in even]].T
    s0 = np.abs(v.t).max()
    c, up, whole = list(-1e-3 * rng.random(n)) + [0.0] * n, [1.0] * n + [big] * n, [1] * n + [0] * n
    r = Rows()

    def var(cost, hi=1.0, integer=0):
        c.append(cost)
        up.append(hi)
        whole.append(integer)
        return len(c) - 1
    for q, t in zip(a, v.t, strict=True):
        r.add([(n + i, float(z)) for i, z in enumerate(q) if abs(z) > 1e-12], -t / s0, -t / s0)
    for i in range(n):
        r.add([(n + i, 1), (i, -big)], -np.inf, 0)
        r.add([(n + i, 1), (i, -low)], 0, np.inf)
    mult = defaultdict(list)
    for i, (k, _) in enumerate(even):
        mult[k[0]].append(i)
    for z in mult.values():
        if len(z) > 1 and not loose:
            r.add([(i, 1) for i in z], 0, 1)
    for b in bad:
        r.add([(i, 1) for i in b], 0, len(b) - 1)
    for b in cuts:
        r.add([(i, 1) for i in b], 1, np.inf)
    zs, slack = {}, {}

    def zvar(s):
        if len(s) == 1:
            return next(iter(s))
        if s not in zs:
            zs[s] = var(0.0)
            for i in s:
                r.add([(zs[s], 1), (i, -1)], -np.inf, 0)
        return zs[s]
    q0, u0, hu = top
    for o, z in sup.items():
        rows = [i for i, k in enumerate(z["rows"]) if not (o == "H L" and k == hu)]
        col = [j for j, k in enumerate(z["columns"]) if not (o == "Qb Q" and k == q0) and not (o == "ub u" and k == u0)]
        ri, cj = defaultdict(list), defaultdict(list)
        for (i, j), sets in z["sets"].items():
            if i in rows and j in col:
                x = var(0.0)
                ri[i].append(x)
                cj[j].append(x)
                r.add([(x, -1)] + [(zvar(s), 1) for s in sets], 0, np.inf)
        need = min(len(z["rows"]) - (o == "H L"), len(z["columns"]))
        slack[o] = var(PAIRS[o], need)
        light = {}
        if o == "H L" and yuk:
            light = {z["columns"].index(h): var(0.0, 1.0, 1) for h in yuk}
            r.add([(x, 1) for x in light.values()], 1, 1)
            for b, name in enumerate(("bottom", "tau")):
                slack[name] = var(6.0)
                for h, y in yuk.items():
                    w = light[z["columns"].index(h)]
                    if frozenset() not in y[b]:
                        r.add([(w, -1), (slack[name], 1)] + [(zvar(t), 1) for t in y[b]], 0, np.inf)
        for e in ri.values():
            r.add([(x, 1) for x in e], 0, 1)
        for j, e in cj.items():
            r.add([(x, 1) for x in e] + ([(light[j], 1)] if j in light else []), 0, 1)
        r.add([(slack[o], 1)] + [(x, 1) for e in ri.values() for x in e], need, np.inf)
    if mu:
        g = var(0.7)
        i = sup["H L"]["rows"].index(hu)
        for s in minimal([s for (k, _), t in sup["H L"]["sets"].items() if k == i for s in t]):
            r.add([(j, 1) for j in s] + [(g, -1)], -np.inf, len(s) - 1)
    m = coo_matrix((r.v, (r.i, r.j)), shape=(len(r.lo), len(c))).tocsr()
    s = milp(np.array(c), integrality=np.array(whole), bounds=Bounds(np.zeros(len(c)), np.array(up)), constraints=LinearConstraint(m, r.lo, r.hi), options={"time_limit": seconds, "mip_rel_gap": 0.02})
    if s.x is None:
        return {"status": int(s.status)}
    on = [i for i in range(n) if s.x[i] > 0.5]
    return {"status": int(s.status), "on": on, "bound": round(float(s.mip_dual_bound), 2), "miss": {o: round(float(s.x[k])) for o, k in slack.items() if s.x[k] > 0.5},
            "mu below order": bool(mu and s.x[g] > 0.5), "|v|^2": [float(s.x[n + i]) for i in on]}


def main(key, out, p, seconds, kf=5, km=4, names="", most=99, loose="", ky=2):
    p, seconds, kf, km = int(p), float(seconds), int(kf), int(km)
    v = pr.Vac(key)
    c = v.c
    ty = [(chi, h, el) for chi, h, el in al.characters(c, p) if al.TYPE.get((p, h, el)) and (not names or al.TYPE[p, h, el] in names.split(","))]
    print(key, "cubic", v.cubic, "characters", len(ty), flush=True)
    rng, keep = np.random.default_rng(1), []
    for n, (chi, h, el) in enumerate(ty[:int(most)]):
        val, even = al.even(c, chi, p)
        z = [sum(1 if val[i] == el else -1 if val[i] == -el % p else 0 for _, i in c.neutral) if p == 3 else 0][0]
        kq = next(q for q in range(p) if sum(val[c.top[k]] == q for k in c.top if c.name[k] == "Q") - sum(val[c.top[k]] == -q % p for k in c.top if c.name[k] == "Qb") == 3)
        tops = [t for t in v.cubic if (val[c.top[t[0]]], val[c.top[t[1]]], val[c.top[t[2]]]) == (kq, (-h - 4 * kq) % p, (h + 3 * kq) % p)]
        head = [al.TYPE[p, h, el], "net", z, "invariant", len(even)]
        one = al.flat_one(c, even)
        if one is None or (not loose and not one) or not tops:
            print(n, *head, "no top" if not tops else "a U(1) never breaks" if one is None else "not flat with one component per multiplet", flush=True)
            continue
        bad, sup = v.fterms(even, kf), supports(v, val, p, even, km)
        print(n, *head, "sets forbidden by F = 0", len(bad), "| entries", {o: len(x["sets"]) for o, x in sup.items()}, flush=True)
        for top in tops:
            t0, cuts, yuk = time.time(), [], yukawas(v, val, p, even, top, int(ky)) if int(ky) else None
            for _ in range(40):
                s = solve(v, even, bad, sup, top, yuk, seconds, rng, True, cuts, bool(loose))
                if "on" not in s:
                    break
                on = [even[i][1] for i in s["on"]]
                w, sg, _ = np.linalg.svd(v.a[on].T)
                left = c.rk - 4 - int((sg > 1e-7).sum())
                s["U(1) left"], s["cuts"] = left, len(cuts)
                if not left:
                    break
                d = w[:, -left:]
                cuts.append([i for i, (_, j) in enumerate(even) if np.abs(v.a[j] @ d).max() > 1e-7])
                if not cuts[-1]:
                    break
            print("  ", top, {k: x for k, x in s.items() if k not in ("on", "|v|^2")}, "vevs", len(s.get("on", [])), f"{time.time() - t0:.0f} s", flush=True)
            if "on" in s and not s["U(1) left"]:
                rk = v.ranks(on, val, p, top[2])
                never = {k: z[1] - z[0] - (k == "L") for k, z in rk.items() if isinstance(z, list) and z[1] - z[0] - (k == "L") > 0}
                print("      massless at every order", never, {k: z for k, z in rk.items() if not isinstance(z, list)}, flush=True)
                keep.append({"symmetry": al.TYPE[p, h, el], "net": z, "H_u": top[2], "top": top[:2], "chi": chi.tolist(), "p": p, "miss": s["miss"], "mu below order": s["mu below order"], "bound": s["bound"],
                             "lack": never, "up rank": rk["up with this H_u"], "vevs": len(on), "set": [even[i][0] for i in s["on"]], "phases": {str(k): int(val[i]) for k, i in c.top.items()}, "|v|^2": s["|v|^2"]})
                keep.sort(key=lambda t: (sum(t["miss"].values()) + t["mu below order"] + (3 - min(3, t["up rank"])) + sum(t["lack"].values())))
                with open(out, "w", encoding="utf8") as f:
                    json.dump({"key": key, "KF": kf, "KM": km, "sets": keep[:12]}, f, default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
