# ruff: noqa: E501
r"""Cubic couplings of the heavy pairs of d quarks against the cubic Yukawas, content by content (task d-couplings).  Whole numbers and exact sizes; no coefficient is drawn.

W = g_st C phi1 phi2 phi3 with unit-norm fields.  Every product of three fields with Standard Model charge (and at most one neutral field) is tested with the selection rules (e62f_set_rules.Content.allowed);
the size is C = y / (g sqrt 2) of a2cubed_filters.strength, written as 2^(-n/6).  One line per triple of multiplets of colour x weak x hidden group: one coefficient per hidden invariant.
Classes of the fields for every character of relations-3 kept by relations4_light, in units of theta modulo hypercharge: light matter 1, Higgs pair 0, W 2.

terms     KEYS OUT.json              the list (labels: D_LABELS directory, files L_KEY.pkl; definitions written there as def_KEY.json when the content is one of other_torsions.py)
table     TERMS.json OUT.json CACHE HIDDEN KEYS [MOST (0: no degrees)]     cubics by role, localisation and least degrees for every character: those of relations-3 (class of W of order 3, pattern {Q}), or, for a content without
                                    them, the proton symmetries of its label file (matter parity, B + L - 2Y, baryon triality)

Roles.  T: field d that the symmetry lets couple to Q L and u d of the light families; Tb: field db that it lets couple to Q Q and u e.  Channel A = exchange of T, (Q L)(u d)*; channel B = exchange of Tb, (Q Q)(u e)*.
Localisation: from the class of a family with n fields at most n - 2 fields can be left out of the space of the first two families.  `avoid` looks for a choice, field by field, that leaves those families
without any cubic to T or Tb (all four lists), or that closes both channels (one end of each is enough).  Least degree: vevs that go with a coupling, every field of class 0 on: a lower bound for every vacuum
with that symmetry (relations4_minors.Degrees).
"""

import contextlib
import io
import itertools
import json
import os
import sys
import tempfile
from collections import defaultdict
from math import log2, sqrt
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
SCR = os.environ.get("D_LABELS", "/tmp/relations-3")
NEW = {"M1": "551D40AD725A", "M2": "0D0A9B9832EE", "M3": "B565D9970A05", "M7": "0EF54B38C4FD", "M9": "A2875013B181:0:2", "M11": "5FFD60EB0115", "M15": "3D9BBDB6B447", "M16": "B5D572C08D8E"}
KINDS = {"Q u H": ("Q", "u", "H"), "Q d L": ("Q", "d", "L"), "L e L": ("L", "L", "e"), "Q Q db": ("Q", "Q", "db"), "u e db": ("u", "e", "db"), "u d d": ("u", "d", "d"),
         "d db 1": ("d", "db", "1"), "Q Qb 1": ("Q", "Qb", "1"), "u ub 1": ("u", "ub", "1"), "e eb 1": ("e", "eb", "1"), "L H 1": ("L", "H", "1"), "Qb db H": ("Qb", "db", "H")}


def cubics(m):
    """{kind: [triples of components]}, all rules."""
    by = defaultdict(list)
    for j, t in enumerate(m.type):
        by[t].append(j)
    return {k: sorted({tuple(sorted(f)) for f in itertools.product(*(by[x] for x in t)) if m.c.allowed(f)}) for k, t in KINDS.items()}


def engine(key):
    """The content in the engine that knows the sizes."""
    import a2cubed_rank_fields as rf
    import allorders_labels as al

    one = Path(SCR) / f"def_{key}.json"
    with tempfile.TemporaryDirectory() as d:
        if one.exists():
            x = json.load(open(one))
            m, p = x["models"][0], Path(d) / "defs.json"
            p.write_text(json.dumps({"cases": x["cases"], "models": [m] * 21}), encoding="utf8")
        else:
            import m13_labels as ml
            m = ml.model(key)
            p = al.defs(m, d)
        return rf.load(str(p), 0, m["order"], m["torsion"])


def sizes(f, m, cub):
    """[{kind, fields, C, n}], one per triple of multiplets: C = 2^(-n/6)."""
    import a2cubed_filters as fl

    out = []
    for k, v in cub.items():
        best = defaultdict(list)
        for t in v:
            c = [m.c.comp[j] for j in t]
            best[tuple(x[0] for x in c)].append((fl.strength(f, [x[0] for x in c], [x[1] for x in c]) / sqrt(2), t))
        for _, w in sorted(best.items()):
            y, t = max(w, key=lambda z: z[0])
            n = -6 * log2(y)
            assert abs(n - round(n)) < 1e-6, (k, t, y)
            order = sorted(t, key=lambda j: KINDS[k].index(m.type[j]))
            out.append({"kind": k, "fields": [f"{m.type[j]}{m.c.name[j]}" for j in order], "C": round(y, 6), "n": round(n), "components": len(w)})
    return out


def labels(key):
    from generic_count_lib import Model
    p = Path(SCR) / f"L_{key}.pkl"
    if not p.exists():
        import allorders_labels as al
        import m13_labels as ml
        al.model = ml.model
        with contextlib.redirect_stdout(io.StringIO()):
            al.main(key, str(p))
    return Model(str(p))


def terms(keys, out):
    res = json.load(open(out)) if os.path.exists(out) else {}
    for key in keys.split(","):
        key = NEW.get(key, key)
        m = labels(key)
        cub = cubics(m)
        res[key] = {"fields": {t: [m.c.name[j] for j, x in enumerate(m.type) if x == t] for t in sorted(set(m.type)) if t != "1"}, "cubics": sizes(engine(key), m, cub)}
        print(key, {t: len(v) for t, v in res[key]["fields"].items()})
        for r in res[key]["cubics"]:
            print("  ", r["kind"], *r["fields"], r["C"], r["n"], r["components"], flush=True)
        json.dump(res, open(out, "w"), indent=0)


Y6 = {"Q": 1, "u": -4, "d": 2, "L": -3, "e": 6, "H": 3, "Qb": -1, "ub": 4, "db": -2, "eb": -6}


def characters(key, m, cache, hidden):
    """[(name, phase of every component, order, phase of W, phases of Q u d L e of the families, phase of H_u, of H_d, class-0 neutral fields, copies)]"""
    from relations3_order9 import Content
    from relations4_light import judge, left

    out = []
    cs = next((r for r in map(json.loads, open(cache)) if r["key"] == key), None)
    h = next((r for r in map(json.loads, open(hidden)) if r["key"] == key), None)
    if cs and h:
        c = Content(cs)
        for z in h["kept"]:
            x, q = np.array(z["x"]), z["classes"]
            if z["D"] != "every charge broken" or z["free"] < len(z["class t"]) or z["from K"] != {"Q": 1} or judge(left(c, x), q)[0] != "kept":
                continue
            v = (c.co[:, c.free] @ x + 3 * c.s * c.co[:, c.tors[0]]) % 9
            s = next(s for s in range(9) if all((a - 6 - s * Y6[k]) % 9 == 0 for k, a in zip("QudLe", q, strict=False)) and (q[5] - 3 * s) % 9 == 0)
            w = (v - s * np.array([Y6.get(t, 0) for t in m.type])) % 9
            assert not (w % 3).any()
            out.append(("order 3, W charged, pair Q from K", tuple(int(a) for a in w // 3 * 2 % 3), 3, 2, (1,) * 5, 0, 0, tuple(sorted(z["zero"]))))
    if not out:
        for z in m.d["classes"]:
            if z["flat"]:
                c = m.d["chars"][z["first"]]
                f, p = c["phases"], c["order"]
                out.append((c["symmetry"], tuple(c["field"]), p, 0, tuple(f[k] for k in "QudLe"), f["Hu"], f["Hd"], tuple(j for j in m.one if c["field"][j] == 0)))
    seen = {}
    for o in out:
        seen.setdefault(o, 0)
        seen[o] += 1
    return [(*o, n) for o, n in seen.items()]


def avoid(lists, room):
    """Every minimal set of fields to leave out so that no term of the lists has only fields left in (T, Tb do not count); room: {kind: most fields left out}."""
    terms = [t for x in lists for t in x]
    pool = sorted({f for t in terms for f in t})
    out = []
    for n in range(len(pool) + 1):
        for s in map(set, itertools.combinations(pool, n)):
            if all(set(t) & s for t in terms) and all(sum(k == kind(f) for f in s) <= r for k, r in room.items()) and not any(set(o) <= s for o in out):
                out.append(sorted(s))
    return out


def kind(f):
    return f.rstrip("0123456789.")


def path(full, F, nm, big):
    """Least number of vevs in the exchange of one T (channel A) or one Tb (channel B), masses not counted: every light field; and with the third family taken out, for every choice of it by least degree:
    top = entry of least degree of the up matrix, b = least entry of the down matrix in the row of that Q; a field of the third family enters a light one with the extra
    vevs of the off-diagonal Yukawa in its row or column.  `any`: the two ends on different triplets, joined by the mass matrix."""
    def least(x, y, mix):
        a, b = ((full[k] + np.array([mix.get(j, 0) for j in F[z[0]]])[:, None, None] + np.array([mix.get(j, 0) for j in F[z[1]]])[None, :, None]).min((0, 1), initial=big) for k, z in (x, y))
        one = min(a + b, default=2 * big), min(a, default=big) + min(b, default=big)
        return {"same triplet": None if one[0] >= big else int(one[0]), "any two": None if one[1] >= big else int(one[1]), "each triplet": [None if v >= big else int(v) for v in a + b]}

    A, B = (("T Q L", "QL"), ("T u d", "ud")), (("Tb Q Q", "QQ"), ("Tb u e", "ue"))
    out = [{"third family": None, "A": least(*A, {}), "B": least(*B, {})}]
    up, down = full["up"].min(2, initial=big), full["down"].min(2, initial=big)
    for i, j in np.argwhere(up == up.min()):
        for k in np.flatnonzero(down[i] == down[i].min()) if down[i].min() < big else []:
            q, u, d = F["Q"][i], F["u"][j], F["d"][k]
            o = lambda v, x: min((max(0, y - v[x]) for z, y in enumerate(v) if z != x), default=big)  # noqa: E731
            mix = {q: min(o(up[:, j], i), o(down[:, k], i)), u: o(up[i], j), d: o(down[i], k)}
            out.append({"third family": [nm[q], nm[u], nm[d]], "degrees of top and bottom": [int(up[i, j]), int(down[i, k])], "vevs in the admixture of a light family": {nm[f]: int(min(v, 99)) for f, v in mix.items()},
                        "A": least(*A, mix), "B": least(*B, mix), "without admixture: A, B": [least(*z, dict.fromkeys((q, u, d), big)) for z in (A, B)]})
    return out


def table(terms_file, out, cache, hidden, keys, most="2"):
    from relations4_minors import BIG, Degrees, higgs

    data, res = json.load(open(terms_file)), json.load(open(out)) if os.path.exists(out) else {}
    for key in keys.split(","):
        key = NEW.get(key, key)
        m, rows = labels(key), {}
        nm = [f"{t}{n}" for t, n in zip(m.type, m.c.name, strict=True)]
        at = {n: j for j, n in enumerate(nm)}
        for sym, ph, p, tau, fam, hu, hd, zero, copies in characters(key, m, cache, hidden):
            fam = dict(zip("QudLe", fam, strict=True))
            of = lambda k, v, ph=ph, p=p, m=m: [j for j, t in enumerate(m.type) if t == k and (ph[j] - v) % p == 0]  # noqa: E731
            F = {k: of(k, v) for k, v in fam.items()}
            T, Tb = of("d", tau - fam["Q"] - fam["L"]), of("db", tau - 2 * fam["Q"])
            if (tau - fam["u"] - fam["d"] - (tau - fam["Q"] - fam["L"])) % p:   # the two ends of an exchange never see the same field: no channel, at any degree
                assert (fam["u"] + fam["e"] - 2 * fam["Q"]) % p
                old = next((r for r in rows.values() if r["symmetry"] == sym), None)
                if old:
                    old["characters with these cubics"] += copies
                else:
                    rows[len(rows)] = {"symmetry": sym, "characters with these cubics": copies, "both channels": "forbidden by the symmetry at every degree"}
                continue
            Hu, Hd = of("H", hu), of("L", hd)
            assert (fam["u"] + fam["e"] - 2 * fam["Q"]) % p == 0
            sets = {"up": (F["Q"], F["u"], Hu), "down": (F["Q"], F["d"], Hd), "lepton": (F["L"], F["e"], Hd), "T Q L": (F["Q"], F["L"], T), "T u d": (F["u"], F["d"], T), "Tb Q Q": (F["Q"], F["Q"], Tb), "Tb u e": (F["u"], F["e"], Tb)}
            cub = {k: [] for k in sets}
            for r in data[key]["cubics"]:
                j = [at[f] for f in r["fields"]]
                for k, s in sets.items():
                    if any(all(a in b for a, b in zip(q, s, strict=True)) for q in itertools.permutations(j)):
                        q = next(q for q in itertools.permutations(j) if all(a in b for a, b in zip(q, s, strict=True)))
                        cub[k].append([*(nm[a] for a in q), r["n"]])
            trip = {k: [t[:2] for t in cub[k]] for k in ("T Q L", "T u d", "Tb Q Q", "Tb u e")}
            room = {k: max(0, len(F[k]) - 2) for k in "QudLe"}
            all4 = avoid(trip.values(), room)
            best = []
            for a, b in itertools.product(("T Q L", "T u d"), ("Tb Q Q", "Tb u e")):
                best += [s for s in avoid([trip[a], trip[b]], room) if s not in best]
            best = [s for s in best if not any(set(o) < set(s) for o in best)]
            yuk = [(k, t) for k in ("up", "down", "lepton") for t in cub[k]]
            shield = []
            for k in trip:
                for t in cub[k]:
                    shield.append({"coupling": t[:3], "n": t[3], "Yukawas that share a field": [{"field": f, "Yukawa": y[:3], "C over C of the Yukawa = 2^(x/6), x": y[3] - t[3]} for f in t[:2] for _, y in yuk if f in y[:2]]})
            same = json.dumps([cub, [nm[j] for j in T], [nm[j] for j in Tb], sym])
            if sum(json.dumps([r["cubics"], r["T"], r["Tb"], r["symmetry"]]) == same for r in rows.values() if "cubics" in r) >= max(1, int(most)) and most != "0":    # degrees for MOST characters with the same cubics
                next(r for r in rows.values() if "cubics" in r and json.dumps([r["cubics"], r["T"], r["Tb"], r["symmetry"]]) == same)["characters with these cubics"] += copies
                continue
            brief = {"symmetry": sym, "characters with these cubics": copies, "class-0 neutral fields": len(zero), "fields of the class of a family": {k: len(v) for k, v in F.items()}, "T": [nm[j] for j in T], "Tb": [nm[j] for j in Tb],
                     "cubics": cub, "left out: no cubic to any triplet": all4, "left out: both channels closed": best}
            if most == "0":                                                     # whole numbers of the cubics only
                same = next((r for r in rows.values() if "cubics" in r and all(r[k] == brief[k] for k in ("symmetry", "cubics", "T", "Tb"))), None)
                if same:
                    same["characters with these cubics"] += copies
                else:
                    rows[len(rows)] = brief
                continue
            g = Degrees(m, list(zero))
            deg, full = {}, {}
            cost = higgs(m, g, Hu, "L"), higgs(m, g, Hd, "H")
            for k, (a, b, c) in sets.items():
                h = cost[0] if k == "up" else cost[1] if k in ("down", "lepton") else {}
                d = full[k] = np.array([[[min(BIG, g(i, j, z) + (0 if k[0] == "T" else h.get(z, BIG))) if z not in (i, j) else BIG for z in c] for j in b] for i in a], float).reshape(len(a), len(b), len(c))
                d = d.min(2, initial=BIG)
                deg[k] = {nm[i]: {nm[j]: None if d[x, y] >= BIG else int(d[x, y]) for y, j in enumerate(b)} for x, i in enumerate(a)}
            row = {"symmetry": sym, "characters with these cubics": copies, "class-0 neutral fields": len(zero), "fields of the class of a family": {k: [nm[j] for j in v] for k, v in F.items()}, "T": [nm[j] for j in T], "Tb": [nm[j] for j in Tb],
                   "Hu, Hd class": [[nm[j] for j in Hu], [nm[j] for j in Hd]], "cubics": cub, "products tried": {k: len(a) * len(b) * len(c) for k, (a, b, c) in sets.items()},
                   "families without any cubic to a triplet": {k: [nm[j] for j in v if not any(nm[j] in t for x in trip.values() for t in x)] for k, v in F.items()},
                   "left out: no cubic to any triplet": all4, "left out: both channels closed": best, "channel A open at cubic order": bool(trip["T Q L"] and trip["T u d"]), "channel B": bool(trip["Tb Q Q"] and trip["Tb u e"]),
                   "shield": shield, "least vevs in the components of the light H_u and H_d": [{nm[j]: int(v) for j, v in h.items() if v < BIG} for h in cost], "least degrees (Yukawas with the Higgs component)": deg, "path": path(full, F, nm, BIG), "undecided": g.late}
            rows[len(rows)] = row
            print(key, sym, copies, "T", len(T), "Tb", len(Tb), {k: len(v) for k, v in F.items()}, "cubics", {k: len(v) for k, v in cub.items()}, "| no cubic", all4[:4], "| channels closed", best[:4], "|", row["least vevs in the components of the light H_u and H_d"], *row["path"], sep="\n   ", flush=True)
        res[key] = list(rows.values())
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    {"terms": terms, "table": table}[sys.argv[1]](*sys.argv[2:])
