# ruff: noqa: E501
"""The same filters for the 78 contents and the 91 of a2cubed-wide, one torsion each (task a2cubed-filters-91).

Per entry: one-loop forces and cubic Yukawas (a2cubed_filters.py); every character of order 2 and 3 that is equal for the three families, has
W neutral and allows masses for all extra pairs, Yukawas and mu (own fast scan; labels of a2cubed_51_neutrinos_scan.Case); D = 0 with all hidden
generators and the whole extra group broken: one component per multiplet (a 'yes' is a proof), else least squares with every generator.
The signature is made of invariants: lattice case, group, and per multiplet Standard Model type, hidden dimension, |P_L|^2 and anomalous charge.
Run: python FILE run OUT.json KEYS|old|wide     python FILE table OUT.json     python FILE count OUT.json
"""

import hashlib
import json
import sys
import time
from collections import Counter
from pathlib import Path

import a2cubed_51_neutrinos_scan as sc
import a2cubed_check_models as cm
import a2cubed_filters as fl
import a2cubed_filters_second as se
import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

CONJ = {"Q": "Qb", "u": "ub", "d": "db", "L": "H", "e": "eb"}
TYPE = {(2, 1, 0): "matter parity", (3, 1, 1): "B+L-2Y", (3, 2, 2): "B+L-2Y", (3, 1, 2): "baryon triality", (3, 2, 1): "baryon triality"}


def types(c):
    """{type (l1, l2, 2T, 6Y): components}, with the Standard Model and not its conjugate."""
    sm = c.m.sm if np.array_equal(c.y, c.m.sm[:, 3]) else np.c_[c.m.sm[:, 1], c.m.sm[:, 0], c.m.sm[:, 2], -c.m.sm[:, 3]]
    out = {}
    for i in c.top.values():
        out.setdefault(tuple(int(v) for v in sm[i]), []).append(i)
    return out


def characters(c, p, block=1 << 16):
    """[(chi, h, l)] with X(Q) = 0 after a hypercharge shift: three equal families, every extra pair can weigh, Yukawas and mu allowed."""
    ty = types(c)
    fam = {(0, 1, 1, 1): "Q", (1, 0, 0, -4): "u", (1, 0, 0, 2): "d", (0, 0, 0, 6): "e", (0, 0, 1, -3): "L"}
    bar = lambda t: (t[1], t[0], t[2], -t[3])  # noqa: E731
    rows = [*c.smr, c.co[ty[0, 1, 1, 1][0]].tolist()]
    for t in fam:
        if bar(t) not in ty and len(ty[t]) == 3:                      # three fields and no partner: they must agree
            rows += [(c.co[i] - c.co[ty[t][0]]).tolist() for i in ty[t][1:]]
    ns = sc.nullspace(rows, p)
    n = len(ns)
    pairs = [(t, bar(t)) for t in fam] + [(t, bar(t)) for t in ty if t not in fam and bar(t) not in fam and any(t) and t >= bar(t)]
    pairs.sort(key=lambda z: len(ty.get(z[0], [])) + len(ty.get(z[1], [])))
    f32 = {t: c.co[i].T.astype(np.float32) for t, i in ty.items()}
    neutral = c.co[[i for _, i in c.neutral]].T.astype(np.float32)

    def cnt(chi, t):
        if t not in ty:
            return np.zeros((len(chi), p), int)
        x = np.rint(chi @ f32[t]).astype(np.int64) % p
        return np.stack([(x == v).sum(1) for v in range(p)], 1)
    back, out = (-np.arange(p)) % p, []
    for lo in range(0, p**n, block):
        d = np.array(np.unravel_index(np.arange(lo, min(p**n, lo + block)), (p,) * n)).T
        if p == 3:
            first = np.where(d.any(1), d[np.arange(len(d)), (d != 0).argmax(1)], 0)
            d = d[first == 1]
        chi = (d @ ns % p).astype(np.float32)
        net = {}
        for t, b in pairs:
            if not len(chi):
                break
            z = cnt(chi, t) - (cnt(chi, b)[:, back])
            ok = (z.max(1) == 3) & (np.abs(z).sum(1) == 3) if t in fam else ~z.any(1)
            chi, net = chi[ok], {k: v[ok] for k, v in net.items()}
            if t in fam:
                net[fam[t]] = z[ok].argmax(1)
        if not len(chi):
            continue
        k = net["Q"]
        u, dd, e, el = (net["u"] + 4 * k) % p, (net["d"] - 2 * k) % p, (net["e"] - 6 * k) % p, (net["L"] + 3 * k) % p
        h = -u % p
        hh = cnt(chi, (0, 0, 1, 3))
        ok = (dd == h) & (e == (h - el) % p) & (hh[np.arange(len(chi)), (h + 3 * k) % p] > 0) & ((h != 0) | (el != 0))
        ok &= (np.rint(chi @ neutral).astype(np.int64) % p == 0).sum(1) >= c.rk - 4
        out += [(chi[i].astype(int), int(h[i]), int(el[i])) for i in np.flatnonzero(ok)]
    return out


def even(c, chi, p):
    v = c.co @ chi % p
    return v, [(k, i) for k, i in c.neutral if not v[i]]


def flat_one(c, ev, tries=40):
    """One component per multiplet: True is a proof."""
    if len(ev) < c.rk - 4 or np.linalg.matrix_rank(c.a[[i for _, i in ev]], 1e-8) < c.rk - 4:
        return None
    return bool(c.flat(ev, tries))


def flat_all(c, ev):
    a = c.a[[i for _, i in ev]].T
    if linprog(np.zeros(len(ev)), A_eq=a, b_eq=-c.t, bounds=(0, None), method="highs").status:
        return False
    if len({k[0] for k, _ in ev}) == len(ev):                          # nothing to gain from more components
        return False
    r = se.full_dflat(c, ev, 8)
    return r["directions broken in them, most"] == r["of"]


def tops(c, y, v, p, h, el):
    """(y_t / g of the cubic tops with the light phases, of them how many share Q with a cubic Q d H_d of the light phases)."""
    ph = lambda k: int(v[c.top[tuple(k)]])  # noqa: E731
    k = next(q for q in range(p) if sum(ph(z) == q for z in c.name if c.name[z] == "Q") - sum(ph(z) == -q % p for z in c.name if c.name[z] == "Qb") == 3)
    want = k, (-h - 4 * k) % p, (h + 3 * k) % p
    ys, qs = set(), set()
    for hu, z in y["top"]:
        for q, u, s in z:
            if (ph(q), ph(u), ph(hu)) == want:
                ys.add(s)
                qs.add(tuple(q))
    bot = sum(tuple(q) in qs and ph(d) == (h + 2 * k) % p and ph(l1) == (-h - 3 * k) % p for q, d, l1 in y["down"])
    return sorted(ys, reverse=True), bot


def signature(c, st):
    f = c.m.f
    t = np.array(f.t, float)
    z = sorted((tuple(map(str, m["types"])), m["hdim"], round(float(f.lat.ip(m["high"][0], m["high"][0])) / 432**2, 4), round(float(f.lat.ip(m["high"][0], t)) / 432**2, 4)) for m in f.mult)
    g = sorted(len(r) for r in rootsystems(f))
    return {"coarse": [g, sorted(Counter(tuple(map(str, m["types"])) for m in f.mult).items())], "fine": hashlib.sha256(json.dumps([c.rk, g, z], default=str).encode()).hexdigest()[:12],
            "|t|^2": round(float(f.lat.ip(t, t)) / 432**2, 3)}


def rootsystems(f):
    left, out = [np.asarray(r) for r in f.roots], []
    while left:
        comp, new = [], [left.pop()]
        while new:
            comp += new
            new, left = ([r for r in left if any(abs(f.lat.ip(r, x)) > 1e-3 for x in new)], [r for r in left if not any(abs(f.lat.ip(r, x)) > 1e-3 for x in new)])
        out.append(comp)
    return out


def entry(key):
    t0 = time.time()
    c = se.case(key)[0]
    st = rt.Study(c.m.f)
    r = {"singlets": len(c.neutral), "forces": fl.forces(st), "yukawas": fl.yukawas(st), "signature": signature(c, st)}
    r["Standard Model a factor"] = not r["forces"]["vectors"]
    y = r["yukawas"]
    y["down"] = [[list(a) for a in k] for k in st.triples(st.Q, st.comps((1, 0, 0, 2)), st.comps((0, 0, 1, -3)))]
    r["symmetries"] = {}
    slow = 0
    for p in (3, 2):
        for chi, h, el in characters(c, p):
            name = TYPE.get((p, h, el))
            if not name:
                continue
            v, ev = even(c, chi, p)
            top, bot = tops(c, y, v, p, h, el)
            z = Counter(int(v[i]) for _, i in c.neutral)
            net = z[el] - z[-el % 3] if p == 3 else 0
            s = r["symmetries"].setdefault(name, {})
            one = flat_one(c, ev)
            how = "one component" if one else None
            if one is False and (p == 3 or (slow < 12 and top and not any("D = 0" in k and "top" in k for k in s))):
                slow += p == 2
                how = "all generators" if flat_all(c, ev) else None
            k = ("D = 0" if how else "not flat") + (", top" if top else "") + (f", net {net}" if p == 3 else "")
            q = s.setdefault(k, {"characters": 0, "y_t / g": [], "bottom with that Q": 0, "chi": []})
            q["characters"] += 1
            q["y_t / g"] = sorted({*q["y_t / g"], *top}, reverse=True)
            q["bottom with that Q"] += bot > 0
            if how:
                q["how"] = sorted({*q.get("how", []), how})
                if len(q["chi"]) < 40:
                    q["chi"].append(chi.tolist())
    r["seconds"] = round(time.time() - t0)
    return r


def main(mode, out, keys=""):
    p = Path(out)
    res = json.loads(p.read_text()) if p.exists() else {}
    if mode != "run":
        return {"table": table, "count": count}[mode](res)
    if keys == "old":
        keys = [str(i) for i in range(78)]
    elif keys == "wide":
        d = json.loads((se.DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
        keys = [e["key"] for e in d["models"] if all(e["passes [P<=18, F3, F4, F5]"])]
    else:
        keys = keys.split(",")
    for k in keys:
        if k in res:
            continue
        r = res[k] = entry(k)
        print(k, r["seconds"], "s", f"{cm.memory():.0f} MB", r["forces"]["P"], {a: {b: z["characters"] for b, z in s.items()} for a, s in r["symmetries"].items()}, flush=True)
        p.write_text("{" + ",\n".join(json.dumps(a) + ":" + json.dumps(b, default=lambda x: x.item(), separators=(",", ":")) for a, b in res.items()) + "}\n")


def verdict(r):
    """{'forces a', 'forces b': [chosen, light vector?] or None, 'top', 'Z3', 'Z3 + top', 'parity', 'parity + top', 'a', 'b'}."""
    f, s = r["forces"], r["symmetries"]

    def force(fl_):
        for tag in ("", ", light vector"):
            z = f.get(fl_ + tag, {})
            if z.get("miss at 1 TeV", 9) <= 0.5:
                return [z["chosen"][0] if z["chosen"] else 99, bool(tag), z["m_S up to"]]
        return None

    def has(names, top):
        o = []
        for n in names:
            for k, z in s.get(n, {}).items():
                net = int(k.split("net ")[1]) if "net" in k else 1
                if k.startswith("D = 0") and (", top" in k or not top) and (n != "B+L-2Y" or net > 0):
                    o.append((n, net if n != "matter parity" else 0, z["characters"], z["y_t / g"], z["bottom with that Q"]))
        return o
    z3 = ("baryon triality", "B+L-2Y")
    v = {"forces a": force("protected"), "forces b": force("parity"), "top": r["yukawas"]["H_u of rank 1"] > 0,
         "Z3": has(z3, False), "Z3 + top": has(z3, True), "parity": has(("matter parity",), False), "parity + top": has(("matter parity",), True)}
    v["a"] = bool(v["Z3 + top"] and v["forces a"])
    v["b"] = bool(not v["a"] and v["parity + top"] and v["forces b"])
    return v


def table(res):
    print("| entry | pairs | singlets | forces, Z3 | forces, parity | y_t / g | bottom | Z3 with D = 0 (characters; * with top) | parity with D = 0 (top) | class |\n|---|---|---|---|---|---|---|---|---|---|")
    for k, r in res.items():
        v, f, y = verdict(r), r["forces"], r["yukawas"]
        fo = lambda z, t, f=f: f"{z[0] if z[0] < 99 else '> all'}{' with light vector' if z[1] else ''}; {z[2]:.0e}" if z else f"miss {f[t]['miss at 1 TeV']:.1f}"  # noqa: E731
        b = "cubic, same Q" if y["Q d L cubic with the Q of a top"] else "cubic, other Q" if y["Q d L cubic"] else f"order {y.get('Q_top d L')}" if y["H_u of rank 1"] else "no cubic"
        z3 = Counter()
        for n, net, c, t, _ in v["Z3"]:
            z3[f"{'BT' if n[0] == 'b' else 'B+L-2Y'}({net}){'*' if t else ''}"] += c
        print(f"| {k}{'' if r['Standard Model a factor'] else ' (G)'} | {' '.join(f'{n}{t}' for t, n in f['pairs'].items())} | {r['singlets']} | {fo(v['forces a'], 'protected')} | {fo(v['forces b'], 'parity')} |",
              f"{', '.join(map(str, y['y_t / g'])) or 'no'} | {b} | {', '.join(f'{c} {n}' for n, c in z3.items()) or '-'} | {'top' if v['parity + top'] else 'yes' if v['parity'] else '-'} | {'a' if v['a'] else 'b' if v['b'] else ''} |")


def count(res):
    V = {k: verdict(r) for k, r in res.items()}
    groups = {}
    for k, r in res.items():
        ch = sorted((n, z, x["characters"]) for n, s in r["symmetries"].items() for z, x in s.items())
        groups.setdefault(json.dumps([r["signature"]["fine"], r["yukawas"]["Q, u, H_u"], r["yukawas"]["couplings"], r["yukawas"]["y_t / g"], ch]), []).append(k)
    print("entries", len(res), "distinct", len(groups), "repeated:", [g for g in groups.values() if len(g) > 1])
    sets = {"all": list(res), "78": [k for k in res if k.isdigit()], "91": [k for k in res if not k.isdigit()], "distinct": [g[0] for g in groups.values()]}
    tests = {"forces, light triplets": lambda v: v["forces a"], "  without light vector": lambda v: v["forces a"] and not v["forces a"][1],
             "forces, d and u above 1e16": lambda v: v["forces b"], "  without light vector, d and u above 1e16": lambda v: v["forces b"] and not v["forces b"][1],
             "  4 chosen or fewer, no light vector": lambda v: v["forces b"] and not v["forces b"][1] and v["forces b"][0] <= 4,
             "cubic top": lambda v: v["top"], "Z3 with D = 0": lambda v: v["Z3"], "Z3 with D = 0 and top": lambda v: v["Z3 + top"], "Z3 with D = 0 and forces": lambda v: v["Z3"] and v["forces a"],
             "parity with D = 0": lambda v: v["parity"], "parity with D = 0 and top": lambda v: v["parity + top"], "parity with D = 0 and forces": lambda v: v["parity"] and v["forces b"],
             "(a)": lambda v: v["a"], "(a) without light vector": lambda v: v["a"] and not v["forces a"][1], "(b)": lambda v: v["b"], "(b) without light vector": lambda v: v["b"] and not v["forces b"][1],
             "(b) 4 chosen or fewer, no light vector": lambda v: v["b"] and not v["forces b"][1] and v["forces b"][0] <= 4, "(b) 4 chosen or fewer": lambda v: v["b"] and v["forces b"][0] <= 4}
    for n, t in tests.items():
        print(f"{n:45s}", {s: sum(bool(t(V[k])) for k in ks) for s, ks in sets.items()})
    for x, w in (("a", "forces a"), ("b", "forces b")):
        print(x, "chosen masses:", sorted(Counter((V[k][w][0], "light vector" if V[k][w][1] else "") for k in sets["distinct"] if V[k][x]).items()))
        for k in sorted((k for k in res if V[k][x]), key=lambda k: (V[k][w][1], V[k][w][0], res[k]["forces"]["P"])):
            print("  ", k, V[k][w], "pairs", res[k]["forces"]["P"], V[k]["Z3 + top" if x == "a" else "parity + top"])


if __name__ == "__main__":
    main(*sys.argv[1:])
