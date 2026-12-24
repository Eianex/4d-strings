# ruff: noqa: E501
"""Cheap filters on three-family models of the A2^3 class, one line per model (task a2cubed-filters).

(a) forces, one loop, k = (2, 2, 10/3): least miss in 1/alpha with every mass free and least number of chosen masses for 0.5,
    for three floors of the coloured pairs; pairs eaten by broken vectors are taken off. A light extra vector counts -2 times its
    pair and is admitted only if D = 0 can hold with fields that do not see its root (linear programme).
(b) cubic Q u H_u with all rules: H_u directions of rank 1 and their y_t / g (R6741).   (c) Q d L: cubic or not, same Q or not.
(d) proton: stored characters of a2cubed_proton_sym.py (nothing is scanned here), classified by their phases.
Models: the 78 contents (a2cubed_definitions.json, torsion of a2cubed_proton_scan.jsonl) or the list of a2cubed_wide.json by key.
Run: python FILE known OUT.json [ROWS] | python FILE wide OUT.json [KEYS or "open"] [SCAN.jsonl]
     python FILE table OUT.json   (Markdown)
SCAN.jsonl: lines {"row": key, "kept": [[n, chi, grade], ...]} of a2cubed_proton_sym.py on the same torsion.
"""

import itertools
import json
import sys
import time
from collections import defaultdict
from math import log, pi, sqrt
from pathlib import Path

import a2cubed_check_models as cm
import a2cubed_lattices as al
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import a2cubed_rank_tests as rt
import a2cubed_wide_filters as wf
import numpy as np
from a2cubed_check_left import Left
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

DATA = Path(__file__).resolve().parents[1] / "data"
LAM = np.array([2, 3, -3])
DU = ((1, 0, 0, 2), (1, 0, 0, -4))
FLOORS = {"protected": lambda t: 2.5e3 if t[0] or t[1] else 1e3, "parity": lambda t: 1e16 if t in DU else 2.5e3 if t[0] or t[1] else 1e3,
          "strict": lambda t: 1e16 if t[0] or t[1] else 1e3}
A2 = np.kron(np.eye(3), np.array([[2, -1], [-1, 2]]))


# ---------------------------------------------------------------- (a)
def fit(items, ms, floor, whole=False, goal=0.5):
    """items: [(type, number, sign factor)]. Least miss (whole = False) or least number of chosen copies: (number, miss, {type: copies})."""
    best = None
    n = len(items)
    for x0 in np.arange(6, 20.1, 0.5):
        big = 5.27e17 * sqrt(4 * pi / x0)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi - rt.SUSY * log(big / ms) / 2 / pi
        b = np.array([f * rt.db(t) / 2 / pi for t, _, f in items]).reshape(-1, 3).T
        low = [floor(t) for t, _, _ in items]
        a1 = np.array([log(big / max(z, ms)) for z in low])
        a2 = np.array([max(0, log(max(z, ms) / z)) for z in low])
        num = np.array([k for _, k, _ in items], float)
        # variables: L1 (n), L2 (n), copies (n), x, miss
        g = np.c_[b, b * 2 / 3, np.zeros((3, n)), rt.K]
        z0, eye = np.zeros((n, n)), np.eye(n)
        cons = np.r_[np.c_[g, -np.ones(3)], np.c_[-g, -np.ones(3)], np.c_[eye, z0, -np.diag(a1), np.zeros((n, 2))], np.c_[z0, eye, -np.diag(a2), np.zeros((n, 2))]]
        rhs = np.r_[r, -r, np.zeros(2 * n)]
        lo = np.r_[np.zeros(3 * n), x0 - 0.25, 0]
        hi = np.r_[num * a1, num * a2, num, x0 + 0.25, goal if whole else 99]
        c = np.r_[np.zeros(2 * n), np.full(n, float(whole)), 0, 1e-3 if whole else 1]
        s = milp(c, constraints=LinearConstraint(cons, -np.inf, rhs), bounds=Bounds(lo, hi), integrality=np.r_[np.zeros(2 * n), np.full(n, int(whole)), 0, 0],
                 options={"time_limit": 10})
        if s.x is None:
            continue
        v = (round(float(s.x[2 * n:3 * n].sum())) if whole else 0, round(float(s.x[-1]), 3), {('' if f > 0 else 'vector ') + rt.name(t): round(k) for (t, _, f), k in zip(items, s.x[2 * n:3 * n], strict=True) if whole and k > 0.5})
        if best is None or v[:2] < best[:2]:
            best = v
    return best


def light_vectors(st):
    """{type: D = 0 possible with a root of this type unbroken}."""
    f, out = st.f, {}
    lat = f.lat
    a, b, w, _ = f.fr
    neutral = np.array([f.mult[i]["high"][c] for i, c in st.by[rt.ONE]])
    every = {tuple(x) for m in f.mult for x in m["high"].tolist()}
    basis = st.basis.astype(float)
    gram = st.gram.astype(float)
    t = st.trace.astype(float) / 2592
    for r in f.roots:
        q = r / rf.en.U
        lab = [round(float(2 * lat.ip(q, v) / lat.ip(v, v))) for v in (a, b, w)]
        ty = (*lab, round(6 * float(lat.ip(q, f.y))))
        if min(lab) < 0 or not any(ty):
            continue
        ty = rt.bar(ty) if f.flip else ty
        if not (ty in st.eaten or rt.bar(ty) in st.eaten):
            continue
        key = ty if ty in st.eaten else rt.bar(ty)
        if out.get(key):
            continue
        ok = [k for k, x in enumerate(neutral) if abs(lat.ip(x, r)) < 1e-3 and tuple((x + r).tolist()) not in every and tuple((x - r).tolist()) not in every]
        if not ok:
            out[key] = False
            continue
        m = neutral[ok].astype(float) @ gram @ basis.T / 2592
        out[key] = linprog(np.zeros(len(ok)), A_eq=m.T, b_eq=-t, bounds=(0, None), method="highs").status == 0
    return out


def forces(st):
    c = st.content()
    pairs = {t: c.get(rt.name(t), 0) - st.eaten[t] for t in st.types()}
    short = {rt.name(t): n for t, n in pairs.items() if n < 0}
    pairs = {t: n for t, n in pairs.items() if n > 0}
    items = [(t, n, 1) for t, n in pairs.items()]
    vec = light_vectors(st)
    out = {"pairs": {rt.name(t): n for t, n in pairs.items()}, "P": sum(pairs.values()), "vectors": {rt.name(t): n for t, n in st.eaten.items() if n},
           "vector can stay light": {rt.name(t): v for t, v in vec.items()}, "pairs missing to be eaten": short,
           "weights": {rt.name(t): round(float(LAM @ rt.db(t)), 2) for t in pairs}}
    for tag, extra in (("", []), (", light vector", [(t, 1, -2) for t, v in vec.items() if v])):
        if tag and not extra:
            continue
        for fl, floor in FLOORS.items():
            z = {"miss at 1 TeV": fit(items + extra, 1e3, floor)[1]}
            if z["miss at 1 TeV"] <= 0.5:
                ok = [m for m in (1e3, 1e4, 1e5, 1e6, 1e8, 1e10, 1e12, 1e14) if fit(items + extra, m, floor)[1] <= 0.5]
                z["m_S up to"] = max(ok)
                k = fit(items + extra, 3e3, floor, True)
                z["chosen"] = k and [k[0], k[2]]
            out[fl + tag] = z
    return out


# ---------------------------------------------------------------- (b), (c)
def strength(f, ids, comps):
    """y / g of one cubic coupling (maximum over the Standard Model components)."""
    full, best = [], 0.0
    for i, c in zip(ids, comps, strict=True):
        m = f.mult[i]
        full.append([m["high"][c] - x * f.sm[0] - y * f.sm[1] - z * f.sm[2] for x, y, z in m["smw"]])
    for q in itertools.product(*full):
        if np.any(sum(q)) or not f.rule_n(ids, q):
            continue
        odd = [k for k, i in enumerate(ids) if f.mult[i]["g"][0] % 2]
        os = [f.mult[i]["odd"][tuple(int(v) for v in x)] for i, x in zip(ids, q, strict=True)]
        if odd:
            e = next(k for k in range(3) if k not in odd)
            for o in os[e]:
                x, r = np.array(o[:22], float) / rf.en.U, np.array(o[22:], float) / rf.UR
                o2 = float(f.lat.ip(x, x) + r @ A2 @ r)
                best = max(best, (sqrt(2) if o2 > 1e-9 else 1) * 2 ** -o2)
        else:
            for pick in itertools.product(*os):
                ch = [(1, -1) if any(o) else (1,) for o in pick]
                n = sum(not any(sum(s * o[k] for s, o in zip(sg, pick, strict=True)) for k in range(28)) for sg in itertools.product(*ch))
                best = max(best, n / 2 ** (sum(len(z) == 2 for z in ch) / 2))
    return sqrt(2) * best


def yukawas(st):
    f = st.f
    up = st.up()
    tr = st.triples(st.Q, st.u, st.H)
    rank = {h: int(np.linalg.matrix_rank(y, tol=1e-9)) if y.any() else 0 for h, y in zip(st.H, st.Y, strict=True)}
    top = {}
    for (q, u, h) in tr:
        if rank[h] == 1:
            top.setdefault(h, []).append((q, u, round(strength(f, (q[0], u[0], h[0]), (q[1], u[1], h[1])), 3)))
    qs = {q for v in top.values() for q, _, _ in v}
    dn = st.triples(st.Q, st.comps((1, 0, 0, 2)), st.comps((0, 0, 1, -3)))
    out = {"Q, u, H_u": up["Q, u, H_u"], "couplings": len(tr), "H_u of rank 1": len(top), "one heavy family": up["one heavy family"],
           "y_t / g": sorted({y for v in top.values() for *_, y in v}, reverse=True), "extra Q or u": len(st.Q) > 3 or len(st.u) > 3,
           "top": [[list(h), [[list(q), list(u), y] for q, u, y in v]] for h, v in top.items()],
           "Q d L cubic": len(dn), "Q d L cubic with the Q of a top": len({k for k in dn if k[0] in qs})}
    if qs and not dn:
        st.pick(np.random.default_rng(0))
        st.tables()
        out["Q_top d L"] = st.down_tau(2)["Q_top d L"]["lowest number of vevs"]
    return out


# ---------------------------------------------------------------- (d)
def classify(g, n, chi):
    """Class of one stored character on the light families (best option of its grade)."""
    t = g.test([(np.array(chi, dtype=object), n)])
    if not t:
        return None
    names = []
    for o in t:
        if o["grade"] not in ("A", "B"):
            continue
        p, w = o["phases"], o["phases"]["W"]
        add = lambda *v, n=n: (sum(x[0] for x in v) % n,)  # noqa: E731
        m = [[add(a, b, p["Hu"], p["Hu"]) == w for b in p["L"]] for a in p["L"]]
        link = [[a == b or m[i][j] for j, b in enumerate(p["L"])] for i, a in enumerate(p["L"])]
        seen = {0}
        for _ in range(3):
            seen |= {j for i in seen for j in range(3) if link[i][j]}
        maj = sum(map(sum, m))
        if w[0] % n:
            k = "R"
        elif len(seen) < 3:
            k = f"Z{n} splits leptons"
        elif o["grade"] == "A":
            k = f"Z{n} B+L-2Y" if maj == 0 else f"Z{n} full, Majorana"
        else:
            k = f"Z{n} baryon triality" if n == 3 and len(set(p["L"])) == 1 and maj == 9 else f"Z{n} other"
        names.append(k)
    return min(names, key=lambda k: (k == "R" or "splits" in k, k), default=None)


def proton(f, rec):
    if rec is None:
        return None
    if any(x[2] in "AB" for x in rec["kept"]):
        g = ps.Group(f)
        c = defaultdict(int)
        for n, chi, gr in rec["kept"]:
            if gr in "AB":
                if ps.best(g.test([(np.array(chi, dtype=object), n)]) or []) != gr:
                    raise ValueError(f"stored character {chi} of {n} is not of grade {gr}: another basis")
                c[classify(g, n, chi) or "-"] += 1
        cl = dict(c)
    else:
        cl = {}
    return {"classes": cl, "parity": rec.get("orders", {}).get("2", {}).get("grade parity3, D-flat", sum(x[2] == "parity3" for x in rec["kept"])), "passes": any(k != "R" and "splits" not in k and k != "-" for k in cl)}


# ---------------------------------------------------------------- models
def known(rows):
    # the second file repeats order 3 for ten contents: their stored characters are written in another basis of the charge group
    scan = {r["row"]: r for n in ("a2cubed_proton_scan.jsonl", "a2cubed_filters_rescan.jsonl") for r in map(json.loads, open(DATA / n, encoding="utf8"))}
    spec = ps.rows(DATA / "a2cubed_check.jsonl")
    for r in rows or sorted(spec):
        o, t, fac = spec[r]
        yield str(r), rf.load(DATA / "a2cubed_definitions.json", r, o, t), fac, scan.get(r) or {"kept": [[2, [], "parity3"]]}  # 28: matter parity only (a2cubed-28)


def wide(keys, scan):
    d = json.loads((DATA / "a2cubed_wide.json").read_text(encoding="utf8"))
    rec = {str(r["row"]): r for r in map(json.loads, open(scan, encoding="utf8"))} if scan else {}
    base = list(al.cases().values())
    for e in d["models"]:
        if not all(e["passes [P<=18, F3, F4, F5]"]) or (keys == ["open"] and not e["force rule leaves it open"]) or (keys and keys != ["open"] and e["key"] not in keys):
            continue
        b = base[int(e["case"])]
        lat = Left(b.kinds, b.code.tolist(), b.perm, b.sign)
        s = wf.Study(lat, {"h": e["432 h"], "s": e["432 s"], "frame": e["432 frame a, b, w, F"]}, *e["engine (order of planes, torsion)"], cm.glue_vectors(lat))
        yield e["key"], rf.Fields(s.mod, s.fr, e["key"]), e["SM a separate factor"], rec.get(e["key"])


def main(mode, out, names="", scan=None):
    p = Path(out)
    res = json.loads(p.read_text()) if p.exists() else {}
    if mode == "table":
        return table(res)
    names = [x for x in names.split(",") if x]
    for key, f, fac, rec in known([int(x) for x in names]) if mode == "known" else wide(names, scan):
        if key in res and not names:
            continue
        t0 = time.time()
        st = rt.Study(f)
        r = {"Standard Model a factor": bool(fac), "singlets": len(st.by[rt.ONE])}
        r["forces"], r["yukawas"], r["proton"] = forces(st), yukawas(st), proton(f, rec)
        res[key] = r
        print(key, r["forces"]["pairs"], {k: v for k, v in r["forces"].items() if k.split(",")[0] in FLOORS}, {k: v for k, v in r["yukawas"].items() if k != "top"},
              r["proton"], f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
        p.write_text("{" + ",\n".join(json.dumps(k) + ":" + json.dumps(v, default=lambda x: x.item(), separators=(",", ":")) for k, v in res.items()) + "}\n")


def verdict(r):
    """(forces with the floor that the symmetry allows, top, bottom, proton)."""
    f, y, p = r["forces"], r["yukawas"], r["proton"] or {"passes": None}
    fl = "protected" if p["passes"] else "parity"
    good = [k for k in (fl, fl + ", light vector") if f.get(k, {}).get("miss at 1 TeV", 9) <= 0.5]
    return bool(good), y["H_u of rank 1"] > 0, y["Q d L cubic"] == 0 or y["Q d L cubic with the Q of a top"] > 0, p["passes"]


def table(res):
    def cell(f, k):
        z = f.get(k)
        return "" if z is None else f"{z['miss at 1 TeV']:.1f}" if z["miss at 1 TeV"] > 0.5 else f"{z['chosen'][0] if z['chosen'] else '> all'}; {z['m_S up to']:.0e}"
    print("| content | extra pairs | forces, protected | parity | strict | with light vector (protected / parity) | y_t / g | bottom | proton symmetry | F T B P |\n|---|---|---|---|---|---|---|---|---|---|")
    for k, r in res.items():
        f, y, p = r["forces"], r["yukawas"], r["proton"]
        pa = " ".join(f"{n}{t}" for t, n in f["pairs"].items())
        bt = "cubic, same Q" if y["Q d L cubic with the Q of a top"] else "cubic, other Q" if y["Q d L cubic"] else f"order {y.get('Q_top d L')}" if y["H_u of rank 1"] else "no cubic"
        vec = f"{cell(f, 'protected, light vector')} / {cell(f, 'parity, light vector')}" if "parity, light vector" in f else "-"
        pr = "?" if p is None else ", ".join(p["classes"]) or ("parity" if p["parity"] else "none")
        tops = ", ".join(map(str, y["y_t / g"])) + ("*" if y["extra Q or u"] and y["y_t / g"] else "") or f"no ({y['couplings']} cubic)"
        print(f"| {k}{'' if r['Standard Model a factor'] else ' (G)'} | {pa} | {cell(f, 'protected')} | {cell(f, 'parity')} | {cell(f, 'strict')} | {vec} | {tops} | {bt} | {pr} |",
              " ".join({True: "+", False: "-", None: "?"}[v] for v in verdict(r)), "|")


if __name__ == "__main__":
    main(*sys.argv[1:])
