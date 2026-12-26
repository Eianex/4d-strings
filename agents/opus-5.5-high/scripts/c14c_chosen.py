# ruff: noqa: E501
"""C14C91A0588D with the exact Z3 of type B + L - 2Y (46 invariant fields): exact cubic and quartic coefficients in the tables of a2cubed_alist_walk.py, the zero rule on
the higher terms, certified zeros of F and D from degree 7 to 10, the hidden generator that stays unbroken, and the count of chosen numbers against measured items
(task c14c-chosen). Solver, certificate and descent are those of b565_degree9_solve.py, b565_top_rule_true.py and chosen_551d_descent.py (branch 551d-chosen @ 4dedf6a1).

`exact`   TABLE.pkl (a2cubed_alist_walk.py table) with the coefficients of data/c14c_chosen_quartic.json put in, exact zeros taken out, hidden generators with their phases.
`zeros`   the zero rule of b565_descent_zeros.py on the terms of degree >= 5, W first; `apply` of that script then gives the table without them.
`old`     the stored degree-7 vacua of data/a2cubed_alist_vacua.json with their own W (every coefficient random), certified in 113-bit numbers.
`base`    zeros of the exact W at degree K from those points (several starts each), certified.
`hidden`  the generators that a certified point leaves unbroken and their charges on every massless field of the model.
`climb`, `greedy`, `descend`: chosen_551d_descent.py with the numbers of this content. `count`: the thirteen items over DRAWS draws, forces with chosen pair masses.
`store`   certificate with field names (format of b565_degree9_check.py, Q and xi with 36 digits); `check`: the same check with mpmath reading all the digits.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE exact T.pkl X.pkl | zeros X.pkl FIELDS.pkl OUT.json SECONDS | old T.pkl LINE OUT.jsonl | base X.pkl LINE OUT.jsonl OLD.jsonl SEED [K] [STARTS]
     ... hidden X.pkl POINTS.jsonl TAG | climb X.pkl POINTS.jsonl TAG OUT.jsonl K [TRIES] [SECONDS] | count X.pkl POINTS.jsonl TAG OUT.json [DRAWS] [K] | descend X.pkl POINTS.jsonl TAG SECONDS OUT.jsonl [K]
     ... store X.pkl POINTS.jsonl OUT.json.gz K TAG [TAG ...] | check CERT.json.gz
"""

import gzip
import json
import pickle
import sys
import time
import types
from collections import Counter
from math import factorial

import a2cubed_28_joint as jt
import a2cubed_51_check_rules as ru
import a2cubed_alist_ceiling as ce
import a2cubed_alist_walk as aw
import a2cubed_filters_all as al
import b565_degree9_solve as so
import b565_top_rule_true as tz
import b565_top_rule_walk as tw
import chosen_551d_descent as cd
import chosen_551d_solve as cs0
import chosen_review_forces as cf
import numpy as np
import vacua_recheck as vr
from scipy.optimize import linprog

KEY, GST, LOW = "C14C91A0588D", 1.12, 7
QUARTIC, VACUA = ru.DATA / "c14c_chosen_quartic.json", ru.DATA / "a2cubed_alist_vacua.json"
PLAIN = (aw.Pot, aw.Phys)
LD = np.longdouble
lg = cd.lg


def content(d):
    v = ce.pr.Vac(d["key"])
    val = al.even(v.c, np.array(d["chi"]), 3)[0]
    return v.ru, {k: int(val[i]) for k, i in v.c.top.items()}


def legs_of(d, c, x, name):
    """Field numbers of every leg of a tensor, as a2cubed_alist_walk.table builds them."""
    ph = d["phase"]
    num = lambda z: [i for _, i in z]  # noqa: E731
    pick = lambda z, p: [i for k, i in z if x[k] == p]  # noqa: E731
    if name == "W":
        return []
    if name[0] == "M" and name != "MN":
        return [num(z) for z in ru.legs(c, ce.PAIR[name[1:]][2])]
    pn = -(ph["L"] + ph["Hu"]) % 3
    nu, nb = ([c.neutral[k] for k in c.by["1"] if x[k] == s * pn % 3] for s in (1, -1))
    if name == "yu":
        q, u, h = ru.legs(c, "Q u H")
        return [num(q), num(u), pick(h, ph["Hu"])]
    if name == "yd":
        q, dd, el = ru.legs(c, "Q d L")
        return [num(q), num(dd), pick(el, ph["Hd"])]
    if name == "ye":
        l1, l2, ee = ru.legs(c, "L L e")
        return [pick(l1, ph["L"]), num(ee), pick(l2, ph["Hd"])]
    if name == "MN":
        return [nb, nu]
    h, el = ru.legs(c, "H L")
    return [pick(el, ph["L"]), pick(h, ph["Hu"]), nu]


OLD_RULE = ru.Content.allowed


def no_rule_i(self, idx, why=False):
    """The selection rules without rule I (the hidden-spin shortcut), which removes true hidden invariants when one multiplet alone can form a singlet (b565-second)."""
    r = OLD_RULE(self, idx, True)
    r = "" if r == "I" else r
    return r if why else not r


def complete(source, line, out, kw=10, km=8, kn=8):
    """The table of a2cubed_alist_walk.py without rule I. Every row keeps two marks: `rule I` (the old table did not have it) and `singlet legs` (the charged fields of the
    row are hidden singlets, so the hidden invariance of the row is that of its vevs and can be imposed exactly; `setup` then projects those rows on the invariants)."""
    ru.Content.allowed = no_rule_i
    aw.table(source, line, out, kw, km, kn)
    ru.Content.allowed = OLD_RULE
    with open(out, "rb") as h:
        d = pickle.load(h)
    c, x = content(d)
    flag, single, n = np.zeros(len(d["ten"]), bool), np.zeros(len(d["ten"]), bool), d["n"]
    legs = {name: legs_of(d, c, x, name) for name in d["names"]}
    for k, name, _, q in rows(d):
        flag[k] = OLD_RULE(c, q, True) == "I"
        e = np.unravel_index(d["ent"][k], d["shape"][name]) if legs[name] else ()
        single[k] = not any(c.hw[z[i]].any() for z, i in zip(legs[name], e, strict=True))
    d["rule I"], d["singlet legs"] = flag, single
    with open(out, "wb") as h:
        pickle.dump(d, h)
    deg = (d["pos"] < n).sum(1)
    for t, name in enumerate(d["names"]):
        k = d["ten"] == t
        print(name, "rows", int(k.sum()), "| new without rule I", int((k & flag).sum()), "by number of vevs", sorted(Counter(deg[k & flag].tolist()).items()), "| rows with hidden-singlet legs", int((k & single).sum()), "of them new", int((k & single & flag).sum()), flush=True)


def groups(d, exact_too=False):
    """[(rows, orthonormal hidden invariants on them)] for every entry of every tensor whose legs are hidden singlets, by number of vevs; rows in no invariant are left out."""
    n, out, ops = d["n"], [], [m for m, s in d["ops"] if s]
    deg = (d["pos"] < n).sum(1)
    val = d.get("value")
    by = {}
    for k in np.flatnonzero((d["ten"] > 0) & d["singlet legs"]):
        if exact_too or val is None or np.isnan(val[k]):
            by.setdefault((int(d["ten"][k]), int(d["ent"][k]), int(deg[k])), []).append(int(k))
    for ks in by.values():
        r = [tuple(d["pos"][k][: (d["pos"][k] < n).sum()].tolist()) for k in ks]
        for idx, vh in aw.invariant(r, ops):
            out.append((np.array(ks)[idx], vh))
    return out


def rows(d):
    """(row of the table, tensor, total degree, field numbers) for every row."""
    c, x = content(d)
    ids, n, out = d["ids"], d["n"], []
    for t, name in enumerate(d["names"]):
        lg_ = legs_of(d, c, x, name)
        assert tuple(len(z) for z in lg_) == (tuple(d["shape"][name]) if name != "W" else ()), name
        for k in np.flatnonzero(d["ten"] == t):
            q = [int(ids[a]) for a in d["pos"][k] if a < n]
            e = np.unravel_index(d["ent"][k], d["shape"][name]) if lg_ else ()
            out.append((int(k), name, len(q) + len(lg_), tuple(sorted([*q, *(int(z[i]) for z, i in zip(lg_, e, strict=True))]))))
    return out


def exact(path, out):
    with open(path, "rb") as h:
        d = pickle.load(h)
    q = json.loads(QUARTIC.read_text())
    f = lambda t: np.prod([factorial(k) for k in Counter(t).values()])  # noqa: E731
    ex = {tuple(sorted(t)): z / f(t) for t, z in q["C3"]} | {tuple(sorted(t)): GST * z / f(t) for t, z in q["lambda"]}
    n, ids, value, seen = d["n"], d["ids"], np.full(len(d["ten"]), np.nan, complex), Counter()
    for k, name, deg, t in rows(d):
        if deg > 4:
            continue
        if t in ex:
            value[k] = ex[t]
            seen[name, deg, "zero" if ex[t] == 0 else "exact"] += 1
        else:
            seen[name, deg, "NOT IN THE LIST"] += 1
    keep = ~(value == 0)
    for k in ("ten", "ent", "pos", "size", "rule I", "singlet legs"):
        if k in d:
            d[k] = d[k][keep]
    d["value"] = value[keep]
    at, ms, ops = {int(i): a for a, i in enumerate(ids)}, [], []
    for _, r in q["generators"]:
        m = np.zeros((n, n), complex)
        for j, i, x, y in r:
            if j in at and i in at:
                m[at[j], at[i]] = x + 1j * y
        ms += [m, m.T] if m.any() else []
    for m, simple in d["ops"]:
        z = next(z for z in ms if ((np.abs(z) > 1e-6) == (np.abs(m) > 1e-6)).all())
        z = z / np.abs(z).max()
        assert np.abs(np.abs(z) - np.abs(m)).max() < 1e-6 and np.abs(z.imag).max() < 1e-9
        ops.append((z.real, simple))
    d["ops"] = ops
    w = {}
    for p, z in zip(d["pos"][d["ten"] == 0].tolist(), d["value"][d["ten"] == 0], strict=True):
        if not np.isnan(z):
            w[tuple(sorted(a for a in p if a < n))] = z
    worst = 0.0
    for m, _ in ops:
        for x in (m, m.T):
            tot = Counter()
            for t, z in w.items():
                for i in set(t):
                    for j in np.flatnonzero(x[i]):
                        r = list(t)
                        r.remove(i)
                        tot[tuple(sorted([*r, int(j)]))] += t.count(i) * z * x[i, j]
            worst = max([worst, *map(abs, tot.values())])
    d["exact, invariance"] = worst
    with open(out, "wb") as h:
        pickle.dump(d, h)
    print(d["key"], "line", d["line"], "fields", n, "terms out (exact zeros)", int((~keep).sum()), "exact terms of W", len(w), "violation of the hidden generators", worst)
    for a, b in sorted(seen.items()):
        print("  ", *a, b)


def zeros(table, fields, out, seconds=1200, kmax=10):
    """b565_descent_zeros.zeros with the rows of this table, W of every degree first and then the tensors by degree."""
    import signal

    import b565_descent_zeros as bz
    import e16b_couplings_zeros as ez
    import twist_phase as tp
    import twist_phase_zeros as tzz

    with open(table, "rb") as h:
        d = pickle.load(h)
    amp, at, osc = bz.amplitude(fields)
    assert not osc
    cl, lev = ez.Closure(amp), tzz.Levels(tp.Form(amp), cut=10.0, most=60)
    todo = sorted((r for r in rows(d) if 5 <= r[2] <= int(kmax)), key=lambda r: (r[1] != "W", r[2]))
    known, stat, t0 = {}, Counter(), time.time()
    signal.signal(signal.SIGALRM, bz._late)
    for _, name, deg, q in todo:
        if q not in known:
            if time.time() - t0 > float(seconds):
                known[q] = "not tried"
            else:
                ids = tuple(sorted(at[i] for i in q))
                nt = sum(amp.al.tw[i] for i in ids)
                signal.alarm(60)
                try:
                    known[q] = ("zero" if cl.zero(ids) else "not zero by the rule") if nt <= 2 else ("zero" if lev.zero(ids)[0] else "not zero by the rule") if nt == 4 else "six twist fields"
                except bz.Late:
                    known[q] = "over 60 s"
                except AssertionError:
                    known[q] = "rule fails"
                signal.alarm(0)
        stat["W" if name == "W" else "tensors", deg, sum(amp.al.tw[at[i]] for i in q), known[q]] += 1
    res = {"note": "Rows of the table found zero by the picture rule (0 or 2 twist fields) or the level sums (4). Lower bound on the zeros.", "table": table, "seconds": round(time.time() - t0),
           "zero rows": [k for k, _, _, q in todo if known[q] == "zero"], "zero monomials": [list(q) for q, z in known.items() if z == "zero"], "counts (W or tensors, degree, twist fields, result)": [[*a, b] for a, b in sorted(stat.items())]}
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, separators=(",", ":")) + "\n")
    for a, b in sorted(stat.items()):
        print(*a, b, flush=True)
    print("seconds", res["seconds"], "zero rows", len(res["zero rows"]), "distinct monomials", len(known), flush=True)


def apply(table, out, *files):
    """The table without the rows whose monomial (field numbers) is in the zero lists of FILES (the lists hold monomials, so one list serves both classes)."""
    with open(table, "rb") as h:
        d = pickle.load(h)
    zero = {tuple(q) for f in files for q in json.loads(open(f, encoding="utf8").read())["zero monomials"]}
    keep = np.ones(len(d["ten"]), bool)
    keep[[k for k, _, _, q in rows(d) if q in zero]] = False
    for k in ("ten", "ent", "pos", "size", "value", "rule I", "singlet legs"):
        if k in d:
            d[k] = d[k][keep]
    d["zeros taken out"] = int((~keep).sum())
    with open(out, "wb") as h:
        pickle.dump(d, h)
    print("rows", len(keep), "taken out", d["zeros taken out"], "W rows left by degree", sorted(Counter(((d["pos"] < d["n"]).sum(1))[d["ten"] == 0].tolist()).items()), flush=True)


def control(fields):
    """The picture rule against the exact quartics of this content: its zeros must be exact zeros."""
    import b565_descent_zeros as bz
    import e16b_couplings_zeros as ez

    amp, at, _ = bz.amplitude(fields)
    cl, stat = ez.Closure(amp), Counter()
    for t, z in json.loads(QUARTIC.read_text())["lambda"]:
        if sum(amp.al.tw[at[i]] for i in t) <= 2:
            stat[sum(amp.al.tw[at[i]] for i in t), "rule: zero" if cl.zero(tuple(sorted(at[i] for i in t))) else "rule: not zero", "exact zero" if z == 0 else "exact non-zero"] += 1
    print("picture rule against the exact quartics (twist fields, rule, exact):", sorted(stat.items()), flush=True)


class Phys(aw.Phys):
    def draw(self, rng):
        super().draw(rng)
        d = self.d
        if "rule I" in d:                                                # complete table: hidden invariance where it can be imposed
            if "groups" not in d:
                d["groups"] = groups(d)
            c = np.where(d["singlet legs"] & (d["ten"] > 0), 0, self.c)
            for idx, vh in d["groups"]:
                c[idx] = vh.T @ (vh @ self.c[idx])
            self.c = c                                                   # rows with hidden-charged legs: rule I is not used and no invariance is imposed (upper bound on ranks)
        if "value" in d:
            self.c = np.where(np.isnan(d["value"]), self.c, d["value"])


def setup(path, seed, high=None, k=10):
    """Potential of degree k: draw `seed` (exact terms put in if the table has them), and above degree LOW the draw `high` if given."""
    with open(path, "rb") as h:
        dd = pickle.load(h)
    has, new = "value" in dd, "rule I" in dd
    aw.Pot, aw.Phys = (tw.Pot if has else PLAIN[0]), (Phys if has or new else PLAIN[1])
    d, m, p = aw.setup(path, int(k))
    m.draw(np.random.default_rng(int(seed)))
    if high is not None:
        old = {tuple(a): b for a, b in zip(m.x.tolist(), m.c, strict=True) if sum(a) <= LOW}
        m.draw(np.random.default_rng(int(high)))
        m.c = np.array([old.get(tuple(a), b) for a, b in zip(m.x.tolist(), m.c, strict=True)])
    m.seen = m.xold = None
    c = ce.pr.Vac(d["key"]).ru
    d["charges"] = np.asarray(c.q)[d["ids"]]
    m.exact = vr.exact_d(m.Q, m.xi, d["ids"], c.q)
    return d, m, p


def quad(m):
    """The potential with the D terms in 113-bit numbers (integer charges): with rounded charges an unbroken generator leaves a floor of 1e-32 under V."""
    return types.SimpleNamespace(x=m.x, c=m.c, n=m.n, op=m.op, Q=m.exact[0], xi=m.exact[1], residual=m.residual)


STORE = {}


def measure(d, p, v, k=10, seed=100):
    """Numbers of one draw of the mass terms at consistent order (masses with <= k - 2 vevs, Yukawas with <= k - 3)."""
    if (seed, k) not in STORE:
        p.draw(np.random.default_rng(seed))
        so.cut(p, d, k)
        STORE[seed, k] = p.c.copy()
    p.c = STORE[seed, k].copy()
    with np.errstate(all="ignore"):
        r = p.numbers(v)
    col = min(float(np.min(r[t])) for t in ("Q", "d", "u") if t in r) * aw.MS
    oth = min(float(np.min(r[t])) for t in ("e", "L") if t in r) * aw.MS
    yu, yd, ye = (np.maximum(r[t], 1e-300) for t in ("yu", "yd", "ye"))
    j = int(np.argmin(r["forces"]))
    q = {"mu GeV": float(r["mu"] * aw.MS), "top weight": float(r["top weight"]), "forces": float(r["forces"][j]), "m_S of the forces GeV": float(jt.FMS[j]), "least coloured GeV": col, "least colourless GeV": oth,
         "y_t": float(yu[2]), "charm/top": float(yu[1] / yu[2]), "up/top": float(yu[0] / yu[2]), "bottom/top": float(yd[2] / yu[2]), "strange/bottom": float(yd[1] / yd[2]), "down/bottom": float(yd[0] / yd[2]),
         "tau/bottom": float(ye[2] / yd[2]), "mu/tau": float(ye[1] / ye[2]), "e/tau": float(ye[0] / ye[2]), "Dirac eV": [float(z) for z in r["neutrinos, eV"]], "N pairs without mass": int(r["N pairs without mass"]),
         "N pairs eaten": int(r["N pairs eaten"]), "lightest N pair GeV": float(r["lightest N pair"] * aw.MS), "vev": float(np.abs(v).max()), "vector GeV": [float(z * aw.MS) for z in r["vector"]],
         "massless": sum(int((np.asarray(r[t]) < 1e-12).sum()) for t in p.kinds), "log pair masses GeV": {t: [round(lg(float(z) * aw.MS), 2) for z in np.sort(np.asarray(r[t]).ravel())] for t in p.kinds}}
    if CHOSEN:
        by = chosen_forces(p, r, CHOSEN, kmax=len(CHOSEN))
        q["forces, chosen"] = min((z[0] for z in by.values()), default=q["forces"])
    return q, r


ITEMS = ("3 mu <= m_S", "4-5 forces", "6 dim 5 (exact Z3)", "7 dim 6 and 4 (exact Z3)", "8 pairs", "9 top", "10 up", "11 bottom/top", "12 tau/bottom", "13 neutrinos")
FORCES = "forces"                                                        # the key judged in the cost and in the items ("forces" or "forces, chosen")


def items(q, forces=None):
    nu = q["Dirac eV"][2]
    f = q.get(FORCES, q["forces"]) if forces is None else forces
    return [q["mu GeV"] <= q["m_S of the forces GeV"], f <= 0.5, True, True, q["least coloured GeV"] > 2.5e3 and q["least colourless GeV"] > 1e3 and q["massless"] == 0, q["y_t"] >= 0.4 and q["top weight"] >= 0.9,
            q["charm/top"] <= 0.03 and 1e-7 <= q["up/top"] <= 1e-3, 1e-3 <= q["bottom/top"] <= 0.6, 0.1 <= q["tau/bottom"] <= 10, 0.03 <= nu <= 0.5 and q["N pairs without mass"] == 0]


def parts(q):
    """Distance of every failing item to its threshold, in decades (in 1/alpha for the forces)."""
    nu, up, bt, tb = max(q["Dirac eV"][2], 1e-30), lg(q["up/top"]), lg(q["bottom/top"]), lg(q["tau/bottom"])
    return {"mu": 0.3 * max(0, lg(q["mu GeV"]) - lg(q["m_S of the forces GeV"])), "forces": 2 * max(0, q.get(FORCES, q["forces"]) - 0.5),
            "pairs": min(12, max(0, 3.4 - lg(q["least coloured GeV"]))) + min(12, max(0, 3 - lg(q["least colourless GeV"]))) + 12 * q["massless"], "top": 8 * min(6, max(0, lg(0.4) - lg(q["y_t"]))) + 8 * max(0, 0.9 - q["top weight"]),
            "up": min(12, max(0, -7 - up) + max(0, up + 3)), "charm": 2 * max(0, lg(q["charm/top"]) - lg(0.03)), "bottom": min(12, max(0, -3 - bt) + 2 * max(0, bt - lg(0.6))), "tau": min(12, max(0, abs(tb) - 1)),
            "nu": 0.5 * min(16, max(0, lg(0.03) - lg(nu)) + max(0, lg(nu) - lg(0.5))) + 3 * q["N pairs without mass"], "vev": 10 * max(0, q["vev"] - 0.5)}


def brief(rows_):
    med = lambda k: float(f"{np.median([q[k] for q in rows_]):.3g}")  # noqa: E731
    out = {k: med(k) for k in ("mu GeV", "forces", "m_S of the forces GeV", "y_t", "top weight", "charm/top", "up/top", "bottom/top", "tau/bottom", "least coloured GeV", "least colourless GeV", "vev", "massless", "N pairs without mass", "N pairs eaten")}
    out["Dirac eV"] = [float(f"{np.median([q['Dirac eV'][i] for q in rows_]):.3g}") for i in range(3)]
    it = np.array([items(q) for q in rows_])
    out["pass by item"] = dict(zip(ITEMS, it.mean(0).round(2).tolist(), strict=True))
    out["items 3 to 13 passed together, by draw"] = it.sum(1).tolist()
    return out


def finish(d, m, p, v, k, tag, h, extra):
    """Certificate in 113-bit numbers: V < 1e-50 and every F and D equation below 1e-9 of the sum of the moduli of its terms."""
    coef, mm = tz.sharp(m), quad(m)
    y, V, _, _ = tz.fine(mm, v, k, 30, 1e-15, coef)
    rf, rd = cd.relative(mm, y, k, coef)
    x = y.astype(complex)
    a, b = m.broken(x)
    rec = {"tag": tag, "degree": k, "V": V, "relative residual": rf, "relative residual of D": rd, "on": int((x != 0).sum()), "generators": [a, b], "U(1) rank": int(np.linalg.matrix_rank(m.Q[np.abs(x) > aw.TINY], 1e-6)),
           "largest vev": float(np.abs(x).max()), "least vev": float(np.abs(x[x != 0]).min()), "solved": bool(V < 1e-50 and rf < 1e-9 and rd < 1e-9), **extra}
    if rec["solved"]:
        rec["numbers"] = brief([measure(d, p, x, k, s)[0] for s in range(100, 106)])
        rec["v"] = [[z.real, z.imag] for z in x.tolist()]
    cd.write(h, rec)
    print("   ", tag, f"V {V:.0e} relative F {rf:.0e} D {rd:.0e} on {rec['on']} gen {a}/{b}", "SOLVED" if rec["solved"] else "not a zero", json.dumps(rec.get("numbers", {}), default=float), flush=True)
    return rec


def line_of(d):
    return {0: "154", 23: "177"}[d["line"]]


def old(path, line, out):
    """The stored vacua of the class with the W they were found with (all coefficients random; hidden invariance among neutral fields)."""
    with open(out, "a", encoding="utf8") as h:
        for name, q in json.loads(VACUA.read_text()).items():
            if f" {line}, seed" not in name:
                continue
            d, m, p = setup(path, q["seed"], None, 7)
            v = np.array([complex(*z) for z in q["v"]])
            got = float((m.residual(cs0.wk.real(v), 7)[0] ** 2).sum())
            print(name, "V in the file", q["V"], "V with the table built now", got, flush=True)
            x, e = tz.newton(m, np.where(np.abs(v) > 1e-9, v, 0), 7, 60)
            for low in (1e-7, 1e-6, 1e-5, 1e-4):
                if e < 1e-9:
                    break
                x, e = tz.newton(m, np.where(np.abs(v) > low, v, 0), 7, 60)
            finish(d, m, p, x, 7, name + " | W all random", h, {"seed": q["seed"], "high": None, "V in the file": q["V"], "V as stored": got, "relative residual after Newton": e, "moved": float(np.abs(np.abs(x) - np.abs(v)).max())})


def base(path, line, out, source, seed, k=7, starts=6):
    """Zeros of the exact W at degree k from the stored points of the class (they are zeros of another W): the point, wider and wider around it, off fields put on."""
    k = int(k)
    d, m, p = setup(path, seed, None, k)
    keys = [str(z) for z in d["keys"]]
    rng = np.random.default_rng(100 + int(seed))
    with open(out, "a", encoding="utf8") as h:
        for r in map(json.loads, open(source, encoding="utf8")):
            if not r.get("solved") or f" {line}, seed" not in r["tag"]:
                continue
            v0 = np.array([complex(*z) for z in r["v"]])
            for s in range(int(starts)):
                v = v0.copy()
                if s:
                    w = 0.1 * (1 + s % 4)
                    v = v * np.exp(w * rng.normal(size=m.n) + 3j * w * rng.normal(size=m.n))
                    off = v == 0
                    if s > 2:
                        v[off] = 10 ** rng.uniform(-4, -1.5, off.sum()) * np.exp(2j * np.pi * rng.random(off.sum()))
                try:
                    x, e, off, put, left = cs0.zero(m, v, k, rng)
                except (np.linalg.LinAlgError, ValueError):
                    continue
                tag = f"exact W seed {seed} degree {k} from [{r['tag'].split(' | ')[0]}] start {s}"
                extra = {"seed": int(seed), "high": None, "start": s, "switched off": [keys[i] for i in off], "switched on": [keys[i] for i in put], "moved from the stored point": float(np.abs(np.abs(x) - np.abs(v0)).max())}
                print(tag, f"misfit {e:.1e} on {(x != 0).sum()} moved {extra['moved from the stored point']:.3f} left {left[:5]}", flush=True)
                if e < 1e-8 and np.abs(x).max() < 0.6:
                    finish(d, m, p, x, k, tag, h, extra)


BASE = {}


class _CS:
    setup, zero = staticmethod(setup), staticmethod(cs0.zero)

    @staticmethod
    def stored(d):
        return BASE["v"]


def patch(k, high="-", points=None, tag=None):
    """chosen_551d_descent.py with the table, numbers, items and certificate of this content."""
    cd.K, cd.cs, cd.measure, cd.items, cd.parts, cd.brief, cd.ITEMS = int(k), _CS, measure, items, parts, brief, ITEMS
    cd.certify = lambda d, m, p, v, tag, h, extra: finish(d, m, p, v, cd.K, tag, h, extra)
    if high != "-":
        cd.load = lambda a, b: (lambda r, v: (r | {"high": int(high)}, v))(*LOAD(a, b))
    if points:
        BASE["v"] = LOAD(points, tag)[1]


LOAD = cd.load


def climb(path, points, tag, out, k, high="-", tries=40, seconds=300):
    """The zero with TAG taken to degree k (terms above degree 7 from the draw HIGH; "-" keeps the draw of the record)."""
    patch(k, high)
    cd.climb(path, points, tag, out, k, tries, seconds)


def greedy(path, points, tag, out, k, tries=60, seconds=600, bare=""):
    """Supports without one-term equations around the zero with TAG (and around the zeros of OUT already found with the same draw), solved and certified."""
    r = LOAD(points, tag)[0]
    patch(k, "-", points, tag)
    if r["high"] is not None:
        raise SystemExit("greedy uses the draw of the seed only")
    cd.greedy(path, out, r["seed"], tries, "", k, seconds, bare)


def keep(path, points, tag, out, k, fields, tries=200, seconds=600):
    """Supports without one-term equations that keep FIELDS on (names joined by ";", e.g. "(75, 2);(34, 0)"), around the zero with TAG and with its draw; solved and certified.
    The fields are put on with vevs between 0.03 and 0.2; in half of the tries other fields that are off are put on too."""
    k = int(k)
    patch(k)
    r, v0 = LOAD(points, tag)
    d, m, p = setup(path, r["seed"], r["high"], k)
    names = [str(a) for a in d["keys"]]
    kept = [names.index(a.strip()) for a in fields.split(";")]
    so.lm(m, v0, k, steps=0)
    x = np.asarray(m.x)
    x = x[x.sum(1) <= k]
    rng, t0, seen, stat = np.random.default_rng(7000 + k), time.time(), set(), Counter()
    with open(out, "a", encoding="utf8") as h:
        for n in range(int(tries)):
            if time.time() - t0 > float(seconds):
                break
            v = v0.copy()
            v[kept] = 10 ** rng.uniform(-1.5, -0.7, len(kept)) * np.exp(2j * np.pi * rng.random(len(kept)))
            off = np.flatnonzero(v == 0)
            if n % 2 and len(off):
                pick = rng.choice(off, rng.integers(1, len(off) + 1), replace=False)
                v[pick] = 10 ** rng.uniform(-3, -1, len(pick)) * np.exp(2j * np.pi * rng.random(len(pick)))
            on = cd.prune(x, v, rng, keep=tuple(kept))
            if on is None:
                stat["no support"] += 1
                continue
            if on.tobytes() in seen:
                stat["seen"] += 1
                continue
            seen.add(on.tobytes())
            ids = np.flatnonzero(on)
            y = aw.bw.flat_point(m.Q[ids], m.xi, np.maximum(np.abs(v[ids]) ** 2, 1e-5) * np.exp(0.3 * rng.normal(size=len(ids))))
            if y is None or y.max() > 0.3:
                stat["not D-flat"] += 1
                continue
            w = np.zeros(m.n, complex)
            w[ids] = np.sqrt(y) * np.exp(1j * np.angle(v[ids]))
            z, e, big_v = cd.settle(m, w, k)
            name = f"keep {fields} degree {k} try {n} from {r['tag'][-45:]}"
            if not (e < 1e-9 and np.abs(z).max() < 0.6):
                stat["no zero"] += 1
                print(name, f"on {len(ids)} least squares V {big_v:.1e} largest vev {np.abs(z).max():.2f}: no zero", flush=True)
                continue
            rec = finish(d, m, p, z, k, name, h, {"seed": r["seed"], "high": r["high"], "from": r["tag"], "fields on at the start of the solver": len(ids), "kept": fields})
            stat["certified" if rec["solved"] else "zero in double only"] += 1
            if not rec["solved"]:
                continue
            y = np.array([complex(*a) for a in rec["v"]])
            print("    kept fields still on:", [names[i] for i in kept if y[i] != 0], "| off:", [names[i] for i in np.flatnonzero(y == 0)], flush=True)
    print(json.dumps(stat), round(time.time() - t0), "s", flush=True)


def window(path, points, tag, out, k, fields, tries=6, seconds=900):
    """Every support whose fields that are off are a subset of FIELDS (names joined by ";"): one-term equations (none: F = 0 can hold), pairs without mass at generic vevs,
    and, for the supports with neither, TRIES starts of the solver with the certificate. Draw of the zero with TAG."""
    import itertools

    k = int(k)
    patch(k)
    r, v0 = LOAD(points, tag)
    d, m, p = setup(path, r["seed"], r["high"], k)
    names = [str(a) for a in d["keys"]]
    may = [names.index(a.strip()) for a in fields.split(";")]
    so.lm(m, v0, k, steps=0)
    x = np.asarray(m.x)
    x = x[x.sum(1) <= k]
    rng, t0, stat, good = np.random.default_rng(8000 + k), time.time(), Counter(), []
    gen = 0.2 * np.exp(2j * np.pi * rng.random(m.n)) * (0.5 + rng.random(m.n))
    for size in range(len(may) + 1):
        for off in itertools.combinations(may, size):
            on = np.ones(m.n, bool)
            on[list(off)] = False
            if cd.singles(x, on):
                stat["with a one-term equation"] += 1
                continue
            stat["without one-term equations"] += 1
            ids = np.flatnonzero(on)                                     # largest t with |v|^2 >= t on every field that is on, D = 0 and |v| <= 0.3: a linear programme
            lp = linprog(np.r_[np.zeros(len(ids)), -1.0], A_ub=np.c_[-np.eye(len(ids)), np.ones(len(ids))], b_ub=np.zeros(len(ids)), A_eq=np.c_[m.Q[ids].T, np.zeros(m.Q.shape[1])], b_eq=m.xi,
                         bounds=[(0, 0.09)] * len(ids) + [(None, None)], method="highs")
            if lp.status != 0 or lp.x[-1] < 1e-9:
                stat["of those, no D-flat point with every field on"] += 1
                continue
            less = int(measure(d, p, np.where(on, gen, 0), k, 100)[0]["massless"])
            stat[f"of those, D-flat point and {less} pairs without mass at generic vevs"] += 1
            print("off", [names[i] for i in off], f"| no one-term equation | D-flat with least |v| {np.sqrt(lp.x[-1]):.3f} | pairs without mass at generic vevs:", less, flush=True)
            if less == 0:
                good.append((on, lp.x[:-1]))
    print(json.dumps(stat), flush=True)
    with open(out, "a", encoding="utf8") as h:
        for on, centre in good:
            ids = np.flatnonzero(on)
            for n in range(int(tries)):
                if time.time() - t0 > float(seconds):
                    break
                y = aw.bw.flat_point(m.Q[ids], m.xi, centre * np.exp(0.5 * (n > 0) * rng.normal(size=len(ids))))
                if y is None or y.max() > 0.3:
                    stat["not D-flat"] += 1
                    continue
                w = np.zeros(m.n, complex)
                w[ids] = np.sqrt(y) * np.exp(1j * np.where(v0[ids] != 0, np.angle(v0[ids]), 2 * np.pi * rng.random(len(ids))))
                z, e, big_v = cd.settle(m, w, k)
                name = f"window degree {k} off {[names[i] for i in np.flatnonzero(~on)]} try {n}"
                if not (e < 1e-9 and np.abs(z).max() < 0.6):
                    stat["no zero"] += 1
                    print(name, f"least squares V {big_v:.1e} largest vev {np.abs(z).max():.2f}: no zero", flush=True)
                    continue
                rec = finish(d, m, p, z, k, name, h, {"seed": r["seed"], "high": r["high"], "from": r["tag"], "fields on at the start of the solver": len(ids)})
                stat["certified" if rec["solved"] else "zero in double only"] += 1
                if rec["solved"]:
                    print("    off at the end:", [names[i] for i in np.flatnonzero(np.array([complex(*a) for a in rec["v"]]) == 0)], flush=True)
    print(json.dumps(stat), round(time.time() - t0), "s", flush=True)


def supports(path, points, tag, out, k, tries=600, top=30, mode="strict"):
    """Random supports ranked by the masses at a D-flat point, the best solved and certified (chosen_551d_descent.supports), around the zero with TAG."""
    r = LOAD(points, tag)[0]
    patch(k, "-", points, tag)
    cd.supports(path, out, r["seed"], tries, top, k, mode)


def table(*files):
    """One line per certified zero of the files: degree, generators, massless pairs, top, forces, neutrinos; best first."""
    out = []
    for f in files:
        for r in map(json.loads, open(f, encoding="utf8")):
            if r.get("solved"):
                n = r["numbers"]
                out.append((n["massless"] + 20 * (r["generators"][1] - r["generators"][0]), r["degree"], f"{r['generators'][0]}/{r['generators'][1]}", n["massless"], n["N pairs without mass"], round(n["y_t"], 2), n["top weight"], round(n["forces"], 1), f"{n['mu GeV']:.0e}",
                            f"{n['Dirac eV'][2]:.0e}", sum(n["pass by item"].values()), r["on"], round(r["largest vev"], 2), f"{r['V']:.0e}", r["tag"][-60:]))
    print("degree, generators, massless pairs, N pairs without mass, y_t, top weight, forces, mu GeV, Dirac eV, items passed (median sum of fractions), fields on, largest vev, V, tag")
    for z in sorted(out, key=lambda z: (z[1], z[0], -z[10])):
        print(*z[1:])


def descend(path, points, tag, seconds, out, k=10, nseeds=6, chosen=""):
    global FORCES
    patch(k)
    if chosen:
        FORCES = "forces, chosen"
        CHOSEN.extend(chosen.split(","))
    cd.descend(path, points, tag, seconds, out, k, nseeds)


CHOSEN = []                                                              # types of pair whose masses are chosen in the cost of the descent (lightest copy of each)


def chosen_forces(p, r, kinds, cap=0, kmax=3, seconds=20):
    """Least miss of the forces with the masses of at most kmax pairs chosen (any value, or at most `cap` times the computed one): {K: (miss, m_S, [(type, log10 computed, log10 chosen)])}."""
    cps, xs, ss = cf.copies(p, r), range(0, len(p.f.x), 2), range(0, len(jt.FMS), 2)
    by, t0 = {}, time.time()
    for s in cf.subsets(cps, kmax):
        k = len(s)
        if kinds is not None and sorted(cps[i][0] for i in s) != sorted(kinds):
            continue
        if time.time() - t0 > seconds and k >= 3:
            break
        if any(by.get(j, (9,))[0] <= 0.5 for j in range(k + 1)):
            continue
        miss, _, ms, lm = cf.fit(p, cf.base(p, r, cps, s), [cps[i][0] for i in s], xs, ss, [cps[i][1] + np.log(float(cap)) for i in s] if cap else None)
        if miss < by.get(k, (9e9,))[0]:
            by[k] = (round(miss, 3), ms, [[cps[i][0], round(float(cps[i][1] / np.log(10)), 2), round(float(z / np.log(10)), 2)] for i, z in zip(s, lm, strict=True)])
    return by


def count(path, points, tag, out, draws=100, k=10, nch=6):
    k, draws = int(k), int(draws)
    patch(k)
    r, v = LOAD(points, tag)
    d, m, p = setup(path, r["seed"], r["high"], k)
    a, b = m.broken(v)
    rows_, raw = [], []
    for s in range(100, 100 + draws):
        q, rr = measure(d, p, v, k, s)
        rows_.append(q)
        raw.append(rr)
    ch = []
    for q, rr in list(zip(rows_, raw, strict=True))[: int(nch)]:
        free, strict = chosen_forces(p, rr, None), chosen_forces(p, rr, None, 10)
        row = {"forces as computed": round(q["forces"], 2), "any mass: miss by number of chosen masses": {j: z[0] for j, z in sorted(free.items())}, "at most ten times the computed mass": {j: z[0] for j, z in sorted(strict.items())}}
        for name, by in (("any mass", free), ("at most ten times", strict)):
            kb = min((j for j, z in by.items() if z[0] <= 0.5), default=None)
            row[name + ": least K, m_S, chosen (type, log10 computed GeV, log10 chosen GeV)"] = [kb, *(by[kb][1:] if kb is not None else [])]
        ch.append(row)
        print(json.dumps(row), flush=True)
    ks = [z["any mass: least K, m_S, chosen (type, log10 computed GeV, log10 chosen GeV)"] for z in ch]
    kbest = max((z[0] for z in ks if z[0] is not None), default=None)
    types_ = Counter(tuple(sorted(t for t, _, _ in z[2])) for z in ks if z[0] == kbest).most_common(1)[0][0] if kbest else ()
    for q, rr in zip(rows_, raw, strict=True):                           # every draw with the same number and types of chosen masses
        by = chosen_forces(p, rr, list(types_)) if kbest else {}
        q["forces, chosen"], q["m_S, chosen"] = (by[kbest][0], by[kbest][1]) if kbest in by else (q["forces"], q["m_S of the forces GeV"])
    it = np.array([items(q) for q in rows_])
    it2 = np.array([[q["mu GeV"] <= q["m_S, chosen"], q["forces, chosen"] <= 0.5, *items(q)[2:]] for q in rows_])
    best = lambda z: [int(np.sort(z.sum(1))[::-1][max(0, int(np.ceil(0.05 * len(z))) - 1)]), int(np.median(z.sum(1)))]  # noqa: E731
    res = {"tag": r["tag"], "degree": k, "V": r["V"], "relative residual F, D": [r["relative residual"], r["relative residual of D"]], "fields on": r["on"], "largest vev": r["largest vev"], "least vev": r["least vev"],
           "hidden and U(1) generators broken, of": [a, b], "U(1) rank": r["U(1) rank"], "draws": len(rows_),
           "pass by item, forces as computed": dict(zip(ITEMS, it.mean(0).round(3).tolist(), strict=True)), "items 3 to 13 together, forces as computed: histogram": np.bincount(it.sum(1), minlength=11).tolist(),
           "forces as computed: number passed together in >= 5 % and >= 50 % of the draws (of 10; add 2 structural)": best(it),
           "chosen masses: number and types": [kbest, list(types_)], "pass by item, chosen masses": dict(zip(ITEMS, it2.mean(0).round(3).tolist(), strict=True)), "items 3 to 13 together, chosen masses: histogram": np.bincount(it2.sum(1), minlength=11).tolist(),
           "chosen masses: number passed together in >= 5 % and >= 50 % of the draws": best(it2)}
    qs = lambda f: [float(f"{z:.3g}") for z in np.percentile([f(q) for q in rows_], [5, 25, 50, 75, 95])]  # noqa: E731
    res["quantiles 5, 25, 50, 75, 95 %"] = {t: qs(lambda q, t=t: q[t]) for t in ("mu GeV", "forces", "forces, chosen", "m_S of the forces GeV", "m_S, chosen", "y_t", "top weight", "charm/top", "up/top", "bottom/top", "strange/bottom", "down/bottom", "tau/bottom",
                                                                                 "mu/tau", "e/tau", "least coloured GeV", "least colourless GeV", "N pairs without mass", "N pairs eaten", "lightest N pair GeV")}
    res["quantiles 5, 25, 50, 75, 95 %"] |= {f"Dirac nu{i + 1} eV": qs(lambda q, i=i: q["Dirac eV"][i]) for i in range(3)}
    res["log10 pair masses GeV, first draw"], res["vector GeV, first draw"], res["chosen masses, first draws"] = rows_[0]["log pair masses GeV"], rows_[0]["vector GeV"], ch
    with open(out, "w", encoding="utf8") as h:
        h.write(json.dumps(res, indent=1, default=float) + "\n")
    print(json.dumps({a: b for a, b in res.items() if a != "chosen masses, first draws"}, indent=1, default=float))


def nu(path, points, tag, kmax=2):
    """Dirac neutrinos at a certified point: masses by the order of the terms kept, the light N (fields and weights), and the terms N N N (+ vevs) among them, which give a
    Majorana mass once one light N of Z3 charge takes a vev (the Z3 is then broken by that vev alone)."""
    r, v = LOAD(points, tag)
    k = r["degree"]
    d, m, p = setup(path, r["seed"], r["high"], k)
    c, x = content(d)
    print(r["tag"])
    for kk in range(3, k + 1):
        rows_ = [measure(d, p, v, kk, s)[0] for s in range(100, 106)]
        print("  terms of total degree <=", kk, "| Dirac eV (median of 6 draws)", [float(f"{np.median([q['Dirac eV'][i] for q in rows_]):.2e}") for i in range(3)], "| N pairs without mass", int(np.median([q["N pairs without mass"] for q in rows_])),
              "| eaten", rows_[0]["N pairs eaten"], "| lightest N pair GeV", float(f"{np.median([q['lightest N pair GeV'] for q in rows_]):.2e}"))
    measure(d, p, v, k, 100)
    t = p.tensors(v)
    g = [[y for a in z if np.linalg.norm(y := a @ v) > 1e-9] for z in d["vec N"]]
    ln, piv, bad = aw.light_n(t["MN"], *(aw.basis(z) for z in g))
    nb, nus = legs_of(d, c, x, "MN")
    key = {i: kq for kq, i in c.neutral.items()}
    wgt = (np.abs(ln) ** 2).sum(1)
    top = np.argsort(wgt)[::-1][:8]
    print("  light N directions", ln.shape[1], "| N fields with most weight:", [(str(key[nus[i]]), round(float(wgt[i]), 3)) for i in top if wgt[i] > 1e-3], "| least pivot", float(f"{min(piv):.1e}"))
    kq = np.flatnonzero(d["ten"] == d["names"].index("yn"))
    order = (d["pos"][kq] < d["n"]).sum(1)
    low = np.full(d["shape"]["yn"], 99)
    np.minimum.at(low.reshape(-1), d["ent"][kq], order)
    print("  least number of vevs of L H_u N for the N fields above, by (L, H_u):", {str(key[nus[i]]): low[:, :, i].tolist() for i in top if wgt[i] > 1e-3})
    f = ru.Finder(c, d["ids"], 3)
    q3 = {tuple(sorted(tt)): z for tt, z in json.loads(QUARTIC.read_text())["C3"]}
    big = [int(i) for i in top if wgt[i] > 1e-3]
    import itertools

    for nv in range(int(kmax) + 1):
        found = []
        for tri in itertools.combinations_with_replacement(big, 3):
            ids = [nus[i] for i in tri]
            n = len(f.terms(ids, nv))
            if n:
                found.append(([str(key[i]) for i in ids], n, q3.get(tuple(sorted(ids))) if nv == 0 else None))
        print(f"  N N N with {nv} vevs among those fields: {len(found)} triples", found[:6])
        if found:
            break


def frame(d):
    """Orthonormal charge coordinates of every field of the model and the basis of the 14 U(1) directions used by the table (a2cubed_alist_walk.table)."""
    c = ce.pr.Vac(d["key"]).ru
    a = c.q / aw.U @ np.linalg.cholesky(c.g.astype(float))
    b = np.linalg.svd(a[[c.neutral[k] for k in c.by["1"]]], full_matrices=False)
    return c, a, b[2][: int((b[1] > 1e-8).sum())].T


def unbroken(m, v):
    """Combinations of the generators (14 Cartan directions of the table, then E and E^T of every hidden root that acts) that annihilate the point: rows."""
    t = np.array([*(m.Q.T * v), *(o @ v for o in m.op), *(o.T @ v for o in m.op)]).T
    t = t / np.where(v != 0, np.abs(v), 1)[:, None]
    s, vh = np.linalg.svd(t)[1:]
    s = np.r_[s, np.zeros(len(vh) - len(s))]
    return vh[s < 1e-9 * s[0]].conj(), s


def hidden(path, points, tag):
    r, v = LOAD(points, tag)
    d, m, p = setup(path, r["seed"], r["high"], r["degree"])
    c, a, w = frame(d)
    assert np.abs(a[d["ids"]] @ w - m.Q).max() < 1e-9
    null, s = unbroken(m, v)
    keys = [str(k) for k in d["keys"]]
    print(r["tag"], "generators", m.broken(v), "least singular values", np.round(np.sort(s)[:3], 12).tolist(), "unbroken:", len(null))
    name = {k: t for t, ks in c.by.items() for k in ks}
    for g in null:
        g = g * np.exp(-1j * np.angle(g[np.argmax(np.abs(g[:14]))]))
        car, roots_ = g[:14].real, g[14:]
        print("  Cartan part norm", round(float(np.linalg.norm(car)), 6), "imaginary part of it", float(np.abs(g[:14].imag).max()), "root part (E of each root, then E^T)", np.round(roots_, 6).tolist())
        if np.linalg.norm(car) < 1e-6:
            continue
        n, lam, wt = w @ car, 0.0, np.zeros(len(a))
        nops = len(m.op)
        for o, b in zip(m.op, roots_[:nops], strict=True):               # G = n.H + b E + conj(b) E^T: the SU(2) part is conjugate to lam T3
            if abs(b) > 1e-9:
                jj, ii = np.argwhere(np.abs(o) > 1e-9)[0]
                al_ = a[d["ids"][jj]] - a[d["ids"][ii]]
                cc = n @ al_
                n, lam, wt = n - cc * al_ / (al_ @ al_), float(np.sqrt(cc**2 + 4 * abs(b) ** 2)), a @ al_ / (al_ @ al_)
        ch = a @ n
        unit = np.abs(ch).max()
        ch, lam = ch / unit, lam / unit
        y = c.q @ c.g @ c.y36 / 36 / aw.U
        print("  U(1) part of the generator, orthonormal lattice coordinates:", np.round(n / unit, 4).tolist(), "| hidden SU(2) part: lam =", round(lam, 4), "(a state of SU(2) weight m has charge q + lam m)")
        print("  charges q (largest = 1) by type of field: {(q, SU(2) weight): number of multiplets}; Y along the U(1) part:", round(float(n @ (np.linalg.cholesky(c.g.astype(float)).T @ c.y36)), 9))
        by = {}
        for kq, i in c.top.items():
            by.setdefault(name[kq], Counter())[round(float(ch[i]), 3) + 0.0, round(float(wt[i]), 2) + 0.0] += 1
        for t, cnt in sorted(by.items()):
            print(f"    {t:6s}", {str(z): nn for z, nn in sorted(cnt.items())})
        inv, on = ch[d["ids"]] + lam * np.abs(wt[d["ids"]]), v != 0
        print("  fields that are on: largest |q| among the SU(2) singlets", float(np.abs(ch[d["ids"]][on & (np.abs(wt[d["ids"]]) < 1e-9)]).max(initial=0)), "| SU(2) doublets on:", {keys[i]: (round(float(ch[d["ids"]][i]), 3), round(float(wt[d["ids"]][i]), 2)) for i in np.flatnonzero(on & (np.abs(wt[d["ids"]]) > 1e-9))})
        print("  invariant fields that are off and carry charge (q, weight):", {keys[i]: (round(float(ch[d["ids"]][i]), 3), round(float(wt[d["ids"]][i]), 2)) for i in np.flatnonzero(~on & ((np.abs(ch[d["ids"]]) > 1e-6) | (np.abs(wt[d["ids"]]) > 1e-9)))})
        print("  FI term along the generator:", float(car @ m.xi), "| trace of q over all components:", round(float(ch.sum()), 6), "| trace of Y q:", round(float(ch @ y), 6), "| trace of Y^2:", round(float(y @ y), 4), "| trace of q^2:", round(float(ch @ ch + lam**2 * (wt @ wt)), 4))
        del inv


def store(path, source, out, k, *tags):
    """Certificate with field names for b565_degree9_check.py check, and for `check` here (Q and xi with 36 digits)."""
    import subprocess

    k, cert = int(k), None
    for r in map(json.loads, open(source, encoding="utf8")):
        if not r.get("solved") or r["degree"] != k or not any(t in r["tag"] for t in tags):
            continue
        r = {"seed": r.get("draw"), "high": None} | r
        d, m, _ = setup(path, r["seed"], r["high"], k)
        coef, x = tz.sharp(m), np.asarray(m.x)
        keep = x.sum(1) <= k
        w = {"exponents": [[[int(i), int(z[i])] for i in np.flatnonzero(z)] for z in x[keep]], "coefficients": [[cd.text(z.real), cd.text(z.imag)] for z in coef[keep]]}
        if cert is None:
            commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=False).stdout.strip()
            cert = {"model": d["key"], "class": f"B + L - 2Y, 46 invariant fields, line {d['line']} of data/a2cubed_alist_ceiling_6.jsonl (called {line_of(d)} in a2cubed-alist-walk)", "chi": d["chi"],
                    "table": {"commit": commit, "command": f"a2cubed_alist_walk.py table data/a2cubed_alist_ceiling_6.jsonl {d['line']} T.pkl 10 8 8" + ("; c14c_chosen.py exact T.pkl X.pkl; b565_descent_zeros.py apply with data/c14c_chosen_zeros_*.json" if "value" in d else ""),
                              "degree": k, "seed": r["seed"], "high": r["high"], "draw": "c14c_chosen.setup(TABLE, seed, high, degree): numpy default_rng(seed), and default_rng(high) above degree 7 if high is given, projected on the hidden invariants",
                              "exact": "the 9 cubic and 13 quartic terms of W from data/c14c_chosen_quartic.json; everything of degree 5 or more is drawn" if "value" in d else "nothing: every coefficient random (cubic ones with their modulus)",
                              "sharp": "coefficients made invariant under the hidden roots to 1e-30 (b565_top_rule_true.sharp)"},
                    "fields": [{"name": str(a), "charges": np.asarray(q).astype(int).tolist()} for a, q in zip(d["keys"], d["charges"], strict=True)], "Q": [[cd.text(z) for z in row] for row in m.exact[0]], "xi": [cd.text(z) for z in m.exact[1]],
                    "roots": [[[int(i), int(j), float(o[i, j])] for i, j in zip(*np.nonzero(o), strict=True)] for o in m.op], "W": w, "points": {}}
        assert cert["W"] == w and cert["table"]["seed"] == r["seed"] and cert["table"]["high"] == r["high"], "one draw per certificate"
        y, big_v, _, _ = tz.fine(quad(m), np.array([complex(*z) for z in r["v"]]), k, 30, 1e-15, coef)
        cert["points"][r["tag"]] = {"v": [[cd.text(z.real), cd.text(z.imag)] for z in y], "V at storing": big_v, "source": source.split("/")[-1]}
        print(r["tag"], f"V {big_v:.1e} on {(y != 0).sum()}", flush=True)
    with gzip.GzipFile(out, "wb", mtime=0) as h:
        h.write(json.dumps(cert, separators=(",", ":")).encode())
    print("written", out, "points", len(cert["points"]), "monomials", len(cert["W"]["exponents"]), flush=True)


def check(file, point=""):
    """b565_degree9_check.check with Q and xi read with all their digits (json, gzip and mpmath only)."""
    import mpmath as mp

    mp.mp.dps = 40
    with gzip.open(file, "rt", encoding="utf8") as h:
        c = json.loads(h.read())
    n = len(c["fields"])
    coef = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in c["W"]["coefficients"]]
    q, xi = [[mp.mpf(z) for z in r] for r in c["Q"]], [mp.mpf(z) for z in c["xi"]]
    for name, p in c["points"].items():
        if point not in name:
            continue
        v = [mp.mpc(mp.mpf(a), mp.mpf(b)) for a, b in p["v"]]
        f, s = [mp.mpc(0)] * n, [mp.mpf(0)] * n
        for e, z in zip(c["W"]["exponents"], coef, strict=True):
            for a, (i, pw) in enumerate(e):
                x = z * pw * v[i] ** (pw - 1)
                for b, (j, pj) in enumerate(e):
                    if b != a:
                        x *= v[j] ** pj
                f[i] += x
                s[i] += abs(x)
        dd = [sum(abs(v[i]) ** 2 * q[i][a] for i in range(n)) - xi[a] for a in range(len(xi))]
        ds = [sum(abs(v[i]) ** 2 * abs(q[i][a]) for i in range(n)) + abs(xi[a]) for a in range(len(xi))]
        o = [sum(mp.conj(v[i]) * mp.mpf(float(z)) * v[j] for i, j, z in r) for r in c["roots"]]
        big_v = sum(abs(x) ** 2 for x in f) + sum(x**2 for x in dd) / 2 + sum(abs(x) ** 2 for x in o)
        rel, reld = max(abs(f[i]) / s[i] if s[i] else mp.mpf(0) for i in range(n)), max(abs(x) / y for x, y in zip(dd, ds, strict=True))
        print(f"{name}\n  fields on {sum(x != 0 for x in v)}, V = {mp.nstr(big_v, 3)}, largest relative F {mp.nstr(rel, 3)}, largest relative D {mp.nstr(reld, 3)}, hidden roots {mp.nstr(max([abs(x) for x in o], default=mp.mpf(0)), 3)}; a zero: V < 1e-50 and both below 1e-9 ->",
              "YES" if big_v < mp.mpf("1e-50") and max(rel, reld) < mp.mpf("1e-9") else "NO")


if __name__ == "__main__":
    {"complete": complete, "exact": exact, "zeros": zeros, "apply": apply, "control": control, "old": old, "base": base, "hidden": hidden, "nu": nu, "climb": climb, "greedy": greedy, "keep": keep, "window": window, "supports": supports, "table": table, "descend": descend, "count": count, "store": store, "check": check}[sys.argv[1]](*sys.argv[2:])
